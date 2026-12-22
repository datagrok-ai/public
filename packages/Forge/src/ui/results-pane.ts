import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import * as rxjs from 'rxjs';
import {onFrame} from '../preparation/shared-frame';
import {evaluatedLine, Insight, qualityInsights, resultInsights} from '../training/insights';
import {insightContextOf} from '../training/stored-quality';
import {MetricsSummary, MetricsTable} from './metrics-table';
import {reportError} from './report-error';
import {comparisonHeights, comparisonLayout, INSIGHTS_MIN_WIDTH, PanelKey, resultKindOf, ResultsRow, resultsLayout}
  from './results-layout';
import {buildShown, markCurves, Mismatches, PANEL_TEXTS, refillShown, releaseLinkedFrame, releaseShown, ResultsData,
  resultsPanel, resultsTitle, Shown, sourceLineOf, updateWrongPredictions, WrongPredictionsState}
  from './results-viewers';
import {bulletList} from './rich-tooltip';
import {termLines} from './term-tooltip';
import '../../css/forge.css';

/** A slot's preset width per unit of its weight: the splitter derives the slots' growth from the widths it finds once
 * the row is in the DOM, so it keeps the ratio of the weights. */
const SLOT_WIDTH = 100;

/** A comparison's panels: the chart and the metrics, the root of the metrics grid in it, the heat map's grid in the
 * chart when the chart is the heat map, and its insights. */
export interface ComparisonContent { chart: HTMLElement; metrics: HTMLElement; metricsGrid: HTMLElement;
  chartGrid?: HTMLElement; insights: Insight[] }

/** A grid in its panel, fitted to the grid's own height. */
interface FittedGrid { panel: HTMLElement; grid: HTMLElement }

/** A mounted row: [root] is the `ui.splitH` element, [slots] its panel boxes with their [weights], [height] its inline
 * height the last time it was shown. */
interface RowRecord {
  signature: string;
  root: HTMLElement;
  slots: HTMLElement[];
  weights: number[];
  height: string;
}

/** The results of the Train view and the evaluation. Before a result: only a hint (the status and a text; no titles,
 * no **Insights & Tips**). With a result: rows of panels in the platform's splitters (`results-layout.ts`),
 * the two panels among them (**Insights & Tips** never hidden); the metrics grid kept in place while the metric rows
 * stay; the viewers of `results-viewers.ts` over one frame of the user's columns and Forge's own (no copies), linked
 * to the table by the hovered row. A result of the same data keeps the viewers and refills the model's columns; a row
 * whose panels stay the same keeps the sizes the user gave it. With `wrongPredictionsAside` **Wrong predictions** gets
 * no panel: its data is {@link wrongPredictions}. */
export class ResultsPane {
  readonly root: HTMLElement;
  /** Fires after every hint and clear, which drop the shown result; a show tells its caller by resolving instead. */
  readonly wrongChanged = new rxjs.Subject<void>();
  private readonly isWrongAside: boolean;
  private readonly insightsBody = ui.div([], 'forge-insights-body');
  private readonly insightsPanel: HTMLElement;
  private readonly metricsHost = ui.div([], 'forge-results-body');
  private readonly metricsPanel: HTMLElement;
  /** The **Performance** title; hidden under the hint, whose text then follows [status]. */
  private readonly header: HTMLElement;
  private readonly status: HTMLElement | undefined;
  /** Holds the two panels while there is no result: Performance shows the hint, Insights & Tips is hidden. */
  private readonly hintHost: HTMLElement;
  private readonly rowsHost = ui.divV([], 'forge-results-rows');
  private rows: RowRecord[] = [];
  /** The boxes in the vertical splitter, in order. */
  private sequence: HTMLElement[] = [];
  /** The panels of the mounted rows. */
  private mounted = new Set<PanelKey>();
  /** The splitters measure their boxes whenever their size changes, and a hidden view measures 0 px: the rows get back
   * the heights they had while shown, the slots their growth. A workaround of the platform: `splitV`'s `handleResize`
   * (`js-api/ui.ts:1947-1959`) lacks the `document.contains` guard of `splitH`'s, so a hidden view collapses every
   * row to 0 px; remove it once js-api has the guard. */
  private readonly sizeKeeper = new MutationObserver(() => this.keepSizes());
  /** The shown comparison's fitted grids: the metrics one and, for the heat map, the chart's; the rows refit when a
   * grid's own height, the results area's size or, with the heat map, the insights' width changes, never on the rows'
   * heights, which they write. */
  private comparisonFit: {metrics: FittedGrid; chart?: FittedGrid} | undefined;
  private readonly gridWatcher = new MutationObserver(() => this.fitComparison());
  private readonly areaWatcher = new ResizeObserver(() => this.fitComparison());
  /** The inputs the comparison rows were last fitted to. */
  private comparisonFitted = '';
  private metricsTable: MetricsTable | undefined;
  private dataInsights: Insight[] = [];
  /** The shown result's quality items ({@link resultLines}) and its {@link resultInsights}, computed once. */
  private shownResult: {lines: Insight[]; insights: Insight[]} | undefined;
  /** The insights of the shown comparison, in place of the others; undefined while none is shown. */
  private comparisonInsights: Insight[] | undefined;
  private shown: Shown | undefined;
  /** Counts the shows and hints: a show that a newer call outdated while `visualize` ran mounts nothing. */
  private version = 0;

  /** [status] is shown next to the **Performance** title, or before the hint (the Train view's loader);
   * [wrongPredictionsAside]: the Wrong predictions are shown elsewhere (the Train view's context panel). */
  constructor(status?: HTMLElement, {wrongPredictionsAside = false}: {wrongPredictionsAside?: boolean} = {}) {
    this.isWrongAside = wrongPredictionsAside;
    this.header = resultsTitle('metrics');
    this.header.classList.add('forge-results-header');
    this.status = status;
    this.metricsPanel = ui.divV([this.header, this.metricsHost], 'forge-results-panel forge-results-metrics');
    this.insightsPanel = ui.divV([resultsTitle('insights'), this.insightsBody], 'forge-results-panel forge-insights');
    this.hintHost = ui.divV([this.metricsPanel, this.insightsPanel], 'forge-results-hint');
    this.root = ui.divV([this.hintHost, this.rowsHost], 'forge-results');
    this.fillHint('');
    this.fillInsights();
  }

  /** Mounts the rows in one vertical splitter, rebuilt only when the sequence of rows changes. */
  layout(): void {
    const roots = this.rows.map((r) => r.root);
    if (roots.length === this.sequence.length && roots.every((root, i) => root === this.sequence[i]))
      return;
    this.observe();
    this.sequence = roots;
    // A lone box in a vertical splitter would get half the height: a single box is mounted as is.
    const host = roots.length > 1 ? ui.splitV(roots, null, true) : roots[0];
    // A lone row may sit in the old splitter, which emptying disposes.
    host?.remove();
    ui.empty(this.rowsHost);
    if (host !== undefined)
      this.rowsHost.append(host);
  }

  /** The size keeper watches the rows and their slots. */
  private observe(): void {
    this.sizeKeeper.disconnect();
    for (const element of this.rows.flatMap((row) => [row.root, ...row.slots]))
      this.sizeKeeper.observe(element, {attributes: true, attributeFilter: ['style']});
  }

  /** The shared frames of the shown result: the viewers' and the wrong predictions'. */
  get frames(): readonly DG.DataFrame[] {
    const shown = this.shown;
    return shown === undefined ? [] : [shown.frame, ...(shown.wrong === undefined ? [] : [shown.wrong.frame])];
  }

  /** What **Wrong predictions** of the shown result has to show. */
  get wrongPredictions(): WrongPredictionsState {
    const shown = this.shown;
    if (shown === undefined)
      return {kind: 'none'};
    if (shown.kind === 'regression')
      return {kind: 'regression'};
    return shown.wrong === undefined ? {kind: 'allRight'} : {kind: 'rows', mismatches: shown.wrong};
  }

  /** [insights] of the data, shown under the quality's items and above the result ones until the next call. */
  setDataInsights(insights: Insight[]): void {
    this.dataInsights = insights;
    this.fillInsights();
  }

  /** [text] instead of the result ('' for nothing), after the status, without the **Performance** title and without
   * **Insights & Tips**. The metrics grid is kept for the next result. */
  showHint(text: string): void {
    this.version++;
    this.unmount();
    this.shownResult = undefined;
    this.fillInsights();
    this.metricsTable?.root.remove();
    this.fillHint(text);
  }

  /** The Performance panel's body holds the status and [text]; its title is hidden. */
  private fillHint(text: string): void {
    // `ui.empty` disposes what it removes: the status is the Train view's and stays alive.
    this.status?.remove();
    ui.empty(this.metricsHost);
    ui.setDisplay(this.header, false);
    this.metricsHost.append(...(this.status === undefined ? [] : [this.status]),
      ...(text === '' ? [] : [ui.divText(text)]));
  }

  /** Shows [data]: the metrics grid at once (the same one while the metric rows stay) and the result insights; the
   * rows of panels once the method's own views are ready, mounted together. Resolves to false when a newer show or
   * hint outdated it while the method's views were built (nothing mounted), else true. */
  async show(data: ResultsData): Promise<boolean> {
    const version = ++this.version;
    this.stopFitting();
    this.comparisonInsights = undefined;
    const {summary, target, prediction, positiveClass} = data;
    if (this.metricsTable === undefined || !this.metricsTable.update(summary)) {
      this.dropMetricsTable();
      this.metricsTable = new MetricsTable(summary);
    }
    if (this.status !== undefined)
      this.header.append(this.status);
    ui.setDisplay(this.header, true);
    if (this.metricsTable.root.parentElement !== this.metricsHost) {
      ui.empty(this.metricsHost);
      this.metricsHost.append(this.metricsTable.root);
    }
    const values = summary.evaluation?.values ?? summary.metrics.validation;
    const targetName = summary.targetName ?? target.name;
    this.shownResult = {lines: ResultsPane.resultLines(summary, target),
      insights: resultInsights({values, target, prediction, positiveClass, rows: data.rows, targetName})};
    this.fillInsights();
    const elements = await this.visualizeElements(data);
    if (version !== this.version) {
      ui.empty(ui.div(elements));
      return false;
    }
    const kind = resultKindOf(target);
    const old = this.shown;
    const isRefilled = old !== undefined && refillShown(old, data, kind);
    const shown = isRefilled ? old : buildShown(data, kind);
    let dropped: Mismatches | undefined;
    try {
      markCurves(shown, data);
      dropped = updateWrongPredictions(shown, !this.isWrongAside);
    } catch (e) {
      if (!isRefilled)
        releaseShown(shown);
      throw e;
    }
    const panels = new Map<PanelKey, HTMLElement>([...shown.panels, ['metrics', this.metricsPanel],
      ['insights', this.insightsPanel]]);
    for (const [i, element] of elements.entries())
      panels.set(`visualize:${i}`, resultsPanel('visualize', element, data.engine.name));
    this.mountRows(resultsLayout(kind, new Set(panels.keys()), elements.length), panels);
    if (dropped !== undefined)
      releaseLinkedFrame(dropped);
    if (!isRefilled && old !== undefined)
      releaseShown(old);
    this.shown = shown;
    this.fillInsights();
    return true;
  }

  /** A comparison of models in place of the result: the one-model rows and their frames released, then the rows of
   * {@link comparisonLayout} (the chart and **Insights & Tips** in row 1, the metrics grid in row 2) with [content]'s
   * panels and its [insights] alone in **Insights & Tips**; no **Performance**. A later show or hint builds the
   * one-model rows again. The rows are fitted ({@link fitComparison}): the heat map's row to its content, a curves row
   * to the results area. */
  showComparison({chart, metrics, metricsGrid, chartGrid, insights}: ComparisonContent): void {
    this.version++;
    this.unmount();
    this.metricsPanel.remove();
    this.shownResult = undefined;
    this.comparisonInsights = insights;
    const panels = new Map<PanelKey, HTMLElement>([['comparisonChart', chart], ['comparisonMetrics', metrics],
      ['insights', this.insightsPanel]]);
    this.mountRows(comparisonLayout(), panels);
    this.fillInsights();
    const slot = this.insightsPanel.parentElement;
    if (slot !== null)
      slot.style.minWidth = `${INSIGHTS_MIN_WIDTH}px`;
    this.comparisonFit = {metrics: {panel: metrics, grid: metricsGrid},
      ...(chartGrid === undefined ? {} : {chart: {panel: chart, grid: chartGrid}})};
    this.comparisonFitted = '';
    for (const grid of [metricsGrid, ...(chartGrid === undefined ? [] : [chartGrid])])
      this.gridWatcher.observe(grid, {attributes: true, attributeFilter: ['style']});
    if (chartGrid !== undefined)
      this.areaWatcher.observe(this.insightsBody);
    const area = this.root.parentElement;
    if (area !== null)
      this.areaWatcher.observe(area);
    this.fitComparison();
  }

  /** The comparison's rows at {@link comparisonHeights}: the metrics row as tall as the panel's title and the grid's
   * own height (its header and rows, up to its cap); with the heat map the chart row as tall as the taller of the heat
   * map's panel (likewise) and **Insights & Tips** with every item, else the rest of the results area's visible height
   * under the heading. Runs again only when an input changed (the available height, a grid's own height, with the heat
   * map the insights' width), so a splitter drag stays until then. The inputs do not depend on the rows' heights: the
   * area (the pane's parent) scrolls, the grids fit themselves to their rows, the insights wrap by their width. */
  private fitComparison(): void {
    const fit = this.comparisonFit;
    const area = this.root.parentElement;
    const [top, bottom] = this.rows;
    if (fit === undefined || area === null || top === undefined || bottom === undefined ||
      this.rowsHost.getClientRects().length === 0)
      return;
    const grids = [fit.metrics, ...(fit.chart === undefined ? [] : [fit.chart])];
    if (!grids.every(({grid}) => parseFloat(grid.style.height) > 0))
      return;
    const metricsHeight = ResultsPane.fittedHeight(fit.metrics);
    const chartHeight = fit.chart === undefined ? undefined : ResultsPane.fittedHeight(fit.chart);
    const rowsTop = this.rowsHost.getBoundingClientRect().top - area.getBoundingClientRect().top + area.scrollTop;
    const available = area.clientHeight - rowsTop - parseFloat(getComputedStyle(area).paddingBottom || '0');
    const insightsWidth = chartHeight === undefined ? 0 : this.insightsBody.offsetWidth;
    const key = `${available} ${metricsHeight} ${chartHeight} ${insightsWidth}`;
    if (key === this.comparisonFitted)
      return;
    this.comparisonFitted = key;
    const heights = comparisonHeights(available, metricsHeight,
      chartHeight === undefined ? undefined : Math.max(chartHeight, this.insightsHeight()));
    for (const [i, row] of [top, bottom].entries()) {
      const height = `${heights[i]}px`;
      if (row.root.style.height !== height)
        row.root.style.height = height;
    }
  }

  /** The height [panel] needs to show [grid] at the grid's own inline height: the panel's other content plus it. */
  private static fittedHeight({panel, grid}: FittedGrid): number {
    return panel.offsetHeight - grid.offsetHeight + parseFloat(grid.style.height);
  }

  /** The height **Insights & Tips** needs to show every item without a scroll bar: the panel's title and margins plus
   * the list. */
  private insightsHeight(): number {
    const list = this.insightsBody.firstElementChild;
    return this.insightsPanel.offsetHeight - this.insightsBody.offsetHeight +
      (list instanceof HTMLElement ? list.offsetHeight : 0);
  }

  /** The comparison's rows no longer refit: the observers disconnected, the fitted parts dropped. */
  private stopFitting(): void {
    this.gridWatcher.disconnect();
    this.areaWatcher.disconnect();
    this.comparisonFit = undefined;
  }

  /** Everything out: the rows, their frames and subscriptions, the grid, the insights. */
  clear(): void {
    this.dataInsights = [];
    this.showHint('');
    this.dropMetricsTable();
  }

  /** The insights, the quality's first, each with the plain tooltip of {@link tooltipOf}, as bullets (a lone one too).
   * A viewer panel's insights also become the viewer's description. The panel shows only with a result. */
  private fillInsights(): void {
    ui.empty(this.insightsBody);
    const texts = new Set<string>();
    const shown = (this.comparisonInsights ?? [...(this.shownResult?.lines ?? []), ...this.dataInsights,
      ...(this.shownResult?.insights ?? [])]).filter(({text}) => !texts.has(text) && texts.add(text));
    const elements = shown.map((insight) => {
      const element = ui.divText(insight.text, 'forge-insight');
      const tooltip = ResultsPane.tooltipOf(insight, this.mounted);
      if (tooltip !== undefined) {
        ui.tooltip.bind(element, () => ui.divV([...tooltip.lines.map((line) => ui.divText(line)),
          ...ResultsPane.listOf(tooltip.items),
          ...tooltip.minor.map((line) => ui.divText(line, 'forge-tooltip-minor'))]));
      }
      return element;
    });
    if (elements.length > 0)
      this.insightsBody.append(bulletList(elements.map((element) => [element])));
    ui.setDisplay(this.insightsPanel, this.mounted.has('insights'));
    const result = this.shown;
    for (const [key, viewer] of result?.viewers ?? []) {
      const texts = shown.filter(({panel}) => panel === key).map(({text}) => text);
      const description = ResultsPane.descriptionOf(texts,
        result === undefined ? undefined : sourceLineOf(result.sources.get(key), result.rows));
      if ((viewer.props.description ?? '') !== description)
        viewer.setOptions({description, descriptionVisibilityMode: 'Always'});
    }
  }

  /** A result's quality items (of the model's target) and, for an evaluation, the evaluated line. */
  private static resultLines(summary: MetricsSummary, target: DG.Column): Insight[] {
    const targetName = summary.targetName ?? target.name;
    const line = summary.evaluation === undefined ? undefined :
      evaluatedLine(summary.evaluation.values, target, summary.quality, targetName);
    return [...qualityInsights(summary.quality, targetName, insightContextOf(summary)),
      ...(line === undefined ? [] : [line])];
  }

  /** The tooltip of [insight]: its term's lines without the title when it names one, else its detail lines; its items;
   * then in grey its note and a pointer to the panel it is about, when [mounted]. Undefined when all are empty. */
  static tooltipOf(insight: Insight, mounted: ReadonlySet<PanelKey>):
    {lines: string[]; items: string[]; minor: string[]} | undefined {
    const {term, detail, items = [], note, panel} = insight;
    const lines = term !== undefined ? termLines(term) : (detail ?? '').split('\n').filter((line) => line !== '');
    const minor = [...(note === undefined ? [] : [note]),
      ...(panel !== undefined && mounted.has(panel) ? [`See ${PANEL_TEXTS[panel][0]}.`] : [])];
    return lines.length + items.length + minor.length === 0 ? undefined : {lines, items, minor};
  }

  /** One item as it is (a text as a line), two or more as bullets. */
  private static listOf(items: (string | HTMLElement)[]): HTMLElement[] {
    return items.length > 1 ? [bulletList(items.map((item) => [item]))] :
      items.map((item) => typeof item === 'string' ? ui.divText(item) : item);
  }

  /** A viewer's description: the insight [texts] about its panel as literal Markdown, joined by a space (they name
   * the rows), else the [line] saying whose predictions it shows; '' without either. */
  static descriptionOf(texts: string[], line: string | undefined): string {
    return texts.length > 0 ? texts.map((text) => ResultsPane.markdownText(text)).join(' ') : line ?? '';
  }

  /** [text] as literal Markdown (a viewer's description is Markdown): no markup from the names in it. */
  private static markdownText(text: string): string {
    return text.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/[\\`*_[\]]/g, '\\$&');
  }

  /** The metrics grid detached and disposed. */
  private dropMetricsTable(): void {
    if (this.metricsTable !== undefined)
      ui.empty(ui.div([this.metricsTable.root]));
    this.metricsTable = undefined;
  }

  /** The two kept panels back under the hint, the rows removed (`ui.empty` detaches their viewers) and no longer
   * observed, the frames given back. */
  private unmount(): void {
    this.hintHost.append(this.metricsPanel, this.insightsPanel);
    this.stopFitting();
    for (const row of this.rows)
      ui.empty(row.root);
    this.rows = [];
    this.layout();
    this.mounted = new Set();
    this.comparisonInsights = undefined;
    if (this.shown !== undefined)
      releaseShown(this.shown);
    this.shown = undefined;
    this.wrongChanged.next();
  }

  /** The content of [slot] removed: the two kept panels go back under the hint, the [kept] ones are detached for
   * their new slots, the rest are disposed. */
  private emptySlot(slot: HTMLElement, kept: ReadonlySet<HTMLElement>): void {
    for (const child of Array.from(slot.children)) {
      if (child === this.metricsPanel || child === this.insightsPanel)
        this.hintHost.append(child);
      else if (child instanceof HTMLElement && kept.has(child))
        child.remove();
    }
    ui.empty(slot);
  }

  /** Mounts [layout]: a row with the same panels and height as a mounted one keeps its elements (and the sizes the
   * user dragged) and gets the [panels] it does not hold yet; another row is built at its initial sizes, the slots
   * sharing the width in the ratio of the row's weights. The vertical splitter is rebuilt only when the sequence of
   * rows changes. */
  private mountRows(layout: ResultsRow[], panels: Map<PanelKey, HTMLElement>): void {
    const wanted = new Set(panels.values());
    const kept = new Set<RowRecord>();
    const rows = layout.map(({height, panels: keys, weights}) => {
      const signature = `${keys.join('|')}@${height}`;
      const contents = keys.map((key) => panels.get(key) ?? ui.div([]));
      const reused = this.rows.find((r) => r.signature === signature && !kept.has(r));
      if (reused !== undefined) {
        kept.add(reused);
        for (const [i, slot] of reused.slots.entries()) {
          if (slot.firstElementChild === contents[i])
            continue;
          this.emptySlot(slot, wanted);
          slot.append(contents[i]);
        }
        return reused;
      }
      // The splitter's dividers bind the slots themselves, so a reused slot takes new content.
      const {root, slots} = ResultsPane.weightedRow(contents, weights);
      root.style.height = `${height}px`;
      return {signature, root, slots, weights, height: root.style.height};
    });
    for (const row of this.rows.filter((r) => !kept.has(r))) {
      for (const slot of row.slots)
        this.emptySlot(slot, wanted);
      ui.empty(row.root);
    }
    this.rows = rows;
    this.mounted = new Set(layout.flatMap((row) => row.panels));
    this.layout();
  }

  /** While the rows are shown their heights are noted (a drag, a resize); while hidden, a changed height goes back. A
   * row whose slots all lost their growth (measured while hidden) gets its weights back. */
  private keepSizes(): void {
    const isShown = this.rowsHost.getClientRects().length > 0;
    for (const box of this.rows) {
      if (isShown)
        box.height = box.root.style.height;
      else if (box.root.style.height !== box.height)
        box.root.style.height = box.height;
    }
    for (const row of this.rows) {
      if (row.slots.every((slot) => !(Number(slot.style.flexGrow) > 0)))
        ResultsPane.grow(row);
    }
  }

  /** The slots of [row] share it in the ratio of its weights. */
  private static grow({slots, weights}: Pick<RowRecord, 'slots' | 'weights'>): void {
    for (const [i, slot] of slots.entries())
      slot.style.flexGrow = `${weights[i]}`;
  }

  /** A row of results (`forge-results-row`): a horizontal splitter of [contents], each in its box, the boxes sharing
   * the width in the ratio of [weights]: preset widths, from which the splitter derives their growth, then the growth
   * set after it. */
  static weightedRow(contents: HTMLElement[], weights: number[]): {root: HTMLElement; slots: HTMLElement[]} {
    const slots = contents.map((content, i) => {
      const slot = ui.box(null);
      slot.append(content);
      slot.style.width = `${weights[i] * SLOT_WIDTH}px`;
      return slot;
    });
    const root = ui.splitH(slots, null, true);
    root.classList.add('forge-results-row');
    ResultsPane.grow({slots, weights});
    return {root, slots};
  }

  /** The method's own views; a failure is reported and gives none. */
  private async visualizeElements({engine, columns, target, prediction, blob}: ResultsData): Promise<HTMLElement[]> {
    const visualize = engine.functions.visualize;
    if (visualize === undefined)
      return [];
    let result: unknown;
    try {
      result = await onFrame(columns, (df) => visualize.apply({df, targetColumn: target, predictColumn: prediction,
        model: blob}));
    } catch (e) {
      reportError(e, true);
      return [];
    }
    return (Array.isArray(result) ? result : [result]).filter((e): e is HTMLElement => e instanceof HTMLElement);
  }
}
