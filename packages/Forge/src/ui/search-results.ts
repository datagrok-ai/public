import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import * as rxjs from 'rxjs';
import {intColumn, textColumn} from '../columns';
import {METRIC_DESCRIPTIONS, METRIC_LABELS, MetricId} from '../metrics/metrics';
import {cellLabelOf, cellsNote, ClassCell, recCurves} from '../metrics/search-charts';
import {PreparationSteps} from '../preparation/pipeline';
import {FinalistChart} from '../training/finalists';
import {candidateOutcomes, CandidateRecord, cautiousCaption, cautiousPhrase, directionOf, foldScores, Leader,
  SearchCandidate, SearchOutcome, SearchPlan, standardError} from '../training/search';
import {cssColor, GridTooltips, numberColumn, pickableGrid} from './data-grid';
import {ModelGrid} from './model-grid';
import {BASELINE, CURVE_LOOK, FPR, THRESHOLD} from './results-viewers';
import {SessionRun} from './runs-panel';

const MODEL = 'Model';
const RECALL = 'Recall';
const ORDER = 'Order';
const TOLERANCE = 'Tolerance';
const WITHIN = 'Rows within, %';
const AT_TOLERANCE = 'At this tolerance';
const MEAN_MODEL = 'Mean model';
const MEAN_SEGMENTS = 40;
/** The height of the ROC and REC plots above their legend. */
const PLOT_HEIGHT = 300;
// The share of the X axis where the mean model's label sits, in the plot's left part.
const MEAN_LABEL_AT = 0.2;
const METHOD = 'Method';
const TRIALS = 'Trials';
const NO_SETTINGS = 'No settings to tune';
/** The alpha of the models a hover fades. */
const FADED = 60;
const HOVER_DELAY_MS = 50;
/** The grid's own wrapped-header line height and padding (grid_core.dart's multiline column header). */
const HEADER_LINE_HEIGHT = 18;
const HEADER_PADDING = 25;
export const LEADERBOARD = 'Leaderboard';
const ROC_TOOLTIP = 'How well each found model separates the two classes on the validation rows. Higher and further ' +
  'left is better; the dashed diagonal is a random guess.';
const REC_TOOLTIP = 'The share of the validation rows each found model predicts within a given error. Higher and ' +
  'further left is better; the dashed line is a model that always predicts the mean.';

/** A found model: its recorded run and id, the search's leader of its method, its colour and its chart data, both fixed
 * at Find. */
export interface FoundModel { run: SessionRun; runId: string; leader: Leader; color: number; chart: FinalistChart }

/** A Find best model: its plan and outcome, its leaders, the found models best first (the winner first), the leaders
 * whose training failed with their message, the mean model's sorted validation errors of a regression, and the key
 * of the data it searched ({@link TrainView}'s `searchDataKey`). */
export interface FoundSearch {
  dataKey: string;
  plan: SearchPlan;
  outcome: SearchOutcome;
  leaders: Leader[];
  models: FoundModel[];
  failed: {method: string; message: string}[];
  meanErrors?: Float64Array;
}

/** A row of the Leaderboard: a found model, a leader whose training failed, or a method without a completed trial. */
interface BoardRow { method: string; model?: FoundModel; failure?: string; record?: CandidateRecord; trials: number }

/** The curves of a scatter plot chart: its Model column, each label's colour, each found model's label and the
 * frame's rows of its curve (`[start, end)`: a curve's rows are contiguous). */
interface Curves { model: DG.Column; colors: Map<string, number>; labels: Map<SessionRun, string>;
  rows: Map<SessionRun, [number, number]> }

/** A curve of a scatter plot chart: its label, its found model and its rows of the frame. */
interface Curve { label: string; model: FoundModel; rows: [number, number] }

/** The chart of a search: REC curves for a regression, the metric by class as a heat map for more than two classes,
 * else ROC curves. */
type ChartKind = 'rec' | 'heat' | 'roc';

/** **Best model search** of a Find best model of two found models or more, built anew at every render from the data
 * stored at Find: the chart (**ROC curves** for two classes, **REC curves** for a regression, else
 * **<Cell metric> by class**, a heat map of the metric split by class) and the **Leaderboard**. Every value is read
 * from the found models' runs; a click on a found model's row hands its run to [onRestore]. A hover over a model in the
 * chart or a grid of this pane highlights it in all of them ({@link highlight}). */
export class SearchResults {
  readonly leaderboard: DG.Grid;
  /** The chart's scatter plot or heat map; null when no found model has chart data. */
  readonly chart: DG.Viewer | null;
  readonly chartTitle: string;
  /** The chart's host; null without a chart. */
  readonly chartRoot: HTMLElement | null;
  readonly leaderboardRoot: HTMLElement;
  private readonly boardRows: BoardRow[];
  private readonly heatRows: FoundModel[] = [];
  private curves: Curves | null = null;
  /** The chart frame's rows of curves; the rows after them are the REC curves' hidden axis anchors. */
  private curveRows = Infinity;
  /** The label whose curve is the only one in its colour; undefined while every curve is. */
  private fadedFor: string | undefined;
  private currentRun: SessionRun | undefined;
  private hoveredRun: SessionRun | undefined;
  private isHoverInChart = false;
  private readonly subs: rxjs.Subscription[] = [];
  private static measureContext: CanvasRenderingContext2D | null = null;

  constructor(private readonly search: FoundSearch, current: SessionRun | undefined,
    private readonly onRestore: (run: SessionRun) => void) {
    const records = candidateOutcomes(search.plan, search.outcome);
    this.boardRows = SearchResults.boardRowsOf(search, records);
    this.leaderboard = this.leaderboardGrid(records);
    this.leaderboardRoot = ui.divV([this.leaderboard.root], 'forge-search-results');
    this.chartTitle = SearchResults.chartTitleOf(search);
    this.chart = this.buildChart();
    this.chartRoot = this.chart === null ? null : ui.divV([this.chart.root], 'forge-search-results');
    this.followHover(this.leaderboard.dataFrame, (row) => this.boardRows[row]?.model?.run);
    if (this.chart instanceof DG.Grid)
      this.followHover(this.chart.dataFrame, (row) => this.heatRows[row]?.run);
    this.setCurrent(current);
  }

  /** The found model highlighted: the chart shows only [run]'s curve, or, [isInChart] (a hover over the chart
   * itself), keeps every curve and fades the others; its rows are the grids' mouse-over rows. Undefined, or a run
   * without a curve, shows every curve in its colour and clears the rows. */
  highlight(run: SessionRun | undefined, isInChart = false): void {
    if (run === this.hoveredRun && isInChart === this.isHoverInChart)
      return;
    this.hoveredRun = run;
    this.isHoverInChart = isInChart;
    this.fade(isInChart ? run : undefined);
    this.showOnly(isInChart ? undefined : run);
    const {board, heat} = this.rowsOf(run);
    SearchResults.setMouseOver(this.leaderboard.dataFrame, board);
    if (this.chart instanceof DG.Grid)
      SearchResults.setMouseOver(this.chart.dataFrame, heat);
  }

  /** Whether the subscriptions are live: false after {@link detach}. */
  get isAttached(): boolean {
    return this.subs.length > 0;
  }

  /** Ends the hover, filter and click subscriptions and closes the grids and the chart; called when the pane drops
   * these results. */
  detach(): void {
    for (const sub of this.subs.splice(0))
      sub.unsubscribe();
    this.leaderboard.detach();
    this.chart?.detach();
  }

  /** Whether [steps] cut a found [run]'s result as it was recorded: the same Predict probability and, for two classes,
   * the same threshold metric, or the same threshold set by hand. */
  static isRecordedCut(run: SessionRun,
    steps: Pick<PreparationSteps, 'predictProbability' | 'threshold' | 'thresholdMetric'>): boolean {
    const recorded = run.steps;
    if (recorded.predictProbability !== steps.predictProbability)
      return false;
    if (!steps.predictProbability || !run.twoClasses)
      return true;
    return recorded.thresholdMetric === steps.thresholdMetric &&
      (steps.thresholdMetric !== undefined || recorded.threshold === steps.threshold);
  }

  /** [run]'s rows of the Leaderboard and the heat map; -1 for a row it has not, or without a run. */
  private rowsOf(run: SessionRun | undefined): {board: number; heat: number} {
    return run === undefined ? {board: -1, heat: -1} : {board: this.boardRows.findIndex((r) => r.model?.run === run),
      heat: this.heatRows.findIndex((m) => m.run === run)};
  }

  /** The hovered run of [frame] ([runOf] its mouse-over row, undefined off the models), debounced, is highlighted;
   * [isChart] for the chart's own frame. */
  private followHover(frame: DG.DataFrame, runOf: (row: number) => SessionRun | undefined, isChart = false): void {
    this.subs.push(DG.debounce(frame.onMouseOverRowChanged, HOVER_DELAY_MS).subscribe(() => {
      const row = frame.mouseOverRowIdx;
      const run = row < 0 ? undefined : runOf(row);
      if (run === this.hoveredRun)
        return;
      this.highlight(run, isChart);
    }));
  }

  /** Keeps [chart]'s plot {@link PLOT_HEIGHT} tall above its bottom legend, which wraps its models into rows by the
   * pane's width: after a draw, in the next animation frame (never inside the draw the new height starts), the root
   * is set to the plot's height plus the legend's and its splitter's own heights, and only when that differs. The
   * legend's own height does not move with the root's, so the fit settles at once. Measured only while every curve
   * shows, so a grid hover's one-model legend keeps the chart's height. */
  private fitToLegend(chart: DG.Viewer): void {
    let isQueued = false;
    this.subs.push(chart.onAfterDrawScene.subscribe(() => {
      if (isQueued)
        return;
      isQueued = true;
      requestAnimationFrame(() => {
        isQueued = false;
        const legend = chart.root.querySelector<HTMLElement>('.d4-legend');
        if (legend === null || !chart.root.isConnected || (this.hoveredRun !== undefined && !this.isHoverInChart))
          return;
        const splitter = legend.previousElementSibling;
        const height = PLOT_HEIGHT + legend.offsetHeight +
          (splitter instanceof HTMLElement ? splitter.offsetHeight : 0);
        if (Math.abs(chart.root.offsetHeight - height) > 1)
          chart.root.style.height = `${height}px`;
      });
    }));
  }

  /** The chart frame filtered to [run]'s curve; every curve without one; never the anchor rows. */
  private showOnly(run: SessionRun | undefined): void {
    if (this.curves === null)
      return;
    const range = run === undefined ? undefined : this.curves.rows.get(run);
    const filter = this.curves.model.dataFrame.filter;
    const rows = this.curveRows;
    if (range !== undefined)
      filter.init((i) => i >= range[0] && i < range[1]);
    else if (filter.trueCount !== Math.min(rows, filter.length))
      filter.init((i) => i < rows);
  }

  /** The curves of every model but [run] faded; all in their colours without one. */
  private fade(run: SessionRun | undefined): void {
    if (this.curves === null)
      return;
    const {model, colors, labels} = this.curves;
    const label = run === undefined ? undefined : labels.get(run);
    if (label === this.fadedFor)
      return;
    this.fadedFor = label;
    model.meta.colors.setCategorical(Object.fromEntries([...colors].map(([l, c]) =>
      [l, label === undefined || l === label ? c : DG.Color.setAlpha(c, FADED)])));
  }

  private static setMouseOver(frame: DG.DataFrame, row: number): void {
    if (frame.mouseOverRowIdx !== row)
      frame.mouseOverRowIdx = row;
  }

  /** The kind of [search]'s chart: by the found models' chart data. */
  private static chartKindOf({models}: FoundSearch): ChartKind {
    return models.some((m) => m.chart.errors !== undefined) ? 'rec' :
      models.some((m) => m.chart.breakdown !== undefined) ? 'heat' : 'roc';
  }

  /** The heat map's cell metric label of [search]; `Recall (Sensitivity)`'s without a breakdown. */
  private static cellLabelOf({models}: FoundSearch): string {
    return cellLabelOf(models.find((m) => m.chart.breakdown !== undefined)?.chart.breakdown?.cellMetric ??
      'sensitivity');
  }

  /** `ROC curves` for two classes, `REC curves` for a regression, else `<Cell metric> by class`, what the heat map's
   * cells hold. */
  static chartTitleOf(search: FoundSearch): string {
    const kind = SearchResults.chartKindOf(search);
    return kind === 'rec' ? 'REC curves' : kind === 'roc' ? 'ROC curves' :
      `${SearchResults.cellLabelOf(search)} by class`;
  }

  /** The chart pane's header tooltip of {@link chartTitleOf}'s chart: what it shows and how to read it. */
  static chartTooltipOf(search: FoundSearch): string {
    const kind = SearchResults.chartKindOf(search);
    if (kind !== 'heat')
      return kind === 'rec' ? REC_TOOLTIP : ROC_TOOLTIP;
    const label = SearchResults.cellLabelOf(search);
    const cell = /^[A-Z][a-z]/.test(label) && !label.startsWith('Brier') ? label[0].toLowerCase() + label.slice(1) :
      label;
    return `Each found model's ${cell} on every class of the validation rows; red is better. ` +
      cellsNote(search.plan.metric);
  }

  /** The Leaderboard pane's header tooltip: the methods ranked by [metric]'s cautious estimate. */
  static leaderboardTooltipOf(metric: MetricId): string {
    return `Each method the search tried, with its best settings, ranked by ${METRIC_LABELS[metric]} ` +
      `${cautiousPhrase(metric)}: a cautious estimate. Click a row to show the model.`;
  }

  /** The rows of [run] current in the Leaderboard and the heat map; none for another run. */
  setCurrent(run: SessionRun | undefined): void {
    this.currentRun = run;
    const {board, heat} = this.rowsOf(run);
    this.leaderboard.dataFrame.currentRowIdx = board;
    if (this.chart instanceof DG.Grid)
      this.chart.dataFrame.currentRowIdx = heat;
  }

  /** The found models best first, the leaders whose training failed, then the methods without a completed trial
   * ([records] of the search's candidates). */
  private static boardRowsOf({leaders, models, failed}: FoundSearch, records: CandidateRecord[]): BoardRow[] {
    const trained = models.map((model): BoardRow => ({method: model.leader.method, model,
      trials: model.leader.trials}));
    const failures = failed.map(({method, message}): BoardRow => ({method, failure: `Training failed: ${message}`,
      trials: leaders.find((l) => l.method === method)?.trials ?? 0}));
    const listed = new Set([...trained, ...failures].map((r) => r.method));
    const others = records.filter((r) => !listed.has(r.method))
      .map((record): BoardRow => ({method: record.method, record, trials: record.trials}));
    return [...trained, ...failures, ...others];
  }

  private leaderboardGrid(records: CandidateRecord[]): DG.Grid {
    const {plan} = this.search;
    const {metric, candidates} = plan;
    const direction = directionOf(metric);
    const rows = this.boardRows;
    const isHoldOut = plan.request.validation.scheme === 'holdout';
    const label = METRIC_LABELS[metric];
    const score = `${label} (${isHoldOut ? 'hold-out' : 'CV'})`;
    const cautious = cautiousCaption(metric);
    const highest = direction === 1 ? 'highest' : 'lowest';
    const seOf = (r: BoardRow) => {
      const folds = r.model?.run.foldMetrics;
      return folds === undefined ? null : standardError(foldScores(folds, metric));
    };
    const frame = DG.DataFrame.fromColumns([
      textColumn(METHOD, rows.map((r) => r.method)),
      numberColumn(score, rows.map((r) => r.model?.run.metrics?.validation[metric] ?? null)),
      numberColumn('SE', rows.map(seOf)),
      numberColumn(cautious, rows.map((r) => r.model === undefined ? null :
        ModelGrid.scoreOf(r.model.run, metric) ?? null)),
      intColumn(TRIALS, rows.map((r) => r.trials)),
    ]);
    const candidateOf = (method: string) => candidates.find((c) => c.engine.name === method);
    const eliminated = (method: string): string => {
      const round = records.find((r) => r.method === method)?.eliminatedRound;
      return round === undefined ? '' : `Eliminated in round ${round + 1}`;
    };
    const shareNote = (method: string): string => {
      const k = candidates.findIndex((c) => c.engine.name === method);
      const record = records.find((r) => r.method === method);
      return record === undefined || record.outcome === 'failed' ? '' :
        this.search.outcome.resume?.exhausted[k] ? 'Its space was exhausted' : 'Its share of the limit ran out';
    };
    const trialsNote = (method: string) => plan.strategy === 'equal' ? shareNote(method) :
      (candidateOf(method)?.space ?? []).length === 0 ? NO_SETTINGS : eliminated(method);
    const tooltips: GridTooltips = {
      headers: {
        [METHOD]: `The method, ranked by ${cautious}, and, in the cell's tooltip, its found settings and the space ` +
          'searched.',
        [score]: `${METRIC_DESCRIPTIONS[metric]} Of the found model, ` + (isHoldOut ? 'on the hold out of the ' +
          'search rows.' : 'by cross-validation on the search rows, pooled over the folds.'),
        'SE': 'The standard error of the metric over the folds: a difference within it is noise.',
        [cautious]: `${label} ${cautiousPhrase(metric)} ` +
          `${isHoldOut ? '(0 on a hold out: one score)' : 'over the folds'}: a cautious estimate of ${label}. ` +
          `The model with the ${highest} value is chosen.`,
        [TRIALS]: 'Every trial of the method, pruned and failed ones included.',
      },
      cells: {
        [METHOD]: (row) => {
          const {method, model, failure, record} = rows[row];
          const round = eliminated(method);
          const head = failure !== undefined ? [failure] : record !== undefined ? [SearchResults.reasonOf(record)] :
            model === undefined ? [] : [...Object.entries(model.leader.hyperparameters).map(([n, v]) => `${n}: ${v}`),
              ...(model.leader.note === undefined ? [] : [model.leader.note])];
          return [...head, ...(round === '' ? [] : [round]), ...SearchResults.spaceLines(candidateOf(method))]
            .join('\n');
        },
        [TRIALS]: (row) => trialsNote(rows[row].method),
      },
    };
    return this.modelsGrid(frame, tooltips, (row) => rows[row]?.model, (row) => rows[row]?.model === undefined);
  }

  /** A grid of found models in a fixed order: a row [isGreyed] in grey, and a click on a model's row restoring its run
   * (the current row stays on the shown model's). */
  private modelsGrid(frame: DG.DataFrame, tooltips: GridTooltips, modelOf: (row: number) => FoundModel | undefined,
    isGreyed: (row: number) => boolean): DG.Grid {
    const grid = pickableGrid(frame, tooltips, (row) => {
      const model = row === null ? undefined : modelOf(row);
      if (model !== undefined)
        this.onRestore(model.run);
      this.setCurrent(this.currentRun);
    }, {isFixed: true});
    grid.onCellPrepare((cell) => {
      const row = cell.isTableCell ? cell.tableRowIndex : null;
      if (row !== null && isGreyed(row))
        cell.style.textColor = cssColor('--grey-3');
    });
    return grid;
  }

  /** The chart of the found models' data ({@link chartKindOf}); null when none has chart data. */
  private buildChart(): DG.Viewer | null {
    const kind = SearchResults.chartKindOf(this.search);
    return kind === 'rec' ? this.recChart() : kind === 'heat' ? this.heatMap() :
      this.search.models.some((m) => m.chart.roc !== undefined) ? this.rocChart() : null;
  }

  /** `<Method> (<metric> <value>)`, the value to three decimals, `—` without one: a curve's label. */
  private static curveLabel(model: FoundModel, metric: string, value: number | undefined): string {
    return `${model.leader.method} (${metric} ${value === undefined ? '—' : value.toFixed(3)})`;
  }

  /** One ROC curve per found model with one, labelled `<Method> (AUC <x>)` (the run's) by AUC descending, each in its
   * colour, with the dashed diagonal. */
  private rocChart(): DG.Viewer {
    const curves = this.search.models.flatMap((m) => m.chart.roc === undefined ? [] : [{model: m, roc: m.chart.roc,
      auc: m.run.metrics?.validation.auc}]);
    curves.sort((a, b) => (b.auc ?? -Infinity) - (a.auc ?? -Infinity));
    const labels = curves.map((c) => SearchResults.curveLabel(c.model, 'AUC', c.auc));
    const [rowLabels, fpr, tpr, thresholds, order]: [string[], number[], number[], number[], number[]] =
      [[], [], [], [], []];
    const shown: Curve[] = [];
    for (const [k, c] of curves.entries()) {
      const start = order.length;
      for (let i = 0; i < c.roc.fpr.length; i++) {
        rowLabels.push(labels[k]);
        fpr.push(c.roc.fpr[i]);
        tpr.push(c.roc.tpr[i]);
        thresholds.push(c.roc.threshold[i]);
        order.push(order.length);
      }
      shown.push({label: labels[k], model: c.model, rows: [start, order.length]});
    }
    const model = textColumn(MODEL, rowLabels);
    this.setCurves(model, shown);
    const frame = DG.DataFrame.fromColumns([model, numberColumn(FPR, fpr), numberColumn(RECALL, tpr),
      numberColumn(THRESHOLD, thresholds), intColumn(ORDER, order)]);
    frame.meta.formulaLines.addLine({title: BASELINE, formula: `\${${RECALL}} = \${${FPR}}`, width: 1,
      style: 'dashed', min: 0, max: 1});
    return this.curvesPlot(frame, FPR, RECALL);
  }

  /** [model]'s categories in the order of [curves], each in its model's colour, kept for {@link highlight}. */
  private setCurves(model: DG.Column, curves: Curve[]): void {
    const colors = new Map(curves.map((c) => [c.label, c.model.color]));
    model.setCategoryOrder(curves.map((c) => c.label));
    model.meta.colors.setCategorical(Object.fromEntries(colors));
    this.curves = {model, colors, labels: new Map(curves.map((c) => [c.model.run, c.label])),
      rows: new Map(curves.map((c) => [c.model.run, c.rows]))};
  }

  /** One REC curve per found model, labelled `<Method> (MAE <x>)` (the run's) by MAE ascending, each in its colour,
   * and the mean model's in dashed grey segments; a row's tooltip lists every model's share at its tolerance,
   * `<Method> (<x>%)`. */
  private recChart(): DG.Viewer {
    const found = this.search.models.flatMap((m) => m.chart.errors === undefined ? [] :
      [{model: m, errors: m.chart.errors, mae: m.run.metrics?.validation.mae}]);
    found.sort((a, b) => (a.mae ?? Infinity) - (b.mae ?? Infinity));
    const mean = this.search.meanErrors ?? new Float64Array(0);
    const {tolerances, shares, mean: meanShares} = recCurves(found.map((f) => f.errors), mean);
    const labels = found.map((f) => SearchResults.curveLabel(f.model, METRIC_LABELS.mae, f.mae));
    const percent = (share: number) => (100 * share).toFixed(1);
    const atTolerance = Array.from(tolerances, (t, j) => `Within ${t.toFixed(3)}: ` + [
      ...found.map((f, k) => `${f.model.leader.method} (${percent(shares[k][j])}%)`),
      ...(mean.length === 0 ? [] : [`${MEAN_MODEL} (${percent(meanShares[j])}%)`])].join(', '));
    const n = tolerances.length;
    const curveRows = found.length * n;
    // Two anchor rows, (0, 0) and (the axis end, 100), make the columns' ranges, and so the axes, 0-100 without a
    // custom range; filtered out for good, they are never drawn or hovered and add no legend entry (the first label).
    const model = textColumn(MODEL, [...labels.flatMap((l) => Array<string>(n).fill(l)), labels[0], labels[0]]);
    this.setCurves(model, found.map((f, k) => ({label: labels[k], model: f.model, rows: [k * n, (k + 1) * n]})));
    const frame = DG.DataFrame.fromColumns([model,
      numberColumn(TOLERANCE, [...found.flatMap(() => Array.from(tolerances)), 0, tolerances[n - 1] ?? 0]),
      numberColumn(WITHIN, [...shares.flatMap((s) => Array.from(s, (v) => 100 * v)), 0, 100]),
      textColumn(AT_TOLERANCE, [...found.flatMap(() => atTolerance), '', '']),
      intColumn(ORDER, Array.from({length: curveRows + 2}, (_, i) => i)),
    ]);
    this.curveRows = curveRows;
    frame.filter.init((i) => i < curveRows);
    this.subs.push(frame.onRowsFiltering.subscribe(() => {
      for (let i = curveRows; i < frame.rowCount; i++)
        frame.filter.set(i, false, false);
    }));
    if (mean.length > 0)
      SearchResults.addMeanModel(frame, tolerances, meanShares);
    const viewer = this.curvesPlot(frame, TOLERANCE, WITHIN);
    viewer.setOptions({showTooltip: 'show custom tooltip', rowTooltip: AT_TOLERANCE, dataValues: 'Do not add'});
    return viewer;
  }

  /** The mean model's REC curve as dashed grey formula-line segments over about {@link MEAN_SEGMENTS} of the shared
   * tolerances; only the segment at {@link MEAN_LABEL_AT} of the X range carries the `Mean model` label (a blank title
   * draws none). */
  static addMeanModel(frame: DG.DataFrame, tolerances: Float64Array, shares: Float64Array): void {
    const last = tolerances.length - 1;
    const color = DG.Color.toHtml(DG.Color.gray);
    const steps = Math.min(MEAN_SEGMENTS, last);
    const labelX = tolerances[0] + MEAN_LABEL_AT * (tolerances[last] - tolerances[0]);
    let isLabelled = false;
    for (let s = 0; s < steps; s++) {
      const [a, b] = [Math.round(s * last / steps), Math.round((s + 1) * last / steps)];
      const [x0, x1, y0, y1] = [tolerances[a], tolerances[b], 100 * shares[a], 100 * shares[b]];
      if (x1 <= x0)
        continue;
      const slope = (y1 - y0) / (x1 - x0);
      const isLabel: boolean = !isLabelled && x1 >= labelX;
      isLabelled ||= isLabel;
      frame.meta.formulaLines.addLine({title: isLabel ? MEAN_MODEL : ' ', color, width: 1, style: 'dashed',
        min: x0, max: x1, showOnTooltip: false,
        formula: `\${${WITHIN}} = ${y0.toFixed(6)} + ${slope.toFixed(9)} * (\${${TOLERANCE}} - ${x0.toFixed(9)})`});
    }
  }

  /** A scatter plot of [frame]'s curves ({@link setCurves}), [x] against [y] in the look of the Results' ROC Curve
   * ({@link CURVE_LOOK}, one-pixel dots), one line per model in the order of its points, the legend of the models
   * docked below the plot at its full width (a corner legend is capped at 40% of the plot's width and cuts long
   * labels), its hover followed ({@link highlight}) and its height fitted to the legend ({@link fitToLegend}). The
   * axes span the columns' ranges, so a filter of the frame hides curves without moving them. */
  private curvesPlot(frame: DG.DataFrame, x: string, y: string): DG.Viewer {
    const viewer = DG.Viewer.scatterPlot(frame, {xColumnName: x, yColumnName: y, colorColumnName: MODEL,
      linesOrderColumnName: ORDER, ...CURVE_LOOK, markerType: DG.MARKER_TYPE.DOT, legendVisibility: 'Always',
      legendPosition: 'Bottom', zoomAndFilter: 'no action'});
    viewer.root.classList.add('forge-search-results-plot');
    viewer.root.style.height = `${PLOT_HEIGHT}px`;
    const model = frame.getCol(MODEL);
    const runOf = new Map([...this.curves?.labels ?? []].map(([run, label]) => [label, run]));
    this.followHover(frame, (row) => {
      const label = model.get(row);
      return typeof label === 'string' ? runOf.get(label) : undefined;
    }, true);
    this.fitToLegend(viewer);
    return viewer;
  }

  /** The platform's blue-white-red linear scheme (the correlation plot's and the grid's default), red the best. */
  private static schemeOf(isLowerBetter: boolean): number[] {
    const scheme = [DG.Color.blue, DG.Color.white, DG.Color.red];
    return isLowerBetter ? scheme.reverse() : scheme;
  }

  /** `Colours: <min> (blue) - <max> (red), red is better.`, the ends swapped for a lower-is-better metric. */
  private static scaleNote(min: number, max: number, isLowerBetter: boolean): string {
    const [low, high] = isLowerBetter ? ['red', 'blue'] : ['blue', 'red'];
    return `Colours: ${min.toFixed(3)} (${low}) - ${max.toFixed(3)} (${high}), red is better.`;
  }

  /** The heat map of the search metric split by class: a row per found model in the Leaderboard's order (Method, the
   * metric), a column per class by rows, most first, of the cell metric on one shared scale ({@link schemeOf}). The
   * header tooltips say how the cells make the metric, the rows the values come from and the scale. */
  private heatMap(): DG.Viewer {
    const {plan} = this.search;
    const {metric} = plan;
    const split = this.search.models.flatMap((m) => m.chart.breakdown === undefined ? [] :
      [{model: m, breakdown: m.chart.breakdown}]);
    const models = split.map((s) => s.model);
    const breakdowns = split.map((s) => s.breakdown);
    this.heatRows.push(...models);
    const seen = new Set<string>();
    const classes: {label: string; rows: number}[] = [];
    for (const b of breakdowns) {
      for (const c of b.cells) {
        if (seen.has(c.label))
          continue;
        seen.add(c.label);
        classes.push({label: c.label, rows: c.rows});
      }
    }
    classes.sort((a, b) => b.rows - a.rows);
    const cellMetric = breakdowns[0]?.cellMetric ?? 'sensitivity';
    const isLowerBetter = directionOf(cellMetric) === -1;
    const cellMaps = breakdowns.map((b) => {
      const cells = new Map<string, ClassCell>();
      for (const c of b.cells) {
        if (!cells.has(c.label))
          cells.set(c.label, c);
      }
      return cells;
    });
    const cellOf = (row: number, label: string) => cellMaps[row]?.get(label);
    const values = breakdowns.flatMap((b) => b.cells.map((c) => c.value)).filter((v): v is number => v !== undefined);
    const [min, max] = values.length === 0 ? [0, 1] : [Math.min(...values), Math.max(...values)];
    const main = METRIC_LABELS[metric];
    const columnName = (label: string) => label === main || label === METHOD ? `${label} ` : label;
    const classColumns = classes.map(({label}) => {
      const col = numberColumn(columnName(label), models.map((_, i) => cellOf(i, label)?.value ?? null));
      col.meta.colors.setLinear(SearchResults.schemeOf(isLowerBetter), {min, max});
      return col;
    });
    const frame = DG.DataFrame.fromColumns([textColumn(METHOD, models.map((m) => m.leader.method)),
      numberColumn(main, models.map((m) => m.run.metrics?.validation[metric] ?? null)), ...classColumns]);
    const cellLabel = cellLabelOf(cellMetric);
    const validation = plan.request.validation;
    const total = classes.reduce((n, c) => n + c.rows, 0);
    const source = validation.scheme === 'holdout' ? `On the hold out (${total} rows)` :
      `On the validation rows: out-of-fold predictions of ${validation.folds}-fold CV`;
    const headers: {[column: string]: string} = {[METHOD]: 'The found model\'s method.',
      [main]: `${METRIC_DESCRIPTIONS[metric]} The model's value. ${cellsNote(metric)} ${source}.`};
    const scale = SearchResults.scaleNote(min, max, isLowerBetter);
    const cells: GridTooltips['cells'] = {};
    for (const {label, rows} of classes) {
      headers[columnName(label)] = `${cellLabel} of ${label} (n = ${rows}). ${scale}`;
      cells[columnName(label)] = (row) => {
        const cell = cellOf(row, label);
        if (cell?.value === undefined)
          return `${label}: no value`;
        const confused = cell.confusedWith === undefined ? '' :
          `; most often confused with ${cell.confusedWith.label} (${cell.confusedWith.rows})`;
        return `${cellLabel} ${cell.value.toFixed(3)}: ${cell.correct} of ${cell.rows} correct${confused}`;
      };
    }
    const grid = this.modelsGrid(frame, {headers, cells}, (row) => models[row], () => false);
    grid.props.frozenColumns = 2;
    SearchResults.narrowHeader(grid, main);
    return grid;
  }

  /** [grid]'s column [name] as wide as its header's words, split over two lines when that narrows it, or its values,
   * whichever is wider, plus the platform's header padding; a two-line header makes the header row two lines tall. */
  private static narrowHeader(grid: DG.Grid, name: string): void {
    const column = grid.columns.byName(name);
    SearchResults.measureContext ??= ui.canvas().getContext('2d');
    const context = SearchResults.measureContext;
    if (column === null || context === null)
      return;
    const widthOf = (text: string, font: string) => {
      context.font = font;
      return context.measureText(text).width;
    };
    const headerWidth = (text: string) => widthOf(text, grid.props.colHeaderFont);
    const words = name.split(' ');
    const twoLines = Math.min(...words.slice(1).map((_, k) => Math.max(headerWidth(words.slice(0, k + 1).join(' ')),
      headerWidth(words.slice(k + 1).join(' ')))));
    const oneLine = headerWidth(name);
    const isTwoLines = twoLines < oneLine;
    const col = grid.dataFrame.getCol(name);
    const raw = col.getRawData();
    const values = Math.max(...Array.from({length: col.length}, (_, i) =>
      widthOf(col.isNone(i) ? '' : raw[i].toFixed(3), grid.props.defaultCellFont)));
    column.width = Math.ceil(Math.max(isTwoLines ? twoLines : oneLine, values) + HEADER_PADDING);
    if (isTwoLines)
      grid.props.colHeaderHeight = 2 * HEADER_LINE_HEIGHT;
  }

  /** Why a method has no leader: its first error, or the budget that abandoned or never started its trials. */
  private static reasonOf(record: CandidateRecord): string {
    return record.outcome === 'failed' ? `No completed trial: ${record.note}` : record.outcome === 'abandoned' ?
      'Abandoned: the budget ran out' : 'Not started: the budget ran out';
  }

  /** `Searched: <dimension>, ...` and, when some are, `Pinned: <setting>, ...` of [candidate]; nothing without a
   * space. */
  private static spaceLines(candidate: SearchCandidate | undefined): string[] {
    const space = candidate?.space;
    if (space === undefined)
      return [];
    const searched = space.map((d) => d.type === 'categorical' ? `${d.name} (${(d.choices ?? []).join(', ')})` :
      `${d.name} ${d.low}–${d.high}`);
    const pinned = candidate?.pinned ?? [];
    return [`Searched: ${searched.length > 0 ? searched.join(', ') : 'nothing'}`,
      ...(pinned.length > 0 ? [`Pinned: ${pinned.join(', ')}`] : [])];
  }
}
