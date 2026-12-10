import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {textColumn} from '../columns';
import {visibleHyperparametersOf} from '../engines/engine';
import {defaultMetricOf, METRIC_DESCRIPTIONS, METRIC_IDS, METRIC_LABELS, MetricId, metricOfLabel, roundTo3}
  from '../metrics/metrics';
import {ESTIMATED_COUNTS, Quality, QUALITY_COLORS, QUALITY_LABELS, QualityColor, qualityRows, qualityText}
  from '../metrics/quality';
import {KeptOwner} from '../training/kept-models';
import {ValidationSettings} from '../training/k-fold';
import {directionOf} from '../training/search';
import {runQualityOf} from '../training/stored-quality';
import {ButtonGate} from './button-gate';
import {CollapsibleGroup} from './collapsible-group';
import {GridTooltips, numberColumn, readOnlyGrid} from './data-grid';
import {metricIdsOf, valueColumns} from './metrics-table';
import {richTooltip} from './rich-tooltip';
import {isSameModel, SessionRun} from './runs-panel';
import {TuneSettings, TuneStatus} from './tune-settings';

const GROUP = 'Compared models';
const ADD_TOOLTIP = 'Add the model to the comparison';
const NO_MODEL = 'Train a model first.';
const NOT_TRAINED = 'Not trained';
const IN_COMPARISON = 'The model is already in the comparison.';
const REMOVE_ITEM = 'Remove from the comparison';
const RANK_TOOLTIP = 'The metric the trained models are ranked by.';
const SETTINGS_KINDS: Record<TuneStatus, string> = {'Default': 'Default settings',
  'Customized': 'Customized settings', 'Auto-tuned': 'Auto-tuned settings'};
const AUTO_TUNED_MODEL = 'Auto-tuned model';
const NO_SETTINGS = 'This method has no settings.';
const COLOR_CLASSES: Record<QualityColor, string> = {good: 'forge-card-ok', warn: 'forge-card-warn',
  bad: 'forge-card-bad'};
const MODEL = 'Model';
const QUALITY = 'Quality';
const SCORE = 'Score';
const HEADERS: {[column: string]: string} = {
  [MODEL]: 'The method. Hover a name for its settings. Right-click a row to remove it.',
  [QUALITY]: 'How far the model can be trusted on new data.'};
const MAX_MODEL_ROWS = 10;
const QUALITY_WIDTH = 110;
const VALUE_WIDTH = 90;
const MIN_MODEL_WIDTH = 60;
const QUALITY_FONT = '500 13px "Roboto"';
const BEST_FONT = 'bold 13px "Roboto"';

/** A setting of a run's method as **Method settings** lists it. */
export interface MethodSetting {
  caption: string;
  value: string;
  /** The setting's Manual input tooltip; '' without one. */
  description: string;
}

/** A model of the comparison: the current model or a grid row's. */
interface Entry {
  run: SessionRun;
  key: string;
  metricIds: MetricId[];
}

/** A row of the grid of the compared models. */
export interface ModelRow {
  run: SessionRun;
  /** The current model's row: the grid's current row. */
  isCurrentModel: boolean;
  isBest: boolean;
  quality: Quality | undefined;
}

/** The **Compared models** group (Rank by and a grid of the models added with "+", ranked by the chosen metric), the
 * ribbon's "+" and the heading of the current model. The owner of their kept models: the current model's and the
 * **Best** ones' are protected. */
export class ModelCards implements KeptOwner<SessionRun> {
  /** The ribbon's "+": adds the current model to the grid. */
  readonly addButton: HTMLElement;
  /** The current model's method and verdict above the results, or the selected method and `Not trained` while the
   * results show a hint; hidden without either. */
  readonly heading = ui.divH([], 'forge-model-heading');
  readonly rankBy: DG.ChoiceInput<string | null>;
  readonly group: CollapsibleGroup;
  readonly grid: DG.Grid;
  private readonly addGate: ButtonGate;
  private readonly gridHost: HTMLDivElement;
  private readonly tooltips: GridTooltips = {headers: {...HEADERS}, cells: {}};
  private currentEntry: Entry | undefined;
  /** A model was added: the group expanded at the first one and keeps the user's state since. */
  private isAdded = false;
  private pinnedEntries: Entry[] = [];
  private shownRows: ModelRow[] = [];
  private key: string | undefined;
  /** The form's result is the shown model: "+" may add it. */
  private canAdd = false;
  /** The selected method's name with its grey status while the results show no model; null while they show one. */
  private notTrainedHeading: {name: string; status: string} | null = null;
  private metric: MetricId | undefined;
  private isMetricChosen = false;
  private static qualityColors: Record<QualityColor, number> | undefined;

  /** [onRestore] gets a clicked row's run; [onDropped] the runs that leave the comparison and stop being current, whose
   * kept models go. */
  constructor(private readonly onRestore: (run: SessionRun) => void,
    private readonly onDropped: (...runs: SessionRun[]) => void) {
    this.rankBy = ui.input.choice<string | null>('Rank by', {items: [], value: null, nullable: false,
      tooltipText: RANK_TOOLTIP, onValueChanged: (label) => {
        this.metric = metricOfLabel(label);
        this.isMetricChosen = true;
        this.render();
      }});
    this.grid = readOnlyGrid(DG.DataFrame.create(0), this.tooltips, MAX_MODEL_ROWS);
    const props = this.grid.props;
    props.showCurrentRowIndicator = true;
    props.allowChangeCurrentObject = false;
    props.allowSorting = false;
    props.allowRowSelection = false;
    props.allowBlockSelection = false;
    props.allowColSelection = false;
    props.allowColReordering = false;
    props.allowColResizing = false;
    props.showColumnGridlines = false;
    props.showCurrentCellOutline = false;
    props.showContextMenu = false;
    props.allowContentPanning = false;
    this.gridHost = ui.div([this.grid.root], 'forge-cards-grid');
    this.group = new CollapsibleGroup(GROUP, [this.rankBy.root, this.gridHost], false);
    ui.setDisplay(this.group.root, false);
    this.addButton = ui.icons.add(() => this.addCurrent());
    this.addButton.classList.add('forge-ribbon-add');
    this.addGate = new ButtonGate(this.addButton, () => this.addBlocker(), ADD_TOOLTIP);
    ui.setDisplay(this.heading, false);
    this.addGate.update();
    this.grid.onCellPrepare((cell) => this.prepareCell(cell));
    this.grid.sub(this.grid.onCellClick.subscribe((cell) => {
      const row = cell.isTableCell ? cell.tableRowIndex : null;
      if (row !== null)
        this.clickRow(row);
    }));
    this.grid.sub(ui.onSizeChanged(this.grid.root).subscribe(() => this.fitModelColumn()));
    this.grid.root.addEventListener('contextmenu', (e) => this.showRowMenu(e));
  }

  get current(): SessionRun | undefined {
    return this.currentEntry?.run;
  }

  /** The name the heading shows with a grey status (`Not trained`, ...); null while it shows the current model. */
  get notTrained(): string | null {
    return this.notTrainedHeading?.name ?? null;
  }

  /** The runs of the grid's rows, newest added first. */
  get pinned(): SessionRun[] {
    return this.pinnedEntries.map((e) => e.run);
  }

  /** The grid's rows in its order. */
  get rows(): ModelRow[] {
    return [...this.shownRows];
  }

  /** The data a run or the form trains on: the target, the validation scheme with its folds or test fraction,
   * stratified, shuffle, and the seed when shuffled. */
  static keyOf(targetName: string, {scheme, folds, testFraction, stratified, shuffle}: ValidationSettings,
    seed: number): string {
    return JSON.stringify([targetName, scheme, scheme === 'holdout' ? testFraction : folds, stratified, shuffle,
      shuffle ? seed : null]);
  }

  /** Makes [run] the current model, in place of the previous one. */
  setCurrent(run: SessionRun): void {
    const previous = this.currentEntry?.run;
    this.currentEntry = ModelCards.entryOf(run);
    this.render();
    if (previous !== undefined)
      this.dropIfUnlisted(previous);
  }

  /** Adds [run] to the grid as a row; nothing while a row has its model. The first added model expands the group. */
  pin(run: SessionRun): void {
    if (this.pinnedEntries.some((e) => isSameModel(e.run, run)))
      return;
    this.pinnedEntries.unshift(ModelCards.entryOf(run));
    if (!this.isAdded) {
      this.isAdded = true;
      this.group.setExpanded(true);
    }
    this.render();
  }

  /** Removes the row of [run]. */
  unpin(run: SessionRun): void {
    const index = this.pinnedEntries.findIndex((e) => e.run === run);
    if (index < 0)
      return;
    this.pinnedEntries.splice(index, 1);
    this.render();
    this.dropIfUnlisted(run);
  }

  /** Shows [run] in the row of [previous], in its place: the row follows the model it holds. */
  replacePinned(previous: SessionRun, run: SessionRun): void {
    const index = this.pinnedEntries.findIndex((e) => e.run === previous);
    if (index < 0)
      return;
    this.pinnedEntries[index] = ModelCards.entryOf(run);
    this.render();
    this.dropIfUnlisted(previous);
  }

  /** The current model's run, in the grid or not, or the run of a row **Best** marks. */
  isProtected(run: SessionRun): boolean {
    return this.currentEntry?.run === run || this.shownRows.some((r) => r.isBest && r.run === run);
  }

  /** Shows the current model and the rows trained on [key], the form's data ({@link keyOf}), and hides the others;
   * undefined hides all. [canAdd]: the form's result is the shown model (Save's rule), so "+" may add it. */
  update(key: string | undefined, canAdd: boolean): void {
    const isKeyChanged = key !== this.key;
    if (!isKeyChanged && canAdd === this.canAdd)
      return;
    this.key = key;
    this.canAdd = canAdd;
    if (isKeyChanged)
      this.render();
    else
      this.addGate.update();
  }

  /** The heading shows [name] (the selected method) with the grey [status] while the results show no model; null shows
   * the current model again. */
  setNotTrained(name: string | null, status: string = NOT_TRAINED): void {
    const heading = this.notTrainedHeading;
    if (name === (heading?.name ?? null) && (name === null || status === heading?.status))
      return;
    this.notTrainedHeading = name === null ? null : {name, status};
    this.renderHeading();
  }

  /** Forgets the current model and removes every row: a Table change starts a new list. */
  clear(): void {
    const runs = this.entries().map((e) => e.run);
    this.currentEntry = undefined;
    this.pinnedEntries = [];
    this.render();
    this.onDropped(...new Set(runs));
  }

  /** Restores the model of the grid's [row]; the grid's current row stays on the current model's row. */
  clickRow(row: number): void {
    const r = this.shownRows[row];
    if (r === undefined)
      return;
    this.onRestore(r.run);
    this.grid.dataFrame.currentRowIdx = this.currentModelRow();
  }

  /** Removes the grid's [row] from the comparison. */
  removeRow(row: number): void {
    const r = this.shownRows[row];
    if (r !== undefined)
      this.unpin(r.run);
  }

  /** For each of [values] (undefined for a model without the value), whether it is at the best value as shown
   * ([direction] 1 the highest, -1 the lowest), ties included; none for fewer than two values. */
  static bestMarks(values: (number | undefined)[], direction: 1 | -1): boolean[] {
    const rounded = values.map((v) => v === undefined ? undefined : roundTo3(v));
    const defined = rounded.filter((v): v is number => v !== undefined);
    if (values.length < 2 || defined.length === 0)
      return values.map(() => false);
    const best = direction === 1 ? Math.max(...defined) : Math.min(...defined);
    return rounded.map((v) => v === best);
  }

  /** How [run]'s settings were chosen: `Default settings`, `Customized settings`, `Auto-tuned settings`, or
   * `Auto-tuned model` for the winner of a Find best model search over two methods or more. */
  static kindLine({settingsStatus, search}: Pick<SessionRun, 'settingsStatus' | 'search'>): string {
    return settingsStatus === 'Auto-tuned' && search?.mode === 'best' && (search.methods?.length ?? 0) > 1 ?
      AUTO_TUNED_MODEL : SETTINGS_KINDS[settingsStatus];
  }

  /** Every visible setting of [run] with its caption, value and description (its Manual input's tooltip); none for a
   * method without settings. */
  static settingsOf({engine, hyperparameters}: Pick<SessionRun, 'engine' | 'hyperparameters'>): MethodSetting[] {
    return visibleHyperparametersOf(engine).map((p) => ({caption: ModelCards.captionOf(p),
      value: String(hyperparameters[p.name] ?? ''), description: p.description ?? ''}));
  }

  /** [settings] as a name-value table, one pair a row, each name and value with its description as the tooltip. */
  static settingsTable(settings: MethodSetting[]): HTMLTableElement {
    const described = (setting: MethodSetting, text: string) => {
      const element = ui.span([text]);
      if (setting.description !== '')
        ui.tooltip.bind(element, setting.description);
      return element;
    };
    const table = ui.table(settings, (s) => [described(s, s.caption), described(s, s.value)]);
    table.classList.add('forge-settings-table');
    return table;
  }

  /** Whether [run]'s method has a visible setting; false without a run. */
  static hasSettings(run: Pick<SessionRun, 'engine'> | undefined): boolean {
    return run !== undefined && visibleHyperparametersOf(run.engine).length > 0;
  }

  /** The kind {@link kindLine} the model tooltip of a row shows; none for a method without settings. */
  static headKind(run: Pick<SessionRun, 'engine' | 'settingsStatus' | 'search'>): string | undefined {
    return ModelCards.hasSettings(run) ? ModelCards.kindLine(run) : undefined;
  }

  /** Every metric of [run] with its Train and Validation values (never the Test of a search with a hold out), the row
   * of [metric] highlighted. */
  static metricsTooltip(run: SessionRun, metric: MetricId): HTMLElement {
    if (run.metrics === undefined)
      return ui.divText('No metrics');
    const columns = valueColumns({metrics: run.metrics}).filter(([column]) => column !== 'Test');
    const ids = metricIdsOf({metrics: run.metrics});
    const table = ui.table(ids, (id) => [METRIC_LABELS[id], ...columns.map(([, v]) => v[id]?.toFixed(3) ?? '')],
      ['Metric', ...columns.map(([column]) => column)]);
    table.classList.add('forge-card-tip-table');
    if (ids.includes(metric))
      table.rows[ids.indexOf(metric) + 1].classList.add('forge-card-tip-selected');
    return table;
  }

  /** The quality of [run]: the state's mark and word in its colour, its text, then, unless [isShort], the table of its
   * values under the primary metric's label (the judged split's row bold), the rows' notes and, in grey, a note when
   * the counts are estimated; null without a quality. */
  static statusTooltip(run: SessionRun, isShort = false): HTMLElement | null {
    const quality = ModelCards.qualityOfRun(run);
    if (quality === undefined)
      return null;
    const head = [ui.divH(ModelCards.stateMark(quality),
      `forge-quality-tip-state ${COLOR_CLASSES[QUALITY_COLORS[quality.state]]}`), ui.divText(qualityText(quality))];
    if (isShort)
      return ui.divV(head, 'forge-tooltip forge-quality-tip');
    const all = qualityRows(quality);
    const rows = all.filter((row) => row.note === undefined);
    const table = ui.table(rows, (row) => [row.caption, row.value], [METRIC_LABELS[quality.metric], '']);
    table.classList.add('forge-card-tip-table', 'forge-card-status-tip-table');
    for (const [i, row] of rows.entries()) {
      if (row.isJudged)
        table.rows[i + 1].classList.add('forge-card-tip-selected');
    }
    const notes = all.flatMap((row) => row.note === undefined ? [] : [ui.divText(row.note)]);
    const estimated = quality.isEstimated ? [ui.divText(ESTIMATED_COUNTS, 'forge-tooltip-minor')] : [];
    return ui.divV([...head, table, ...notes, ...estimated], 'forge-tooltip forge-quality-tip');
  }

  /** The state's mark (a check for a green state, else `!`) and its word. */
  private static stateMark(quality: Quality): HTMLElement[] {
    return [ui.div([QUALITY_COLORS[quality.state] === 'good' ? ui.iconFA('check') : ui.span(['!'])], 'forge-card-mark'),
      ui.span([QUALITY_LABELS[quality.state]])];
  }

  private entries(): Entry[] {
    return [...(this.currentEntry === undefined ? [] : [this.currentEntry]), ...this.pinnedEntries];
  }

  /** The current model when it was trained on the form's data. */
  private shownCurrent(): Entry | undefined {
    return this.currentEntry?.key === this.key ? this.currentEntry : undefined;
  }

  /** Why the ribbon's "+" is disabled; null while it adds the current model. */
  private addBlocker(): string | null {
    const current = this.shownCurrent();
    return !this.canAdd || this.notTrainedHeading !== null || current === undefined ? NO_MODEL :
      this.pinnedEntries.some((e) => isSameModel(e.run, current.run)) ? IN_COMPARISON : null;
  }

  private addCurrent(): void {
    const current = this.shownCurrent();
    if (current !== undefined)
      this.pin(current.run);
  }

  /** The heading and the ribbon's "+" of the current model, or of the `Not trained` method. */
  private renderHeading(): void {
    this.showHeading(this.shownCurrent()?.run);
    this.addGate.update();
  }

  /** The heading: the untrained name with its grey status (`Not trained`, ...), else [run]'s method with
   * {@link headingTooltip} and its verdict with the short {@link statusTooltip}; hidden without either. */
  private showHeading(run: SessionRun | undefined): void {
    ui.empty(this.heading);
    const notTrained = this.notTrainedHeading;
    ui.setDisplay(this.heading, notTrained !== null || run !== undefined);
    if (notTrained !== null) {
      const status = ui.divH([ui.span([notTrained.status])], 'forge-card-status forge-card-none');
      status.dataset.forgeQuality = 'not-trained';
      this.heading.append(ui.h2(notTrained.name), status);
      return;
    }
    if (run === undefined)
      return;
    const name = ui.h2(run.engine.name);
    const status = ModelCards.statusOf(ModelCards.qualityOfRun(run));
    ui.tooltip.bind(name, () => ModelCards.headingTooltip(run));
    ui.tooltip.bind(status, () => ModelCards.statusTooltip(run, true));
    this.heading.append(name, status);
  }

  private dropIfUnlisted(run: SessionRun): void {
    if (!this.entries().some((e) => e.run === run))
      this.onDropped(run);
  }

  private static entryOf(run: SessionRun): Entry {
    return {run, key: ModelCards.keyOf(run.targetName, run.validation, run.seed),
      metricIds: run.metrics === undefined ? [] : metricIdsOf({metrics: run.metrics})};
  }

  /** Shows the heading and the ribbon's "+" of the current model, and the rows of the form's data with Rank by of their
   * metrics, their ranking and **Best**; the group only while it has a row. */
  private render(): void {
    this.shownRows = [];
    const current = this.shownCurrent();
    const listed = this.pinnedEntries.filter((e) => e.key === this.key);
    this.renderHeading();
    ui.setDisplay(this.group.root, listed.length > 0);
    if (listed.length === 0)
      return;
    const ids = METRIC_IDS.filter((id) => listed.some((e) => e.metricIds.includes(id)));
    if (!this.isMetricChosen || this.metric === undefined || !ids.includes(this.metric)) {
      this.isMetricChosen = false;
      this.metric = defaultMetricOf(ids, (current ?? listed[0]).run.search?.metric);
    }
    this.showRankBy(ids);
    const metric = this.metric;
    if (metric === undefined) {
      this.grid.dataFrame = DG.DataFrame.create(0);
      return;
    }
    const direction = directionOf(metric);
    const valueOf = (e: Entry) => {
      const v = e.run.metrics?.validation[metric];
      return v === undefined ? undefined : roundTo3(v);
    };
    const rank = (e: Entry) => {
      const v = valueOf(e);
      return v === undefined ? -Number.MAX_VALUE : direction * v;
    };
    const ranked = [...listed].sort((a, b) => rank(b) - rank(a));
    const marks = ModelCards.bestMarks(ranked.map(valueOf), direction);
    this.shownRows = ranked.map((e, i) => ({run: e.run,
      isCurrentModel: current !== undefined && isSameModel(e.run, current.run), isBest: marks[i],
      quality: ModelCards.qualityOfRun(e.run)}));
    this.fillGrid(metric);
  }

  /** Lists [ids] in **Rank by** with the chosen metric, without counting it as the user's pick. */
  private showRankBy(ids: MetricId[]): void {
    const labels = ids.map((id) => METRIC_LABELS[id]);
    TuneSettings.silently(this.rankBy, () => {
      if (labels.length !== this.rankBy.items.length || labels.some((l, i) => l !== this.rankBy.items[i])) {
        this.rankBy.items = labels;
        TuneSettings.describeMetricOptions(this.rankBy.input);
      }
      const label = this.metric === undefined ? null : METRIC_LABELS[this.metric];
      // A set while the input fires its own change (the user's pick) throws on the platform.
      if (this.rankBy.value !== label)
        this.rankBy.value = label;
    });
  }

  /** Fills the grid with the shown rows, already ranked, by [metric] in the Score column, and their tooltips. */
  private fillGrid(metric: MetricId): void {
    const rows = this.shownRows;
    const frame = DG.DataFrame.fromColumns([textColumn(MODEL, rows.map((r) => r.run.engine.name)),
      textColumn(QUALITY, rows.map((r) => ModelCards.qualityCellText(r.quality))),
      numberColumn(SCORE, rows.map((r) => r.run.metrics?.validation[metric] ?? null))]);
    frame.currentRowIdx = this.currentModelRow();
    this.grid.dataFrame = frame;
    for (const [name, width] of [[QUALITY, QUALITY_WIDTH], [SCORE, VALUE_WIDTH]] as const) {
      const col = this.grid.col(name);
      if (col !== null)
        col.width = width;
    }
    this.fitModelColumn();
    this.tooltips.headers = {...HEADERS, [SCORE]: richTooltip({title: METRIC_LABELS[metric],
      main: [ui.divText(METRIC_DESCRIPTIONS[metric])], minor: []})};
    const byRow = (tooltip: (r: ModelRow) => HTMLElement | null) => (row: number) => {
      const r = this.shownRows[row];
      return r === undefined ? null : tooltip(r);
    };
    this.tooltips.cells = {
      [MODEL]: byRow((r) => ModelCards.modelTooltip(r.run, r.isBest)),
      [QUALITY]: byRow((r) => ModelCards.statusTooltip(r.run)),
      [SCORE]: byRow((r) => ModelCards.metricsTooltip(r.run, metric)),
    };
  }

  /** The Quality cell's text: the state's mark (`✓` for a green state, else `!`) and word; '' without a quality. */
  private static qualityCellText(quality: Quality | undefined): string {
    return quality === undefined ? '' :
      `${QUALITY_COLORS[quality.state] === 'good' ? '✓' : '!'} ${QUALITY_LABELS[quality.state]}`;
  }

  /** The grid's row of the current model; -1 when none. */
  private currentModelRow(): number {
    return this.shownRows.findIndex((r) => r.isCurrentModel);
  }

  /** The Quality cell in its state's colour and weight; a **Best** value bold. */
  private prepareCell(cell: DG.GridCell): void {
    if (!cell.isTableCell)
      return;
    const row = cell.tableRowIndex;
    const r = row === null ? undefined : this.shownRows[row];
    if (r === undefined)
      return;
    const name = cell.tableColumn?.name;
    if (name === QUALITY && r.quality !== undefined) {
      cell.style.textColor = ModelCards.qualityColor(QUALITY_COLORS[r.quality.state]);
      cell.style.font = QUALITY_FONT;
    }
    if (name === SCORE && r.isBest)
      cell.style.font = BEST_FONT;
  }

  /** The canvas colour of a quality [color]: the verdict's colours. */
  private static qualityColor(color: QualityColor): number {
    if (ModelCards.qualityColors === undefined) {
      const style = getComputedStyle(document.documentElement);
      const token = (name: string) => DG.Color.fromHtml(style.getPropertyValue(name).trim());
      ModelCards.qualityColors = {good: token('--green-3'), warn: token('--orange-3'),
        bad: token('--forge-quality-bad')};
    }
    return ModelCards.qualityColors[color];
  }

  /** A row's menu with one item, **Remove from the comparison**; no menu off the rows, and never the browser's. */
  private showRowMenu(e: MouseEvent): void {
    e.preventDefault();
    e.stopPropagation();
    const box = this.grid.overlay.getBoundingClientRect();
    const cell = this.grid.hitTest(e.clientX - box.left, e.clientY - box.top);
    const row = cell !== null && cell.isTableCell ? cell.tableRowIndex : null;
    if (row === null || this.shownRows[row] === undefined)
      return;
    DG.Menu.popup().item(REMOVE_ITEM, () => this.removeRow(row)).show({causedBy: e});
  }

  /** Gives the Model column the width the Quality and the value columns leave, at least {@link MIN_MODEL_WIDTH}. */
  private fitModelColumn(): void {
    const width = this.grid.root.clientWidth;
    const col = this.grid.col(MODEL);
    if (width === 0 || col === null)
      return;
    const bar = this.grid.vertScroll.root;
    col.width = Math.max(MIN_MODEL_WIDTH, width - QUALITY_WIDTH - VALUE_WIDTH -
      (bar.style.display !== 'none' ? bar.offsetWidth : 0));
  }

  /** [run]'s method in bold with **Best** at the right when [isBest], its kind and its settings without their
   * descriptions; {@link NO_SETTINGS} for a method without settings. */
  private static modelTooltip(run: SessionRun, isBest: boolean): HTMLElement {
    const kind = ModelCards.headKind(run);
    const settings = ModelCards.settingsOf(run);
    return ui.divV([ui.divH([ui.span([run.engine.name], 'forge-tooltip-title'),
      ...(isBest ? [ui.span(['Best'], 'forge-card-best')] : [])], 'forge-cards-tip-head'),
    ui.divText(kind ?? NO_SETTINGS, 'forge-tooltip-minor'),
    ...(settings.length === 0 ? [] : [ModelCards.settingsTable(settings.map((s) => ({...s, description: ''})))])],
    'forge-tooltip forge-cards-tip');
  }

  /** The heading's tooltip of [run]'s method: its name in bold and its kind, or {@link NO_SETTINGS}. */
  private static headingTooltip(run: SessionRun): HTMLElement {
    return richTooltip({title: run.engine.name, main: [ui.divText(ModelCards.headKind(run) ?? NO_SETTINGS)],
      minor: []});
  }

  /** The quality of [run]'s record ({@link runQualityOf}); undefined without metrics or a quality. */
  static qualityOfRun({metrics, search}: Pick<SessionRun, 'metrics' | 'search'>): Quality | undefined {
    return runQualityOf(metrics, search);
  }

  /** A run's quality state ([quality], its {@link qualityOfRun}) in its colour; hidden without a quality. */
  static statusOf(quality: Quality | undefined): HTMLElement {
    const status = ui.divH(quality === undefined ? [] : ModelCards.stateMark(quality), 'forge-card-status');
    ui.setDisplay(status, quality !== undefined);
    if (quality !== undefined) {
      status.classList.add(COLOR_CLASSES[QUALITY_COLORS[quality.state]]);
      status.dataset.forgeQuality = quality.state;
    }
    return status;
  }

  private static captionOf(p: DG.Property): string {
    return DG.StringUtils.camelCaseToSentence(p.caption || p.name);
  }
}
