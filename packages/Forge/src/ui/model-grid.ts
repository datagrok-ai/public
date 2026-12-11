import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {textColumn} from '../columns';
import {METRIC_DESCRIPTIONS, METRIC_LABELS, MetricId} from '../metrics/metrics';
import {Quality, QUALITY_COLORS, QUALITY_LABELS, QualityColor} from '../metrics/quality';
import {cautiousPhrase, cautiousValue, compareCautious, directionOf} from '../training/search';
import {cssColor, GridTooltips, numberColumn, pickableGrid} from './data-grid';
import {richTooltip} from './rich-tooltip';
import {RunInfo} from './run-info';
import {isSameModel, SessionRun} from './runs-panel';

const MODEL = 'Model';
const QUALITY = 'Quality';
const SCORE = 'Score';
const HEADERS: {[column: string]: string} = {
  [MODEL]: 'The method. Hover a name for its settings. Right-click a row to remove it.',
  [QUALITY]: 'How far the model can be trusted on new data.'};
const NO_FOLD_SCORES = 'No fold scores: ordered by the value.';
// A Find over every installed method (17: EDA's 16 and Chemprop) fits with a few "+" rows.
export const MAX_MODEL_ROWS = 20;
const QUALITY_WIDTH = 110;
const VALUE_WIDTH = 90;
const MIN_MODEL_WIDTH = 60;
const QUALITY_FONT = '500 13px "Roboto"';
const BEST_FONT = 'bold 13px "Roboto"';
const REMOVE_ITEM = 'Remove from the comparison';
const FOUND_LINE = 'Found by the best model search';
const QUALITY_TOKENS: Record<QualityColor, string> = {good: '--green-3', warn: '--orange-3',
  bad: '--forge-quality-bad'};

/** A row of a grid of models. */
export interface ModelRow {
  run: SessionRun;
  /** The current model's row: the grid's current row. */
  isCurrentModel: boolean;
  isBest: boolean;
  quality: Quality | undefined;
  /** The Score: the validation value of the ranking metric; the order is by {@link ModelGrid.scoreOf}. */
  score: number | undefined;
  /** A row of the last best model search, not added with "+": the next Find replaces it. */
  isFound: boolean;
}

/** The grid of trained models (Model, Quality, Score: the metric's validation value) of **Compared models**: ranked by
 * the cautious value of the metric (its validation value less its standard error over the folds, plus it for a
 * minimized metric; ties by the method's name), **Best** bold on the first row of that order, the current model's row
 * current; a row click hands its run to
 * [onRestore]; a row's menu hands it to [onRemove]. */
export class ModelGrid {
  readonly grid: DG.Grid;
  readonly root: HTMLDivElement;
  private readonly tooltips: GridTooltips = {headers: {...HEADERS}, cells: {}};
  private shownRows: ModelRow[] = [];

  constructor(private readonly onRestore: (run: SessionRun) => void,
    private readonly onRemove: (run: SessionRun) => void) {
    this.grid = pickableGrid(DG.DataFrame.create(0), this.tooltips, (row) => {
      if (row !== null)
        this.clickRow(row);
    }, {maxRows: MAX_MODEL_ROWS, isFixed: true});
    const props = this.grid.props;
    props.allowBlockSelection = false;
    props.allowColSelection = false;
    props.allowColReordering = false;
    props.allowColResizing = false;
    props.showColumnGridlines = false;
    props.showCurrentCellOutline = false;
    props.showContextMenu = false;
    props.allowContentPanning = false;
    this.root = ui.div([this.grid.root], 'forge-cards-grid');
    this.grid.onCellPrepare((cell) => this.prepareCell(cell));
    this.grid.sub(ui.onSizeChanged(this.grid.root).subscribe(() => this.fitModelColumn()));
    this.grid.root.addEventListener('contextmenu', (e) => this.showRowMenu(e));
  }

  get rows(): ModelRow[] {
    return [...this.shownRows];
  }

  /** [run]'s cautious value of [metric]; the plain value without fold metrics; undefined without the value. */
  static scoreOf(run: SessionRun, metric: MetricId): number | undefined {
    return run.metrics === undefined ? undefined : cautiousValue(run.metrics.validation, run.foldMetrics, metric);
  }

  /** [runs] with their {@link scoreOf} [metric], ranked by it, the best first, ties by the method's name (the search's
   * `isCautiousBefore`, as `isRankedBefore` orders leaders), then as given; runs without the value last. */
  static ranked(runs: SessionRun[], metric: MetricId): {run: SessionRun; score: number | undefined}[] {
    const direction = directionOf(metric);
    return runs.map((run) => ({run, score: ModelGrid.scoreOf(run, metric)}))
      .sort(compareCautious(direction, ({run, score}) => ({value: score ?? -direction * Infinity,
        method: run.engine.name})));
  }

  /** Shows [runs] ranked by [metric] ({@link ranked}) with their validation values, **Best** on the first row only
   * (none for one row or without its value), the row of [current] current, the rows of [found] marked as found. */
  show(runs: SessionRun[], metric: MetricId, current: SessionRun | undefined, found: SessionRun[] = []): void {
    const ranked = ModelGrid.ranked(runs, metric);
    const hasBest = ranked.length > 1 && ranked[0].score !== undefined;
    this.shownRows = ranked.map(({run}, i) => ({run, isCurrentModel: current !== undefined && isSameModel(run, current),
      isBest: hasBest && i === 0, quality: RunInfo.qualityOfRun(run), score: run.metrics?.validation[metric],
      isFound: found.includes(run)}));
    this.fill(metric);
  }

  /** Restores the model of [row]; the grid's current row stays on the current model's row. */
  clickRow(row: number): void {
    const r = this.shownRows[row];
    if (r === undefined)
      return;
    this.onRestore(r.run);
    this.grid.dataFrame.currentRowIdx = this.currentModelRow();
  }

  removeRow(row: number): void {
    const r = this.shownRows[row];
    if (r !== undefined)
      this.onRemove(r.run);
  }

  clear(): void {
    this.shownRows = [];
    this.grid.dataFrame = DG.DataFrame.create(0);
  }

  /** Fills the grid with the shown rows, already ranked, the Score column and the tooltips. */
  private fill(metric: MetricId): void {
    const rows = this.shownRows;
    const frame = DG.DataFrame.fromColumns([textColumn(MODEL, rows.map((r) => r.run.engine.name)),
      textColumn(QUALITY, rows.map((r) => ModelGrid.qualityCellText(r.quality))),
      numberColumn(SCORE, rows.map((r) => r.score ?? null))]);
    frame.currentRowIdx = this.currentModelRow();
    this.grid.dataFrame = frame;
    for (const [name, width] of [[QUALITY, QUALITY_WIDTH], [SCORE, VALUE_WIDTH]] as const) {
      const col = this.grid.col(name);
      if (col !== null)
        col.width = width;
    }
    this.fitModelColumn();
    const label = METRIC_LABELS[metric];
    this.tooltips.headers = {...this.tooltips.headers, [SCORE]: richTooltip({title: label,
      main: [ui.divText(`The validation ${label}. Ordered by the value ${cautiousPhrase(metric)} over the folds: ` +
        'a cautious estimate; a model without fold scores by its value.'),
      ui.divText(METRIC_DESCRIPTIONS[metric])], minor: []})};
    const byRow = (tooltip: (r: ModelRow) => HTMLElement | null) => (row: number) => {
      const r = this.shownRows[row];
      return r === undefined ? null : tooltip(r);
    };
    this.tooltips.cells = {
      [MODEL]: byRow((r) => ModelGrid.modelTooltip(r.run, r.isBest, r.isFound)),
      [QUALITY]: byRow((r) => RunInfo.statusTooltip(r.run)),
      [SCORE]: byRow((r) => r.run.foldMetrics === undefined ?
        ui.divV([RunInfo.metricsTooltip(r.run, metric), ui.divText(NO_FOLD_SCORES, 'forge-tooltip-minor')]) :
        RunInfo.metricsTooltip(r.run, metric)),
    };
  }

  /** The Quality cell's text: the state's mark (`✓` for a green state, else `!`) and word; '' without a quality. */
  private static qualityCellText(quality: Quality | undefined): string {
    return quality === undefined ? '' :
      `${QUALITY_COLORS[quality.state] === 'good' ? '✓' : '!'} ${QUALITY_LABELS[quality.state]}`;
  }

  private currentModelRow(): number {
    return this.shownRows.findIndex((r) => r.isCurrentModel);
  }

  /** The Quality cell in its state's colour and weight; a **Best** Score bold. */
  private prepareCell(cell: DG.GridCell): void {
    if (!cell.isTableCell)
      return;
    const row = cell.tableRowIndex;
    const r = row === null ? undefined : this.shownRows[row];
    if (r === undefined)
      return;
    const name = cell.tableColumn?.name;
    if (name === QUALITY && r.quality !== undefined) {
      cell.style.textColor = ModelGrid.qualityColor(QUALITY_COLORS[r.quality.state]);
      cell.style.font = QUALITY_FONT;
    }
    if (name === SCORE && r.isBest)
      cell.style.font = BEST_FONT;
  }

  /** The canvas colour of a quality [color]: the verdict's colours. */
  private static qualityColor(color: QualityColor): number {
    return cssColor(QUALITY_TOKENS[color]);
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

  /** [run]'s method in bold with **Best** at the right when [isBest], its kind or, when [isFound], `Found by the best
   * model search` in its place, and its settings without their descriptions. */
  static modelTooltip(run: SessionRun, isBest: boolean, isFound: boolean): HTMLElement {
    const kind = RunInfo.headKind(run);
    const settings = RunInfo.settingsOf(run);
    return ui.divV([ui.divH([ui.span([run.engine.name], 'forge-tooltip-title'),
      ...(isBest ? [ui.span(['Best'], 'forge-card-best')] : [])], 'forge-cards-tip-head'),
    ui.divText(isFound ? FOUND_LINE : kind ?? RunInfo.NO_SETTINGS, 'forge-tooltip-minor'),
    ...(settings.length === 0 ? [] : [RunInfo.settingsTable(settings.map((s) => ({...s, description: ''})))])],
    'forge-tooltip forge-cards-tip');
  }
}
