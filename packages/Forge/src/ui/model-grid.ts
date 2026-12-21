import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {textColumn} from '../columns';
import {MetricId} from '../metrics/metrics';
import {Quality, QUALITY_COLORS, QUALITY_LABELS, QualityColor} from '../metrics/quality';
import {compareRanked, directionOf} from '../training/search';
import {cssColor, GridTooltips, numberColumn, pickableGrid} from './data-grid';
import {richTooltip} from './rich-tooltip';
import {RunInfo} from './run-info';
import {isSameModel, SessionRun} from './runs-panel';
import {termTooltip} from './term-tooltip';

const COMPARE = 'Compare';
const MODEL = 'Model';
const QUALITY = 'Quality';
const SCORE = 'Score';
// A Find over every installed method (17: EDA's 16 and Chemprop) fits with a few "+" rows.
export const MAX_MODEL_ROWS = 20;
const COMPARE_WIDTH = 32;
const QUALITY_WIDTH = 110;
const VALUE_WIDTH = 90;
const MIN_MODEL_WIDTH = 60;
/** The Compare header box's side and corner radius: the rows' bool glyph (Font Awesome light square at 14 px). */
const HEADER_BOX = 12;
const HEADER_RADIUS = 2;
const QUALITY_FONT = '500 13px "Roboto"';
const REMOVE_ITEM = 'Remove from the comparison';
const FOUND_LINE = 'Found by the best model search';
const TUNED_LINE = 'Settings found by Tune';
const SET_CURRENT_LINE = 'Click to set current.';
const FOUND_SCORE_LINE = 'The simplest settings within one standard error of the best found.';
const QUALITY_TOKENS: Record<QualityColor, string> = {good: '--green-3', warn: '--orange-3',
  bad: '--forge-quality-bad'};

/** A row of a grid of models. */
export interface ModelRow {
  run: SessionRun;
  /** The current model's row: the grid's current row. */
  isCurrentModel: boolean;
  /** The first row of the order, protected in the kept models. */
  isBest: boolean;
  quality: Quality | undefined;
  /** The Score: the validation value of the ranking metric; the order is by {@link ModelGrid.scoreOf}. */
  score: number | undefined;
  /** A row of the last best model search, not added with "+": the next Find replaces it. */
  isFound: boolean;
}

/** The checks, the labels and the comparison state a {@link ModelGrid} shows. */
export interface ModelChecks {
  checked: ReadonlySet<SessionRun>;
  labels: ReadonlyMap<SessionRun, string>;
  /** The main view compares the checked models: no row is current. */
  isComparing: boolean;
}

/** A click's modifier keys. */
export interface ClickModifiers { ctrl?: boolean; shift?: boolean }

const NO_CHECKS: ModelChecks = {checked: new Set(), labels: new Map(), isComparing: false};

/** The grid of trained models (Compare, Model, Quality, Score: the metric's validation value) of **Compared models**:
 * ranked by the validation value of the metric at three decimals (ties by the method's name), the first row of that
 * order protected, the current model's row current (none while comparing). A Compare cell, a Ctrl click or a Shift
 * click (the range from the last clicked row) hands runs and their new check to [onCheck], the header's checkbox
 * checks or clears them all; another row click hands its run to [onRestore]; a row's menu hands it to [onRemove]. */
export class ModelGrid {
  readonly grid: DG.Grid;
  readonly root: HTMLDivElement;
  private readonly tooltips: GridTooltips = {headers: ModelGrid.headers(), cells: {}};
  private shownRows: ModelRow[] = [];
  private checks: ModelChecks = NO_CHECKS;
  /** The run of the last row click of any kind: a Shift click checks the rows from it. */
  private anchor: SessionRun | undefined;
  /** The modifier keys of the last mouse down, read by the click after it. */
  private modifiers: ClickModifiers = {};

  constructor(private readonly onRestore: (run: SessionRun) => void,
    private readonly onRemove: (run: SessionRun) => void,
    private readonly onCheck: (runs: SessionRun[], value: boolean) => void = () => {}) {
    this.grid = pickableGrid(DG.DataFrame.create(0), this.tooltips, (row, cell) => {
      const modifiers = this.modifiers;
      this.modifiers = {};
      if (cell.isColHeader && cell.tableColumn?.name === COMPARE)
        this.clickHeader();
      else if (row !== null)
        this.click(row, cell.tableColumn?.name ?? '', modifiers);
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
    this.grid.sub(this.grid.onCellRender.subscribe((args) => {
      if (!args.cell.isColHeader || args.cell.tableColumn?.name !== COMPARE)
        return;
      this.drawHeaderBox(args.g, args.bounds);
      args.preventDefault();
    }));
    this.grid.sub(ui.onSizeChanged(this.grid.root).subscribe(() => this.fitModelColumn()));
    this.grid.root.addEventListener('contextmenu', (e) => this.showRowMenu(e));
    this.grid.root.addEventListener('mousedown', (e) => {
      this.modifiers = {ctrl: e.ctrlKey || e.metaKey, shift: e.shiftKey};
    }, true);
  }

  get rows(): ModelRow[] {
    return [...this.shownRows];
  }

  private static headers(): {[column: string]: string | (() => HTMLElement)} {
    return {[COMPARE]: () => richTooltip({title: 'Compare', main: [],
      minor: [ui.divText('Check to compare on the main view.', 'forge-tooltip-minor')]}),
    [MODEL]: 'The method. Hover a name for its settings. Right-click a row to remove it.',
    [QUALITY]: () => termTooltip('quality')};
  }

  /** [run]'s validation value of [metric]; undefined without the value. */
  static scoreOf(run: SessionRun, metric: MetricId): number | undefined {
    return run.metrics?.validation[metric];
  }

  /** [runs] with their {@link scoreOf} [metric], ranked by it at three decimals, the best first, ties by the method's
   * name (the search's `isKeyBefore`, as `isRankedBefore` orders leaders), then as given; runs without the value
   * last. */
  static ranked(runs: SessionRun[], metric: MetricId): {run: SessionRun; score: number | undefined}[] {
    const direction = directionOf(metric);
    return runs.map((run) => ({run, score: ModelGrid.scoreOf(run, metric)}))
      .sort(compareRanked(direction, ({run, score}) => ({value: score ?? -direction * Infinity,
        method: run.engine.name})));
  }

  /** Shows [runs] ranked by [metric] ({@link ranked}) with their validation values and [checks], the first row
   * protected (none for one row or without its value), the row of [current] current unless comparing, the rows of
   * [found] marked as found. */
  show(runs: SessionRun[], metric: MetricId, current: SessionRun | undefined, found: SessionRun[] = [],
    checks: ModelChecks = NO_CHECKS): void {
    const ranked = ModelGrid.ranked(runs, metric);
    const hasBest = ranked.length > 1 && ranked[0].score !== undefined;
    this.checks = checks;
    this.shownRows = ranked.map(({run}, i) => ({run, isCurrentModel: current !== undefined && isSameModel(run, current),
      isBest: hasBest && i === 0, quality: RunInfo.qualityOfRun(run), score: run.metrics?.validation[metric],
      isFound: found.includes(run)}));
    this.fill(metric);
  }

  /** A click on [row]'s cell of [column]: a Compare cell or a Ctrl click toggles its check, a Shift click checks the
   * rows from the last clicked one (toggles without one), another click restores its model. The grid's current row
   * stays on the current model's row. */
  click(row: number, column: string, {ctrl = false, shift = false}: ClickModifiers = {}): void {
    const r = this.shownRows[row];
    if (r === undefined)
      return;
    const from = shift ? this.shownRows.findIndex((s) => s.run === this.anchor) : -1;
    this.anchor = r.run;
    if (from >= 0)
      this.onCheck(this.shownRows.slice(Math.min(from, row), Math.max(from, row) + 1).map((s) => s.run), true);
    else if (shift || ctrl || column === COMPARE)
      this.onCheck([r.run], !this.checks.checked.has(r.run));
    else
      this.onRestore(r.run);
    this.grid.dataFrame.currentRowIdx = this.currentModelRow();
  }

  /** The header's checkbox: checks every row when not all are checked, else clears them all. */
  clickHeader(): void {
    if (this.shownRows.length > 0)
      this.onCheck(this.shownRows.map((r) => r.run), this.headerState() !== 'all');
  }

  /** The checks of the shown rows: every row checked, some, or none. */
  headerState(): 'none' | 'some' | 'all' {
    const n = this.shownRows.filter((r) => this.checks.checked.has(r.run)).length;
    return n === 0 ? 'none' : n === this.shownRows.length ? 'all' : 'some';
  }

  removeRow(row: number): void {
    const r = this.shownRows[row];
    if (r !== undefined)
      this.onRemove(r.run);
  }

  clear(): void {
    this.shownRows = [];
    this.checks = NO_CHECKS;
    this.grid.dataFrame = DG.DataFrame.create(0);
  }

  /** Fills the grid with the shown rows, already ranked, the Score column and the tooltips. */
  private fill(metric: MetricId): void {
    const rows = this.shownRows;
    const {checked, labels} = this.checks;
    const frame = DG.DataFrame.fromColumns([
      DG.Column.fromList(DG.COLUMN_TYPE.BOOL, COMPARE, rows.map((r) => checked.has(r.run))),
      textColumn(MODEL, rows.map((r) => labels.get(r.run) ?? r.run.engine.name)),
      textColumn(QUALITY, rows.map((r) => ModelGrid.qualityCellText(r.quality))),
      numberColumn(SCORE, rows.map((r) => r.score ?? null))]);
    frame.currentRowIdx = this.currentModelRow();
    this.grid.dataFrame = frame;
    for (const [name, width] of [[COMPARE, COMPARE_WIDTH], [QUALITY, QUALITY_WIDTH], [SCORE, VALUE_WIDTH]] as const) {
      const col = this.grid.col(name);
      if (col !== null)
        col.width = width;
    }
    this.fitModelColumn();
    this.tooltips.headers = {...this.tooltips.headers, [SCORE]: () => termTooltip(metric)};
    const byRow = (tooltip: (r: ModelRow) => HTMLElement | null) => (row: number) => {
      const r = this.shownRows[row];
      return r === undefined ? null : tooltip(r);
    };
    this.tooltips.cells = {
      [COMPARE]: () => null,
      [MODEL]: byRow((r) => ModelGrid.modelTooltip(r.run, labels.get(r.run) ?? r.run.engine.name, r.isFound,
        r.isCurrentModel && !this.checks.isComparing)),
      [QUALITY]: byRow((r) => RunInfo.statusTooltip(r.run)),
      [SCORE]: byRow((r) => ModelGrid.scoreTooltip(r.run, metric)),
    };
  }

  /** The Quality cell's text: the state's mark (`✓` for a green state, else `!`) and word; '' without a quality. */
  private static qualityCellText(quality: Quality | undefined): string {
    return quality === undefined ? '' :
      `${QUALITY_COLORS[quality.state] === 'good' ? '✓' : '!'} ${QUALITY_LABELS[quality.state]}`;
  }

  private currentModelRow(): number {
    return this.checks.isComparing ? -1 : this.shownRows.findIndex((r) => r.isCurrentModel);
  }

  /** The Quality cell in its state's colour and weight. */
  private prepareCell(cell: DG.GridCell): void {
    if (!cell.isTableCell || cell.tableColumn?.name !== QUALITY)
      return;
    const row = cell.tableRowIndex;
    ModelGrid.styleQuality(cell, row === null ? undefined : this.shownRows[row]?.quality);
  }

  /** A Quality [cell] of [quality] in its state's colour and weight; nothing without a quality. */
  private static styleQuality(cell: DG.GridCell, quality: Quality | undefined): void {
    if (quality === undefined)
      return;
    cell.style.textColor = ModelGrid.qualityColor(QUALITY_COLORS[quality.state]);
    cell.style.font = QUALITY_FONT;
  }

  /** The canvas colour of a quality [color]: the verdict's colours. */
  private static qualityColor(color: QualityColor): number {
    return cssColor(QUALITY_TOKENS[color]);
  }

  /** The Compare header's checkbox, centred in [bounds], the rows' boxes' size: filled `--blue-1`
   * with a white tick when every row is checked, a white dash when some are; empty with a `--grey-4` border when
   * none. */
  private drawHeaderBox(g: CanvasRenderingContext2D, bounds: DG.Rect): void {
    const state = this.headerState();
    const isNone = state === 'none';
    const x = Math.round(bounds.midX - HEADER_BOX / 2) + 0.5;
    const y = Math.round(bounds.midY - HEADER_BOX / 2) + 0.5;
    g.save();
    ModelGrid.boxPath(g, x, y);
    g.fillStyle = isNone ? DG.Color.toHtml(cssColor('--white')) : DG.Color.toHtml(cssColor('--blue-1'));
    g.fill();
    g.strokeStyle = DG.Color.toHtml(isNone ? cssColor('--grey-4') : cssColor('--white'));
    g.lineWidth = isNone ? 1 : 1.5;
    g.lineCap = 'round';
    if (!isNone) {
      const mid = y + HEADER_BOX / 2;
      const marks: [number, number][] = state === 'all' ? [[x + 3, y + 6], [x + 5, y + 8.5], [x + 9, y + 3.5]] :
        [[x + 3, mid], [x + HEADER_BOX - 3, mid]];
      g.beginPath();
      g.moveTo(...marks[0]);
      for (const [px, py] of marks.slice(1))
        g.lineTo(px, py);
    }
    g.stroke();
    g.restore();
  }

  /** A rounded square path of {@link HEADER_BOX} at [x], [y]. */
  private static boxPath(g: CanvasRenderingContext2D, x: number, y: number): void {
    const s = HEADER_BOX;
    const r = HEADER_RADIUS;
    g.beginPath();
    g.moveTo(x + r, y);
    g.arcTo(x + s, y, x + s, y + s, r);
    g.arcTo(x + s, y + s, x, y + s, r);
    g.arcTo(x, y + s, x, y, r);
    g.arcTo(x, y, x + s, y, r);
    g.closePath();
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

  /** Gives the Model column the width the other columns leave, at least {@link MIN_MODEL_WIDTH}. */
  private fitModelColumn(): void {
    const width = this.grid.root.clientWidth;
    const col = this.grid.col(MODEL);
    if (width === 0 || col === null)
      return;
    const bar = this.grid.vertScroll.root;
    col.width = Math.max(MIN_MODEL_WIDTH, width - COMPARE_WIDTH - QUALITY_WIDTH - VALUE_WIDTH -
      (bar.style.display !== 'none' ? bar.offsetWidth : 0));
  }

  /** [run]'s metrics ({@link RunInfo.metricsTooltip}), for a model of a best model search with how it was chosen. */
  private static scoreTooltip(run: SessionRun, metric: MetricId): HTMLElement {
    const metrics = RunInfo.metricsTooltip(run, metric);
    return RunInfo.originOf(run) !== 'found' ? metrics :
      ui.divV([metrics, ui.divText(FOUND_SCORE_LINE, 'forge-tooltip-minor')], 'forge-tooltip');
  }

  /** The Model tooltip of **Compared models** and of the comparison's metrics grid: [label] in bold, then
   * `Found by the best model search` when [isFound], `Settings found by Tune` for a tuned model, else its kind; its
   * settings without their descriptions; in grey `Click to set current.`, unless [isCurrent]. */
  static modelTooltip(run: SessionRun, label: string, isFound: boolean, isCurrent = false): HTMLElement {
    const line = isFound ? FOUND_LINE : RunInfo.originOf(run) === 'tuned' ? TUNED_LINE :
      RunInfo.headKind(run) ?? RunInfo.NO_SETTINGS;
    const settings = RunInfo.settingsOf(run);
    return ui.divV([ui.divH([ui.span([label], 'forge-tooltip-title')], 'forge-cards-tip-head'), ui.divText(line),
      ...(settings.length === 0 ? [] : [RunInfo.settingsTable(settings.map((s) => ({...s, description: ''})))]),
      ...(isCurrent ? [] : [ui.divText(SET_CURRENT_LINE, 'forge-tooltip-minor')])],
    'forge-tooltip forge-cards-tip');
  }
}
