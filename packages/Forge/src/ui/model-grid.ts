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
const RENAME_ITEM = 'Rename...';
const REMOVE_ITEM = 'Remove...';
const RENAME_TOOLTIP = 'Rename this model.';
const REMOVE_TOOLTIP = 'Remove this model from Compared models.';
const FOUND_LINE = 'Found by the best model search';
const TUNED_LINE = 'Found by the settings search';
const SET_CURRENT_LINE = 'Click to set current.';
const SEARCHED_SCORE_LINE = 'The simplest settings within one standard error of the best found.';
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
}

/** The checks, the names and the comparison state a {@link ModelGrid} shows. */
export interface ModelChecks {
  checked: ReadonlySet<SessionRun>;
  names: ReadonlyMap<SessionRun, string>;
  /** The main view compares the checked models: no row is current. */
  isComparing: boolean;
}

/** A click's modifier keys. */
export interface ClickModifiers { ctrl?: boolean; shift?: boolean }

const NO_CHECKS: ModelChecks = {checked: new Set(), names: new Map(), isComparing: false};

/** The grid of trained models (Compare, Model, Quality, Score: the metric's validation value) of **Compared models**:
 * ranked by the validation value of the metric at three decimals (ties by the method's name), the first row of that
 * order protected, the current model's row current (none while comparing). A Compare cell, a Ctrl click or a Shift
 * click (the range from the last clicked row) hands runs and their new check to [onCheck], the header's checkbox
 * checks or clears them all; another row click hands its run to [onRestore]; a row's menu hands it to
 * [onRenameDialog] or, after a confirmation, to [onRemove]; an edit of the current model's Model cell hands its run
 * and the new text to [onRename]. */
export class ModelGrid {
  readonly grid: DG.Grid;
  readonly root: HTMLDivElement;
  private readonly tooltips: GridTooltips = {headers: ModelGrid.headers(), cells: {}};
  private shownRows: ModelRow[] = [];
  private checks: ModelChecks = NO_CHECKS;
  private metric: MetricId | undefined;
  /** The run of the last row click of any kind: a Shift click checks the rows from it. */
  private anchor: SessionRun | undefined;
  /** The modifier keys of the last mouse down, read by the click after it. */
  private modifiers: ClickModifiers = {};

  constructor(private readonly onRestore: (run: SessionRun) => void,
    private readonly onRemove: (run: SessionRun) => void,
    private readonly onCheck: (runs: SessionRun[], value: boolean) => void = () => {},
    private readonly onRename: (run: SessionRun, name: string) => boolean = () => false,
    private readonly onRenameDialog: (run: SessionRun) => void = () => {}) {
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
    // Editable per column: fill turns every column off, the mouse down turns Model on for a row that canRename.
    props.allowEdit = true;
    props.addNewRowOnLastRowEdit = false;
    props.showReadOnlyNotifications = false;
    this.root = ui.div([this.grid.root], 'forge-cards-grid');
    this.grid.onCellPrepare((cell) => this.prepareCell(cell));
    this.grid.sub(this.grid.onCellRender.subscribe((args) => {
      if (!args.cell.isColHeader || args.cell.tableColumn?.name !== COMPARE)
        return;
      this.drawHeaderBox(args.g, args.bounds);
      args.preventDefault();
    }));
    this.grid.sub(ui.onSizeChanged(this.grid.root).subscribe(() => this.fitModelColumn()));
    this.grid.sub(this.grid.onCellValueEdited.subscribe((gc) => {
      const row = gc.tableRowIndex;
      const value = String(gc.cell.value ?? '');
      // After the grid's event: the rename renders a new frame.
      if (row !== null)
        queueMicrotask(() => this.edit(row, value));
    }));
    this.grid.root.addEventListener('contextmenu', (e) => this.showRowMenu(e));
    this.grid.root.addEventListener('mousedown', (e) => {
      this.modifiers = {ctrl: e.ctrlKey || e.metaKey, shift: e.shiftKey};
      const row = this.rowAt(e);
      const col = this.grid.col(MODEL);
      if (col !== null)
        col.editable = row !== null && this.canRename(row);
    }, true);
  }

  get rows(): ModelRow[] {
    return [...this.shownRows];
  }

  private static headers(): {[column: string]: string | (() => HTMLElement)} {
    return {[COMPARE]: () => richTooltip({title: 'Compare', main: [],
      minor: [ui.divText('Check to compare on the main view.', 'forge-tooltip-minor')]}),
    [MODEL]: 'The model\'s name. Hover it for its settings; right-click a row to rename or remove it.',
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
   * protected (none for one row or without its value), the row of [current] current unless comparing. */
  show(runs: SessionRun[], metric: MetricId, current: SessionRun | undefined, checks: ModelChecks = NO_CHECKS): void {
    const ranked = ModelGrid.ranked(runs, metric);
    const hasBest = ranked.length > 1 && ranked[0].score !== undefined;
    this.checks = checks;
    this.metric = metric;
    this.shownRows = ranked.map(({run}, i) => ({run, isCurrentModel: current !== undefined && isSameModel(run, current),
      isBest: hasBest && i === 0, quality: RunInfo.qualityOfRun(run), score: run.metrics?.validation[metric]}));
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

  /** Whether [row]'s Model cell is edited in place: the current model's row, while not comparing. */
  canRename(row: number): boolean {
    return this.shownRows[row]?.isCurrentModel === true && !this.checks.isComparing;
  }

  /** An edit of [row]'s Model cell to [value]: hands its run and [value] to the rename when it {@link canRename} (the
   * keyboard moves the edit off the clicked row); a refused edit fills the grid again, dropping the value. */
  edit(row: number, value: string): void {
    const r = this.shownRows[row];
    if ((r === undefined || !this.canRename(row) || !this.onRename(r.run, value)) && this.metric !== undefined)
      this.fill(this.metric);
  }

  /** For tests: whether the grid shows every row without a vertical scroll bar: its root as tall as the drawn header
   * and the rows at least, its canvas as tall as its root. */
  isFitted(): boolean {
    const grid = this.grid;
    const height = grid.root.offsetHeight;
    return grid.colHeaderHeight > 0 && height >= grid.colHeaderHeight + this.shownRows.length * grid.props.rowHeight &&
      grid.canvas.offsetHeight === height && grid.vertScroll.root.style.display === 'none';
  }

  clear(): void {
    this.shownRows = [];
    this.checks = NO_CHECKS;
    this.metric = undefined;
    this.grid.dataFrame = DG.DataFrame.create(0);
  }

  /** Fills the grid with the shown rows, already ranked, the Score column and the tooltips. */
  private fill(metric: MetricId): void {
    const rows = this.shownRows;
    const checked = this.checks.checked;
    const frame = DG.DataFrame.fromColumns([
      DG.Column.fromList(DG.COLUMN_TYPE.BOOL, COMPARE, rows.map((r) => checked.has(r.run))),
      textColumn(MODEL, rows.map((r) => this.nameOf(r.run))),
      textColumn(QUALITY, rows.map((r) => ModelGrid.qualityCellText(r.quality))),
      numberColumn(SCORE, rows.map((r) => r.score ?? null))]);
    frame.currentRowIdx = this.currentModelRow();
    this.grid.dataFrame = frame;
    for (const name of [COMPARE, MODEL, QUALITY, SCORE]) {
      const col = this.grid.col(name);
      if (col !== null)
        col.editable = false;
    }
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
      [MODEL]: byRow((r) => ModelGrid.modelTooltip(r.run, this.nameOf(r.run),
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

  /** [run]'s row name, else its method's. */
  private nameOf(run: SessionRun): string {
    return this.checks.names.get(run) ?? run.engine.name;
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

  /** A row's menu with two items, **Rename...** and **Remove...** ({@link confirmRemove}), each with its tooltip; no
   * menu off the rows, and never the browser's. */
  private showRowMenu(e: MouseEvent): void {
    e.preventDefault();
    e.stopPropagation();
    const row = this.rowAt(e);
    const r = row === null ? undefined : this.shownRows[row];
    if (r === undefined)
      return;
    const run = r.run;
    const name = this.nameOf(run);
    DG.Menu.popup()
      .item(RENAME_ITEM, () => this.onRenameDialog(run), null, {description: RENAME_TOOLTIP})
      .item(REMOVE_ITEM, () => ModelGrid.confirmRemove(name, () => this.onRemove(run)), null,
        {description: REMOVE_TOOLTIP})
      .show({causedBy: e});
  }

  /** **Remove model**'s confirmation of the row named [name]; OK calls [onOK]. Returns the shown dialog. */
  static confirmRemove(name: string, onOK: () => void): DG.Dialog {
    return ui.dialog('Remove model')
      .add(ui.divText(`Are you sure you want to remove the model "${name}"?`))
      .onOK(onOK)
      .show();
  }

  /** The table row under the pointer of [e]; null off the rows. */
  private rowAt(e: MouseEvent): number | null {
    const box = this.grid.overlay.getBoundingClientRect();
    const cell = this.grid.hitTest(e.clientX - box.left, e.clientY - box.top);
    return cell !== null && cell.isTableCell ? cell.tableRowIndex : null;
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

  /** [run]'s metrics ({@link RunInfo.metricsTooltip}), for a model of a best model search or of a settings search with
   * how it was chosen. */
  private static scoreTooltip(run: SessionRun, metric: MetricId): HTMLElement {
    const metrics = RunInfo.metricsTooltip(run, metric);
    return RunInfo.originOf(run) === 'hand' ? metrics :
      ui.divV([metrics, ui.divText(SEARCHED_SCORE_LINE, 'forge-tooltip-minor')], 'forge-tooltip');
  }

  /** The Model tooltip of **Compared models** and of the comparison's metrics grid: [name] in bold, then
   * `Found by the best model search` for a found model (kept with "+" too), `Found by the settings search` for a
   * tuned one, else its kind; its settings without their descriptions; in grey `Click to set current.`, unless
   * [isCurrent]. */
  static modelTooltip(run: SessionRun, name: string, isCurrent = false): HTMLElement {
    const origin = RunInfo.originOf(run);
    const line = origin === 'found' ? FOUND_LINE : origin === 'tuned' ? TUNED_LINE :
      RunInfo.headKind(run) ?? RunInfo.NO_SETTINGS;
    const settings = RunInfo.settingsOf(run);
    return ui.divV([ui.divH([ui.span([name], 'forge-tooltip-title')], 'forge-cards-tip-head'), ui.divText(line),
      ...(settings.length === 0 ? [] : [RunInfo.settingsTable(settings.map((s) => ({...s, description: ''})))]),
      ...(isCurrent ? [] : [ui.divText(SET_CURRENT_LINE, 'forge-tooltip-minor')])],
    'forge-tooltip forge-cards-tip');
  }
}
