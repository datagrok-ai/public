import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

const MAX_VISIBLE_ROWS = 15;
// By the grid's root: a grid found again from its element is a new wrapper of the same root.
const TOOLTIPS = new WeakMap<HTMLElement, GridTooltips>();
const CSS_COLORS = new Map<string, number>();

export interface GridTooltips {
  /** Header tooltips by column name; an element is shown as it is, a function builds one on each hover. */
  headers?: {[column: string]: string | HTMLElement | (() => HTMLElement)};
  /** Cell tooltips by column name, one line per `\n`; an element is shown as it is. `null`: the cell has no tooltip at
   * all; '' or no function: the cell's text. */
  cells?: {[column: string]: (row: number) => string | HTMLElement | null};
}

/** The platform grid over [df] for a pane or a section: read-only, no row header, as tall as its filtered rows up to
 * [maxRows] (then it scrolls), as wide as its host, with [tooltips] on the headers and the cells. */
export function readOnlyGrid(df: DG.DataFrame, tooltips: GridTooltips = {},
  maxRows = MAX_VISIBLE_ROWS): DG.Grid {
  const grid = DG.Viewer.grid(df);
  grid.props.allowEdit = false;
  grid.props.showRowHeader = false;
  grid.props.showCurrentRowIndicator = false;
  grid.props.showAddNewRowIcon = false;
  // Inline, computed after each draw: the header (one row until it is drawn, then as tall as its wrapped names), the
  // rows the filter leaves and the horizontal scroll bar while it is shown (the grid takes it off the rows' height),
  // so exactly those rows show and a short table shows no vertical scroll bar.
  grid.root.style.width = '100%';
  const scrollBar = grid.horzScroll.root;
  // The grid hides the bar with an inline `display: none`; its height is read once it is laid out, not on every draw.
  let barHeight = 0;
  let fitted = '';
  const fit = (header: number) => {
    const isBarShown = scrollBar.style.display !== 'none';
    if (isBarShown && barHeight === 0)
      barHeight = scrollBar.offsetHeight;
    const rows = Math.min(grid.dataFrame.filter.trueCount, maxRows);
    const rowHeight = grid.props.rowHeight;
    const key = `${rows} ${header} ${rowHeight} ${isBarShown ? barHeight : 0}`;
    if (key === fitted)
      return;
    fitted = key;
    grid.root.style.height = `${(header > 0 ? header : rowHeight) + rows * rowHeight +
      (isBarShown ? barHeight : 0)}px`;
  };
  // A width change can leave the hidden row header's width as a scroll: scroll back after the draw (inside it throws).
  let drawnWidth = 0;
  const scroll = grid.horzScroll;
  fit(grid.props.rowHeight);
  grid.sub(grid.onAfterDrawContent.subscribe(() => {
    fit(grid.colHeaderHeight);
    if (grid.root.clientWidth === drawnWidth)
      return;
    drawnWidth = grid.root.clientWidth;
    queueMicrotask(() => {
      if (scroll.min > scroll.minRange)
        scroll.scrollTo(scroll.minRange);
    });
  }));
  // A new frame gets its height before its first draw, which would otherwise scroll to its current row at the old one.
  grid.sub(grid.onDataFrameChanged.subscribe(() => fit(grid.colHeaderHeight)));
  bindTooltips(grid, tooltips);
  return grid;
}

/** A {@link readOnlyGrid} whose rows are picked by a click: the current-row indicator on, no current object set, and
 * every cell click hands [onPick] its table row (null off the rows) and the cell. [isFixed]: no sorting and no row
 * selection. */
export function pickableGrid(df: DG.DataFrame, tooltips: GridTooltips,
  onPick: (row: number | null, cell: DG.GridCell) => void,
  {maxRows = MAX_VISIBLE_ROWS, isFixed = false}: {maxRows?: number; isFixed?: boolean} = {}): DG.Grid {
  const grid = readOnlyGrid(df, tooltips, maxRows);
  grid.props.showCurrentRowIndicator = true;
  grid.props.allowChangeCurrentObject = false;
  if (isFixed) {
    grid.props.allowRowSelection = false;
    grid.props.allowSorting = false;
  }
  grid.sub(grid.onCellClick.subscribe((cell) => onPick(cell.isTableCell ? cell.tableRowIndex : null, cell)));
  return grid;
}

/** The canvas colour of the CSS custom property [token] (such as `--grey-3`) on the document, read once. */
export function cssColor(token: string): number {
  let color = CSS_COLORS.get(token);
  if (color === undefined) {
    color = DG.Color.fromHtml(getComputedStyle(document.documentElement).getPropertyValue(token).trim());
    CSS_COLORS.set(token, color);
  }
  return color;
}

/** Shows [tooltips] on the headers and the cells of [grid]; a cell whose function returns `null` shows none. */
function bindTooltips(grid: DG.Grid, tooltips: GridTooltips): void {
  TOOLTIPS.set(grid.root, tooltips);
  grid.onCellTooltip((cell, x, y) => {
    const text = cellTooltip(grid, cell);
    if (text === null) {
      ui.tooltip.hide();
      return true;
    }
    if (text === '')
      return false;
    ui.tooltip.show(text instanceof HTMLElement ? text :
      ui.divV(text.split('\n').map((line) => ui.divText(line))), x, y);
    return true;
  });
}

/** The tooltip of [cell]; '' for the platform's, null for none at all. */
function cellTooltip(grid: DG.Grid, cell: DG.GridCell): string | HTMLElement | null {
  const tooltips = TOOLTIPS.get(grid.root);
  const column = cell.tableColumn;
  if (tooltips === undefined || column === null)
    return '';
  if (cell.isColHeader) {
    const header = tooltips.headers?.[column.name] ?? '';
    return typeof header === 'function' ? header() : header;
  }
  const row = cell.tableRowIndex;
  if (!cell.isTableCell || row === null)
    return '';
  const text = tooltips.cells?.[column.name]?.(row);
  if (text === null)
    return null;
  return text || (column.isNone(row) ? '' : column.getString(row));
}

/** A float column of [values] shown with three decimals. */
export function numberColumn(name: string, values: (number | null)[]): DG.Column {
  const col = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, name, values);
  col.meta.format = '0.000';
  return col;
}
