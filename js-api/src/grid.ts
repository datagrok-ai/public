import {Cell, Column, DataFrame, Row} from './dataframe';
import {Viewer} from './viewer';
import type {ViewerClass, ViewerOptions} from './viewer';
import {toDart, toJs} from './wrappers';
import {__obs, _sub, EventData, GridCellArgs, StreamSubscription} from './events';
import {_identityInt32}  from './utils';
import {_toIterable} from './utils_convert';
import { MapProxy} from "./proxies";
import {Observable} from 'rxjs';
import {RangeSlider, Widget} from './widgets';
import {Color} from './color';
import {INT_NULL, SemType, ViewerType} from './const';
import {Property} from './entities';
import {IFormSettings, IGridSettings} from "./interfaces/d4";
import {IDartApi} from "./api/grok_api.g";
import {Balloon} from './widgets/menu';
import {tooltip} from './widgets/tooltip';


const api: IDartApi = (typeof window !== 'undefined' ? window : global.window) as any;
const balloon = new Balloon();
let _bytes = new Float64Array(4);

export type ColorType = number | string;

export interface IPoint {
  x: number;
  y: number;
}

export interface Size {
  width: number;
  height: number;
}

/** Represents a point. */
export class Point implements IPoint {
  x: number;
  y: number;

  constructor(x: number, y: number) {
    this.x = x;
    this.y = y;
  }

  /** Creates a point from an [x, y] array */
  static fromXY(xy: number[]): Point {
    return new Point(xy[0], xy[1]);
  }

  /** Distance to the specified point. */
  distanceTo(p: Point): number {
    return Math.sqrt((this.x - p.x) * (this.x - p.x) + (this.y - p.y) * (this.y - p.y));
  }

  /** Returns the bounding rectangle for the specified points. */
  static getBounds(points: IPoint[]): Rect {
    if (!points || points.length == 0)
      return new Rect(0, 0, 1, 1);

    let minX = points[0].x;
    let minY = points[0].y;
    let maxX = points[0].x;
    let maxY = points[0].y;

    for (let i = 1; i < points.length; i++) {
      minX = Math.min(minX, points[i].x);
      minY = Math.min(minY, points[i].y);
      maxX = Math.max(maxX, points[i].x);
      maxY = Math.max(maxY, points[i].y);
    }

    return new Rect(minX, minY, maxX - minX, maxY - minY);
  }
}


/** Represents a rectangle. */
export class Rect {
  x: number;
  y: number;
  width: number;
  height: number;

  constructor(x: number, y: number, width: number, height: number) {
    this.x = x;
    this.y = y;
    this.width = width;
    this.height = height;
  }

  static fromPoints(x1: number, y1: number, x2: number, y2: number): Rect {
    let minX = Math.min(x1, x2);
    let minY = Math.min(y1, y2);
    return new Rect(minX, minY, Math.max(x1, x2) - minX, Math.max(y1, y2) - minY)
  }

  static fromXYArrays(x: number[], y: number[]): Rect {
    let minX = x[0];
    let minY = y[0];
    let maxX = x[0];
    let maxY = y[0];

    for (let i = 1; i < x.length; i++) {
      minX = Math.min(minX, x[i]);
      minY = Math.min(minY, y[i]);
      maxX = Math.max(maxX, x[i]);
      maxY = Math.max(maxY, y[i]);
    }

    return new Rect(minX, minY, maxX - minX, maxY - minY);
  }

  static fromDart(dart: any): Rect {
    api.grok_Rect_Pack(dart, _bytes);
    return new Rect(_bytes[0], _bytes[1], _bytes[2], _bytes[3]);
  }

  static toDart(rect: Rect): any {
    _bytes[0] = rect.x;
    _bytes[1] = rect.y;
    _bytes[2] = rect.width;
    _bytes[3] = rect.height;
    return api.grok_Rect_Unpack(_bytes);
  }

  toDart(): any {
    _bytes[0] = this.x;
    _bytes[1] = this.y;
    _bytes[2] = this.width;
    _bytes[3] = this.height;
    return api.grok_Rect_Unpack(_bytes);
  }

  /** Rectangle of the specified size, with the specified center. */
  static fromCenterSize(cx: number, cy: number, width: number, height: number): Rect {
    return new Rect(cx - width / 2, cy - height / 2, width, height);
  }

  /** @deprecated Use the static {@link Rect.fromCenterSize}; this instance form ignores the receiver. Removed in 1.29. */
  fromCenterSize(cx: number, cy: number, width: number, height: number): Rect {
    return Rect.fromCenterSize(cx, cy, width, height);
  }

  /** The midpoint of the rectangle along the x-axis. */
  get midX(): number {
    return this.x + this.width / 2;
  }

  /** The midpoint of the rectangle along the y-axis. */
  get midY(): number {
    return this.y + this.height / 2;
  }

  /** Same as x */
  get minX(): number { return this.x; }

  /** Same as (x + width), or (right) */
  get maxX(): number { return this.x + this.width; }

  /** Same as (y) */
  get minY(): number { return this.y; }

  /** Same as (y + height), or (bottom) */
  get maxY(): number { return this.bottom; }

  /** Left border position of the rectangle along the x-axis. */
  get left(): number {
    return this.x;
  }

  /** Top border position of the rectangle along the y-axis. */
  get top(): number {
    return this.y;
  }

  /** Right border position of the rectangle along the x-axis. */
  get right(): number {
    return this.x + this.width;
  }

  /** Bottom border position of the rectangle along the y-axis. */
  get bottom(): number {
    return this.y + this.height;
  }

  // --

  /** Moves rectangle by the specified offsets. */
  move(dx: number, dy: number): Rect {
    return new Rect(this.x + dx, this.y + dy, this.width, this.height);
  }

  /**
   * Rectangle's top part of height {@link height}.
   * New rectangle with the same top border as the original, but with a height of {@link height}.
   * The result may be larger than the original rectangle along y-axis.
   * @param height {number} new rectangle height */
  getTop(height: number): Rect {
    return new Rect(this.left, this.top, this.width, height);
  }

  /**
   * Rectangle's bottom part of height {@link height}.
   * New rectangle with the same bottom border as the original, but with a height of {@link height}.
   * The result may be larger than the original rectangle along y-axis.
   * @param height {number} new rectangle height */
  getBottom(height: number): Rect {
    return new Rect(this.left, this.bottom - height, this.width, height);
  }

  /**
   * Rectangle's left part of width {@link width}.
   * New rectangle with the same left border as the original, but with a width of {@link width}.
   * The result may be larger than the original rectangle along x-axis.
   * @param width {number} new rectangle width */
  getLeft(width: number): Rect {
    return new Rect(this.left, this.top, width, this.height);
  }

  /**
   * Rectangle's right part of width {@link width}.
   * New rectangle with the same right border as the original, but with a width of {@link width}.
   * The result may be larger than the original rectangle along x-axis.
   * @param width {number} new rectangle width */
  getRight(width: number): Rect {
    return new Rect(this.right - width, this.top, width, this.height);
  }

  /**
   * New rectangle with the same top-left corner as the original, but with new {@link width} and {@link height}.
   * The result may be larger than the original rectangle on both axes.
   * @param width {number} new rectangle width
   * @param height {number} new rectangle height */
  getTopLeft(width: number, height: number): Rect {
    return new Rect(this.left, this.top, width, height);
  }

  /**
   * New rectangle with the same top-right corner as the original, but with new {@link width} and {@link height}.
   * The result may be larger than the original rectangle on both axes.
   * @param width {number} new rectangle width
   * @param height {number} new rectangle height */
  getTopRight(width: number, height: number): Rect {
    return new Rect(this.right - width, this.top, width, height);
  }

  /**
   * New rectangle with the same bottom-left corner as the original,
   * but with new {@link width} and {@link height}.
   * The result may be larger than the original rectangle on both axes.
   * @param width {number} new rectangle width
   * @param height {number} new rectangle height */
  getBottomLeft(width: number, height: number): Rect {
    return new Rect(this.left, this.bottom - height, width, height);
  }

  /**
   * New rectangle with the same bottom-right corner as the original,
   * but with new {@link width} and {@link height}.
   * The result may be larger than the original rectangle on both axes.
   * @param width {number} new rectangle width
   * @param height {number} new rectangle height */
  getBottomRight(width: number, height: number): Rect {
    return new Rect(this.right - width, this.bottom - height, width, height);
  }

  //--

  /**
   * New rectangle with the same right border as the original, but with the left border clipped by {@link dw}.
   * @param dw {number} delta width */
  cutLeft(dw: number): Rect {
    return new Rect(this.left + dw, this.top, this.width - dw, this.height);
  }

  /**
   * New rectangle with the same bottom border as the original, but with the top border clipped by {@link dh}.
   * @param dh {number} delta height */
  cutTop(dh: number): Rect {
    return new Rect(this.left, this.top + dh, this.width, this.height - dh);
  }

  /**
   * New rectangle with the same top border as the original, but with the bottom border clipped by {@link dh}.
   * @param dh {number} delta height */
  cutBottom(dh: number): Rect {
    return new Rect(this.left, this.top, this.width, this.height - dh);
  }

  /**
   * New rectangle with the same left border as the original, but with the right border clipped by {@link dw}.
   * @param dw {number} delta width */
  cutRight(dw: number): Rect {
    return new Rect(this.left, this.top, this.width - dw, this.height);
  }

  // --

  /** New rectangle below the original with a height of {@link height}.
   * @param height {number} new rectangle height */
  below(height: number): Rect {
    return new Rect(this.left, this.bottom, this.width, height);
  }

  /** New rectangle above the original with a height of {@link height}.
   * @param height {number} new rectangle height */
  above(height: number): Rect {
    return new Rect(this.left, this.top - height, this.width, height);
  }

  /** New rectangle to the left of the original with a width of {@link width}.
   * @param width {number} new rectangle width */
  toTheLeft(width: number): Rect {
    return new Rect(this.left - width, this.top, width, this.height);
  }

  /**
   * New rectangle to the right of the original with a width of {@link width}.
   * @param width {number} new rectangle width */
  toTheRight(width: number): Rect {
    return new Rect(this.right, this.top, width, this.height);
  }

  /**
   * New rectangle above the original with a height of {@link height}. See {@link above}.
   * @param height {number} new rectangle height */
  toTheTop(height: number): Rect {
    return this.above(height);
  }

  /**
   * New rectangle below the original with a height of {@link height}. See {@link below}.
   * @param height {number} new rectangle height */
  toTheBottom(height: number): Rect {
    return this.below(height);
  }

  // --

  /**
   * New rectangle with the same top border as the original, but with a height
   * scaled with {@link ratio} of the original height. See also {@link getTop}.
   * @param ratio {number} height scale factor */
  getTopScaled(ratio: number): Rect {
    return this.getTop(this.height * ratio);
  }

  /**
   * New rectangle with the same bottom border as the original, but with a height
   * scaled with {@link ratio} of the original height. See also {@link getBottom}.
   * @param ratio {number} height scale factor */
  getBottomScaled(ratio: number): Rect {
    return this.getBottom(this.height * ratio);
  }

  /**
   * New rectangle with the same left border as the original, but with a width
   * scaled with {@link ratio} of original width. See also {@link getLeft}.
   * @param ratio {number} width scale factor */
  getLeftScaled(ratio: number): Rect {
    return this.getLeft(this.width * ratio);
  }

  /**
   * New rectangle with the same right border as the original, but with a width
   * scaled with {@link ratio} of original width. See also {@link getRight}.
   * @param ratio {number} width scale factor */
  getRightScaled(ratio: number): Rect {
    return this.getRight(this.width * ratio);
  }

  // --

  /**
   * Horizontal part of {@link index} of the original rectangle sliced on {@link count} parts.
   * @param count {number} count of parts to divide the rectangle vertically
   * @param index {number} index of part to return */
  getTopPart(count: number, index: number): Rect {
    return new Rect(
      this.left, this.top + (this.height / count) * index,
      this.width, this.height / count);
  }

  /**
   * Vertical part of {@link index} of the original rectangle slices on {@link count} parts.
   * @param count {number} count of parts to divide rectangle horizontally
   * @param index {number} index of part to return */
  getLeftPart(count: number, index: number): Rect {
    return new Rect(
      this.left + (this.width / count) * index, this.top,
      this.width / count, this.height);
  }

  /**
   * Returns ({@link x}, {@link y}) part of the original rectangle divided into parts by a grid.
   * @param xCount {number} dividing grid size along x-axis
   * @param yCount {number} dividing grid size along y-axis
   * @param x {number} index of part to return along x-axis
   * @param y {number} index of part to return along y-axis */
  getGridPart(xCount: number, yCount: number, x: number, y: number): Rect {
    return new Rect(
      this.left + (this.width / xCount) * x, this.top + (this.height / yCount) * y,
      this.width / xCount, this.height / yCount);
  }

  // --

  /**
   * Inflated rectangle with left and right borders of the original shifted outside by {@link dx}
   * and top and bottom borders shifted outside by {@link dy}.
   * Overall size increased by 2*{@link dx} along x-axis, and by 2*{@link dy} along y-axis.
   * @param dx {number} vertical borders shift delta along x-axis
   * @param dy {number} horizontal borders shift delta along y-axis */
  inflate(dx: number, dy: number): Rect {
    return new Rect(
      this.left - dx, this.top - dy,
      this.width + 2 * dx, this.height + 2 * dy);
  }

  /**
   * Inflated rectangle with right border of the original shifted outside by {@link dw}
   * and bottom border shifted outside by {@link dh}.
   * @param dw {number} delta width
   * @param dh {number} delta height */
  inflateSize(dw: number, dh: number): Rect {
    return new Rect(this.left, this.top, this.width + dw, this.height + dh);
  }

  /**
   * Inflated rectangle with new width scaled by {@link dxRatio} of the original
   * and height scaled by {@link dyRatio}.
   * @param dxRatio {number} width scale ratio
   * @param dyRatio {number} height scale ratio */
  inflateRel(dxRatio: number, dyRatio: number): Rect {
    return this.inflate(this.width * (dxRatio - 1), this.height * (dyRatio - 1));
  }

  /** Square fitted (inscribed) to the original rectangle */
  fitSquare(): Rect {
    const size = Math.min(this.width, this.height);
    return new Rect(
      this.left + (this.width - size) / 2, this.top + (this.height - size) / 2, size, size);
  }

  /** The biggest rectangle that fits within this rect that keeps the width/height aspect ratio
   * Positioned in the center. Useful for rendering images in cells. */
  fit(width: number, height: number): Rect {
    return width / height > this.width / this.height
      ? Rect.fromCenterSize(this.midX, this.midY, this.width, height * (this.width / width))
      : Rect.fromCenterSize(this.midX, this.midY, width * (this.height / height), this.height)
  }

  /** Checks if this Rect contains the point (x; y) inside */
  contains(x: number, y: number): boolean {
    return this.left <= x && x <= this.right && this.top <= y && y <= this.bottom;
  }

  /** Checks if this Rect contains the specified point */
  containsPoint(p: Point): boolean {
    return this.contains(p.x, p.y);
  }

  /** Returns a rectangle that contains both this and r. */
  union(r: Rect): Rect {
    return Rect.fromPoints(
      Math.min(this.minX, r.minX),
      Math.min(this.minY, r.minY),
      Math.max(this.maxX, r.maxX),
      Math.max(this.maxY, r.maxY));
  }
}

/** Represents a grid cell */
export class GridCell<TData = any> {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }


  static fromColumnRow(grid: Grid, columnName: string, gridRow: number): GridCell {
    return new GridCell(api.grok_Grid_GetCell(grid.dart, columnName, gridRow));
  }

  /** Returns a synthecic GridCell that only contains value but no row/col. Useful for rendering values. */
  static fromValue(value: any): GridCell {
    return new GridCell(api.grok_GridCell_FromValue(value));
  }

  static createColHeader(gridColumn: GridColumn): GridCell {
    return new GridCell(api.grok_GridCell_CreateColHeader(gridColumn.dart));
  }

  /** @returns Cell type */
  get cellType(): string {
    return api.grok_GridCell_Get_CellType(this.dart);
  }

  /** Allows to set cell type (needed when rendering single grid cell) */
  set cellType(x: string) {
    api.grok_GridCell_Set_CellType(this.dart, x);
  }

  /** @returns Whether this is a table (data) cell (as opposed to special cells like row headers). */
  get isTableCell(): boolean {
    return api.grok_GridCell_Get_IsTableCell(this.dart);
  }

  /** @returns Whether this is a row header. */
  get isRowHeader(): boolean {
    return api.grok_GridCell_Get_IsRowHeader(this.dart);
  }

  /** @returns Whether this is a column header. */
  get isColHeader(): boolean {
    return api.grok_GridCell_Get_IsColHeader(this.dart);
  }

  /** @returns Corresponding table column, or null. */
  get tableColumn(): Column<TData> | null {
    return this.gridColumn.column;
  }

  /** @returns Corresponding table row, or null. */
  get tableRow(): Row | null {
    return this.cell?.row;
  }

  /** @returns Index of the corresponding table row. */
  get tableRowIndex(): number | null {
    // the current-cell event fires with no cell at all when nothing is current (`grid_core.dart`
    // ~:683) — a wrapper around nothing answers for no row rather than throwing from Dart
    if (this.dart == null)
      return null;
    return this.isTableCell || this.isRowHeader ? this.cell.rowIndex : null;
  }

  /** @returns Index of the corresponding grid row. */
  get gridRow(): number {
    return api.grok_GridCell_Get_GridRow(this.dart);
  }

  /** @returns Corresponding grid column. */
  get gridColumn(): GridColumn<TData> {
    return new GridColumn(api.grok_GridCell_Get_GridColumn(this.dart));
  }

  /** For debugging mostly. Returns `${this.gridColumn.name}: ${this.gridRow}`. */
  get position(): string { return `${this.gridColumn.name}: ${this.gridRow}`};

  /** Custom text to be shown in a cell . */
  get customText(): string { return api.grok_GridCell_Get_CustomText(this.dart); }
  set customText(x: string) { api.grok_GridCell_Set_CustomText(this.dart, x); }

  /** @returns this cell belongs to. */
  get grid(): Grid {
    return new Grid(api.grok_GridCell_Get_Grid(this.dart));
  }

  /** @returns Corresponding table cell. */
  get cell(): Cell {
    return new Cell(api.grok_GridCell_Get_Cell(this.dart));
  }

  /** Returns the value of the grid cell.
   * Note that the value could differ from the corresponding table cell due to the following:
   * 1. setting gridCell.value inside onPrepareCell
   * 2. as a result of evaluating onPrepareValueScript */
  get value(): TData {
    return toJs(api.grok_GridCell_Get_Value(this.dart));
  }

  /** @returns Style to use for rendering. */
  get style(): GridCellStyle {
    return new GridCellStyle(api.grok_GridCell_Get_Style(this.dart));
  }

  /** Calculates cell background color, according to color-coding. */
  get color(): number { return api.grok_GridCell_Get_Color(this.dart); }

  /** Grid cell bounds.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/advanced/cell-bounds}
   */
  get bounds(): Rect {
    return Rect.fromDart(api.grok_GridCell_Get_Bounds(this.dart));
  }

  /** Grid cell bounds, relative to the document. Useful for showing hints, tooltips, etc.*/
  get documentBounds(): Rect {
    const r = this.bounds;
    const clientRect = this.grid.root.getBoundingClientRect();
    return new Rect(window.scrollX + clientRect.x + r.x, window.scrollY + clientRect.y + r.y, r.width, r.height);
  }

  /** Returns grid cell renderer. */
  get renderer(): GridCellRenderer {
    return api.grok_GridCell_Get_Renderer(this.dart);
  }

  render(options?: { context?: CanvasRenderingContext2D, bounds?: Rect}) {
    api.grok_GridCell_Render(this.dart, options?.context, options?.bounds?.toDart());
  }

  /** Gets or sets HTML element for this grid cell. */
  get element(): HTMLElement { return api.grok_GridCell_Get_Element(this.dart); }
  set element(e: HTMLElement) { api.grok_GridCell_Set_Element(this.dart, e); }

  /** Sets the grid cell value and fires onCellValueEdited if notify is true */
  setValue(x: any, notify: boolean = true): void { api.grok_GridCell_SetValue(this.dart, x, notify); }
}

/** Renders the content of the specified [gridCell], and provides interactivity as well.
 * The widget lives until {@link detach} is called: removing its root from the page does not release it. */
export class GridCellWidget {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  static fromGridCell(gridCell: GridCell, canvasSize: Size = {width: 300, height: 150}): GridCellWidget {
    const gridCellWidget = toJs(api.grok_GridCellWidget());
    gridCellWidget.gridCell = gridCell;
    gridCellWidget.root.style.removeProperty('height');
    gridCellWidget.root.style.aspectRatio = `${canvasSize.width / canvasSize.height}`;
    gridCellWidget.canvas.width = canvasSize.width;
    gridCellWidget.canvas.height = canvasSize.height;
    return gridCellWidget;
  }

  get canvas(): HTMLCanvasElement { return api.grok_GridCellWidget_Get_Canvas(this.dart); }

  get root(): HTMLDivElement { return api.grok_GridCellWidget_Get_Root(this.dart); }

  get gridCell(): GridCell { return new GridCell(api.grok_GridCellWidget_Get_GridCell(this.dart)); }
  set gridCell(x: GridCell) { api.grok_GridCellWidget_Set_GridCell(this.dart, x.dart); }

  get bounds(): Rect { return Rect.fromDart(api.grok_GridCellWidget_Get_Bounds(this.dart)); }

  render(): void { api.grok_GridCellWidget_Render(this.dart); }

  /** Releases the widget: its subscriptions, its resize observer and its entry in {@link Widget.getAll}.
   * Call it when the widget is no longer shown; it cannot be used afterwards.
   * @example
   * const w = DG.GridCellWidget.fromGridCell(grid.cell('age', 0), {width: 200, height: 40});
   * host.appendChild(w.root);
   * // ... later
   * w.detach();
   * w.root.remove(); */
  detach(): void { api.grok_Widget_Kill(this.root); }
}

export type GridColumnTooltipType = 'Default' | 'None' | 'Form' | 'Columns';

/** Predefined column width policies used by {@link Grid.setColumnsWidthType} and {@link GridColumn.setWidthType}. */
export enum ColumnWidthType {
  Minimal = 'Minimal',
  Compact = 'Compact',
  Optimal = 'Optimal',
  Maximal = 'Maximal',
}

/** Represents a grid column */
export class GridColumn<TData = any> {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  static fromDart(dart: any): GridColumn | null {
    return dart == null ? null : new GridColumn(dart);
  }

  /** A {@link Grid} this column is associated with */
  get grid(): Grid {
    return toJs(api.grok_GridColumn_Get_Grid(this.dart));
  }

  /** @returns Corresponding table column, or null. */
  get column(): Column<TData> | null {
    let col = api.grok_GridColumn_Get_Column(this.dart);
    return col === null ? null : toJs(col);
  }

  /** Index of the column. */
  get idx(): number {
    return api.grok_GridColumn_Get_Idx(this.dart);
  }

  pin(): void {api.grok_Grid_pinColumns(api.grok_GridColumn_Get_Grid(this.dart), [this.dart]); }
  unpin(): void {api.grok_Grid_unpinColumns(api.grok_GridColumn_Get_Grid(this.dart), [this.dart]); }

  /** @returns Column name. */
  get name(): string { return api.grok_GridColumn_Get_Name(this.dart); }
  set name(x: string) { api.grok_GridColumn_Set_Name(this.dart, x); }

  /** Cell style used for rendering data cells */
  get contentCellStyle(): GridCellStyle { return api.grok_GridColumn_Get_ContentCellStyle(this.dart); }

  /** Cell style used for rendering header cells */
  get headerCellStyle(): GridCellStyle { return api.grok_GridColumn_Get_HeaderCellStyle(this.dart); }

  /** Column width in pixels.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/resize/resize-columns} */
  get width(): number { return api.grok_GridColumn_Get_Width(this.dart); }
  set width(x: number) { api.grok_GridColumn_Set_Width(this.dart, x); }

  /** Background color as a 4-byte ARGB number (see {@link Color}). */
  get backColor(): number { return api.grok_GridColumn_Get_BackColor(this.dart); }
  set backColor(x: number) { api.grok_GridColumn_Set_BackColor(this.dart, x); }

  /** Column format.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/html-cells/html-markup-cells} */
  get format(): string { return api.grok_GridColumn_Get_Format(this.dart); }
  set format(x: string) { api.grok_GridColumn_Set_Format(this.dart, x); }

  /** @returns Cell type. */
  get cellType(): string { return api.grok_GridColumn_Get_CellType(this.dart); }
  set cellType(x: string) { api.grok_GridColumn_Set_CellType(this.dart, x); }

  /** Grid cell renderer. */
  get renderer(): GridCellRenderer { return toJs(api.grok_GridColumn_Get_Renderer(this.dart)); }
  set renderer(x: GridCellRenderer) { api.grok_GridColumn_Set_Renderer(this.dart, toDart(x)); }

  /** Column visibility.  */
  get visible(): boolean { return api.grok_GridColumn_Get_Visible(this.dart); }
  set visible(x: boolean) { api.grok_GridColumn_Set_Visible(this.dart, x); }

  /** Custom colors for categories.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/color-coding/category-colors} */
  get categoryColors(): { [s: string]: number } { return api.grok_GridColumn_Get_CategoryColors(this.dart); }
  set categoryColors(x: { [s: string]: number }) { api.grok_GridColumn_Set_CategoryColors(this.dart, x); }

  /** Whether the column is editable. */
  get editable(): boolean { return api.grok_GridColumn_Get_Editable(this.dart); }
  set editable(x: boolean) { api.grok_GridColumn_Set_Editable(this.dart, x); }

  /** Whether the column is selected. */
  get selected(): boolean { return api.grok_GridColumn_Get_Selected(this.dart); }
  set selected(x: boolean) { api.grok_GridColumn_Set_Selected(this.dart, x); }

  /** Tooltip type, specific to this column. */
  get tooltipType(): GridColumnTooltipType { return api.grok_GridColumn_Get_TooltipType(this.dart); }
  set tooltipType(x: GridColumnTooltipType) { api.grok_GridColumn_Set_TooltipType(this.dart, x); }

  /** Tooltip form. Also requires {@link tooltipType} to be 'Form'. */
  get tooltipForm(): string { return api.grok_GridColumn_Get_TooltipForm(this.dart); }
  set tooltipForm(x: string) { api.grok_GridColumn_Set_TooltipForm(this.dart, x); }

  /** Tooltip columns. Also requires {@link tooltipType} to be 'Columns'. */
  get tooltipColumns(): string[] { return api.grok_GridColumn_Get_TooltipColumns(this.dart); }
  set tooltipColumns(x: string[]) { api.grok_GridColumn_Set_TooltipColumns(this.dart, x); }

  /** isTextColorCoded. Whether to apply color to the text or background. */
  get isTextColorCoded(): boolean { return api.grok_GridColumn_Get_isTextColorCoded(this.dart); }
  set isTextColorCoded(x: boolean) { api.grok_GridColumn_Set_isTextColorCoded(this.dart, x); }

  /** A script that returns cell value, using the "gridCell" parameter.
   * See example: ApiSamples/grid/advanced/dynamic-value-retrieval.js */
  get onPrepareValueScript(): string { return api.grok_GridColumn_Get_OnPrepareValueScript(this.dart); }
  set onPrepareValueScript(x: string) { api.grok_GridColumn_Set_OnPrepareValueScript(this.dart, x); }

  /** Left border (in pixels in the virtual viewport) */
  get left(): number { return api.grok_GridColumn_Get_Left(this.dart); }

  /** Right border (in pixels in the virtual viewport) */
  get right(): number { return api.grok_GridColumn_Get_Right(this.dart); }

  /** Returns all visible cells */
  getVisibleCells(): Iterable<GridCell> { return this.grid.getVisibleCells(this); }

  /** Grid column settings. */
  get settings(): any | null { return api.grok_GridColumn_Get_Settings(this.dart); }
  set settings(s: any | null) { api.grok_GridColumn_Set_Settings(this.dart, s); }

  /** Use this field to keep arbitrary auxiliary data. It is serialized as JSON, so be careful. See also {@link temp}. */
  get tags(): {[indexer: string]: any} { return api.grok_GridColumn_Get_Tags(this.dart); }

  /** Use this field to keep auxiliary data. It is not serialized. See also {@link tags}. */
  get temp(): {[indexer: string]: any} { return api.grok_GridColumn_Get_Temp(this.dart); }

  /** Returns null if column is editable, or the reason of not being editable, otherwise */
  checkEditable(): string { return api.grok_GridColumn_CheckEditable(this.dart); }

  /** Moves the specified column to the specified position */
  move(position: number) { api.grok_GridColumnList_Move(this.grid.columns.dart, this.dart, position); }

  /** Number of pixels required to render the longest element in the column. */
  getDataWidth(): number { return api.grok_GridColumn_GetDataWidth(this.dart); }

  /** If this column is not entirely visible, scrolls the grid horizontally to show it. */
  scrollIntoView(): void { api.grok_GridColumn_ScrollIntoView(this.dart); }

  /** Sets the column's width using one of the predefined policies (Minimal / Compact / Optimal / Maximal).
   * Same as Grid's right-click menu → "Column Sizing". */
  setWidthType(type: ColumnWidthType, extraWidth?: number): void {
    api.grok_GridColumn_SetWidthType(this.dart, type, extraWidth);
  }
}

/** Represents grid columns. */
export class GridColumnList {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  /** Row header column. */
  get rowHeader(): GridColumn | null {
    return this.byIndex(0);
  }

  /** Returns a grid column by index, or null if it does not exist. */
  byIndex(index: number): GridColumn | null {
    return GridColumn.fromDart(api.grok_GridColumnList_ByIndex(this.dart, index));
  }

  /** Returns a grid column by name, or null if it does not exist. */
  byName(columnName: string): GridColumn | null {
    return GridColumn.fromDart(api.grok_GridColumnList_ByName(this.dart, columnName));
  }

  /** Sets column order.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/order/order-columns}
   *  @param columnNames - Order of columns. */
  setOrder(columnNames: string[]): void {
    api.grok_GridColumnList_SetOrder(this.dart, columnNames);
  }

  /** Shows the specified columns (and hides the rest).
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/resize/hide-columns}
   *  @param columnNames - Names of the columns to show. */
  setVisible(columnNames: string[]): void {
    api.grok_GridColumnList_SetVisible(this.dart, columnNames);
  }

  /** GridColumnList length. */
  get length(): number {
    return api.grok_GridColumnList_Get_Length(this.dart);
  }

  /** Adds a new column to the grid (but not to the underlying dataframe). */
  add(options: {gridColumnName?: string, cellType: string, index?: number}): GridColumn {
    return api.grok_GridColumnList_Add(this.dart, options.cellType, options?.gridColumnName, options?.index);
  }

  /** Adds a column whose cells show a viewer over the rows of another table that belong to the row: those whose
   * `tableKeyColumns` have the values of the row's `keyColumns`. The tables are not synced, and the column takes what
   * it set up with it when removed.
   * Throws when the viewer cannot be shown in cells, or a table has no such key column.
   * @param viewerType  A viewer that a trellis plot can show, such as `DG.VIEWER.HISTOGRAM`.
   * @param table  The table with the rows to show, such as compounds in a grid of clusters.
   * @param keyColumns  Key columns of the grid's table.
   * @param tableKeyColumns  The columns of `table` they match, in the same order.
   * @param options  Properties of the viewer; the columns not named here are picked automatically.
   * @returns The new column, named after what the viewer shows; set `name` and `width` to change that.
   * @example
   * grid.columns.addViewer(DG.VIEWER.SCATTER_PLOT, compounds, ['id'], ['cluster_id'], {xColumnName: 'LogP', yColumnName: 'pIC50'});
   * @see {@link https://public.datagrok.ai/js/samples/grid/advanced/linked-viewers} */
  addViewer<T extends ViewerType>(viewerType: T, table: DataFrame, keyColumns: string[], tableKeyColumns: string[],
    options?: ViewerClass<T> extends Viewer<infer TSettings> ? ViewerOptions<TSettings> : never): GridColumn {
    return api.grok_GridColumnList_AddViewer(this.dart, viewerType, table.dart, keyColumns, tableKeyColumns,
      options ? JSON.stringify(options) : null);
  }

  /** Removes a grid column at the specified position. */
  removeAt(index: number) { api.grok_GridColumnList_RemoveAt(this.dart, index); }

  /** Removes all columns. */
  clear() { api.grok_GridColumnList_Clear(this.dart); }
}

/** DataFrame-bound viewer that contains {@link Form} */
export class FormViewer extends Viewer<IFormSettings> {
  constructor(dart: any) {
    super(dart);
  }

  /** Creates a new default form for the specified columns. */
  static createDefault(df: DataFrame, options?: {columns?: string[]}): FormViewer {
    return new FormViewer(api.grok_FormViewer_CreateDefault(df.dart, options?.columns));
  }

  get form(): Form { return api.grok_FormViewer_Get_Form(this.dart); }

  get editable(): boolean { return api.grok_FormViewer_Get_Editable(this.dart); }
  set editable(x: boolean) { api.grok_FormViewer_Set_Editable(this.dart, x); }

  get designMode(): boolean { return api.grok_FormViewer_Get_DesignMode(this.dart); }
  set designMode(x: boolean) { api.grok_FormViewer_Set_DesignMode(this.dart, x); }

  /** Rebuilds the form for the given subset of columns (replaces any current layout). */
  buildForm(columnNames: string[]): void { api.grok_FormViewer_BuildForm(this.dart, columnNames); }

  /** Effective row index the form currently shows; honours `syncMode`
   *  (`Current` → dataFrame.currentRow, `Mouse Over` → mouseOverRow, `None`
   *  → an independent internal row). Returns -1 when no row is selected. */
  get row(): number { return api.grok_FormViewer_Get_Row(this.dart); }
}


/** Represents a form that can be user-designed or edited. */
export class Form {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  /** Creates a new grid. */
  static forDataFrame(df: DataFrame, options?: {columns?: string[]}): Form {
    return api.grok_Form_ForDataFrame(df.dart, options?.columns);
  }

  /** When in editable mode, users can edit field values. */
  get editable(): boolean { return api.grok_Form_Get_Editable(this.dart); }
  set editable(x: boolean) { api.grok_Form_Set_Editable(this.dart, x); }

  /** When in design mode, users can move form controls. */
  get designMode(): boolean { return api.grok_Form_Get_DesignMode(this.dart); }
  set designMode(x: boolean) { api.grok_Form_Set_DesignMode(this.dart, x); }

  /** Data frame row bound to the form. */
  get row(): Row { return new Row(api.grok_Form_Get_DataFrame(this.dart), api.grok_Form_Get_RowIdx(this.dart)); }
  set row(row: Row) { api.grok_Form_Set_Row(this.dart, row.toDart()); }

  /** Serialized form content. Use it for persistence purposes. */
  get state() { return api.grok_Form_Get_State(this.dart); }
  set state(s: string) { api.grok_Form_Set_State(this.dart, s); }
}


/** High-performance, flexible spreadsheet control */
/**
 * What a {@link Grid} needs from an editing engine over its frame (see
 * {@link Grid.attachEditor}): the grid reports edits through `beginEdit` /
 * `commitEdit`, paints from `isChanged` / `errorOf`, and gates editing on
 * `writableColumns` / `isSaving`. `DG.DomainFrameEditor` is the platform's
 * implementation; the editor itself subscribes to no grid events.
 */
export interface IFrameEditor {
  beginEdit(row: number): void;
  /** [original] is the value the edit replaced, when the grid knows it (typing and pasting);
   * a paste also writes into rows {@link beginEdit} was never called for. */
  commitEdit(row: number, column: string, original?: unknown): void;
  isChanged(row: number, column: string): boolean;
  errorOf(row: number, column: string): {message: string; kind: 'error' | 'refused' | 'conflict'} | null;
  /** Whether this one cell may be edited — the row dimension {@link writableColumns}
   * cannot express (a per-row right, a draft the caller may not insert). */
  canEdit(row: number, column: string): boolean;
  /** Why the cell may not be edited, in the user's own vocabulary (the row's name, the
   * column's caption) — the grid's refusal message; optional, a generic one otherwise. */
  refusalOf?(row: number, column: string): string | null;
  /** Told that the host refused an edit of that cell, once per attempt — how a refusal the GRID
   * detects reaches the editor's error channel (`DomainFrameEditor.onRefused`), and a host's
   * status line; optional. */
  refuse?(row: number, column: string, message: string): void;
  /** The columns the user may edit; null (or empty) when NOTHING in the frame can
   * be edited — the whole grid is read-only. */
  readonly writableColumns: string[] | null;
  readonly isSaving: boolean;
  readonly onChanged: Observable<unknown>;
  /** Fires with the NEW frame when the editor rebuilt it — the grid rebinds. */
  readonly onRefreshed: Observable<DataFrame>;
  readonly onSavingChanged: Observable<boolean>;
}

export class Grid extends Viewer<IGridSettings> {
  /** Background of a cell with an unsaved edit. Canvas ARGB ints, matching the
   * platform's own in-grid editing — cell backgrounds are painted on the canvas,
   * so they are not CSS-token territory. The amber and the orange have no
   * {@link Color} equivalent; the red is the platform's own grid warning. */
  static readonly DIRTY_CELL_COLOR = 0xFFFFF3CD;    // soft amber: unsaved edit
  static readonly INVALID_CELL_COLOR = Color.gridWarningBackground;
  static readonly CONFLICT_CELL_COLOR = 0xFFFFE0B2; // soft orange: dismissed version conflict

  private _editor: IFrameEditor | null = null;
  private _editorSubs: {unsubscribe(): void}[] = [];

  constructor(dart: any) {
    super(dart);
  }

  /** Creates a new grid. */
  static create(table: { dart: any; }): Grid {
    return new Grid(api.grok_Grid_Create(table.dart));
  }

  /** Creates a new grid from a list of items (rows) and their properties (columns).
   * Rows added to the grid's table later read as empty until edited, which creates a plain object item for them. */
  static fromProperties(items: any[], props: Property[]): Grid {
    const t = DataFrame.create(items.length);
    for (let p of props)
      t.columns.addNewVirtual(p.name,
        (i: number) => items[i] == null ? null : p.get(items[i]), p.propertyType,
        p.set == null ? null : ((i: number, x: any) => p.set(items[i] ??= {}, x)));
    return Grid.create(t);
  }

  /** The editing engine attached through {@link attachEditor}, or null. */
  get editor(): IFrameEditor | null { return this._editor; }

  /**
   * Makes this grid the host of [editor] (replacing any previous one): in-grid
   * edits are reported to it, its state paints the cells (amber pending, red
   * invalid, orange conflict, the message as the tooltip), every `~` service
   * column is hidden and locked, and editability follows
   * `editor.writableColumns` / `editor.isSaving` per column and
   * `editor.canEdit` per cell. The grid never writes the editing state itself —
   * the editor is its single writer.
   *
   * ```ts
   * const editor = await DG.DomainFrameEditor.attach(df, grok.dapi.domains.table('grit.issue'));
   * const grid = DG.Grid.create(df);
   * DG.DomainObjectHandler.decorateGrid(grid, 'grit.issue', df);
   * grid.attachEditor(editor);
   * ```
   */
  attachEditor(editor: IFrameEditor): void {
    this.detachEditor();
    this._editor = editor;
    const sub = (s: {unsubscribe(): void}) => this._editorSubs.push(s);
    // the platform has no per-CELL editability hook (GridColumn.editable / checkEditable are
    // per column), so a row the editor refuses is caught after the fact: the value the cell
    // held when it became current goes back in.
    let before: {row: number, column: string, value: any} | null = null;
    // an edit attempt on a locked cell repeats with every keystroke, so the refusal is said ONCE
    // for the cell the user is on, and again only after the current cell moved
    let refused: string | null = null;
    const refuse = (row: number | null | undefined, column: string | null | undefined) => {
      if (row == null || column == null || column.startsWith('~'))
        return;
      if (!editor.isSaving && editor.canEdit(row, column))
        return;
      const at = `${row}:${column}`;
      if (refused === at)
        return;
      refused = at;
      const message = editor.isSaving ? 'Saving — the table is read-only until it finishes'
        : editor.refusalOf?.(row, column) ?? 'This column is read-only';
      balloon.warning(message);
      editor.refuse?.(row, column, message);
    };
    sub(this.onCurrentCellChanged.subscribe((gc) => {
      const cell = gc?.dart == null ? null : gc;
      const row = cell?.tableRowIndex;
      const column = cell?.tableColumn?.name;
      before = row == null || column == null ? null : {row: row, column: column, value: cell!.cell.value};
      // the grid echoes the current cell once more after a double-click: only a move to ANOTHER
      // cell makes the refusal sayable again
      if (refused !== (before == null ? null : `${before.row}:${before.column}`))
        refused = null;
      if (row != null)
        editor.beginEdit(row);
    }));
    // a paste reports all its cells in one go: it is refused with one message
    let refusedNow = false;
    // the raw event, not onCellValueEdited: only its args carry the replaced value
    const onEdited = api.grok_OnObjectEvent(this.dart, 'd4-grid-cell-value-edited', (x: any) => {
      const gc: GridCell = toJs(x);
      const row = gc?.tableRowIndex;
      const column = gc?.tableColumn?.name;
      if (row == null || column == null || column.startsWith('~'))
        return;
      const args = new EventData(x).args;
      const original = args.oldValue === INT_NULL ? null : args.oldValue;
      if (editor.canEdit(row, column)) {
        editor.commitEdit(row, column, original);
        return;
      }
      if ('oldValue' in args)
        gc.setValue(original, false);
      else if (before != null && before.row === row && before.column === column)
        gc.setValue(before.value, false);
      if (refusedNow)
        return;
      refusedNow = true;
      queueMicrotask(() => refusedNow = false);
      refuse(row, column);
    });
    sub({unsubscribe: () => new StreamSubscription(onEdited).cancel()});
    // a locked COLUMN opens no editor at all, so the attempt shows up only as the key that asked
    // for it — the triggers d4 itself edits on (`grid_editors.dart`: alphanumerics, Enter,
    // Delete/Backspace, a double-click)
    const overlay = this.overlay;
    const onKeyDown = (e: KeyboardEvent) => {
      const key = e.key;
      if (!(e.ctrlKey || e.metaKey || e.altKey) &&
          (key.length === 1 || key === 'Enter' || key === 'Backspace' || key === 'Delete'))
        refuse(before?.row, before?.column);
    };
    if (overlay != null) {
      overlay.addEventListener('keydown', onKeyDown);
      sub({unsubscribe: () => overlay.removeEventListener('keydown', onKeyDown)});
    }
    sub(this.onCellDoubleClick.subscribe((gc) => refuse(gc?.tableRowIndex, gc?.tableColumn?.name)));
    sub(editor.onChanged.subscribe(() => this.invalidate()));
    sub(editor.onRefreshed.subscribe((df) => {
      this.dataFrame = df;
      this._applyEditor();
    }));
    sub(editor.onSavingChanged.subscribe(() => this._applyEditor()));
    // a host that repoints the grid at another frame (u2's grid follows its source) starts the
    // grid columns over — the per-column locks go with them and have to be re-applied
    sub(this.onDataFrameChanged.subscribe(() => this._applyEditor()));
    sub(this.onCellPrepare((gc) => {
      if (!gc.isTableCell)
        return;
      const row = gc.tableRowIndex;
      const column = gc.tableColumn?.name;
      if (row == null || column == null)
        return;
      const error = editor.errorOf(row, column);
      if (error != null)
        gc.style.backColor = error.kind === 'conflict' ? Grid.CONFLICT_CELL_COLOR : Grid.INVALID_CELL_COLOR;
      else if (editor.isChanged(row, column))
        gc.style.backColor = Grid.DIRTY_CELL_COLOR;
    }));
    sub(this.onCellTooltip((gc, x, y) => {
      if (!gc.isTableCell)
        return false;
      const row = gc.tableRowIndex;
      const column = gc.tableColumn?.name;
      const error = row == null || column == null ? null : editor.errorOf(row, column);
      if (error == null)
        return false;
      tooltip.show(error.message, x, y);
      return true;
    }));
    this._applyEditor();
  }

  /** Releases the editor's subscriptions; the grid keeps its frame and columns. */
  detachEditor(): void {
    for (const s of this._editorSubs)
      s.unsubscribe();
    this._editorSubs = [];
    if (this._editor != null)
      this.props.showReadOnlyNotifications = true;
    this._editor = null;
  }

  detach(): void {
    this.detachEditor();
    super.detach();
  }

  /** Service columns hidden and locked; read-only degradation and column
   * security in the platform's own shape: the whole grid when `writableColumns`
   * is null or empty (or while a save is in flight), per column otherwise. */
  private _applyEditor(): void {
    const editor = this._editor;
    if (editor == null)
      return;
    const writable = editor.writableColumns;
    const editable = writable != null && writable.length > 0 && !editor.isSaving;
    this.props.allowEdit = editable;
    // the grid answers a refused edit itself — a generic message, one balloon per KEYSTROKE
    // (d4 `grid_editors.dart` `requestEdit`); the editor's own refusal replaces it (see
    // {@link attachEditor}), so the built-in one is off while an editor is attached
    this.props.showReadOnlyNotifications = false;
    for (let i = 0; i < this.columns.length; i++) {
      const gc = this.columns.byIndex(i);
      if (gc == null)
        continue;
      const name = gc.name ?? '';
      if (name.startsWith('~')) {
        gc.visible = false;
        gc.editable = false;
      }
      else
        gc.editable = editable && writable!.includes(name);
    }
  }

  /** Grid columns. */
  get columns(): GridColumnList {
    return new GridColumnList(api.grok_Grid_Get_Columns(this.dart));
  }

  /** Returns a column with the specified name. */
  col(name: string): GridColumn | null {
    return this.columns.byName(name);
  }

  /** Returns the grid cell at the specified position; both argument orders are accepted, the (row, column)
   * one matches {@link DataFrame.cell}. */
  cell(gridRow: number, columnName: string): GridCell;
  cell(columnName: string, gridRow: number): GridCell;
  cell(a: string | number, b: number | string): GridCell {
    return typeof a === 'number' ? GridCell.fromColumnRow(this, b as string, a) : GridCell.fromColumnRow(this, a, b as number);
  }

  /**
   * Occurs before the grid cell is rendered. Call `args.preventDefault()` to suppress the standard
   * rendering and draw your own via `args.g` within `args.bounds`.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/events/custom-cell-rendering-indexes}
   * See also {@link onCellRendered}. */
  get onCellRender(): Observable<GridCellRenderArgs> {
    return __obs('d4-grid-cell-render', this.dart);
  }

  /**
   * Occurs after the grid cell has been rendered. See also {@link onCellRender}.
   **/
  get onCellRendered(): Observable<GridCellRenderArgs> {
    return __obs('d4-grid-cell-rendered', this.dart);
  }


  get canvas(): HTMLCanvasElement {
    return api.grok_Grid_Get_Canvas(this.dart);
  }


  get overlay(): HTMLCanvasElement {
    return api.grok_Grid_Get_Overlay(this.dart);
  }

  /** List of columns the grid is sorted by. */
  get sortByColumns(): Column[] { return toJs(api.grok_Grid_Get_SortByColumns(this.dart)); }

  /** Sort directions for [sortByColumns]: true = ascending order, false = descending order. */
  get sortTypes(): boolean[] { return api.grok_Grid_Get_SortTypes(this.dart); }

  /**
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/events/custom-cell-prepare}
   */
  onCellPrepare(callback: (cell: GridCell) => any): StreamSubscription {
    return _sub(api.grok_Grid_OnCellPrepare(this.dart, (dcell: any) => {
      return callback(new GridCell(dcell));
    }));
  }

  /**
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/events/custom-cell-tooltip}
   */
  onCellTooltip(callback: (cell: GridCell, x: number, y: number) => any): StreamSubscription {
    return _sub(api.grok_Grid_OnCellTooltip(this.dart, (dcell: any, x: any, y: any) => {
      return callback(new GridCell(dcell), x, y);
    }));
  }

  /** Returns a grid cell at the specified position, or null if there is none.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/advanced/hit-test} */
  hitTest(x: number, y: number): GridCell | null {
    return toJs(api.grok_Grid_HitTest(this.dart, x, y));
  }

  /** Sorts rows by the specified [columns] (names or objects).
   *  Specify sort directions via the [orders] array (true = ascending, false = descending);
   *  when [orders] is omitted, sorts in ascending order. */
  sort(columns: string[] | Column[], orders: boolean[] | null = null): Grid {
    api.grok_Grid_Sort(this.dart, (columns as any[]).map((c: string | Column) => c instanceof Column ? c.dart : c), orders);
    return this;
  }

  /** Sorts the rows, using the specified comparer that accepts indexes.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/order/order-rows-by-comparer}
   * Also, @see setRowOrder */
  sortIndexes(indexComparer: (a: number, b: number) => number): Grid {
    let indexes = _identityInt32(this.table.rowCount);
    indexes.sort(indexComparer);
    this.setRowOrder(<number[]><unknown>indexes);
    return this;
  }

  /** Returns the order of rows in the table. */
  getRowOrder(): Int32Array {
    return api.grok_Grid_GetRowOrder(this.dart);
  }

  /** Sets the order or rows in the table.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/order/order-rows}
   * Also, @see sortIndexes */
  setRowOrder(indexes: number[]): Grid {
    api.grok_Grid_SetRowOrder(this.dart, indexes);
    return this;
  }

  /** Pinned rows. */
  get pinnedRows(): Iterable<number> {
    return _toIterable(api.grok_Grid_Get_PinnedRows(this.dart));
  }

  /** Returns a grid cell at the specified position.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/navigate/scroll-to-cell}
   */
  scrollToCell(column: string | Column, row: number): void {
    api.grok_Grid_ScrollToCell(this.dart, toDart(column), row);
  }

  /** Scrolls the grid to the specified position.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/navigate/scroll-to-pixels}
   */
  scrollToPixels(x: number, y: number): void {
    api.grok_Grid_ScrollToPixels(this.dart, x, y);
  }

  /** Causes the grid to repaint.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/advanced/invalidate}
   **/
  invalidate(): void { api.grok_Grid_Invalidate(this.dart); }

  /** Vertical scroll bar.
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/navigate/scroll-bars}
   */
  get vertScroll(): RangeSlider {
    return toJs(api.grok_Grid_Get_VertScroll(this.dart));
  }

  /** Converts table row index to grid index. See also {@link gridRowToTable} */
  tableRowToGrid(tableRow: number): number { return api.grok_Grid_TableRowToGrid(this.dart, tableRow); }

  /** Converts grid row index to table index. See also {@link tableRowToGrid} */
  gridRowToTable(gridRow: number): number { return api.grok_Grid_GridRowToTable(this.dart, gridRow); }

  /** Horizontal scroll bar */
  get horzScroll(): RangeSlider {
    return toJs(api.grok_Grid_Get_HorzScroll(this.dart));
  }

  /** Column labels height */
  get colHeaderHeight(): number {
    return toJs(api.grok_Grid_Get_ColHeaderHeight(this.dart));
  }

  /** Resets rows height */
  resetRowHeight(): void { api.grok_Grid_ResetRowHeight(this.dart); }

  /** Column labels box */
  get colHeaderBox(): Rect {
    return toJs(api.grok_Grid_Get_ColHeaderRect(this.dart));
  }

  /** Forces the grid to execute calculations that were postponed before the next rendering (such as recalculating layout).
   * Call it in case the client code changes column widths and needs to access the new recalculated layout. */
  runPostponedComputations(): void {
    api.grok_CanvasViewer_RunPostponedComputations(this.dart);
  }

  /**
   * Sample: {@link https://public.datagrok.ai/js/samples/grid/resize/resize-events}
   */
  get onColumnResized(): Observable<any> {
    return __obs('d4-grid-column-resized', this.dart);
  }

  /** Sample: {@link https://public.datagrok.ai/js/samples/grid/resize/resize-events} */
  get onRowsResized(): Observable<any> { return __obs('d4-grid-rows-resized', this.dart); }

  /** Sample: {@link https://public.datagrok.ai/js/samples/grid/order/order-rows} */
  get onRowsSorted(): Observable<any> { return __obs('d4-grid-rows-sorted', this.dart); }
  /** Fires when rows are pinned or unpinned. */
  get onPinnedRowsChanged(): Observable<any> { return __obs('d4-grid-pinned_rows-changed', this.dart); }

  /** Fires after the user edits a cell value; emits the edited {@link GridCell}. */
  get onCellValueEdited(): Observable<GridCell> { return __obs('d4-grid-cell-value-edited', this.dart); }
  /** Fires when the current (focused) grid cell changes. */
  get onCurrentCellChanged(): Observable<GridCell> { return __obs('d4-grid-current-cell-changed', this.dart); }
  /** Fires when the mouse enters a cell. */
  get onCellMouseEnter(): Observable<GridCell> { return __obs('d4-grid-cell-mouse-enter', this.dart); }
  /** Fires when the mouse leaves a cell. */
  get onCellMouseLeave(): Observable<GridCell> { return __obs('d4-grid-cell-mouse-leave', this.dart); }

  /** Fires when a cell is clicked. */
  get onCellClick(): Observable<GridCell> { return __obs('d4-grid-cell-click', this.dart); }
  /** Fires when a cell is double-clicked. */
  get onCellDoubleClick(): Observable<GridCell> { return __obs('d4-grid-cell-double-click', this.dart); }
  /** Fires on mouse-down over a cell, before the click is processed. */
  get onCellMouseDown(): Observable<GridCell> { return __obs('d4-grid-cell-mouse-down', this.dart); }
  /** Fires on key-down while a cell has focus. */
  get onCellKeyDown(): Observable<GridCell> { return __obs('d4-grid-cell-key-down', this.dart); }
  /** Fires when the mouse enters a row. */
  get onRowEnter(): Observable<GridCell> { return __obs('d4-grid-row-enter', this.dart); }

  /** Fires before the overlay (interactive layer) is drawn; `preventDefault()` to draw it yourself. */
  get onBeforeDrawOverlay(): Observable<EventData> { return __obs('d4-grid-before-draw-overlay', this.dart); }
  /** Fires after the overlay is drawn — draw on top of the grid here. */
  get onAfterDrawOverlay(): Observable<EventData> { return __obs('d4-grid-after-draw-overlay', this.dart); }
  /** Fires before the cell content is drawn. */
  get onBeforeDrawContent(): Observable<EventData> { return __obs('d4-grid-before-draw-content', this.dart); }
  /** Fires after the cell content is drawn. */
  get onAfterDrawContent(): Observable<EventData> { return __obs('d4-grid-after-draw-content', this.dart); }
  /** Fires before a cell tooltip is shown; `preventDefault()` to suppress it or supply your own. */
  get onTooltipCreating(): Observable<GridTooltipArgs> { return __obs('d4-grid-show-tooltip', this.dart) };
  /** Fires when a link inside a cell of this grid is clicked; `args.gridCell` and `args.link`. */
  get onGridCellLinkClicked(): Observable<EventData<GridCellArgs>> {return __obs('d4-grid-cell-link-clicked-local', this.dart); }

  /** Returns currently visible cells */
  getVisibleCells(column: GridColumn | null = null): Iterable<GridCell> {
    return _toIterable(api.grok_Grid_GetVisibleCells(this.dart, column?.dart))
  }

  /** Resizes the grid to fit the content */
  autoSize(maxWidth: number, maxHeight: number, minWidth?: number, minHeight?: number, autoSizeOnDataChange?: boolean): void {
    api.grok_Grid_AutoSize(this.dart, maxWidth, maxHeight, minWidth, minHeight, autoSizeOnDataChange);
  }

  /** Applies a column-width policy (Minimal / Compact / Optimal / Maximal) to the given columns,
   * or to all columns when `columns` is omitted. Same as Grid's right-click menu → "Column Sizing". */
  setColumnsWidthType(type: ColumnWidthType, columns?: GridColumn[]): void {
    api.grok_Grid_SetColumnsWidthType(this.dart, type, columns?.map((c) => c.dart) ?? null);
  }

  /** Renders the content of this grid to the specified canvas and bounds. */
  render(g: CanvasRenderingContext2D, bounds: Rect) {
    api.grok_Grid_Render(this.dart, g, bounds.toDart());
  }
}


export type HorzAlign = 'right' | 'center' | 'left';
export type VertAlign = 'top' | 'center' | 'bottom';
export type TextWrap = 'auto' | 'none' | 'new line' | 'words' | 'characters' | 'ellipsis';


/** Represents grid cell style. */
export class GridCellStyle {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  static create(): GridCellStyle {
    return new GridCellStyle(api.grok_GridCellStyle_Create());
  }

  /** Font. Example: 12px Verdana */
  get font(): string { return api.grok_GridCellStyle_Get_Font(this.dart); }
  set font(x: string) { api.grok_GridCellStyle_Set_Font(this.dart, x); }

  get horzAlign(): HorzAlign | null { return api.grok_GridCellStyle_Get_HorzAlign(this.dart); }
  set horzAlign(x: HorzAlign | null) { api.grok_GridCellStyle_Set_HorzAlign(this.dart, x); }

  get marker(): string { return api.grok_GridCellStyle_Get_Marker(this.dart) ?? ''; }
  set marker(x: string) { api.grok_GridCellStyle_Set_Marker(this.dart, x); }

  get marginLeft(): number { return api.grok_GridCellStyle_Get_MarginLeft(this.dart) ?? 0; }
  set marginLeft(x: number) { api.grok_GridCellStyle_Set_MarginLeft(this.dart, x); }

  /** Text color (RGBA-encoded) */
  get textColor(): number { return api.grok_GridCellStyle_Get_TextColor(this.dart); }
  set textColor(x: number) { api.grok_GridCellStyle_Set_TextColor(this.dart, x); }
  get textColorHtml(): string { return Color.toHtml(this.textColor); }

  /** Background color (RGBA-encoded) */
  get backColor(): number { return api.grok_GridCellStyle_Get_BackColor(this.dart); }
  set backColor(x: number) { api.grok_GridCellStyle_Set_BackColor(this.dart, x); }
  get backColorHtml(): string { return Color.toHtml(this.backColor); }

  /** DOM Element to put in the cell */
  get element(): HTMLElement { return api.grok_GridCellStyle_Get_Element(this.dart); }
  set element(x: HTMLElement) { api.grok_GridCellStyle_Set_Element(this.dart, x); }

  /** Vertical text orientation */
  get textVertical(): boolean { return api.grok_GridCellStyle_Get_TextVertical(this.dart); }
  set textVertical(x: boolean) { api.grok_GridCellStyle_Set_TextVertical(this.dart, x); }

  get vertAlign(): VertAlign | null { return api.grok_GridCellStyle_Get_vertAlign(this.dart); }
  set vertAlign(x: VertAlign | null) { api.grok_GridCellStyle_Set_vertAlign(this.dart, x); }

  get textWrap(): TextWrap | null { return api.grok_GridCellStyle_Get_textWrap(this.dart); }
  set textWrap(x: TextWrap | null) { api.grok_GridCellStyle_Set_textWrap(this.dart, x); }
}


/** Grid cell rendering args. */
export class GridCellRenderArgs extends EventData {

  constructor(dart: any) {
    super(dart);
  }


  get g(): CanvasRenderingContext2D {
    return api.grok_GridCellRenderArgs_Get_G(this.dart);
  }

  /** Cell that is being rendered. */
  get cell(): GridCell {
    return new GridCell(api.grok_GridCellRenderArgs_Get_Cell(this.dart));
  }

  /** Cell bounds to render to. */
  get bounds(): Rect {
    const b = api.grok_GridCellRenderArgs_Get_Bounds(this.dart);
    return new Rect(b.x, b.y, b.width, b.height);
  }
}

export class GridTooltipArgs extends EventData {
  constructor(dart: any) {
    super(dart);
  }
  preventDefault(): void {
    api.grok_EventData_PreventDefault(this.dart);
  }

}


export class CanvasRenderer {
  get defaultWidth(): number | null {
    return null;
  }

  get defaultHeight(): number | null {
    return null;
  }

  getDefaultSize(gridColumn: GridColumn): {width?: number | null, height?: number | null} {
    return { width: this.defaultWidth, height: this.defaultHeight};
  }

  render(g: CanvasRenderingContext2D, x: number, y: number, w: number, h: number, value: any, context: any): void {
    throw 'Not implemented';
  }
}


export class GridCellRenderer<TData = any> extends CanvasRenderer {
  clip: boolean = true;

  get name(): string {
    throw '"name" property not implemented';
  }

  get cellType(): string {
    throw '"cellType" property not implemented';
  }

  renderSettings(gridColumn: GridColumn<TData>): Element | null { return null; }

  renderInternal(g: CanvasRenderingContext2D, x: number, y: number, w: number, h: number, gridCell: GridCell<TData>, cellStyle: GridCellStyle): void {
    try {
      if (this.clip) {
        g.save()
        g.beginPath();
        g.rect(x, y, w, h);
        g.clip();
      }
      this.render(g, x, y, w, h, new GridCell(gridCell), new GridCellStyle(cellStyle));
    }
    finally {
      if (this.clip)
        g.restore();
    }
  }

  static register(renderer: any): void {
    api.grok_GridCellRenderer_Register(renderer);
  }

  static byName(rendererName: string): GridCellRenderer | null {
    return api.grok_GridCellRenderer_ByName(rendererName);
  }

  hasContextValue(gridCell: GridCell<TData>): boolean { return false; }
  async getContextValue(gridCell: GridCell<TData>): Promise<any> { return null; }

  onKeyDown(gridCell: GridCell<TData>, e: KeyboardEvent): void { }
  onKeyPress(gridCell: GridCell<TData>, e: KeyboardEvent): void { }

  onMouseEnter(gridCell: GridCell<TData>, e: MouseEvent): void { }
  onMouseLeave(gridCell: GridCell<TData>, e: MouseEvent): void { }
  onMouseDown(gridCell: GridCell<TData>, e: MouseEvent): void { }
  onMouseUp(gridCell: GridCell<TData>, e: MouseEvent): void { }
  onMouseMove(gridCell: GridCell<TData>, e: MouseEvent): void { }
  onClick(gridCell: GridCell<TData>, e: MouseEvent): void { }
  onDoubleClick(gridCell: GridCell<TData>, e: MouseEvent): void { }
}

/** Proxy class for the Dart-based grid cell renderers. */
export class GridCellRendererProxy extends GridCellRenderer {
  dart: any;

  constructor(dart: any) {
    super();
    this.dart = dart;
  }

  get name(): string { return api.grok_GridCellRenderer_Get_CellType(this.dart); }
  get cellType(): string { return api.grok_GridCellRenderer_Get_CellType(this.dart); }

  render(g: CanvasRenderingContext2D, x: number, y: number, w: number, h: number, value: any, context: any): void {
    this.renderInternal(g, x, y, w, h, value, context);
  }

  renderInternal(g: CanvasRenderingContext2D, x: number, y: number, w: number, h: number, gridCell: GridCell, cellStyle: GridCellStyle): void {
    api.grok_GridCellRenderer_Render(this.dart, g, x, y, w, h, gridCell.dart);
  }
}


export class SemanticValue<T = any> {
  private readonly dart: any;
  public tags: {[key: string]: any};

  constructor(dart: any) {
    this.dart = dart;
    this.tags = new MapProxy(api.grok_SemanticValue_Get_Tags(this.dart), 'tags');
  }

  static fromValueType(value: any, semType: SemType | null, units?: string) {
    const v = new SemanticValue(api.grok_SemanticValue(value, semType));
    if (units)
      v.units = units;
    return v;
  }

  static fromTableCell(cell: Cell) {
    return new SemanticValue(api.grok_SemanticValue_FromTableCell(cell.dart));
  }

  static fromGridCell(gridCell: GridCell) {
    return new SemanticValue(api.grok_SemanticValue_FromGridCell(gridCell.dart));
  }

  static parse(s: string): SemanticValue { return api.grok_SemanticValue_Parse(s); }

  static registerRegExpDetector(semType: string, regexp: string, description?: string) {
    api.grok_SemanticValue_Register_RegExp_Detector(semType, regexp, description);
  }

  get value(): T { return api.grok_SemanticValue_Get_Value(this.dart); }
  set value(x: T) { api.grok_SemanticValue_Set_Value(this.dart, x); }

  get units(): any { return api.grok_SemanticValue_Get_Units(this.dart); }
  set units(x: any) { api.grok_SemanticValue_Set_Units(this.dart, x); }

  get dataType(): string { return api.grok_SemanticValue_Get_DataType(this.dart); }

  get semType(): string { return api.grok_SemanticValue_Get_SemType(this.dart); }
  set semType(x: string) { api.grok_SemanticValue_Set_SemType(this.dart, x); }

  getMeta(name: string): any { return api.grok_SemanticValue_Get_Meta(this.dart, name); }
  setMeta(name: string, value: any): void { api.grok_SemanticValue_Set_Meta(this.dart, name, toDart(value)); }

  get cell(): Cell { return api.grok_SemanticValue_Get_Cell(this.dart); }
  set cell(x: Cell) { api.grok_SemanticValue_Set_Cell(this.dart, toDart(x)); }

  get gridCell(): GridCell { return api.grok_SemanticValue_Get_GridCell(this.dart); }
  set gridCell(x: GridCell) { api.grok_SemanticValue_Set_GridCell(this.dart, toDart(x)); }

  get viewer(): Viewer { return api.grok_SemanticValue_Get_Viewer(this.dart); }
  set viewer(x: Viewer) { api.grok_SemanticValue_Set_Viewer(this.dart, toDart(x)); }
}


/** Proxy class for the Dart-based column grid. */
export class ColumnGrid extends Widget {
  constructor(public readonly dart: any) {
    super(api.grok_Widget_Get_Root(dart));
  }

  /** Creates a new grid. */
  static create(options?: {
    filter: (c: Column) => boolean;
    isColGrayedOut: (input: any) => any;
    gridOptions: { [key: string]: any };
    showMenuIcon: boolean;
  }): ColumnGrid {
    return new ColumnGrid(api.grok_ColumnGrid_Create(options?.filter ? (c: any) => options!.filter!(toJs(c)) : null,
      options?.isColGrayedOut ? (c: any) => options!.isColGrayedOut!(toJs(c)) : null, options?.gridOptions, options?.showMenuIcon));
  }

  /** Creates a new column manager grid. */
  static columnManager(dfSource?: DataFrame, filter?: (c: Column) => boolean, gridOptions?: { [key: string]: any }): ColumnGrid {
    return new ColumnGrid(api.grok_ColumnGrid_Create_ColumnManager(dfSource?.dart, filter, gridOptions));
  }

  /** Creates a new column reorder manager grid. */
  static columnReorderManagerDialog(df: DataFrame, title: string, options?: {
    dfSource?: Grid;
    filter?: (c: Column) => boolean;
    order?: Column[];
    checks?: (colName: string) => boolean;
    addAdditionalChecks?: (colName: string, additionalColumnName?: string) => boolean;
    additionalChecksName?: string;
    applyOrder?: (cg: ColumnGrid) => void;
    applyVisibility?: (cg: ColumnGrid) => void;
    gridOptions?: { [key: string]: any };
    addServiceColumns: boolean;
  }) : ColumnGrid {
    return new ColumnGrid(api.grok_ColumnGrid_Create_ColumnReorderManagerDialog(df.dart, title,
      toJs(options?.dfSource), options?.filter, options?.order?.map(c => c.dart), options?.checks, options?.addAdditionalChecks,
      options?.additionalChecksName ?? null, options?.applyOrder ? (cg: any) => options?.applyOrder?.(toJs(cg)) : null,
      options?.applyVisibility ? (cg: any) => options?.applyVisibility?.(toJs(cg)) : null,
      options?.gridOptions, options?.addServiceColumns));
  }

  /** Creates a new popup grid. */
  static popup(dfSource: DataFrame, options?: {
    filter?: (c: Column) => boolean;
    addEmpty?: boolean;
    widgetMode?: boolean;
    grayedOutColsMode?: boolean;
    serviceColsTagName?: string;
  }): ColumnGrid {
    return new ColumnGrid(api.grok_ColumnGrid_Create_Popup(dfSource.dart, options?.filter ? (c: any) => options!.filter!(toJs(c)) : null,
      options?.addEmpty ?? false, options?.widgetMode ?? false, options?.grayedOutColsMode ?? false, options?.serviceColsTagName ?? null));
  }

  /** Creates a new column selector grid. */
  static columnSelector(dfSource: DataFrame, options?: {
    checkAll?: boolean;
    filter?: (c: Column) => boolean;
    isChecked?: (c: Column) => boolean;
  }): ColumnGrid {
    return new ColumnGrid(api.grok_ColumnGrid_Create_ColumnSelector(dfSource.dart, options?.checkAll ?? false,
      options?.filter ? (c: any) => options!.filter!(toJs(c)) : null,
      options?.isChecked ? (c: any) => options!.isChecked!(toJs(c)) : null));
  }

  get dfColumns(): DataFrame { return toJs(api.grok_ColumnGrid_Get_DfColumns(this.dart)); }
  get dfSource(): DataFrame { return toJs(api.grok_ColumnGrid_Get_DfSource(this.dart)); }
  get grid(): Grid { return toJs(api.grok_ColumnGrid_Get_Grid(this.dart)); }
  get nameCol(): Column { return toJs(api.grok_ColumnGrid_Get_NameCol(this.dart)); }
  get typeNameCol(): Column { return toJs(api.grok_ColumnGrid_Get_TypeNameCol(this.dart)); }

  get filter(): (c: Column) => boolean { return api.grok_ColumnGrid_Get_Filter(this.dart); }
  set filter(f: (c: Column) => boolean) { api.grok_ColumnGrid_Set_Filter(this.dart, f ? (c: any) => f(toJs(c)) : null); }

  addCheckedSelect(): void { api.grok_ColumnGrid_AddCheckedSelect(this.dart); }
  filterColumns(): void { api.grok_ColumnGrid_FilterColumns(this.dart); }
  shouldShowColumnTooltip(col: Column): boolean { return api.grok_ColumnGrid_ShouldShowColumnTooltip(this.dart, col.dart); }
  passesFilter(col: Column, columnName?: string): boolean { return api.grok_ColumnGrid_PassesFilter(this.dart, col.dart, columnName ?? null); }
  refreshStats(): void { api.grok_ColumnGrid_RefreshStats(this.dart); }

  get showSearch(): boolean { return api.grok_ColumnGrid_Get_ShowSearch(this.dart); }
  set showSearch(x: boolean) { api.grok_ColumnGrid_Set_ShowSearch(this.dart, x); }

  close(): void { api.grok_ColumnGrid_Close(this.dart); }
  detach(): void { api.grok_ColumnGrid_Detach(this.dart); }
  addColumnSelectionControls(): void { api.grok_ColumnGrid_AddColumnSelectionControls(this.dart); }

  initGrayedOutColumnStyle(): void { api.grok_ColumnGrid_InitGrayedOutColumnStyle(this.dart); }
  initTypeColoring(): void { api.grok_ColumnGrid_InitTypeColoring(this.dart); }
  initColumnTooltips(): void { api.grok_ColumnGrid_InitColumnTooltips(this.dart); }
  initColumnDragDrop(): void { api.grok_ColumnGrid_InitColumnDragDrop(this.dart); }
  init(dfSource: DataFrame, filter?: (c: Column) => boolean,
    syncSelections?: boolean, order?: Column[], addServiceColumns?: boolean): void {
    api.grok_ColumnGrid_Init(this.dart, dfSource.dart, filter,
      syncSelections ?? true, order?.map((c) => c.dart), addServiceColumns ?? false);
  }
  initColumnSelector(dfSource: DataFrame, checkAll?: boolean, filter?: (c: Column) => boolean): void {
    api.grok_ColumnGrid_InitColumnSelector(this.dart, dfSource.dart ?? false, checkAll, filter);
  }
  initContextMenu(): void { api.grok_ColumnGrid_InitContextMenu(this.dart); }
  initColumnManager(dfSource: DataFrame, filter?: (c: Column) => boolean) : void {
    api.grok_ColumnGrid_InitColumnManager(this.dart, dfSource.dart, filter);
  }

  getRow(col: Column): number { return api.grok_ColumnGrid_GetRow(this.dart, col.dart); }
  getCol(row: number): Column { return toJs(api.grok_ColumnGrid_GetCol(this.dart, row)); }
  get currentColumn(): Column { return toJs(api.grok_ColumnGrid_Get_CurrentColumn(this.dart)); }
  get mouseOverColumn(): Column { return toJs(api.grok_ColumnGrid_Get_MouseOverColumn(this.dart)); }

  addChecks(isChecked: (colName: string) => boolean, addAdditionalChecks: (colName: string) => boolean, additionalChecksName: string): void {
    api.grok_ColumnGrid_AddChecks(this.dart, isChecked, addAdditionalChecks, additionalChecksName);
  }
  checkAll(isChecked?: boolean): void { api.grok_ColumnGrid_CheckAll(this.dart, isChecked ?? false); }

  getCheckedIndexes(): number[] { return api.grok_ColumnGrid_GetCheckedIndexes(this.dart); }
  getCheckedColumns(): Column[] { return api.grok_ColumnGrid_GetCheckedColumns(this.dart).map(toJs); }
  getCheckedColumnNames(): string[] { return api.grok_ColumnGrid_GetCheckedColumnNames(this.dart); }

  getAdditionalCheckedIndexes(): number[] { return api.grok_ColumnGrid_GetAdditionalCheckedIndexes(this.dart); }
  getAdditionalCheckedColumns(): Column[] { return api.grok_ColumnGrid_GetAdditionalCheckedColumns(this.dart).map(toJs); }
  getAdditionalCheckedColumnNames(): string[] { return api.grok_ColumnGrid_GetAdditionalCheckedColumnNames(this.dart); }

  getSelectedColumns(): Column[] { return api.grok_ColumnGrid_GetSelectedColumns(this.dart).map(toJs); }
  setSelectedColumns(columnIds: any[]): void { api.grok_ColumnGrid_SetSelectedColumns(this.dart, columnIds); }

  indexes(rows: string): number[] { return api.grok_ColumnGrid_Indexes(this.dart, rows); }
  addColumnStats(aggType: string): Column { return toJs(api.grok_ColumnGrid_AddColumnStats(this.dart, aggType)); }
  addColumnProperty(p: Property): Column { return toJs(api.grok_ColumnGrid_AddColumnProperty(this.dart, p.dart)); }
  columnsToDataFrame(columnsOrder?: Column[], addServiceColumns?: boolean, serviceColsTagName?: string): void {
    api.grok_ColumnGrid_ColumnsToDataFrame(this.dart, columnsOrder?.map(c => c.dart), addServiceColumns ?? false, serviceColsTagName ?? null);
  }
}
