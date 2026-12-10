/* Virtualized grid of fixed-size cells — VirtualList's render-range diff and cell pool in two
   dimensions. The column count follows the root's width, so one grid serves any cell size; the
   index space stays flat (row-major), which is what selection, keys and `keyOf` address. Cells are
   keyed like VirtualList's rows: an items change keeps the cells whose key stays in the window and
   renders only items that changed, each in a scope of its own. */

import {Control} from '../../core/component.js';
import {Scope} from '../../core/scope.js';
import {Input} from '../../core/input-base.js';
import {computed, signal, untracked, Signal, ReadonlySignal} from '../../core/signals.js';
import type {IItemsState} from '../../core/widget-like.js';
import {complement, IndexRange} from './list.js';
import {GridDrag, VirtualGridReorder} from './grid-drag.js';

export interface VirtualGridOptions<T> {
  /** The narrowest a cell may be: as many columns as fit beside the row header, their cells
   * stretched to share the row unless `stretch` is false. `setLayout` changes it, and the height. */
  cellWidth: number;
  cellHeight: number;
  /** `cell` is the pooled cell element, cleared before each call — set `title` and classes on it.
   * Runs once per item shown, with the cell's scope ambient: what it binds lives as long as the
   * cell shows the item. */
  render: (item: T, index: number, cell: HTMLElement) => HTMLElement;
  /** Identity of an item: its cell survives items changes, the selection follows it, and it is the
   * cell's `data-u2-item`. By default a string or number item is its own key, else its string
   * `name` or `id`; anything else is keyed by position. */
  keyOf?: (item: T) => string;
  /** The text an item is found by (`revealItem`, the state block): the cell's text or title while
   * it is rendered, else the key, by default. */
  labelOf?: (item: T) => string;
  /** A click, Enter or Space on the selected cell; never called while `selectable` is false. */
  onActivate?: (item: T, index: number) => void;
  /** An element at the start of every row, `width` px wide (`setLayout` changes it) and a row high:
   * captions the cells beside it share. `render` runs once per row shown, in a scope that ends when
   * the row leaves the window; `refresh()` renders the rows again. Hidden from screen readers, which
   * read each cell on its own. With `minWidth`, an unstretched grid too narrow for the row header and
   * one cell narrows the row header first, down to `minWidth`, and scrolls sideways only below that:
   * give the floor here rather than set a narrower width from a ResizeObserver, which lays the grid
   * out a frame late and loops. */
  rowHeader?: {width: number; minWidth?: number; render: (row: number) => HTMLElement};
  /** Cells stretched to share the row (the default), or each exactly `cellWidth` wide from the
   * start of the row, what width is left over staying empty. Unstretched, a grid too narrow for the
   * row header and one cell scrolls sideways, the row header pinned at its left edge over the cells,
   * as the platform grid's row header is. */
  stretch?: boolean;
  /** The grid's own single selection (the default): clicks, arrows, Enter and Space select and
   * activate, and screen readers hear a listbox. False leaves picking to the host: no selection
   * and no `onActivate`, a plain list to screen readers, and the keys scroll it as any scroller. */
  selectable?: boolean;
  /** The user puts the items in order by dragging them, on the platform's drag-and-drop conventions: a press moved
   * past 5px drags the items `itemsToMove` names, a caption with their count follows the pointer, a line marks the
   * slot they land in, and `onDrop` gets them and the slot; Escape or a release outside the grid cancels. A host
   * keeps a keyboard path of its own (move to top, up, down, bottom), which a drag does not replace. */
  reorder?: VirtualGridReorder;
}

/** A rendered cell: the pooled element, the item and key it shows, and the scope its render owns. */
interface Cell<T> {
  el: HTMLElement;
  key: string;
  item: T;
  scope: Scope;
}

const OVERSCAN_ROWS = 2;
let gridCount = 0;

export class VirtualGrid<T> extends Control {
  /** The selected cell's index; stays -1 in a grid that is not `selectable`. */
  readonly selectedIndex: Signal<number> = signal(-1);
  /** Cells per row — what the width beside the row header holds, at least one. */
  readonly columns: ReadonlySignal<number>;

  private readonly _options: VirtualGridOptions<T>;
  private readonly _selectable: boolean;
  private readonly _sizes: Signal<{cellWidth: number, cellHeight: number, rowHeaderWidth: number}>;
  private readonly _width = signal(0);
  private readonly _content = document.createElement('div');
  private readonly _drag: GridDrag | undefined;
  private readonly _source = signal<ReadonlySignal<T[]>>(signal<T[]>([]));
  private readonly _cells = new Map<number, Cell<T>>();
  // per rendered row: its slot (a row high, as wide as the content) and the row header, sticky in it (css/grid.css)
  private readonly _headers = new Map<number, {slot: HTMLElement, el: HTMLElement, scope: Scope}>();
  private readonly _pool: HTMLElement[] = [];
  private readonly _idPrefix = `u2-grid-${++gridCount}-cell-`;
  private _items: T[] = [];
  private _rendered: IndexRange = {start: 0, end: 0};
  // where `setLayout` found the top: the first visible row's first item, and how far into that row
  private _anchor: {item: number, offset: number} | undefined;

  constructor(options: VirtualGridOptions<T>) {
    super();
    this._options = options;
    this._selectable = options.selectable ?? true;
    this._sizes = signal({cellWidth: options.cellWidth, cellHeight: options.cellHeight,
      rowHeaderWidth: options.rowHeader?.width ?? 0});
    this.columns = computed(() => {
      const {cellWidth} = this._sizes.value;
      const width = this._width.value;
      return Math.max(1, Math.floor((width - this._headerAt(width)) / cellWidth));
    });

    this.root.classList.add('u2-grid');
    this.root.tabIndex = 0;
    // nothing to choose among without a selection: a list of items, not a listbox of options, and a kind of its own
    if (this._selectable) {
      this.root.setAttribute('data-u2', 'grid');
      this.root.setAttribute('role', 'listbox');
    } else {
      this.root.setAttribute('data-u2', 'item-grid');
      this.root.setAttribute('role', 'list');
      this.root.classList.add('u2-grid-static');
    }
    this._content.className = 'u2-grid-content';
    if (options.stretch === false)
      this.root.classList.add('u2-grid-fixed');
    this.root.append(this._content);

    this.scope.listen(this.root, 'scroll', () => {
      this._measure();
      this._renderVisible();
    });
    this.scope.listen(this.root, 'keydown', (e) => this.onKeyDown(e as KeyboardEvent));
    if (options.reorder !== undefined) {
      this._drag = new GridDrag({root: this.root, content: this._content, scope: this.scope,
        count: () => this._items.length, geometry: () => this._geometry(),
        columnLeft: (column) => this._columnLeft(column), label: (index) => this._label(index),
        markDragged: () => {
          for (const [index, cell] of this._cells)
            cell.el.classList.toggle('u2-grid-cell-dragged', this._drag!.isDragged(index));
        }}, options.reorder);
      this.own(() => this._drag!.cancel());
    }
    if (this._selectable) {
      this.scope.listen(this._content, 'click', (e) => {
        const cell = (e.target as Element).closest('.u2-grid-cell') as HTMLElement | null;
        if (cell)
          this._activate(Number(cell.dataset.index));
      });
    }

    const resize = new ResizeObserver(() => {
      this._measure();
      this._renderVisible();
    });
    resize.observe(this.root);
    this.own(() => resize.disconnect());
    this._measure();

    this.effect(() => {
      const items = this._source.value.value;
      const columns = this.columns.value;
      const {cellHeight} = this._sizes.value;
      untracked(() => {
        const lead = this.selectedIndex.peek();
        const selected = lead >= 0 && lead < this._items.length ? this._identity(this._items[lead]) : undefined;
        // the indexes a drag holds name other items now
        if (items !== this._items)
          this._drag?.cancel();
        this._items = items;
        this._layout(columns, cellHeight);
        if (selected !== undefined)
          this.selectedIndex.value = this._items.findIndex((item) => this._identity(item) === selected);
      });
    });

    if (this._selectable) {
      this.effect(() => {
        const index = this.selectedIndex.value;
        if (index < 0)
          this.root.removeAttribute('aria-activedescendant');
        else
          this.root.setAttribute('aria-activedescendant', this._idPrefix + index);
        for (const [i, cell] of this._cells)
          this._setSelected(cell.el, i === index);
      });
    }
  }

  /** `items` with those at `indexes` taken out and put, in their order, before `items[beforeIndex]`
   * (`items.length`: after the last) — the new order a `reorder.onDrop` hands the grid. */
  static moveItems<I>(items: readonly I[], indexes: readonly number[], beforeIndex: number): I[] {
    const moving = new Set(indexes);
    const rest = items.filter((_, i) => !moving.has(i));
    const at = beforeIndex - [...moving].filter((i) => i < beforeIndex).length;
    rest.splice(at, 0, ...items.filter((_, i) => moving.has(i)));
    return rest;
  }

  setItems(items: readonly T[] | ReadonlySignal<T[]>): void {
    this._source.value = Array.isArray(items) ? signal(items as T[]) : items as ReadonlySignal<T[]>;
  }

  /** Lays the grid out again in place with the sizes `layout` names, the others kept. The row at
   * the top stays at the top, scrolled as far into it as it was; a cell or row header still in the
   * window keeps its element and its render, so call `refresh()` when what they show depends on
   * the sizes. `rowHeaderWidth` is ignored by a grid built without a `rowHeader`. */
  setLayout(layout: {cellWidth?: number, cellHeight?: number, rowHeaderWidth?: number}): void {
    const now = this._sizes.peek();
    const next = {cellWidth: layout.cellWidth ?? now.cellWidth, cellHeight: layout.cellHeight ?? now.cellHeight,
      rowHeaderWidth: this._options.rowHeader === undefined ? 0 : layout.rowHeaderWidth ?? now.rowHeaderWidth};
    if (next.cellWidth === now.cellWidth && next.cellHeight === now.cellHeight &&
      next.rowHeaderWidth === now.rowHeaderWidth)
      return;
    const rows = this.root.scrollTop / now.cellHeight;
    const first = Math.floor(rows);
    this._anchor = {item: first * this.columns.peek(), offset: rows - first};
    this._sizes.value = next;
  }

  /** Scrolls the least that shows the row of `items[index]` whole; nothing when it already shows. */
  scrollToIndex(index: number): void {
    const {cellHeight: height} = this._sizes.peek();
    const top = Math.floor(index / this.columns.peek()) * height;
    const bottom = top + height - this.root.clientHeight;
    if (top < this.root.scrollTop)
      this.root.scrollTop = top;
    else if (bottom > this.root.scrollTop)
      this.root.scrollTop = bottom;
    this._renderVisible();
  }

  get renderedCount(): number {
    return this._cells.size;
  }

  /** The element showing `items[index]`; null while it is not rendered. */
  cellAt(index: number): HTMLElement | null {
    return this._cells.get(index)?.el ?? null;
  }

  /** Renders the cell of `key` again, or every cell and row header on screen — for an item mutated
   * in place, or for what they show changing (after `setLayout`, say). */
  refresh(key?: string): void {
    for (const [index, cell] of this._cells) {
      if (key === undefined || cell.key === key)
        this._fill(cell, index);
    }
    if (key !== undefined)
      return;
    for (const [row, header] of this._headers) {
      header.scope.dispose();
      header.scope = this._cellScope();
      this._renderHeader(header, row);
    }
  }

  /** Every item (not the rendered window), capped at 500 unless `all`: its key, its label, whether
   * it is selected (in a `selectable` grid) and rendered. */
  getItems(opts?: {all?: boolean}): IItemsState {
    const lead = this.selectedIndex.peek();
    return Input.itemsState(this._items.map((_, index) => ({key: this._keyAt(index), label: this._label(index),
      index, ...this._selectable ? {selected: index === lead} : {}, rendered: this._cells.has(index)})), opts?.all);
  }

  /** Scrolls the item — by key, else by label — into the window and resolves to its cell once it
   * is rendered; null when no item matches, a rejection naming the candidates when several do. */
  async revealItem(keyOrLabel: string): Promise<HTMLElement | null> {
    const index = this._find(keyOrLabel);
    if (index < 0)
      return null;
    this.scrollToIndex(index);
    // a frame for the layout to settle — bounded, since a background tab may never paint one
    await new Promise<void>((resolve) => {
      setTimeout(resolve, 100);
      if (typeof requestAnimationFrame === 'function')
        requestAnimationFrame(() => resolve());
    });
    if (!this._cells.has(index))
      this._renderVisible();
    return this.cellAt(index);
  }

  /** The grid's own key handling, public so a host can forward keys typed elsewhere (a search box
   * above the grid): arrows move by cell and row, Page keys by viewport, Enter and Space activate.
   * A grid that is not `selectable` takes no keys: the browser scrolls it. */
  onKeyDown(e: KeyboardEvent): void {
    const last = this._items.length - 1;
    if (last < 0 || !this._selectable)
      return;
    const cols = this.columns.peek();
    const page = Math.max(1, Math.floor(this.root.clientHeight / this._sizes.peek().cellHeight) - 1) * cols;
    const current = this.selectedIndex.peek();
    let next: number;
    switch (e.key) {
      case 'ArrowRight': next = current + 1; break;
      case 'ArrowLeft': next = current < 0 ? last : current - 1; break;
      case 'ArrowDown': next = current + cols; break;
      case 'ArrowUp': next = current < 0 ? last : current - cols; break;
      case 'PageDown': next = current + page; break;
      case 'PageUp': next = current < 0 ? last : current - page; break;
      case 'Home': next = 0; break;
      case 'End': next = last; break;
      case 'Enter': case ' ':
        if (current < 0)
          return;
        e.preventDefault();
        this._activate(current);
        return;
      default: return;
    }
    e.preventDefault();
    this.selectedIndex.value = Math.max(0, Math.min(last, next));
    this.scrollToIndex(this.selectedIndex.value);
  }

  /** Outside any effect: the width feeds `columns`, which the items effect reads. */
  private _measure(): void {
    this._width.value = this.root.clientWidth;
  }

  private _activate(index: number): void {
    this.selectedIndex.value = index;
    this._options.onActivate?.(this._items[index], index);
  }

  /** New items, a new column count or new sizes: the height follows, and the window is fitted to
   * them by key — a cell whose key is still in it keeps its element and scope at its new place,
   * rendered again only when its item changed; the rest are released, and keys new to the window
   * take pooled elements. */
  private _layout(columns: number, height: number): void {
    const rows = Math.ceil(this._items.length / columns);
    this._content.style.height = `${rows * height}px`;
    // unstretched, the content is never narrower than the row header and one cell: the one width the grid scrolls
    // sideways for (css/grid.css)
    if (this._options.stretch === false) {
      const {cellWidth, rowHeaderWidth} = this._sizes.peek();
      const min = this._headerMin();
      this._content.style.minWidth = `${(min ?? rowHeaderWidth) + cellWidth}px`;
      if (min === undefined)
        this._content.style.removeProperty('--u2-grid-row-header');
      else
        this._content.style.setProperty('--u2-grid-row-header',
          `clamp(${min}px, 100% - ${cellWidth}px, ${rowHeaderWidth}px)`);
    }
    const anchor = this._anchor;
    if (anchor !== undefined) {
      this._anchor = undefined;
      this.root.scrollTop = (Math.floor(anchor.item / columns) + anchor.offset) * height;
    }
    if (this.selectedIndex.peek() >= this._items.length)
      this.selectedIndex.value = -1;
    const old = new Map<string, Cell<T>>();
    for (const cell of this._cells.values()) {
      if (old.has(cell.key))
        this._release(cell);
      else
        old.set(cell.key, cell);
    }
    this._cells.clear();
    const range = this._window();
    for (let i = range.start; i < range.end; i++) {
      const cell = old.get(this._keyAt(i));
      if (cell === undefined)
        continue;
      old.delete(cell.key);
      this._cells.set(i, cell);
      if (cell.item === this._items[i])
        this._place(cell.el, i);
      else
        this._fill(cell, i);
    }
    for (const cell of old.values())
      this._release(cell);
    for (let i = range.start; i < range.end; i++) {
      if (!this._cells.has(i))
        this._insertCell(i);
    }
    this._rendered = range;
    this._fitHeaders(range);
  }

  private _renderVisible(): void {
    const range = this._window();
    for (const r of complement(this._rendered, range)) {
      for (let i = r.start; i < r.end; i++)
        this._releaseCell(i);
    }
    for (const r of complement(range, this._rendered)) {
      for (let i = r.start; i < r.end; i++)
        this._insertCell(i);
    }
    this._rendered = range;
    this._fitHeaders(range);
  }

  // a header per row the window touches; a kept one is placed again, as the sizes may have changed
  private _fitHeaders(range: IndexRange): void {
    if (this._options.rowHeader === undefined)
      return;
    const cols = this.columns.peek();
    const {cellHeight: height} = this._sizes.peek();
    const width = this._headerCss();
    const first = Math.floor(range.start / cols);
    const end = range.end > range.start ? Math.ceil(range.end / cols) : first;
    for (const [row, header] of this._headers) {
      if (row < first || row >= end) {
        header.scope.dispose();
        header.slot.remove();
        this._headers.delete(row);
      }
    }
    for (let row = first; row < end; row++) {
      let header = this._headers.get(row);
      if (header === undefined) {
        header = {slot: document.createElement('div'), el: document.createElement('div'), scope: this._cellScope()};
        header.slot.className = 'u2-grid-row-slot';
        header.el.className = 'u2-grid-row-header';
        // the same captions on every row: noise to a screen reader, and no child a list may have
        header.slot.setAttribute('aria-hidden', 'true');
        header.el.setAttribute('aria-hidden', 'true');
        header.slot.append(header.el);
        this._headers.set(row, header);
        this._renderHeader(header, row);
        this._content.append(header.slot);
      }
      header.slot.style.top = `${row * height}px`;
      header.slot.style.height = `${height}px`;
      header.el.style.width = width;
      header.el.style.height = `${height}px`;
    }
  }

  // the row header's floor while it can give way: an unstretched grid's `rowHeader.minWidth` under its width
  private _headerMin(): number | undefined {
    const min = this._options.rowHeader?.minWidth;
    return this._options.stretch === false && min !== undefined && min < this._sizes.peek().rowHeaderWidth ? min :
      undefined;
  }

  // the row header's width with `width` px of room: its own, or what leaves one cell the room, down to its floor
  private _headerAt(width: number): number {
    const {cellWidth, rowHeaderWidth} = this._sizes.peek();
    const min = this._headerMin();
    return min === undefined ? rowHeaderWidth : Math.min(rowHeaderWidth, Math.max(min, width - cellWidth));
  }

  // the same in CSS, against the content's width (--u2-grid-row-header, set on the content by `_layout`, its 100% the
  // slot's, as wide as the content): resolved in the layout itself, never a frame behind the grid's width as a width
  // written from a ResizeObserver is
  private _headerCss(): string {
    return this._headerMin() === undefined ? `${this._sizes.peek().rowHeaderWidth}px` : 'var(--u2-grid-row-header)';
  }

  private _renderHeader(header: {el: HTMLElement, scope: Scope}, row: number): void {
    const content = untracked(() => header.scope.run(() => this._options.rowHeader!.render(row)));
    header.el.replaceChildren(...content === undefined ? [] : [content]);
  }

  /** The cells on screen plus the overscan rows; none while the grid has no width yet (built
   * before it is attached) — the first measure lays it out. */
  private _window(): IndexRange {
    if (this.root.clientWidth === 0)
      return {start: 0, end: 0};
    const {cellHeight} = this._sizes.peek();
    const cols = this.columns.peek();
    const count = this._items.length;
    const firstRow = Math.floor(this.root.scrollTop / cellHeight);
    const visibleRows = Math.ceil(this.root.clientHeight / cellHeight);
    const clamp = (i: number) => Math.max(0, Math.min(count, i));
    return {start: clamp((firstRow - OVERSCAN_ROWS) * cols),
      end: clamp((firstRow + visibleRows + OVERSCAN_ROWS) * cols)};
  }

  /** The item's own identity, undefined for one keyed by position. */
  private _identity(item: T): string | undefined {
    if (this._options.keyOf !== undefined)
      return this._options.keyOf(item);
    if (typeof item === 'string' || typeof item === 'number')
      return String(item);
    if (item === null || typeof item !== 'object')
      return undefined;
    const {name, id} = item as {name?: unknown, id?: unknown};
    return typeof name === 'string' ? name : typeof id === 'string' ? id : undefined;
  }

  private _keyAt(index: number): string {
    return this._identity(this._items[index]) ?? `#${index}`;
  }

  private _label(index: number): string {
    if (this._options.labelOf !== undefined)
      return this._options.labelOf(this._items[index]);
    const el = this.cellAt(index);
    return (el === null ? '' : Control.text(el) || el.title) || this._keyAt(index);
  }

  /** The index of the item `keyOrLabel` names — its key, else its label (trimmed, any case); -1
   * for none; several label matches throw, naming their keys. */
  private _find(keyOrLabel: string): number {
    const count = this._items.length;
    for (let i = 0; i < count; i++) {
      if (this._keyAt(i) === keyOrLabel)
        return i;
    }
    const wanted = keyOrLabel.trim().toLowerCase();
    const matches: number[] = [];
    for (let i = 0; i < count; i++) {
      if (this._label(i).toLowerCase() === wanted)
        matches.push(i);
    }
    if (matches.length > 1) {
      throw new Error(`u2: ${matches.length} items match "${keyOrLabel}": ` +
        matches.map((i) => this._keyAt(i)).join(', '));
    }
    return matches[0] ?? -1;
  }

  private _insertCell(index: number): void {
    const cell: Cell<T> = {el: this._pool.pop() ?? this._createCell(), key: '', item: this._items[index],
      scope: this._cellScope()};
    this._cells.set(index, cell);
    this._render(cell, index);
    this._content.append(cell.el);
  }

  /** A fresh render: the old render's scope dies BEFORE the new one runs, so its effects never
   * write into the item that replaced it. */
  private _fill(cell: Cell<T>, index: number): void {
    cell.scope.dispose();
    cell.scope = this._cellScope();
    this._render(cell, index);
  }

  private _render(cell: Cell<T>, index: number): void {
    cell.item = this._items[index];
    cell.key = this._keyAt(index);
    const el = cell.el;
    el.className = 'u2-grid-cell';
    if (this._drag?.isDragged(index))
      el.classList.add('u2-grid-cell-dragged');
    el.removeAttribute('title');
    el.dataset.u2Item = cell.key;
    this._place(el, index);
    const content = untracked(() => cell.scope.run(() => this._options.render(cell.item, index, el)));
    el.replaceChildren(...content === undefined ? [] : [content]);
  }

  // where column `column` starts (`columns`: where a row ends), as a cell's CSS `left`
  private _columnLeft(column: number): string {
    const cols = this.columns.peek();
    const {cellWidth: width, rowHeaderWidth: header} = this._sizes.peek();
    if (this._options.stretch === false)
      return this._headerMin() === undefined ? `${header + column * width}px` :
        `calc(${this._headerCss()} + ${column * width}px)`;
    if (header === 0)
      return `${column * 100 / cols}%`;
    return `calc(${header}px + (100% - ${header}px) * ${column} / ${cols})`;
  }

  // the layout in px, for the drag's slot under the pointer
  private _geometry(): {count: number, cols: number, header: number, cellWidth: number, cellHeight: number} {
    const cols = this.columns.peek();
    const width = this._width.peek();
    const {cellWidth, cellHeight, rowHeaderWidth} = this._sizes.peek();
    if (this._options.stretch === false)
      return {count: this._items.length, cols, header: this._headerAt(width), cellWidth, cellHeight};
    return {count: this._items.length, cols, header: rowHeaderWidth, cellWidth: (width - rowHeaderWidth) / cols,
      cellHeight};
  }

  private _place(el: HTMLElement, index: number): void {
    const cols = this.columns.peek();
    const column = index % cols;
    const {cellWidth: width, cellHeight: height, rowHeaderWidth: header} = this._sizes.peek();
    el.style.left = this._columnLeft(column);
    if (this._options.stretch === false)
      el.style.width = `${width}px`;
    else if (header === 0)
      el.style.width = `${100 / cols}%`;
    else
      el.style.width = `calc((100% - ${header}px) / ${cols})`;
    el.style.top = `${Math.floor(index / cols) * height}px`;
    el.style.height = `${height}px`;
    el.id = this._idPrefix + index;
    el.dataset.index = String(index);
    el.setAttribute('aria-posinset', String(index + 1));
    el.setAttribute('aria-setsize', String(this._items.length));
    if (this._selectable)
      this._setSelected(el, this.selectedIndex.peek() === index);
  }

  /** Lazy: a cell whose render binds nothing costs no live scope. */
  private _cellScope(): Scope {
    return new Scope(this.scope, {label: 'row', lazy: true});
  }

  private _releaseCell(index: number): void {
    const cell = this._cells.get(index)!;
    this._cells.delete(index);
    this._release(cell);
  }

  private _release(cell: Cell<T>): void {
    cell.scope.dispose();
    cell.el.remove();
    this._pool.push(cell.el);
  }

  private _createCell(): HTMLElement {
    const cell = document.createElement('div');
    cell.setAttribute('role', this._selectable ? 'option' : 'listitem');
    return cell;
  }

  private _setSelected(cell: HTMLElement, selected: boolean): void {
    cell.classList.toggle('u2-grid-cell-selected', selected);
    cell.setAttribute('aria-selected', String(selected));
  }
}
