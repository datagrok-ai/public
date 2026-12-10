import type {Scope} from '../../core/scope.js';
import {Overlay} from '../../core/overlay.js';

/** VirtualGrid's `reorder`: items put in order by dragging, on the platform's conventions (d4 `makeDraggable`,
 * `AppEvents.beginDragDrop`) — a press moved past 5px starts the drag, a caption follows the pointer, Escape cancels.
 * The items stay where they are, dimmed, while a line marks the slot they will land in, the caption drawn over it;
 * the drop hands the host the items and the slot. */
export interface VirtualGridReorder {
  /** The indexes a drag that starts on `items[index]` moves — the picked items when the pressed one is picked, say;
   * `[index]` by default. They move in their order, whatever order this answers them in. */
  itemsToMove?: (index: number) => readonly number[];
  /** Whether the dragged items may land before `items[beforeIndex]` (`items.length`: after the last); a slot it
   * refuses shows no line and takes no drop. Every slot by default. */
  canDrop?: (indexes: readonly number[], beforeIndex: number) => boolean;
  /** The drop: put the items at `indexes` (ascending) before `items[beforeIndex]`, `items.length` meaning after the
   * last — `VirtualGrid.moveItems(items, indexes, beforeIndex)` answers the new order. The grid moves nothing
   * itself: the items it shows follow the host. Not called for a cancel (Escape, a release outside the grid) or a drop
   * into the slot the items already fill. */
  onDrop: (indexes: number[], beforeIndex: number) => void;
}

/** What the drag reads off its grid. */
export interface GridDragHost {
  root: HTMLElement;
  content: HTMLElement;
  scope: Scope;
  count(): number;
  geometry(): GridGeometry;
  /** The CSS `left` of the boundary before column `column` (`cols`: the end of a row), as the cells are placed. */
  columnLeft(column: number): string;
  label(index: number): string;
  /** Repaints whether each rendered cell is one of the dragged items. */
  markDragged(): void;
}

/** The grid's layout in px, x from the content's left edge (the row header's start). */
export interface GridGeometry {
  count: number;
  cols: number;
  header: number;
  cellWidth: number;
  cellHeight: number;
}

/** The platform's: a drag starts once the pointer has moved more than this from the press (d4 `makeDraggable`). */
export const DRAG_THRESHOLD = 5;
/** A pointer this close to the middle of an item keeps the slot it had there: no flicker on a hand's tremor. */
export const SLOT_HYSTERESIS = 6;
/** Where the caption's top left corner keeps from the pointer: below right of it, past the cursor's arrow. */
export const CAPTION_OFFSET = {x: 16, y: 16};
/** How long after a drag ends an Escape is still the drag's: one pressed twice to be sure goes no further. */
export const ESCAPE_GRACE = 1000;
/** The band along the top and bottom edges where a drag scrolls the grid, and its fastest step per frame. */
export const SCROLL_ZONE = 48;
export const SCROLL_MAX_STEP = 24;

export class GridDrag {
  private _pointer = -1;
  private _press: {x: number, y: number, index: number} | undefined;
  private _dragging = false;
  private _moving: number[] = [];
  private _movingSet = new Set<number>();
  private _slot: number | null = null;
  private _last: {x: number, y: number} = {x: 0, y: 0};
  private _preview: HTMLElement | undefined;
  private _previewSize = {width: 0, height: 0};
  private _lineLayer = 0;
  // where each line is, laid out with the cells; the line itself is a mark over the caption, on the page
  private readonly _slots: HTMLElement[] = [];
  private readonly _lines: HTMLElement[] = [];
  private _stops: (() => void)[] = [];
  private _frame: (() => void) | undefined;

  constructor(private readonly _host: GridDragHost, private readonly _options: VirtualGridReorder) {
    _host.scope.listen(_host.content, 'pointerdown', (e) => this._onPress(e as PointerEvent));
  }

  /** Whether the item at `index` is one being dragged (dimmed while the drag runs). */
  isDragged(index: number): boolean {
    return this._movingSet.has(index);
  }

  /** Ends a press or a drag in flight without a drop. */
  cancel(): void {
    this._end('cancel');
  }

  /** The slot a pointer at (`x`, `y`) in content coordinates points at: before the item under it when on its left
   * half, after it when on its right half; at the row's start over the row header, after the row's last item past
   * it, after the last item below the rows. Within {@link SLOT_HYSTERESIS} of an item's middle the slot `current`
   * it had there holds. */
  static slotAt(g: GridGeometry, x: number, y: number, current: number | null): number {
    if (g.count === 0)
      return 0;
    const rows = Math.ceil(g.count / g.cols);
    const row = Math.max(0, Math.floor(y / g.cellHeight));
    if (row >= rows)
      return g.count;
    const start = row * g.cols;
    const into = x - g.header;
    if (into < 0)
      return start;
    const column = Math.floor(into / g.cellWidth);
    if (column >= g.cols)
      return Math.min(start + g.cols, g.count);
    const index = start + column;
    if (index >= g.count)
      return g.count;
    const offset = into - column * g.cellWidth - g.cellWidth / 2;
    if ((current === index || current === index + 1) && Math.abs(offset) < SLOT_HYSTERESIS)
      return current;
    return offset < 0 ? index : index + 1;
  }

  /** Where the line of slot `before` is drawn: the boundary before `col` (`cols`: a row's end) in `row`. A slot at a
   * row's start is also the end of the row above, so it shows there too. */
  static linesFor(g: GridGeometry, before: number): {row: number, col: number}[] {
    if (g.count === 0)
      return [{row: 0, col: 0}];
    if (before >= g.count) {
      const last = g.count - 1;
      return [{row: Math.floor(last / g.cols), col: last % g.cols + 1}];
    }
    const row = Math.floor(before / g.cols);
    const col = before % g.cols;
    return col === 0 && row > 0 ? [{row: row - 1, col: g.cols}, {row, col: 0}] : [{row, col}];
  }

  /** Whether moving `indexes` (ascending) before `before` leaves the order as it is: they already fill that slot. */
  static isNoop(indexes: readonly number[], before: number): boolean {
    for (let i = 1; i < indexes.length; i++) {
      if (indexes[i] !== indexes[0] + i)
        return false;
    }
    return indexes.length > 0 && before >= indexes[0] && before <= indexes[indexes.length - 1] + 1;
  }

  /** Where the caption goes (its left and top): {@link CAPTION_OFFSET} below right of the pointer, inside the window.
   * One place for every pointer, so it moves with the hand and never jumps; it is drawn over the line, which it hides
   * a caption's height of at most, its text always whole. */
  static captionAt(pointer: {x: number, y: number}, size: {width: number, height: number},
    viewport: {width: number, height: number}): {left: number, top: number} {
    return {left: Math.max(0, Math.min(pointer.x + CAPTION_OFFSET.x, viewport.width - size.width)),
      top: Math.max(0, Math.min(pointer.y + CAPTION_OFFSET.y, viewport.height - size.height))};
  }

  /** The scroll step for a pointer `distance` px inside an edge (negative: past it): none outside the band, growing
   * to {@link SCROLL_MAX_STEP} at the edge and beyond. */
  static scrollStep(distance: number, zone = SCROLL_ZONE): number {
    if (distance >= zone)
      return 0;
    return Math.ceil(SCROLL_MAX_STEP * Math.min(1, (zone - distance) / zone));
  }

  private _onPress(e: PointerEvent): void {
    if (e.button !== 0 || this._press !== undefined || this._dragging)
      return;
    const target = e.target as Element;
    if (target.closest('input, textarea, select, [contenteditable="true"]') !== null)
      return;
    const cell = target.closest<HTMLElement>('.u2-grid-cell');
    if (cell === null || !this._host.content.contains(cell))
      return;
    this._pointer = e.pointerId;
    this._press = {x: e.clientX, y: e.clientY, index: Number(cell.dataset.index)};
    const scope = this._host.scope;
    // the document hears the gesture whatever the pointer is over, from the press to its end
    const mine = (handler: (ev: PointerEvent) => void) => (ev: Event) => {
      if ((ev as PointerEvent).pointerId === this._pointer)
        handler(ev as PointerEvent);
    };
    this._stops = [
      scope.listen(document, 'pointermove', mine((ev) => this._onMove(ev)), {capture: true}),
      scope.listen(document, 'pointerup', mine((ev) => this._onRelease(ev)), {capture: true}),
      scope.listen(document, 'pointercancel', mine(() => this._end('cancel')), {capture: true}),
    ];
  }

  private _onMove(e: PointerEvent): void {
    // a move with no button held: it was let go where nothing heard it
    if (e.buttons === 0) {
      this._end('cancel');
      return;
    }
    const press = this._press!;
    if (!this._dragging) {
      if (Math.hypot(e.clientX - press.x, e.clientY - press.y) <= DRAG_THRESHOLD)
        return;
      this._start(press.index);
    }
    this._last = {x: e.clientX, y: e.clientY};
    this._follow();
    this._scrollNearEdges();
  }

  private _onRelease(e: PointerEvent): void {
    this._last = {x: e.clientX, y: e.clientY};
    this._end('release');
  }

  private _start(index: number): void {
    const count = this._host.count();
    const asked = this._options.itemsToMove?.(index) ?? [index];
    this._moving = [...new Set(asked)].filter((i) => Number.isInteger(i) && i >= 0 && i < count).sort((a, b) => a - b);
    if (this._moving.length === 0)
      this._moving = [index];
    this._movingSet = new Set(this._moving);
    this._dragging = true;
    const root = this._host.root;
    try {
      root.setPointerCapture(this._pointer);
    } catch (_) {
      // the pointer is gone: the document still ends the drag at its next event
    }
    root.classList.add('u2-grid-dragging');
    window.getSelection?.()?.removeAllRanges();
    const scope = this._host.scope;
    this._stops.push(
      // Escape cancels before anything around the grid (a dialog) hears it
      scope.listen(window, 'keydown', (e) => {
        if ((e as KeyboardEvent).key !== 'Escape')
          return;
        e.preventDefault();
        e.stopImmediatePropagation();
        this._end('escape');
      }, {capture: true}),
      scope.listen(document, 'selectstart', (e) => e.preventDefault(), {capture: true}),
      // a wheel moves the content under a still pointer: the slot and the line follow it
      scope.listen(root, 'scroll', () => this._follow()),
    );
    // the lines' layer below the caption's: the caption, drawn over a line, always reads whole
    this._lineLayer = Overlay.nextLayer();
    this._preview = this._buildPreview(index);
    const box = this._preview.getBoundingClientRect();
    this._previewSize = {width: box.width, height: box.height};
    this._host.markDragged();
  }

  private _buildPreview(index: number): HTMLElement {
    const preview = document.createElement('div');
    preview.className = 'u2-grid-drag-preview';
    preview.setAttribute('aria-hidden', 'true');
    const label = document.createElement('span');
    label.className = 'u2-grid-drag-label';
    label.textContent = this._host.label(index);
    preview.append(label);
    if (this._moving.length > 1) {
      const count = document.createElement('span');
      count.className = 'u2-grid-drag-count';
      count.textContent = String(this._moving.length);
      preview.append(count);
    }
    preview.style.zIndex = String(Overlay.nextLayer());
    Overlay.host.append(preview);
    return preview;
  }

  // the line at the slot under the pointer, then the caption by the pointer
  private _follow(): void {
    const {x, y} = this._last;
    const rect = this._host.root.getBoundingClientRect();
    const inside = x >= rect.left && x <= rect.right && y >= rect.top && y <= rect.bottom;
    let slot: number | null = null;
    if (inside) {
      const content = this._host.content.getBoundingClientRect();
      slot = GridDrag.slotAt(this._host.geometry(), x - content.left, y - content.top, this._slot);
      if (this._options.canDrop?.(this._moving, slot) === false)
        slot = null;
    }
    if (slot !== this._slot) {
      this._slot = slot;
      this._drawLines();
    }
    this._placeLines();
    if (this._preview !== undefined) {
      const at = GridDrag.captionAt(this._last, this._previewSize,
        {width: window.innerWidth, height: window.innerHeight});
      this._preview.style.left = `${at.left}px`;
      this._preview.style.top = `${at.top}px`;
    }
  }

  private _drawLines(): void {
    const slot = this._slot;
    const g = this._host.geometry();
    const lines = slot === null ? [] : GridDrag.linesFor(g, slot);
    while (this._slots.length > lines.length) {
      this._slots.pop()!.remove();
      this._lines.pop()!.remove();
    }
    for (let i = 0; i < lines.length; i++) {
      if (this._slots[i] === undefined) {
        const mark = (className: string) => {
          const el = document.createElement('div');
          el.className = className;
          el.setAttribute('aria-hidden', 'true');
          return el;
        };
        this._host.content.append(this._slots[i] = mark('u2-grid-drop-slot'));
        const line = this._lines[i] = mark('u2-grid-drop-line');
        line.style.zIndex = String(this._lineLayer);
        Overlay.host.append(line);
      }
      const at = this._slots[i];
      at.style.left = this._host.columnLeft(lines[i].col);
      at.style.top = `${lines[i].row * g.cellHeight}px`;
      at.style.height = `${g.cellHeight}px`;
    }
  }

  // each line over its slot's place on the page, cut to the grid's visible box: the part of the row scrolled out of
  // view shows none
  private _placeLines(): void {
    if (this._lines.length === 0)
      return;
    const root = this._host.root;
    const box = root.getBoundingClientRect();
    const top = box.top + root.clientTop;
    const bottom = top + root.clientHeight;
    const left = box.left + root.clientLeft;
    const right = left + root.clientWidth;
    this._slots.forEach((slot, i) => {
      const r = slot.getBoundingClientRect();
      const line = this._lines[i];
      const from = Math.max(r.top, top);
      const to = Math.min(r.bottom, bottom);
      line.hidden = to <= from || r.right < left || r.left > right;
      line.style.left = `${r.left}px`;
      line.style.top = `${from}px`;
      line.style.height = `${Math.max(0, to - from)}px`;
    });
  }

  // near the top or the bottom edge, and past them, the grid scrolls every frame, faster closer to the edge; the slot
  // follows the content moving under a still pointer
  private _scrollNearEdges(): void {
    if (this._frame !== undefined)
      return;
    const tick = () => {
      this._frame = undefined;
      if (!this._dragging)
        return;
      const root = this._host.root;
      const rect = root.getBoundingClientRect();
      const {x, y} = this._last;
      if (x < rect.left || x > rect.right)
        return;
      const zone = Math.min(SCROLL_ZONE, rect.height / 4);
      const up = GridDrag.scrollStep(y - rect.top, zone);
      const down = GridDrag.scrollStep(rect.bottom - y, zone);
      const step = down > 0 ? down : -up;
      const before = root.scrollTop;
      if (step !== 0)
        root.scrollTop = before + step;
      if (root.scrollTop === before)
        return;
      this._follow();
      this._frame = this._host.scope.requestFrame(tick);
    };
    this._frame = this._host.scope.requestFrame(tick);
  }

  // 'release' drops at the slot under the pointer; 'escape' cancels with the button still down, so its release is no
  // click either; 'cancel' ends it with nothing to wait for (a pointercancel, no button held, a dispose)
  private _end(how: 'release' | 'escape' | 'cancel'): void {
    if (this._press === undefined)
      return;
    const dragged = this._dragging;
    for (const stop of this._stops.splice(0))
      stop();
    this._press = undefined;
    this._dragging = false;
    this._frame?.();
    this._frame = undefined;
    if (!dragged)
      return;
    const root = this._host.root;
    if (root.hasPointerCapture?.(this._pointer))
      root.releasePointerCapture(this._pointer);
    root.classList.remove('u2-grid-dragging');
    this._preview?.remove();
    this._preview = undefined;
    if (how === 'release')
      this._follow();
    const slot = this._slot;
    this._slot = null;
    this._drawLines();
    const moving = this._moving;
    this._moving = [];
    this._movingSet = new Set();
    this._host.markDragged();
    if (how !== 'cancel')
      this._swallowEscape();
    if (how === 'release')
      this._noClick();
    else if (how === 'escape') {
      const pointer = this._pointer;
      const stop = this._host.scope.listen(document, 'pointerup', (e) => {
        if ((e as PointerEvent).pointerId === pointer) {
          stop();
          this._noClick();
        }
      }, {capture: true});
    }
    if (how === 'release' && slot !== null && !GridDrag.isNoop(moving, slot))
      this._options.onDrop(moving, slot);
  }

  // an Escape pressed again to be sure, just after the user ended the drag, would reach the page (the platform clears
  // the selection on it): the first one within the grace is the drag's. Other window listeners in the capture phase
  // still hear it (a menu opened since closes on it)
  private _swallowEscape(): void {
    const scope = this._host.scope;
    const stop = scope.listen(window, 'keydown', (e) => {
      if ((e as KeyboardEvent).key !== 'Escape')
        return;
      e.preventDefault();
      e.stopPropagation();
      stop();
      expire();
    }, {capture: true});
    const expire = scope.setTimeout(stop, ESCAPE_GRACE);
  }

  // the release would click what lies under it, and a drag is no click. The click comes in the release's own task,
  // so the next task takes the guard away, whether a click came or not
  private _noClick(): void {
    const scope = this._host.scope;
    const stop = scope.listen(window, 'click', (e) => {
      e.preventDefault();
      e.stopImmediatePropagation();
    }, {capture: true, once: true});
    scope.setTimeout(stop, 0);
  }
}
