/* Rows a user puts in order — RecordsInput's and ChecklistInput's: a drag by the row's handle, or Alt+↑/↓ from
   anywhere in the row; and rows a user puts one onto another — RecordsInput's `combine`: the handle let go over the
   middle of another row, or Alt+Shift+↑/↓ onto the row above or below. The handle, the row being dragged and the
   row it would go onto wear css/reorder.css. */
import {on} from '../../core/elements.js';
import {afterFlush} from '../../core/signals.js';
import {Ownership} from '../../core/owner.js';
import {Tooltip} from '../../core/tooltip.js';
import {icon} from '../display/icon.js';

export interface ReorderOnto {
  /** Why the row at `from` cannot go onto the row at `to`, or null where it can. */
  refused: (from: number, to: number) => string | null;
  drop: (from: number, to: number) => void;
}

export interface ReorderWiring {
  /** The rows in their order now. */
  rows: () => HTMLElement[];
  /** Puts a row elsewhere, live while a drag runs; without it the rows keep their order. */
  move?: (from: number, to: number) => void;
  /** Follows the gesture's last move or drop. */
  done: () => void;
  onto?: ReorderOnto;
}

export class Reorder {
  /** A row's drag handle (`u2-reorder-grip`, part `handle`). */
  static handle(): HTMLElement {
    const handle = icon('grip-vertical', {cls: 'u2-reorder-grip'});
    handle.dataset.u2Part = 'handle';
    return handle;
  }

  /** Wires `row` — built in its own row scope, so the listeners go with it — and names its keys in
   * `aria-keyshortcuts`. */
  static wire(row: HTMLElement, handle: HTMLElement, wiring: ReorderWiring): void {
    const {rows, move, done, onto} = wiring;
    const keys = [...move === undefined ? [] : ['Alt+ArrowUp', 'Alt+ArrowDown'],
      ...onto === undefined ? [] : ['Alt+Shift+ArrowUp', 'Alt+Shift+ArrowDown']];
    if (keys.length > 0)
      row.setAttribute('aria-keyshortcuts', keys.join(' '));
    const shift = (to: (from: number, count: number) => number): boolean => {
      const list = rows();
      const from = list.indexOf(row);
      const target = Math.max(0, Math.min(list.length - 1, to(from, list.length)));
      if (move === undefined || from < 0 || target === from)
        return false;
      move(from, target);
      return true;
    };
    // the reason a target refuses the row, on the tooltip while it applies
    let told: HTMLElement | undefined;
    const tell = (why: string | null, at?: HTMLElement) => {
      if (why !== null && at !== undefined) {
        if (told !== at)
          Tooltip.show(why, at);
        told = at;
      } else if (told !== undefined) {
        told = undefined;
        Tooltip.hide();
      }
    };
    const owner = Ownership.scopeOf(undefined, 'Reorder.wire()');
    owner.own(() => tell(null));
    on<KeyboardEvent>(row, 'keydown', (e) => {
      tell(null);
      if (!e.altKey || e.defaultPrevented || (e.key !== 'ArrowUp' && e.key !== 'ArrowDown'))
        return;
      const step = e.key === 'ArrowUp' ? -1 : 1;
      const active = document.activeElement as HTMLElement | null;
      if (onto !== undefined && e.shiftKey) {
        e.preventDefault();
        const list = rows();
        const from = list.indexOf(row);
        const to = from + step;
        if (from < 0 || to < 0 || to >= list.length)
          return;
        const why = onto.refused(from, to);
        if (why !== null)
          tell(why, active !== null && row.contains(active) ? active : row);
        else {
          onto.drop(from, to);
          done();
        }
        return;
      }
      if (move === undefined)
        return;
      e.preventDefault();
      if (shift((from) => from + step))
        done();
      // a moved element loses the focus it held; the move lands when the handler's batch ends
      queueMicrotask(() => {
        if (active !== null && active !== document.activeElement && active.isConnected)
          active.focus();
      });
    });
    let dragging = false;
    let pointer = 0;
    let unlisten: (() => void)[] = [];
    let target: HTMLElement | null = null;
    const aim = (el: HTMLElement | null) => {
      if (el === target)
        return;
      target?.classList.remove('u2-reorder-onto');
      el?.classList.add('u2-reorder-onto');
      target = el;
    };
    // the capture keeps the moves coming while the pointer is off the page; a row moved up is put back into the DOM,
    // which ends its handle's capture, so it is taken again after each move
    const capture = () => {
      if (!dragging || !handle.isConnected || handle.hasPointerCapture?.(pointer) !== false)
        return;
      try {
        handle.setPointerCapture(pointer);
      }
      catch (_) {
        // the pointer is gone (let go off the page): the document still ends the drag at its next event
      }
    };
    const end = (drop: boolean) => {
      if (!dragging)
        return;
      dragging = false;
      for (const stop of unlisten.splice(0))
        stop();
      if (handle.hasPointerCapture?.(pointer))
        handle.releasePointerCapture(pointer);
      row.classList.remove('u2-reorder-dragging');
      const at = target;
      aim(null);
      tell(null);
      if (drop && at !== null) {
        const list = rows();
        onto!.drop(list.indexOf(row), list.indexOf(at));
      }
      done();
    };
    const drag = (e: PointerEvent) => {
      // a move with no button held: it was let go where nothing heard it
      if (e.buttons === 0) {
        end(false);
        return;
      }
      const list = rows();
      const over = onto === undefined ? undefined : list.find((el) => el !== row && Reorder._onto(el, e.clientY));
      const why = over === undefined ? null : onto!.refused(list.indexOf(row), list.indexOf(over));
      aim(over !== undefined && why === null ? over : null);
      tell(why, over);
      if (target === null && shift(() => list.filter((el) => el !== row && Reorder._middle(el) < e.clientY).length))
        afterFlush(capture);
    };
    on<PointerEvent>(handle, 'pointerdown', (e) => {
      if (e.button !== 0 || dragging)
        return;
      e.preventDefault();
      dragging = true;
      pointer = e.pointerId;
      row.classList.add('u2-reorder-dragging');
      capture();
      // the document hears the drag whatever the pointer is over: the handle hears nothing once its capture is gone
      const mine = (handler: (ev: PointerEvent) => void) => (ev: Event) => {
        if ((ev as PointerEvent).pointerId === pointer)
          handler(ev as PointerEvent);
      };
      unlisten = [
        owner.listen(document, 'pointermove', mine(drag), {capture: true}),
        owner.listen(document, 'pointerup', mine(() => end(true)), {capture: true}),
        owner.listen(document, 'pointercancel', mine(() => end(false)), {capture: true}),
      ];
    });
  }

  private static _middle(el: HTMLElement): number {
    const rect = el.getBoundingClientRect();
    return rect.top + rect.height / 2;
  }

  // the middle half of a row is onto it; the quarters above and below are between it and its neighbours
  private static _onto(el: HTMLElement, y: number): boolean {
    const rect = el.getBoundingClientRect();
    return y > rect.top + rect.height / 4 && y < rect.bottom - rect.height / 4;
  }
}
