import {Control} from 'datagrok-api/u2core';
import {Names, Query} from './query.js';
import {Reach} from './probe.js';

/** What a gesture acts on: an element or a control (its root). */
export type Target = Element | {root: Element};

/** Options of {@link UserGestures.type}. */
export interface TypeOptions {
  /** Selects what the field holds first, so the text replaces it. */
  replace?: boolean;
}

/** Options of {@link UserGestures.drag}. */
export interface DragOptions {
  /** Lets go over the middle of the target, onto it, instead of past its middle, beside it. */
  onto?: boolean;
}

/** The gestures of {@link user}. Each first checks that a user could make it — the element is on the page, shown,
 * not inert or disabled, takes the pointer, and is not covered where the page has layout (`DG.U2.operability`) — and
 * throws what stops them; then it dispatches what the browser would. */
export interface UserGestures {
  /** Presses the pointer on the element and lets it go: pointer and mouse events, focus, `click`. */
  click(target: Target, init?: MouseEventInit): void;
  /** Clicks into a text field (the element, or the field of the input it is) and types `text` key by key: `keydown`,
   * the text at the caret, `input`, `keyup`. A read-only or disabled field refuses it. The field fires `change` as a
   * browser's does: when it is left (by a gesture or by code) or Enter is pressed in a text input, if a key was typed
   * since its last `change` and it holds other text than then; a script's write alone fires none. */
  type(target: Target, text: string, options?: TypeOptions): void;
  /** Presses `key` on the element, focused first: `keydown`, `keyup`; Enter or Space on a button clicks it, Enter in
   * a text input edited since its last `change` fires one. */
  press(target: Target, key: string, init?: KeyboardEventInit): void;
  /** Picks the item labelled `item`: an option of the element's `<select>`, else an option, tree item, menu item or
   * tab inside it or in a popup it opened, clicked. Throws listing what it offers when nothing is labelled so. */
  pick(target: Target, item: string): void;
  /** Grabs `from` with the pointer (a row's drag handle), moves it over `to` in steps and lets it go: `pointerdown`
   * on `from`, then `pointermove` and `pointerup` where a browser sends them — the element holding the pointer
   * capture, else the one under the pointer — with the mouse events unless the press was cancelled; no `click`. It
   * lets go past the middle of `to`, on the side away from `from` (a row below lands after it, a row above before
   * it), or over its middle with `{onto: true}`. `from` must take the pointer, and both must be shown and have a
   * size: where the page lays nothing out, a test gives them their rects first (tests/layout.mjs). */
  drag(from: Target, to: Target, options?: DragOptions): void;
}

const FOCUSABLE = 'a[href], button, input, select, textarea, summary, [tabindex], [contenteditable="true"]';
// a hand crosses what lies between: a gesture that tracks the pointer sees it on the way, not only where it ends
const DRAG_STEPS = 4;
const POINTER_ID = 1;
const TEXT_FIELD = 'input:not([type="checkbox"]):not([type="radio"]), textarea, [contenteditable="true"]';
const ITEMS = '[role="option"], [role="treeitem"], [role="menuitem"], [role="menuitemcheckbox"], ' +
  '[role="menuitemradio"], [role="tab"]';

/** A user's gestures, refused where a user would be refused: `user.click(byName(dialog, 'Edit Campaign Name'))`
 * throws `button "Edit Campaign Name" takes no pointer: pointer-events: none on div.u2-input-options` where no user
 * could press it, although a synthetic event would still reach its handler. The same code runs in Node and in a
 * browser package test.
 * @example
 * user.click(byName(dialog, 'Edit Campaign Name'));
 * user.type(byName(dialog, 'Name'), 'KHL-4', {replace: true});
 * user.press(byName(dialog, 'Name'), 'Enter');
 * user.pick(byName(dialog, 'submit-function'), 'Demo File Submit');
 * user.drag(byPart(byItem(lines, 'NIBR logD'), 'handle'), byItem(lines, 'TPSA'), {onto: true}); */
export const user: UserGestures = {
  click(target: Target, init?: MouseEventInit): void {
    Gesture.click(Query.element(target), 'click', init);
  },

  type(target: Target, text: string, options?: TypeOptions): void {
    const el = Query.element(target);
    const field = el.matches(TEXT_FIELD) ? el : el.querySelector<HTMLElement>(TEXT_FIELD);
    if (field === null)
      throw new Error(`user.type: ${Names.called(el)} has no text field to type into`);
    const focused = document.activeElement === field;
    if (focused)
      Gesture.reach(field, 'type', false);
    else
      Gesture.click(field, 'type');
    const input = field as HTMLInputElement;
    if (input.readOnly || input.disabled)
      throw new Error(`user.type: ${Names.called(field)} is read-only: a user cannot type into it`);
    Edits.follow(field);
    const caret = Caret.of(input, options?.replace === true, focused);
    for (const ch of text) {
      const key = {key: ch, bubbles: true, cancelable: true, composed: true};
      if (field.dispatchEvent(new KeyboardEvent('keydown', key))) {
        caret.insert(ch);
        Edits.edited(field);
        field.dispatchEvent(typeof InputEvent === 'function' ?
          new InputEvent('input', {bubbles: true, composed: true, data: ch, inputType: 'insertText'}) :
          new Event('input', {bubbles: true, composed: true}));
      }
      field.dispatchEvent(new KeyboardEvent('keyup', key));
    }
  },

  press(target: Target, key: string, init?: KeyboardEventInit): void {
    const el = Gesture.reach(Query.element(target), 'press', false);
    if (document.activeElement !== el && el.matches(FOCUSABLE)) {
      Edits.leave(document.activeElement);
      el.focus();
    }
    const opts = {key, bubbles: true, cancelable: true, composed: true, ...init};
    const go = el.dispatchEvent(new KeyboardEvent('keydown', opts));
    const activates = key === 'Enter' ? el.matches('button, a[href]') :
      key === ' ' && el.matches('button, input[type="checkbox"], input[type="radio"]');
    if (go && activates)
      el.click();
    // a text input commits its text on Enter (a textarea takes the new line), unless the key was cancelled
    if (go && key === 'Enter' && el.matches('input'))
      Edits.commit(el);
    el.dispatchEvent(new KeyboardEvent('keyup', opts));
  },

  pick(target: Target, item: string): void {
    const el = Query.element(target);
    const select = el.matches('select') ? el as HTMLSelectElement : el.querySelector('select');
    if (select !== null) {
      const options = Array.from(select.querySelectorAll('option'));
      const option = options.find((o) => o.value === item || Names.same(o.textContent ?? '', item));
      if (option === undefined) {
        throw new Error(`user.pick: ${Names.called(select)} offers no "${item}"; it offers ` +
          `${options.map((o) => `"${Names.squash(o.textContent ?? '')}"`).join(', ') || 'nothing'}`);
      }
      if (option.disabled)
        throw new Error(`user.pick: "${item}" is disabled in ${Names.called(select)}`);
      Gesture.click(select, 'pick');
      select.value = option.value;
      option.selected = true;
      select.dispatchEvent(new Event('input', {bubbles: true, composed: true}));
      select.dispatchEvent(new Event('change', {bubbles: true}));
      return;
    }
    const owner = Control.forElement(el)?.root.id;
    const popups = owner ? Array.from(document.querySelectorAll('[data-u2-owner-id]'))
      .filter((p) => p.getAttribute('data-u2-owner-id') === owner) : [];
    const items = [el, ...popups].flatMap((root) => Query.all(root, ITEMS));
    const found = items.filter((i) => Names.same(Names.accessible(i), item));
    if (found.length !== 1) {
      throw new Error(`user.pick: ${found.length === 0 ? 'nothing' : `${found.length} items`} in ` +
        `${Names.called(el)} ${found.length === 0 ? 'is' : 'are'} labelled "${item}"; it offers ` +
        `${[...new Set(items.map((i) => `"${Names.accessible(i)}"`))].join(', ') || 'nothing'}`);
    }
    Gesture.click(found[0], 'pick');
  },

  drag(from: Target, to: Target, options?: DragOptions): void {
    const grip = Gesture.reach(Query.element(from), 'drag', true);
    const over = Query.element(to);
    const hidden = Query.hidden(over);
    if (hidden !== undefined)
      throw new Error(`user.drag: ${hidden}`);
    const [a, b] = [Gesture.box(grip), Gesture.box(over)];
    const start = {x: a.left + a.width / 2, y: a.top + a.height / 2};
    const middle = {x: b.left + b.width / 2, y: b.top + b.height / 2};
    // past the middle on the far side, and clear of the middle half a drop onto the target takes; the side is the
    // one the start lies off the target's box (a handle at a row's start is beside the rows below, not off them)
    const far = (low: number, size: number, ahead: boolean) => low + size * (ahead ? 7 / 8 : 1 / 8);
    const off = (at: number, low: number, high: number) => Math.max(low - at, at - high, 0);
    const end = options?.onto === true ? middle : off(start.y, b.top, b.bottom) >= off(start.x, b.left, b.right) ?
      {x: middle.x, y: far(b.top, b.height, middle.y > start.y)} :
      {x: far(b.left, b.width, middle.x > start.x), y: middle.y};
    Gesture.drag(grip, over, start, end);
  },
};

interface Point {
  x: number;
  y: number;
}

class Gesture {
  static reach(el: HTMLElement, gesture: string, pointer: boolean): HTMLElement {
    const why = Reach.blocked(el, pointer);
    if (why !== undefined)
      throw new Error(`user.${gesture}: ${why}`);
    return el;
  }

  static click(target: HTMLElement, gesture: string, init?: MouseEventInit): void {
    const el = Gesture.reach(target, gesture, true);
    const r = el.getBoundingClientRect();
    const base: MouseEventInit = {bubbles: true, cancelable: true, composed: true, button: 0,
      clientX: r.left + r.width / 2, clientY: r.top + r.height / 2, ...init};
    // a cancelled pointerdown suppresses the compatibility mouse events, and with mousedown the focus; click fires
    const mouse = el.dispatchEvent(Gesture.pointer('pointerdown', {...base, buttons: 1}));
    if (mouse && el.dispatchEvent(new MouseEvent('mousedown', {...base, buttons: 1})))
      Gesture.focus(el);
    el.dispatchEvent(Gesture.pointer('pointerup', base));
    if (mouse)
      el.dispatchEvent(new MouseEvent('mouseup', base));
    if (init === undefined && el.matches('input[type="checkbox"], input[type="radio"]'))
      el.click();
    else
      el.dispatchEvent(new MouseEvent('click', {...base, detail: 1}));
  }

  static drag(grip: HTMLElement, over: HTMLElement, start: Point, end: Point): void {
    const at = (p: Point, buttons: number): MouseEventInit => ({bubbles: true, cancelable: true, composed: true,
      button: 0, buttons, clientX: p.x, clientY: p.y});
    const capture = new Capture(grip);
    // where the browser sends a pointer event: the element holding the capture, else the one under the pointer
    const under = (p: Point) => capture.holder ?? (document.elementFromPoint?.(p.x, p.y) as HTMLElement | null) ?? over;
    try {
      const mouse = grip.dispatchEvent(Gesture.pointer('pointerdown', at(start, 1)));
      if (mouse && grip.dispatchEvent(new MouseEvent('mousedown', at(start, 1))))
        Gesture.focus(grip);
      for (let i = 1; i <= DRAG_STEPS; i++) {
        const p = {x: start.x + (end.x - start.x) * i / DRAG_STEPS, y: start.y + (end.y - start.y) * i / DRAG_STEPS};
        const el = under(p);
        el.dispatchEvent(Gesture.pointer('pointermove', at(p, 1)));
        if (mouse)
          el.dispatchEvent(new MouseEvent('mousemove', at(p, 1)));
      }
      const el = under(end);
      el.dispatchEvent(Gesture.pointer('pointerup', at(end, 0)));
      if (mouse)
        el.dispatchEvent(new MouseEvent('mouseup', at(end, 0)));
    }
    finally {
      capture.end();
    }
  }

  static box(el: HTMLElement): DOMRect {
    const rect = el.getBoundingClientRect();
    if (rect.width === 0 && rect.height === 0)
      throw new Error(`user.drag: ${Names.called(el)} has no size on the page: a pointer cannot aim at it`);
    return rect;
  }

  static pointer(type: string, init: MouseEventInit): MouseEvent {
    const pointer = {pointerId: POINTER_ID, pointerType: 'mouse', isPrimary: true, ...init};
    return typeof PointerEvent === 'function' ? new PointerEvent(type, pointer) : new MouseEvent(type, pointer);
  }

  static focus(el: HTMLElement): void {
    const target = el.closest<HTMLElement>(FOCUSABLE);
    if (target !== document.activeElement)
      Edits.leave(document.activeElement);
    if (target !== null)
      target.focus();
    else
      (document.activeElement as HTMLElement | null)?.blur?.();
  }
}

interface Mark {
  /** The text at the field's last `change`, or when it was focused. */
  since: string;
  /** A key was typed into it since. */
  edited: boolean;
  leave: () => void;
}

// A text field fires `change` as a browser's does: when it is left, or Enter is pressed in a text input, after a key
// was typed into it since its last `change` (or its focus), holding other text than then — a script's write alone
// fires none (Chrome, e2e/u2-02-change-events.js). A field is followed from its first key until it is left, by a
// gesture or by code (a `blur()`, another field's `focus()`); its `change` comes before the blur.
class Edits {
  private static readonly _marks = new WeakMap<Element, Mark>();

  /** Before a key is typed into `field`: its text now is the mark, unless it is followed already. */
  static follow(field: HTMLElement): void {
    if (!field.matches('input, textarea') || Edits._marks.has(field))
      return;
    // the browser's part, so a raw listener, not a u2 handler (batched, owned); in the capture phase, so the field's
    // own blur listeners come after the `change`, as in a browser
    const leave = () => Edits.leave(field);
    field.addEventListener('blur', leave, {capture: true});
    Edits._marks.set(field, {since: (field as HTMLInputElement).value, edited: false, leave});
  }

  /** A key was typed into `field`. */
  static edited(field: HTMLElement): void {
    const mark = Edits._marks.get(field);
    if (mark !== undefined)
      mark.edited = true;
  }

  /** Enter in a text input: its `change`, if it is due. */
  static commit(field: Element): void {
    const mark = Edits._marks.get(field);
    if (mark !== undefined)
      Edits._change(field, mark);
  }

  /** The field is left: its `change`, if it is due, and it is no longer followed. */
  static leave(field: Element | null): void {
    const mark = field === null ? undefined : Edits._marks.get(field);
    if (mark === undefined)
      return;
    Edits._marks.delete(field!);
    field!.removeEventListener('blur', mark.leave, {capture: true});
    Edits._change(field!, mark);
  }

  private static _change(field: Element, mark: Mark): void {
    const value = (field as HTMLInputElement).value;
    const due = mark.edited && value !== mark.since;
    mark.edited = false;
    if (!due)
      return;
    mark.since = value;
    field.dispatchEvent(new Event('change', {bubbles: true}));
  }
}

type CaptureMethods = Pick<Element, 'setPointerCapture' | 'releasePointerCapture'>;

// Pointer capture as a browser keeps it, for a gesture's own events. Chrome accepts `setPointerCapture` from the
// handler of a synthetic press and captures nothing, so the gesture routes its events itself: to the element that
// asked, until it lets go or leaves the document — a browser ends the capture of an element taken out of the
// document, even one put straight back (a row moved up a list).
class Capture {
  private _holder: HTMLElement | undefined;
  private readonly _proto: CaptureMethods | null;
  private readonly _set: CaptureMethods['setPointerCapture'] | undefined;
  private readonly _release: CaptureMethods['releasePointerCapture'] | undefined;
  private readonly _removals = new MutationObserver(() => {});

  constructor(grip: HTMLElement) {
    let proto: CaptureMethods | null = Object.getPrototypeOf(grip);
    while (proto !== null && !Object.prototype.hasOwnProperty.call(proto, 'setPointerCapture'))
      proto = Object.getPrototypeOf(proto);
    this._proto = proto;
    this._set = proto?.setPointerCapture;
    this._release = proto?.releasePointerCapture;
    this._removals.observe(document, {childList: true, subtree: true});
    if (proto === null)
      return;
    const capture = this;
    proto.setPointerCapture = function(this: HTMLElement, id: number) {
      capture._sync();
      capture._set!.call(this, id);
      if (id === POINTER_ID)
        capture._holder = this;
    };
    proto.releasePointerCapture = function(this: HTMLElement, id: number) {
      if (id === POINTER_ID && capture._holder === this)
        capture._holder = undefined;
      capture._release!.call(this, id);
    };
  }

  get holder(): HTMLElement | undefined {
    this._sync();
    if (this._holder !== undefined && !this._holder.isConnected)
      this._holder = undefined;
    return this._holder;
  }

  /** The release ends the capture: put the methods back, and let a DOM that keeps captures (happy-dom) go of it. */
  end(): void {
    this._removals.disconnect();
    if (this._proto !== null) {
      this._proto.setPointerCapture = this._set!;
      this._proto.releasePointerCapture = this._release!;
    }
    if (this._holder?.hasPointerCapture?.(POINTER_ID))
      this._release!.call(this._holder, POINTER_ID);
    this._holder = undefined;
  }

  private _sync(): void {
    for (const record of this._removals.takeRecords()) {
      for (const node of Array.from(record.removedNodes)) {
        if (this._holder !== undefined && (node === this._holder || node.contains(this._holder)))
          this._holder = undefined;
      }
    }
  }
}

// the field's own selection where it has one; kept here where it has none (a type="number" field, a lenient DOM)
class Caret {
  private constructor(private readonly input: HTMLInputElement, private start: number, private end: number) {}

  static of(input: HTMLInputElement, replace: boolean, focused: boolean): Caret {
    const length = typeof input.value === 'string' ? input.value.length : 0;
    const caret = new Caret(input, replace ? 0 : length, length);
    if (replace || !focused)
      caret._show();
    return caret;
  }

  insert(ch: string): void {
    const input = this.input;
    if (typeof input.value !== 'string') {
      input.append(ch);
      return;
    }
    if (typeof input.selectionStart === 'number' && typeof input.selectionEnd === 'number')
      [this.start, this.end] = [input.selectionStart, input.selectionEnd];
    input.value = input.value.slice(0, this.start) + ch + input.value.slice(this.end);
    this.start = this.end = this.start + 1;
    this._show();
  }

  private _show(): void {
    try {
      this.input.setSelectionRange?.(this.start, this.end);
    }
    catch {
    }
  }
}
