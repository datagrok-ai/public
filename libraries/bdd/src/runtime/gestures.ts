import {basename, resolve} from 'node:path';
import {type Locator, type Page} from '@playwright/test';
import {expect} from './patience.js';
import type {ElementRef} from './args.js';
import {cssString, escapeRegExp, exactText, locateActionable as locate, reachable, refOf, withAttr} from './locate.js';
import * as guide from './guide.js';

// a real control before the generic `.ui-input-editor`: a Dart float input puts a `div.ui-input-editor`
// wrapper before its `input.ui-input-editor`, and `.first()` takes DOM order, so one list with the
// class in it hands back the div — and the value of the input is then unreadable
const CONTROL = '[data-u2-part="editor"] input, [data-u2-part="editor"] select, [data-u2-part="editor"] textarea, ' +
  '[data-u2-part="editor"][contenteditable], input, select, textarea, [contenteditable="true"]';
const EDITOR = '.ui-input-editor';
// popup triggers (icon, function and columns pickers) are the editor part itself
const EDITOR_PART = '[data-u2-part="editor"]';
const OPTION = '[role="option"], .u2-menu-item, .u2-combobox-option, .d4-menu-item, .u2-list-row';
const OPTION_LABEL = '.u2-fb-label, .u2-typeahead-text, .u2-typeahead-user-name, .u2-multi-select-text, .u2-menu-label';
/** The close icon of a dialog of either UI generation. */
export const DIALOG_CLOSE = '.u2-dialog-close, [aria-label="Close"], [name="icon-times"], .d4-dialog-close';
const TWISTIE = '.u2-tree-twistie, .d4-tree-view-tri';

function gestureOf(page: Page, target: ElementRef): {click?: 'mouse' | 'dom'; type?: 'keyboard' | 'fill'} {
  const ref = refOf(page, target);
  const plan = ref.plan;
  return (plan.type === 'entry' ? plan.entry.gestures : plan.type === 'kind' ? plan.kind.gestures : undefined) ?? {};
}

/** Holds the keys around a gesture (Control adds to a selection, Shift extends it, Alt zooms).
 * Playwright's `down` takes one key, so a chord is held key by key. */
export async function withKeys(page: Page, keys: string[], body: () => Promise<void>): Promise<void> {
  const held = keys.flatMap(keysOf);
  for (const k of held)
    await page.keyboard.down(k);
  try {
    await body();
  }
  finally {
    for (const k of [...held].reverse())
      await page.keyboard.up(k);
  }
}

export async function click(page: Page, target: ElementRef): Promise<void> {
  const loc = await locate(page, target);
  if (gestureOf(page, target).click === 'mouse') {
    await loc.scrollIntoViewIfNeeded();
    const box = await loc.boundingBox();
    if (!box)
      throw new Error(`${target.phrase}: no bounding box to click`);
    await page.mouse.click(box.x + box.width / 2, box.y + box.height / 2);
    return;
  }
  await approach(page, loc);
  await loc.click();
}

/** A list that reflows between the two clicks (a tree whose groups above it are still filling in, a Recent group
 * taking the view just closed) puts another row under the second click, and that row gets the double click: the
 * gesture arms a check of what the double click reached, and one that missed the element is aimed again, as a
 * person would double-click again on the row they meant. A third miss fails, naming what it reached. */
export async function dblclick(page: Page, target: ElementRef): Promise<void> {
  for (let attempt = 1; ; attempt++) {
    const loc = await reachable(page, target);
    await approach(page, loc);
    await loc.evaluate((el) => {
      const w = window as any;
      w.__bddDblHit = undefined;
      document.addEventListener('dblclick', (e) => {
        const t = e.target as Element;
        const named = t.closest?.('[name]');
        w.__bddDblHit = el.contains(t) ||
          `${named ? `[name="${named.getAttribute('name')}"]` : t.tagName?.toLowerCase()} "${(t.textContent ?? '').trim().slice(0, 40)}"`;
      }, {capture: true, once: true});
    });
    await loc.dblclick();
    const hit = await page.evaluate(() => (window as any).__bddDblHit);
    if (hit === true || hit === undefined)
      return;
    if (attempt === 3)
      throw new Error(`the double click on ${target.phrase} reached ${hit} instead, three times: the rows kept moving under the pointer`);
  }
}

export async function rightclick(page: Page, target: ElementRef): Promise<void> {
  const loc = await locate(page, target);
  await approach(page, loc);
  await loc.click({button: 'right'});
}

/** Brings the pointer onto the element before a locator gesture, as a hand does. Where the pointer rests
 * (a tree node just expanded) a tooltip with links comes up over the rows below after a delay, takes the
 * pointer in and stays up while it is over it; Playwright, which moves only once the element is clear, waits
 * out its timeout behind it. Leaving the resting place cancels a tooltip still to come; one already up is
 * left from a part of the element it does not cover (or the corner), and goes down once the pointer is off
 * its owner. Such a tooltip lets the pointer through while the pointer is on its owner and takes it in only
 * as the pointer leaves, so one over the element shows only after the move: the element is aimed at again
 * then, and the pointer taken off it. A tooltip the element is in (a legend item of a viewer in a tooltip) is
 * not over it. */
async function approach(page: Page, loc: Locator): Promise<void> {
  if (!await loc.isVisible().catch(() => false))
    return;
  const covered = (): Promise<boolean> => loc.evaluate((el) => {
    const r = el.getBoundingClientRect();
    const tip = document.elementFromPoint(r.left + r.width / 2, r.top + r.height / 2)?.closest('.d4-tooltip');
    return !!tip && !tip.contains(el);
  }).catch(() => false);
  const aimAt = () => loc.evaluate((el) => {
    const r = el.getBoundingClientRect();
    const y = r.top + r.height / 2;
    const cx = r.left + r.width / 2;
    const tip = document.elementFromPoint(cx, y)?.closest('.d4-tooltip');
    if (!tip || tip.contains(el))
      return {x: cx, y, tooltip: false};
    for (const f of [0.05, 0.25, 0.75, 0.95]) {
      const x = r.left + r.width * f;
      const top = document.elementFromPoint(x, y);
      if (top && el.contains(top))
        return {x, y, tooltip: true};
    }
    return {x: 1, y: 1, tooltip: true};
  }).catch(() => null);
  let aim = await aimAt();
  if (aim === null)
    return;
  await page.mouse.move(aim.x, aim.y);
  if (!aim.tooltip) {
    aim = await aimAt();
    if (aim === null)
      return;
    if (aim.tooltip)
      await page.mouse.move(aim.x, aim.y);
  }
  // a tooltip that stays leaves the gesture to wait as it always did
  if (aim.tooltip)
    await expect.poll(covered, {message: 'a tooltip over the element', timeout: 5000}).toBe(false).catch(() => undefined);
}

/** Clicks the element and answers the file chooser it opens with a file of the bdd project
 * (`file` relative to the project root, `BDD_ROOT`). */
export async function chooseFile(page: Page, target: ElementRef, file: string): Promise<void> {
  const loc = await locate(page, target);
  const chooser = page.waitForEvent('filechooser', {timeout: 5000});
  await loc.click();
  const opened = await chooser;
  // the browser's own chooser is never in a picture: a guide draws one, with the file picked in it
  await guide.fileChooseShown(page, basename(file));
  await opened.setFiles(resolve(process.env.BDD_ROOT ?? process.cwd(), file));
}

/** The page's clipboard text — headless Chromium keeps a clipboard of its own per browser. */
export async function readClipboard(page: Page): Promise<string> {
  await page.context().grantPermissions(['clipboard-read', 'clipboard-write']);
  return page.evaluate(() => navigator.clipboard.readText());
}

/** Leaves the element first, to its left on the same line — a pointer already resting on it (the
 * previous click) produces no pointerenter, and tooltips listen for that; leaving upwards would
 * cross a neighbouring menu row and close the submenu the element sits in — then lands on the
 * centre of its part the panels around it do not clip (a tree row as wide as its longest name) in
 * one move and checks that the element is still where it was: a shift under the pointer right
 * after the move (a view still docking) leaves it again, unseen. The browser
 * coalesces mouse moves queued while its main thread is busy, so the pair can collapse into the
 * last move alone — one that enters nothing when the pointer already rested inside; the gesture
 * therefore waits, in the page and for a few frames at most, for the element's own `mouseenter`,
 * and repeats the pair when it did not come. */
export async function hover(page: Page, target: ElementRef): Promise<void> {
  const loc = await locate(page, target);
  const viewport = page.viewportSize();
  for (let attempt = 0; attempt < 3; attempt++) {
    let before = await loc.boundingBox();
    if (before && viewport && (before.y < 0 || before.x < 0 || before.y + before.height > viewport.height || before.x + before.width > viewport.width)) {
      await loc.scrollIntoViewIfNeeded();
      before = await loc.boundingBox();
    }
    if (!before) {
      await loc.hover();
      return;
    }
    const cy = before.y + before.height / 2;
    const cx = await loc.evaluate((el) => {
      (el as any).__bddEntered = false;
      el.addEventListener('mouseenter', () => { (el as any).__bddEntered = true; }, {once: true});
      const r = el.getBoundingClientRect();
      let left = r.left;
      let right = r.right;
      for (let p = el.parentElement; p; p = p.parentElement) {
        if (getComputedStyle(p).overflowX === 'visible')
          continue;
        const c = p.getBoundingClientRect();
        left = Math.max(left, c.left);
        right = Math.min(right, c.right);
      }
      return right > left ? (left + right) / 2 : r.left + r.width / 2;
    });
    await page.mouse.move(Math.max(0, before.x - 8), cy);
    await page.mouse.move(cx, cy);
    const entered = await loc.evaluate(async (el) => {
      for (let frames = 0; frames < 5 && !(el as any).__bddEntered; frames++)
        await new Promise((resolve) => requestAnimationFrame(resolve));
      return (el as any).__bddEntered === true;
    });
    const after = await loc.boundingBox();
    if (entered && (!after || (before.x === after.x && before.y === after.y)))
      return;
  }
}

/** A Dart property grid row shows its value as a label and builds its editor (a select, an input)
 * only when the value cell is clicked: open it first, so the gesture finds the editor. */
export async function openPropertyEditor(loc: Locator): Promise<void> {
  const row = loc.first();
  if (!await row.evaluate((e) => e.matches('tr.property-grid-item')).catch(() => false))
    return;
  // a row the grid redrew keeps its old editor detached from view: only a shown one counts
  const editors = row.locator('input, select, textarea, [contenteditable="true"], .d4-column-selector').filter({visible: true});
  if (await editors.count() > 0)
    return formulaFieldLoaded(row);
  await row.locator('.property-grid-item-value').click();
  await expect(editors.first(), 'the editor of the property').toBeVisible();
  await formulaFieldLoaded(row);
}

/** The Filter of a viewer shows a plain text field until PowerPack's formula field loads and takes its place: text typed
 * before that goes to the plain one, which completes nothing. The field waits for the plain one to lose the focus. */
async function formulaFieldLoaded(row: Locator): Promise<void> {
  const plain = row.locator('.property-grid-ellipsis-editor:has(.property-grid-formula-editor-invalid) > input').filter({visible: true});
  const replaced = () => plain.page().evaluate(() => (window as any).DG?.Func.find({tags: ['formulaInput']}).length > 0);
  if (await plain.count() === 0 || !await replaced())
    return;
  await plain.first().evaluate((e) => (e as HTMLElement).blur()).catch(() => {});
  await expect(plain, 'the plain field the Filter shows until its formula field loads').toHaveCount(0);
}

/** The editable control of an element: itself when it is one, otherwise its editor part. A viewer
 * handles keys on its root (a form walks rows on the arrows, a plot zooms on +/-); its first input
 * is a field, not its editor. */
export async function editorOf(page: Page, target: ElementRef): Promise<Locator> {
  const loc = await locate(page, target);
  await openPropertyEditor(loc);
  const own = await loc.evaluate((e) => ['INPUT', 'SELECT', 'TEXTAREA'].includes(e.tagName) ||
    (e as HTMLElement).isContentEditable || e.matches('[name^="viewer-"], .d4-viewer')).catch(() => false);
  if (own)
    return loc;
  for (const selector of [CONTROL, EDITOR, EDITOR_PART]) {
    const inner = loc.locator(selector).first();
    if (await inner.count() > 0)
      return inner;
  }
  return loc;
}

export async function hasFocus(loc: Locator): Promise<boolean> {
  return loc.evaluate((e) => e === document.activeElement || e.contains(document.activeElement)).catch(() => false);
}

/** Types the text over whatever the editor holds, and again until it holds exactly that. A
 * keystroke that creates or rebuilds the editor lands at an unpredictable moment ("SEX" came back
 * "EXS"), and an editor the widget closes under the typing keeps only what came after it (a grid
 * cell typed "51" and committed "1"). An editor whose value cannot be read back is typed into once,
 * and so is one that refuses the text (read-only, disabled): refusing it is what the step after
 * such a typing claims. */
export async function typeVerified(editor: Locator, text: string, what: string): Promise<void> {
  const page = editor.page();
  const had = guide.filming(page) ?
    await editor.evaluate((e) => String((e as HTMLInputElement).value ?? e.textContent ?? '')).catch(() => '') : '';
  await editor.press('ControlOrMeta+A');
  // filmed, the text a field holds is seen selected before the new text replaces it, the keys on a key cap — unless the
  // new text goes on from it (a column picker's search opened by the name's first letter): then it is a typing going on
  if (had.trim() && !text.startsWith(had.trim()))
    await guide.still(page, ['ControlOrMeta+A']);
  await editor.pressSequentially(text);
  const refuses = await editor.evaluate((e) => (e as HTMLInputElement).readOnly || (e as HTMLInputElement).disabled ||
    e.getAttribute('aria-readonly') === 'true' || e.getAttribute('aria-disabled') === 'true').catch(() => false);
  if (refuses || await editor.inputValue().catch(() => null) === null)
    return;
  await expect.poll(async () => {
    if (await editor.inputValue() !== text) {
      await editor.press('ControlOrMeta+A');
      await editor.pressSequentially(text);
    }
    return editor.inputValue();
  }, {timeout: 5000, message: `the text typed into ${what}`}).toBe(text);
}

export async function typeInto(page: Page, target: ElementRef, text: string, commit = false): Promise<void> {
  const editor = await editorOf(page, target);
  // an editor that has the focus already (a cell editor the double-click just opened) is not
  // clicked: a click is what would blur it, and a blurred cell editor commits and closes
  if (!await hasFocus(editor))
    await editor.click();
  // key by key unless the kind says `fill`: Dart change listeners ignore `fill`
  if (gestureOf(page, target).type === 'fill')
    await editor.fill(text);
  else
    await typeVerified(editor, text, target.phrase);
  if (commit)
    await editor.press('Tab');
}

/** A paste, not a typing: the text goes to the page's clipboard and the platform's paste key puts
 * it into the editor over whatever it held — an editor that reads a pasted value differently from
 * typed keys (a list rewritten on paste) sees the paste. `\n` in the text is a line break. A guide
 * shows it as a person makes it, all at once: the keys as key caps, the editor before and after. */
export async function paste(page: Page, editor: Locator, text: string): Promise<void> {
  const value = text.replace(/\\n/g, '\n');
  await page.context().grantPermissions(['clipboard-read', 'clipboard-write']);
  await page.evaluate((t) => navigator.clipboard.writeText(t), value);
  if (!await hasFocus(editor))
    await editor.click();
  guide.keyPressed(page, 'ControlOrMeta+A');
  guide.keyPressed(page, 'ControlOrMeta+V');
  await editor.press('ControlOrMeta+A');
  await editor.press('ControlOrMeta+V');
}

export async function clear(page: Page, target: ElementRef): Promise<void> {
  const editor = await editorOf(page, target);
  await editor.click();
  await editor.press('ControlOrMeta+A');
  // filmed, the text is seen selected (Ctrl + A on a key cap) and then deleted (Del on a key cap)
  await guide.still(page, ['ControlOrMeta+A']);
  guide.keyPressed(page, 'Delete');
  await editor.press('Delete');
}

export function normalizeKey(key: string): string {
  const names: Record<string, string> = {ctrl: 'ControlOrMeta', control: 'ControlOrMeta', controlormeta: 'ControlOrMeta', cmd: 'Meta', meta: 'Meta',
    controlleft: 'ControlLeft', controlright: 'ControlRight', forwarddelete: 'Delete',
    alt: 'Alt', shift: 'Shift', esc: 'Escape', escape: 'Escape', enter: 'Enter', return: 'Enter',
    tab: 'Tab', space: 'Space', backspace: 'Backspace', delete: process.platform === 'darwin' ? 'Backspace' : 'Delete',
    del: process.platform === 'darwin' ? 'Backspace' : 'Delete',
    up: 'ArrowUp', down: 'ArrowDown', left: 'ArrowLeft', right: 'ArrowRight', home: 'Home', end: 'End',
    pageup: 'PageUp', pagedown: 'PageDown'};
  return key.split('+').map((part) => {
    const p = part.trim();
    return names[p.toLowerCase()] ?? (p.length === 1 ? p.toUpperCase() : p);
  }).join('+');
}

/** `Control+Shift` → the keys `withKeys` holds. */
export function keysOf(chord: string): string[] {
  return normalizeKey(chord).split('+');
}

/** A key goes to the focused element. Escape with a dialog open is meant for that dialog, which
 * closes on a keydown inside its container — and nothing guarantees the focus is still there (the
 * grid takes it back on a timer, a menu that just closed had it): so Escape is pressed on the
 * topmost dialog itself. */
export async function press(page: Page, key: string): Promise<void> {
  const name = normalizeKey(key);
  guide.keyPressed(page, name);
  const dialog = page.locator('[data-u2="dialog"], .d4-dialog').filter({visible: true}).last();
  if (name === 'Escape' && await dialog.count() > 0) {
    await dialog.press(name);
    return;
  }
  // a popup (a column's, a picker's) hides on the Escape that reaches the document: a field that
  // has the focus and keeps the key to itself (a card's search box the popup just filled) would
  // hold it back, so the key is pressed with nothing focused
  if (name === 'Escape' && await page.locator('.d4-popup-host').filter({visible: true}).count() > 0)
    await page.evaluate(() => (document.activeElement as HTMLElement | null)?.blur?.());
  await page.keyboard.press(name);
}

/** Types a column name into the open picker and presses Enter, without claiming the pick landed —
 * a selector that does not offer that column keeps the one it had, and the feature reads it
 * afterwards. Returns the popup, for the caller that does claim it.
 * The picker's search box does not exist until a letter is typed at the selector, which does not
 * always keep the focus its own mouse-down gave it — so the letter is pressed on that element. The
 * letter lands in the box at an unpredictable moment ("SEX" came back "EXS"), so the name is retyped
 * over whatever landed. Enter is pressed ON the box, because the grid moves the focus while it
 * filters. A guide films the picker with no tooltip over it (`guide.pickerFilmed`). */
export async function typeInColumnGrid(page: Page, option: string, what: string, selector?: Locator): Promise<Locator> {
  // the picker's column grid holds the backdrop grid; a column list on the page (the Aggregation
  // Editor's, the column manager) is a column grid too, and must not be taken for it; nor is a picker
  // another selector left hidden in the page (a closed dialog's)
  const popup = page.locator('.d4-column-grid:has(.d4-column-selector-backdrop)').filter({visible: true}).last();
  await popup.waitFor({state: 'visible', timeout: 10000});
  await guide.pickerFilmed(page, true);
  try {
    await (selector ? selector.press(option[0]) : page.keyboard.press(option[0]));
    const search = page.locator('input.d4-column-selector-search-input');
    await search.waitFor({state: 'visible', timeout: 10000});
    // a guide shows the picker open with its search box, the name typed short of its last letter
    // (the picker takes a name the moment it is complete and unique, before any row is clicked)
    // and the row it leaves, clicked as a person would; a test types the name and commits with Enter
    await guide.hop(page, search);
    if (guide.guideDir() && option.length > 1) {
      await typeVerified(search, option.slice(0, -1), `the column picker of ${what}`);
      const row = await pickerRow(popup, option);
      if (row) {
        await guide.hopAt(page, row, 'menu');
        await page.mouse.click(row.x + row.width / 2, row.y + row.height / 2);
        if (await popup.waitFor({state: 'detached', timeout: 1500}).then(() => true, () => false))
          return popup;
      }
    }
    await typeVerified(search, option, `the column picker of ${what}`);
    await search.press('Enter');
    return popup;
  }
  finally {
    await guide.pickerFilmed(page, false);
  }
}

/** The row of the open picker's grid that names the column, in page pixels, read through the
 * grid's JS API (`cell().bounds`, canvas-relative): the picker takes the row that becomes current,
 * and a status read makes one current when none is. */
async function pickerRow(popup: Locator, name: string): Promise<guide.GuideBox | null> {
  const grid = popup.locator('[name="viewer-Grid"]').first();
  if (await grid.count() === 0)
    return null;
  return grid.evaluate((el, n) => {
    const g = (window as any).DG.Widget.find(el);
    const names: string[] = g.dataFrame.col('__name').toList();
    const idx = names.indexOf(n);
    if (idx < 0 || !g.dataFrame.filter.get(idx))
      return null;
    const b = g.cell('__name', g.tableRowToGrid(idx)).bounds;
    const r = el.getBoundingClientRect();
    return {x: r.x + b.x, y: r.y + b.y, width: b.width, height: b.height};
  }, name).catch(() => null);
}

/** The same, and the popup's disappearance is the step's own outcome check: a picker still open
 * after Enter took no column, and is left showing the row the pointer previewed. */
export async function pickInColumnGrid(page: Page, option: string, what: string, selector?: Locator): Promise<void> {
  const popup = await typeInColumnGrid(page, option, what, selector);
  await popup.waitFor({state: 'detached', timeout: 5000}).catch(() => {
    throw new Error(`the column picker of ${what} is still open after Enter: "${option}" was not taken`);
  });
}

/** A mouse-down on a Dart column selector opens its column grid; the pointer then leaves it, since
 * the row it rests on is previewed onto the selector. A form that rebuilds its rows around the press
 * (Edit Aggregated Tooltip redraws every row when one is added or changed) can swallow it, so a
 * press that opened no column grid is made again on the selector as it is now. */
export async function openColumnSelector(page: Page, selector: Locator, leave = true): Promise<void> {
  const popup = page.locator('.d4-column-grid:has(.d4-column-selector-backdrop)').filter({visible: true});
  // a selector that aggregates (a bar chart's Value, a line chart's Y) starts with its aggregation's <select>: the
  // press goes on the column's name, which opens the picker
  const column = selector.locator('.d4-column-selector-column').first();
  const aggregates = await selector.locator('select').count() > 0;
  const target = aggregates && await column.isVisible().catch(() => false) ? column : selector;
  for (let attempt = 1; ; attempt++) {
    const box = await target.boundingBox();
    if (!box)
      throw new Error('the column selector has no box');
    await page.mouse.move(box.x + Math.min(10, box.width / 2), box.y + box.height / 2);
    await page.mouse.down();
    await page.mouse.up();
    const opened = attempt === 3 || await popup.first().waitFor({state: 'visible', timeout: 2000}).then(() => true, () => false);
    if (!opened)
      continue;
    if (leave) {
      const away = guide.guideDir() ? await besidePicker(page, box) : {x: 2, y: 2};
      await page.mouse.move(away.x, away.y);
    }
    return;
  }
}

/** A guide's pointer steps just off the selector, clear of the picker it opened: the page's corner,
 * where a test's goes, is a flight across the video and back. */
export async function besidePicker(page: Page, box: guide.GuideBox): Promise<{x: number; y: number}> {
  const popup = page.locator('.d4-column-grid:has(.d4-column-selector-backdrop)').filter({visible: true}).last();
  await popup.waitFor({state: 'visible', timeout: 5000}).catch(() => undefined);
  const picker = await popup.boundingBox().catch(() => null);
  const view = page.viewportSize() ?? {width: 1920, height: 1080};
  // the sidebar's icons slide their panels out under a resting pointer: a selector at the view's left edge (a tree
  // map's Color) stepped aside onto it, and the Toolbox slid over the clip until the pick ended
  const sidebar = await page.locator('.layout-sidebar').filter({visible: true}).first().boundingBox({timeout: 200})
    .catch(() => null);
  const cx = box.x + box.width / 2;
  const cy = box.y + box.height / 2;
  const clear = (p: {x: number; y: number}): boolean => p.x > 0 && p.y > 0 && p.x < view.width && p.y < view.height &&
    (!sidebar || p.x > sidebar.x + sidebar.width + 8) &&
    (!picker || p.x < picker.x - 4 || p.x > picker.x + picker.width + 4 || p.y < picker.y - 4 || p.y > picker.y + picker.height + 4);
  return [{x: box.x - 16, y: cy}, {x: cx, y: box.y - 16}, {x: box.x + box.width + 16, y: cy}, {x: cx, y: box.y + box.height + 16}]
    .find(clear) ?? {x: 2, y: 2};
}

/** The column names a column grid (a picker's, a column list's) holds in its row order — the rows its
 * search leaves, scrolled into view or not — read from its own table, since only rows on screen
 * report areas. */
export function columnGridNames(grid: Locator): Promise<string[]> {
  return grid.evaluate((el) => {
    const w = (window as any).DG.Widget.find(el);
    const names: string[] = [];
    for (let r = 0; r < w.dataFrame.filter.trueCount; r++)
      names.push(w.dataFrame.col('__name').get(w.gridRowToTable(r)));
    return names;
  });
}

/** Whether an open column picker hears Escape: it listens from the task after it opened, which puts the focus on
 * its search box when it has one (over 20 columns) and on the selector otherwise (`column_combo_box.dart`). The
 * check runs a task later than whatever the page has queued, so a picker's own task has run by then. */
function pickerListens(selector: Locator): Promise<boolean> {
  return selector.evaluate((sel) => new Promise<boolean>((resolve) => setTimeout(() => {
    const active = document.activeElement;
    resolve(active !== null && (sel.contains(active) || active.matches('.d4-column-selector-search-input')));
  }, 0))).catch(() => false);
}

/** The columns a Dart column selector offers, in its order: the picker is opened, its column grid
 * read and the picker dismissed with Escape. */
export async function columnSelectorChoices(page: Page, target: ElementRef): Promise<string[]> {
  const loc = await locate(page, target);
  await openPropertyEditor(loc);
  const selector = await loc.first().evaluate((e) => e.classList.contains('d4-column-selector')) ?
    loc.first() : loc.locator('.d4-column-selector').filter({visible: true}).first();
  if (await selector.count() === 0)
    throw new Error(`${target.phrase} has no column selector`);
  await openColumnSelector(page, selector);
  const popup = page.locator('.d4-column-grid:has(.d4-column-selector-backdrop)').filter({visible: true}).last();
  await popup.waitFor({state: 'visible', timeout: 10000});
  const names = await columnGridNames(popup.locator('[name="viewer-Grid"]').first());
  await expect.poll(() => pickerListens(selector), {message: `the column picker of ${target.phrase} focused`})
    .toBe(true);
  await page.keyboard.press('Escape');
  await popup.waitFor({state: 'detached', timeout: 5000}).catch(() => {
    throw new Error(`the column picker of ${target.phrase} is still open after Escape`);
  });
  return names;
}

export async function select(page: Page, target: ElementRef, option: string): Promise<void> {
  const loc = await locate(page, target);
  await openPropertyEditor(loc);
  // a property grid redraws its rows after a change to another property, dropping the editor just
  // opened: a row that lost it is opened once more
  if (await loc.first().evaluate((e) => e.matches('tr.property-grid-item') && !e.querySelector('select, input, .d4-column-selector')).catch(() => false))
    await openPropertyEditor(loc);
  // a Dart choice input's name can land on its <select> itself rather than on the host around it
  const native = await loc.first().evaluate((e) => e.tagName === 'SELECT') ? loc.first() : loc.locator('select').first();
  if (await native.count() > 0) {
    await selectNative(page, native, option);
    return;
  }
  // a Dart radio group (`ui-input-radio`) offers its options as radios, each behind its own label
  const radio = loc.locator(`input[type="radio"][data-value="${option.replace(/"/g, '\\"')}"]`).first();
  if (await radio.count() > 0) {
    const id = await radio.getAttribute('id');
    await (id ? loc.locator(`label[for="${id}"]`).first() : radio).click();
    await expect(radio, `"${option}" chosen in ${target.phrase}`).toBeChecked({timeout: 5000});
    return;
  }
  const columnSelector = (await loc.first().evaluate((el) => el.classList.contains('d4-column-selector'))) ? loc.first() : loc.locator('.d4-column-selector').first();
  if (await columnSelector.count() > 0) {
    await openColumnSelector(page, columnSelector);
    await pickInColumnGrid(page, option, target.phrase, columnSelector);
    await expect(columnSelector.locator('.d4-column-selector-column')).toHaveText(exactText(option), {timeout: 5000});
    return;
  }
  const editor = await editorOf(page, target);
  // the Dart property grid puts its <select> into the value cell only once that cell is clicked
  const cell = loc.locator('.property-grid-item-value').first();
  await (await cell.count() > 0 ? cell : editor).click();
  const shown = loc.locator('select').first();
  if (await shown.count() > 0) {
    await selectNative(page, shown, option);
    return;
  }
  let options = optionsNamed(page, option);
  await options.first().waitFor({timeout: 1500}).catch(() => undefined);
  // comboboxes and typeaheads open on a keystroke, not on the click
  if (await options.count() === 0 && await editor.getAttribute('role') === 'combobox') {
    await editor.press('ArrowDown');
    await options.first().waitFor({timeout: 1500}).catch(() => undefined);
  }
  if (await options.count() === 0)
    options = page.locator(OPTION).filter({hasText: new RegExp(escapeRegExp(option), 'i')});
  await guide.hop(page, options.first());
  await options.first().click();
}

/** A native `<select>`: `selectOption` for a test. A guide films the choice the way a person makes it: headless
 * Chromium draws no open list on the page (the browser's popup is not in its pictures), so the page draws one — the
 * select's options under it, in its font, the current one ticked and lit, a scroll bar when it holds more than
 * twelve — and the video shows the select pressed, that list, the pointer going to the option, the option lit as
 * the pointer reaches it and pressed, and the select with the option taken. The list is pressed on film only
 * (`guide.pressShown`): the page gets no event, a dialog around the select no Enter. */
export async function selectNative(page: Page, select: Locator, option: string): Promise<void> {
  if (!guide.filming(page)) {
    await select.selectOption({label: option});
    return;
  }
  await guide.hop(page, select, 'list');
  const box = await select.boundingBox();
  if (box)
    await guide.pressShown(page, box, 'select');
  // no named functions in the page: tsx wraps them in a `__name` call the page lacks
  const drawn = await select.evaluate((e, opt) => {
    const sel = e as HTMLSelectElement;
    const r = sel.getBoundingClientRect();
    const cs = getComputedStyle(sel);
    const rows = Array.from(sel.options);
    const current = sel.selectedOptions[0]?.label;
    const rowH = Math.max(18, Math.round(parseFloat(cs.fontSize) * 1.6));
    const shown = Math.min(rows.length, 12);
    const below = innerHeight - r.bottom - 4;
    const up = below < shown * rowH + 8 && r.top > below;
    const list = document.createElement('div');
    list.setAttribute('data-bdd-select-list', '');
    Object.assign(list.style, {position: 'fixed', left: `${r.left}px`, minWidth: `${r.width}px`, zIndex: '2147483647',
      background: '#fff', border: '1px solid #b9b9b9', borderRadius: '5px', boxShadow: '0 6px 18px rgba(0,0,0,0.22)',
      padding: '3px 0', boxSizing: 'border-box', font: cs.font, color: '#202020', pointerEvents: 'none',
      ...(up ? {bottom: `${innerHeight - r.top + 2}px`} : {top: `${r.bottom + 2}px`})});
    const scroller = document.createElement('div');
    Object.assign(scroller.style, {maxHeight: `${shown * rowH}px`, overflow: 'hidden'});
    list.appendChild(scroller);
    let lit: HTMLElement | null = null;
    let target: HTMLElement | null = null;
    for (const o of rows) {
      const row = document.createElement('div');
      row.textContent = (o.label === current ? '✓ ' : ' ') + o.label;
      Object.assign(row.style, {height: `${rowH}px`, lineHeight: `${rowH}px`, whiteSpace: 'nowrap',
        padding: `0 ${rows.length > shown ? 22 : 14}px 0 6px`});
      if (o.label === current) {
        Object.assign(row.style, {background: '#2f6fde', color: '#fff'});
        row.setAttribute('data-bdd-select-lit', '');
        lit = row;
      }
      if (o.label === opt) {
        row.setAttribute('data-bdd-select-row', 'target');
        target = row;
      }
      scroller.appendChild(row);
    }
    document.body.appendChild(list);
    if (!target)
      return null;
    // a long list opens on the current option, as a native one does — on both it and the option where both fit,
    // else scrolled to the option afterwards
    const t = (target as HTMLElement).offsetTop;
    const c = lit ? (lit as HTMLElement).offsetTop : t;
    const view = scroller.clientHeight;
    const span = scroller.scrollHeight - view;
    const both = rows.length <= shown || Math.abs(t - c) + rowH <= view - rowH;
    scroller.scrollTop = Math.max(0, Math.min(span, (both ? (t + c + rowH) / 2 : c + rowH / 2) - view / 2));
    if (rows.length > shown) {
      const track = document.createElement('div');
      Object.assign(track.style, {position: 'absolute', right: '4px', top: '5px', bottom: '5px', width: '6px',
        borderRadius: '3px', background: '#ececec'});
      const thumb = document.createElement('div');
      thumb.setAttribute('data-bdd-select-thumb', '');
      Object.assign(thumb.style, {position: 'absolute', left: '0', right: '0', borderRadius: '3px',
        background: '#a9a9a9', height: `${100 * view / scroller.scrollHeight}%`,
        top: `${span > 0 ? 100 * (1 - view / scroller.scrollHeight) * scroller.scrollTop / span : 0}%`});
      track.appendChild(thumb);
      list.appendChild(track);
    }
    return {scrollTo: both ? null : Math.max(0, Math.min(span, t + rowH / 2 - view / 2))};
  }, option);
  try {
    if (drawn) {
      // the list as it opens, the current option lit; a long one scrolled to the option under the pointer; then the
      // option lit as the pointer reaches it, and pressed
      const row = page.locator('[data-bdd-select-row="target"]').first();
      const listBox = drawn.scrollTo === null ? null :
        await page.locator('[data-bdd-select-list]').first().boundingBox();
      if (listBox) {
        await guide.hopAt(page, listBox, 'menu');
        await guide.pointShown(page, {x: listBox.x + listBox.width / 2 - 1, y: listBox.y + listBox.height / 2 - 1,
          width: 2, height: 2});
        // the list scrolls under the pointer as a wheel turns it, pictured as it goes, not a page in one frame
        const from = await page.evaluate(() =>
          (document.querySelector('[data-bdd-select-list]')?.firstElementChild as HTMLElement | null)?.scrollTop ?? 0);
        for (let i = 1; i <= 6; i++) {
          const f = i / 6;
          await page.evaluate((top) => {
            const scroller = document.querySelector('[data-bdd-select-list]')?.firstElementChild as HTMLElement | null;
            const thumb = document.querySelector('[data-bdd-select-thumb]') as HTMLElement | null;
            if (!scroller)
              return;
            scroller.scrollTop = top;
            const span = scroller.scrollHeight - scroller.clientHeight;
            if (thumb && span > 0)
              thumb.style.top =
                `${100 * (1 - scroller.clientHeight / scroller.scrollHeight) * scroller.scrollTop / span}%`;
          }, from + (drawn.scrollTo! - from) * f * f * (3 - 2 * f));
          await guide.still(page);
        }
      }
      await guide.hop(page, row, 'menu');
      const rowBox = await row.boundingBox();
      if (rowBox) {
        await guide.pointShown(page, rowBox);
        await page.evaluate(() => {
          const old = document.querySelector('[data-bdd-select-lit]') as HTMLElement | null;
          if (old)
            Object.assign(old.style, {background: '', color: ''});
          const row = document.querySelector('[data-bdd-select-row="target"]') as HTMLElement | null;
          if (row)
            Object.assign(row.style, {background: '#2f6fde', color: '#fff'});
        });
        await guide.hop(page, row, 'menu');
        await guide.pressShown(page, rowBox, 'option');
      }
    }
  }
  finally {
    await page.evaluate(() => document.querySelectorAll('[data-bdd-select-list]').forEach((e) => e.remove()));
  }
  await select.selectOption({label: option});
}

/** Popup rows called `option`: by their whole text, by their primary-text part, or by a title/aria label. */
function optionsNamed(page: Page, option: string): Locator {
  const all = page.locator(OPTION);
  const exact = exactText(option);
  return all.filter({hasText: exact})
    .or(all.filter({has: page.locator(OPTION_LABEL, {hasText: exact})}))
    .or(page.locator(withAttr(OPTION, `[title="${cssString(option)}" i]`)))
    .or(page.locator(withAttr(OPTION, `[aria-label="${cssString(option)}" i]`)));
}

export const CHECKABLE = 'input[type="checkbox"], input[type="radio"], [role="checkbox"], [role="switch"]';

/** Two buttons that set an on/off state, the first one on (the Save project dialog's Live | Snapshot): a group of
 * `aria-pressed` buttons, not a switch, since a switch hides its children from assistive tech. */
export const PRESSED_PAIR = '[role="group"]:has(> button[aria-pressed])';

/** The locator once something matches it, so a choice between the element and a control inside it
 * is made on what the page shows, not on a dialog still building its rows (a Data sync switch is
 * hidden until the dialog has looked at the table's source). */
export async function whenPresent(loc: Locator): Promise<Locator> {
  await expect(loc.first()).toBeAttached();
  return loc;
}

export async function setChecked(page: Page, target: ElementRef, checked: boolean): Promise<void> {
  const loc = await whenPresent(await locate(page, target));
  // the Dart switch keeps its checkbox hidden and takes the click on a div, and a pressed pair (Live | Snapshot)
  // takes it on the button that sets the state: neither is settable as a checkbox
  if (await loc.first().locator(`.ui-input-switch, ${PRESSED_PAIR}`).count() > 0)
    return setSwitched(page, target, checked);
  const box = loc.locator(CHECKABLE).first();
  if (await box.count() > 0) {
    await box.setChecked(checked);
    return;
  }
  await loc.setChecked(checked);
}

export async function toggle(page: Page, target: ElementRef): Promise<void> {
  const loc = await whenPresent(await locate(page, target));
  const box = loc.locator(`.ui-input-switch, ${CHECKABLE}`).first();
  await (await box.count() > 0 ? box : loc).click();
}

/** A guide takes the pointer off the dialog's content first, unfilmed, onto its title: a lens or a tooltip that follows
 * the pointer (Bio's magnifier over a molecule) would stay drawn where the pointer rested, frozen, while the video's
 * pointer goes to the close icon. */
export async function close(page: Page, target: ElementRef): Promise<void> {
  const loc = await locate(page, target);
  // a dock tab's own close button has no name; it closes on mousedown, which a click sends
  const tabClose = loc.locator(':scope > .tab-handle-close-button').first();
  if (await tabClose.count() > 0) {
    await tabClose.click();
    return;
  }
  const button = loc.locator(DIALOG_CLOSE).first();
  if (await button.count() > 0) {
    if (guide.filming(page)) {
      const named = loc.locator('.d4-dialog-title, [data-u2-part="title"]').filter({visible: true}).first();
      const title = (await named.count() > 0 ? await named.boundingBox() : null) ?? await button.boundingBox();
      if (title) {
        await guide.moveUnfilmed(page, title.x + title.width / 2, title.y + title.height / 2);
        await guide.hop(page, button);
      }
    }
    await button.click();
  }
  else
    await page.keyboard.press('Escape');
}

export async function focus(page: Page, target: ElementRef): Promise<void> {
  await (await editorOf(page, target)).focus();
}

export async function pressIn(page: Page, target: ElementRef, key: string): Promise<void> {
  guide.keyPressed(page, normalizeKey(key));
  // a d4 grid (the spreadsheet, a categorical filter card) listens for keys on its overlay canvas,
  // which is what a click focuses: the element's root never sees them. Other viewers have an overlay
  // too (the box plot's T) and listen on their root, so only the grid's — beside its scroll bars — counts
  const overlay = (await locate(page, target)).locator(':has(> .d4-grid-horz-scroll) > canvas[name="overlay"]')
    .filter({visible: true}).first();
  if (await overlay.count() > 0) {
    await overlay.press(normalizeKey(key));
    return;
  }
  await (await editorOf(page, target)).press(normalizeKey(key));
}

const PRESS_EVENTS = ['pointerdown', 'mousedown', 'pointerup', 'mouseup', 'click', 'dblclick'];

/** The mouse pressed on [from] and nowhere else. Playwright's `dragTo`, when the source moves between its check
 * and its press (a gallery reflowing as a panel opens), presses again with the first press still down, and a
 * Dart drag begun that way never drops. Here a hover aims the press (it retries until the source is under the
 * pointer), and a press that still lands off the source is kept from the page and released before the next try. */
async function pressOn(page: Page, from: Locator, phrase: string): Promise<void> {
  // a press that hit takes its guard down at once; one that missed keeps it through the release it is kept from
  const unguard = (onlyIfHit: boolean): Promise<true | string> => page.evaluate(([types, onlyIfHit]) => {
    const w = window as any;
    const guard = w.__bddPressGuard;
    const hit = guard.hit ?? 'nothing';
    if (onlyIfHit && hit !== true)
      return hit;
    for (const type of types)
      window.removeEventListener(type, guard.listener, true);
    delete w.__bddPressGuard;
    return hit;
  }, [PRESS_EVENTS, onlyIfHit] as [string[], boolean]);
  for (let attempt = 1; ; attempt++) {
    await approach(page, from);
    await from.hover();
    await from.evaluate((source, types) => {
      const guard: {hit?: true | string; listener?: (e: Event) => void} = {};
      guard.listener = (e: Event) => {
        if (guard.hit === undefined) {
          const t = e.target as Element;
          const named = t.closest?.('[name]');
          const what = named ? `[name="${named.getAttribute('name')}"]` : t.tagName?.toLowerCase();
          guard.hit = e.composedPath().includes(source) || `${what} "${(t.textContent ?? '').trim().slice(0, 40)}"`;
        }
        if (guard.hit !== true) {
          e.preventDefault();
          e.stopImmediatePropagation();
        }
      };
      for (const type of types)
        window.addEventListener(type, guard.listener, true);
      (window as any).__bddPressGuard = guard;
    }, PRESS_EVENTS);
    await page.mouse.down();
    const hit = await unguard(true);
    if (hit === true)
      return;
    await page.mouse.up();
    await unguard(false);
    if (attempt === 5)
      throw new Error(`the press that starts the drag of ${phrase} reached ${hit} instead, five times`);
  }
}

/** `dragTo` for a test, with the press guarded (`pressOn`) and the drop where `dragTo` drops: one move to the
 * middle of the target's visible part once nothing covers it there (the drag has not begun, so no drop zone
 * does yet), then the release; a drop that cannot be made releases the press before it fails. A guide pictures
 * a drag from the page's mouse, which a locator's own gestures never pass through, so it presses the middle of
 * what the source shows (a label is a full-width row) and moves in steps; the source is located last, so it is
 * what the step lights. */
export async function drag(page: Page, source: ElementRef, target: ElementRef): Promise<void> {
  if (!guide.guideDir()) {
    const from = await locate(page, source);
    const to = await locate(page, target);
    await pressOn(page, from, source.phrase);
    try {
      await to.scrollIntoViewIfNeeded();
      const b = await to.boundingBox();
      const view = page.viewportSize() ?? {width: Infinity, height: Infinity};
      const [left, right] = b == null ? [0, 0] : [Math.max(b.x, 0), Math.min(b.x + b.width, view.width)];
      const [top, bottom] = b == null ? [0, 0] : [Math.max(b.y, 0), Math.min(b.y + b.height, view.height)];
      if (left >= right || top >= bottom)
        throw new Error(`${target.phrase} is outside the viewport: nothing to drop on`);
      const point = {x: (left + right) / 2, y: (top + bottom) / 2};
      await expect.poll(() => to.evaluate((el, p) => el.contains(document.elementFromPoint(p.x, p.y)), point),
        {message: `${target.phrase} under the drop point, with nothing over it`}).toBe(true);
      await page.mouse.move(point.x, point.y);
      await page.mouse.up();
    }
    catch (e) {
      await page.mouse.up();
      throw e;
    }
    return;
  }
  const to = await locate(page, target);
  const from = await locate(page, source);
  await from.scrollIntoViewIfNeeded();
  const a = await from.evaluate((e) => {
    const range = document.createRange();
    range.selectNodeContents(e);
    const text = range.getBoundingClientRect();
    const b = text.width > 0 ? text : e.getBoundingClientRect();
    return {x: b.x + b.width / 2, y: b.y + b.height / 2};
  });
  await page.mouse.move(a.x, a.y);
  await page.mouse.down();
  await page.mouse.move(a.x + 6, a.y + 6, {steps: 2});
  const b = (await to.boundingBox())!;
  await page.mouse.move(b.x + b.width / 2, b.y + b.height / 2, {steps: 10});
  await page.mouse.up();
}

/** Where an element says it is open: `aria-expanded` on itself or on its header/trigger inside;
 * for the Dart tree, which has neither, the class its twistie carries; for a Dart property grid
 * category, its icon (minus while open, plus while folded). `null` when the element says nothing
 * (a leaf row has no twistie). */
export function readExpanded(loc: Locator): Promise<boolean | null> {
  return loc.first().evaluate((el) => {
    const aria = el.getAttribute('aria-expanded') ?? el.querySelector('[aria-expanded]')?.getAttribute('aria-expanded');
    if (aria != null)
      return aria === 'true';
    if (el.matches('.property-grid-category'))
      return el.querySelector('.property-grid-icon-minus') !== null;
    const twistie = el.matches('.d4-tree-view-tri, .u2-tree-twistie') ? el :
      el.querySelector('.d4-tree-view-tri, .u2-tree-twistie');
    return twistie === null ? null :
      twistie.classList.contains('d4-tree-view-tri-expanded') || twistie.classList.contains('u2-tree-twistie-expanded');
  });
}

/** What a Dart tree group says about its children in the `data-state` of its children host —
 * `loading` while an expansion fetches them, `loaded` once every child is in the DOM, `error` when
 * the fetch failed; `null` for a row that is not a Dart group. The twistie class read above is the
 * intent to expand, stamped in the same turn as the click; this is the readiness. */
export function readChildrenState(loc: Locator): Promise<string | null> {
  return loc.first().evaluate((el) => {
    const group = el.parentElement?.matches('.d4-tree-view-group') ? el.parentElement : null;
    const host = group?.querySelector(':scope > .d4-tree-view-group-host') as HTMLElement | null;
    return host?.dataset.state ?? null;
  });
}

/** Reads where the element is first, so a tree row that is already open stays open — without
 * that, "user expands" would close it. An expanded Dart group is also waited for until its
 * children are loaded (or their fetch failed), so the step after can address them — one found
 * open too: a rebuilt tree reopens its groups and refetches their children. */
export async function setExpanded(page: Page, target: ElementRef, expanded: boolean): Promise<void> {
  const self = (await locate(page, target)).first();
  if (await readExpanded(self) !== expanded) {
    const inner = self.locator('[aria-expanded]').first();
    const control = await self.getAttribute('aria-expanded') !== null ? self : await inner.count() > 0 ? inner : self;
    // a tree row selects on click and toggles on its twistie
    const twistie = control.locator(TWISTIE).first();
    await (await twistie.count() > 0 ? twistie : control).click();
    await expect.poll(() => readExpanded(self),
      {message: `${target.phrase} after ${expanded ? 'expanding' : 'collapsing'} it`}).toBe(expanded);
  }
  if (expanded)
    await expect.poll(() => readChildrenState(self), {message: `the children of ${target.phrase} after expanding it`}).not.toBe('loading');
}

/** A switch that governs something: the Dart `SwitchInput` draws it as `div.ui-input-switch` and
 * keeps its real checkbox hidden, so neither a click nor a read can go through the control. */
const SWITCH = `[role="switch"], .ui-input-switch, ${PRESSED_PAIR}`;

/** The switch of an element, which a parameter form does not put inside it: the sensitivity
 * analysis form inserts the switch into the input's own host, the fitting form leaves it as a
 * separate input before it (`getSwitchElement`, compute-utils). A part selector cannot climb out
 * of the element and a composition would name the wrong parameter's switch, so the search is one
 * gesture — itself, inside, then back over the siblings — and the one it finds is marked, the way
 * a typed-into editor is, because a sibling has no phrase of its own. */
export async function switchOf(page: Page, target: ElementRef): Promise<Locator> {
  const self = (await locate(page, target)).first();
  const found = await self.evaluate((el, sel) => {
    for (const old of Array.from(document.querySelectorAll('[data-bdd-switch]')))
      old.removeAttribute('data-bdd-switch');
    let hit: Element | null = el.matches(sel) ? el : el.querySelector(sel);
    for (let sib = el.previousElementSibling; hit === null && sib !== null; sib = sib.previousElementSibling)
      hit = sib.matches(sel) ? sib : sib.querySelector(sel);
    if (hit === null)
      return false;
    hit.setAttribute('data-bdd-switch', '');
    return true;
  }, SWITCH);
  if (!found)
    throw new Error(`${target.phrase} has no switch, inside it or beside it`);
  return page.locator('[data-bdd-switch]');
}

/** `aria-checked` when the platform says it, the first button of a pressed pair, else the class the Dart switch carries. */
export function readSwitch(loc: Locator): Promise<boolean | null> {
  return loc.first().evaluate((el) => {
    const first = el.querySelector(':scope > button[aria-pressed]');
    if (first !== null)
      return first.getAttribute('aria-pressed') === 'true';
    const aria = el.getAttribute('aria-checked');
    if (aria !== null)
      return aria === 'true';
    const sw = el.classList.contains('ui-input-switch') ? el : el.querySelector('.ui-input-switch');
    return sw === null ? null : sw.classList.contains('ui-input-switch-on');
  });
}

/** Idempotent, like `setExpanded`: a switch already on stays on. */
export async function setSwitched(page: Page, target: ElementRef, on: boolean): Promise<void> {
  const sw = await switchOf(page, target);
  if (await readSwitch(sw) === on)
    return;
  // the switch can sit outside the input it governs (a fitting form puts it before the input): a guide lights it, not
  // the input the step named
  await guide.hop(page, sw);
  // a pressed pair (the Save project dialog's Live | Snapshot) takes the press of the button that sets the state
  if (await sw.first().evaluate((el) => el.querySelectorAll(':scope > button[aria-pressed]').length === 2))
    await sw.first().locator(':scope > button').nth(on ? 0 : 1).click();
  else
    await sw.click();
  await expect.poll(() => readSwitch(sw),
    {message: `the switch of ${target.phrase} after switching it ${on ? 'on' : 'off'}`}).toBe(on);
}

/** A line at the top of a code editor. An editor's document is not an input value — CodeMirror
 * keeps it in its own model behind a hidden textarea — so the text goes in through the keyboard at
 * the caret, and the claim is the text the editor then shows. Control+Home rather than a click at
 * the first line: an editor scrolled down renders no first line to click. */
export async function insertLine(page: Page, target: ElementRef, text: string): Promise<void> {
  const loc = (await locate(page, target)).first();
  await loc.click();
  await press(page, 'Control+Home');
  await page.keyboard.type(text);
  await page.keyboard.press('Enter');
  await expect(loc, `${target.phrase} after the line was typed`).toContainText(text);
}

/** A line of a code editor (CodeMirror 5 or 6), found by how it starts — whitespace ignored, as a
 * reader copies it — and replaced, or followed by a new line. The caret goes to the end of that line
 * by a click there and End; the line is selected with Shift+Home, which both editors keep to the line. */
async function caretAtLineStarting(page: Page, target: ElementRef, start: string): Promise<Locator> {
  const loc = (await locate(page, target)).first();
  const want = start.replace(/\s+/g, '');
  const lines = loc.locator('.cm-line, .CodeMirror-line');
  let line: Locator | null = null;
  await expect.poll(async () => {
    const texts = await lines.allTextContents();
    const i = texts.findIndex((t) => t.replace(/\s+/g, '').startsWith(want));
    line = i < 0 ? null : lines.nth(i);
    return i >= 0 ? 'found' : `no line of ${target.phrase} starts with "${start}"; it has: ${texts.slice(0, 30).join(' | ')}`;
  }, {message: `the line starting with "${start}" in ${target.phrase}`}).toBe('found');
  await line!.click();
  await page.keyboard.press('End');
  return loc;
}

/** A line of the editor reads exactly the text typed: text found anywhere in the document would also pass
 * when the typing landed elsewhere or the editor added to it. Home stops at a line's indentation, which
 * the line keeps. */
async function expectWholeLine(loc: Locator, text: string, what: string): Promise<void> {
  const lines = loc.locator('.cm-line, .CodeMirror-line');
  await expect.poll(async () => {
    const texts = (await lines.allTextContents()).map((t) => t.replace(/\u200b/g, '').trim());
    return texts.includes(text.trim()) ? 'found' : `it has: ${texts.slice(0, 30).join(' | ')}`;
  }, {message: `a line of ${what} reading exactly "${text}" after its indentation`}).toBe('found');
}

export async function replaceLine(page: Page, target: ElementRef, start: string, text: string): Promise<void> {
  const loc = await caretAtLineStarting(page, target, start);
  await page.keyboard.press('Shift+Home');
  await page.keyboard.type(text);
  await expectWholeLine(loc, text, `${target.phrase} after the line was replaced`);
}

export async function insertLineAfter(page: Page, target: ElementRef, start: string, text: string): Promise<void> {
  const loc = await caretAtLineStarting(page, target, start);
  await page.keyboard.press('Enter');
  // an editor that indents or closes brackets on Enter would change the typed line; start it clean
  await page.keyboard.press('Shift+Home');
  await page.keyboard.type(text);
  await expectWholeLine(loc, text, `${target.phrase} after the line was added`);
}

/** A value set by dragging the slider of an input, not by typing into it: a real pointer press on
 * the thumb, a walk to where the value lives on the track, and a release. The track says what it
 * spans (`min`, `max`, `step`), so a feature can name the value a reader would aim at; a pixel of a
 * 200-px track is worth a hundredth of the range, so the landing is checked against the coarser of
 * one step and one pixel. */
export async function dragSlider(page: Page, target: ElementRef, value: number): Promise<void> {
  const loc = (await locate(page, target)).first();
  const range = loc.locator('input[type="range"]').first();
  if (await range.count() === 0)
    throw new Error(`${target.phrase} has no slider to drag`);
  const track = await range.evaluate((el: HTMLInputElement) =>
    ({min: Number(el.min), max: Number(el.max), step: Number(el.step) || 0, value: Number(el.value)}));
  if (value < track.min || value > track.max)
    throw new Error(`the slider of ${target.phrase} spans ${track.min} to ${track.max}, so it cannot be dragged to ${value}`);
  const box = await range.boundingBox();
  if (box === null)
    throw new Error(`the slider of ${target.phrase} has no rectangle on the page`);
  const at = (v: number): number => box.x + box.width * ((v - track.min) / (track.max - track.min));
  const y = box.y + box.height / 2;
  const from = at(track.value);
  const to = at(value);
  await page.mouse.move(from, y);
  await page.mouse.down();
  for (let i = 1; i <= 8; i++)
    await page.mouse.move(from + (to - from) * i / 8, y);
  // the thumb travels a track shorter than the input by its own width, so the aim can land a step off: a hand
  // watches the value and nudges the thumb before letting go
  const want = track.step > 0 ? track.min + Math.round((value - track.min) / track.step) * track.step : value;
  const close = Math.max(track.step, (track.max - track.min) / box.width) / 2;
  let x = to;
  for (let i = 0; i < 40; i++) {
    const now = Number(await range.inputValue());
    if (Math.abs(now - want) <= close)
      break;
    x += now < want ? 1 : -1;
    await page.mouse.move(x, y);
  }
  await page.mouse.up();
  const tolerance = Math.max(track.step, (track.max - track.min) / box.width) * 2;
  await expect.poll(async () => Math.abs(Number(await range.inputValue()) - value) <= tolerance,
    {message: `the slider of ${target.phrase} within ${tolerance} of ${value} after the drag`}).toBe(true);
}
