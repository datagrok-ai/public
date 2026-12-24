import {readFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {join} from 'node:path';
import {Page} from '@playwright/test';
import {expect, pollMs} from '../../src/runtime/patience.js';
import {Given, Then, When} from '../../src/registry.js';
import type {ElementRef} from '../../src/runtime/args.js';
import {el} from '../../src/runtime/args.js';
import {expectCount, expectOption, expectOptions, expectState, expectSwitched, expectText, expectValue, expectValueBetween, expectVisible, readValue,
  State} from '../../src/runtime/assertions.js';
import * as g from '../../src/runtime/gestures.js';
import * as guide from '../../src/runtime/guide.js';
import {atFeatureEnd} from '../../src/runtime/harness.js';
import {cssString, escapeRegExp, locate} from '../../src/runtime/locate.js';
import {centerOf, dragFrom} from '../../src/runtime/viewers.js';

export const clickOn = When('user clicks (on ){element}', (page: Page, target: ElementRef) => g.click(page, target), {tier: 'ui'});
export const clickOnHolding = When('user clicks (on ){element} holding {key}', (page: Page, target: ElementRef, key: string) =>
  g.withKeys(page, [key], () => g.click(page, target)),
{tier: 'ui', description: 'a click with a key or a chord held: Control adds a card or a row to the selection, Shift extends it'});
export const doubleClickOn = When('user double-clicks (on ){element}', (page: Page, target: ElementRef) => g.dblclick(page, target), {tier: 'ui'});
export const rightClickOn = When('user right-clicks (on ){element}', (page: Page, target: ElementRef) => g.rightclick(page, target), {tier: 'ui'});
export const hoverOver = When('user hovers (over ){element}', (page: Page, target: ElementRef) => g.hover(page, target), {tier: 'ui'});
export const pointerOver = When('user moves the pointer over {element}', async (page: Page, target: ElementRef) => {
  const box = await (await locate(page, target)).filter({visible: true}).first().boundingBox();
  if (!box)
    throw new Error(`${target.phrase} has no box to move the pointer over`);
  await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2, {steps: 2});
}, {tier: 'ui', description: 'the pointer moved to the middle of the element and nothing waited for after it — for a layer the first move takes away, where a hover would wait for the element to see the pointer enter'});
export const focusOn = When('user focuses (on ){element}', (page: Page, target: ElementRef) => g.focus(page, target), {tier: 'ui'});
export const typeInto = When('user types {string} in(to) {element}', (page: Page, text: string, target: ElementRef) => g.typeInto(page, target, text), {tier: 'ui'});
export const enterInto = When('user enters {string} in(to) {element}', (page: Page, text: string, target: ElementRef) => g.typeInto(page, target, text, true),
  {tier: 'ui', description: 'types and commits (Tab)'});
export const insertLine = When('user puts {string} on the first line of {element}',
  (page: Page, text: string, target: ElementRef) => g.insertLine(page, target, text),
  {tier: 'ui', description: 'a line typed into a code editor, whose document is not an input value'});
export const replaceLine = When('user replaces the line starting with {string} in {element} with {string}',
  (page: Page, start: string, target: ElementRef, text: string) => g.replaceLine(page, target, start, text),
  {tier: 'ui', description: 'the first line of a code editor that starts with the text (spaces ignored), selected and typed over'});
export const insertLineAfter = When('user puts {string} on a new line after the line starting with {string} in {element}',
  (page: Page, text: string, start: string, target: ElementRef) => g.insertLineAfter(page, target, start, text),
  {tier: 'ui', description: 'a new line typed right after the first line of a code editor that starts with the text'});
export const clearField = When('user clears {element}', (page: Page, target: ElementRef) => g.clear(page, target), {tier: 'ui'});
/** One pass at a person's pace, never retyped: the typing above retypes until the field holds the text, which
 * a field that drops keys only the first time would survive. */
export const typeKeyByKey = When('user types {string} key by key into {element}', async (page: Page, text: string, target: ElementRef) => {
  const editor = await g.editorOf(page, target);
  await editor.click();
  await editor.press('ControlOrMeta+A');
  await page.keyboard.type(text, {delay: 120});
}, {tier: 'ui', description: 'clicks the field, selects its text and types once at 120 ms a key; the field is not read back here'});
/** For an element whose app takes the select-all key for itself: the text is selected the way a pointer does it. */
export const selectTextOf = When('user selects the text of {element}', async (page: Page, target: ElementRef) => {
  const loc = await locate(page, target);
  await loc.click({clickCount: 3});
  await expect.poll(() => page.evaluate(() => window.getSelection()?.toString() ?? ''),
    {message: `the selected text of ${target.phrase}`}).toBe((await loc.innerText()).trim());
}, {tier: 'ui', description: 'a triple click on the element, checked by what the page reports as selected'});
export const replaceTextOf = When('user replaces the text of {element} with {string}', async (page: Page, target: ElementRef, text: string) => {
  const loc = await locate(page, target);
  await loc.selectText();
  await page.keyboard.type(text);
  // an input's text is its value: its textContent is always empty
  if (await loc.evaluate((e) => e instanceof HTMLInputElement || e instanceof HTMLTextAreaElement))
    await expect(loc, `the text typed into ${target.phrase}`).toHaveValue(text);
  else
    await expect(loc, `the text typed into ${target.phrase}`).toHaveText(text);
}, {tier: 'ui', description: 'the text selected as a drag over it does, then typed: for a contenteditable whose app owns the select-all key, or an input; not committed'});
export const pressKey = When('user presses {key}', (page: Page, key: string) => g.press(page, key), {tier: 'ui'});
export const pressKeyIn = When('user presses {key} in {element}', (page: Page, key: string, target: ElementRef) => g.pressIn(page, target, key), {tier: 'ui'});
export const selectIn = When('user selects {string} in {element}', (page: Page, option: string, target: ElementRef) => g.select(page, target, option), {tier: 'ui'});
export const check = When('user checks {element}', (page: Page, target: ElementRef) => g.setChecked(page, target, true), {tier: 'ui'});
export const uncheck = When('user unchecks {element}', (page: Page, target: ElementRef) => g.setChecked(page, target, false), {tier: 'ui'});
export const toggle = When('user toggles {element}', (page: Page, target: ElementRef) => g.toggle(page, target), {tier: 'ui'});
export const switchOn = When('user switches on {element}', (page: Page, target: ElementRef) => g.setSwitched(page, target, true),
  {tier: 'ui', description: 'the switch that governs it — its own, or the one a parameter form puts beside it'});
export const switchOff = When('user switches off {element}', (page: Page, target: ElementRef) => g.setSwitched(page, target, false), {tier: 'ui'});
export const close = When('user closes {element}', (page: Page, target: ElementRef) => g.close(page, target), {tier: 'ui'});
export const expand = When('user expands {element}', (page: Page, target: ElementRef) => g.setExpanded(page, target, true),
  {tier: 'ui', description: 'tree nodes, accordion panes, dropdowns — anything with aria-expanded'});
export const collapse = When('user collapses {element}', (page: Page, target: ElementRef) => g.setExpanded(page, target, false), {tier: 'ui'});
export const dragSliderTo = When('user drags the slider of {element} to {float}',
  (page: Page, target: ElementRef, value: number) => g.dragSlider(page, target, value),
  {tier: 'ui', description: 'a real pointer drag along the track, to where the value lives on it'});
export const dragTo = When('user drags {element} to {element}', (page: Page, source: ElementRef, target: ElementRef) => g.drag(page, source, target), {tier: 'ui'});
export const dragBy = When('user drags {element} by {int} and {int} pixels', async (page: Page, target: ElementRef, dx: number, dy: number) => {
  const box = await (await locate(page, target)).filter({visible: true}).first().boundingBox();
  if (!box)
    throw new Error(`${target.phrase} has no box to drag`);
  await dragFrom(page, centerOf(box), {dx, dy});
}, {tier: 'ui', description: 'a pointer drag of the element right and down by those amounts (negative: left and up) — a resize corner, a splitter'});
export const typeAtCaret = When('user types {string} at the caret', async (page: Page, text: string) => {
  await page.keyboard.type(text);
}, {tier: 'ui', description: 'keys into whatever holds the focus, where its caret is, without selecting what it holds first'});
export const hoverText = When('user hovers over the text {string} in {element}', async (page: Page, text: string, target: ElementRef) => {
  const loc = (await locate(page, target)).filter({visible: true}).first();
  let box: {x: number; y: number; width: number; height: number} | null = null;
  await expect.poll(async () => (box = await loc.evaluate((root, t) => {
    const walker = document.createTreeWalker(root, NodeFilter.SHOW_TEXT);
    for (let n = walker.nextNode(); n; n = walker.nextNode()) {
      const i = n.textContent!.indexOf(t);
      if (i < 0)
        continue;
      const range = document.createRange();
      range.setStart(n, i);
      range.setEnd(n, i + t.length);
      const r = range.getBoundingClientRect();
      return {x: r.x, y: r.y, width: r.width, height: r.height};
    }
    return null;
  }, text)) !== null, {timeout: pollMs(5000), message: `"${text}" in ${target.phrase}`}).toBe(true);
  const b = box!;
  // the pointer arrives from a step away, so the element sees a move into the text
  await page.mouse.move(b.x + b.width / 2 - 3, b.y + b.height / 2 + 3);
  await page.mouse.move(b.x + b.width / 2, b.y + b.height / 2, {steps: 2});
}, {tier: 'ui', description: 'the pointer over the middle of the first place the element shows that text'});
export const scrollToMiddle = When('user scrolls {element} to the middle of its list', async (page: Page, target: ElementRef) => {
  const loc = (await locate(page, target)).first();
  // the wheel over the list, not scrollIntoView: that also moves overflow-hidden ancestors, and the page with them
  const aim = await loc.evaluate((e) => {
    let list = e.parentElement;
    while (list && !(/auto|scroll/.test(getComputedStyle(list).overflowY) && list.scrollHeight > list.clientHeight))
      list = list.parentElement;
    if (!list)
      return null;
    const r = e.getBoundingClientRect();
    const l = list.getBoundingClientRect();
    return {x: l.x + l.width / 2, y: l.y + l.height / 2, dy: r.y + r.height / 2 - (l.y + l.height / 2)};
  });
  if (aim && Math.abs(aim.dy) > 1) {
    await page.mouse.move(aim.x, aim.y);
    await page.mouse.wheel(0, aim.dy);
  }
  await expect.poll(async () => {
    const box = await loc.boundingBox();
    const size = page.viewportSize();
    return !!box && !!size && box.y > 100 && box.y + box.height < size.height - 100;
  }, {message: `${target.phrase} away from the edges of the window`}).toBe(true);
}, {tier: 'ui', description: 'the mouse wheel over the list until the element sits mid-window, clear of the status bar a node on the last line hides under'});

/* An element at the start of a list never reaches mid-window; this one only brings it whole into the panel it
   scrolls in, up or down. */
export const scrollIntoView = When('user scrolls {element} into view', async (page: Page, target: ElementRef) => {
  const loc = (await locate(page, target)).first();
  const aim = await loc.evaluate((e) => {
    let list = e.parentElement;
    while (list && !(/auto|scroll/.test(getComputedStyle(list).overflowY) && list.scrollHeight > list.clientHeight))
      list = list.parentElement;
    if (!list)
      return null;
    const r = e.getBoundingClientRect();
    const l = list.getBoundingClientRect();
    const MARGIN = 24;
    const dy = r.top < l.top + MARGIN ? r.top - l.top - MARGIN : r.bottom > l.bottom - MARGIN ? r.bottom - l.bottom + MARGIN : 0;
    return {x: l.x + l.width / 2, y: l.y + l.height / 2, dy, top: l.top, bottom: l.bottom};
  });
  if (aim && Math.abs(aim.dy) > 1) {
    await page.mouse.move(aim.x, aim.y, {steps: 6});
    await page.mouse.wheel(0, aim.dy);
  }
  await expect.poll(async () => {
    const box = await loc.boundingBox();
    return !!box && (!aim || (box.y >= aim.top && box.y + box.height <= aim.bottom));
  }, {message: `${target.phrase} within its scrolled panel`}).toBe(true);
}, {tier: 'ui', description: 'the mouse wheel over the panel the element scrolls in until the whole of it shows, up or down'});

/** `| element | value |` rows: selects choose an option, checkboxes take yes/no, everything else is typed. */
export const fillIn = When('user fills in:', async (page: Page, table: string[][]) => {
  for (const [phrase, value] of table) {
    const target = el(phrase);
    const editor = await g.editorOf(page, target);
    const shape = await editor.evaluate((e) => {
      const role = e.getAttribute('role') ?? e.querySelector('[role="switch"], [role="checkbox"], [role="radio"]')?.getAttribute('role') ??
        (e.querySelector(':scope [role="group"] > button[aria-pressed]') !== null ? 'switch' : null);
      return `${e.tagName}:${(e as HTMLInputElement).type ?? ''}:${role ?? ''}`;
    }).catch(() => '');
    if (shape.startsWith('SELECT:'))
      await g.select(page, target, value);
    else if (/^INPUT:(checkbox|radio):|:(switch|checkbox|radio)$/.test(shape))
      await g.setChecked(page, target, /^(yes|true|on|checked|1)$/i.test(value));
    else
      await g.typeInto(page, target, value, true);
  }
}, {tier: 'ui'});

export const shouldBe = Then('{element} should be/become {state}', (page: Page, target: ElementRef, state: State) => expectState(page, target, state));
export const shouldNotBe = Then('{element} should not be/become {state}', (page: Page, target: ElementRef, state: State) => expectState(page, target, state, true));
export const shouldBecomeVisibleWithin = Then('{element} should become visible within {int} seconds',
  async (page: Page, target: ElementRef, seconds: number) => expectVisible(await locate(page, target), true, pollMs(seconds * 1000)),
  {description: 'for what a computation produces well past the usual budget (a search\'s hits): the budget is the scenario\'s claim about how long it may take'});
export const waitSeconds = When('user waits {int} second(s)', (page: Page, seconds: number) => page.waitForTimeout(seconds * 1000),
  {tier: 'ui', description: 'a plain pause, only where the platform gives nothing to wait on (a Properties pane of the previous object landing after a click on a new one); everything else waits for its outcome'});
export const videoSays = When('the video says {string}', (page: Page, text: string) => guide.say(page, text),
  {tier: 'api', description: 'a line of text a filmed guide shows as its caption and a demo over the page, for as long as it takes to read; nothing in a test run'});
export const videoSaysAt = When('the video says {string} at the {word}', (page: Page, text: string, where: string) => {
  if (where !== 'top' && where !== 'bottom')
    throw new Error(`a note goes at the top or at the bottom of the page, not at the "${where}"`);
  guide.say(page, text, where);
}, {tier: 'api', description: 'the same line pinned to the top or the bottom of a demo\'s page, where the renderer would place it clear of what the steps around it point at'});
export const videoShowsActor = Given('the video shows {string} as the acting user', (page: Page, name: string) => guide.persona(page, name),
  {tier: 'api', description: 'from here on a filmed guide or demo keeps the name in a badge ("User 1 · requester") and the frame in the name\'s colour, until another one takes over — for a scenario several accounts play; an empty name takes both away; nothing in a test run'});
export const videoShowsActorAct = Given('the video shows {string} as the acting user, in the act {string}', (page: Page, name: string, act: string) =>
  guide.persona(page, name, act),
{tier: 'api', description: 'the same, and the video opens what follows with a card in that colour: the act ("User 1 asks for access"), the name and the account signed in; nothing in a test run'});
export const videoStartsHere = Given('the video starts here', (page: Page) => guide.startHere(page),
  {tier: 'api', description: 'a filmed guide leaves out every step before this one (the fixtures of a Background, a page arranged for the first gesture); nothing in a test run'});
export const shouldContainText = Then('{element} should contain (the )text {string}', (page: Page, target: ElementRef, text: string) => expectText(page, target, text));
export const shouldNotContainText = Then('{element} should not contain (the )text {string}', (page: Page, target: ElementRef, text: string) => expectText(page, target, text, {negate: true}));
export const shouldHaveText = Then('{element} should have (the )text {string}', (page: Page, target: ElementRef, text: string) => expectText(page, target, text, {exact: true}));
export const shouldHaveValue = Then('{element} should have (the )value {string}', (page: Page, target: ElementRef, value: string) => expectValue(page, target, value));
export const shouldNotHaveValue = Then('{element} should not have (the )value {string}', (page: Page, target: ElementRef, value: string) => expectValue(page, target, value, true));
export const shouldBeSwitchedOn = Then('{element} should be switched on', (page: Page, target: ElementRef) => expectSwitched(page, target, true));
export const shouldBeSwitchedOff = Then('{element} should be switched off', (page: Page, target: ElementRef) => expectSwitched(page, target, false));
export const shouldHaveValueBetween = Then('{element} should have a value between {float} and {float}',
  (page: Page, target: ElementRef, lo: number, hi: number) => expectValueBetween(page, target, lo, hi),
  {description: 'a number a slider or a stepper arrives at, which no exact value would describe'});
export const visibleCount = Then('there should be {int} visible {element}', async (page: Page, count: number, target: ElementRef) =>
  expect((await locate(page, target)).filter({visible: true}), `visible ${target.phrase}`).toHaveCount(count),
{description: 'how many of the elements the phrase names are shown — one of a kind, never a duplicate'});

/** Visible counts remembered by phrase, for a claim against before (a search narrows a list whose
 * size depends on the stand: what matters is that it shrank). */
const rememberedVisible = new WeakMap<Page, Map<string, number>>();
const visibleNow = async (page: Page, target: ElementRef): Promise<number> => (await locate(page, target)).filter({visible: true}).count();
async function expectVisibleAgainstRemembered(page: Page, target: ElementRef, fewer: boolean): Promise<void> {
  const remembered = rememberedVisible.get(page)?.get(target.phrase);
  if (remembered === undefined)
    throw new Error(`no count of visible ${target.phrase} remembered: "user remembers the number of visible ${target.phrase}" first`);
  await expect.poll(async () => {
    const count = await visibleNow(page, target);
    return `${(fewer ? count < remembered : count > remembered) ? '' : 'not '}${fewer ? 'fewer' : 'more'} (${count} vs ${remembered})`;
  }, {message: `visible ${target.phrase} against the remembered count`}).toMatch(/^(fewer|more) \(/);
}
export const placeholderStarts = Then('the placeholder of {element} should start with {string}', async (page: Page, target: ElementRef, text: string) => {
  await expect((await locate(page, target)).first(), `the placeholder of ${target.phrase}`)
    .toHaveAttribute('placeholder', new RegExp(`^${escapeRegExp(text)}`));
});
export const containsOneOf = Then('{element} should contain one of the texts {string}', async (page: Page, target: ElementRef, list: string) => {
  const texts = list.split('|').map((t) => t.trim()).filter(Boolean);
  const loc = (await locate(page, target)).first();
  await expect.poll(async () => {
    const shown = await loc.innerText().catch(() => '');
    return texts.some((t) => shown.includes(t)) ? 'one of them' : `none of them in: ${shown.slice(0, 120)}`;
  }, {message: `one of ${texts.join(' | ')} in ${target.phrase}`}).toBe('one of them');
}, {description: 'the texts separated by |: what an element shows in one of its known states'});
/** A Dart tab control: the header marked selected, and the page it names shown — not the one before. */
export const tabShowing = Then('the {string} tab of {element} should be showing', async (page: Page, tab: string, target: ElementRef) => {
  const root = (await locate(page, target)).first();
  await expect(root.locator(`.d4-tab-header[name="${cssString(tab)}"]`), `the ${tab} tab header of ${target.phrase}`)
    .toHaveClass(/(^|\s)selected(\s|$)/);
  await expect(root.locator(`[data-source="tab-content-${cssString(tab)}"]`).first(), `the ${tab} page of ${target.phrase}`).toBeVisible();
}, {description: 'the tab header marked selected and the page it names shown; what the page lists is a claim of its own'});

/* The size of an element before a gesture that should change it, kept under its phrase so several
   elements can be remembered at once. */
const rememberedBoxes = new WeakMap<Page, Map<string, {width: number; height: number}>>();

export const rememberSize = When('user remembers the size of {element}', async (page: Page, target: ElementRef) => {
  const box = await (await locate(page, target)).filter({visible: true}).first().boundingBox();
  if (!box)
    throw new Error(`${target.phrase} has no box`);
  if (!rememberedBoxes.has(page)) {
    rememberedBoxes.set(page, new Map());
    atFeatureEnd(page, async () => { rememberedBoxes.delete(page); });
  }
  rememberedBoxes.get(page)!.set(target.phrase, {width: box.width, height: box.height});
}, {tier: 'api', description: 'kept under the phrase, so several elements can be remembered at once'});

/* An input's value before a change that should move it or leave it, kept under its phrase. */
const rememberedValues = new WeakMap<Page, Map<string, string>>();

export const rememberValue = When('user remembers the value of {element}', async (page: Page, target: ElementRef) => {
  let value: string | undefined;
  await expect.poll(async () => (value = await readValue(page, target)) !== undefined, {message: `the value of ${target.phrase}`}).toBe(true);
  if (!rememberedValues.has(page)) {
    rememberedValues.set(page, new Map());
    atFeatureEnd(page, async () => { rememberedValues.delete(page); });
  }
  rememberedValues.get(page)!.set(target.phrase, value!);
}, {tier: 'api', description: 'kept under the phrase until the feature ends, so a reload or a reopened view can be compared with it'});

function rememberedValue(page: Page, target: ElementRef): string {
  const kept = rememberedValues.get(page)?.get(target.phrase);
  if (kept === undefined)
    throw new Error(`no value of ${target.phrase} was remembered — "user remembers the value of ${target.phrase}" comes first`);
  return kept;
}

export const hasRememberedValue = Then('{element} should have the remembered value', (page: Page, target: ElementRef) =>
  expectValue(page, target, rememberedValue(page, target)));
export const lacksRememberedValue = Then('{element} should not have the remembered value', (page: Page, target: ElementRef) =>
  expectValue(page, target, rememberedValue(page, target), true));

function rememberedBox(page: Page, target: ElementRef): {width: number; height: number} {
  const kept = rememberedBoxes.get(page)?.get(target.phrase);
  if (!kept)
    throw new Error(`no size of ${target.phrase} was remembered — "user remembers the size of ${target.phrase}" comes first`);
  return kept;
}

export const sizeAgainstRemembered = Then('{element} should be {word} than remembered', async (page: Page, target: ElementRef, how: string) => {
  const kept = rememberedBox(page, target);
  const checks: Record<string, (w: number, h: number) => boolean> = {
    larger: (w, h) => w > kept.width + 20 && h > kept.height + 20,
    smaller: (w, h) => w < kept.width - 20 && h < kept.height - 20,
    wider: (w) => w > kept.width + 20,
    taller: (_w, h) => h > kept.height + 20,
    narrower: (w) => w < kept.width - 20,
  };
  if (!checks[how])
    throw new Error(`"${how}": larger, smaller, wider, taller or narrower`);
  let now = {width: 0, height: 0};
  await expect.poll(async () => {
    const box = await (await locate(page, target)).filter({visible: true}).first().boundingBox();
    now = box ?? now;
    return checks[how](now.width, now.height);
  }, {message: `${target.phrase} ${how} than remembered`}).toBe(true).catch(() => {
    throw new Error(`${target.phrase} is ${Math.round(now.width)}×${Math.round(now.height)}, it was ${Math.round(kept.width)}×${Math.round(kept.height)}`);
  });
}, {description: 'larger/smaller: both width and height by more than 20 px; wider/narrower/taller: that one dimension'});

export const keepsWidth = Then('{element} should keep its remembered width', async (page: Page, target: ElementRef) => {
  const kept = rememberedBox(page, target);
  const box = await (await locate(page, target)).filter({visible: true}).first().boundingBox();
  expect(Math.round(box?.width ?? -1), `the width of ${target.phrase} (it was ${Math.round(kept.width)})`).toBe(Math.round(kept.width));
}, {description: 'to the pixel, read once after the change that could have moved it'});

export const rememberVisibleCount = When('user remembers the number of visible {element}', async (page: Page, target: ElementRef) => {
  const counts = rememberedVisible.get(page) ?? new Map<string, number>();
  rememberedVisible.set(page, counts);
  counts.set(target.phrase, await visibleNow(page, target));
}, {description: 'how many are shown now, read once, for "fewer/more visible … than remembered" with the same phrase'});
export const visibleFewerThanRemembered = Then('there should be fewer visible {element} than remembered', (page: Page, target: ElementRef) =>
  expectVisibleAgainstRemembered(page, target, true), {description: 'strictly fewer than the remembered count — a list a search narrowed'});
export const visibleMoreThanRemembered = Then('there should be more visible {element} than remembered', (page: Page, target: ElementRef) =>
  expectVisibleAgainstRemembered(page, target, false), {description: 'strictly more than the remembered count — a list something added to'});
export const fillsParent = Then('{element} should fill its parent', async (page: Page, target: ElementRef) => {
  const loc = (await locate(page, target)).filter({visible: true}).first();
  await expect.poll(() => loc.evaluate((e) => {
    const own = e.getBoundingClientRect();
    const host = e.parentElement!;
    const style = getComputedStyle(host);
    const width = host.clientWidth - parseFloat(style.paddingLeft) - parseFloat(style.paddingRight);
    const height = host.clientHeight - parseFloat(style.paddingTop) - parseFloat(style.paddingBottom);
    return Math.abs(own.width - width) <= 1 && Math.abs(own.height - height) <= 1 ? 'fills' : `${Math.round(own.width)}×${Math.round(own.height)} in ${Math.round(width)}×${Math.round(height)}`;
  }), {message: `${target.phrase} against its parent`}).toBe('fills');
}, {description: 'as wide and as tall as the content box of the element it sits in, to a pixel'});
export const shouldOffer = Then('{element} should offer {string}', (page: Page, target: ElementRef, list: string) => expectOptions(page, target, list),
  {description: 'the choices of a dropdown, comma-separated, exactly and in this order; the blank option of a nullable dropdown is not a choice'});
export const shouldOfferChoice = Then('{element} should offer the choice {string}', (page: Page, target: ElementRef, option: string) =>
  expectOption(page, target, option, true), {description: 'one choice among the others a dropdown offers — an entry just saved'});
export const shouldNotOfferChoice = Then('{element} should not offer the choice {string}', (page: Page, target: ElementRef, option: string) =>
  expectOption(page, target, option, false), {description: 'one choice missing from a dropdown that offers others — a deleted entry gone from a list'});
export const shouldHaveItems = Then('{element} should have {int} item(s)', (page: Page, target: ElementRef, count: number) => expectCount(page, target, count));
export const shouldHaveRows = Then('{element} should have {int} row(s)', (page: Page, target: ElementRef, count: number) => expectCount(page, target, count));

/** `| element |` rows, every one checked for the state. */
export const followingShouldBe = Then('the following elements should be {state}:', async (page: Page, state: State, table: string[][]) => {
  for (const [phrase] of table)
    await expectState(page, el(phrase), state);
});

export const uploadThrough = When('user uploads {string} through {element}', (page: Page, file: string, target: ElementRef) => g.chooseFile(page, target, file),
  {tier: 'ui', description: 'clicks the element and answers the file chooser it opens with a file of the bdd project (a path under its root, "fixtures/lib.json")'});

export const clipboardContains = Then('the clipboard should contain (the )text {string}', async (page: Page, text: string) => {
  await expect.poll(() => g.readClipboard(page), {message: 'the clipboard text'}).toContain(text);
}, {description: 'what the page last copied (navigator.clipboard) — headless Chromium keeps a clipboard of its own'});

export const clipboardHas = Then('the clipboard should have (the )text {string}', async (page: Page, text: string) => {
  await expect.poll(() => g.readClipboard(page), {message: 'the clipboard text'}).toBe(text);
}, {description: 'exactly, whitespace included'});

const clipboardLines = async (page: Page): Promise<string[]> =>
  (await g.readClipboard(page)).split(/\r?\n/).filter((line) => line.length > 0);

export const clipboardLineCount = Then('the clipboard should hold {int} line(s)', async (page: Page, count: number) => {
  await expect.poll(async () => (await clipboardLines(page)).length, {message: 'the non-empty lines of the clipboard text'}).toBe(count);
}, {description: 'the non-empty lines of what the page last copied'});

export const clipboardLineValues = Then('line {int} of the clipboard should hold the tab-separated values {string}', async (page: Page, line: number, values: string) => {
  const want = values.split(/\s*,\s*/);
  await expect.poll(async () => ((await clipboardLines(page))[line - 1] ?? '').split('\t'),
    {message: `line ${line} of the clipboard, split at its tabs`}).toEqual(want);
}, {description: 'the values of one line of the clipboard (counted from 1, empty lines skipped), split at its tabs and compared with the comma-separated list, in order'});
export const pasteInto = When('user pastes {string} into {element}', async (page: Page, text: string, target: ElementRef) =>
  g.paste(page, await g.editorOf(page, target), text), {tier: 'ui', description: 'through the clipboard and the paste key over what the editor held; "\\n" is a line break'});

const rememberedClips = new WeakMap<Page, string[]>();

export const rememberClipboard = When('user remembers the clipboard text', async (page: Page) => {
  const text = await g.readClipboard(page);
  expect(text, 'the clipboard text to remember').not.toBe('');
  if (!rememberedClips.has(page))
    atFeatureEnd(page, async () => void rememberedClips.delete(page));
  rememberedClips.set(page, [...(rememberedClips.get(page) ?? []), text]);
}, {tier: 'api', description: 'kept with every text remembered before it in the feature'});

export const clipboardDiffers = Then('the clipboard text should differ from every remembered one', async (page: Page) => {
  const text = await g.readClipboard(page);
  const kept = rememberedClips.get(page) ?? [];
  expect(kept.length, 'texts remembered before').toBeGreaterThan(0);
  expect(kept.filter((k) => k === text).length, 'remembered texts equal to the clipboard').toBe(0);
});

export const clipboardImage = Then('the clipboard should hold a PNG image of at least {int} bytes', async (page: Page, bytes: number) => {
  await page.context().grantPermissions(['clipboard-read', 'clipboard-write']);
  await expect.poll(() => page.evaluate(async () => {
    for (const item of await navigator.clipboard.read())
      if (item.types.includes('image/png'))
        return (await item.getType('image/png')).size;
    return 0;
  }), {message: 'the size of the PNG image on the clipboard'}).toBeGreaterThanOrEqual(bytes);
});

/** The state a scenario needs, rather than a gesture: `setExpanded` reads where the element is
 * first, so a group that is already open stays open — "user expands" on it would close it. */
export const isExpanded = Given('{element} is expanded', (page: Page, target: ElementRef) => g.setExpanded(page, target, true), {tier: 'ui'});

export const finishedUpdating = Then('{element} should have finished updating', async (page: Page, target: ElementRef) => {
  const loc = (await locate(page, target)).filter({visible: true}).first();
  // ui.setUpdateIndicator shades the element it works in ("Updating..." with a loader) until the
  // work is done; a computation the click started (an MCS over a column) can take a while
  await expect.poll(() => loc.locator('.d4-update-shadow').count(),
    {timeout: pollMs(120000), message: `the update indicator ${target.phrase} shows`}).toBe(0);
}, {description: 'no "Updating..." shade over the element: what a click started in it has finished (up to two minutes)'});

// --- a file the page hands over, and handing it back ---------------------------------------------

/* The page saves a file (a form's "Save to file", an export, a cell action) through the browser's
   download. Every file the page downloads is kept in the temp directory, newest last: for the checks
   on its text and for the file chooser a later step answers with it. */
type Downloaded = {name: string; file: Promise<string>};
const downloads = new WeakMap<Page, Downloaded[]>();

/** The page's downloads; `fresh` starts the list afresh. The listener is attached once per page. */
function watched(page: Page, fresh: boolean): Downloaded[] {
  if (!downloads.has(page))
    page.on('download', (d) => {
      const file = join(tmpdir(), `bdd-${process.pid}-${Date.now()}-${d.suggestedFilename()}`);
      const saved = d.saveAs(file).then(() => file);
      // a download the page cancels rejects here, and only a step that reads that file reports it
      saved.catch(() => undefined);
      downloads.get(page)!.push({name: d.suggestedFilename(), file: saved});
    });
  if (fresh || !downloads.has(page))
    downloads.set(page, []);
  return downloads.get(page)!;
}

export const watchDownloads = Given('user watches downloads', async (page: Page) => {
  watched(page, true);
}, {tier: 'api', description: 'records the files the page downloads from then on, forgetting the ones before, so a file downloaded earlier cannot answer for one the scenario expects'});

export const downloadThrough = When('user downloads a file through {element}', async (page: Page, target: ElementRef) => {
  const before = watched(page, false).length;
  await g.click(page, target);
  await expect.poll(() => downloads.get(page)!.length, {timeout: 10000, message: `a download started by a click on ${target.phrase}`})
    .toBeGreaterThan(before);
}, {tier: 'ui', description: 'clicks the element and keeps the file the browser downloads, for "uploads the downloaded file"'});

async function lastDownloaded(page: Page): Promise<string> {
  const last = downloads.get(page)?.at(-1);
  if (!last)
    throw new Error('no file has been downloaded on this page');
  return last.file;
}

/** The browser numbers a file it has downloaded before ("smiles (2).sdf"), so the name a feature
 * gives matches those too. */
function named(name: string): (file: {name: string}) => boolean {
  const dot = name.lastIndexOf('.');
  const [stem, ext] = dot < 0 ? [name, ''] : [name.slice(0, dot), name.slice(dot)];
  const re = new RegExp(`^${stem.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}( \\(\\d+\\))?${ext.replace(/\./g, '\\.')}$`);
  return (file) => re.test(file.name);
}

async function textOf(page: Page, name: string): Promise<string> {
  let names = '';
  await expect.poll(() => {
    const list = downloads.get(page);
    if (!list)
      throw new Error('"user watches downloads" did not run in this scenario');
    names = list.map((d) => d.name).join(', ');
    return list.some(named(name));
  }, {message: `a download named "${name}"`}).toBe(true).catch(() => {
    throw new Error(`no download named "${name}"; downloaded: ${names || 'nothing'}`);
  });
  return readFileSync(await downloads.get(page)!.filter(named(name)).pop()!.file, 'utf8');
}

export const fileDownloaded = Then('a file {string} should have been downloaded', async (page: Page, name: string) => {
  await textOf(page, name);
});

export const downloadContains = Then('the downloaded file {string} should contain (the )text {string}', async (page: Page, name: string, text: string) => {
  expect(await textOf(page, name), `the text of "${name}"`).toContain(text);
});

const occurrences = async (page: Page, name: string, text: string): Promise<number> => (await textOf(page, name)).split(text).length - 1;

export const downloadCount = Then('the downloaded file {string} should contain {int} occurrences of {string}', async (page: Page, name: string, count: number, text: string) => {
  expect(await occurrences(page, name, text), `occurrences of "${text}" in "${name}"`).toBe(count);
}, {description: 'how many times the text appears in the file — a record terminator counts the records'});

export const downloadFewer = Then('the downloaded file {string} should contain fewer than {int} occurrences of {string}', async (page: Page, name: string, count: number, text: string) => {
  expect(await occurrences(page, name, text), `occurrences of "${text}" in "${name}"`).toBeLessThan(count);
});

export const downloadedContains = Then('the downloaded file should contain {string}', async (page: Page, text: string) => {
  const file = await lastDownloaded(page);
  expect(readFileSync(file, 'utf8'), `the downloaded file ${file}`).toContain(text);
}, {description: 'the file downloaded last'});

export const lastDownloadCount = Then('the downloaded file should contain {int} occurrences of {string}', async (page: Page, count: number, text: string) => {
  const file = await lastDownloaded(page);
  expect(readFileSync(file, 'utf8').split(text).length - 1, `occurrences of "${text}" in the downloaded file ${file}`).toBe(count);
}, {description: 'the file downloaded last — a record terminator counts the records'});

export const fileMatchingDownloaded = Then('a file matching {string} should have been downloaded', async (page: Page, pattern: string) => {
  await expect.poll(() => {
    const list = downloads.get(page);
    if (!list)
      throw new Error('"user watches downloads" did not run in this scenario');
    return list.map((d) => d.name);
  }, {message: `the files downloaded, one named like /${pattern}/`}).toContainEqual(expect.stringMatching(new RegExp(pattern)));
}, {description: 'a file whose name the page makes up (a date and a time in it), by a regular expression over the name'});

export const noFileDownloaded = Then('no file should have been downloaded', async (page: Page) => {
  const list = downloads.get(page);
  if (!list)
    throw new Error('"user watches downloads" did not run in this scenario');
  expect(list.map((d) => d.name), 'the files downloaded since "user watches downloads"').toEqual([]);
}, {description: 'read at once, so it follows the claim a refused action ends with (its warning), never the gesture itself'});

export const downloadedNotContains = Then('the downloaded file should not contain {string}', async (page: Page, text: string) => {
  const file = await lastDownloaded(page);
  expect(readFileSync(file, 'utf8'), `the downloaded file ${file}`).not.toContain(text);
}, {description: 'the file downloaded last'});

export const uploadDownloaded = When('user uploads the downloaded file through {element}', async (page: Page, target: ElementRef) =>
  g.chooseFile(page, target, await lastDownloaded(page)), {tier: 'ui', description: 'answers the file chooser the element opens with the file downloaded last'});

// --- code editors ---------------------------------------------------------------------------------

/* A CodeMirror document is not an input value: the text goes in at the caret, and it is read from
   the editor's own document — CM5 through the instance on its root, CM6 through the view the root
   carries — never from the rendered lines, which a long document virtualizes. */
async function codeOf(page: Page, target: ElementRef): Promise<string> {
  // a view keeps the editors of its other tabs in the page, hidden
  const loc = (await locate(page, target)).filter({visible: true}).first();
  return loc.evaluate((el: any) => {
    const root = el.classList?.contains('CodeMirror') || el.classList?.contains('cm-editor') ? el :
      el.querySelector('.CodeMirror, .cm-editor');
    if (root?.CodeMirror)
      return String(root.CodeMirror.getValue());
    // an element that names the content of a CM6 editor (`.cm-content`) carries the view itself
    const view = root?.cmView?.view ?? root?.querySelector?.('.cm-content')?.cmView?.view ?? el.cmView?.view;
    if (view)
      return String(view.state.doc.toString());
    // a CM6 editor also holds its screen-reader announcements ("Selection deleted"): read the lines only
    const lines = root?.querySelectorAll?.('.cm-content .cm-line');
    if (lines?.length)
      return [...lines].map((l: Element) => l.textContent ?? '').join('\n');
    return String(root?.textContent ?? el.textContent ?? '');
  });
}

export const replaceCode = When('user replaces the code of {element} with {string}', async (page: Page, target: ElementRef, text: string) => {
  const loc = (await locate(page, target)).filter({visible: true}).first();
  for (let attempt = 0; attempt < 2; attempt++) {
    await loc.click();
    await page.keyboard.press('ControlOrMeta+A');
    await page.keyboard.press('Delete');
    await page.keyboard.type(text);
    if ((await codeOf(page, target)).trim() === text.trim())
      return;
  }
  expect((await codeOf(page, target)).trim(), `the code of ${target.phrase} after it was replaced`).toBe(text.trim());
}, {tier: 'ui', description: 'select-all and type at the caret, the document read back (retyped once when an editor mounting late ate keys)'});

export const holdsCode = Then('{element} should hold the code {string}', async (page: Page, target: ElementRef, text: string) => {
  await expect.poll(async () => (await codeOf(page, target)).trim(), {message: `the code of ${target.phrase}`}).toBe(text.trim());
}, {description: 'the editor document, exactly (trimmed)'});

export const appendToEditor = When('user appends {string} to {element}', async (page: Page, text: string, target: ElementRef) => {
  const editor = (await locate(page, target)).filter({visible: true}).first();
  await editor.click();
  await page.keyboard.press('ControlOrMeta+End');
  await page.keyboard.press('Enter');
  await page.keyboard.type(text);
  await expect.poll(() => codeOf(page, target), {message: `the code of ${target.phrase} after the text was appended`}).toContain(text);
}, {tier: 'ui', description: 'a new last line typed into a code editor, so its dirty flag sees a real edit'});

const COMPLETION_INTERACTION_DELAY_MS = 75;

export const acceptCompletion = When('user accepts the highlighted completion with {key}', async (page: Page, key: string) => {
  const list = page.locator('.cm-tooltip-autocomplete').filter({visible: true});
  await expect(list, 'the autocomplete popup').toHaveCount(1);
  // CodeMirror's `interactionDelay` (@codemirror/autocomplete): keys pressed sooner do not go to the popup.
  await page.waitForTimeout(COMPLETION_INTERACTION_DELAY_MS);
  await g.press(page, key);
}, {tier: 'ui', description: 'the key pressed in the focused editor once the popup is shown and past its 75 ms interaction delay, as a person would; pressed once'});

/** A Dart text area (`ui.textInput` multiline) is a bare `<textarea class="ui-input-editor">` that
 * no input kind reaches, and its text is its value. */
export const textAreaHolds = Then('the text area of {element} should hold {string}', async (page: Page, target: ElementRef, text: string) => {
  const area = (await locate(page, target)).first().locator('textarea').first();
  await expect(area, `the text area of ${target.phrase}`).toHaveValue(text, {timeout: 15000});
}, {description: 'the value of the first <textarea> inside the element'});

export const textAreaContains = Then('the text area of {element} should contain {string}', async (page: Page, target: ElementRef, text: string) => {
  const area = (await locate(page, target)).first().locator('textarea').first();
  const literal = new RegExp(text.replace(/[.*+?^${}()|[\]\\]/g, '\\$&'));
  await expect(area, `the text area of ${target.phrase}`).toHaveValue(literal, {timeout: 15000});
}, {description: 'the value of the first <textarea> inside the element contains the text'});

// --- the browser's own dialogs --------------------------------------------------------------------

const alerts = new WeakMap<Page, string[]>();

export const recordAlerts = Given('browser alerts are recorded', async (page: Page) => {
  if (alerts.has(page))
    return;
  const list: string[] = [];
  alerts.set(page, list);
  page.on('dialog', (dialog) => {
    if (dialog.type() !== 'beforeunload')
      list.push(dialog.message());
  });
}, {tier: 'api', description: 'every native alert the page raises from now on is recorded; the harness dismisses it'});

export const alertShown = Then('the browser should have shown the alert {string}', async (page: Page, text: string) => {
  await expect.poll(() => alerts.get(page) ?? [], {message: 'the native alerts the page raised'}).toContain(text);
});

export const computedStyleContains = Then('the {string} style of {element} should contain {string}', async (page: Page, property: string, target: ElementRef, text: string) => {
  const loc = (await locate(page, target)).filter({visible: true}).first();
  await expect.poll(() => loc.evaluate((e, p) => getComputedStyle(e).getPropertyValue(p), property),
    {message: `the "${property}" style of ${target.phrase}`}).toContain(text);
}, {description: 'the computed CSS value the browser rendered the element with (font-family, font-size, …), by substring'});
