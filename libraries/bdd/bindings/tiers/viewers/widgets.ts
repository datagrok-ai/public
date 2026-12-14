import {Locator, Page} from '@playwright/test';
import {expect, pollMs} from '../../../src/runtime/patience.js';
import {Then, When} from '../../../src/registry.js';
import type {ElementRef} from '../../../src/runtime/args.js';
import {el} from '../../../src/runtime/args.js';
import {atFeatureEnd} from '../../../src/runtime/harness.js';
import {cssString, exactText, locate} from '../../../src/runtime/locate.js';
import * as g from '../../../src/runtime/gestures.js';
import * as guide from '../../../src/runtime/guide.js';
import * as v from '../../../src/runtime/viewers.js';
import {openContextMenuAt} from '../../../src/runtime/viewer-menus.js';

const settle = v.settle;

// --- readings that are lists ----------------------------------------------------------------------

/* A reading whose value is a comma-separated list: the tile viewer's `fields` and `lane names`, the
   pc plot's `axes`, the trellis plot's `x columns`. */
async function expectReadingContains(page: Page, target: ElementRef, name: string, item: string, negate: boolean): Promise<void> {
  if (item.includes(','))
    throw new Error(`"${item}" holds a comma, so it is never one member of the "${name}" list and a negative claim on it cannot fail; name one member`);
  let last = '';
  const poll = expect.poll(async () => {
    const r = await v.readingOf(page, target, name);
    last = String(r);
    return r instanceof v.MissingReading ? negate : last.split(/\s*,\s*/).includes(item);
  }, {timeout: pollMs(5000), message: `"${name}" of ${target.phrase} is "${last}"`});
  await (negate ? poll.not : poll).toBe(true);
}

export const readingContains = Then('the {string} reading of {widget} should contain {string}',
  (page: Page, name: string, target: ElementRef, item: string) => expectReadingContains(page, target, name, item, false),
{description: 'a reading the viewer reports as a comma-separated list holds that member'});

export const readingNotContains = Then('the {string} reading of {widget} should not contain {string}',
  (page: Page, name: string, target: ElementRef, item: string) => expectReadingContains(page, target, name, item, true),
{description: 'the negative; a feature pairs it with a positive one that proves the member was there to lose'});

// --- the viewer's own context menu ------------------------------------------------------------------

/** The region the widget declares as its context-menu target (`getWidgetStatus().shortcuts`
 * `ContextMenu` → a hit-area name), or nothing when it declares none and the centre will do. A
 * viewer whose middle is covered by something with a menu of its own — the tile viewer's cards,
 * the trellis plot's inner viewers, the pivot's grid — declares the strip where its own menu is. */
async function menuArea(page: Page, target: ElementRef): Promise<string | undefined> {
  await v.installViewerRuntime(page);
  const loc = await v.viewerLocator(page, target);
  const name: string | null = await loc.evaluate((e) =>
    (window as any).__bdd.viewerOf(e).getWidgetStatus()?.shortcuts?.['ContextMenu'] ?? null);
  return name ?? undefined;
}

export const openViewerMenu = When('user opens the viewer menu of {widget}', async (page: Page, target: ElementRef) => {
  await v.openContextMenuOf(page, target, await menuArea(page, target));
}, {tier: 'ui', description: 'right-clicks the region the widget declares as its ContextMenu shortcut, its centre otherwise'});

export const pickFromViewerMenu = When('user picks {string} from the viewer menu of {widget}', async (page: Page, path: string, target: ElementRef) => {
  await v.snapshot(page, target);
  await v.openContextMenuOf(page, target, await menuArea(page, target));
  await v.pickMenuPath(page, path);
}, {tier: 'ui', description: 'the same, then the path picked; the baseline is taken first so a repaint check can follow'});

// --- where the description sits -----------------------------------------------------------------

type DescriptionSide = 'above' | 'below' | 'left of' | 'right of';

async function expectDescriptionPlace(page: Page, target: ElementRef, side: DescriptionSide): Promise<void> {
  const loc = await v.viewerLocator(page, target);
  const view = await v.hitArea(page, target, 'view');
  const box = await loc.locator('.d4-viewer-description').filter({visible: true}).first().boundingBox();
  if (box === null)
    throw new Error(`${target.phrase} shows no description`);
  const vertical = side === 'above' || side === 'below';
  const [start, size, viewStart, viewSize] = vertical ? [box.y, box.height, view.y, view.height] : [box.x, box.width, view.x, view.width];
  const before = side === 'above' || side === 'left of';
  const ok = before ? start + size <= viewStart + 1 : start + 1 >= viewStart + viewSize;
  expect(ok, `the description of ${target.phrase} is not ${side} its content: the description spans ` +
    `${Math.round(start)}..${Math.round(start + size)} and the content ${Math.round(viewStart)}..${Math.round(viewStart + viewSize)}`).toBe(true);
}

export const descriptionAbove = Then('the description of {widget} should be above its content',
  (page: Page, target: ElementRef) => expectDescriptionPlace(page, target, 'above'),
{description: 'Description Position Top: the description box ends where the "view" area begins'});

export const descriptionBelow = Then('the description of {widget} should be below its content',
  (page: Page, target: ElementRef) => expectDescriptionPlace(page, target, 'below'),
{description: 'Description Position Bottom: the description box starts where the "view" area ends'});

export const descriptionLeft = Then('the description of {widget} should be left of its content',
  (page: Page, target: ElementRef) => expectDescriptionPlace(page, target, 'left of'),
{description: 'Description Position Left: the description box ends where the "view" area begins'});

export const descriptionRight = Then('the description of {widget} should be right of its content',
  (page: Page, target: ElementRef) => expectDescriptionPlace(page, target, 'right of'),
{description: 'Description Position Right: the description box starts where the "view" area ends'});

// --- plot space nothing covers --------------------------------------------------------------------

/** A point inside the `view` area that no other hit area is near: of a coarse grid over the view,
 * the one farthest from every drawn thing. A viewer that knows better says so by reporting an
 * `empty space` area, and then that is used instead. The baseline is taken so a repaint check can
 * follow the click. */
async function emptySpace(page: Page, target: ElementRef): Promise<{x: number; y: number}> {
  const areas = await v.hitAreas(page, target);
  await v.snapshot(page, target);
  if (areas['empty space'] !== undefined)
    return v.centerOf(areas['empty space']);
  const view = areas['view'];
  if (view === undefined)
    throw new Error(`${target.phrase} reports no "view" area to look for empty space in; it has: ${Object.keys(areas).join(', ')}`);
  const drawn = Object.keys(areas).filter((k) => k !== 'view' && k !== 'plot').map((k) => areas[k]);
  const distance = (x: number, y: number, b: v.Box): number =>
    Math.hypot(Math.max(b.x - x, 0, x - b.x - b.width), Math.max(b.y - y, 0, y - b.y - b.height));
  let best: {x: number; y: number; d: number} | undefined;
  for (let i = 1; i < 10; i++)
    for (let j = 1; j < 10; j++) {
      const x = view.x + view.width * i / 10;
      const y = view.y + view.height * j / 10;
      const d = drawn.length === 0 ? Infinity : Math.min(...drawn.map((b) => distance(x, y, b)));
      if (!best || d > best.d)
        best = {x, y, d};
    }
  if (!best || best.d < 3)
    throw new Error(`${target.phrase} has no empty plot space: what it draws covers the view`);
  return best;
}

export const clickEmptySpace = When('user clicks on empty plot space of {widget}', async (page: Page, target: ElementRef) => {
  const p = await emptySpace(page, target);
  await page.mouse.click(p.x, p.y);
}, {tier: 'ui', description: 'plot space with nothing under it — a click there clears the selection or releases the filter'});

export const doubleClickEmptySpace = When('user double-clicks on empty plot space of {widget}', async (page: Page, target: ElementRef) => {
  const p = await emptySpace(page, target);
  await page.mouse.dblclick(p.x, p.y);
}, {tier: 'ui', description: 'resets the view'});

export const hoverEmptySpace = When('user hovers over empty plot space of {widget}', async (page: Page, target: ElementRef) => {
  const p = await emptySpace(page, target);
  await page.mouse.move(p.x - 3, p.y - 3);
  await page.mouse.move(p.x, p.y);
}, {tier: 'ui', description: 'the pointer on the plot with nothing under it — what a viewer\'s mouse-over group falls back to when no category is hovered'});

// --- range sliders --------------------------------------------------------------------------------

/** One handle of one range slider, dragged by a pixel count. The sliders are revealed on
 * `mouseenter`, so the pointer goes over the viewer first and the handle is then located either by
 * the hit area the viewer reports for it (`range max handle "AGE"`) or, for a viewer that reports
 * none, by the slider's own name in the DOM (`svg[name="x-slider"]`). A positive count moves the
 * handle right on a horizontal slider and down on a vertical one. */
export const dragRangeHandle = When('user drags the {word} handle of the {string} range slider of {widget} by {int} pixels',
  async (page: Page, handle: string, slider: string, target: ElementRef, px: number) => {
    if (handle !== 'min' && handle !== 'max')
      throw new Error(`a range slider has a min and a max handle, not a "${handle}" one`);
    // a viewer added or closed next to this one is still being laid out: the pointer would go to
    // where the plot was, and the sliders it reveals on enter would never appear
    await settle(page, target);
    await page.mouse.move(0, 0);
    const centre = v.centerOf(await v.hitArea(page, target, 'view'));
    await page.mouse.move(centre.x, centre.y);
    const name = `range ${handle} handle "${slider}"`;
    let box: {x: number; y: number; width: number; height: number} | null = null;
    let horizontal = slider === 'x';
    // the slider lays itself out a frame after the pointer reveals it, so whether the viewer
    // reports the handle is polled for and not read once — a single read that came too early sent
    // this down the DOM fallback, which then failed on a viewer that does report it
    let areas = await v.hitAreas(page, target);
    if (areas[name] === undefined) {
      await expect.poll(async () => (areas = await v.hitAreas(page, target))[name] !== undefined,
        {timeout: pollMs(2000)}).toBe(true).catch(() => undefined);
    }
    if (areas[name] !== undefined)
      box = await v.hitArea(page, target, name, true);
    else {
      // one axis per plot names its strip "x axis", one axis per column names it `axis "AGE"`
      const stripName = Object.keys(areas).find((k) => k === `${slider} axis` || k === `axis "${slider}"`);
      if (stripName === undefined)
        throw new Error(`${target.phrase} has no "${name}" area and no axis strip for "${slider}"; it has: ${Object.keys(areas).join(', ') || 'none'}`);
      const strip = await v.hitArea(page, target, stripName, true);
      horizontal = strip.width >= strip.height;
      const s = v.centerOf(strip);
      await page.mouse.move(s.x - 3, s.y);
      await page.mouse.move(s.x, s.y);
      const loc = await v.viewerLocator(page, target);
      const svg = loc.locator(`svg[name="${slider}-slider"]`);
      await svg.waitFor({state: 'visible', timeout: 5000}).catch(() => {
        throw new Error(`${target.phrase} has neither a "${name}" area nor a "${slider}-slider"`);
      });
      box = await svg.locator(`[name="${handle}-handle"]`).boundingBox();
    }
    if (box === null)
      throw new Error(`${target.phrase}: the "${slider}" range slider shows no ${handle} handle`);
    const x = box.x + box.width / 2;
    const y = box.y + box.height / 2;
    await page.mouse.move(x, y);
    await page.mouse.down();
    await page.mouse.move(horizontal ? x + px / 2 : x, horizontal ? y : y + px / 2);
    await page.mouse.move(horizontal ? x + px : x, horizontal ? y : y + px);
    await page.mouse.up();
    await settle(page, target);
  }, {tier: 'ui', description: 'the slider is named "x"/"y" on a plot with axis sliders and by the column on a plot with one per axis'});

/** A slider handle dragged to the start or the end of its OWN track, both taken from the regions
 * the viewer reports (`<axis> scroll slider`, `<axis> scroll <min|max> handle`). The by-pixels step
 * above needs a count that depends on how wide the viewer happened to be laid out; this one does
 * not, which is what a "narrow the viewport as far as it goes" claim needs. */
export const dragHandleToEnd = When('user drags the {word} handle of the {string} scroll slider of {widget} to its {word}',
  async (page: Page, handle: string, axis: string, target: ElementRef, where: string) => {
    if (handle !== 'min' && handle !== 'max')
      throw new Error(`a slider has a min and a max handle, not a "${handle}" one`);
    if (where !== 'start' && where !== 'end')
      throw new Error(`a track has a start and an end, not a "${where}"`);
    const view = v.centerOf(await v.hitArea(page, target, 'view'));
    await page.mouse.move(view.x, view.y);
    const track = await v.hitArea(page, target, `${axis} scroll slider`, true);
    const from = v.centerOf(await v.hitArea(page, target, `${axis} scroll ${handle} handle`, true));
    const horizontal = track.width >= track.height;
    const end = where === 'end'
      ? (horizontal ? track.x + track.width : track.y + track.height)
      : (horizontal ? track.x : track.y);
    const to = horizontal ? {x: end, y: from.y} : {x: from.x, y: end};
    await page.mouse.move(from.x, from.y);
    await page.mouse.down();
    await page.mouse.move((from.x + to.x) / 2, (from.y + to.y) / 2);
    await page.mouse.move(to.x, to.y);
    await page.mouse.up();
    await settle(page, target, 3000);
  }, {tier: 'ui', description: 'no pixels-per-unit anywhere — the track and the handle are both reported regions'});

/** The value axis zoomed to its upper part: the top handle of the vertical slider dragged down by
 * two fifths of the track. */
export const zoomValueAxis = When('user zooms into the value axis of {widget}', async (page: Page, target: ElementRef) => {
  const axis = v.centerOf(await v.hitArea(page, target, 'y axis', true));
  await page.mouse.move(axis.x - 3, axis.y);
  await page.mouse.move(axis.x, axis.y);
  const loc = await v.viewerLocator(page, target);
  const slider = loc.locator('svg[type="range-slider"][name="y-slider"]');
  await slider.waitFor({state: 'visible'});
  const track = await slider.boundingBox();
  // the handle on top is the max handle, or the min handle on an inverted axis
  const handles = [await slider.locator('[name="max-handle"]').boundingBox(), await slider.locator('[name="min-handle"]').boundingBox()];
  const top = handles.filter((h) => h !== null).sort((a, b) => a!.y - b!.y)[0];
  if (!track || !top)
    throw new Error(`${target.phrase}: no value-axis range slider`);
  const x = top.x + top.width / 2;
  const y = top.y + top.height / 2;
  await page.mouse.move(x, y);
  await page.mouse.down();
  await page.mouse.move(x, y + track.height * 0.4, {steps: 4});
  await page.mouse.up();
}, {tier: 'ui', description: 'the "y axis" area must be reported; pair it with "should show a narrower value range than before"'});

// --- the selectors drawn on the viewer -------------------------------------------------------------

/** An on-viewer column selector (`div-column-combobox-<property>`), opened: a mouse-down on its
 * caption opens the column grid. The name is the property the selector binds, lowercased — `x`,
 * `y`, `color`, `size`, `category`, `value`. The selectors are hover-revealed, so the pointer goes
 * over the viewer first and stays there: leaving the viewer takes the popup with them. */
async function openColumnSelector(page: Page, target: ElementRef, which: string): Promise<Locator> {
  const loc = await v.viewerLocator(page, target);
  const centre = v.centerOf(await v.hitArea(page, target, 'view'));
  await page.mouse.move(centre.x, centre.y);
  // the selector is named by its property without spaces: "Category 1" is category1
  const selector = loc.locator(`[name="div-column-combobox-${which.toLowerCase().replace(/\s+/g, '')}"]`);
  await selector.waitFor({state: 'visible', timeout: 5000});
  // the guide lights the selector, not the whole viewer the phrase named — on a picture taken once the hover revealed
  // it: the pointer goes over the viewer first, the selectors come up, then the pointer goes to the one it presses
  if (guide.filming(page)) {
    await guide.waypoint(page);
    await guide.hop(page, selector);
  }
  else
    await guide.located(page, selector);
  await g.openColumnSelector(page, selector, false);
  return selector;
}

export const pickInColumnSelector = When('user picks {string} in the {string} column selector of {widget}',
  async (page: Page, column: string, which: string, target: ElementRef) => {
    const selector = await openColumnSelector(page, target, which);
    const shown = await selector.locator('.d4-column-selector-column').first().textContent({timeout: 500})
      .catch(() => null);
    if (shown?.trim() === column)
      guide.filmWarning(page, `picks "${column}" in the "${which}" selector, which already shows it: a redundant action`);
    await g.pickInColumnGrid(page, column, `the "${which}" column selector of ${target.phrase}`, selector);
    await expect(selector.locator('.d4-column-selector-column')).toHaveText(column, {timeout: pollMs(5000)});
    await settle(page, target);
  }, {tier: 'ui', description: 'the column re-picked on the chart itself, the way a user re-picks it'});

/* The trellis plot's axis selectors all carry the same empty name (`div-column-combobox-`), so they
   are told apart by the hit area each one reports (`x selector 1`, `y selector 2`). */
export const pickInAreaSelector = When('user picks {string} in the column selector at the {string} area of {widget}',
  async (page: Page, column: string, area: string, target: ElementRef) => {
    const c = v.centerOf(await v.hitArea(page, target, area, true));
    const loc = await v.viewerLocator(page, target);
    const found = await loc.evaluate((root, p) => {
      for (const marked of Array.from(document.querySelectorAll('[data-bdd-selector]')))
        marked.removeAttribute('data-bdd-selector');
      for (const s of Array.from(root.querySelectorAll('.d4-column-selector')) as HTMLElement[]) {
        const r = s.getBoundingClientRect();
        if (p.x >= r.left && p.x <= r.right && p.y >= r.top && p.y <= r.bottom) {
          s.setAttribute('data-bdd-selector', '');
          return true;
        }
      }
      return false;
    }, c);
    if (!found)
      throw new Error(`${target.phrase}: no column selector lies under its "${area}" area`);
    const selector = loc.locator('[data-bdd-selector]');
    await guide.located(page, selector);
    const shown = await selector.locator('.d4-column-selector-column').first().textContent({timeout: 500})
      .catch(() => null);
    if (shown?.trim() === column)
      guide.filmWarning(page, `picks "${column}" at the "${area}" selector, which already shows it: a redundant action`);
    await g.openColumnSelector(page, selector, false);
    await g.pickInColumnGrid(page, column, `the column selector at the "${area}" area of ${target.phrase}`, selector);
    // the viewer rebuilds its selectors after a pick: read the one that now lies under the area
    await expect.poll(async () => {
      const at = v.centerOf(await v.hitArea(page, target, area, true));
      return loc.evaluate((root, p) => {
        const s = (Array.from(root.querySelectorAll('.d4-column-selector')) as HTMLElement[]).find((e) => {
          const r = e.getBoundingClientRect();
          return p.x >= r.left && p.x <= r.right && p.y >= r.top && p.y <= r.bottom;
        });
        return s?.querySelector('.d4-column-selector-column')?.textContent ?? 'no selector';
      }, at);
    }, {timeout: pollMs(5000), message: `the column selector at the "${area}" area of ${target.phrase}`}).toBe(column);
    await settle(page, target);
  }, {tier: 'ui', description: 'a column selector the viewer names only by its hit area'});

/** The same selector, typed into and committed, with no claim about the result: a selector that
 * offers only some columns leaves the column it had, and the feature reads it afterwards. */
export const typeInColumnSelector = When('user types {string} into the {string} column selector of {widget}',
  async (page: Page, column: string, which: string, target: ElementRef) => {
    const selector = await openColumnSelector(page, target, which);
    await g.typeInColumnGrid(page, column, `the "${which}" column selector of ${target.phrase}`, selector);
    await settle(page, target);
  }, {tier: 'ui', description: 'for the negative: the selector takes the name typed only when it offers that column'});

/** A line chart's split selectors sit in its top-left corner, revealed on hover: the ones that hold a
 * split, and the empty "add-split" one after them that takes the next. */
export const addLineChartSplit = When('user adds {string} to the splits of {widget}', async (page: Page, column: string, target: ElementRef) => {
  const root = await v.viewerLocator(page, target);
  await root.hover();
  const add = root.locator('[name="add-split"]').first();
  await expect(add, 'the empty split selector of the line chart').toBeVisible({timeout: pollMs(5000)});
  await v.snapshot(page, target);
  await g.openColumnSelector(page, add);
  await g.pickInColumnGrid(page, column, 'the split selector of the line chart');
  await settle(page, target);
}, {tier: 'ui', description: 'hovers the chart, opens its empty split selector and picks the column in the popup'});

/** The type selector of a viewer that hosts another viewer (a `ComboPopup` named "viewer
 * selector"): a click opens the list, and the pick goes through the host's `setViewerType`, which
 * is what announces the type change — writing the property does not. */
export const pickInnerViewer = When('user picks {string} in the viewer selector of {widget}',
  async (page: Page, type: string, target: ElementRef) => {
    const loc = await v.viewerLocator(page, target);
    const selector = loc.locator('[name="viewer selector"]').first();
    await selector.waitFor({state: 'visible', timeout: 5000});
    await v.snapshot(page, target);
    await selector.click();
    const popup = page.locator('.d4-combo-popup-expanded').last();
    await popup.waitFor({state: 'visible', timeout: 5000});
    const item = popup.locator('.d4-list-item').filter({hasText: exactText(type)}).first();
    if (await item.count() === 0)
      throw new Error(`no "${type}" in the viewer selector; it offers: ${(await popup.locator('.d4-list-item').allTextContents()).join(', ')}`);
    await item.click();
    await settle(page, target, 3000);
  }, {tier: 'ui', description: 'the control panel must be shown; the pick is the gesture that fires the type-changed event'});

/** A setting of the viewer inside every cell: `setOptions({innerViewerLook: {...}})`, the only
 * channel the cells read back — a mutation of the look object itself is not. The name is the
 * inner look's own field (`allowZoom`, `xColumnName`, `colorColumnName`). */
export const setInnerProperty = When('user sets {string} inner property of {widget} to {string}',
  async (page: Page, name: string, target: ElementRef, value: string) => {
    const loc = await v.viewerLocator(page, target);
    await v.snapshot(page, target);
    const coerced: unknown = /^(true|false)$/i.test(value) ? /^true$/i.test(value)
      : value !== '' && !Number.isNaN(Number(value)) ? Number(value) : value;
    await loc.evaluate((e, [n, val]) => {
      const viewer = (window as any).__bdd.viewerOf(e);
      const list = Array.isArray(viewer.getOptions(true)?.look?.innerViewerLook?.[n as string]) && typeof val === 'string';
      viewer.setOptions({innerViewerLook: {[n as string]: list ? (val === '' ? [] : (val as string).split(/\s*,\s*/)) : val}});
    }, [name, coerced] as [string, unknown]);
    await settle(page, target, 3000);
  }, {tier: 'api', description: 'by the field name the inner look serializes, not by a property caption; a list field takes "A, B, C"'});

export const innerPropertyShouldBe = Then('{string} inner property of {widget} should be {string}',
  async (page: Page, name: string, target: ElementRef, value: string) => {
    const loc = await v.viewerLocator(page, target);
    await expect.poll(() => loc.evaluate((e, n) => {
      const look = (window as any).__bdd.viewerOf(e).getOptions(true)?.look?.innerViewerLook;
      const x = look?.[n as string];
      return x === undefined || x === null ? '' : String(x);
    }, name), {timeout: pollMs(5000), message: `"${name}" of the inner viewer of ${target.phrase}`}).toBe(value);
  }, {description: 'the inner look as the viewer serializes it (`getOptions().look.innerViewerLook`), "" when the field is not written'});

// --- geometry of a viewer laid out in cells ----------------------------------------------------------

export const cellsWideTall = Then('the cells of {widget} should be {int} wide and {int} tall',
  async (page: Page, target: ElementRef, wide: number, tall: number) => {
    await v.expectReading(page, target, 'columns', 'equal', wide);
    await v.expectReading(page, target, 'rows', 'equal', tall);
  }, {description: 'the viewport in cells, from the "columns" and "rows" readings'});

export const areaHangsBelow = Then('the {string} area of {widget} should hang below the {string} area',
  async (page: Page, below: string, target: ElementRef, above: string) => {
    let shown = '';
    await expect.poll(async () => {
      const areas = await v.hitAreas(page, target);
      const a = areas[below];
      const b = areas[above];
      if (!a || !b) {
        shown = `it has: ${Object.keys(areas).join(', ') || 'none'}`;
        return false;
      }
      shown = `"${below}" spans y ${Math.round(a.y)}..${Math.round(a.y + a.height)}, "${above}" y ${Math.round(b.y)}..${Math.round(b.y + b.height)}`;
      return a.y >= b.y + b.height - 1 && a.height > 1;
    }, {timeout: pollMs(5000), message: `the "${below}" area of ${target.phrase} does not hang below the "${above}" area: ${shown}`}).toBe(true);
  }, {description: 'one area starts where the other ends and reaches further down — a negative bar under a positive one'});

// --- one row of what the viewer drew -----------------------------------------------------------------

/** Rows as the `line of row <n>` / `tile of row <n>` / `marker of row <n>` hit areas count them,
 * from 1: the selection is read off the frame the viewer is bound to. */
async function rowSelected(page: Page, target: ElementRef, row: number): Promise<boolean> {
  await v.installViewerRuntime(page);
  const loc = await v.viewerLocator(page, target);
  return loc.evaluate((e, n) => (window as any).__bdd.viewerOf(e).dataFrame.selection.get(n - 1) as boolean, row);
}

export const lineSelected = Then('the line of row {int} of {widget} should be selected', async (page: Page, row: number, target: ElementRef) => {
  await expect.poll(() => rowSelected(page, target, row), {message: `row ${row} of the table ${target.phrase} draws`}).toBe(true);
}, {description: 'the row behind a line the viewer drew, by the number its hit areas use'});

// --- the grid of the view in front -------------------------------------------------------------------

/** A wide table shows a dozen of its columns: a header a feature right-clicks is scrolled into view
 * first, as a user drags the scroll bar to it. */
export const scrollGridTo = When('user scrolls the grid to the {string} column', async (page: Page, column: string) => {
  await page.evaluate((c) => {
    const grid = (window as any).grok.shell.tv?.grid;
    if (!grid?.dataFrame.col(c))
      throw new Error(`the grid of the current view has no "${c}" column`);
    grid.scrollToCell(c, 0);
  }, column);
  await v.settleAll(page);
}, {tier: 'api', description: 'grid.scrollToCell on the first row of the column, then the viewers settle'});

/** The pointer on one monomer of a sequence cell, where the cell's renderer drew it: a renderer back that places
 * monomers answers `getMonomerPoint(gridCell, position)` (Bio's sequence renderers, kept in the grid column's
 * `temp.rendererBack` or a notation provider's on the table column, and Helm's). Its tooltip shows, and a molecule
 * column made with Highlight monomers lights the monomer's atoms. */
export const hoverMonomer = When('user hovers over monomer {int} of the {string} area of {widget}',
  async (page: Page, monomer: number, area: string, target: ElementRef) => {
    const cellOf = /^cell (\d+) of (.+)$/.exec(area);
    if (!cellOf)
      throw new Error(`"${area}" is no grid cell: a monomer is hovered in "cell <row> of <column>"`);
    const cell = await v.hitArea(page, target, area, true);
    // a renderer made by the paint before has its library and helper on the way: it answers once they are in
    let found: unknown = null;
    await expect.poll(async () => {
      found = await v.onViewer(page, target, (el, [row, column, pos]) => {
        const grid = (window as any).__bdd.viewerOf(el);
        const gridCell = grid.cell(column, grid.tableRowToGrid(row - 1));
        const back = gridCell.gridColumn.temp.rendererBack ?? gridCell.cell.column.temp.rendererBack;
        if (!back?.getMonomerPoint)
          return 'its renderer places no monomers';
        try {
          return back.getMonomerPoint(gridCell, pos - 1);
        }
        catch (e) {
          return `its renderer is not ready: ${(e as Error).message}`;
        }
      }, [Number(cellOf[1]), cellOf[2], monomer]);
      return typeof found === 'object' && found !== null;
    }, {message: `monomer ${monomer} of ${area} of ${target.phrase}`}).toBe(true).catch(() => undefined);
    const point = found as {x: number, y: number} | string | null;
    if (point === null || typeof point === 'string')
      throw new Error(`${area} of ${target.phrase} draws no monomer ${monomer}${point ? `: ${point}` : ''}`);
    await page.mouse.move(cell.x + point.x - 3, cell.y + point.y - 3);
    await page.mouse.move(cell.x + point.x, cell.y + point.y);
    await expect(page.locator('.d4-tooltip').filter({visible: true}), `the tooltip of monomer ${monomer}`).toHaveCount(1);
  }, {tier: 'ui', description: 'monomer counted from 1 as the sequence counts it; done when its tooltip shows'});

/** A viewer just added or switched to a new row can still render (a deferred pass, a structure loading): a
 * gesture on its own controls then lands on what the pass replaces, and a filmed step pictures it unfinished. */
export const viewersSettled = When('the viewers have settled', async (page: Page) => {
  guide.silent(page);
  await v.settleAll(page);
}, {tier: 'api', description: 'no viewer of an open table view has a render or a load pending (`isRenderPending`), off camera in a filmed guide'});

// What a filmed guide or demo needs the grid to look like (wide sequences, tall rows, fewer columns) is set
// up off camera: a person would not watch the columns being sized.
export const gridColumnWidth = When('the {string} column of the grid is {int} px wide', async (page: Page, column: string, width: number) => {
  guide.silent(page);
  await page.evaluate(([c, w]) => {
    const col = (window as any).grok.shell.tv?.grid?.columns.byName(c);
    if (!col)
      throw new Error(`the grid of the current view has no "${c}" column`);
    col.width = w;
  }, [column, width] as [string, number]);
  await v.settleAll(page);
}, {tier: 'api', description: 'set-up a filmed guide leaves out: the width of the column in the current view\'s grid'});
/** The header and the cells of a long sequence column show a window of its positions, from the column's
 * `.positionShift` tag (Bio's sequence-scrolling widget), named by its position names or numbered from 1;
 * a numbered column starts in the N-terminal flank, so a clip moves it to the scheme's first position. */
export const headerStartsAt = When('the header of the {string} column starts at position {string}',
  async (page: Page, column: string, position: string) => {
    guide.silent(page);
    await page.evaluate(([c, p]) => {
      const col = (window as any).grok.shell.tv?.dataFrame.col(c);
      if (!col)
        throw new Error(`the table has no "${c}" column`);
      const tag: string = col.getTag('.positionLabels') || col.getTag('.positionNames') || '';
      const names = tag ? tag.split(',').map((n: string) => n.trim()) : [];
      const index = names.length ? names.indexOf(p) : Number(p) - 1;
      if (!(index >= 0))
        throw new Error(`"${c}" has no position "${p}"; it starts: ${names.slice(0, 30).join(', ')}`);
      col.setTag('.positionShift', String(index));
      (window as any).grok.shell.tv.grid.invalidate();
    }, [column, position] as [string, string]);
    await v.settleAll(page);
  }, {tier: 'api', description: 'set-up a filmed demo leaves out: the column\'s position window starts at the named position'});
export const gridRowHeight = When('the rows of the grid are {int} px tall', async (page: Page, height: number) => {
  guide.silent(page);
  await page.evaluate((h) => { (window as any).grok.shell.tv.grid.props.rowHeight = h; }, height);
  await v.settleAll(page);
}, {tier: 'api', description: 'set-up a filmed guide leaves out: the row height of the current view\'s grid'});
export const gridHeaderHeight = When('the column headers of the grid are {int} px tall', async (page: Page, height: number) => {
  guide.silent(page);
  await page.evaluate((h) => { (window as any).grok.shell.tv.grid.props.colHeaderHeight = h; }, height);
  await v.settleAll(page);
}, {tier: 'api', description: 'set-up a filmed guide leaves out: the column header height of the current view\'s grid (room for a header a package draws, Bio\'s WebLogo)'});
export const gridShowsColumns = When('the grid shows only the columns {string}', async (page: Page, columns: string) => {
  guide.silent(page);
  await page.evaluate((names) => {
    const grid = (window as any).grok.shell.tv.grid;
    const missing = names.filter((n) => !grid.dataFrame.col(n));
    if (missing.length)
      throw new Error(`the table has no column ${missing.join(', ')}`);
    grid.columns.setVisible(names);
    grid.columns.setOrder(names);
  }, columns.split(',').map((c) => c.trim()));
  await v.settleAll(page);
}, {tier: 'api', description: 'set-up a filmed guide leaves out: the grid shows these columns, in this order, and hides the others (the table keeps them)'});

/** The grid draws nothing to the right of its last column when the columns are narrower than the
 * view: a right-click there, in a row, once failed. The point is the middle of that
 * space, at the height of the row's cells. */
export const rightClickRowSpace = When('user right-clicks on empty space of row {int} of {widget}', async (page: Page, row: number, target: ElementRef) => {
  const areas = await v.hitAreas(page, target);
  const cells = Object.entries(areas).filter(([name]) => name.startsWith(`cell ${row} of `)).map(([, box]) => box);
  if (cells.length === 0)
    throw new Error(`${target.phrase} shows no cell of row ${row}`);
  const right = Math.max(...cells.map((b) => b.x + b.width));
  const canvas = await (await v.viewerLocator(page, target)).locator('canvas[name="canvas"]').first().boundingBox();
  if (!canvas || canvas.x + canvas.width - right < 8)
    throw new Error(`row ${row} of ${target.phrase} has no empty space past its last column`);
  await openContextMenuAt(page, (right + canvas.x + canvas.width) / 2, cells[0].y + cells[0].height / 2);
}, {tier: 'ui', description: 'the space past the last column of a grid narrower than its view, in that row; leaves the menu open'});

/** A header dragged on a grid wider than its view brings up drop zones beside the grid
 * (`grid_column_reordering.dart`): ⇤ puts the column first and scrolls to it, ⇥ last. They exist only
 * while the drag is on, so the header is pressed and moved before the zone is looked for. */
export const dragColumnToEdge = When('user drags the {string} area of {widget} to the {word} position',
  async (page: Page, area: string, target: ElementRef, edge: string) => {
    const icon = {first: 'fa-arrow-to-left', last: 'fa-arrow-to-right'}[edge.toLowerCase()];
    if (!icon)
      throw new Error(`a column is dragged to the first or the last position, not the "${edge}" one`);
    const a = v.centerOf(await v.hitArea(page, target, area, true));
    await page.mouse.move(a.x, a.y);
    await page.mouse.down();
    try {
      await page.mouse.move(a.x - 12, a.y, {steps: 2});
      const zone = page.locator(`.d4-grid-scroll-drop-zone:has(.${icon})`).first();
      await zone.waitFor({timeout: pollMs(3000)});
      const box = (await zone.boundingBox())!;
      await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2, {steps: 8});
    }
    finally {
      await page.mouse.up();
    }
    await settle(page, target);
  }, {tier: 'ui', description: 'a column header onto the ⇤ or ⇥ drop zone a grid wider than its view shows beside itself during the drag'});

export const gridPins = Then('the grid should pin the columns {string}', async (page: Page, list: string) => {
  const want = list.split(/\s*,\s*/).filter(Boolean);
  await expect.poll(() => v.onViewer(page, el('grid'), (e) => {
    const w = (window as any).__bdd.viewerOf(e);
    const order = String(w.getWidgetStatus()?.values?.['column order'] ?? '').split(', ');
    return order.slice(0, Number(w.props.frozenColumns) - 1);
  }), {message: 'the columns left of the frozen line (Frozen Columns counts the row header)'}).toEqual(want);
}, {description: 'the first columns of the grid\'s "column order" reading, as many as Frozen Columns keeps (less the row header), in order'});

// --- viewers that lay a card out per row ---------------------------------------------------------

/* The convention: a card-laying viewer reports one `<COLUMN> of row <r>` reading per field it drew,
   whose value is the grid's display string for that cell, and a `fields` reading listing the
   columns the card is composed of. The tile viewer and the forms viewer both do. */
async function shownColumn(page: Page, target: ElementRef, column: string): Promise<{row: number; text: string}[]> {
  await v.installViewerRuntime(page);
  const loc = await v.viewerLocator(page, target);
  const values: Record<string, unknown> = await loc.evaluate((e) =>
    (window as any).__bdd.viewerOf(e).getWidgetStatus()?.values ?? {});
  const pattern = new RegExp(`^${column.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')} of row (\\d+)$`);
  const out: {row: number; text: string}[] = [];
  for (const key of Object.keys(values)) {
    const m = pattern.exec(key);
    if (m)
      out.push({row: Number(m[1]), text: String(values[key])});
  }
  return out;
}

async function expectEveryCard(page: Page, target: ElementRef, column: string, holds: (text: string) => boolean, what: string): Promise<void> {
  let bad = '';
  let seen = 0;
  await expect.poll(async () => {
    const cells = await shownColumn(page, target, column);
    seen = cells.length;
    if (seen === 0)
      return false;
    const wrong = cells.filter((c) => !holds(c.text));
    bad = wrong.map((c) => `row ${c.row} shows "${c.text}"`).join(', ');
    return wrong.length === 0;
  }, {timeout: pollMs(5000), message: seen === 0
    ? `${target.phrase} has laid out no card with a "${column}" field`
    : `not every card of ${target.phrase} shows ${what} in "${column}": ${bad}`}).toBe(true);
}

export const everyTileShows = Then('every tile of {widget} should show {string} in {string}',
  (page: Page, target: ElementRef, value: string, column: string) =>
    expectEveryCard(page, target, column, (t) => t === value, `"${value}"`),
{description: 'every card the viewer has laid out shows that text for the column — the "all tiles are M" claim'});

export const everyTileBetween = Then('every tile of {widget} should show a value between {float} and {float} in {string}',
  (page: Page, target: ElementRef, lo: number, hi: number, column: string) =>
    expectEveryCard(page, target, column, (t) => Number(t) >= lo && Number(t) <= hi, `a value between ${lo} and ${hi}`),
{description: 'the "every age is over 50" claim, read off the cards and not off the table'});

let rememberedFields: string[] | null = null;

async function fieldsOf(page: Page, target: ElementRef): Promise<string[]> {
  const text = String(await v.readValue(page, target, 'fields'));
  return text === '' ? [] : text.split(/\s*,\s*/);
}

export const rememberFields = When('user remembers the fields of {widget}', async (page: Page, target: ElementRef) => {
  rememberedFields = await fieldsOf(page, target);
  if (rememberedFields.length === 0)
    throw new Error(`${target.phrase} shows no fields to remember`);
}, {tier: 'api', description: 'the card\'s composition, for the contrast that follows'});

/* Neither half of the contrast names the column that left or the one that took its place: an
   auto-generated card orders its fields by relevance, and the excluded one is whatever the score
   left over. */
async function expectComposition(page: Page, target: ElementRef, refilled: boolean): Promise<void> {
  if (rememberedFields === null)
    throw new Error('nothing was remembered: put "user remembers the fields of <widget>" before the change');
  const before = rememberedFields;
  let now: string[] = [];
  await expect.poll(async () => {
    now = await fieldsOf(page, target);
    const gone = before.filter((f) => !now.includes(f));
    const gained = now.filter((f) => !before.includes(f));
    return now.length === before.length && (refilled
      ? gone.length === 1 && gained.length === 1
      : gone.length === 0 && gained.length === 0);
  }, {timeout: pollMs(8000), message: refilled
    ? `${target.phrase} did not refill the freed slot: it showed ${before.join(', ')} and now shows ${now.join(', ')}`
    : `${target.phrase} did not keep its composition: it showed ${before.join(', ')} and now shows ${now.join(', ')}`}).toBe(true);
}

export const fieldsRefilled = Then('the fields of {widget} should have refilled the freed slot',
  (page: Page, target: ElementRef) => expectComposition(page, target, true),
{description: 'the auto-generated card: the column that left took a field with it and a column that had none took its place'});

export const fieldsAsRemembered = Then('the fields of {widget} should be as remembered',
  (page: Page, target: ElementRef) => expectComposition(page, target, false),
{description: 'the designed card: the same fields as before, so the field of a column that left stays, empty'});

/** A Shift-drag along a closed polygon inside the area — what the platform reads as a lasso while the
 * Lasso Tool is on. The pointer walks each leg in several moves: the browser delivers pointer moves
 * frame-aligned, and the selector builds the polygon from the moves it sees. */
export const dragLasso = When('user drags a lasso over the {string} area of {widget}',
  async (page: Page, area: string, target: ElementRef) => {
    const b = await v.hitArea(page, target, area, true);
    const points = [[0.25, 0.25], [0.75, 0.25], [0.75, 0.75], [0.25, 0.75], [0.25, 0.25]]
      .map(([fx, fy]) => ({x: b.x + b.width * fx, y: b.y + b.height * fy}));
    await g.withKeys(page, ['Shift'], async () => {
      await page.mouse.move(points[0].x, points[0].y);
      await page.mouse.down();
      for (const p of points.slice(1))
        await page.mouse.move(p.x, p.y, {steps: 8});
      await page.mouse.up();
    });
  }, {tier: 'ui', description: 'the Lasso Tool must be on; the polygon covers the middle half of the area'});

// --- readings that are prose, and readings that must not be there ----------------------------

/* `should contain` splits a reading on commas and asks for membership — the right question for a
   list (`fields`, `node names`, `stats`), the wrong one for a paragraph. */
async function expectTextIn(page: Page, name: string, target: ElementRef, text: string, negate: boolean): Promise<void> {
  let last = '';
  const holds = async (): Promise<boolean> => {
    const r = await v.readingOf(page, target, name);
    last = String(r);
    return r instanceof v.MissingReading ? negate : last.includes(text);
  };
  try {
    const poll = expect.poll(holds, {timeout: pollMs(5000)});
    await (negate ? poll.not : poll).toBe(true);
  }
  catch {
    // built after the poll, so it names the text that was actually there
    throw new Error(`"${name}" of ${target.phrase} is ${JSON.stringify(last)}`);
  }
}

export const readingIncludes = Then('the {string} reading of {widget} should include the text {string}',
  (page: Page, name: string, target: ElementRef, text: string) => expectTextIn(page, name, target, text, false),
{description: 'a reading the viewer reports as prose — a markup viewer\'s rendered text — holds that phrase'});

export const readingExcludes = Then('the {string} reading of {widget} should not include the text {string}',
  (page: Page, name: string, target: ElementRef, text: string) => expectTextIn(page, name, target, text, true),
{description: 'the negative; pair it with a positive that proves the phrase was there to lose'});

/** The mirror of `should not have a "x" area`: the viewer refuses the reading in this state. A
 * viewer in a message state keeps no counts, and its previous chart object may still be alive —
 * "no `words` reading" is then a real claim about what the status will not answer. */
export const noSuchReading = Then('{widget} should not report a {string} reading',
  async (page: Page, target: ElementRef, name: string) => {
    await v.installViewerRuntime(page);
    const loc = await v.viewerLocator(page, target);
    let has: string[] = [];
    await expect.poll(async () => {
      const r: {now?: unknown; has: string[]} =
        await loc.evaluate((el, n) => (window as any).__bdd.valueChange(el, n), name);
      has = r.has;
      return r.now !== undefined && r.now !== null;
    }, {timeout: pollMs(5000), message: `${target.phrase} reports: ${has.join(', ') || 'no readings'}`}).toBe(false);
  }, {description: 'the reading is absent, not merely empty'});

// --- two of the viewer's own areas, compared as they stand -------------------------------------

type Dim = 'taller' | 'shorter' | 'wider' | 'narrower';

const AREA_DIM: Record<Dim, (b: v.Box) => number> = {
  taller: (b) => b.height, shorter: (b) => b.height,
  wider: (b) => b.width, narrower: (b) => b.width,
};

export const areaBiggerThanArea = Then('the {string} area of {widget} should be {word} than the {string} area',
  async (page: Page, a: string, target: ElementRef, comparison: string, b: string) => {
    if (!(comparison in AREA_DIM))
      throw new Error(`an area is taller, shorter, wider or narrower than another, not "${comparison}"`);
    const dim = comparison as Dim;
    const unit = dim === 'taller' || dim === 'shorter' ? 'tall' : 'wide';
    let shown = '';
    // both areas are read together and polled for: a viewer laying itself out reports neither, and
    // a single read of a layout in progress is a race, not a claim about the layout
    const holds = async (): Promise<boolean> => {
      const areas = await v.hitAreas(page, target);
      if (areas[a] === undefined || areas[b] === undefined) {
        shown = `${target.phrase} has no "${areas[a] ? b : a}" area; it has: ${Object.keys(areas).join(', ') || 'none'}`;
        return false;
      }
      const [x, y] = [AREA_DIM[dim](areas[a]), AREA_DIM[dim](areas[b])];
      shown = `the "${a}" area is ${Math.round(x)} ${unit} and "${b}" is ${Math.round(y)}`;
      return dim === 'taller' || dim === 'wider' ? x > y : x < y;
    };
    try {
      await expect.poll(holds, {timeout: pollMs(5000)}).toBe(true);
    }
    catch {
      throw new Error(shown);
    }
  }, {description: 'the library can say "taller than before" and "the same height"; this says one is bigger than the other now'});

// --- the place a widget occupied ----------------------------------------------------------------

/* Any claim about what happens after a widget is closed needs the box it HAD — by then the element
   is gone, and no viewer owns the rectangle. */
const places = new WeakMap<Page, v.Box>();

export const rememberPlace = When('user remembers the place of {widget}', async (page: Page, target: ElementRef) => {
  const loc = await v.viewerLocator(page, target);
  const box = await loc.boundingBox();
  if (box === null)
    throw new Error(`${target.phrase} has no box on screen`);
  places.set(page, box);
}, {tier: 'ui', description: 'the rectangle the widget occupies now, for a claim made after it is gone'});

export const moveAcrossPlace = When('user moves the pointer across the remembered place', async (page: Page) => {
  const box = places.get(page);
  if (box === undefined)
    throw new Error('no place was remembered — "user remembers the place of <widget>" comes first');
  const y = box.y + box.height / 2;
  for (const fraction of [0.3, 0.5, 0.7])
    await page.mouse.move(box.x + box.width * fraction, y, {steps: 3});
  // a pointer move is delivered frame-aligned and a viewer's pointer handlers run inside that
  // frame, so two animation frames is the browser's own signal, not a timer
  await page.evaluate(() => new Promise<void>((done) =>
    requestAnimationFrame(() => requestAnimationFrame(() => done()))));
}, {tier: 'ui', description: 'three real moves over the region and two animation frames — what a disposed viewer would throw on'});

// --- a drag between two widgets ---------------------------------------------------------------------

/** The platform's drag starts on the first move after the button goes down, so the pointer travels
 * in steps; a single jump drops nothing. */
export const dragAreaOntoWidget = When('user drags the {string} area of {widget} onto the {string} area of {widget}',
  async (page: Page, from: string, source: ElementRef, to: string, target: ElementRef) => {
    // the drop target is read first: the area read last is the one a guide lights, and the press is on the source
    const b = v.centerOf(await v.hitArea(page, target, to, true));
    const a = v.centerOf(await v.hitArea(page, source, from, true));
    await page.mouse.move(a.x, a.y);
    await page.mouse.down();
    for (let i = 1; i <= 10; i++)
      await page.mouse.move(a.x + (b.x - a.x) * i / 10, a.y + (b.y - a.y) * i / 10);
    await page.mouse.up();
    await settle(page, target);
  }, {tier: 'ui', description: 'a grid column header onto a pivot row, a card onto a lane — drag and drop across two widgets'});

export const dragAreaOntoElement = When('user drags the {string} area of {widget} onto {element}',
  async (page: Page, from: string, source: ElementRef, target: ElementRef) => {
    const a = v.centerOf(await v.hitArea(page, source, from, true));
    const box = await (await locate(page, target)).filter({visible: true}).first().boundingBox();
    if (!box)
      throw new Error(`${target.phrase} has no box to drop onto`);
    const b = {x: box.x + Math.min(40, box.width / 2), y: box.y + Math.min(10, box.height / 2)};
    await page.mouse.move(a.x, a.y);
    await page.mouse.down();
    for (let i = 1; i <= 10; i++)
      await page.mouse.move(a.x + (b.x - a.x) * i / 10, a.y + (b.y - a.y) * i / 10);
    await page.mouse.up();
  }, {tier: 'ui', description: 'a hit area of a widget (a grid column header) dropped near the start of an element outside it, a text field'});

// --- the column list of a "Select columns..." dialog -------------------------------------------------

/* The dialog a column-list property opens (the "..." of Y, Group By, Aggregate): a search box, All /
   None, and a grid whose rows are the table's columns — `__name` holds the column name and `x` the
   check box. The grid reports `cell <r> of <col>` and `text of cell <r> of <col>` like any grid, so a
   row is found by its name and its box is clicked where the grid says it is. */
/* `cut`: the list's bottom edge cuts the row, and the grid reports only the part it shows, whose middle
   is off the middle of the box a click must land near. */
interface ColumnListRow {row: number; name: string; checked: boolean; x: number; y: number; height: number; cut: boolean}

async function columnListGrid(page: Page, target: ElementRef): Promise<Locator> {
  const host = (await locate(page, target)).filter({visible: true}).first();
  const grid = host.locator('[name="viewer-Grid"]').filter({visible: true}).first();
  await grid.waitFor({timeout: pollMs(5000)});
  return grid;
}

async function columnListRows(page: Page, target: ElementRef): Promise<ColumnListRow[]> {
  await v.installViewerRuntime(page);
  return (await columnListGrid(page, target)).evaluate((el) => {
    const w = (window as any).__bdd.viewerOf(el);
    const s = w.getWidgetStatus();
    const canvas = (s.parts?.canvas ?? el.querySelector('canvas')) as Element;
    const c = canvas.getBoundingClientRect();
    const found: {row: number; box: {x: number; y: number; width: number; height: number}}[] = [];
    for (const key of Object.keys(s.hitAreas)) {
      const m = /^cell (\d+) of __name$/.exec(key);
      const box = m ? s.hitAreas[`cell ${m[1]} of x`] : undefined;
      if (m && box)
        found.push({row: Number(m[1]), box});
    }
    const full = Math.max(0, ...found.map((f) => f.box.height));
    return found.map(({row, box}): ColumnListRow => ({row, name: String(s.values[`text of cell ${row} of __name`] ?? ''),
      checked: s.values[`text of cell ${row} of x`] === 'true', x: c.x + box.x + box.width / 2, y: c.y + box.y + box.height / 2,
      height: box.height, cut: box.height < full - 0.5})).sort((a, b) => a.row - b.row);
  });
}

const rowNamed = (rows: ColumnListRow[], name: string): ColumnListRow | undefined => rows.find((r) => r.name === name);
const namesOf = (rows: ColumnListRow[]): string => rows.map((r) => r.name).join(', ');

/** The row, wheeled into full view first when the list has scrolled it out of sight or cuts it, as a person
 *  scrolls the list to it: the list's order says which way and how far. */
async function revealInColumnList(page: Page, target: ElementRef, column: string): Promise<ColumnListRow> {
  let rows: ColumnListRow[] = [];
  await expect.poll(async () => (rows = await columnListRows(page, target)).length,
    {timeout: pollMs(5000), message: `the column list of ${target.phrase} shows no rows`}).toBeGreaterThan(0);
  const order = await g.columnGridNames(await columnListGrid(page, target));
  const at = order.indexOf(column);
  if (at < 0)
    throw new Error(`no "${column}" row in the column list of ${target.phrase}; it holds: ${order.join(', ')}`);
  for (let turn = 0; turn < 5; turn++) {
    const row = rowNamed(rows, column);
    if (row && !row.cut)
      return row;
    const whole = rows.filter((r) => !r.cut);
    const shown = whole.map((r) => order.indexOf(r.name));
    const by = at > Math.max(...shown) ? at - Math.max(...shown) : at - Math.min(...shown);
    // the grid scrolls a row per row height the wheel turned past one
    const height = Math.max(...rows.map((r) => r.height));
    const before = rows.map((r) => r.row).join();
    await page.mouse.move(whole[0].x, whole[0].y);
    await page.mouse.wheel(0, (by + Math.sign(by) / 2) * height);
    await expect.poll(async () => (rows = await columnListRows(page, target)).map((r) => r.row).join(),
      {timeout: pollMs(2000), message: `the column list of ${target.phrase} did not scroll towards "${column}"`}).not.toBe(before);
  }
  throw new Error(`the column list of ${target.phrase} did not bring "${column}" into full view; it shows: ${namesOf(rows)}`);
}

export const toggleInColumnList = When('user toggles the {string} column in the column list of {element}',
  async (page: Page, column: string, target: ElementRef) => {
    let row = await revealInColumnList(page, target, column);
    // a list in a dialog that just opened is still finding its place: the box is clicked where
    // two reads in a row agree it is
    await expect.poll(async () => {
      const again = rowNamed(await columnListRows(page, target), column);
      const still = again !== undefined && !again.cut && again.x === row.x && again.y === row.y;
      row = again ?? row;
      return still;
    }, {timeout: pollMs(3000), message: `the "${column}" row of the column list of ${target.phrase} keeps moving`}).toBe(true);
    await page.mouse.move(row.x, row.y);
    await page.mouse.click(row.x, row.y);
    const flipped = async (ms: number): Promise<boolean> => expect.poll(async () => rowNamed(await columnListRows(page, target), column)?.checked,
      {timeout: pollMs(ms)}).toBe(!row.checked).then(() => true, () => false);
    // the first click on a list that just opened is now and then spent on giving it the focus
    if (!(await flipped(1500)))
      await page.mouse.click(row.x, row.y);
    await expect.poll(async () => rowNamed(await columnListRows(page, target), column)?.checked,
      {timeout: pollMs(5000), message: `the box of "${column}" in the column list of ${target.phrase} did not flip`}).toBe(!row.checked);
  }, {tier: 'ui', description: 'a click on the check box of the row that names the column; done once the box has flipped'});

async function expectChecked(page: Page, column: string, target: ElementRef, checked: boolean): Promise<void> {
  let rows: ColumnListRow[] = [];
  try {
    await expect.poll(async () => rowNamed(rows = await columnListRows(page, target), column)?.checked, {timeout: pollMs(5000)}).toBe(checked);
  }
  catch {
    const row = rowNamed(rows, column);
    throw new Error(`"${column}" in the column list of ${target.phrase} is ${row ? (row.checked ? 'checked' : 'not checked') : 'not shown'}; it shows: ${namesOf(rows)}`);
  }
}

export const checkedInColumnList = Then('the {string} column should be checked in the column list of {element}',
  (page: Page, column: string, target: ElementRef) => expectChecked(page, column, target, true));

export const uncheckedInColumnList = Then('the {string} column should not be checked in the column list of {element}',
  (page: Page, column: string, target: ElementRef) => expectChecked(page, column, target, false));

/** Every column the list holds, in its order. */
async function columnListNames(page: Page, target: ElementRef): Promise<string[]> {
  return g.columnGridNames(await columnListGrid(page, target));
}

export const columnListExactly = Then('the column list of {element} should be exactly {string}',
  async (page: Page, target: ElementRef, list: string) => {
    const want = list.split(/\s*,\s*/).filter(Boolean);
    await expect.poll(() => columnListNames(page, target), {message: `the column list of ${target.phrase}`}).toEqual(want);
  }, {description: 'every column the list offers, comma-separated and in its order'});

export const columnListLacks = Then('the column list of {element} should not list {string}',
  async (page: Page, target: ElementRef, column: string) => {
    const message = `the column list of ${target.phrase}`;
    await expect.poll(async () => (await columnListNames(page, target)).length, {message: `${message}: any`}).toBeGreaterThan(0);
    await expect.poll(() => columnListNames(page, target), {message}).not.toContain(column);
  }, {description: 'a column the list leaves out; the list must hold others, so an empty one cannot pass'});

export const offersColumns = Then('{element} should offer the columns {string}', async (page: Page, target: ElementRef, list: string) => {
  const want = list.split(/\s*,\s*/).filter(Boolean);
  expect((await g.columnSelectorChoices(page, target)).filter((c) => c !== ''), `the columns ${target.phrase} offers`).toEqual(want);
}, {tier: 'ui', description: 'opens the column picker of a column property or selector, reads every column it offers in its order and dismisses it; the empty choice of a nullable property is left out (claim it with "should not offer the column \'\'")'});

export const doesNotOfferColumn = Then('{element} should not offer the column {string}', async (page: Page, target: ElementRef, column: string) => {
  const offered = await g.columnSelectorChoices(page, target);
  expect(offered.length, `the columns ${target.phrase} offers`).toBeGreaterThan(0);
  expect(offered, `the columns ${target.phrase} offers`).not.toContain(column);
}, {tier: 'ui', description: 'opens the column picker, reads what it offers and dismisses it; "" is the empty choice of a nullable column property'});

export const columnListStartsWith = Then('the column list of {element} should start with {string}',
  async (page: Page, target: ElementRef, column: string) => {
    await expect.poll(async () => namesOf((await columnListRows(page, target)).slice(0, 1)),
      {timeout: pollMs(5000), message: `the first row of the column list of ${target.phrase}`}).toBe(column);
  }, {description: 'the row the search puts first'});

// --- one element inside another -------------------------------------------------------------------

export const liesWithin = Then('{element} should lie within {element}', async (page: Page, inner: ElementRef, outer: ElementRef) => {
  const innerLoc = (await locate(page, inner)).filter({visible: true}).first();
  const outerLoc = (await locate(page, outer)).filter({visible: true}).first();
  // a dialog resized a moment ago lays its parts out again over the next frames
  await expect.poll(async () => {
    const a = await innerLoc.boundingBox();
    const b = await outerLoc.boundingBox();
    if (!a || !b)
      return `${!a ? inner.phrase : outer.phrase} has no box on the page`;
    const inside = a.x >= b.x - 0.5 && a.y >= b.y - 0.5 && a.x + a.width <= b.x + b.width + 0.5 && a.y + a.height <= b.y + b.height + 0.5;
    return inside ? 'inside' : `${inner.phrase} spans ${Math.round(a.x)},${Math.round(a.y)}..${Math.round(a.x + a.width)},${Math.round(a.y + a.height)}, ` +
      `outside ${outer.phrase} at ${Math.round(b.x)},${Math.round(b.y)}..${Math.round(b.x + b.width)},${Math.round(b.y + b.height)}`;
  }, {timeout: pollMs(5000), message: `${inner.phrase} within ${outer.phrase}`}).toBe('inside');
}, {description: 'the first box wholly inside the second (half a pixel of rounding allowed)'});

// --- the text an element shows ----------------------------------------------------------------------

/* `should contain text` reads `textContent`, which keeps the text of children that are hidden — the
   status bar keeps its "Filtered: N" panel in the DOM and only hides it. These read `innerText`: what
   is rendered. */
async function expectShownText(page: Page, target: ElementRef, text: string, negate: boolean): Promise<void> {
  const loc = (await locate(page, target)).filter({visible: true}).first();
  let last = '';
  const poll = expect.poll(async () => (last = (await loc.innerText()).replace(/\s+/g, ' ')).includes(text), {timeout: pollMs(5000)});
  try {
    await (negate ? poll.not : poll).toBe(true);
  }
  catch {
    throw new Error(`${target.phrase} ${negate ? 'still shows' : 'does not show'} "${text}"; it shows "${last}"`);
  }
}

export const showsText = Then('{element} should show the text {string}', (page: Page, target: ElementRef, text: string) =>
  expectShownText(page, target, text, false), {description: 'the rendered text (innerText) contains it; hidden children do not count'});

export const notShowsText = Then('{element} should not show the text {string}', (page: Page, target: ElementRef, text: string) =>
  expectShownText(page, target, text, true), {description: 'the rendered text (innerText) does not contain it'});

// --- docking a viewer by its title bar ---------------------------------------------------------------

/* Dragging a viewer by its title bar shows dock-spawn's wheels: a compass of `.dock-wheel-left|right|
   top|down|fill` items over the panel under the pointer, and a second `.dock-wheel-base` with one item
   at each edge of the view. Both carry the same side classes; only the compass holds the fill item.
   dock-spawn marks the item under the pointer on mouseover, and the drop waits for that mark. */
const DOCK_SIDES: Record<string, string> = {left: 'left', right: 'right', top: 'top', bottom: 'down'};
type Rect = {x: number; y: number; width: number; height: number};
const centreOf = (r: Rect) => ({x: r.x + r.width / 2, y: r.y + r.height / 2});

async function panelOf(page: Page, target: ElementRef): Promise<Locator> {
  const loc = await v.viewerLocator(page, target);
  return loc.locator('xpath=ancestor::*[contains(concat(" ", normalize-space(@class), " "), " panel-base ")][1]');
}

async function dockViewer(page: Page, target: ElementRef, side: string, over: ElementRef | null): Promise<void> {
  const wheelSide = DOCK_SIDES[side];
  if (!wheelSide)
    throw new Error(`a viewer docks to the left, right, top or bottom — not "${side}"`);
  const title = (await panelOf(page, target)).locator('.panel-titlebar').first();
  const t = await title.boundingBox();
  if (!t)
    throw new Error(`${target.phrase} has no title bar to drag`);
  const view = await (await locate(page, over ?? el('open tableview'))).filter({visible: true}).first().boundingBox();
  if (!view)
    throw new Error(`${over ? over.phrase : 'the table view'} has no box to dock against`);
  const aim = centreOf(view);
  const what = over ? `the "${side}" item of the dock compass over ${over.phrase}` : `the "${side}" edge item of the view`;
  await guide.located(page, title);
  await page.mouse.move(t.x + Math.min(30, t.width / 4), t.y + t.height / 2);
  await page.mouse.down();
  await page.mouse.move(t.x + Math.min(30, t.width / 4) + 20, t.y + t.height / 2 + 20, {steps: 4});
  await page.mouse.move(aim.x, aim.y, {steps: 8});
  const wheel = over ? '.dock-wheel-base:has(.dock-wheel-fill)' : '.dock-wheel-base:not(:has(.dock-wheel-fill))';
  const item = page.locator(`${wheel} .dock-wheel-item.dock-wheel-${wheelSide}`).filter({visible: true}).first();
  try {
    await item.waitFor({timeout: pollMs(5000)}).catch(() => {
      throw new Error(`dragging ${target.phrase} showed no ${what}`);
    });
    const box = await item.boundingBox();
    if (!box)
      throw new Error(`${what} has no box`);
    const p = centreOf(box);
    await page.mouse.move(p.x, p.y, {steps: 6});
    await expect(item, `${what} under the pointer`).toHaveClass(new RegExp(`dock-wheel-${wheelSide}-icon-hover`), {timeout: pollMs(3000)});
  }
  catch (e) {
    await page.mouse.up();
    throw e;
  }
  await page.mouse.up();
  await v.settleAll(page);
}

export const dockToViewEdge = When('user docks {widget} to the {word} edge of the view', (page: Page, target: ElementRef, side: string) =>
  dockViewer(page, target, side, null), {tier: 'ui', description: 'drags the viewer by its title bar onto the dock wheel item at that edge of the table view'});

export const dockBesideViewer = When('user docks {widget} to the {word} side of {widget}', (page: Page, target: ElementRef, side: string, other: ElementRef) =>
  dockViewer(page, target, side, other), {tier: 'ui', description: 'drags the viewer by its title bar onto the dock wheel that appears over the other viewer, on the item of that side'});

async function panelBox(page: Page, target: ElementRef): Promise<Rect> {
  const b = await (await panelOf(page, target)).boundingBox();
  if (!b)
    throw new Error(`${target.phrase} is not on screen`);
  return b;
}

const EDGE = 6;

/** Whether the viewer's panel runs along an edge of the area the docked panels cover; the reason
 * names both boxes. Read in a poll: dock-spawn relays the panels out after the drop. */
async function dockedArea(page: Page): Promise<{x: number; y: number; right: number; bottom: number}> {
  const view = (await locate(page, el('open tableview'))).filter({visible: true}).first();
  const root = await view.boundingBox();
  const views = await view.locator('.panel-base').evaluateAll((els) =>
    els.map((e) => e.getBoundingClientRect()).filter((r) => r.width > 0).map((r) => ({x: r.x, y: r.y, width: r.width, height: r.height})));
  if (!root)
    throw new Error('the table view has no box');
  // the grid is the view's document, not a dock panel: the view's own box gives the left, right and bottom
  return {x: Math.min(root.x, ...views.map((r) => r.x)), y: Math.min(...views.map((r) => r.y)),
    right: Math.max(root.x + root.width, ...views.map((r) => r.x + r.width)), bottom: Math.max(root.y + root.height, ...views.map((r) => r.y + r.height))};
}

async function alongEdge(page: Page, target: ElementRef, side: string): Promise<{ok: boolean; why: string}> {
  const a = await panelBox(page, target);
  const all = await dockedArea(page);
  const ok = side === 'right' ? Math.abs(a.x + a.width - all.right) <= EDGE && a.y <= all.y + EDGE && a.y + a.height >= all.bottom - EDGE :
    side === 'left' ? Math.abs(a.x - all.x) <= EDGE && a.y <= all.y + EDGE && a.y + a.height >= all.bottom - EDGE :
      side === 'bottom' ? Math.abs(a.y + a.height - all.bottom) <= EDGE && a.x <= all.x + EDGE && a.x + a.width >= all.right - EDGE :
        side === 'top' ? Math.abs(a.y - all.y) <= EDGE && a.x <= all.x + EDGE && a.x + a.width >= all.right - EDGE : undefined;
  if (ok === undefined)
    throw new Error(`a view has a left, right, top or bottom edge — not "${side}"`);
  return {ok, why: `${target.phrase} spans ${Math.round(a.x)},${Math.round(a.y)}..${Math.round(a.x + a.width)},${Math.round(a.y + a.height)}; ` +
    `the docked viewers span ${Math.round(all.x)},${Math.round(all.y)}..${Math.round(all.right)},${Math.round(all.bottom)}`};
}

/** Whether the viewer's panel touches both edges of a corner of the docked area, whatever its length. */
async function inCorner(page: Page, target: ElementRef, vertical: string, horizontal: string): Promise<{ok: boolean; why: string}> {
  if (!['top', 'bottom'].includes(vertical) || !['left', 'right'].includes(horizontal))
    throw new Error(`a view has a top or bottom, left or right corner — not "${vertical} ${horizontal}"`);
  const a = await panelBox(page, target);
  const all = await dockedArea(page);
  const ok = (vertical === 'top' ? Math.abs(a.y - all.y) : Math.abs(a.y + a.height - all.bottom)) <= EDGE &&
    (horizontal === 'left' ? Math.abs(a.x - all.x) : Math.abs(a.x + a.width - all.right)) <= EDGE;
  return {ok, why: `${target.phrase} spans ${Math.round(a.x)},${Math.round(a.y)}..${Math.round(a.x + a.width)},${Math.round(a.y + a.height)}; ` +
    `the docked viewers span ${Math.round(all.x)},${Math.round(all.y)}..${Math.round(all.right)},${Math.round(all.bottom)}`};
}

export const dockedInCorner = Then('{widget} should be docked in the {word} {word} corner of the view', (page: Page, target: ElementRef, vertical: string, horizontal: string) =>
  expectDocked(page, () => inCorner(page, target, vertical, horizontal), false),
{description: 'the viewer\'s panel touches both edges of that corner of the docked area, whatever its length (6 px slack)'});

export const notDockedInCorner = Then('{widget} should not be docked in the {word} {word} corner of the view', (page: Page, target: ElementRef, vertical: string, horizontal: string) =>
  expectDocked(page, () => inCorner(page, target, vertical, horizontal), true),
{description: 'the state before a drag'});

async function besides(page: Page, target: ElementRef, where: string, other: ElementRef): Promise<{ok: boolean; why: string}> {
  const a = await panelBox(page, target);
  const b = await panelBox(page, other);
  const ok = where === 'below' ? Math.abs(a.y - (b.y + b.height)) <= EDGE && Math.abs(a.x - b.x) <= EDGE && Math.abs(a.width - b.width) <= EDGE :
    where === 'above' ? Math.abs(a.y + a.height - b.y) <= EDGE && Math.abs(a.x - b.x) <= EDGE && Math.abs(a.width - b.width) <= EDGE :
      where === 'left-of' ? Math.abs(a.x + a.width - b.x) <= EDGE && Math.abs(a.y - b.y) <= EDGE && Math.abs(a.height - b.height) <= EDGE :
        where === 'right-of' ? Math.abs(a.x - (b.x + b.width)) <= EDGE && Math.abs(a.y - b.y) <= EDGE && Math.abs(a.height - b.height) <= EDGE : undefined;
  if (ok === undefined)
    throw new Error(`a viewer is docked below, above, left-of or right-of another — not "${where}"`);
  return {ok, why: `${target.phrase} spans ${Math.round(a.x)},${Math.round(a.y)} ${Math.round(a.width)}x${Math.round(a.height)}; ` +
    `${other.phrase} ${Math.round(b.x)},${Math.round(b.y)} ${Math.round(b.width)}x${Math.round(b.height)}`};
}

async function expectDocked(page: Page, read: () => Promise<{ok: boolean; why: string}>, negate: boolean): Promise<void> {
  await v.settleAll(page);
  let why = '';
  try {
    await expect.poll(async () => { const r = await read(); why = r.why; return r.ok; }, {timeout: pollMs(5000)}).toBe(!negate);
  }
  catch {
    throw new Error(`${negate ? 'still docked there' : 'not docked there'}: ${why}`);
  }
}

export const dockedAtViewEdge = Then('{widget} should be docked along the {word} edge of the view', (page: Page, target: ElementRef, side: string) =>
  expectDocked(page, () => alongEdge(page, target, side), false),
{description: 'the viewer\'s panel runs the whole length of that edge of the docked area and touches it (6 px slack)'});

export const notDockedAtViewEdge = Then('{widget} should not be docked along the {word} edge of the view', (page: Page, target: ElementRef, side: string) =>
  expectDocked(page, () => alongEdge(page, target, side), true),
{description: 'the state before a drag, so that the docking after it is the drag\'s doing'});

export const dockedBeside = Then('{widget} should be docked {word} {widget}', (page: Page, target: ElementRef, where: string, other: ElementRef) =>
  expectDocked(page, () => besides(page, target, where, other), false),
{description: 'below / above: the two panels touch and share their width; left-of / right-of: they touch and share their height (6 px slack)'});

export const notDockedBeside = Then('{widget} should not be docked {word} {widget}', (page: Page, target: ElementRef, where: string, other: ElementRef) =>
  expectDocked(page, () => besides(page, target, where, other), true),
{description: 'the state before a drag'});

/* Viewers stacked as the tabs of one panel. Dragging a viewer by its title bar over another shows the
   dock compass over that viewer; its middle item (`.dock-wheel-fill`) puts the dragged viewer into the
   other's panel as a tab. A tabbed panel is a `.dock-container-fill` with one `view-handle: <title>` tab
   handle per viewer, and only the selected tab's viewer is in the page. */
export const stackViewer = When('user stacks {widget} onto {widget} as a tab', async (page: Page, target: ElementRef, other: ElementRef) => {
  const title = (await panelOf(page, target)).locator('.panel-titlebar').first();
  const t = await title.boundingBox();
  if (!t)
    throw new Error(`${target.phrase} has no title bar to drag`);
  const start = {x: t.x + Math.min(30, t.width / 4), y: t.y + t.height / 2};
  await page.mouse.move(start.x, start.y);
  await page.mouse.down();
  await page.mouse.move(start.x + 20, start.y + 20, {steps: 4});
  const fill = page.locator('.dock-wheel-base .dock-wheel-item.dock-wheel-fill').filter({visible: true}).first();
  try {
    // the dragged panel leaves the layout once the drag starts, and the others take its room: the
    // target is measured after that
    const over = await (await v.viewerLocator(page, other)).boundingBox();
    if (!over)
      throw new Error(`${other.phrase} has no box to drop on`);
    await page.mouse.move(over.x + over.width / 2, over.y + over.height / 2, {steps: 8});
    await fill.waitFor({timeout: pollMs(5000)}).catch(() => {
      throw new Error(`dragging ${target.phrase} over ${other.phrase} showed no dock compass`);
    });
    const box = (await fill.boundingBox())!;
    const inside = box.x + box.width / 2 > over.x && box.x + box.width / 2 < over.x + over.width &&
      box.y + box.height / 2 > over.y && box.y + box.height / 2 < over.y + over.height;
    if (!inside)
      throw new Error(`the dock compass did not open over ${other.phrase}`);
    await page.mouse.move(box.x + box.width / 2, box.y + box.height / 2, {steps: 6});
    await expect(fill, 'the middle item of the dock compass under the pointer').toHaveClass(/dock-wheel-fill-icon-hover/, {timeout: pollMs(3000)});
  }
  catch (e) {
    await page.mouse.up();
    throw e;
  }
  await page.mouse.up();
  await v.settleAll(page);
}, {tier: 'ui', description: 'drags the viewer by its title bar onto the middle item of the dock compass over the other viewer, which makes it a tab of that viewer\'s panel'});

/** The tabs of the tabbed panels of the view in front, by panel. */
function tabPanels(page: Page): Promise<{tabs: string[]; selected: string}[]> {
  return page.evaluate(() => {
    const root = (window as any).grok.shell.v?.root as HTMLElement | undefined;
    return Array.from(root?.querySelectorAll('.dock-container-fill') ?? []).map((c) => {
      const handles = Array.from(c.querySelectorAll('.tab-handle[name^="view-handle: "]'))
        .filter((h) => h.closest('.dock-container-fill') === c);
      return {tabs: handles.map((h) => h.getAttribute('name')!.slice('view-handle: '.length)),
        selected: handles.filter((h) => h.classList.contains('tab-handle-selected')).map((h) => h.getAttribute('name')!.slice('view-handle: '.length))[0] ?? ''};
    }).filter((p) => p.tabs.length > 1);
  });
}

export const viewersTabbed = Then('the viewers {string} should be the tabs of one panel', async (page: Page, list: string) => {
  const want = list.split(/\s*,\s*/).filter(Boolean).sort().join(', ');
  await expect.poll(async () => (await tabPanels(page)).map((p) => [...p.tabs].sort().join(', ')),
    {message: 'the tabbed panels of the current view, by their tabs'}).toContain(want);
}, {description: 'one tabbed panel of the view in front holds exactly these viewers (their titles, comma-separated) as its tabs'});

export const noTabbedPanel = Then('no panel of the current view should hold tabs', async (page: Page) => {
  await expect.poll(async () => (await tabPanels(page)).map((p) => p.tabs.join(', ')), {message: 'the tabbed panels of the current view'}).toEqual([]);
}, {description: 'every viewer of the view in front has a panel of its own'});

export const switchTab = When('user switches the tabbed panel to the {string} tab', async (page: Page, title: string) => {
  const handle = page.locator(`.dock-container-fill .tab-handle[name="view-handle: ${cssString(title)}"]`).filter({visible: true}).first();
  await expect(handle, `the "${title}" tab of a tabbed panel`).toBeVisible({timeout: pollMs(5000)});
  await handle.click();
  await expect.poll(async () => (await tabPanels(page)).some((p) => p.selected === title), {message: `the "${title}" tab selected`}).toBe(true);
  await v.settleAll(page);
}, {tier: 'ui', description: 'a click on the tab handle of that title; done when it is the selected tab and the viewers have settled'});

export const openViewerHelp = When('user opens the help of {widget}', async (page: Page, target: ElementRef) => {
  const icon = (await panelOf(page, target)).locator('.panel-titlebar [name="icon-font-icon-help"]').first();
  await (await panelOf(page, target)).locator('.panel-titlebar').first().hover();
  await icon.click();
}, {tier: 'ui', description: 'the "?" icon of the viewer\'s title bar (shown on hover)'});
// --- where an area sits -------------------------------------------------------------------------------

/* Hit areas are read in the viewer's own canvas coordinates here, so a rectangle remembered before
   a gesture, a property change or a resize-and-restore compares with the one read after it whatever
   the page did around the viewer. An annotation region's title is the case: it must stay where the
   viewer put it when the title is clicked, when the plot style changes, when the viewer regrows. */
const areaPlaces = new WeakMap<Page, Map<string, v.Box>>();
const placeKey = (target: ElementRef, area: string): string => `${target.phrase}|${area.toLowerCase().replace(/[^a-z0-9]/g, '')}`;
const fmtBox = (b: v.Box | undefined): string => b ? `${Math.round(b.x)},${Math.round(b.y)} ${Math.round(b.width)}x${Math.round(b.height)}` : 'none';
const sameBox = (a: v.Box, b: v.Box): boolean => [a.x - b.x, a.y - b.y, a.width - b.width, a.height - b.height].every((d) => Math.abs(d) <= 1);

const areaRect = async (page: Page, target: ElementRef, area: string): Promise<v.Box> => (await v.areaRects(page, target, [area]))[0];

export const rememberAreaPlace = When('user remembers the place of the {string} area of {widget}', async (page: Page, area: string, target: ElementRef) => {
  if (!areaPlaces.has(page))
    areaPlaces.set(page, new Map());
  areaPlaces.get(page)!.set(placeKey(target, area), await areaRect(page, target, area));
}, {tier: 'api', description: 'the rectangle the viewer reports for the area now, kept for "placed as remembered" after any number of changes'});

export const areaPlacedAsRemembered = Then('the {string} area of {widget} should be placed as remembered', async (page: Page, area: string, target: ElementRef) => {
  const remembered = areaPlaces.get(page)?.get(placeKey(target, area));
  if (remembered === undefined)
    throw new Error(`no place was remembered for the "${area}" area of ${target.phrase} — "user remembers the place of the <area> area of <widget>" comes first`);
  const now = await areaRect(page, target, area);
  expect(sameBox(remembered, now), `the "${area}" area of ${target.phrase} was remembered at ${fmtBox(remembered)} and is now at ${fmtBox(now)}`).toBe(true);
}, {description: 'the same rectangle within a pixel, read once the viewer is quiet — a region title that a click or a resize-and-restore must not move'});

type Relation = 'inside' | 'outside' | 'above' | 'below' | 'left' | 'right';
const RELATION: Record<Relation, (a: v.Box, b: v.Box) => boolean> = {
  inside: (a, b) => a.x >= b.x - 1 && a.y >= b.y - 1 && a.x + a.width <= b.x + b.width + 1 && a.y + a.height <= b.y + b.height + 1,
  outside: (a, b) => a.x + a.width <= b.x + 1 || b.x + b.width <= a.x + 1 || a.y + a.height <= b.y + 1 || b.y + b.height <= a.y + 1,
  above: (a, b) => a.y + a.height <= b.y + 1,
  below: (a, b) => a.y >= b.y + b.height - 1,
  left: (a, b) => a.x + a.width <= b.x + 1,
  right: (a, b) => a.x >= b.x + b.width - 1,
};

async function expectAreaRelation(page: Page, target: ElementRef, a: string, relation: string, b: string): Promise<void> {
  if (!(relation in RELATION))
    throw new Error(`an area lies inside, outside, above or below another, or to the left or right of it — not "${relation}"`);
  const [ra, rb] = await v.areaRects(page, target, [a, b]);
  const where = relation === 'left' || relation === 'right' ? `to the ${relation} of` : relation;
  expect(RELATION[relation as Relation](ra, rb), `the "${a}" area of ${target.phrase} is at ${fmtBox(ra)} and does not lie ${where} ` +
    `the "${b}" area at ${fmtBox(rb)}`).toBe(true);
}

export const areaLies = Then('the {string} area of {widget} should lie {word} the {string} area',
  (page: Page, a: string, target: ElementRef, relation: string, b: string) => expectAreaRelation(page, target, a, relation, b),
  {description: 'inside, outside, above or below — a region title drawn in its region, or in the strip the layout reserved above the plot'});

export const areaLiesBeside = Then('the {string} area of {widget} should lie to the {word} of the {string} area',
  (page: Page, a: string, target: ElementRef, side: string, b: string) => expectAreaRelation(page, target, a, side, b),
  {description: 'left or right — a vertical band title in the strip the layout reserved to the right of the plot'});

// --- the row a click made current -------------------------------------------------------------------

/* A click on a crowded canvas makes current whatever row the viewer hit-tests on top at that point,
   not necessarily the marker aimed at. What the click claims is that the row under the pointer — the
   viewer's own `hovered row` (from 1, 0 for none) — is the table's current row now. */
export const currentRowIsHovered = Then('the {string} reading of {widget} should be the current row', async (page: Page, name: string, target: ElementRef) => {
  await expect.poll(async () => {
    const reading = await v.readingOf(page, target, name);
    if (reading instanceof v.MissingReading)
      return String(reading);
    const current = await page.evaluate(() => (window as any).grok.shell.t?.currentRowIdx + 1);
    return Number(reading) > 0 && Number(reading) === current ? 'same' : `the ${name} is ${reading}, the current row is ${current}`;
  }, {message: `the ${name} of ${target.phrase} against the current row`}).toBe('same');
}, {description: 'a row reading counted from 1 (`hovered row`) names the table\'s current row, and is not 0'});

// --- result cards ---------------------------------------------------------------------------------

/* A search viewer (similarity, diversity) reports each result card as `card <row>`, the table row it
   shows (from 0), in the order the cards are laid out; which rows they are depends on the data, so a
   card is named by its place: "card 2 of <viewer>" is the second card drawn. */
async function nthCard(page: Page, target: ElementRef, n: number): Promise<{name: string; row: number}> {
  let names: string[] = [];
  // a search viewer lays its cards out again after a click: their order is read off a finished frame
  await settle(page, target);
  await expect.poll(async () => {
    names = Object.keys(await v.hitAreas(page, target)).filter((k) => /^card \d+$/.test(k));
    return names.length >= n;
  }, {message: `${target.phrase} showing ${n} result card(s)`, timeout: pollMs(10000)}).toBe(true);
  const name = names[n - 1];
  return {name, row: Number(name.slice('card '.length))};
}

const clickedCardRow = new WeakMap<Page, number>();

function rememberClickedCard(page: Page, row: number): void {
  if (!clickedCardRow.has(page))
    atFeatureEnd(page, async () => { clickedCardRow.delete(page); });
  clickedCardRow.set(page, row);
}

/* A click on the molecule drawing of a card makes the molecule current through `grok.shell.o`, which
   freezes the context panel for a second and drops a gear or a card clicked within it; a click on the
   card beside the drawing (its score, its margin) only moves the current row. */
export const clickNthCardBesideDrawing = When('user clicks on card {int} of {widget} beside its drawing', async (page: Page, n: number, target: ElementRef) => {
  const {name, row} = await nthCard(page, target, n);
  rememberClickedCard(page, row);
  const r = await v.hitArea(page, target, name, true);
  const point = await page.evaluate(([x, y, w, h]) => {
    const card = document.elementFromPoint(x + w / 2, y + h / 2)?.closest('[name^="card-"]');
    // from the bottom up, where the score and the properties sit under the drawing
    for (let dy = h - 2; dy > 1; dy -= 2) {
      for (const dx of [w / 2, w / 4, 3 * w / 4, 2, w - 2]) {
        const e = document.elementFromPoint(x + dx, y + dy);
        if (e && card?.contains(e) && e.tagName !== 'CANVAS' && !e.closest('.chem-canvas'))
          return {x: x + dx, y: y + dy};
      }
    }
    return null;
  }, [r.x, r.y, r.width, r.height]);
  if (!point)
    throw new Error(`${name} of ${target.phrase} has no point outside its drawing`);
  await page.mouse.click(point.x, point.y);
  await settle(page, target);
}, {tier: 'ui', description: 'the Nth result card, clicked on a point of the card that is not the molecule drawing (its score, its margin); its row is remembered'});

/* A click on a similarity card makes its row current, and the viewer then searches again around it,
   so the claim is made against the row the card showed when it was clicked. */
export const currentRowIsClickedCard = Then('the current row should be the row of the clicked card', async (page: Page) => {
  const row = clickedCardRow.get(page);
  if (row === undefined)
    throw new Error('no result card was clicked in this scenario');
  await expect.poll(() => page.evaluate(() => (window as any).grok.shell.t?.currentRowIdx), {message: `the current row against the clicked card (row ${row + 1})`}).toBe(row);
}, {description: 'the table row the last clicked result card showed is the current row'});

export const hoverNthCard = When('user hovers over card {int} of {widget}', async (page: Page, n: number, target: ElementRef) => {
  const {name} = await nthCard(page, target, n);
  const c = v.centerOf(await v.hitArea(page, target, name, true));
  await page.mouse.move(c.x, c.y);
}, {tier: 'ui', description: 'the pointer on the Nth result card, which shows the icons a card reveals on hover'});

// --- the grid's current cell -----------------------------------------------------------------------

/* A column far to the right is reached the way a user reaches it from the keyboard: the current cell
   walks there one arrow press at a time and the grid scrolls to keep it in view. */
export const walkToColumn = When('user moves the current cell of {widget} to the {string} column', async (page: Page, target: ElementRef, column: string) => {
  const steps = await v.onViewer(page, target, (root, column) => {
    const grid = (window as any).DG.Widget.find(root);
    const names: string[] = [];
    for (let i = 0; i < grid.columns.length; i++) {
      const c = grid.columns.byIndex(i);
      if (c.visible && c.column != null)
        names.push(c.name);
    }
    const to = names.indexOf(column);
    if (to < 0)
      throw new Error(`the grid shows no "${column}" column; it shows: ${names.join(', ')}`);
    return to - names.indexOf(grid.dataFrame.currentCol?.name);
  }, column) as number;
  for (let i = 0; i < Math.abs(steps); i++)
    await g.pressIn(page, target, steps > 0 ? 'ArrowRight' : 'ArrowLeft');
  await expect.poll(() => v.onViewer(page, target, (root) => (window as any).DG.Widget.find(root).dataFrame.currentCol?.name),
    {message: `the current column of ${target.phrase}`}).toBe(column);
  await settle(page, target);
}, {tier: 'ui', description: 'arrow presses in the grid from the current column; the grid scrolls the column into view'});

/* Where the grid is scrolled depends on the row a card or a search made current, so the cell is the
   first one of the column the grid shows, skipping the current row: a click must move the current cell. */
export const clickOtherCell = When('user clicks on a {string} cell of {widget} other than the current one', async (page: Page, column: string, target: ElementRef) => {
  await settle(page, target);
  const current = await v.onViewer(page, target, (root) => (window as any).DG.Widget.find(root).dataFrame.currentRowIdx + 1) as number;
  const re = new RegExp(`^cell (\\d+) of ${column.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}$`);
  const cells = Object.keys(await v.hitAreas(page, target)).filter((k) => re.test(k) && Number(re.exec(k)![1]) !== current);
  if (cells.length === 0)
    throw new Error(`${target.phrase} shows no "${column}" cell other than the current row's`);
  const c = v.centerOf(await v.hitArea(page, target, cells[0], true));
  await page.mouse.click(c.x, c.y);
  await settle(page, target);
}, {tier: 'ui', description: 'a click on the first cell of the column the grid shows that is not in the current row'});

// --- the dock around a viewer ----------------------------------------------------------------------

/* The border between a docked viewer and what is docked beside it is the dock manager's splitbar: a sibling of the
   container the viewer sits in, or of one of that container's ancestors. The step drags it and claims the viewer's
   size changed. */
async function dragDockBorder(page: Page, target: ElementRef, side: 'top' | 'right', px: number): Promise<void> {
  const top = side === 'top';
  const loc = await v.viewerLocator(page, target);
  const before = (await loc.boundingBox())!;
  const bar = await loc.evaluate((root, top) => {
    const rect = root.getBoundingClientRect();
    for (let e: Element | null = root; e != null; e = e.parentElement) {
      const sibling = (top ? e.previousElementSibling : e.nextElementSibling) as HTMLElement | null;
      if (sibling != null && sibling.classList.contains(top ? 'splitbar-horizontal' : 'splitbar-vertical')) {
        const r = sibling.getBoundingClientRect();
        if (Math.abs(top ? r.bottom - rect.top : r.left - rect.right) < 40)
          return {x: r.left, y: r.top, width: r.width, height: r.height};
      }
    }
    return null;
  }, top);
  if (bar == null)
    throw new Error(`${target.phrase} has no dock border on its ${side}: nothing is docked there`);
  guide.locatedArea(page, bar);
  const at = centreOf(bar);
  const [dx, dy] = top ? [0, -px] : [-px, 0];
  await page.mouse.move(at.x, at.y);
  await page.mouse.down();
  await page.mouse.move(at.x + dx / 2, at.y + dy / 2);
  await page.mouse.move(at.x + dx, at.y + dy);
  await page.mouse.up();
  const size = async () => {
    const box = await loc.boundingBox();
    return Math.round((top ? box?.height : box?.width) ?? 0);
  };
  const was = Math.round(top ? before.height : before.width);
  const message = `the ${top ? 'height' : 'width'} of ${target.phrase} after the drag (was ${was})`;
  await (top ? expect.poll(size, {message}).toBeGreaterThan(was + px / 2 - 1) : expect.poll(size, {message}).toBeLessThan(was - px / 2 + 1));
  await settle(page, target);
}

export const dragTopBorder = When('user drags the top border of {widget} by {int} pixels up', (page: Page, target: ElementRef, px: number) =>
  dragDockBorder(page, target, 'top', px),
  {tier: 'ui', description: 'the dock splitbar right above the viewer dragged up; the viewer is claimed taller by at least half the distance'});

export const dragRightBorder = When('user drags the right border of {widget} by {int} pixels left', (page: Page, target: ElementRef, px: number) =>
  dragDockBorder(page, target, 'right', px),
  {tier: 'ui', description: 'the dock splitbar right of the viewer dragged left; the viewer is claimed narrower by at least half the distance'});
