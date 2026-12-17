// setup goes through @datagrok-libraries/test's openers: they keep the provenance tags the UI would set
import {existsSync, mkdirSync, readFileSync, rmSync, writeFileSync} from 'node:fs';
import {tmpdir} from 'node:os';
import {dirname, join} from 'node:path';
import {type Locator, type Page, test} from '@playwright/test';
import {expect, pollMs} from '../../src/runtime/patience.js';
import {DatasetEntry, Given, Then, When} from '../../src/registry.js';
import {el, type ElementRef} from '../../src/runtime/args.js';
import {expectState, type State} from '../../src/runtime/assertions.js';
import {click, dblclick, drag, editorOf, setExpanded} from '../../src/runtime/gestures.js';
import {atFeatureEnd, atScenarioStop} from '../../src/runtime/harness.js';
import {hop, shellSimpleMode, silent} from '../../src/runtime/guide.js';
import {cssString, escapeRegExp, exactText, locate, locateActionable} from '../../src/runtime/locate.js';
import {armEvent, openContextMenuOf} from '../../src/runtime/viewer-menus.js';
import {pickMenuPath, settleAll} from '../../src/runtime/viewers.js';
import {RUN_SUFFIX, type SavedScript, deleteChatsOf, deleteLayoutsAtEnd, deletePictures, fixtureFamilies, isStaleFixture,
  pictureIdOf, rememberSavedScript, reportedServices, serverNow, serverRequests, serviceGap} from '../../src/runtime/server.js';
import {signInWithSession} from '../common/session.js';
import {taskBarFinished, watchTaskBar} from './events.js';

declare const grok: any;
declare const DG: any;

/** A file is read once per page and every feature gets a clone of it — the clone carries the
 * semantic types the first detection found, so the platform's detection on it skips the typed
 * columns — named as the file (readCsv names nothing) unless the step names it; a subset keeps
 * the first N rows. Opening a table starts semantic-type detection in the background (package
 * detectors, a few hundred ms on a molecule table); the platform reports its end on the global
 * event bus, and the step is over only then — otherwise that work lands on whatever step comes
 * next. */
async function openTable(page: Page, dataset: DatasetEntry, rows?: number, name?: string): Promise<void> {
  await page.evaluate(async ([p, r, n]) => {
    const w = window as any;
    if (!w.__bddDetected) {
      w.__bddDetected = [];
      w.grok.events.onEvent('ddt-semantic-type-detected').subscribe((a: any) => {
        w.__bddDetected = [...w.__bddDetected.slice(-19), a?.args?.dataFrame?.dart];
      });
    }
    w.__bddTables ??= {};
    // a file that is not a csv goes through the file handler its extension is registered for (sdf → Chem);
    // a .csv the comma parser reads as one tab-separated column goes through it too
    const read = async (path: string) => {
      if (!/\.(csv|tsv|txt)$/i.test(path))
        return grok.data.files.openTable(path);
      const df = await grok.dapi.files.readCsv(path);
      return df.columns.length === 1 && df.columns.names()[0].includes('\t') ? grok.data.files.openTable(path) : df;
    };
    const src = (w.__bddTables[p] ??= await read(p));
    const df = r !== null && r < src.rowCount ? src.clone(DG.BitSet.create(src.rowCount, (i: number) => i < r)) : src.clone();
    df.name = n ?? p.replace(/^.*\//, '').replace(/\.[^.]+$/, '');
    grok.shell.addTableView(df);
  }, [dataset.path, rows ?? null, name ?? null] as [string, number | null, string | null]);
  await page.locator('[name="viewer-Grid"]').first().waitFor();
  // resolved the moment the detection event lands, not on the next poll
  await page.evaluate(([timeout, what, handled]) => new Promise<void>((resolve, reject) => {
    const w = window as any;
    const df = w.grok.shell.tv?.dataFrame;
    const dart = df?.dart;
    // a file handler that types its own column (an sdf, a mol) fires no detection event, so such a
    // table that already carries a semantic type is as ready as one detection has run over
    if (w.__bddDetected.includes(dart) || (handled && (df?.columns?.toList() ?? []).some((c: any) => c.semType)))
      return resolve();
    const timer = setTimeout(() => { sub.unsubscribe(); reject(new Error(`${what}: semantic types were not detected (is auto-detection on?)`)); }, timeout);
    const sub = w.grok.events.onEvent('ddt-semantic-type-detected').subscribe((a: any) => {
      if (a?.args?.dataFrame?.dart !== dart)
        return;
      clearTimeout(timer);
      sub.unsubscribe();
      resolve();
    });
  }), [pollMs(60000), dataset.name, !/\.(csv|tsv|txt)$/i.test(dataset.path)] as [number, string, boolean]);
  // a second after the grid is created the view makes row 0 of its first column current when no row
  // is, and every viewer repaints its marker mid-feature; done here, the same cell, the view's timer
  // skips it — and a "current column" claim does not depend on which of the two got there first
  await page.evaluate(() => {
    const tv = (window as any).grok.shell.tv;
    const df = tv?.dataFrame;
    if (!df || df.currentRowIdx !== -1 || df.rowCount === 0)
      return;
    const first = tv.grid?.columns.byIndex(1)?.column ?? df.columns.byIndex(0);
    df.currentCell = df.cell(0, first.name);
  });
  // a semantic type whose renderer a package brings loads that package first (Chem, seconds on a fresh page) and then
  // resizes the rows: a cell aimed at before that lands a row off
  await page.waitForFunction(() => !(window as any).grok.shell.tv?.grid?.isRenderPending, null, {timeout: pollMs(60000)});
}

export const openDataset = Given('user opens {dataset} dataset', (page: Page, dataset: DatasetEntry) => openTable(page, dataset),
  {tier: 'api', description: 'OpenFile through the JS API — provenance as in the UI; done when semantic types are detected and the grid has its renderers and row heights, with row 0 current as the view would make it a second later'});

export const openDatasetRows = Given('user opens {dataset} dataset keeping the first {int} rows', (page: Page, dataset: DatasetEntry, rows: number) =>
  openTable(page, dataset, rows), {tier: 'api', description: 'a clone with the first N rows, named as the file — for a feature whose commands cost a call per row'});

export const openDatasetRowsAs = Given('user opens {dataset} dataset keeping the first {int} rows as {string}', (page: Page, dataset: DatasetEntry, rows: number, name: string) =>
  openTable(page, dataset, rows, name), {tier: 'api', description: 'the same, with the table named — what "table {string} should …" and "switches to the {string} table view" then use'});

export const switchTableView = Given('user switches to (the ){string} table view', async (page: Page, name: string) => {
  await page.evaluate((n) => {
    const grok = (window as any).grok;
    const views = Array.from(grok.shell.tableViews) as any[];
    const view = views.find((x) => String(x.dataFrame?.name).toLowerCase() === n.toLowerCase());
    if (!view)
      throw new Error(`no table view for "${n}"; open: ${views.map((x) => x.dataFrame?.name).join(', ')}`);
    grok.shell.v = view;
  }, name);
  await page.waitForFunction((n) => (window as any).grok.shell.tv?.dataFrame?.name?.toLowerCase() === n.toLowerCase(), name);
}, {tier: 'api', description: 'by table name — the view of a dataset opened earlier in the scenario'});

export const switchView = Given('user switches to (the ){string} view', async (page: Page, name: string) => {
  await page.evaluate((n) => {
    const grok = (window as any).grok;
    const views = Array.from(grok.shell.views) as any[];
    const view = views.find((x) => String(x.name).toLowerCase() === n.toLowerCase());
    if (!view)
      throw new Error(`no "${n}" view; open: ${views.map((x) => x.name).join(', ')}`);
    grok.shell.v = view;
  }, name);
  await page.waitForFunction((n) => String((window as any).grok.shell.v?.name).toLowerCase() === n.toLowerCase(), name);
}, {tier: 'api', description: 'any open view by its name (an app view, Home) — the view tabs are hidden in the simple mode a bdd page runs in, so a click on one is not a step'});

/* A full shell ("simple mode is off") shows the view tabs, and a feature there brings a view to front
   the way a person does: its tab, named after the view. A right-click on the tab opens the view's own
   menu (View, Table, Dashboard). The tabs of a tabbed dock panel carry the same kind of name, so the
   last visible one is taken — the view strip comes after them in the page. */
const viewTab = (page: Page, name: string) => page.locator(`[name="view-handle: ${cssString(name)}"]`).filter({visible: true}).last();

export const clickViewTab = When('user clicks on the tab of the {string} view', async (page: Page, name: string) => {
  const tab = viewTab(page, name);
  await expect(tab, `the tab of the "${name}" view`).toBeVisible({timeout: pollMs(5000)});
  await tab.click();
  await page.waitForFunction((n) => String(grok.shell.v?.name) === n, name, {timeout: pollMs(5000)});
  await settleAll(page);
}, {tier: 'ui', description: 'the view\'s tab in the tab strip of a full shell; done when that view is in front and its viewers have settled'});

export const pickViewTabMenu = When('user picks {string} from the context menu of the current view tab', async (page: Page, path: string) => {
  const name = await page.evaluate(() => String(grok.shell.v?.name ?? ''));
  const tab = viewTab(page, name);
  await expect(tab, `the tab of the current view "${name}"`).toBeVisible({timeout: pollMs(5000)});
  await tab.click({button: 'right'});
  await pickMenuPath(page, path);
}, {tier: 'ui', description: 'right-clicks the tab of the view in front and picks the path in the menu it opens'});

export const viewTabsInOrder = Then('the view tabs should be in the order {string}', async (page: Page, names: string) => {
  const want = names.split(',').map((n) => n.trim());
  if (await page.evaluate(() => grok.shell.windows.simpleMode))
    throw new Error('the view tabs are hidden in simple mode: "simple mode is off" comes first');
  await expect.poll(() => page.evaluate((w) => [...document.querySelectorAll('.tab-handle[name^="view-handle: "]')]
    .filter((t) => t.getClientRects().length > 0)
    .map((t) => t.getAttribute('name')!.slice('view-handle: '.length))
    .filter((n) => w.includes(n)), want), {message: 'the views\' tabs, left to right'}).toEqual(want);
}, {tier: 'ui', description: 'the order of those views\' tabs in the tab strip of a full shell, left to right; the tabs of other views (Home, Browse) are not counted'});

/* --- views docked around each other ----------------------------------------------------------------
   A view is a tab of the document manager, a panel docked beside it (a title bar, no tab) or a floating
   window. Dragging a view by its tab (or title bar) undocks it at once and shows dock-spawn's compass over
   the panel under the pointer; its side items dock the view on that side of the panel, and a drop clear of
   every wheel item leaves it floating. A view's box is the panel it is docked in: the document manager
   for its tabs, shown or not. Shares are claimed with a tolerance, never in pixels. */
type Box = {x: number; y: number; width: number; height: number};

type ViewBox = Box & {floating: boolean};

/** The box, or why there is none (the view is not open, not on screen) — a reason a poll keeps reading past. */
function readViewBox(page: Page, name: string): Promise<ViewBox | string> {
  return page.evaluate((n) => {
    const views = Array.from(grok.shell.views) as any[];
    const view = views.find((v) => v.name === n);
    if (!view)
      return `no "${n}" view is open; open: ${views.map((v) => v.name).join(', ')}`;
    const root = view.root as HTMLElement;
    const floating = root.closest('.dialog-floating');
    const host = floating ?? root.closest('.panel-base') ?? root.closest('.document-manager') ??
      Array.from(document.querySelectorAll('.document-manager .tab-handle'))
        .find((t) => t.getAttribute('name') === `view-handle: ${n}` && !t.closest('.grok-view'))?.closest('.document-manager');
    const r = host?.getBoundingClientRect();
    return r && r.width > 0 ? {x: r.x, y: r.y, width: r.width, height: r.height, floating: floating != null} : `the "${n}" view is not on screen`;
  }, name);
}

async function viewBox(page: Page, name: string): Promise<ViewBox> {
  const box = await readViewBox(page, name);
  if (typeof box === 'string')
    throw new Error(box);
  return box;
}

const floatingOf = async (page: Page, name: string): Promise<boolean | string> => {
  const box = await readViewBox(page, name);
  return typeof box === 'string' ? box : box.floating;
};

/** What a person grabs to move a view: its tab, else the title bar of the panel it is docked in. */
async function viewGrip(page: Page, name: string): Promise<Locator> {
  // a table view keeps a tab strip of its own (its viewers), whose tab can carry the view's name
  const tab = page.locator(`.tab-handle[name="view-handle: ${cssString(name)}"]:not(.grok-view .tab-handle)`).filter({visible: true});
  if (await tab.count() > 0)
    return tab.first();
  const index = await page.evaluate((n) => {
    const view = (Array.from(grok.shell.views) as any[]).find((v) => v.name === n);
    const panel = (view?.root as HTMLElement | undefined)?.closest('.panel-base');
    return panel ? Array.from(document.querySelectorAll('.panel-base')).indexOf(panel) : -1;
  }, name);
  if (index < 0)
    throw new Error(`the "${name}" view has neither a tab nor a title bar to grab`);
  return page.locator('.panel-base').nth(index).locator('.panel-titlebar').first();
}

async function startViewDrag(page: Page, name: string): Promise<void> {
  const grip = await viewGrip(page, name);
  await expect(grip, `the tab of the "${name}" view`).toBeVisible({timeout: pollMs(5000)});
  const g = (await grip.boundingBox())!;
  const start = {x: g.x + Math.min(30, g.width / 2), y: g.y + g.height / 2};
  await page.mouse.move(start.x, start.y);
  await page.mouse.down();
  await page.mouse.move(start.x + 10, start.y + 40, {steps: 4});
}

const COMPASS_SIDES: Record<string, string> = {left: 'left', right: 'right', top: 'top', bottom: 'down'};

export const dockViewBeside = When('user drags the tab of the {string} view to the {word} side of the {string} view',
  async (page: Page, name: string, side: string, other: string) => {
    const wheelSide = COMPASS_SIDES[side];
    if (!wheelSide)
      throw new Error(`a view docks to the left, right, top or bottom side — not "${side}"`);
    const target = await viewBox(page, other);
    await startViewDrag(page, name);
    const item = page.locator(`.dock-wheel-base:has(.dock-wheel-fill) .dock-wheel-item.dock-wheel-${wheelSide}`).filter({visible: true}).first();
    try {
      await page.mouse.move(target.x + target.width / 2, target.y + target.height / 2, {steps: 10});
      await item.waitFor({timeout: pollMs(5000)}).catch(() => {
        throw new Error(`dragging the "${name}" view over the "${other}" view showed no dock compass`);
      });
      const b = (await item.boundingBox())!;
      const aim = {x: b.x + b.width / 2, y: b.y + b.height / 2};
      await page.mouse.move(aim.x, aim.y, {steps: 6});
      // the wheel items keep their hover class from the last drop: what is under the pointer tells
      await expect.poll(() => page.evaluate((p) => document.elementFromPoint(p.x, p.y)?.closest('.dock-wheel-item')?.className ?? 'none', aim),
        {message: `the "${side}" item of the dock compass under the pointer`, timeout: pollMs(3000)}).toContain(`dock-wheel-${wheelSide} `);
    }
    finally {
      await page.mouse.up();
    }
    await expect.poll(() => floatingOf(page, name), {message: `the "${name}" view docked, not floating`}).toBe(false);
    await settleAll(page);
  }, {tier: 'ui', description: 'drags the view by its tab (or title bar) onto that side item of the dock compass shown over the other view\'s panel (the document manager for a tab)'});

export const floatView = When('user drags the tab of the {string} view out to float', async (page: Page, name: string) => {
  const area = await viewBox(page, name);
  await startViewDrag(page, name);
  try {
    // a third of the way into the panel: clear of the compass in its middle and of the edge items
    const drop = {x: area.x + area.width / 3, y: area.y + area.height / 3};
    await page.mouse.move(drop.x, drop.y, {steps: 10});
    // the wheel items keep their hover class from the last drop: what is under the pointer tells
    expect(await page.evaluate((p) => document.elementFromPoint(p.x, p.y)?.closest('.dock-wheel-item')?.className ?? 'none', drop),
      'the dock wheel item under the pointer').toBe('none');
  }
  finally {
    await page.mouse.up();
  }
  await expect.poll(() => floatingOf(page, name), {message: `the "${name}" view floating`}).toBe(true);
}, {tier: 'ui', description: 'drags the view by its tab a third of the way into its panel, clear of every dock wheel item, and drops it there: the view floats in a window of its own'});

export const viewFloating = Then('the {string} view should be floating', async (page: Page, name: string) => {
  await expect.poll(() => floatingOf(page, name), {message: `whether the "${name}" view floats in a window of its own`}).toBe(true);
});

export const viewNotFloating = Then('the {string} view should not be floating', async (page: Page, name: string) => {
  await expect.poll(() => floatingOf(page, name), {message: `whether the "${name}" view floats in a window of its own`}).toBe(false);
});

const shareOfWindow = (page: Page, box: Box) => page.evaluate((b) =>
  [b.x / innerWidth, b.y / innerHeight, b.width / innerWidth, b.height / innerHeight], box);

const rememberedFloats = new WeakMap<Page, Map<string, number[]>>();

export const rememberFloat = When('user remembers where the {string} view floats', async (page: Page, name: string) => {
  const box = await viewBox(page, name);
  if (!box.floating)
    throw new Error(`the "${name}" view does not float`);
  const floats = rememberedFloats.get(page) ?? new Map<string, number[]>();
  floats.set(name, await shareOfWindow(page, box));
  rememberedFloats.set(page, floats);
}, {description: 'its window\'s place and size as shares of the browser window'});

export const floatsAsRemembered = Then('the {string} view should float where it was remembered', async (page: Page, name: string) => {
  const was = rememberedFloats.get(page)?.get(name);
  if (!was)
    throw new Error(`where the "${name}" view floats was not remembered`);
  let now: number[] = [];
  await expect.poll(async () => {
    const box = await readViewBox(page, name);
    now = typeof box !== 'string' && box.floating ? await shareOfWindow(page, box) : [];
    return now.length > 0 && now.every((s, i) => Math.abs(s - was[i]) <= 0.02);
  }, {message: `the "${name}" view floating at ${was.map((s) => s.toFixed(2))} of the window (x, y, width, height)`}).toBe(true).catch(() => {
    throw new Error(`the "${name}" view floats at ${now.map((s) => s.toFixed(2)).join(', ') || 'no window'}; it floated at ${was.map((s) => s.toFixed(2)).join(', ')} (x, y, width, height as shares of the window)`);
  });
}, {description: 'its window\'s place and size, as shares of the browser window, within 2% of the remembered ones'});

const DOCK_SLACK = 8;

function besideOf(a: Box, b: Box, where: string): boolean {
  const near = (p: number, q: number) => Math.abs(p - q) <= DOCK_SLACK;
  switch (where) {
  case 'right-of': return near(a.x, b.x + b.width) && a.y < b.y + b.height && b.y < a.y + a.height;
  case 'left-of': return near(a.x + a.width, b.x) && a.y < b.y + b.height && b.y < a.y + a.height;
  case 'below': return near(a.y, b.y + b.height) && a.x < b.x + b.width && b.x < a.x + a.width;
  case 'above': return near(a.y + a.height, b.y) && a.x < b.x + b.width && b.x < a.x + a.width;
  default: throw new Error(`a view is docked right-of, left-of, below or above another — not "${where}"`);
  }
}

const describeBox = (name: string, b: Box) => `"${name}" ${Math.round(b.x)},${Math.round(b.y)} ${Math.round(b.width)}x${Math.round(b.height)}`;

export const viewDockedBeside = Then('the {string} view should be docked {word} the {string} view', async (page: Page, name: string, where: string, other: string) => {
  let why = '';
  await expect.poll(async () => {
    const [a, b] = [await readViewBox(page, name), await readViewBox(page, other)];
    if (typeof a === 'string' || typeof b === 'string') {
      why = [a, b].filter((x) => typeof x === 'string').join('; ');
      return false;
    }
    why = `${describeBox(name, a)}${a.floating ? ' (floating)' : ''}; ${describeBox(other, b)}`;
    return !a.floating && !b.floating && besideOf(a, b, where);
  }, {message: `the "${name}" view docked ${where} the "${other}" view`}).toBe(true).catch(() => {
    throw new Error(`the "${name}" view is not docked ${where} the "${other}" view: ${why}`);
  });
}, {description: 'right-of / left-of: their panels touch side by side and overlap in height; below / above: they touch one over the other and overlap in width (8 px slack for the splitter)'});

export const viewSpansPair = Then('the {string} view should span the {string} and {string} views', async (page: Page, name: string, first: string, second: string) => {
  let why = '';
  await expect.poll(async () => {
    const boxes = [await readViewBox(page, name), await readViewBox(page, first), await readViewBox(page, second)];
    const missing = boxes.filter((b): b is string => typeof b === 'string');
    if (missing.length > 0) {
      why = missing.join('; ');
      return false;
    }
    const [a, f, s] = boxes as ViewBox[];
    why = `${describeBox(name, a)}; ${describeBox(first, f)}; ${describeBox(second, s)}`;
    const left = Math.min(f.x, s.x);
    const right = Math.max(f.x + f.width, s.x + s.width);
    return !a.floating && Math.abs(a.x - left) <= DOCK_SLACK && Math.abs(a.x + a.width - right) <= DOCK_SLACK;
  }, {message: `the "${name}" view spanning the "${first}" and "${second}" views`}).toBe(true).catch(() => {
    throw new Error(`the "${name}" view does not span exactly the "${first}" and "${second}" views: ${why}`);
  });
}, {description: 'its panel starts where the leftmost of the two starts and ends where the rightmost ends (8 px slack): docked across those two views and no side panel'});

type Axis = 'width' | 'height';

function axisOf(word: string): Axis {
  if (word !== 'width' && word !== 'height')
    throw new Error(`a share is of the width or the height — not "${word}"`);
  return word;
}

const shareOf = (a: Box, b: Box, axis: Axis) => a[axis] / (a[axis] + b[axis]);

export const viewTakesShare = Then('the {string} view should take about {int}% of the {word} it shares with the {string} view',
  async (page: Page, name: string, percent: number, word: string, other: string) => {
    const axis = axisOf(word);
    let why = '';
    await expect.poll(async () => {
      const [a, b] = [await readViewBox(page, name), await readViewBox(page, other)];
      if (typeof a === 'string' || typeof b === 'string') {
        why = [a, b].filter((x) => typeof x === 'string').join('; ');
        return false;
      }
      const share = shareOf(a, b, axis);
      why = `it takes ${Math.round(share * 100)}%`;
      return Math.abs(share * 100 - percent) <= 5;
    }, {message: `the "${name}" view's share of the ${axis}`}).toBe(true).catch(() => {
      throw new Error(`the "${name}" view does not take about ${percent}% of the ${axis} it shares with the "${other}" view: ${why}`);
    });
  }, {description: 'its panel\'s width (height) over the two panels\' together, within 5 percentage points'});

export const resizeViewShare = When('user resizes the {string} view to {int}% of the {word} it shares with the {string} view',
  async (page: Page, name: string, percent: number, word: string, other: string) => {
    const axis = axisOf(word);
    const [a, b] = [await viewBox(page, name), await viewBox(page, other)];
    const pos = axis === 'width' ? 'x' : 'y';
    const first = a[pos] < b[pos];
    const lead = first ? a : b;
    const trail = first ? b : a;
    const bar = await page.evaluate(([cls, from, to, horizontal]) => {
      const bars = Array.from(document.querySelectorAll(`.${cls}`)).map((e) => e.getBoundingClientRect()).filter((r) => r.width > 0 && r.height > 0);
      const hit = bars.find((r) => horizontal ?
        r.x >= from - 8 && r.x + r.width <= to + 8 :
        r.y >= from - 8 && r.y + r.height <= to + 8);
      return hit ? {x: hit.x, y: hit.y, width: hit.width, height: hit.height} : null;
    }, [axis === 'width' ? 'splitbar-vertical' : 'splitbar-horizontal', lead[pos] + lead[axis], trail[pos], axis === 'width'] as [string, number, number, boolean]);
    if (!bar)
      throw new Error(`no splitter between the "${name}" and the "${other}" views: ${describeBox(name, a)}; ${describeBox(other, b)}`);
    const total = a[axis] + b[axis];
    const target = first ? lead[pos] + total * percent / 100 : trail[pos] + trail[axis] - total * percent / 100;
    const centre = {x: bar.x + bar.width / 2, y: bar.y + bar.height / 2};
    // the drag starts on the part of the bar both panels border
    const along = axis === 'width' ? Math.max(a.y, b.y, bar.y) + 20 : Math.max(a.x, b.x, bar.x) + 20;
    const grip = axis === 'width' ? {x: centre.x, y: along} : {x: along, y: centre.y};
    await page.mouse.move(grip.x, grip.y);
    await page.mouse.down();
    await page.mouse.move(axis === 'width' ? target : grip.x, axis === 'width' ? grip.y : target, {steps: 10});
    await page.mouse.up();
    await viewTakesShare(page, name, percent, word, other);
    await settleAll(page);
  }, {tier: 'ui', description: 'drags the splitter between the two panels until the view takes that share of their width (height) together; done when it does, within 5 points'});

export const switchToLastView = When('user switches to the last table view of {string}', async (page: Page, table: string) => {
  const name = await page.evaluate((t) => {
    const views = (Array.from(grok.shell.tableViews) as any[]).filter((v) => v.dataFrame?.name === t);
    if (views.length === 0)
      throw new Error(`no table view of "${t}" is open`);
    const last = views[views.length - 1];
    grok.shell.v = last;
    return String(last.name);
  }, table);
  await page.waitForFunction((n) => String(grok.shell.v?.name) === n, name);
  await settleAll(page);
}, {tier: 'api', description: 'of the views a project holds over one table, the one opened last, made current'});

export const closeAllViews = When('user closes all views', async (page: Page) => {
  await page.evaluate(() => { grok.shell.closeAll(); });
  await page.waitForFunction(() => grok.shell.v?.type === 'datagrok');
}, {tier: 'api', description: 'grok.shell.closeAll — tables, views and viewers gone, the Home view current'});

/** A project of these names, or of their families and older than an hour, is what a run that never
 * reached its feature end left behind: it goes, with the tables and the views it holds. One listing
 * without children serves every name — with them the complete listing takes minutes on dev.
 * `own` keeps to the running user's projects, for a name other users have too. */
async function deleteLeftoverProjects(page: Page, names: string[], own = false): Promise<void> {
  const families = fixtureFamilies(names);
  const owner = own ? await currentOwner(page) : undefined;
  const leftovers = async () => (await serverEntities(page, 'projects', '', false, own)).filter((project) => (!owner || ownedBy(project, owner)) &&
    (names.some((name) => [project.name, project.friendlyName].includes(name)) || isStaleFixture(project, families)));
  const pictures = new Set<string>();
  for (const leftover of await leftovers()) {
    const picture = await page.evaluate(async (id) => {
      // find types the children (TableInfo, ViewInfo); a listing's include('children') leaves them plain entities
      const project = await grok.dapi.projects.find(id);
      if (!project)
        return null;
      for (const child of project.children) {
        const source = child instanceof DG.TableInfo ? grok.dapi.tables : child instanceof DG.ViewInfo ? grok.dapi.views : null;
        if (source)
          await source.delete(child);
      }
      await grok.dapi.projects.delete(project);
      return String(project.pictureUrl ?? '');
    }, leftover.id);
    const pictureId = pictureIdOf(picture);
    if (pictureId)
      pictures.add(pictureId);
  }
  await expect.poll(async () => (await leftovers()).map((p) => p.friendlyName || p.name),
    {message: `projects still on the server under ${names.join(', ')}`, timeout: pollMs(30000)}).toEqual([]);
  await deletePictures(page, [...pictures]);
}

/** The project's tables are uploaded and every view saved with its layout, as the ribbon's Save
 * dialog does it; a plain view info would drop the viewport. Deleted when the feature ends, and
 * whatever an earlier run left under the name goes first. */
async function saveProject(page: Page, name: string, everyView: boolean): Promise<void> {
  await deleteLeftoverProjects(page, [name]);
  const ids: {project: string; tables: string[]; views: string[]} = await page.evaluate(async ([n, every]) => {
    try {
      const project = DG.Project.create();
      project.name = n;
      // as the Save dialog names it: the server's name filter misses a project listed under a
      // friendly name derived from the name ("Radar Reopen…")
      project.friendlyName = n;
      const tables: string[] = [];
      const views: string[] = [];
      for (const tv of every ? Array.from(grok.shell.tableViews) as any[] : [grok.shell.tv]) {
        const tableInfo = tv.dataFrame.getTableInfo();
        const viewInfo = DG.ViewInfo.fromJson(tv.saveLayout({saveWithData: true}).toJson());
        project.addChild(tableInfo);
        project.addChild(viewInfo);
        await grok.dapi.tables.uploadDataFrame(tv.dataFrame);
        await grok.dapi.tables.save(tableInfo);
        await grok.dapi.views.save(viewInfo);
        tables.push(String(tableInfo.id));
        views.push(String(viewInfo.id));
      }
      await grok.dapi.projects.save(project);
      const w = window as any;
      w.__bddProjects = {...(w.__bddProjects ?? {}), [n]: String(project.id)};
      return {project: String(project.id), tables, views};
    }
    catch (error) {
      // a Dart exception thrown as is reaches Playwright as an object graph it cannot serialize
      throw new Error(`saving the project "${n}": ${(error as any)?.message ?? String(error)}`);
    }
  }, [name, everyView] as [string, boolean]);
  atFeatureEnd(page, async () => {
    await page.evaluate(async (i) => {
      for (const [source, entityIds] of [[grok.dapi.projects, [i.project]], [grok.dapi.views, i.views], [grok.dapi.tables, i.tables]] as [any, string[]][]) {
        for (const id of entityIds) {
          const e = await source.find(id).catch(() => null);
          if (e)
            await source.delete(e);
        }
      }
    }, ids);
    await expect.poll(() => page.evaluate(async (id) => (await grok.dapi.projects.find(id)) != null, ids.project),
      {message: `the project "${name}" still on the server`, timeout: pollMs(30000)}).toBe(false);
  });
}

export const noProjectOnServer = Given('no project named {string} is on the server', async (page: Page, name: string) => {
  silent(page);
  const cleanup = () => deleteLeftoverProjects(page, namesOf(name));
  atFeatureEnd(page, cleanup);
  await cleanup();
}, {tier: 'api', description: 'deletes the projects an earlier run left under those names (comma-separated; with their tables and views), and again when the feature ends — for a save made through the Save dialog'});

export const taggedProjectOnServer = Given('a project named {string} tagged {string} is on the server', async (page: Page, name: string, tag: string) => {
  const cleanup = () => deleteLeftoverProjects(page, [name]);
  atFeatureEnd(page, cleanup);
  await cleanup();
  await page.evaluate(async ([n, t]) => {
    const project = DG.Project.create();
    project.name = n;
    // a friendly name derived from a mixed-case name ("BD D- Grokky-…") hides the project from the name filter
    project.friendlyName = n;
    project.tag(t);
    await grok.dapi.projects.save(project);
  }, [name, tag] as [string, string]);
  await expectNamedCount(page, 'projects', 'projects', name, 1);
}, {tier: 'api', description: 'an empty project saved through the JS API with that entity tag, which a "#tag" search finds; an earlier one of the name goes first, and it is deleted at feature end'});

/** A tag added in the Details pane is saved after the pane shows it: a "#tag" search sent before then finds nothing.
 * The project is found in the complete listing (a name filter on projects finds nothing) and read whole by its id: a
 * listed project carries no tags. */
async function projectTagReader(page: Page, name: string, tag: string): Promise<() => Promise<boolean>> {
  const found = (await serverEntities(page, 'projects', '', false)).filter((p) => p.name === name || p.friendlyName === name);
  expect(found.length, `projects named "${name}" on the server`).toBe(1);
  return () => page.evaluate(async ([id, t]) => (await grok.dapi.projects.find(id)).hasTag(t), [found[0].id, tag] as [string, string]);
}

export const projectTaggedOnServer = Then('the project named {string} should be tagged {string} on the server', async (page: Page, name: string, tag: string) => {
  await expect.poll(await projectTagReader(page, name, tag),
    {message: `whether the project "${name}" carries the tag "${tag}" on the server`}).toBe(true);
}, {tier: 'api', description: 'the entity tag as the server keeps it, which a "#tag" search of the gallery finds'});

export const projectNotTaggedOnServer = Then('the project named {string} should not be tagged {string} on the server', async (page: Page, name: string, tag: string) => {
  expect(await (await projectTagReader(page, name, tag))(), `whether the project "${name}" carries the tag "${tag}" on the server`).toBe(false);
}, {tier: 'api', description: 'one read of the server, made after the claim that the save ended (its error balloon): a grant with no edit right did not tag'});

/* The "user's own" cleanups are for names a feature does not choose — a tutorial dictates them, and
   people who took it by hand saved theirs under the same names: those of other users stay. */
export const ownProjectGone = Given('the user\'s own project {string} is removed now and at feature end', async (page: Page, name: string) => {
  silent(page);
  const cleanup = () => deleteLeftoverProjects(page, [name], true);
  atFeatureEnd(page, cleanup);
  await cleanup();
}, {tier: 'api', description: 'the running user\'s projects of that name go now and at feature end, with their tables, views and pictures; other users\' and packages\' stay'});

export const projectsOnServer = Then('{int} project(s) named {string} should be on the server', (page: Page, count: number, name: string) =>
  expectNamedCount(page, 'projects', 'projects', name, count),
{tier: 'api', description: 'what the server holds, not what the dialog said; comma-separated names are counted together, from one listing'});

export const saveAsProject = When('user saves the current view as project {string}', (page: Page, name: string) =>
  saveProject(page, name, false),
{tier: 'api', description: 'the current table view as a project on the server, removed again when the feature ends'});

export const saveAllAsProject = When('user saves all open table views as project {string}', (page: Page, name: string) =>
  saveProject(page, name, true),
{tier: 'api', description: 'every open table view in one project, as the ribbon\'s Save does — for a project that has to hold more than the current table'});

/** `untilOpened`: resolves once the platform says the project has opened (its views added), table view or not. */
const openNamedProject = (page: Page, name: string, untilOpened: boolean): Promise<void> => page.evaluate(async ([n, wait]) => {
  const id = ((window as any).__bddProjects ?? {})[n];
  const p = id ? await grok.dapi.projects.find(id) :
    await grok.dapi.projects.filter(`friendlyName = ${JSON.stringify(n)} or name = ${JSON.stringify(n)}`).first();
  if (!p)
    throw new Error(`no project "${n}" on the server`);
  let sub: {unsubscribe(): void} | undefined;
  const opened = new Promise<void>((resolve) => { sub = grok.events.onProjectOpened.subscribe(() => resolve()); });
  try {
    await p.open();
    if (wait)
      await opened;
  }
  finally {
    sub?.unsubscribe();
  }
}, [name, untilOpened] as [string, boolean]);

export const openProjectViews = When('user opens the {string} project and waits until it has opened', (page: Page, name: string) =>
  openNamedProject(page, name, true),
{tier: 'api', description: 'the project as `user opens the {string} project` finds it; done on grok.events.onProjectOpened, for a project whose current view is not a table view'});

export const openProject = When('user opens the {string} project', async (page: Page, name: string) => {
  await openNamedProject(page, name, false);
  // a project with data sync reads its sources again before its first table view shows
  await page.waitForFunction(() => grok.shell.tv?.dataFrame != null, null, {timeout: pollMs(120000)});
}, {tier: 'api', description: 'the project this feature saved under that name, else the server\'s by name or friendly name; done when a table view is current'});

/** The same, awaited to the rows: a project whose table the save uploaded opens its view first and
 * fills it afterwards, which on a loaded stand is well past the budget of the step above. */
export const openProjectWithTable = When('user opens the {string} project and waits for its table', async (page: Page, name: string) => {
  await openProject(page, name);
  await expect.poll(() => page.evaluate(() => grok.shell.tv?.dataFrame?.rowCount ?? -1),
    {message: `the rows of the table the "${name}" project opened`, timeout: pollMs(120000)}).toBeGreaterThan(0);
  await settleAll(page);
}, {tier: 'api', description: 'opens the project and is done when its table view holds rows and its viewers have settled'});

/** How the server keeps a table of a project: "sync: <creation script>" when opening the project
 * re-runs the script (the Save dialog's Data sync), "snapshot" when it loads the uploaded data. */
async function savedTableMode(page: Page, project: string, table: string): Promise<string> {
  return page.evaluate(async ([p, t]) => {
    const filter = `friendlyName = ${JSON.stringify(p)} or name = ${JSON.stringify(p)}`;
    const listed = await grok.dapi.projects.filter(filter).first();
    if (!listed)
      return `no project "${p}" on the server`;
    const found = await grok.dapi.projects.find(listed.id);
    const infos = found.children.filter((c: any) => c instanceof DG.TableInfo);
    const info = infos.find((c: any) => c.friendlyName === t || c.name === t);
    if (!info)
      return `the project holds no "${t}" table; it holds: ${infos.map((c: any) => c.friendlyName).join(', ') || 'none'}`;
    const tags = (await grok.dapi.tables.find(info.id)).tags;
    return tags['.data-sync'] === 'sync' ? `sync: ${tags['.script'] ?? ''}` : 'snapshot';
  }, [project, table]);
}

export const savedWithDataSync = Then('the {string} table of the {string} project should be saved with data sync', async (page: Page, table: string, project: string) => {
  await expect.poll(() => savedTableMode(page, project, table),
    {message: `how the server keeps the "${table}" table of the "${project}" project`, timeout: pollMs(30000)}).toMatch(/^sync: \S/);
}, {tier: 'api', description: 'the table carries the data-sync flag and a creation script on the server, so opening the project re-runs it'});

export const savedAsSnapshot = Then('the {string} table of the {string} project should be saved as a snapshot', async (page: Page, table: string, project: string) => {
  await expect.poll(() => savedTableMode(page, project, table),
    {message: `how the server keeps the "${table}" table of the "${project}" project`, timeout: pollMs(30000)}).toBe('snapshot');
}, {tier: 'api', description: 'the table has no data-sync flag on the server, so opening the project loads the uploaded data'});

/** `TableInfo.execDataSync` marks the frame it rebuilt from the creation script; a frame loaded from
 * the uploaded data carries no mark. */
export const reloadedByDataSync = Then('the table should have been reloaded by data sync', async (page: Page) => {
  await expect.poll(() => page.evaluate(() => grok.shell.tv?.dataFrame?.getTag('.data-sync') ?? 'no mark'),
    {message: 'the data-sync mark of the current table', timeout: pollMs(30000)}).toBe('success');
});

export const loadedAsSnapshot = Then('the table should have been loaded as a snapshot', async (page: Page) => {
  expect(await page.evaluate(() => grok.shell.tv?.dataFrame?.getTag('.data-sync') ?? 'no mark'),
    'the data-sync mark of the current table').toBe('no mark');
});

export const projectLinks = Then('the {string} project on the server should link {string}', async (page: Page, name: string, links: string) => {
  const want = links.split(/\s*;\s*/).filter(Boolean).sort();
  await expect.poll(() => page.evaluate(async (n) => {
    const found = await grok.dapi.projects.filter(`friendlyName = ${JSON.stringify(n)}`).list();
    if (found.length !== 1)
      return [`${found.length} projects named "${n}"`];
    const project = await grok.dapi.projects.find(found[0].id);
    return ((project.options?.['table links'] ?? []) as any[])
      .map((l) => `${l.table1Name} -> ${l.table2Name} by ${l.keyColumns1.join(', ')} = ${l.keyColumns2.join(', ')} as ${l.linkTypes.join(', ')}`).sort();
  }, name), {message: `the table links the project "${name}" holds on the server`}).toEqual(want);
}, {tier: 'api', description: 'the links stored in the saved project, "A -> B by keys = keys as type", ";"-separated in any order'});

/* --- the ribbon's Save project dialog --------------------------------------------------------------
   The ribbon's Save opens the dialog over every table view of the workspace; each table row carries its
   own Data sync switch, a row scrolled out of the dialog's list included, and OK uploads the project and
   says so in the task bar. */
const saveDialog = (page: Page) => page.locator('[name="dialog-Save-project"]').filter({visible: true});

export const openSaveDialog = When('user opens the Save project dialog from the ribbon', async (page: Page) => {
  // views docked side by side each show their ribbon: the Save of the view in front is the one
  const saves = page.locator('[name="button-Save"]').filter({visible: true});
  if (await saves.count() > 1) {
    const index = await saves.evaluateAll((buttons) => {
      const host = (grok.shell.v?.root as HTMLElement | undefined)?.closest('.panel-content, .tab-content');
      return buttons.findIndex((b) => host?.contains(b) === true);
    });
    if (index < 0)
      throw new Error('no Save button in the ribbon of the current view');
    await saves.nth(index).click();
  }
  else
    await click(page, el('Save button'));
  await expect(saveDialog(page), 'the Save project dialog').toHaveCount(1, {timeout: pollMs(15000)});
}, {tier: 'ui', description: 'the ribbon\'s Save button; done when the Save project dialog is shown'});

export const saveDialogDataSync = Then('the Save project dialog should save the tables {string} with data sync', async (page: Page, tables: string) => {
  const want = namesOf(tables).map((t) => `${t}: on`).sort();
  await expect.poll(() => page.evaluate(() => {
    const dialog = Array.from(document.querySelectorAll('[name="dialog-Save-project"]')).pop();
    return Array.from(dialog?.querySelectorAll('.grok-project-move-entity-row') ?? [])
      .filter((row) => row.querySelector('[name="icon-table"]'))
      .map((row) => `${row.querySelector('label')?.textContent?.trim()}: ${row.querySelector('.grok-project-live-toggle > button[aria-pressed]')?.getAttribute('aria-pressed') === 'true' ? 'on' : 'off'}`);
  }).then((rows) => rows.sort()), {message: 'the tables of the Save project dialog and their Data sync switches'}).toEqual(want);
}, {description: 'the dialog lists exactly these tables (comma-separated), each with its Data sync switch on'});

/* A view without a table has a row of its own, named by its label; a table's views sit, hidden, under the
   table's row. Such a row starts excluded unless the view was chosen for the project (its tab's "Save with
   project"): the row is greyed out (`disabled`) and its checkbox includes it. */
const saveDialogViewRow = (page: Page, name: string) => saveDialog(page).last()
  .locator('.grok-project-move-entity-row:not([name^="project-table-"]):not(.grok-project-move-entity-debug)')
  .filter({has: page.locator('label', {hasText: exactText(name)})});

async function expectSaveDialogView(page: Page, name: string, included: boolean): Promise<void> {
  const row = saveDialogViewRow(page, name);
  await expect(row, `the "${name}" view in the Save project dialog`).toHaveCount(1, {timeout: pollMs(15000)});
  const state = (r: Locator) => r.evaluate((e) => e.classList.contains('disabled') ? 'excluded' : 'included');
  await expect.poll(() => state(row), {message: `whether the Save project dialog saves the "${name}" view`}).toBe(included ? 'included' : 'excluded');
}

export const saveDialogViewExcluded = Then('the {string} view should be excluded in the Save project dialog', (page: Page, name: string) =>
  expectSaveDialogView(page, name, false), {description: 'the dialog lists the view, its row greyed out: the project is saved without it'});

export const saveDialogViewIncluded = Then('the {string} view should be included in the Save project dialog', (page: Page, name: string) =>
  expectSaveDialogView(page, name, true), {description: 'the dialog lists the view, its row not greyed out: the project is saved with it'});

export const saveDialogViewAbsent = Then('the Save project dialog should not list the {string} view', async (page: Page, name: string) => {
  // the entity list is aria-busy until it has built its last row (project_entity_move.dart init)
  await expect(saveDialog(page).last().locator('.grok-project-move-entity:not([aria-busy])'), 'the end of the Save project dialog\'s list').toBeAttached({timeout: pollMs(15000)});
  await expect(saveDialogViewRow(page, name), `the "${name}" view in the Save project dialog`).toHaveCount(0);
}, {description: 'no row of the dialog names the view, once the dialog has built its whole list'});

export const includeSaveDialogView = When('user includes the {string} view in the Save project dialog', async (page: Page, name: string) => {
  const row = saveDialogViewRow(page, name);
  await expect(row, `the "${name}" view in the Save project dialog`).toHaveCount(1, {timeout: pollMs(15000)});
  await row.locator('.ui-input-bool input').click();
  await expectSaveDialogView(page, name, true);
}, {tier: 'ui', description: 'the checkbox of the view\'s row; done when the row is no longer greyed out'});

export const saveFromDialog = When('user clicks on OK in the Save project dialog and the project uploads', async (page: Page) => {
  await watchTaskBar(page);
  await click(page, el('OK button in "Save project" dialog'));
  await expect(saveDialog(page).last(), 'the Save project dialog').toBeHidden({timeout: pollMs(60000)});
  await taskBarFinished(page, 'Uploading');
}, {tier: 'ui', description: 'OK, then the dialog closes and the task bar\'s Uploading entry has come and gone'});

/** The kind of view in front, when its name does not tell them apart: a query editor
 * (DataQueryView) and the table view its Run leaves behind carry the same name. */
export const currentViewType = Then('the current view should be a {word} view', async (page: Page, type: string) => {
  await expect.poll(() => page.evaluate(() => String(grok.shell.v?.type ?? '')),
    {message: 'the type of the current view'}).toBe(type);
}, {description: 'grok.shell.v.type'});

export const viewIsCurrent = Then('the {string} view should be current', async (page: Page, name: string) => {
  await expect.poll(() => page.evaluate(() => String((window as any).grok.shell.v?.name ?? '')), {message: 'the current view'}).toBe(name);
}, {description: 'grok.shell.v by name — what a command that opens a view leaves in front'});

export const currentViewShows = Then('the current view should show the text {string}', async (page: Page, text: string) => {
  let shown = '';
  await expect.poll(async () => (shown = (await page.evaluate(() => String((window as any).grok.shell.v?.root?.innerText ?? '')))
    .replace(/\s+/g, ' ')).includes(text)).toBe(true).catch(() => {
    throw new Error(`the current view does not show "${text}"; it shows "${shown.slice(0, 300)}"`);
  });
}, {description: 'the rendered text of grok.shell.v (innerText: what is shown, not what is hidden), case-sensitive — a document a viewer renders as text'});

export const closeCurrentView = When('user closes the current view', async (page: Page) => {
  await page.evaluate(() => { (window as any).grok.shell.v?.close(); });
}, {tier: 'api'});

export const openApp = Given('user opens the {string} app', async (page: Page, name: string) => {
  await page.evaluate(async (n) => {
    const DG = (window as any).DG;
    const grok = (window as any).grok;
    const apps = DG.Func.find({tags: ['app']});
    const app = apps.find((f: any) => f.friendlyName === n) ?? apps.find((f: any) => f.name === n);
    if (!app)
      throw new Error(`no "${n}" app is registered; the apps: ${apps.map((f: any) => f.friendlyName).sort().join(', ')}`);
    const view = await app.apply({});
    if (view?.root && !Array.from(grok.shell.views).some((v: any) => v.dart === view.dart))
      grok.shell.addView(view);
  }, name);
  await expect.poll(() => page.evaluate(() => String((window as any).grok.shell.v?.name ?? '')), {message: 'the current view'}).toBe(name);
}, {tier: 'api', description: 'runs the app function by name (the way the browse tree does) and shows the view it returns; done when that view is current'});

/* A markup view (FlexView) has no menu entry ("View | Add Markup View" is not in any menu): a person has one
   from a script or a project, so it is set up through the API. */
export const openMarkupView = Given('user opens a markup view named {string}', async (page: Page, name: string) => {
  await page.evaluate((n) => {
    const view = DG.View.createByType('flex');
    view.name = n;
    grok.shell.addView(view);
  }, name);
  await expect.poll(() => page.evaluate(() => String(grok.shell.v?.name ?? '')), {message: 'the current view'}).toBe(name);
}, {tier: 'api', description: 'a new markup view of that name, current; it reopens with a project, so the Save dialog lists it'});

export const autostartsCompleted = Given('the package autostarts have completed', async (page: Page) => {
  await page.evaluate(async () => { await grok.shell.autostartsCompleted; });
}, {tier: 'api', description: 'grok.shell.autostartsCompleted — a viewer a package registers is not there before it'});

/** A bare `input[type="checkbox"]` in a Dart dialog — the select-all of "Order or Hide Columns"
 * and its like, which carry no class and no label for the `checkbox` kind to match on. */
export const clickPlainCheckbox = When('user clicks the plain checkbox in the {string} dialog',
  async (page: Page, title: string) => {
    const dialog = page.locator('.d4-dialog').filter({has: page.locator('.d4-dialog-title', {hasText: exactText(title)})}).last();
    await dialog.waitFor({state: 'visible', timeout: 5000});
    const box = dialog.locator('input[type="checkbox"]').filter({visible: true}).first();
    await expect(box, `a checkbox in the "${title}" dialog`).toBeVisible({timeout: 5000});
    await box.click();
  }, {tier: 'ui', description: 'the only checkbox of that dialog the library\'s kinds cannot name'});

/* --- the browse panel -------------------------------------------------------------------------
   A bdd page runs in simple mode (set by `user is logged in`), where the browse panel is not built
   at all — so a feature about the Browse tree opens it first. Opening it is a shell setting, never
   a click on the Browse tab: that tab TOGGLES the panel, and clicking it on an open one closes it
   again. Simple mode is restored when the feature ends, so the next feature on the same page finds
   the shell as it expects it. */

// the pages whose feature has registered the put-back of what the first call found
const browseKept = new WeakSet<Page>();

export const browsePanelOpen = Given('the browse panel is open', async (page: Page) => {
  const {found, rebuilt} = await page.evaluate(() => {
    const was = Boolean(grok.shell.windows.showBrowse);
    grok.shell.windows.simpleMode = false;
    // a panel left on by the account's settings reads as shown while simple mode kept it out of the
    // page, and the setter ignores a value it already has: off, then on, builds it. One on the page
    // is left as it is: a rebuild reopens its groups, whose rows then arrive under the next gesture
    const absent = !was || document.querySelector('.grok-view-browse [role="tree"], .layout-browse [role="tree"]') === null;
    if (absent) {
      grok.shell.windows.showBrowse = false;
      grok.shell.windows.showBrowse = true;
    }
    // a table view docks its Toolbox as a tab over Browse: bring the Browse tab to the front (a tab handle
    // selects on click; a mousedown would arm the dock's undock drag with nothing to release it)
    const tab = document.querySelector('.tab-handle[name="view-handle: Browse"]') as HTMLElement | null;
    if (tab && !tab.classList.contains('tab-handle-selected'))
      tab.click();
    return {found: was, rebuilt: absent};
  });
  await expect(page.locator('.grok-view-browse [role="tree"], .layout-browse [role="tree"]').first(), 'the browse tree').toBeVisible({timeout: 60000});
  await settleBrowseTree(page, rebuilt ? 'built' : 'shown');
  // showBrowse is a setting of the browser (localStorage grok-settings), whichever account is signed in:
  // left on, it opens the panel in every later page of the worker. What the first call found goes back once
  if (browseKept.has(page))
    return;
  browseKept.add(page);
  atFeatureEnd(page, async () => {
    browseKept.delete(page);
    await page.evaluate(([simple, was]) => {
      grok.shell.windows.showBrowse = was;
      grok.shell.windows.simpleMode = simple;
    }, [shellSimpleMode(), found] as const);
  });
}, {tier: 'api', description: 'idempotent: leaves simple mode, shows the panel (built only when it is not on the page) and waits for its tree to settle; puts the panel (as the feature first found it) and simple mode back at feature end'});

export const toolboxPaneShown = Given('the toolbox pane is shown', async (page: Page) => {
  await page.evaluate(() => {
    grok.shell.windows.simpleMode = false;
    // a toolbox restored open by the user's layout and hidden at startup while empty still reads
    // as shown, and the setter ignores a value it already has: off, then on, docks it again
    grok.shell.windows.showToolbox = false;
    grok.shell.windows.showToolbox = true;
  });
  await expect(page.locator('.d4-toolbox[caption]').first(), 'the toolbox pane').toBeVisible({timeout: 15000});
  atFeatureEnd(page, () => page.evaluate((simple) => { grok.shell.windows.showToolbox = false; grok.shell.windows.simpleMode = simple; }, shellSimpleMode()));
}, {tier: 'api', description: 'idempotent: leaves simple mode and docks the toolbox pane afresh (off by default for a user, hidden at startup while empty); puts both back at feature end'});

/* Which sketcher a molecule input, a filter card or a dialog opens is the account's choice, kept on
   the server: a feature that draws or types a molecule names the one it was written against, so an
   account that picked another one elsewhere does not change what the feature sees. A run can pin
   one sketcher for every feature instead (`BDD_MOLECULE_SKETCHER`: a package's suite run with a new
   sketcher); a feature about one sketcher's own controls says so with SKETCHER_CONTROLS_TAG and
   skips under an override that names another. */
const sketcherKept = new WeakSet<Page>();

/** The feature tag of a feature that drives the controls of the sketcher it pins (Ketcher's template
 * toolbar): a run that pins another sketcher skips it. */
export const SKETCHER_CONTROLS_TAG = '@sketcher-controls';

/** What `the molecule sketcher is "<name>"` pins: the run's override when set (`BDD_MOLECULE_SKETCHER`),
 * else the feature's own; a SKETCHER_CONTROLS_TAG feature under an override that names another
 * sketcher skips, with the reason. */
export function sketcherPin(name: string, override: string | undefined, tags: readonly string[]): {pin: string} | {skip: string} {
  const run = override?.trim() ?? '';
  if (run === '' || run === name)
    return {pin: name};
  if (tags.includes(SKETCHER_CONTROLS_TAG))
    return {skip: `the feature drives ${name}'s own controls (${SKETCHER_CONTROLS_TAG}) and the run pins "${run}" (BDD_MOLECULE_SKETCHER)`};
  return {pin: run};
}

export const sketcherIs = Given('the molecule sketcher is {string}', async (page: Page, feature: string) => {
  silent(page);
  const choice = sketcherPin(feature, process.env.BDD_MOLECULE_SKETCHER, test.info().tags);
  if ('skip' in choice) {
    test.skip(true, choice.skip);
    return;
  }
  const name = choice.pin;
  const was = await page.evaluate((n) => {
    const known = DG.Func.find({meta: {role: 'moleculeSketcher'}}).map((f: any) => f.friendlyName);
    if (!known.includes(n))
      throw new Error(`no molecule sketcher "${n}"; the stand has: ${known.join(', ')}`);
    const before = grok.userSettings.getValue(DG.chem.STORAGE_NAME, DG.chem.KEY) ?? null;
    grok.userSettings.add(DG.chem.STORAGE_NAME, DG.chem.KEY, n);
    DG.chem.currentSketcherType = n;
    return before;
  }, name);
  // the account's choice as the first call found it goes back once
  if (sketcherKept.has(page))
    return;
  sketcherKept.add(page);
  atFeatureEnd(page, async () => {
    sketcherKept.delete(page);
    await page.evaluate(async (b) => {
      if (b === null)
        grok.userSettings.delete(DG.chem.STORAGE_NAME, DG.chem.KEY);
      else
        grok.userSettings.add(DG.chem.STORAGE_NAME, DG.chem.KEY, b);
      DG.chem.currentSketcherType = b ?? DG.DEFAULT_SKETCHER;
      // the settings reach the server on a timer of their own, and the page may close right after this
      await grok.userSettings.flush();
    }, was);
    await expect.poll(() => page.evaluate(async () => String(await grok.dapi.userDataStorage.getValue(DG.chem.STORAGE_NAME, DG.chem.KEY) ?? '')),
      {message: 'the sketcher setting of the account on the server, put back', timeout: pollMs(30000)}).toBe(was ?? '');
  });
}, {tier: 'api', description: 'the sketcher every molecule editor opens from then on (Crux is the platform\'s default), or the one BDD_MOLECULE_SKETCHER names for the whole run (a @sketcher-controls feature pinning another then skips); the account\'s own choice comes back at feature end, read back from the server; not in the video'});

/** Every guide's second step (the compiler insists): the shell as a person has it, view tabs and
 * menu bar included, in a plain run as much as in a filmed one. Silent, like the login. */
export const simpleModeOff = Given('simple mode is off', async (page: Page) => {
  silent(page);
  await page.evaluate(() => { grok.shell.windows.simpleMode = false; });
  await expect(page.locator('.d4-view-handle, [name^="view-handle: "]').first(), 'a view tab').toBeVisible({timeout: 15000});
  atFeatureEnd(page, () => page.evaluate((simple) => { grok.shell.windows.simpleMode = simple; }, shellSimpleMode()));
}, {tier: 'api', description: 'the full shell — view tabs, menu bar, panels — for the feature; not in the video; simple mode is back at feature end'});

/* --- the context panel -------------------------------------------------------------------------
   The panel renders the current object (`grok.shell.o`) and nothing else: a click that did not
   change it — the setter drops a change to the object already current, one within 2 s of a
   property edit, one while the object is frozen — leaves the panel as it was. So a claim about
   the panel names the object first, and reads the panel only once that is the current one. */

/* The setter is ignored while the shell is rearranging the side panels (a view opening, the toolbox
   taking the panel), and the panel then stays hidden with `showContextPanel` already true — so the
   flag is set again until the panel is really up. */
export const contextPanelOpen = Given('the context panel is open', async (page: Page) => {
  await expect.poll(async () => page.evaluate(() => {
    const shown = document.querySelector('.grok-prop-panel') as HTMLElement | null;
    if (shown?.offsetParent != null)
      return 'shown';
    grok.shell.windows.showContextPanel = true;
    return shown ? 'in the DOM, not shown' : 'not in the DOM';
  }), {message: 'the context panel', timeout: pollMs(30000)}).toBe('shown');
}, {tier: 'api', description: 'idempotent: the shell setting, re-applied until the panel is shown — not a click on its toggle'});

/** A shell window a step hid is shown again at feature end when it was shown before: the next feature on the page
 * starts with the windows this one found (a demo's closed context panel hid every later feature's panels). The
 * setter is re-applied until the window is up, as `the context panel is open` does. */
async function hideWindowForFeature(page: Page, setting: 'showContextPanel' | 'showBrowse' | 'showToolbox'): Promise<void> {
  const shown = await page.evaluate((w) => {
    const was = (grok.shell.windows as any)[w] === true;
    (grok.shell.windows as any)[w] = false;
    return was;
  }, setting);
  if (shown) {
    atFeatureEnd(page, () => expect.poll(() => page.evaluate((w) => {
      (grok.shell.windows as any)[w] = true;
      return w !== 'showContextPanel' || (document.querySelector('.grok-prop-panel') as HTMLElement | null)?.offsetParent != null;
    }, setting), {message: `the ${setting} shell window shown again`, timeout: pollMs(10000)}).toBe(true));
  }
}

export const browsePanelClosed = Given('the browse panel is closed', async (page: Page) => {
  silent(page);
  await hideWindowForFeature(page, 'showBrowse');
  await expect(page.locator('.grok-view-browse [role="tree"], .layout-browse [role="tree"]').filter({visible: true}),
    'the browse tree').toHaveCount(0, {timeout: pollMs(15000)});
}, {tier: 'api', description: 'the shell setting, off camera in a filmed guide: the side panel gives its room to the view once a file is open; shown again at feature end if it was'});

/** An info balloon a set-up step raised ("Numbering applied") stays over the view's top right for seconds and
 * takes the clicks meant for what is docked under it. */
export const balloonsClosed = Given('the notification balloons are closed', async (page: Page) => {
  silent(page);
  await page.evaluate(() => (window as any).DG.Balloon.closeAll());
  await expect(page.locator('.d4-balloon').filter({visible: true}), 'the balloons').toHaveCount(0, {timeout: pollMs(15000)});
}, {tier: 'api', description: 'DG.Balloon.closeAll(), off camera in a filmed guide'});

/** A tooltip a hover left stays on the page while off-camera steps change what is under it. */
export const tooltipHidden = Given('the tooltip is hidden', async (page: Page) => {
  silent(page);
  await page.evaluate(() => (window as any).ui.tooltip.hide());
  await expect(page.locator('.d4-tooltip').filter({visible: true}), 'the tooltip').toHaveCount(0);
}, {tier: 'api', description: 'ui.tooltip.hide(), off camera in a filmed guide'});

export const contextPanelClosed = Given('the context panel is closed', async (page: Page) => {
  silent(page);
  await hideWindowForFeature(page, 'showContextPanel');
  await expect(page.locator('.grok-prop-panel').filter({visible: true}), 'the context panel').toHaveCount(0, {timeout: pollMs(15000)});
}, {tier: 'api', description: 'the shell setting, off camera in a filmed guide: a demo that has no use for the panel gives its room to the view; shown again at feature end if it was'});

export const contextPanelShows = Then('the context panel should show {string}', async (page: Page, name: string) => {
  // case aside: a database column's friendly name is capitalized ("Categoryid"), the panel shows it as the database has it
  await expect.poll(() => page.evaluate(() => {
    const o = grok.shell.o;
    // a viewer has no name of its own: it is its type
    return o == null ? 'nothing' : `${o.constructor?.name ?? typeof o} "${o instanceof DG.Viewer ? o.type : o.friendlyName || o.name || o.type || ''}"`;
  }), {message: `the current object (grok.shell.o), which the context panel renders`}).toMatch(new RegExp(`"${name.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}"$`, 'i'));
  // a viewer's panel is its property grid, with no header naming it: the text is claimed for entities
  if (await page.evaluate(() => grok.shell.o instanceof DG.Viewer))
    await expect(page.locator('.grok-prop-panel .property-grid').first(), 'the viewer\'s properties in the context panel').toBeVisible();
  else
    await expect(page.locator('.grok-prop-panel'), 'the context panel').toContainText(name, {ignoreCase: true});
}, {description: 'the current object (grok.shell.o) is the entity of that name, case aside (a viewer: of that type), and the panel shows it (a viewer: its property grid)'});

export const contextPanelTitle = Then('the title of context panel should be {string}', (page: Page, title: string) =>
  expect(page.locator('.grok-prop-panel .grok-entity-prop-panel > .d4-accordion > .d4-accordion-title label').first(),
    'the name in the context panel\'s header').toHaveText(title),
{description: 'the name the context panel\'s header shows for the current entity, read from the page, not from the entity'});

/* The table view shows a moved current cell in the panel 750 ms after the move (a debounced handler),
   and replaces whatever was made current meanwhile — this is the moment a user sees it arrive. */
export const contextPanelShowsCurrentCell = Then('the context panel should show the current cell', async (page: Page) => {
  await expect.poll(() => page.evaluate(() => {
    const o = grok.shell.o as any;
    const current = grok.shell.t?.currentCell;
    if (current?.column == null)
      return 'no current cell';
    // a semantic value that carries its cell is claimed by it (two rows can hold one value), else by its value
    const cell = o instanceof DG.SemanticValue ? o.cell : null;
    const same = cell?.column != null ? cell.rowIndex === current.rowIndex && cell.column.name === current.column.name :
      o instanceof DG.SemanticValue && o.value === current.value;
    return same ? 'the current cell' :
      `${o?.constructor?.name} "${String(o?.value ?? o?.name ?? '').slice(0, 40)}", current cell ${current.column.name} ${current.rowIndex + 1} "${String(current.value).slice(0, 40)}"`;
  }), {message: 'the current object (grok.shell.o) against the table\'s current cell'}).toBe('the current cell');
}, {description: 'the current object is the value of the table\'s current cell, as the panel shows it after a row or cell move'});

/* A pane dragged out of an accordion floats in a panel of its own, which the first pixels of the drag make. The drop
   point keeps the panel off the grid's first columns, whose cells a feature goes on clicking, and off the dock compass,
   which opens over the middle of the panel under the pointer. */
export const dragPaneOut = When('user drags {element} out of the accordion', async (page: Page, pane: ElementRef) => {
  const box = await (await locateActionable(page, pane)).first().boundingBox();
  if (!box)
    throw new Error(`${pane.phrase} has no box to drag`);
  const floating = page.locator('.dialog-floating');
  const before = await floating.count();
  const view = page.viewportSize()!;
  await page.mouse.move(box.x + 30, box.y + box.height / 2);
  await page.mouse.down();
  await page.mouse.move(view.width * 0.45, view.height * 0.25, {steps: 8});
  await page.mouse.up();
  await expect(floating, `${pane.phrase} dragged out into a panel of its own`).toHaveCount(before + 1);
}, {description: 'drops it clear of the grid\'s first columns and the dock compass: "<pane name>" floating panel'});

/* With the page's mouse: a locator's click keeps the element it hit in Playwright's injected script, which reads as a leak. */
export const closePanelWatched = When('user closes {element}, watching that nothing keeps it', async (page: Page, panel: ElementRef) => {
  const loc = (await locateActionable(page, panel)).first();
  await loc.evaluate((e) => { (window as any).__bddClosedPanel = [e, e.querySelector('.d4-viewer') ?? e].map((x) => new WeakRef(x)); });
  const box = (await loc.locator('.panel-titlebar-button-close').boundingBox())!;
  await page.mouse.click(box.x + box.width / 2, box.y + box.height / 2);
});

/* Typing into the grid's current cell opens its editor with that key; Enter commits the value and gives the keys back
   to the grid, where ArrowDown makes the next row current. */
export const editCellsDown = When('user edits {int} cell(s) down the column from the current one', async (page: Page, count: number) => {
  const column = await page.evaluate(() => {
    const w = window as any;
    if (!w.__bddUndoChanges) {
      w.__bddUndoChanges = {count: 0, start: 0};
      grok.events.onEvent('d4-undo-changed').subscribe(() => w.__bddUndoChanges.count++);
    }
    w.__bddUndoChanges.start = w.__bddUndoChanges.count;
    return grok.shell.t?.currentCol?.name ?? null;
  });
  if (!column)
    throw new Error('no current cell to edit');
  for (let i = 1; i <= count; i++) {
    await page.keyboard.press(String(i % 10));
    await page.keyboard.press('Enter');
    await expect.poll(() => page.evaluate(() => {
      const w = window as any;
      return `${w.__bddUndoChanges.count - w.__bddUndoChanges.start} ${w.grok_UndoService_Get_UndoName()}`;
    }), {message: `edit ${i} of ${count}: changes of the undo history since the first, and its last record`}).toBe(`${i} Edit ${column}`);
    if (i < count)
      await page.keyboard.press('ArrowDown');
  }
}, {description: 'types a digit into each and commits it with Enter; each commit must add one record to the undo history, "Edit <column>"'});

async function collectGarbage(page: Page): Promise<void> {
  const cdp = await page.context().newCDPSession(page);
  await cdp.send('HeapProfiler.collectGarbage');
  await cdp.detach();
}

export const closedViewerKeptForUndo = Then('the undo history should still keep the closed viewer', async (page: Page) => {
  await collectGarbage(page);
  expect(await page.evaluate(() => (window as any).__bddClosedPanel[1].deref() !== undefined),
    'the closed viewer after a garbage collection, while its Close record is in the undo history').toBe(true);
}, {description: 'after a garbage collection: the Close record keeps the viewer for Ctrl+Z until newer records push it out of the undo history'});

export const closedPanelReleased = Then('nothing should keep the closed panel', async (page: Page) => {
  const cdp = await page.context().newCDPSession(page);
  await expect.poll(async () => {
    await cdp.send('HeapProfiler.collectGarbage');
    return page.evaluate(() => (window as any).__bddClosedPanel.every((r: WeakRef<Element>) => r.deref() === undefined));
  }, {message: 'the closed panel and its viewer after a garbage collection: something keeps them'}).toBe(true);
  await cdp.detach();
}, {description: 'after another click, whose mouse event replaces the shell\'s last one, and once newer records pushed the Close out of the undo history: the panel and the viewer in it'});

/* --- the second account ------------------------------------------------------------------------
   A sharing feature needs a user other than the one running it: DATAGROK_SHARING_LOGIN — the same
   variable the hand-written suites read from playwright-tests/.env — or, when it is unset, the
   "bddsecond" user the global setup creates on the stand with the dev key. The platform's user
   typeahead offers a user under a name with the punctuation stripped ("a+b@x" shows as "ab"), so
   the step types the local part and picks the row rather than trusting what it typed. */

export function sharingLogin(): string {
  const login = process.env.DATAGROK_SHARING_LOGIN;
  if (!login)
    throw new Error('no second account: set DATAGROK_SHARING_LOGIN, or run with a dev key so the setup can create one');
  return login;
}

/** The second account as the platform shows it: the local part of the login, punctuation stripped. */
export function sharingShownName(): string {
  return sharingLogin().split('@')[0].replace(/[^a-z0-9]/gi, '');
}

const SUGGESTION_ROWS = '.d4-user-selector-drop-down tr, .d4-tags-selector-drop-down tr';

/** The local part of a login, typed key by key so the typeahead asks the server as a person's typing does. */
async function typeLogin(page: Page, target: ElementRef, login: string): Promise<void> {
  const editor = await editorOf(page, el(target.phrase));
  await editor.click();
  await editor.pressSequentially(login.split('@')[0]);
}

async function pickUser(page: Page, target: ElementRef, login: string, shown: RegExp): Promise<void> {
  await typeLogin(page, target, login);
  const row = page.locator(SUGGESTION_ROWS).filter({has: page.locator('.d4-user-selector-user-name', {hasText: shown})}).first();
  await expect(row, `the "${login}" row of the user typeahead`).toBeVisible({timeout: pollMs(15000)});
  // the typeahead is a popup the step's first picture never shows: a guide pictures it with the row lit before the press
  await hop(page, row);
  await row.click();
}

export const pickSharingUser = When('user picks the sharing user in {element}', (page: Page, target: ElementRef) =>
  pickUser(page, target, sharingLogin(), new RegExp(sharingShownName(), 'i')),
{tier: 'ui', description: 'types the login of DATAGROK_SHARING_LOGIN and takes it from the typeahead'});

export const pickRunningAccount = When('user picks the running account in {element}', (page: Page, target: ElementRef) => {
  const own = ownSessions.get(page);
  if (!own)
    throw new Error('the feature has not signed in as another account, so there is no running account to pick');
  return pickUser(page, target, own.login, exactText(own.name));
}, {tier: 'ui', description: 'the account the feature started with, taken from the typeahead by its name while another account is signed in'});

export const typeOwnLogin = When('user types the current user\'s login into {element}', async (page: Page, target: ElementRef) =>
  typeLogin(page, target, await page.evaluate(() => String(grok.shell.user.login))), {tier: 'ui', description: 'the local part of the signed-in account\'s login, typed key by key so a typeahead fires; not committed'});

/* The typeahead asks the server per keystroke and filters what comes back, so a row read off a list
   still answering an earlier keystroke proves nothing. The rows are read once they are the server's
   answer to the text now in the box — with the account's own row, or without it — and only then is
   the account looked for among them. */
export const suggestionsNotOfferOwn = Then('the user suggestions should not offer the current user', async (page: Page) => {
  const me = await page.evaluate(() => ({group: String(grok.shell.user.group.id), name: String(grok.shell.user.friendlyName),
    text: String((document.activeElement as HTMLInputElement | null)?.value ?? '')}));
  const lookup = await (await serverRequests(page)).get<{id: string}[]>(`/groups/lookup?query=${encodeURIComponent(me.text)}`);
  if (!lookup.some((g) => g.id === me.group))
    throw new Error(`the server does not offer the account for "${me.text}": the check would prove nothing`);
  const names = page.locator('.d4-user-selector-drop-down').filter({visible: true}).locator('tr .d4-user-selector-user-name');
  await expect.poll(async () => [lookup.length - 1, lookup.length].includes(await names.count()),
    {message: `the suggestions for "${me.text}", as the server answered them`, timeout: pollMs(15000)}).toBe(true);
  expect(await names.allTextContents(), `the suggestions for "${me.text}"`).not.toContain(me.name);
}, {tier: 'ui', description: 'read once the drop-down holds the server\'s answer to the typed text; the account\'s own name is not among the rows (GROK-20755)'});

/* The grant row of the second account in a Share dialog; its Remove button shows while the row is
   hovered. The row goes at once, the grant only when the dialog is confirmed. */
async function removeGrantRow(page: Page, target: ElementRef, name: string): Promise<void> {
  const row = (await locate(page, target)).locator('[name^="div-permissions-row-"]').filter({visible: true})
    .filter({hasText: new RegExp(escapeRegExp(name), 'i')}).first();
  await expect(row, `the grant row of "${name}"`).toBeVisible({timeout: pollMs(15000)});
  await row.hover();
  await row.locator('[name="button-Remove"]').click();
  await expect(row, `the grant row of "${name}" after Remove`).toBeHidden();
}

export const removeSharingUser = When('user removes the sharing user from {element}', (page: Page, target: ElementRef) =>
  removeGrantRow(page, target, sharingShownName()),
{tier: 'ui', description: 'hovers the grant row of DATAGROK_SHARING_LOGIN and clicks its Remove button'});

export const removeGrant = When('user removes {string} from {element}', (page: Page, name: string, target: ElementRef) =>
  removeGrantRow(page, target, name),
{tier: 'ui', description: 'hovers the visible grant row that names the user or group ("All users") and clicks its Remove button; the name is matched as text within the row'});

export const sharingUserLevel = Then('the access level of the sharing user in {element} should be {string}', async (page: Page, target: ElementRef, level: string) => {
  const shown = sharingShownName();
  const row = (await locate(page, target)).locator('[name^="div-permissions-row-"]').filter({visible: true}).filter({hasText: new RegExp(shown, 'i')}).first();
  await expect(row.locator('.grok-privilege-selector-label'), `the access level in the grant row of "${shown}"`).toHaveText(exactText(level));
}, {tier: 'ui', description: 'the grant row of DATAGROK_SHARING_LOGIN in a Share dialog is listed, at that level'});

/* Whom an entity is shared with, read where the platform shows it. grok.dapi.permissions.get answers
   with the edit and view buckets only, and a share made through the dialog lands in neither — the
   Sharing pane calls it "has special permissions" — so the API cannot see it and the pane is the
   claim. The pane fills its grants in after it is built and appends its Share... button last
   (db_entity_meta.dart renderSharingSection), so a claim reads it only once the button is there: a
   "does not list" read off the loading pane would pass whatever the grants are. Two expressions
   rather than one with "(not )": an optional literal is not a parameter, so a single step would
   always take the positive branch. */
async function sharingPane(page: Page): Promise<ReturnType<Page['locator']>> {
  const header = page.locator('.grok-prop-panel [name="div-section--Sharing"]').first();
  await expect(header, 'the Sharing pane of the context panel').toBeVisible({timeout: pollMs(30000)});
  if (await header.getAttribute('aria-expanded') !== 'true')
    await header.click();
  const pane = page.locator('.grok-prop-panel .d4-pane-sharing').first();
  await expect(pane.getByRole('button', {name: /^share\.\.\.$/i}), 'the Sharing pane, loaded (its Share... button)')
    .toBeVisible({timeout: pollMs(30000)});
  return pane;
}

export const sharingPaneLists = Then('the sharing pane should list the sharing user', async (page: Page) => {
  await expect(await sharingPane(page)).toContainText(new RegExp(sharingShownName(), 'i'));
}, {tier: 'ui', description: 'the Sharing section of the context panel, opened if it is closed, read once it has loaded'});

export const sharingPaneListsNot = Then('the sharing pane should not list the sharing user', async (page: Page) => {
  await expect(await sharingPane(page)).not.toContainText(new RegExp(sharingShownName(), 'i'));
}, {tier: 'ui', description: 'read once the pane has loaded'});

/* --- signing in as another account -----------------------------------------------------------------
   A worker has one browser page, and another account signs in on it through signInWithSession, with a
   session minted from the account's developer key with the running account's rights — never the Logout
   command, which would end the session every worker shares. The account the feature started with is
   back first thing when the feature ends, so the cleanups registered before the switch run as it. */
const ownSessions = new WeakMap<Page, {token: string; login: string; name: string}>();

async function rememberOwnSession(page: Page): Promise<{token: string; login: string; name: string}> {
  const kept = ownSessions.get(page);
  if (kept)
    return kept;
  const own = await page.evaluate(() => ({token: localStorage.getItem('auth') ?? String(grok.dapi.token ?? ''),
    login: String(grok.shell.user.login), name: String(grok.shell.user.friendlyName)}));
  if (!own.token)
    throw new Error('the page holds no session of its own to come back to');
  ownSessions.set(page, own);
  const signBack = async (back: {token: string; login: string} | undefined): Promise<void> => {
    if (back && await page.evaluate(() => grok.shell.user?.login).catch(() => undefined) !== back.login)
      await signInWithSession(page, back.token, back.login);
  };
  atScenarioStop(page, () => signBack(ownSessions.get(page)));
  atFeatureEnd(page, async () => {
    const back = ownSessions.get(page);
    ownSessions.delete(page);
    await signBack(back);
  }, true);
  return own;
}

/** A session of the account, minted with the rights of the account the feature started with — the
 * page's own while it has not signed in as another. It registers nothing: a sweep at feature end runs
 * after the sign-back, when a cleanup registered then would wait for the next feature. */
async function sessionOf(page: Page, login: string): Promise<string> {
  const own = ownSessions.get(page)?.token ??
    await page.evaluate(() => localStorage.getItem('auth') ?? String(grok.dapi.token ?? ''));
  return page.evaluate(async ([l, auth]) => {
    const user = await grok.dapi.users.filter(`login = ${JSON.stringify(l)}`).first();
    if (!user)
      throw new Error(`no user "${l}" on the server`);
    const keyText = await (await fetch(`${grok.dapi.root}/users/${user.id}/dev_key`, {headers: {Authorization: auth}})).text();
    const key = keyText.startsWith('"') ? JSON.parse(keyText) : keyText;
    // the login answers with a Set-Cookie of the new session: taken, it signs the page's next load in as that account
    const answer = await (await fetch(`${grok.dapi.root}/users/login/dev`, {method: 'POST', headers: {Authorization: `Dev ${key}`},
      credentials: 'omit'})).json().catch(() => null);
    if (!answer?.token)
      throw new Error(`the dev key of "${l}" was not exchanged for a session`);
    return answer.token as string;
  }, [login, own] as [string, string]);
}

async function signInAsAccount(page: Page, login: string): Promise<void> {
  await rememberOwnSession(page);
  await signInWithSession(page, await sessionOf(page, login), login);
}

export const signInAsSharingUser = When('user signs in as the sharing user', (page: Page) => signInAsAccount(page, sharingLogin()),
  {tier: 'api', description: 'the shell reloads under a session of DATAGROK_SHARING_LOGIN minted from its dev key; the account the feature started with signs back in first thing at feature end'});

export const signInAs = When('user signs in as {string}', (page: Page, login: string) => signInAsAccount(page, login),
  {tier: 'api', description: 'the shell reloads under a session of that account minted from its dev key; the account the feature started with signs back in first thing at feature end'});

export const signInAsSelf = When('user signs in as themselves again', async (page: Page) => {
  const own = ownSessions.get(page);
  if (!own)
    throw new Error('the feature has not signed in as another account');
  await signInWithSession(page, own.token, own.login);
}, {tier: 'api', description: 'the shell reloads under the session the feature started with'});

const signedInLogin = (page: Page): Promise<string> => page.evaluate(async () => String((await grok.dapi.users.current()).login));
/** A user's own entity is named in the namespace of the user's home project, or in none; one a package
 * ships carries the package's, and its author is whoever published the package. */
type Owner = {id: string; namespace: string};
const currentOwner = (page: Page): Promise<Owner> => page.evaluate(async () => {
  const user = await grok.dapi.users.current();
  return {id: String(user.id), namespace: String(user.project?.name ?? '')};
});
const ownedBy = (entity: ServerEntity, owner: Owner): boolean => entity.author === owner.id &&
  (!entity.nqName!.includes(':') || entity.nqName!.startsWith(`${owner.namespace}:`));

export const sharingUserSignedIn = Then('the sharing user should be signed in', async (page: Page) => {
  expect(await signedInLogin(page), 'the account the server sees behind the page').toBe(sharingLogin());
}, {tier: 'api', description: 'the account the server sees behind the page is DATAGROK_SHARING_LOGIN'});

export const runningAccountSignedIn = Then('the running account should be signed in', async (page: Page) => {
  const own = ownSessions.get(page);
  if (!own)
    throw new Error('the feature has not signed in as another account, so there is no running account to come back to');
  expect(await signedInLogin(page), 'the account the server sees behind the page').toBe(own.login);
}, {tier: 'api', description: 'the account the feature started with, as the server sees it behind the page'});

export const signedInNotMember = Then('the signed-in user should not be a member of {string}', async (page: Page, group: string) => {
  // a group of that name must exist, or a misspelt one would pass
  const login = await page.evaluate(() => String(grok.shell.user.login));
  expect(await membership(page, login, group), `the group "${group}"`).toMatch(/^(member|admin member|not a member)$/);
  await expect.poll(() => page.evaluate(async (g) => {
    const own = await grok.dapi.groups.include('memberships,adminMemberships').find(grok.shell.user.group.id);
    return [...own.memberships, ...own.adminMemberships].map((m: any) => m.friendlyName ?? m.name).includes(g);
  }, group), {message: `whether ${group} is among the groups of the signed-in account`}).toBe(false);
}, {tier: 'api', description: 'the groups the server lists for the account, directly or as an admin member; a group that does not exist fails'});

export const unreadNotifications = Then('the signed-in user should have {int} unread notification(s) on the server', async (page: Page, count: number) => {
  await expect.poll(() => page.evaluate(async () => grok.dapi.users.notifications.countUnread()),
    {message: 'the unread notifications of the signed-in account on the server'}).toBe(count);
}, {tier: 'api'});

/* The server deletes an account's notifications all at once, with that account's session, and nothing
   else: only a fixture account of the bdd setup is emptied — on a shared stand the sharing account may be
   a person's, whose notifications are not the feature's to touch. */
async function deleteNotificationsOf(page: Page, login: string): Promise<void> {
  if (!/^bdd/i.test(login))
    throw new Error(`the sharing account "${login}" is not a bdd fixture account: its notifications are not the feature's to delete`);
  const api = await serverRequests(page, await sessionOf(page, login));
  await expect.poll(async () => {
    await api.remove('/users/notifications');
    return api.get<number>('/users/notifications/current/count');
  }, {message: `the notifications of ${login}`, timeout: pollMs(15000)}).toBe(0);
}

/* A grant the second account got on a connection the feature does not own (a package's): the Share dialog keeps it
   where the JS API's permissions do not look ("has special permissions"), so it is listed and removed through the
   privileges endpoint the dialog itself uses, and read back gone. A run that failed before its own take-back in the UI
   leaves it otherwise, and the next run's "before the share" claim reads it. */
async function removeSharingUserGrants(page: Page, connection: string): Promise<void> {
  if (!/^bdd/i.test(sharingLogin()))
    throw new Error(`the sharing account "${sharingLogin()}" is not a bdd fixture account: its grants are not the feature's to remove`);
  const ids = await page.evaluate(async ([name, login]) => {
    const found = (await grok.dapi.connections.list({pageSize: 5000})).filter((c: any) => c.friendlyName === name || c.name === name);
    if (found.length !== 1)
      throw new Error(`${found.length} connections named "${name}"`);
    const user = await grok.dapi.users.filter(`login = ${JSON.stringify(login)}`).first();
    if (!user)
      throw new Error(`no user "${login}" on the server`);
    return {entity: String(found[0].id), group: String(user.group.id)};
  }, [connection, sharingLogin()] as [string, string]);
  const api = await serverRequests(page);
  const grants = async (): Promise<string[]> => (await api.get<{id: string; userGroup?: {id: string}}[]>(`/privileges/permissions/?entityId=${ids.entity}`))
    .filter((p) => p.userGroup?.id === ids.group).map((p) => String(p.id));
  for (const id of await grants())
    await api.remove(`/privileges/permissions/${id}`);
  await expect.poll(async () => (await grants()).length,
    {message: `the grants of ${sharingLogin()} on the "${connection}" connection`, timeout: pollMs(15000)}).toBe(0);
}

export const sharingUserNoConnectionGrant = Given('the sharing user has no grant on the {string} connection, now and when the feature ends', async (page: Page, connection: string) => {
  await removeSharingUserGrants(page, connection);
  atFeatureEnd(page, () => removeSharingUserGrants(page, connection));
}, {tier: 'api', description: 'the grants the second account holds on that connection (by name), removed through the privileges endpoint now and at feature end, read back gone'});

export const sharingUserNoNotifications = Given('the sharing user has no notifications, now and when the feature ends', async (page: Page) => {
  await deleteNotificationsOf(page, sharingLogin());
  atFeatureEnd(page, () => deleteNotificationsOf(page, sharingLogin()));
}, {tier: 'api', description: 'the second account\'s notifications deleted on the server and counted back to none, now and at feature end, so the ones it gets meanwhile are the feature\'s; refused for an account that is not a bdd fixture'});

/* What another account shared is listed under My stuff > Shared with me by the name of the account that
   shared it: the account the feature started with, whichever is signed in now. */
function sharedByRunningAccount(page: Page, path: string): ElementRef {
  const own = ownSessions.get(page);
  if (!own)
    throw new Error('the feature has not signed in as another account: nothing is shared with it by the running account');
  return el(`"My stuff > Shared with me > ${own.name}${path === '.' ? '' : ` > ${path}`}" tree node inside browse tree`);
}

export const expandShared = When('user expands {string} shared by the running account', (page: Page, path: string) =>
  setExpanded(page, sharedByRunningAccount(page, path), true),
{tier: 'ui', description: 'a node under My stuff > Shared with me > <the account the feature started with> ("." for that account\'s own node)'});

export const openShared = When('user double-clicks on {string} shared by the running account', (page: Page, path: string) =>
  dblclick(page, sharedByRunningAccount(page, path)),
{tier: 'ui', description: 'a node under My stuff > Shared with me > <the account the feature started with>'});

/* A project opened from its card loads its tables first (data sync re-runs their creation scripts, a database query among
   them) and adds its views after: under several workers that outlasts a check's 15 s. The platform says when the open is
   done (grok.events.onProjectOpened), and an error balloon or the Data loading error dialog that it will not be, so the
   wait keeps its budget in a @known-failure scenario, where a fixed open would not fit in the narrowed one. An open that
   is meant to end in an error is claimed after a plain double click. */
export const doubleClickOpensProject = When('user double-clicks on {element} and the project opens', async (page: Page, target: ElementRef) => {
  await page.evaluate(() => {
    const w = window as any;
    for (const sub of w.__bddProjectOpened?.subs ?? [])
      sub.unsubscribe();
    const state: {opened: boolean; error: string; subs: {unsubscribe(): void}[]} = {opened: false, error: '', subs: []};
    state.subs = [grok.events.onProjectOpened.subscribe(() => { state.opened = true; }),
      grok.events.onEvent('d4-balloon-shown').subscribe((a: any) => {
        if (a?.args?.type === 'error' && !state.error)
          state.error = String(a?.args?.message ?? '');
      })];
    w.__bddProjectOpened = state;
  });
  await dblclick(page, target);
  const message = `a project opened by the double click on ${target.phrase}`;
  let outcome = 'loading';
  await expect.poll(async () => outcome = await page.evaluate(() => {
    const state = (window as any).__bddProjectOpened;
    const loadingError = Array.from(document.querySelectorAll('.d4-dialog-title, .u2-dialog-title-text'))
      .some((t) => t.textContent?.trim() === 'Data loading error');
    return state?.opened ? 'opened' : state?.error ? `an error balloon: ${state.error}` : loadingError ? 'the Data loading error dialog' : 'loading';
  }), {message, timeout: 120000}).not.toBe('loading');
  await page.evaluate(() => {
    for (const sub of (window as any).__bddProjectOpened?.subs ?? [])
      sub.unsubscribe();
  });
  expect(outcome, message).toBe('opened');
}, {tier: 'ui', description: 'the double click, then grok.events.onProjectOpened on a 120 s budget (kept in a @known-failure scenario): the tables loaded, the views on their way; an error balloon or the Data loading error dialog ends the wait as a failure'});

export const dragShared = When('user drags {string} shared by the running account to {string} shared by the running account',
  (page: Page, source: string, target: string) => drag(page, sharedByRunningAccount(page, source), sharedByRunningAccount(page, target)),
  {tier: 'ui', description: 'one node under My stuff > Shared with me > <the account the feature started with> onto another'});

export const openSharedMenu = When('user opens the context menu of {string} shared by the running account',
  async (page: Page, path: string) => {
    await openContextMenuOf(page, sharedByRunningAccount(page, path));
  }, {tier: 'ui', description: 'right-clicks a node under My stuff > Shared with me > <the account the feature started with>, and leaves the menu open for menu item checks'});

export const pickFromSharedMenu = When('user picks {string} from the context menu of {string} shared by the running account',
  async (page: Page, menuPath: string, path: string) => {
    await openContextMenuOf(page, sharedByRunningAccount(page, path));
    await pickMenuPath(page, menuPath);
  }, {tier: 'ui', description: 'right-clicks a node under My stuff > Shared with me > <the account the feature started with>'});

export const sharedShouldBe = Then('{string} shared by the running account should be {state}', (page: Page, path: string, state: State) =>
  expectState(page, sharedByRunningAccount(page, path), state),
{tier: 'ui', description: 'a node under My stuff > Shared with me > <the account the feature started with>'});

/* My stuff names an entity bucket "My scripts" for an account with a home share and "Scripts" for one
   without (project_meta.dart), so the bucket is resolved to whichever the stand renders. A bucket is
   listed only while the account owns such an entity, so an absent bucket lists nothing. */
async function myStuffBucket(page: Page, type: string): Promise<string | null> {
  const names = [`My-stuff---My-${type.toLowerCase()}`, `My-stuff---${type}`];
  const tree = page.locator('.grok-view-browse [role="tree"], .layout-browse [role="tree"]');
  for (const name of names) {
    if (await tree.locator(`[name="tree-${cssString(name)}"]`).count() > 0)
      return name;
  }
  return null;
}

async function waitForMyStuffBucket(page: Page, type: string): Promise<string> {
  let found: string | null = null;
  await expect.poll(async () => found = await myStuffBucket(page, type),
    {message: `the "${type}" bucket of My stuff`, timeout: pollMs(15000)}).not.toBeNull();
  return found!;
}

const dashed = (s: string) => s.trim().replace(/\s*>\s*/g, '---').replace(/\s+/g, '-');

export const expandMyStuffBucket = When('user expands the {string} bucket of My stuff', async (page: Page, type: string) =>
  setExpanded(page, el(`${await waitForMyStuffBucket(page, type)} tree node inside browse tree`), true),
{tier: 'ui', description: 'the bucket of an entity type under My stuff, "Scripts" or "My scripts" as the stand names it'});

export const listedInMyStuffBucket = Then('{string} should be listed in the {string} bucket of My stuff', async (page: Page, name: string, type: string) => {
  const bucket = await waitForMyStuffBucket(page, type);
  await expect.poll(() => page.locator(`[name="tree-${cssString(`${bucket}---${dashed(name)}`)}"]`).count(),
    {message: `${name} under My stuff > ${bucket}`}).toBeGreaterThan(0);
}, {tier: 'ui', description: 'a node under the bucket of an entity type in My stuff, whichever name the stand gives the bucket'});

export const notListedInMyStuffBucket = Then('{string} should not be listed in the {string} bucket of My stuff', async (page: Page, name: string, type: string) => {
  const bucket = await myStuffBucket(page, type);
  if (bucket == null)
    return;
  // a collapsed bucket has not loaded its children, so it lists nothing whatever is on the server
  await expectState(page, el(`${bucket} tree node inside browse tree`), 'expanded');
  await expect.poll(() => page.locator(`[name="tree-${cssString(`${bucket}---${dashed(name)}`)}"]`).count(),
    {message: `${name} under My stuff > ${bucket}`}).toBe(0);
}, {tier: 'ui', description: 'no such node under the expanded bucket of an entity type in My stuff (a collapsed one fails the claim); a bucket the stand does not list at all lists nothing'});

export const clickInMyStuffBucket = When('user clicks on {string} in the {string} bucket of My stuff', async (page: Page, name: string, type: string) =>
  click(page, el(`${await waitForMyStuffBucket(page, type)}---${dashed(name)} tree node inside browse tree`)),
{tier: 'ui', description: 'a single click on the node: Browse previews what it holds'});

// Space and group name filters miss existing entities, so names are matched after reading every page.
type NamedSource = 'spaces' | 'models' | 'groups' | 'queries' | 'scripts' | 'connections';
type CleanupSource = NamedSource | 'projects' | 'tables';
type ServerEntity = {id: string; name: string; friendlyName: string; author?: string; nqName?: string; createdOn: number;
  children?: string[]};
type CleanupStage = {source: CleanupSource; ids: string[]};

/** `authors` reads who made each one and its namespace, for the user's own cleanups: a group or a space
 * can have no author, whose getter then throws. */
async function serverEntities(page: Page, source: CleanupSource, filter = '',
  children = true, authors = false): Promise<ServerEntity[]> {
  return page.evaluate(async ([src, query, withChildren, withAuthors]) => {
    try {
      // The tables gallery hides system tables, including training artifacts.
      let data = (src === 'tables' ? grok.dapi.entities : grok.dapi[src]).order('id');
      const filters = [src === 'tables' ? 'entityType.name = "TableInfo"' : '', query].filter(Boolean);
      if (filters.length > 0)
        data = data.filter(filters.map((filter) => `(${filter})`).join(' and '));
      if (src === 'projects' && withChildren)
        data = data.include('children');
      const result: ServerEntity[] = [];
      for (let pageNumber = 1; ; pageNumber++) {
        const entities = await data.list({pageSize: 1000, pageNumber});
        for (const entity of entities)
          result.push({id: entity.id, name: entity.name, friendlyName: entity.friendlyName,
            author: withAuthors ? String(entity.author?.id ?? '') : undefined,
            nqName: withAuthors ? String(entity.nqName ?? '') : undefined, createdOn: entity.createdOn?.valueOf() ?? 0,
            // a project can hold a child whose entity is gone: one of those must not fail the listing
            children: src === 'projects' && withChildren ?
              entity.children.filter(Boolean).map((child: any) => child.id) : undefined});
        if (entities.length < 1000)
          return result;
      }
    }
    catch (error) {
      // Dart ApiException loses its message when Playwright serializes it directly.
      throw new Error(`${src} list: ${(error as any)?.message ?? String(error)}`);
    }
  }, [source, filter, children, authors] as [CleanupSource, string, boolean, boolean]);
}

/* groups.delete refuses a group holding a global permission, and an entity delete orphans the grant. */
async function deleteGlobalGrantsOf(page: Page, entity: ServerEntity): Promise<void> {
  const api = await serverRequests(page);
  for (const grant of await api.get<{id: string; userGroup?: {id: string}}[]>(`/privileges/permissions/?groupId=${entity.id}&global=true`))
    if (grant.userGroup?.id === entity.id)
      await api.remove(`/privileges/permissions/${grant.id}`);
}

/** The wrapper project, the model and — when this run made it and no other model uses it — the training table:
 * what deleting a model leaves behind (the server's model delete keeps both), in the order they go. */
async function modelStages(page: Page, modelId: string, owner: Owner, createdAfter: number): Promise<CleanupStage[]> {
  const stages: CleanupStage[] = [{source: 'models', ids: [modelId]}];
  const training: {id: string; owned: boolean} | null = await page.evaluate(async ([id, ownerId, cutoff]) => {
    try {
      const model = await grok.dapi.models.include('trainedOn').find(id);
      const table = await grok.functions.call('Get', {object: model, propertyName: 'trainedOn'});
      if (!table)
        return null;
      const saved = await grok.dapi.tables.find(table.id);
      return {id: table.id, owned: saved != null && model.author.id === ownerId && saved.author.id === ownerId &&
        model.createdOn.valueOf() > cutoff && saved.createdOn.valueOf() > cutoff};
    }
    catch (error) {
      throw new Error(`model ${id} trainedOn lookup: ${(error as any)?.message ?? String(error)}`);
    }
  }, [modelId, owner.id, createdAfter] as [string, string, number]);
  const wrappers = await serverEntities(page, 'projects',
    `isEntity = true and isPackage = false and relations.entity.id = "${modelId}"`);
  for (const wrapper of wrappers)
    if (wrapper.children?.length !== 1 || wrapper.children[0] !== modelId)
      throw new Error(`project ${wrapper.id} has children outside model ${modelId}; it was retained`);
  stages.unshift({source: 'projects', ids: wrappers.map((wrapper) => wrapper.id)});
  // trainedOn is a used table: require a new artifact by this run's user and no other model.
  if (training?.owned) {
    const users = await serverEntities(page, 'models', `trainedOn.id = "${training.id}"`);
    if (!users.some((model) => model.id === modelId))
      throw new Error(`the training-table lookup did not return model ${modelId}; ownership is unverified`);
    if (users.length === 1)
      stages.push({source: 'tables', ids: [training.id]});
  }
  return stages;
}

/* A model deleted through the gallery takes the way to its training table and wrapper project with it:
   the model cleanups of a page share what they found, and the count claim records a model while it lives. */
const modelCleanups = new WeakMap<Page, {owner: Owner; createdAfter: number; pending: Map<string, CleanupStage[]>}>();

async function recordModelArtifacts(page: Page, names: string[]): Promise<void> {
  const run = modelCleanups.get(page);
  if (!run)
    return;
  for (const model of await serverEntities(page, 'models'))
    if ((names.includes(model.friendlyName) || names.includes(model.name)) && !run.pending.has(model.id))
      run.pending.set(model.id, await modelStages(page, model.id, run.owner, run.createdAfter));
}

/** `own` keeps to the running user's entities, for a name other users have too. */
function namedCleanup(page: Page, source: NamedSource, what: string, names: string[], own = false): () => Promise<void> {
  const families = fixtureFamilies(names);
  let createdAfter: number | undefined;
  let owner: Owner | undefined;
  let pending = new Map<string, CleanupStage[]>();
  return async () => {
    await expect.poll(async () => {
      try {
        if ((source === 'models' || own) && owner === undefined)
          owner = await currentOwner(page);
        // the server's Date header is in whole seconds
        if (source === 'models' && createdAfter === undefined) {
          createdAfter = await serverNow(page) + 1000;
          const shared = modelCleanups.get(page);
          pending = shared?.pending ?? pending;
          modelCleanups.set(page, {owner: owner!, createdAfter, pending});
        }
        const named = (await serverEntities(page, source, '', true, own)).filter((entity) => (!own || ownedBy(entity, owner!)) &&
          (names.includes(entity.friendlyName) || names.includes(entity.name) || isStaleFixture(entity, families)));
        for (const entity of named) {
          if (pending.has(entity.id))
            continue;
          pending.set(entity.id, source === 'models' ? await modelStages(page, entity.id, owner!, createdAfter!) : [{source, ids: [entity.id]}]);
        }
        const left: string[] = [];
        for (const [modelId, stages] of pending) {
          while (stages.length > 0) {
            const stage = stages[0];
            // Only projects and tables answer an ID filter reliably; every other source is verified
            // against the complete listing, as spaces and groups had to be.
            const filter = stage.source === 'projects' || stage.source === 'tables' ?
              stage.ids.map((id) => `id = "${id}"`).join(' or ') : '';
            const entities = stage.ids.length === 0 ? [] : (await serverEntities(page, stage.source, filter))
              .filter((entity) => stage.ids.includes(entity.id));
            if (entities.length === 0) {
              stages.shift();
              continue;
            }
            for (const entity of entities) {
              try {
                if (stage.source === 'tables' &&
                  (await serverEntities(page, 'models', `trainedOn.id = "${entity.id}"`)).length > 0)
                  throw new Error(`training table ${entity.id} is still used by another model; it was retained`);
                // a chat outlives the entity it is about and then throws in every profile's chat
                // listing: the sources whose features post one delete it first
                if (['groups', 'queries', 'scripts', 'connections'].includes(stage.source))
                  await deleteChatsOf(page, entity.id);
                if (stage.source === 'groups')
                  await deleteGlobalGrantsOf(page, entity);
                await page.evaluate(async ([src, id, ownerId]) => {
                  let operation = 'lookup';
                  try {
                    // Project find expands every child; the listed wrapper is sufficient to delete it.
                    const entity = src === 'projects' ?
                      await grok.dapi.projects.filter(`id = "${id}"`).include('children').first() :
                      await grok.dapi[src].find(id);
                    if (!entity)
                      return;
                    if (entity.id !== id)
                      throw new Error(`the lookup returned ${entity.id} instead of ${id}; it was retained`);
                    // a model the gallery deleted leaves its wrapper with no children
                    if (src === 'projects' && (entity.children.length > 1 || (entity.children.length === 1 && entity.children[0].id !== ownerId)))
                      throw new Error(`project ${id} has children outside model ${ownerId}; it was retained`);
                    operation = 'delete';
                    await grok.dapi[src].delete(entity);
                  }
                  catch (error) {
                    throw new Error(`${src} ${id} ${operation}: ${(error as any)?.message ?? String(error)}`);
                  }
                }, [stage.source, entity.id, modelId] as [CleanupSource, string, string]);
                left.push(`${stage.source} ${entity.id}`);
              }
              catch (error) {
                left.push(`${stage.source} ${entity.id}: ${String(error)}`);
              }
            }
            break;
          }
        }
        return left;
      }
      catch (error) {
        return [`the listing or artifact lookup failed: ${String(error)}`];
      }
    }, {message: `${what} still on the server under ${names.join(', ')}`, timeout: pollMs(60000)}).toEqual([]);
  };
}

/** The entities under any of the names (comma-separated), counted together from one listing. */
async function expectNamedCount(page: Page, source: CleanupSource, what: string, list: string,
  count: number): Promise<void> {
  const names = namesOf(list);
  // A server filter can only hide an entity, so it narrows a claim that some exist, never one that none do;
  // a count needs no children, whose listing takes minutes on dev.
  const filter = source === 'projects' && count > 0 ?
    names.map((n) => `name = ${JSON.stringify(n)} or friendlyName = ${JSON.stringify(n)}`).join(' or ') : '';
  await expect.poll(async () => {
    try {
      return (await serverEntities(page, source, filter, false))
        .filter((entity) => names.includes(entity.friendlyName) || names.includes(entity.name)).length;
    }
    catch (error) {
      return `the listing failed: ${String(error)}`;
    }
  }, {message: `${what} the server holds under ${names.map((n) => `"${n}"`).join(', ')}`,
    timeout: pollMs(60000)}).toBe(count);
}

const namesOf = (list: string): string[] => list.split(',').map((n) => n.trim()).filter(Boolean);

/** The open Browse tree caches its nodes, so what the API added or deleted shows after a Refresh; the
 * tree rebuilds after it, and a node right-clicked mid-rebuild opens no menu, or another node's. */
async function refreshBrowseTree(page: Page): Promise<boolean> {
  if (await (await locate(page, el('browse panel'))).filter({visible: true}).count() === 0)
    return false;
  const refreshed = await armEvent(page, 'onBrowseTreeRefreshed', pollMs(15000));
  await click(page, el('"Refresh" icon inside browse toolbar'));
  if (!await refreshed())
    throw new Error('the Browse tree did not rebuild after its Refresh (no onBrowseTreeRefreshed)');
  await settleBrowseTree(page, 'refreshed');
  return true;
}

/** The tree is (re)built, or shown as it was. The groups a build reopens still fetch their children when
 * the tree is on the page: a row found then moves as they arrive, and a click aimed at it lands on the row
 * that took its place. Groups filled without that state (Databases adds its sources when their list arrives,
 * Apps its apps once the functions are in) add rows later still, so a built tree counts as settled once its
 * rows have held for a second. */
async function settleBrowseTree(page: Page, how: 'built' | 'refreshed' | 'shown'): Promise<void> {
  await expect.poll(() => page.evaluate(() => document.querySelectorAll('.grok-view-browse .d4-tree-view-group-host[data-state="loading"], ' +
    '.layout-browse .d4-tree-view-group-host[data-state="loading"]').length),
  {message: `Browse tree groups still fetching their children, the tree ${how}`, timeout: pollMs(30000)}).toBe(0);
  if (how === 'shown')
    return;
  let rows = -1;
  let since = Date.now();
  await expect.poll(async () => {
    const now = await page.evaluate(() => document.querySelectorAll('.grok-view-browse .d4-tree-view-node, .layout-browse .d4-tree-view-node').length);
    if (now !== rows) {
      rows = now;
      since = Date.now();
    }
    return Date.now() - since >= 1000;
  }, {message: `the Browse tree rows settling, the tree ${how}`, timeout: pollMs(30000), intervals: [200]}).toBe(true);
}

export const refreshBrowse = When('user refreshes the browse tree', async (page: Page) => {
  if (!await refreshBrowseTree(page))
    throw new Error('the Browse panel is not open: "the browse panel is open" comes first');
}, {tier: 'ui', description: 'the Refresh icon of the Browse toolbar; done when the tree is rebuilt, its groups have fetched their children and its rows have held for a second — a node aimed at earlier is replaced under the pointer'});

export const layoutsDeleted = Given('the layouts named {string} are deleted when the feature ends', async (page: Page, list: string) => {
  const names = namesOf(list);
  const families = fixtureFamilies(names);
  await deleteLayoutsAtEnd(page, `^(${names.map(escapeRegExp).join('|')})$`,
    families.length ? `^(${families.map(escapeRegExp).join('|')})${RUN_SUFFIX.source}` : undefined);
}, {tier: 'api', description: 'the layouts of those names (comma-separated) this account saves during the feature go when it ends, with the projects the saves wrap them in; for a {time} or {run} name, the family\'s layouts over an hour old go now'});

export const noSpaceOnServer = Given('no space named {string} is on the server', async (page: Page, name: string) => {
  const cleanup = namedCleanup(page, 'spaces', 'spaces', namesOf(name));
  atFeatureEnd(page, cleanup);
  await cleanup();
  await refreshBrowseTree(page);
}, {tier: 'api', description: 'deletes earlier fixtures by name (comma-separated), refreshes the open Browse tree and waits for it to rebuild, and deletes them again at feature end'});

/* A space a feature needs but does not test the making of: the Create Space dialog is spaces-create's
   subject, and a root saved through it takes 5–18 s. Made through the API instead; a root is swept by
   name now and at feature end, a child goes with it, and a child finds its parent among the spaces the
   feature made. */
const madeSpaces = new WeakMap<Page, Map<string, string>>();

async function makeSpace(page: Page, name: string, parent?: string): Promise<void> {
  const made = madeSpaces.get(page) ?? new Map<string, string>();
  madeSpaces.set(page, made);
  const parentId = parent === undefined ? '' : made.get(parent);
  if (parentId === undefined)
    throw new Error(`the space "${parent}" was not made by this feature: "a space named "${parent}" is on the server" comes first`);
  if (parent === undefined) {
    const cleanup = namedCleanup(page, 'spaces', 'spaces', [name]);
    atFeatureEnd(page, () => {
      made.clear();
      return cleanup();
    });
    await cleanup();
  }
  made.set(name, await page.evaluate(async ([n, p]) =>
    String((p ? await grok.dapi.spaces.id(p).addSubspace(n) : await grok.dapi.spaces.createRootSpace(n)).id), [name, parentId]));
  await refreshBrowseTree(page);
}

export const spaceOnServer = Given('a space named {string} is on the server', (page: Page, name: string) => makeSpace(page, name),
  {tier: 'api', description: 'a root space made through the API after one of that name is swept, and swept again (with its children) at feature end; the open Browse tree is refreshed'});

export const childSpaceOnServer = Given('a space named {string} under {string} is on the server', (page: Page, name: string, parent: string) =>
  makeSpace(page, name, parent),
{tier: 'api', description: 'a child space made through the API under a space this feature made first; it goes with that root at feature end'});

/** A schema goes before the entity type it applies to. A schema has no creation date, so a {time} name
 * dates itself: its family's members over an hour old are what a run that was killed left. */
async function removeStickyMetaFixtures(page: Page, schema: string, type: string): Promise<void> {
  const families = fixtureFamilies([schema, type]);
  const doomed = (name: string) => name === schema || name === type ||
    isStaleFixture({name, friendlyName: '', createdOn: Number(RUN_SUFFIX.exec(name)?.[1]) || 0}, families);
  const present = () => page.evaluate(async () => ({
    schemas: (await grok.dapi.stickyMeta.getSchemas()).map((s: any) => String(s.name)),
    types: (await grok.dapi.entityTypes.list()).map((t: any) => String(t.name)),
  }));
  const before = await present();
  await page.evaluate(async ([schemas, types]) => {
    // the JS Schema has no id getter although deleteSchema takes the id: read it off the Dart entity
    const idOf = (s: any) => (window as any).grok_Entity_Get_Id(s.dart);
    for (const s of await grok.dapi.stickyMeta.getSchemas())
      if (schemas.includes(s.name))
        await grok.dapi.stickyMeta.deleteSchema(idOf(s));
    for (const t of await grok.dapi.entityTypes.list())
      if (types.includes(t.name))
        await grok.dapi.entityTypes.delete(t);
  }, [before.schemas.filter(doomed), before.types.filter(doomed)]);
  await expect.poll(async () => {
    const now = await present();
    return [...now.schemas, ...now.types].filter(doomed);
  }, {message: `Sticky Meta schemas and entity types still on the server under ${schema}, ${type}`, intervals: [250, 500, 1000]}).toEqual([]);
}

export const stickyMetaFixturesGone = Given('the Sticky Meta schema {string} and entity type {string} are removed now and at feature end',
  async (page: Page, schema: string, type: string) => {
    await removeStickyMetaFixtures(page, schema, type);
    atFeatureEnd(page, () => removeStickyMetaFixtures(page, schema, type));
  }, {tier: 'api', description: 'by name, and for a {time} name its family\'s members over an hour old; each time read back from the server'});

const stickyMetaHeld = (page: Page) => page.evaluate(async () => ({
  schemas: Object.fromEntries((await grok.dapi.stickyMeta.getSchemas()).map((s: any) =>
    [String(s.name), s.properties.map((p: any) => `${p.name}: ${p.propertyType}`).sort().join(', ')])),
  types: (await grok.dapi.entityTypes.list()).map((t: any) => String(t.name)),
}));

/* The schema a feature writes values under, made as the New Entity Type and New Schema dialogs make it (a type
   matching molecules, the properties in order) — those dialogs are schema-and-type's subject. */
export const stickyMetaSchemaOnServer = Given('a Sticky Meta schema {string} for molecules, with the entity type {string}, is on the server with the properties:',
  async (page: Page, schema: string, type: string, rows: string[][]) => {
    await removeStickyMetaFixtures(page, schema, type);
    atFeatureEnd(page, () => removeStickyMetaFixtures(page, schema, type));
    await page.evaluate(([s, t, props]) => grok.dapi.stickyMeta.createSchema(s, [{name: t, matchBy: 'semtype=molecule'}],
      props.map(([name, propertyType]) => ({name, type: propertyType}))), [schema, type, rows] as [string, string, string[][]]);
    const want = rows.map(([name, propertyType]) => `${name}: ${propertyType}`).sort().join(', ');
    await expect.poll(async () => {
      const held = await stickyMetaHeld(page);
      return `${held.schemas[schema] ?? 'no schema'} | ${held.types.includes(type) ? type : 'no entity type'}`;
    }, {message: `the Sticky Meta schema "${schema}" and its entity type on the server`}).toBe(`${want} | ${type}`);
  }, {tier: 'api', description: 'rows | property | type |; removed now and at feature end as `the Sticky Meta schema … and entity type … are removed` does, read back from the server'});

export const stickyMetaSchemaDeleted = Given('the Sticky Meta schema {string} is deleted on the server', async (page: Page, schema: string) => {
  await page.evaluate(async (name) => {
    for (const s of await grok.dapi.stickyMeta.getSchemas())
      if (s.name === name)
        await grok.dapi.stickyMeta.deleteSchema((window as any).grok_Entity_Get_Id(s.dart));
  }, schema);
  await expect.poll(async () => schema in (await stickyMetaHeld(page)).schemas, {message: `the Sticky Meta schema "${schema}" on the server`}).toBe(false);
}, {tier: 'api', description: 'the schema alone, its entity type kept — what the Schemas gallery\'s Delete does, without the walk'});

export const stickyMetaSchemaHeld = Then('the Sticky Meta schema {string} should be on the server with the properties {string}', async (page: Page, schema: string, list: string) => {
  const want = list.split(/\s*,\s*/).filter(Boolean).sort().join(', ');
  await expect.poll(async () => (await stickyMetaHeld(page)).schemas[schema] ?? 'no such schema',
    {message: `the properties of the Sticky Meta schema "${schema}" on the server`}).toBe(want);
}, {tier: 'api', description: '"name: type, …" in any order (the server keeps none) — the types the Edit schema dialog shows no control for'});

export const noStickyMetaSchema = Then('no Sticky Meta schema named {string} should be on the server', async (page: Page, schema: string) => {
  await expect.poll(async () => schema in (await stickyMetaHeld(page)).schemas, {message: `the Sticky Meta schema "${schema}" on the server`}).toBe(false);
}, {tier: 'api'});

export const entityTypeHeld = Then('the entity type {string} should be on the server', async (page: Page, type: string) => {
  await expect.poll(async () => (await stickyMetaHeld(page)).types.includes(type), {message: `the entity type "${type}" on the server`}).toBe(true);
}, {tier: 'api'});

export const noEntityType = Then('no entity type named {string} should be on the server', async (page: Page, type: string) => {
  await expect.poll(async () => (await stickyMetaHeld(page)).types.includes(type), {message: `the entity type "${type}" on the server`}).toBe(false);
}, {tier: 'api'});

/* A space is listed once its save returns, and the save of a ROOT space is slow: 4.8 s alone and
   18 s with four features creating at once on a local stand (2026-09-10); the claim right after OK
   owns the budget the dialog-close claim does. */
export const spacesOnServer = Then('{int} space(s) named {string} should be on the server', (page: Page, count: number, name: string) =>
  expectNamedCount(page, 'spaces', 'spaces', name, count),
{tier: 'api', description: 'what the server holds, not what the tree draws — the refusal of a duplicate is a space that was never created'});

/* --- queries, scripts and connections -----------------------------------------------------------
   The entities a Queries, Scripts or Connections feature saves. Each is cleaned like a space: the
   complete listing (a name filter misses rows, and a grok name differs from the friendly one —
   "BDD-Q-x" is saved as "BDDQX"), the chats posted on it first, and the {run}/{time} family of a
   run that was killed swept with it. */

export const noQueryOnServer = Given('no query named {string} is on the server', async (page: Page, name: string) => {
  const cleanup = namedCleanup(page, 'queries', 'queries', namesOf(name));
  atFeatureEnd(page, cleanup);
  await cleanup();
}, {tier: 'api', description: 'deletes what an earlier run left under those names (comma-separated) with their chats, and again at feature end — verified gone'});

export const queriesOnServer = Then('{int} query/queries named {string} should be on the server', (page: Page, count: number, name: string) =>
  expectNamedCount(page, 'queries', 'queries', name, count),
{tier: 'api', description: 'what the server holds, by friendly or grok name — not what the tree draws'});

export const noScriptOnServer = Given('no script named {string} is on the server', async (page: Page, name: string) => {
  const cleanup = namedCleanup(page, 'scripts', 'scripts', namesOf(name));
  atFeatureEnd(page, cleanup);
  await cleanup();
}, {tier: 'api', description: 'deletes it (and its chats) now and again at feature end, whatever a scenario saved under the name'});

export const scriptsOnServer = Then('{int} script(s) named {string} should be on the server', (page: Page, count: number, name: string) =>
  expectNamedCount(page, 'scripts', 'scripts', name, count), {tier: 'api'});

/* The script view's path names the script it shows, and the server listing can see a new script before the
   client has its grok name: the script is read back by that id. A script the server had before the Save (one
   the view opened) is not this feature's to delete. */
export const saveScript = When('user saves the script', async (page: Page) => {
  const scriptOfView = () => page.evaluate(async () => {
    const id = String(grok.shell.v?.path ?? '').match(/^\/script\/([^/?#]+)/)?.[1];
    const script = id ? await grok.dapi.scripts.find(id).catch(() => null) : null;
    return script ? {id: String(script.id), name: String(script.name), nqName: String(script.nqName)} : null;
  });
  const opened = (await scriptOfView())?.id;
  const save = page.locator('[name="button-Save"]').filter({visible: true}).first();
  await save.click();
  await expect(save, 'the Save button after the save').toHaveText('Saved', {timeout: pollMs(60000)});
  let saved: SavedScript | null = null;
  await expect.poll(async () => (saved = await scriptOfView()) !== null,
    {message: "the script view's script on the server", timeout: pollMs(60000), intervals: [250, 500, 1000]}).toBe(true);
  const script = saved!;
  rememberSavedScript(page, script);
  atFeatureEnd(page, async () => rememberSavedScript(page, null));
  if (script.id === opened)
    return;
  atFeatureEnd(page, async () => {
    await deleteChatsOf(page, script.id);
    const gone = () => page.evaluate(async (id) => {
      const found = await grok.dapi.scripts.find(id).catch(() => null);
      if (found)
        await grok.dapi.scripts.delete(found);
      return found == null;
    }, script.id);
    await expect.poll(gone, {message: `the saved script "${script.name}" still on the server`, timeout: pollMs(30000), intervals: [250, 500, 1000]}).toBe(true);
  });
}, {tier: 'ui', description: 'the ribbon Save of the script view, done when it reads "Saved" and the server holds the script; a script it made goes with its chats at feature end'});

export const noConnectionOnServer = Given('no connection named {string} is on the server', async (page: Page, name: string) => {
  const cleanup = namedCleanup(page, 'connections', 'connections', namesOf(name));
  atFeatureEnd(page, cleanup);
  await cleanup();
}, {tier: 'api', description: 'deletes what an earlier run left under those names (comma-separated) with their chats, and again at feature end — verified gone'});

export const connectionsOnServer = Then('{int} connection(s) named {string} should be on the server', (page: Page, count: number, name: string) =>
  expectNamedCount(page, 'connections', 'connections', name, count),
{tier: 'api', description: 'what the server holds, not what the tree draws'});

// a connection's queries go before it: the query's line comes first, and the cleanups run in that order
export const ownQueryGone = Given('the user\'s own query {string} is removed now and at feature end', async (page: Page, name: string) => {
  silent(page);
  const cleanup = namedCleanup(page, 'queries', 'queries', [name], true);
  atFeatureEnd(page, cleanup);
  await cleanup();
}, {tier: 'api', description: 'the running user\'s queries of that name go now and at feature end, with their chats — verified gone; other users\' and packages\' stay'});

export const ownConnectionGone = Given('the user\'s own connection {string} is removed now and at feature end', async (page: Page, name: string) => {
  silent(page);
  const cleanup = namedCleanup(page, 'connections', 'connections', [name], true);
  atFeatureEnd(page, cleanup);
  await cleanup();
}, {tier: 'api', description: 'the running user\'s connections of that name go now and at feature end, with their chats — verified gone; other users\' and packages\' stay'});

/** A script saved through the JS API: the doc string is the script, with the `name:` header set to
 * the name the feature uses (its comment character follows the language of the body). */
export const scriptOnServer = Given('a script {string} is on the server:', async (page: Page, name: string, body: string) => {
  const cleanup = namedCleanup(page, 'scripts', 'scripts', [name]);
  atFeatureEnd(page, cleanup);
  await cleanup();
  const lines = body.split(/\r?\n/).filter((line) => !/^\s*(#|\/\/)name:/.test(line));
  const comment = /^\s*\/\//.test(lines.find((line) => /^\s*(#|\/\/)language:/.test(line)) ?? '') ? '//' : '#';
  await page.evaluate(async (text) => { await grok.dapi.scripts.save(DG.Script.create(text)); },
    [`${comment}name: ${name}`, ...lines].join('\n'));
  await expectNamedCount(page, 'scripts', 'scripts', name, 1);
}, {tier: 'api', description: 'saved through the JS API under that name; deleted with its chats at feature end'});

/* --- access requests -----------------------------------------------------------------------------
   A request for a permission outlives its entity (permission_requests keeps no foreign key), and only
   its resolution takes it off the lists of those who can grant: a request a scenario left pending is
   denied at feature end, before the script goes. */
type PendingRequest = {id: string; entityId: string};
const pendingRequests = (page: Page): Promise<PendingRequest[]> => page.evaluate(async () => {
  const pending = await grok.dapi.permissions.listRequests();
  return [...pending.permissionRequests.map((r: any) => ({id: String(r.id), entityId: String(r.entityId ?? '')})),
    ...pending.membershipRequests.map((r: any) => ({id: String(r.id), entityId: ''}))];
});

// the ids of the scripts the feature placed: an account that may not see a script cannot look its link up
const placedScripts = new WeakMap<Page, Map<string, string>>();

export const openScriptLink = When('user opens the link of the script {string}', async (page: Page, script: string) => {
  const id = placedScripts.get(page)?.get(script);
  if (!id)
    throw new Error(`the script "${script}" was not placed by this feature: "the script "${script}" is in the space …" comes first`);
  // the link is answered by the server: with the script's view, or with a balloon that says why not
  await page.evaluate((p) => {
    (window as any).__bddLinkFrom = {view: `${grok.shell.v?.type}:${grok.shell.v?.name}`, balloons: document.querySelectorAll('.d4-balloon').length};
    grok.shell.route(p);
  }, `/e/${id}`);
  await page.waitForFunction(() => {
    const from = (window as any).__bddLinkFrom;
    return `${grok.shell.v?.type}:${grok.shell.v?.name}` !== from.view || document.querySelectorAll('.d4-balloon').length > from.balloons;
  }, null, {timeout: pollMs(30000), polling: 100});
}, {tier: 'api', description: 'follows the script\'s link (/e/<id>) inside the running app, as a link someone sent does (grok.shell.route) — whoever is signed in, with or without access to it; done when the link is answered, by another view or by a balloon'});

/* The owner's side of a request while the page is the requester's: the No access view turns into the object when
   the approval reaches it, and only an approval from outside the page shows that. */
export const ownerApprovesScriptRequest = When('the running account approves the access request for the script {string} through the API', async (page: Page, script: string) => {
  const id = placedScripts.get(page)?.get(script);
  const own = ownSessions.get(page);
  if (!id)
    throw new Error(`the script "${script}" was not placed by this feature: "the script "${script}" is in the space …" comes first`);
  if (!own)
    throw new Error('the feature has not signed in as another account: the running account approves in the Access requests view');
  const api = await serverRequests(page, own.token);
  let request = '';
  await expect.poll(async () => {
    const pending = await api.get<{permissionRequests?: {id: string; entityId?: string}[]}>('/privileges/requests');
    request = (pending.permissionRequests ?? []).find((r) => r.entityId === id)?.id ?? '';
    return request !== '';
  }, {message: `a pending access request for the script "${script}" among those the running account can resolve`, timeout: pollMs(15000)}).toBe(true);
  await api.post(`/privileges/requests/${request}/approve`, {});
}, {tier: 'api', description: 'the request another account filed for a script this feature placed, approved as asked with the session of the account the feature started with, while the other account stays signed in on the page'});

export const scriptInSpace = Given('the script {string} is in the space {string}', async (page: Page, script: string, space: string) => {
  const spaceId = madeSpaces.get(page)?.get(space);
  if (!spaceId)
    throw new Error(`the space "${space}" was not made by this feature: "a space named "${space}" is on the server" comes first`);
  const found = (await serverEntities(page, 'scripts', '', false)).filter((s) => s.friendlyName === script || s.name === script);
  if (found.length !== 1)
    throw new Error(`${found.length} scripts named "${script}" on the server: "a script "${script}" is on the server:" comes first`);
  const id = found[0].id;
  const placed = placedScripts.get(page) ?? new Map<string, string>();
  placedScripts.set(page, placed);
  placed.set(script, id);
  atFeatureEnd(page, async () => {
    placed.delete(script);
    await page.evaluate(async (ids) => {
      for (const request of ids)
        await grok.dapi.permissions.denyRequest(request);
    }, (await pendingRequests(page)).filter((r) => r.entityId === id).map((r) => r.id));
    await expect.poll(async () => (await pendingRequests(page)).filter((r) => r.entityId === id).length,
      {message: `the pending access requests for the script "${script}"`, timeout: pollMs(15000)}).toBe(0);
  }, true);
  await page.evaluate(([s, e]) => grok.dapi.spaces.id(s).addEntity(e), [spaceId, id]);
  await expect.poll(() => page.evaluate(async ([s, e]) =>
    (await grok.dapi.projects.include('children').find(s)).children.filter(Boolean).some((child: any) => child.id === e), [spaceId, id]),
  {message: `the script "${script}" among the entities of the space "${space}"`, timeout: pollMs(30000)}).toBe(true);
  await refreshBrowseTree(page);
}, {tier: 'api', description: 'a script this feature saved, moved into a space it made (not linked), read back from the space; the access requests still pending for the script are denied at feature end'});

/* The count sits beside the caption of Browse > Platform > Access requests, and of Platform while it is
   collapsed (browse_panel_tree.dart `showRequests`). A stand can hold requests other than the feature's, so
   the number claimed is the server's, and no request means no badge. */
export const requestsBadge = Then('{element} should show the count of the access requests to resolve', async (page: Page, target: ElementRef) => {
  const badge = (await locate(page, target)).filter({visible: true}).first().locator('span.badge');
  await expect.poll(async () => {
    const shown = await badge.count() === 0 ? '0' : (await badge.first().textContent() ?? '').trim();
    const server = String((await pendingRequests(page)).length);
    return shown === server ? 'the same' : `${shown} on the badge, ${server} on the server`;
  }, {message: `the count badge of ${target.phrase} against the requests the signed-in account can resolve`, timeout: pollMs(30000)})
    .toBe('the same');
}, {tier: 'ui', description: 'the badge beside the caption of a Browse tree node equals the number of permission and membership requests the server lists for the signed-in account to resolve; no badge when there are none'});

/** A SQL query saved on the connection (its nqName) through the JS API, the platform reading its text as it reads a
 * query's (the `--input:` header lines give it its parameters); an earlier one of the name goes first, and it is
 * deleted with its chats at feature end. */
async function saveQuery(page: Page, name: string, connection: string, sql: string): Promise<void> {
  const cleanup = namedCleanup(page, 'queries', 'queries', [name]);
  atFeatureEnd(page, cleanup);
  await cleanup();
  await page.evaluate(async ([n, c, s]) => {
    const conn = (await grok.dapi.connections.filter(`name = ${JSON.stringify(c.split(':').pop())}`).list())
      .find((x: any) => x.nqName === c);
    if (!conn)
      throw new Error(`no connection ${c}`);
    await grok.dapi.queries.save(conn.query(n, s));
  }, [name, connection, sql] as [string, string, string]);
  await expectNamedCount(page, 'queries', 'queries', name, 1);
  await refreshBrowseTree(page);
}

export const queryOnServer = Given('a query {string} on {string} reads {string}', (page: Page, name: string, connection: string, sql: string) =>
  saveQuery(page, name, connection, sql),
{tier: 'api', description: 'a SQL query saved on the connection (its nqName, "System:Datagrok") through the JS API; an earlier one of the name goes first, and it is deleted with its chats at feature end'});

export const queryTextOnServer = Given('a query {string} on {string} is on the server:', (page: Page, name: string, connection: string, text: string) =>
  saveQuery(page, name, connection, text),
{tier: 'api', description: 'a query saved on the connection (its nqName) through the JS API, its text the doc string: header lines such as `--input: string pattern {semType: Molecule}` give it its parameters, as in a query file; an earlier one of the name goes first, and it is deleted with its chats at feature end'});

/** The coordinates of a data source without its credentials: Postgres points at the Northwind of
 * the stand's test server, any other source copies the parameters of its Samples Northwind. A
 * connection saved without `connString` and `ssl` answers every test with a bare HTTP 500, so both
 * are set the way the dialog saves them. */
export const connectionOnServer = Given('a {string} connection named {string} is on the server', async (page: Page, dataSource: string, name: string) => {
  const cleanup = namedCleanup(page, 'connections', 'connections', [name]);
  atFeatureEnd(page, cleanup);
  await cleanup();
  const failed = await page.evaluate(async ([ds, n]) => {
    let params: Record<string, unknown> = {server: 'db.datagrok.ai', port: 54322, db: 'northwind', connString: '', ssl: false};
    if (ds !== 'Postgres') {
      const sample = (await grok.dapi.connections.list({pageSize: 5000}))
        .find((c: any) => c.dataSource === ds && c.friendlyName === 'Northwind' && String(c.nqName).startsWith('Samples:'));
      if (!sample)
        return `no Samples Northwind connection of ${ds} to copy the coordinates from`;
      params = {...(await grok.dapi.connections.find(sample.id)).parameters};
    }
    try {
      await grok.dapi.connections.save(DG.DataConnection.create(n, {dataSource: ds, ...params}));
      return '';
    }
    catch (error: any) {
      // a Dart ApiException loses its message when Playwright serializes it directly
      return `saving the ${ds} connection "${n}": ${error?.message ?? String(error)}`;
    }
  }, [dataSource, name] as [string, string]);
  if (failed)
    throw new Error(failed);
  await expectNamedCount(page, 'connections', 'connections', name, 1);
  await refreshBrowseTree(page);
}, {tier: 'api', description: 'a connection of that data source without credentials, deleted at feature end'});

export const connectionDataSource = Then('the {string} connection on the server should have the data source {string}', async (page: Page, name: string, source: string) => {
  await expect.poll(async () => {
    const list = await page.evaluate(async (n) => (await grok.dapi.connections.list({pageSize: 5000}))
      .filter((c: any) => c.friendlyName === n || c.name === n).map((c: any) => String(c.dataSource)), name);
    return list.length === 1 ? list[0] : `${list.length} connections named "${name}"`;
  }, {message: `the data source of the connection "${name}" on the server`, timeout: pollMs(30000)}).toBe(source);
}, {tier: 'api', description: 'the provider the connection was saved under, not the tree branch it is shown in'});

/* --- capability gates ---------------------------------------------------------------------------
   The suites run on stands that differ: not every one runs Jupyter or reaches an outside database.
   A gate goes right before the first step that needs the capability — in the Background only when every
   scenario needs it from its first step — so the steps before it run on every stand and fail as usual, and
   it skips the rest of the test with the reason when the stand has not got it. Nothing else skips. */

export const standRunsService = Given('the stand runs the {string} service', async (page: Page, service: string) => {
  const gap = serviceGap(await reportedServices(page), service);
  test.skip(gap !== '', `the stand does not run the ${service} service (${gap}) — the rest of this test needs it`);
}, {tier: 'api', description: 'a capability gate: skips the rest of the test when the stand reports the service absent, disabled or not Running; a stand that reports no service health at all (a dev stack) lets it go on'});

export const packageInstalled = Given('the {string} package is installed', async (page: Page, name: string) => {
  // an installed package has its functions registered; the server's package list also holds what a registry
  // offers for installing, and reading it costs a second per gate
  const found = await page.evaluate((n) => DG.Func.find({package: n}).length > 0 ||
    DG.Func.find().some((f: any) => f.package?.friendlyName === n), name);
  test.skip(!found, `the stand has no ${name} package installed — the rest of this test needs it`);
}, {tier: 'api', description: 'a capability gate: a package of that name (or friendly name) is installed on the stand (its functions are registered), or the rest of the test is skipped with the reason'});

export const standServesHelp = Given('the stand serves the help pages', async (page: Page) => {
  // as the help panel reads a page (help_panel.dart): the .md, then the .mdx, and an HTML document is a fallback, not a page
  const missing = await page.evaluate(async () => {
    for (const url of ['/help/visualize/viewers/scatter-plot.md', '/help/visualize/viewers/scatter-plot.mdx']) {
      const response = await fetch(url);
      const text = await response.text();
      if (response.ok && !/^\s*(<!--[\s\S]*?-->\s*)*(<!doctype\s+html\b|<html\b)/i.test(text))
        return '';
    }
    return 'the scatter plot help page is not served';
  });
  test.skip(missing !== '', `${missing} — the rest of this test reads a help page`);
}, {tier: 'api', description: 'a capability gate: the stand serves the help pages the help panel reads, or the rest of the test is skipped with the reason'});

/** The answer of the connection's Grok Connect test, or "N connections named ..." when the name does not
 * resolve to one connection. */
async function connectionTestAnswer(page: Page, name: string): Promise<string> {
  return page.evaluate(async ([n, ms]) => {
    let found = (await grok.dapi.connections.list({pageSize: 5000})).filter((c: any) => c.friendlyName === n || c.name === n);
    // a name learners share (a tutorial's connection) lists other users' copies too: the running user's own is the fixture
    if (found.length > 1) {
      const me = (await grok.dapi.users.current()).id;
      found = found.filter((c: any) => c.author?.id === me);
    }
    if (found.length !== 1)
      return `${found.length} connections named "${n}"`;
    try {
      const connection = await grok.dapi.connections.find(found[0].id);
      return String(await Promise.race([connection.test(),
        new Promise((resolve) => setTimeout(() => resolve(`no answer to the connection test in ${ms / 1000} s`), ms))]));
    }
    catch (error: any) {
      return error?.message ?? String(error);
    }
  }, [name, pollMs(30000)] as [string, number]);
}

export const standReachesConnection = Given('the stand can reach the database of the {string} connection', async (page: Page, name: string) => {
  const answer = await connectionTestAnswer(page, name);
  // the connection itself is the feature's own fixture: its absence is a failure, not a missing capability
  if (/^\d+ connections named/.test(answer))
    throw new Error(`the capability gate needs the connection: ${answer}`);
  test.skip(answer.trim().toLowerCase() !== 'ok', `the stand cannot reach the database of "${name}" (${answer.slice(0, 200)}) — the rest of this test needs it`);
}, {tier: 'api', description: 'a capability gate: the connection answers its Grok Connect test with "ok", or the rest of the test is skipped with the answer'});

/* --- Database meta --------------------------------------------------------------------------------
   What the Database meta pane saves for a schema, a table or a column of a connection, read from the
   server: the catalogs listed afresh (grok.data.db.getInfo), the schema, table or column found by name,
   its properties. A save is claimed here rather than after a reload; a killed run's values are swept
   with DbInfo.clearProperties, which removes all Datagrok keeps for the connection's catalogs. */
const DB_META_FIELDS: Record<string, string> = {'Comment': 'comment', 'LLM Comment': 'llmComment', 'Row Count': 'rowCount',
  'Is Unique': 'isUnique', 'Min': 'min', 'Max': 'max', 'Values': 'values', 'Sample Values': 'sampleValues',
  'Unique Count': 'uniqueCount', 'Quality': 'quality'};

const dbMetaOf = (page: Page, connection: string, path: string): Promise<Record<string, string>> =>
  page.evaluate(async ([c, p, keys]) => {
    const conn = (await grok.dapi.connections.list({pageSize: 5000})).find((x: any) => x.friendlyName === c || x.name === c);
    if (!conn)
      throw new Error(`no connection "${c}"`);
    const [schemaName, tableName, columnName] = p.split('.');
    // a server lists every database it holds as a catalog: the connection's own comes first
    const infos = (await grok.data.db.getInfo(conn)).sort((a: any, b: any) =>
      Number(b.name === conn.parameters?.db) - Number(a.name === conn.parameters?.db));
    for (const info of infos) {
      const schema = (await info.getSchemas()).find((s: any) => s.name === schemaName);
      if (!schema)
        continue;
      let held: any = {comment: schema.comment, llmComment: schema.llmComment};
      if (tableName) {
        const table = (await schema.getTables()).find((t: any) => String(t.name).toLowerCase() === tableName.toLowerCase());
        if (!table)
          continue;
        held = table.tags;
        if (columnName) {
          const column = table.columns.find((x: any) => x.name === columnName);
          if (!column)
            continue;
          held = column.tags;
        }
      }
      // a column's and a table's tags are a map whose own methods (values, keys) shadow tags of those names
      return Object.fromEntries(keys.map((k: string) => [k, (typeof held.get === 'function' ? held.get(k) : held[k]) ?? ''])
        .map(([k, v]) => [k, String(v)]));
    }
    throw new Error(`no "${p}" in any database of "${c}"`);
  }, [connection, path, Object.values(DB_META_FIELDS)] as [string, string, string[]]);

/** Connections whose Database meta only the suite writes (database-meta.feature on DBTests' PostgresTest):
 * clearing everything there removes nothing anyone else keeps. */
const DB_META_FIXTURES = ['PostgresTest'];

export const dbMetaCleared = Given('the Database meta of the {string} connection is cleared now and at feature end', async (page: Page, connection: string) => {
  if (!DB_META_FIXTURES.includes(connection))
    throw new Error(`the Database meta of "${connection}" is not the suite's to clear; only ${DB_META_FIXTURES.join(', ')}`);
  const clear = async () => {
    // read back only what a person writes: the other fields mix in what the platform reads off the database
    const left = await page.evaluate(async ([c, keys]) => {
      const conn = (await grok.dapi.connections.list({pageSize: 5000})).find((x: any) => x.friendlyName === c || x.name === c);
      if (!conn)
        throw new Error(`no connection "${c}"`);
      for (const info of await grok.data.db.getInfo(conn))
        await info.clearProperties();
      const held: string[] = [];
      for (const info of (await grok.data.db.getInfo(conn)).filter((i: any) => !conn.parameters?.db || i.name === conn.parameters.db))
        for (const schema of await info.getSchemas()) {
          if (schema.comment || schema.llmComment)
            held.push(schema.name);
          for (const table of await schema.getTables()) {
            if (keys.some((k: string) => (table.tags.get(k) ?? '') !== ''))
              held.push(`${schema.name}.${table.name}`);
            for (const column of table.columns)
              if (keys.some((k: string) => (column.tags.get(k) ?? '') !== ''))
                held.push(`${schema.name}.${table.name}.${column.name}`);
          }
        }
      return held;
    }, [connection, ['comment', 'llmComment', 'quality']] as [string, string[]]);
    expect(left, `the Database meta of "${connection}" on the server after it was cleared`).toEqual([]);
  };
  await clear();
  atFeatureEnd(page, clear);
}, {tier: 'api', description: 'every Database meta value Datagrok keeps for a connection the suite owns the meta of (PostgresTest), removed through DbInfo.clearProperties now and when the feature ends, read back from the server'});

export const dbMetaOnServer = Then('the Database meta of {string} in the {string} connection should be:', async (page: Page, path: string, connection: string, rows: string[][]) => {
  for (const [field] of rows)
    if (!(field in DB_META_FIELDS))
      throw new Error(`"${field}" is not a Database meta field; the fields are ${Object.keys(DB_META_FIELDS).join(', ')}`);
  const want = Object.fromEntries(rows.map(([field, value]) => [field, value ?? '']));
  await expect.poll(async () => {
    const held = await dbMetaOf(page, connection, path);
    return Object.fromEntries(rows.map(([field]) => [field, held[DB_META_FIELDS[field]]]));
  }, {message: `the Database meta of ${path} in "${connection}" on the server`, timeout: pollMs(15000)}).toEqual(want);
}, {tier: 'api', description: '"<schema>", "<schema>.<table>" or "<schema>.<table>.<column>"; rows of | field | value | (the pane\'s field names), "" for none, read from the server'});

export const standHasReachableConnection = Given('the stand has a reachable {string} connection', async (page: Page, name: string) => {
  const answer = await connectionTestAnswer(page, name);
  test.skip(answer.trim().toLowerCase() !== 'ok', `the stand has no reachable "${name}" connection (${answer.slice(0, 200)}) — the rest of this test needs it`);
}, {tier: 'api', description: 'a capability gate for a connection a package brings rather than the feature: absent, unreachable or silent for 30 s, the rest of the test is skipped with the reason'});

export const noModelOnServer = Given('no predictive model named {string} is on the server', async (page: Page, name: string) => {
  const cleanup = namedCleanup(page, 'models', 'predictive models', namesOf(name));
  atFeatureEnd(page, cleanup);
  await cleanup();
}, {tier: 'api', description: 'deletes what an earlier run left under those names (comma-separated), and deletes them again when the feature ends'});

/* The Apply dialog lists a model as "<saved at>: <name>" cut at 40 characters, so the text names no
   model with a {run} suffix; the option's value is the model's id. */
export const selectModel = When('user selects the predictive model {string} in {element}', async (page: Page, name: string, target: ElementRef) => {
  const id = (await serverEntities(page, 'models')).find((m) => m.friendlyName === name || m.name === name)?.id;
  if (!id)
    throw new Error(`no predictive model named "${name}" on the server`);
  const loc = await locate(page, target);
  const native = await loc.first().evaluate((e) => e.tagName === 'SELECT') ? loc.first() : loc.locator('select').first();
  await expect(native.locator(`option[value="${id}"]`), `the option of "${name}" in ${target.phrase}`).toHaveCount(1, {timeout: pollMs(5000)});
  await native.selectOption({value: id});
}, {tier: 'ui', description: 'the option of the model of that name, by its id: the shown text is "<saved at>: <name>" cut at 40 characters'});

export const modelsOnServer = Then('{int} predictive model(s) named {string} should be on the server', async (page: Page, count: number, name: string) => {
  await expectNamedCount(page, 'models', 'predictive models', name, count);
  await recordModelArtifacts(page, namesOf(name));
}, {tier: 'api', description: 'what the server holds, not what the gallery draws; records each model\'s training table and wrapper project for the feature-end cleanup, whatever deletes the model'});

/** A login typed as the text of an input — a field that lists users by login, not a typeahead. */
async function enterLogin(page: Page, target: ElementRef, login: string): Promise<void> {
  const editor = await editorOf(page, el(target.phrase));
  await editor.fill(login);
  await editor.press('Enter');
  await expect(editor, `${target.phrase} after typing a login`).toHaveValue(login);
}

export const enterOwnLogin = When('user enters the current user\'s login into {element}', async (page: Page, target: ElementRef) => {
  const login: string = await page.evaluate(() => String(grok.shell.user.login));
  await enterLogin(page, target, login);
}, {tier: 'ui', description: 'the login of the account the run is signed in with, typed and committed with Enter'});

export const enterSharingLogin = When('user enters the sharing user\'s login into {element}', (page: Page, target: ElementRef) =>
  enterLogin(page, target, sharingLogin()),
{tier: 'ui', description: 'the login of the second account (DATAGROK_SHARING_LOGIN, else the setup\'s "bddsecond"), typed and committed with Enter'});
/* --- users, groups and roles ----------------------------------------------------------------------
   A role is a group on the server (the Roles view lists the groups flagged as roles), so the group
   steps serve both, under either word. A user can never be deleted: a feature that needs one shares
   a fixture user made once per stand, and only users-create, which tests the creation, adds any. */

export const noGroupOnServer = Given('no group/role named {string} is on the server', async (page: Page, name: string) => {
  const cleanup = namedCleanup(page, 'groups', 'groups or roles', namesOf(name));
  atFeatureEnd(page, cleanup);
  await cleanup();
}, {tier: 'api', description: 'a role is a group on the server: deletes earlier fixtures by name (comma-separated), and deletes them again at feature end'});

export const groupsOnServer = Then('{int} group(s)/role(s) named {string} should be on the server', (page: Page, count: number, name: string) =>
  expectNamedCount(page, 'groups', 'groups or roles', name, count), {tier: 'api', description: 'a role is a group on the server'});

/** The friendly name is set with the name: the server derives it by splitting camel case otherwise,
 * and "BDD-Group" would be listed as "BD D-Group". */
export const groupOnServer = Given('a group named {string} is on the server', async (page: Page, name: string) => {
  const cleanup = namedCleanup(page, 'groups', 'groups', [name]);
  atFeatureEnd(page, cleanup);
  await cleanup();
  await page.evaluate(async (n) => {
    const group = DG.Group.create(n);
    group.friendlyName = n;
    await grok.dapi.groups.save(group);
  }, name);
  await expectNamedCount(page, 'groups', 'groups', name, 1);
}, {tier: 'api', description: 'a new group under that name, deleted at feature end'});

const serverUsers = (page: Page, login: string): Promise<{id: string; status: string}[]> =>
  page.evaluate(async (l) => (await grok.dapi.users.filter(`login = "${l}"`).list()).map((u: any) => ({id: u.id, status: u.status})), login);

/** Like the global setup's bddsecond: the login is the name the gallery shows, and `<login>@datagrok.ai`
 * the mail. The favorites are the running account's; a run that died between Add and Remove left one. */
export const userOnServer = Given('a user {string} is on the server', async (page: Page, login: string) => {
  const status = await page.evaluate(async (l) => {
    const user = await grok.dapi.users.filter(`login = "${l}"`).first();
    if (!user) {
      const made = DG.User.create();
      made.login = l;
      made.email = `${l}@datagrok.ai`;
      made.firstName = l;
      made.lastName = '';
      made.status = 'active';
      await grok.dapi.users.save(made);
      return 'active';
    }
    for (const favorite of await grok.dapi.entities.getFavorites())
      if (favorite.id === user.id)
        await (window as any).grok_Favorites_Remove(favorite.dart, null);
    return user.status;
  }, login);
  if (status !== 'active') {
    const api = await serverRequests(page);
    await api.post('/public/v1/users/unblock', await api.get(`/public/v1/users/${login}`));
  }
  await expect.poll(() => serverUsers(page, login).then((users) => users.map((u) => u.status).join(', ') || 'no such user'),
    {message: `the user "${login}"`, timeout: pollMs(30000)}).toBe('active');
  await putFixtureNameBack(page, login);
  const pending = namesPutBackAtEnd.get(page) ?? new Set<string>();
  namesPutBackAtEnd.set(page, pending);
  if (!pending.has(login)) {
    pending.add(login);
    atFeatureEnd(page, () => {
      pending.delete(login);
      return putFixtureNameBack(page, login);
    });
  }
}, {tier: 'api', description: 'a fixture user made once per stand, since users cannot be deleted: found by login or created; put back to active, out of the favorites and to its own name (the login, no last name), now and at feature end'});

const namesPutBackAtEnd = new WeakMap<Page, Set<string>>();

const serverUserName = (page: Page, login: string): Promise<string> => page.evaluate(async (l) => {
  const user = await grok.dapi.users.filter(`login = "${l}"`).first();
  return user ? `${user.firstName ?? ''} ${user.lastName ?? ''}`.trim() : 'no such user';
}, login);

async function putFixtureNameBack(page: Page, login: string): Promise<void> {
  await page.evaluate(async (l) => {
    const user = await grok.dapi.users.filter(`login = "${l}"`).first();
    if (user && (user.firstName !== l || (user.lastName ?? '') !== '')) {
      user.firstName = l;
      user.lastName = '';
      await grok.dapi.users.save(user);
    }
  }, login);
  await expect.poll(() => serverUserName(page, login), {message: `the name of the fixture user "${login}"`, timeout: pollMs(30000)})
    .toBe(login);
}

export const userNameOnServer = Then('the user {string} should have the name {string} on the server', async (page: Page, login: string, name: string) => {
  await expect.poll(() => serverUserName(page, login), {message: `the first and last name of "${login}"`, timeout: pollMs(30000)})
    .toBe(name);
}, {tier: 'api', description: 'first and last name as the server holds them, joined by a space'});

export const usersOnServer = Then('{int} user(s) with login {string} should be on the server', async (page: Page, count: number, login: string) => {
  await expect.poll(() => serverUsers(page, login).then((users) => users.length), {message: `users with login "${login}"`, timeout: pollMs(60000)})
    .toBe(count);
}, {tier: 'api', description: 'what the server holds, not what the gallery draws'});

export const userStatusOnServer = Then('the user {string} should be {word} on the server', async (page: Page, login: string, status: string) => {
  const want = status === 'disabled' ? 'blocked' : status;
  await expect.poll(() => serverUsers(page, login).then((users) => users.map((u) => u.status).join(', ') || 'no such user'),
    {message: `the status of "${login}"`, timeout: pollMs(30000)}).toBe(want);
}, {tier: 'api', description: '"active", or "disabled" (the server says blocked)'});

export const personalGroupOnServer = Then('the user {string} should have a personal group on the server', async (page: Page, login: string) => {
  await expect.poll(() => page.evaluate(async (l) => {
    const user = await grok.dapi.users.include('group').filter(`login = "${l}"`).first();
    if (!user?.group)
      return user ? 'the user has no group yet' : 'no such user';
    const group = await grok.dapi.groups.find(user.group.id);
    return group?.personal ? `personal group "${group.friendlyName}"` : `group ${user.group.id} is not personal`;
  }, login), {message: `the personal group of "${login}"`, timeout: pollMs(30000)}).toBe(`personal group "${login}"`);
}, {tier: 'api', description: 'the security group every user has, named by the login and flagged personal'});

/** Who belongs to a group or holds a role: the member is a user by login or a group by name, and an
 * admin member is a group's Admin or a role's Can assign. */
async function membership(page: Page, member: string, group: string): Promise<string> {
  return page.evaluate(async ([m, g]) => {
    try {
      const all = async (source: any): Promise<any[]> => {
        const out: any[] = [];
        for (let pageNumber = 1; ; pageNumber++) {
          const items = await source.order('id').list({pageSize: 1000, pageNumber});
          out.push(...items);
          if (items.length < 1000)
            return out;
        }
      };
      const groups = await all(grok.dapi.groups);
      const target = groups.find((x) => x.friendlyName === g || x.name === g);
      if (!target)
        return `no group or role "${g}"`;
      const ids = new Set<string>(groups.filter((x) => x.friendlyName === m || x.name === m).map((x) => x.id));
      for (const user of await grok.dapi.users.include('group').filter(`login = "${m}"`).list())
        if (user.group)
          ids.add(user.group.id);
      if (ids.size === 0)
        return `no user or group "${m}"`;
      const full = await grok.dapi.groups.find(target.id);
      return full.adminMembers.some((x: any) => ids.has(x.id)) ? 'admin member' :
        full.members.some((x: any) => ids.has(x.id)) ? 'member' : 'not a member';
    }
    catch (error) {
      return `the lookup failed: ${(error as any)?.message ?? String(error)}`;
    }
  }, [member, group]);
}

const expectMembership = (page: Page, member: string, group: string, want: string[]) =>
  expect.poll(() => membership(page, member, group), {message: `"${member}" in "${group}"`, timeout: pollMs(30000)})
    .toMatch(new RegExp(`^(${want.join('|')})$`));

export const memberOnServer = Then('{string} should be a member of {string} on the server', (page: Page, member: string, group: string) =>
  expectMembership(page, member, group, ['member', 'admin member']), {tier: 'api', description: 'a group\'s members or a role\'s assignees, admins included'});

export const plainMemberOnServer = Then('{string} should be a plain member of {string} on the server', (page: Page, member: string, group: string) =>
  expectMembership(page, member, group, ['member']), {tier: 'api', description: 'a member without Admin (a role: without Can assign)'});

export const adminMemberOnServer = Then('{string} should be an admin member of {string} on the server', (page: Page, member: string, group: string) =>
  expectMembership(page, member, group, ['admin member']), {tier: 'api', description: 'Admin of a group, Can assign of a role'});

export const notMemberOnServer = Then('{string} should not be a member of {string} on the server', (page: Page, member: string, group: string) =>
  expectMembership(page, member, group, ['not a member']), {tier: 'api'});

/* --- the gallery ------------------------------------------------------------------------------------ */

/* The counter reads "N", "N of M" (M is the list) or "shown / total", "..." before it knows. Other
   features may add items meanwhile, so a comparison with the remembered count is one-sided. */
const rememberedCounts = new WeakMap<Page, number>();

async function galleryCount(page: Page): Promise<number | string> {
  const text = ((await (await locate(page, el('gallery counter'))).filter({visible: true}).first().textContent()
    .catch(() => null)) ?? '').trim();
  const m = /^(?:\d+\s+of\s+)?(\d+)(?:\s*\/\s*\d+)?$/.exec(text);
  return m ? Number(m[1]) : `not a count: "${text}"`;
}

export const rememberGalleryCount = When('user remembers the gallery counter', async (page: Page) => {
  let count: number | string = '';
  await expect.poll(async () => String(count = await galleryCount(page)), {message: 'the gallery counter'}).toMatch(/^[0-9]+$/);
  if (!rememberedCounts.has(page))
    atFeatureEnd(page, async () => { rememberedCounts.delete(page); });
  rememberedCounts.set(page, Number(count));
}, {tier: 'ui', description: 'the number the counter shows once the gallery has loaded, until the feature ends'});

type CountRelation = 'lower' | 'not lower' | 'higher';

async function expectCountVersusRemembered(page: Page, relation: CountRelation): Promise<void> {
  const remembered = rememberedCounts.get(page);
  if (remembered === undefined)
    throw new Error('no gallery counter remembered: "user remembers the gallery counter" first');
  await expect.poll(async () => {
    const count = await galleryCount(page);
    if (typeof count !== 'number')
      return count;
    const holds = relation === 'lower' ? count < remembered : relation === 'higher' ? count > remembered : count >= remembered;
    return `${holds ? '' : 'not '}${relation} (${count} vs ${remembered})`;
  }, {message: 'the gallery counter against the remembered one'}).toMatch(new RegExp(`^${relation} \\(`));
}

export const galleryCountLower = Then('the gallery counter should be lower than remembered', (page: Page) =>
  expectCountVersusRemembered(page, 'lower'));

export const galleryCountNotLower = Then('the gallery counter should not be lower than remembered', (page: Page) =>
  expectCountVersusRemembered(page, 'not lower'), {description: 'back to at least the remembered count — another feature may have added items meanwhile'});

export const galleryCountHigher = Then('the gallery counter should be higher than remembered', (page: Page) =>
  expectCountVersusRemembered(page, 'higher'), {description: 'a cleared search against the count it showed: a jump no item or two of another feature can fake'});

/* The first item says a reordering happened; which order the rest is in no reading exposes. */
const rememberedFirstItems = new WeakMap<Page, string>();

async function firstGalleryItem(page: Page): Promise<string> {
  if (typeof await galleryCount(page) !== 'number')
    return '';
  const gallery = await locate(page, el('gallery'));
  return ((await gallery.filter({visible: true}).first().locator('.d4-link-label').first().textContent({timeout: 1000})
    .catch(() => null)) ?? '').trim();
}

export const rememberFirstGalleryItem = When('user remembers the first item in gallery', async (page: Page) => {
  let first = '';
  await expect.poll(async () => first = await firstGalleryItem(page), {message: 'the first item in the gallery'}).not.toBe('');
  if (!rememberedFirstItems.has(page))
    atFeatureEnd(page, async () => { rememberedFirstItems.delete(page); });
  rememberedFirstItems.set(page, first);
}, {tier: 'ui', description: 'the name of the first item once the gallery has loaded, until the feature ends'});

async function expectFirstVersusRemembered(page: Page, same: boolean): Promise<void> {
  const remembered = rememberedFirstItems.get(page);
  if (remembered === undefined)
    throw new Error('no first item remembered: "user remembers the first item in gallery" first');
  await expect.poll(async () => {
    const first = await firstGalleryItem(page);
    return first === '' ? 'still loading' : first === remembered ? 'the remembered one' : `another one ("${first}")`;
  }, {message: `the first item in the gallery against "${remembered}"`}).toMatch(same ? /^the remembered one$/ : /^another one/);
}

export const firstGalleryItemSame = Then('the first item in gallery should be the remembered one', (page: Page) =>
  expectFirstVersusRemembered(page, true));

export const firstGalleryItemOther = Then('the first item in gallery should not be the remembered one', (page: Page) =>
  expectFirstVersusRemembered(page, false), {description: 'a reordering: another item leads the list'});

export const galleryMode = Then('the gallery should be in {word} mode', async (page: Page, mode: string) => {
  const gallery = await locate(page, el('gallery'));
  await expect.poll(() => gallery.filter({visible: true}).first().getAttribute('mode')
    .then((m) => (m ?? 'none').toLowerCase()).catch(() => 'no gallery'), {message: 'the render mode of the gallery'}).toBe(mode.toLowerCase());
}, {description: 'brief, card or grid — what the gallery renders its items as, not which toggle is lit'});

export const urlShouldContain = Then('the page address should contain {string}', async (page: Page, part: string) => {
  await expect.poll(() => page.url(), {message: 'the page address'}).toContain(part);
});

export const urlShouldNotContain = Then('the page address should not contain {string}', async (page: Page, part: string) => {
  await expect.poll(() => page.url(), {message: 'the page address'}).not.toContain(part);
});

/** How many viewers the current view holds — an analysis that is done is one that has put its
 * viewers on screen. */
export const viewHoldsViewers = Then('the current view should hold at least {int} viewer(s)',
  async (page: Page, count: number) => {
    await expect.poll(() => page.evaluate(() => Array.from(grok.shell.v?.viewers ?? []).length),
      {message: 'viewers of the current view', timeout: pollMs(120000)}).toBeGreaterThanOrEqual(count);
  }, {tier: 'api', description: 'a claim with the budget of the run that builds them: an analysis puts its viewers up when it ends'});

/** A table in the workspace and nothing else: no view, so a form that offers the open tables in a
 * choice gains the option without losing the focus of the view it lives in. Named after the file,
 * which is the name such a choice shows. */
export const openTableOf = Given('user opens a table {string} with:', async (page: Page, name: string, rows: string[][]) => {
  const [header, ...body] = rows;
  if (!header || body.length === 0)
    throw new Error('the table needs a header row and at least one row of values');
  await page.evaluate(([n, csv]) => {
    const df = (window as any).DG.DataFrame.fromCsv(csv);
    df.name = n;
    grok.shell.addTableView(df);
  }, [name, [header, ...body].map((r) => r.map((c) => /[",\n]/.test(c) ? `"${c.replace(/"/g, '""')}"` : c).join(',')).join('\n')] as [string, string]);
  await expect.poll(() => page.evaluate((n) => grok.shell.tv?.dataFrame?.name === n && !!grok.shell.tv.grid, name),
    {message: `a table view of "${name}"`}).toBe(true);
}, {tier: 'api', description: 'a small table written in the feature — the header row names the columns, types are detected as from a CSV — in a table view of its own'});

export const loadTable = Given('the {string} file is loaded as a table', async (page: Page, path: string) => {
  const name = await page.evaluate(async (p) => {
    const df = await grok.dapi.files.readCsv(p);
    df.name = p.replace(/^.*\//, '').replace(/\.[^.]+$/, '');
    grok.shell.addTable(df);
    return String(df.name);
  }, path);
  await expect.poll(() => page.evaluate((n) => (grok.shell.tables ?? []).some((t: any) => t.name === n), name),
    {message: `"${name}" among the open tables`}).toBe(true);
}, {tier: 'api', description: 'a file on the stand into the workspace, without a view of its own'});

/** A dialog that commits to the server stays up until the server answers: creating a space took
 * 6-18 s on dev, and a confirmation dialog on a loaded stand the same, which straddles the shared
 * 15 s budget — so "should be hidden" passed or failed by luck. This claim owns its budget. */
export const dialogCloses = Then('the {string} dialog should close', async (page: Page, title: string) => {
  const dialog = await locate(page, el(`${JSON.stringify(title)} dialog`));
  await expect(dialog.filter({visible: true}), `the "${title}" dialog`).toHaveCount(0, {timeout: pollMs(60000)});
}, {tier: 'ui', description: 'the platform closes it when the work it started is done'});

/* --- what the server holds for a script or a query ----------------------------------------------
   The saved entity, not what the editor shows: the claim after a save is about what reached the
   server. A name matches the friendly name or the grok name, as the cleanup does. */

async function serverEntityNamed(page: Page, source: 'scripts' | 'queries', name: string): Promise<ServerEntity> {
  const found = (await serverEntities(page, source)).filter((e) => e.friendlyName === name || e.name === name);
  if (found.length !== 1)
    throw new Error(`${found.length} ${source} named "${name}" on the server, expected one`);
  return found[0];
}

export const scriptContains = Then('the script {string} on the server should contain {string}', async (page: Page, name: string, text: string) => {
  await expect.poll(async () => {
    try {
      const script = await serverEntityNamed(page, 'scripts', name);
      return page.evaluate(async (id) => String((await grok.dapi.scripts.find(id))?.script ?? ''), script.id);
    }
    catch (error) {
      return String(error);
    }
  }, {message: `the body of the script "${name}" on the server`, timeout: pollMs(30000)}).toContain(text);
}, {tier: 'api', description: 'the script body the save sent, not the text in the editor'});

export const scriptHasParam = Then('the script {string} on the server should have (an ){word} {string} of type {string}',
  async (page: Page, name: string, direction: string, param: string, type: string) => {
    if (!['input', 'output'].includes(direction))
      throw new Error(`a parameter is an input or an output, not "${direction}"`);
    const script = await serverEntityNamed(page, 'scripts', name);
    const params: string[] = await page.evaluate(async (id) => {
      const full = await grok.dapi.scripts.find(id);
      return [...full.inputs.map((p: any) => `input ${p.name}: ${p.propertyType}`),
        ...full.outputs.map((p: any) => `output ${p.name}: ${p.propertyType}`)];
    }, script.id);
    expect(params, `the parameters the server parsed from "${name}"`).toContain(`${direction} ${param}: ${type}`);
  }, {tier: 'api', description: 'the parameters the server parsed from the script header, not the header text'});

/* The transformation script a saved query carries, read from the server, not from the editor: the
   view runs a query from the editor's own copy (data_query_view.dart), so without this a save that
   never reached the server stays invisible. The JS API's DataQuery does not carry the script, so it
   is read from the query's REST entity. */
async function savedTransformations(page: Page, name: string): Promise<string> {
  const query = await serverEntityNamed(page, 'queries', name);
  const saved = await (await serverRequests(page)).get<{script?: string}>(`/connectors/queries/${query.id}`);
  return String(saved?.script ?? '');
}

export const queryTransformations = Then('the query {string} on the server should have transformations containing {string}', async (page: Page, name: string, text: string) => {
  await expect.poll(() => savedTransformations(page, name),
    {message: `the transformations of the query "${name}" on the server`, timeout: pollMs(30000)}).toContain(text);
}, {tier: 'api', description: 'query.script — what the Transformations tab saved, read back from the server'});

export const queryNoTransformations = Then('the query {string} on the server should not have transformations containing {string}', async (page: Page, name: string, text: string) => {
  await expect.poll(() => savedTransformations(page, name),
    {message: `the transformations of the query "${name}" on the server`, timeout: pollMs(30000)}).not.toContain(text);
}, {tier: 'api', description: 'polled like its positive twin: a step the save has not written yet is not an absent step'});

/** The text a saved query holds on the server, its header lines included: the editor's Save returns before the
 * server has it, so a reopen of the editor right after can show the old text. */
async function savedQueryText(page: Page, name: string): Promise<() => Promise<string>> {
  const {id} = await serverEntityNamed(page, 'queries', name);
  return () => page.evaluate(async (i) => String((await grok.dapi.queries.find(i))?.query ?? ''), id);
}

export const queryText = Then('the query {string} on the server should read {string}', async (page: Page, name: string, text: string) => {
  await expect.poll(await savedQueryText(page, name),
    {message: `the text of the query "${name}" on the server`, timeout: pollMs(30000)}).toContain(text);
}, {tier: 'api', description: 'query.query — what the editor\'s Save stored, read back from the server'});

export const queryTextNot = Then('the query {string} on the server should not read {string}', async (page: Page, name: string, text: string) => {
  await expect.poll(await savedQueryText(page, name),
    {message: `the text of the query "${name}" on the server`, timeout: pollMs(30000)}).not.toContain(text);
}, {tier: 'api', description: 'polled like its positive twin: a save the server has not stored yet still reads the old text'});

export const queryPostProcess = Then('the query {string} on the server should have a post-process containing {string}', async (page: Page, name: string, text: string) => {
  await expect.poll(async () => {
    try {
      const query = await serverEntityNamed(page, 'queries', name);
      return page.evaluate(async (id) => String((await grok.dapi.queries.find(id))?.postProcessScript ?? ''), query.id);
    }
    catch (error) {
      return String(error);
    }
  }, {message: `the post-process of the query "${name}" on the server`, timeout: pollMs(30000)}).toContain(text);
}, {tier: 'api', description: 'what the save sent to the server, not what the editor shows'});

export const entityHasLayout = Then('the {word} {string} on the server should have a layout', async (page: Page, kind: string, name: string) => {
  const source = kind === 'query' ? 'queries' : kind === 'script' ? 'scripts' : null;
  if (source == null)
    throw new Error(`a layout is saved with a query or a script, not with a ${kind}`);
  await expect.poll(async () => {
    try {
      const entity = await serverEntityNamed(page, source, name);
      // the view writes the layout id into the options of the output table parameter, and shares
      // the layout itself: a reference to a layout the server no longer holds is not a layout
      return page.evaluate(async ([id, src]) => {
        const full = await (src === 'queries' ? grok.dapi.queries : grok.dapi.scripts).find(id);
        const ids = full.outputs.map((p: any) => p.options?.['layout']).filter((x: any) => x);
        if (ids.length === 0)
          return 'no layout';
        const layout = await grok.dapi.layouts.find(ids[0]).catch(() => null);
        return layout ? 'a layout' : `a layout id the server does not hold (${ids[0]})`;
      }, [entity.id, source]);
    }
    catch (error) {
      return String(error);
    }
  }, {message: `the layout of the ${kind} "${name}" on the server`, timeout: pollMs(30000)}).toBe('a layout');
}, {tier: 'api', description: 'the layout id the save wrote on the output parameter, and the layout it points at'});

/* --- the script view ------------------------------------------------------------------------- */

export const scriptsView = Given('user opens the Scripts view', async (page: Page) => {
  await page.evaluate(() => {
    // the route opens another Scripts view each time; one already open is made current instead
    const open = Array.from(grok.shell.views as Iterable<any>).find((v) => v.type === 'scripts');
    if (open)
      grok.shell.v = open;
    else
      grok.shell.route('/scripts');
  });
  await page.waitForFunction(() => grok.shell.v?.type === 'scripts', null, {timeout: pollMs(30000)});
  // the search text is a user setting: a run that died mid-search leaves the next visit filtered
  const search = page.locator('.grok-gallery-search-bar input').filter({visible: true}).first();
  if (await search.inputValue() !== '')
    await search.fill('');
  await expect.poll(() => page.locator('.grok-items-view-counts').filter({visible: true}).first().textContent()
    .then((t) => (t ?? '').trim()).catch(() => ''), {message: 'the Scripts gallery counter once it has loaded every script',
    timeout: pollMs(60000)}).toMatch(/^\d+( of \d+)?$/);
}, {tier: 'api', description: 'Browse > Platform > Functions > Scripts, by its route (or made current when open), with its search empty and every script loaded'});

/* --- the console ---------------------------------------------------------------------------- */

const consoleText = (page: Page): Promise<string> =>
  page.evaluate(() => (document.querySelector('.d4-console-body') as HTMLElement | null)?.innerText ?? '');
const consoleMark = new WeakMap<Page, number>();

/** The console logs the calls only while it is open. */
async function openConsole(page: Page): Promise<void> {
  const input = page.locator('.d4-console-wrapper input.ui-input-editor').filter({visible: true});
  const opening = await input.count() === 0;
  if (opening) {
    // a focused text field would take the backquote as a character
    await page.evaluate(() => (document.activeElement as HTMLElement | null)?.blur());
    await page.keyboard.press('Backquote');
  }
  await expect(input, 'the console input').toBeVisible();
  // an opening console focuses its input a moment after it shows: text typed elsewhere before that ends up there
  if (opening)
    await expect(input, 'the console input, which takes the focus once the console is up').toBeFocused();
}

export const closeConsole = When('user closes the console', async (page: Page) => {
  const input = page.locator('.d4-console-wrapper input.ui-input-editor').filter({visible: true});
  if (await input.count() > 0) {
    await page.evaluate(() => (document.activeElement as HTMLElement | null)?.blur());
    await page.keyboard.press('Backquote');
  }
  await expect(input, 'the console input').toHaveCount(0);
}, {tier: 'ui', description: 'closes the console (Backquote) when it is open'});

export const noteConsole = When('user notes the console output', async (page: Page) => {
  await openConsole(page);
  consoleMark.set(page, (await consoleText(page)).length);
}, {tier: 'ui', description: 'opens the console (Backquote) when it is closed — it logs calls only while open — and marks what it shows now: a later "the console should show" reads only what came after'});

export const consoleShows = Then('the console should show {string}', async (page: Page, text: string) => {
  await expect.poll(async () => (await consoleText(page)).slice(consoleMark.get(page) ?? 0),
    {message: 'the console output since it was noted', timeout: pollMs(30000)}).toContain(text);
}, {description: 'the console logs every function call the UI makes and its outputs; read from the point "user notes the console output" marked'});

export const consoleShowsTimes = Then('the console should show {string} {int} time(s)', async (page: Page, text: string, times: number) => {
  const count = async () => (await consoleText(page)).slice(consoleMark.get(page) ?? 0).split(text).length - 1;
  await expect.poll(count, {message: `occurrences of "${text}" in the console output since it was noted`, timeout: pollMs(30000)})
    .toBeGreaterThanOrEqual(times);
  expect(await count(), `occurrences of "${text}" in the console output since it was noted`).toBe(times);
}, {description: 'exactly that many — a count that reaches the number and does not pass it'});

/** A call typed into the console as a person would, under the qualified name the platform gave the
 * saved script (its namespace is the owner's login, capitalised). */
export const consoleCall = When('user calls the script {string} from the console with {string}', async (page: Page, name: string, args: string) => {
  const script = await serverEntityNamed(page, 'scripts', name);
  const nqName: string = await page.evaluate(async (id) => String((await grok.dapi.scripts.find(id)).nqName), script.id);
  await openConsole(page);
  const input = page.locator('.d4-console-wrapper input.ui-input-editor').filter({visible: true});
  // put in whole: typed key by key, the console's completion rewrites the arguments as they come
  await input.fill(`${nqName}(${args})`);
  await input.press('Enter');
}, {tier: 'ui', description: 'opens the console (Backquote) when it is closed and enters the qualified call'});

/* --- the context panel's counting panes ------------------------------------------------------ */

const paneCountOf = (page: Page, pane: string): Promise<string> =>
  page.evaluate((p) => document.querySelector(`.grok-prop-panel [name="pane-${p}"]`)?.getAttribute('d4-info') ?? '', pane);

export const paneCountAtLeast = Then('the {string} pane of the context panel should count at least {int}', async (page: Page, pane: string, count: number) => {
  await expect.poll(async () => Number(await paneCountOf(page, pane) || '0'),
    {message: `the count the "${pane}" pane of the context panel shows`, timeout: pollMs(60000)}).toBeGreaterThanOrEqual(count);
}, {description: 'a counting pane with at least that many entries — the platform records an entity made through the JS API with a delay of its own'});

/** The pane counts the log once, when the panel renders the object: under load the server logs a run after a
 * fresh view has already shown 0. */
export const scriptLogged = Given('the server has logged activity on the {string} script', async (page: Page, name: string) => {
  await expect.poll(() => page.evaluate(async (n) => {
    const script = await grok.dapi.scripts.filter(`name = "${n}"`).first();
    return script ? await grok.dapi.log.where({entityId: script.id}).count() : -1;
  }, name), {message: `the server's log of the "${name}" script (-1: no such script)`, timeout: pollMs(60000)}).toBeGreaterThan(0);
}, {tier: 'api', description: 'the log the Activity pane counts, read on the server until it has an entry'});

/* --- the side panel ------------------------------------------------------------------------------ */

/** Browse and the toolbox share the side panel: once the toolbox has taken it, "the browse panel is
 * open" finds `showBrowse` already true and the tree stays hidden until the toolbox lets it go. */
export const toolboxPaneHidden = Given('the toolbox pane is hidden', async (page: Page) => {
  await hideWindowForFeature(page, 'showToolbox');
  await expect(page.locator('.d4-toolbox[caption]').filter({visible: true}), 'the toolbox pane').toHaveCount(0, {timeout: pollMs(15000)});
}, {tier: 'api', description: 'the side panel goes back to what it showed before the toolbox (the browse tree when it is open); the toolbox comes back at feature end if it was shown'});

/* --- hints ------------------------------------------------------------------------------------------
   `ui.hints.addHintIndicator` marks its target with `ui-hint-target` and a `data-target` token and
   draws a `.ui-hint-blob` carrying the same token, hidden while the target is clipped or gone. The
   hint is on an element when the element, an ancestor or a descendant is the target and its blob is
   displayed — what a learner sees. */

async function hintOn(loc: Locator): Promise<string> {
  return loc.evaluate((e) => {
    const target = e.closest('.ui-hint-target') ?? e.querySelector('.ui-hint-target');
    if (!target) {
      const targets = [...document.querySelectorAll('.ui-hint-target')].map((t) =>
        t.getAttribute('aria-label') || t.getAttribute('name') || (t.textContent ?? '').trim().slice(0, 30) || t.className);
      return `it is not a hint target; the hints are on: ${targets.join(' | ') || 'nothing'}`;
    }
    const blob = document.querySelector(`.ui-hint-blob[data-target="${target.getAttribute('data-target')}"]`) as HTMLElement | null;
    if (!blob)
      return 'its hint has no blob';
    const r = blob.getBoundingClientRect();
    return getComputedStyle(blob).display === 'none' || getComputedStyle(blob).visibility === 'hidden' || r.width === 0 ? 'its blob is not shown' : '';
  });
}

export const elementHinted = Then('{element} should be hinted', async (page: Page, target: ElementRef) => {
  const loc = (await locate(page, target)).filter({visible: true}).first();
  await expect.poll(() => hintOn(loc).catch((e) => String(e?.message ?? e)), {message: `the hint on ${target.phrase}`}).toBe('');
}, {tier: 'ui', description: 'the element (or its ancestor or descendant) is a ui.hints target and the hint blob is displayed'});

export const noHintShown = Then('no hint should be shown', async (page: Page) => {
  await expect.poll(() => page.evaluate(() => [...document.querySelectorAll('.ui-hint-blob')]
    .filter((b) => getComputedStyle(b).display !== 'none' && (b as HTMLElement).getBoundingClientRect().width > 0).length),
  {message: 'hint blobs displayed'}).toBe(0);
}, {tier: 'ui', description: 'no ui.hints blob is displayed anywhere on the page'});

/* --- user settings ----------------------------------------------------------------------------------
   `grok.userSettings` keeps a map per name in the page and writes it to the server on a timer. A
   feature that changes one through the UI (a tutorial's completion record, the recent viewers) puts
   the map back as it was at feature end: the whole map, then the server read back until it holds it.
   `grok.userSettings.flush()` makes the write happen now. */

async function putSettingsBack(page: Page, name: string, saved: Record<string, string>): Promise<void> {
  await page.evaluate(async ([n, map]) => {
    grok.userSettings.put(n, map);
    await grok.userSettings.flush();
  }, [name, saved] as [string, Record<string, string>]);
  await expect.poll(() => page.evaluate(async (n) => JSON.stringify(Object.entries(await grok.dapi.userDataStorage.get(n, true) ?? {})
    .sort(([a], [b]) => a.localeCompare(b))), name),
  {message: `the "${name}" user settings on the server`, timeout: pollMs(30000)})
    .toBe(JSON.stringify(Object.entries(saved).sort(([a], [b]) => a.localeCompare(b))));
}

const settingsSaved = new WeakMap<Page, Set<string>>();

export const userSettingsPutBack = Given('the {string} user settings are put back at feature end', async (page: Page, name: string) => {
  const saved = settingsSaved.get(page) ?? new Set<string>();
  settingsSaved.set(page, saved);
  if (saved.has(name))
    return;
  saved.add(name);
  const before = await page.evaluate((n) => ({...(grok.userSettings.get(n, true) ?? {})}), name) as Record<string, string>;
  atFeatureEnd(page, async () => {
    saved.delete(name);
    await putSettingsBack(page, name, before);
  });
}, {tier: 'api', description: 'the whole map is remembered now and written back at feature end, the server read back until it holds it'});

/* A package's settings (Platform > Plugins > a plugin > Settings) are kept on the server as one map per group. A
   feature that saves them puts back, at feature end, the map of every group it changed (none: the group's map is
   cleared) through `Package.setSettings`, which also refreshes the page's `_package.settings`. The maps wait in a file
   until then: a killed run's are put back when the feature starts again. */
type GroupSettings = Record<string, Record<string, unknown>>;

async function putPackageSettingsBack(page: Page, name: string, before: GroupSettings, now: GroupSettings): Promise<void> {
  const changed = [...new Set([...Object.keys(before), ...Object.keys(now)])]
    .filter((g) => JSON.stringify(before[g]) !== JSON.stringify(now[g]));
  await page.evaluate(async ([n, maps, groups]) => {
    const pkg = await grok.dapi.packages.filter(`name = "${n}"`).first();
    for (const g of groups)
      await pkg.setSettings(maps[g] ?? null, await grok.dapi.groups.find(g));
  }, [name, before, changed] as [string, GroupSettings, string[]]);
}

export const packageSettingsPutBack = Given('the {string} package settings are put back at feature end', async (page: Page, name: string) => {
  const api = await serverRequests(page);
  // the package itself: `grok.dapi.packages` and a function's `package` are its published versions
  const [{id}] = await api.get<{id: string}[]>(`/packages?text=${encodeURIComponent(`name = "${name}"`)}`);
  const stored = async () => {
    const maps = await api.get<Record<string, any>>(`/packages/${id}/properties?result=false`);
    if (maps['#type'] === 'ApiError')
      throw new Error(`the "${name}" package settings: ${JSON.stringify(maps)}`);
    return maps as GroupSettings;
  };
  const file = join(tmpdir(), 'grok-bdd', `package-settings-${new URL(page.url()).host}-${name}.json`);
  if (existsSync(file))
    await putPackageSettingsBack(page, name, JSON.parse(readFileSync(file, 'utf8')), await stored());
  const before = await stored();
  mkdirSync(dirname(file), {recursive: true});
  writeFileSync(file, JSON.stringify(before));
  atFeatureEnd(page, async () => {
    await putPackageSettingsBack(page, name, before, await stored());
    await expect.poll(async () => JSON.stringify(await stored()),
      {message: `the "${name}" package settings put back`, timeout: pollMs(15000)}).toBe(JSON.stringify(before));
    rmSync(file, {force: true});
  });
}, {tier: 'api', description: 'every group\'s settings of the package are remembered now (and a killed run\'s put back) and ' +
  'written back at feature end where they changed, then read back; the page\'s settings follow'});

/* `grok.shell.settings` are the user's own (Settings > Beta and the rest), kept in the browser's localStorage
   (`grok-settings`): a demo or a feature that flips one (Domain Databases turns on `enableDomainDatabases`)
   leaves it for every later feature on the worker's page, so the value is remembered and put back at feature end. */
export const shellSettingPutBack = Given('the {string} shell setting is put back at feature end', async (page: Page, name: string) => {
  const before = await page.evaluate((n) => (grok.shell.settings as any)[n], name);
  atFeatureEnd(page, async () => {
    await page.evaluate(([n, v]) => { (grok.shell.settings as any)[n] = v; }, [name, before] as [string, unknown]);
    await expect.poll(() => page.evaluate((n) => (grok.shell.settings as any)[n], name),
      {message: `the "${name}" shell setting put back`, timeout: pollMs(15000)}).toEqual(before);
  });
}, {tier: 'api', description: 'the account setting is remembered now and written back at feature end, then read back'});

export const shellSettingIs = Then('the {string} shell setting should be {word}', async (page: Page, name: string, value: string) => {
  await expect.poll(() => page.evaluate((n) => String((grok.shell.settings as any)[n]), name),
    {message: `the "${name}" shell setting`}).toBe(value);
}, {description: 'the value of an account setting (grok.shell.settings) as text: true, false, a number'});

/** A pane nested in a context panel section (SequenceTranslator's Oligo Structures > Sense, Helm's editor Chemistry,
 * Bio's Monomer > Details) opens and closes by a click on its own header, inside the outer pane, unless it says it is
 * in that state already. `user expands "<name>" section` finds such a pane twice (the pane and its header) and passes
 * without opening it. The outer pane is the last one shown of its title, the innermost when several are. */
async function setInnerPane(page: Page, inner: string, outer: string, expanded: boolean): Promise<void> {
  const section = page.locator(`.d4-accordion-pane:has(> [name="div-section--${outer.replace(/ /g, '-')}"])`).filter({visible: true}).last();
  const header = section.locator(`[name="div-section--${inner.replace(/ /g, '-')}"]`).filter({visible: true}).first();
  await expect(header, `the ${inner} pane inside the ${outer} section`).toBeVisible();
  if (await header.getAttribute('aria-expanded') !== String(expanded))
    await header.click();
  await expect(header, `the ${inner} pane inside the ${outer} section`).toHaveAttribute('aria-expanded', String(expanded));
}

export const expandInnerPane = When('user expands the {string} pane inside the {string} section',
  (page: Page, inner: string, outer: string) => setInnerPane(page, inner, outer, true),
  {tier: 'ui', description: 'a click on the header of the inner pane unless it is expanded; done when it says it is'});

/** Closes a nested pane that opened expanded (Bio's Monomer pane opens its Details, which pushes the molecule's
 * panes below the window). */
export const collapseInnerPane = When('user collapses the {string} pane inside the {string} section',
  (page: Page, inner: string, outer: string) => setInnerPane(page, inner, outer, false),
  {tier: 'ui', description: 'a click on the header of the inner pane unless it is collapsed; done when it says it is'});
