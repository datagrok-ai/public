import type {Locator, Page} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import {Given, Then, When, element, kind, lookupKind} from '@datagrok-libraries/bdd';
import type {ElementRef} from '@datagrok-libraries/bdd';
import {expect, gestures, guideHop, pollMs, viewers} from '@datagrok-libraries/bdd/runtime';

declare const grok: any;
declare const DG: any;

const VIEWER = '[name="viewer-Datagrid"]';
// the cards are a u2 VirtualGrid: only those near the scroll position are in the DOM, so a step reading every card
// scrolls through and back
const CELL = '[role="listitem"]';
/** The menus u2 opens (a line's actions); the platform's top menu is a menu too, but no popup. */
const MENU = '[role="menu"][data-u2-part="popup"]';
/** The platform's popup menus: the viewer's context menu, with the cards' items first. */
const VIEWER_MENU = '.d4-menu-popup';

element('Datagrid viewer', {selector: VIEWER, aliases: ['data grid viewer'],
  // the title bar's parts are the library's viewer kind's
  parts: {...lookupKind('viewer')!.parts, message: '.datagrid-message', 'status line': '.datagrid-status',
    'card count': '.datagrid-count', 'reset order button': '.datagrid-order [aria-label="Reset order"]'},
  description: 'the Datagrid viewer: a status line, then a label column and a card per row; ordinals count the ' +
    'visible ones ("second Datagrid viewer")'});

// the Viewers pane of the table view's toolbox: a package viewer is an icon named after it
element('Datagrid icon in the toolbox', {selector: '.viewers-list-toolbox [name="icon-Datagrid"]',
  description: 'the icon that adds a Datagrid viewer to the table view, in the toolbox\'s Viewers pane'});

kind('card label', {selector: '.datagrid-labels .datagrid-label', match: ['label'],
  labelSelector: '.datagrid-label-text',
  description: 'a label of the Datagrid viewer\'s label column ("hERG IC50 [µM]" card label); the column repeats ' +
    'on every row of cards, so an ordinal picks one ("first …")'});

kind('Datagrid card', {aliases: ['compound card'], selector: '.datagrid-card', match: ['label'],
  labelSelector: '.datagrid-header-value',
  parts: {header: '.datagrid-header', 'copy icon': '.datagrid-copy', structure: '.datagrid-structure',
    'freshness dot': '.datagrid-fresh'},
  description: 'a card of the Datagrid viewer by the ID it shows under its structure ("CPD-104065" Datagrid ' +
    'card); only the cards near the scroll position exist'});

/** The comma-separated list a feature writes, trimmed; "" is no item. */
function list(text: string): string[] {
  return text.split(',').map((s) => s.trim()).filter((s) => s !== '');
}

const shimmed = new WeakSet<Page>();

/** tsx keeps function names with `__name(...)` calls, which a page function carries into the page: the page gets an
 * identity `__name` once. */
async function shim(page: Page): Promise<void> {
  if (shimmed.has(page))
    return;
  await page.evaluate('window.__name = window.__name || function (f) { return f; }');
  shimmed.add(page);
}

async function viewerOf(page: Page, target: ElementRef): Promise<Locator> {
  await shim(page);
  return viewers.viewerLocator(page, target);
}

interface Card {
  /** 1-based, among all the cards */
  place: number;
  id: string;
  /** '' or "<border width> <hue>" of the mark drawn over the card */
  mark: string;
  current: boolean;
}

interface Scan {
  /** The lines of the message shown instead of the cards; none while the cards show. */
  message: string[];
  shown: boolean;
  total: number;
  cards: Card[];
}

/** The cards the viewer has, in card order, read off the cards themselves: the grid is scrolled through, a window at
 * a time, and back to where it was — up to the first `upTo` cards (all of them when not given; none, for the count
 * alone). */
async function scan(page: Page, target: ElementRef, upTo?: number): Promise<Scan> {
  const loc = await viewerOf(page, target);
  return loc.evaluate(async (el: Element, [upTo, cellSelector]: [number | null, string]) => {
    const frames = () => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    const grid = el.querySelector('.datagrid-cards') as HTMLElement | null;
    const message = el.querySelector('.datagrid-message') as HTMLElement | null;
    const out = {message: message ? Array.from(message.children).map((c) => (c.textContent ?? '').trim()) : [],
      shown: grid !== null && grid.style.visibility !== 'hidden', total: 0, cards: [] as any[]};
    if (grid === null || !out.shown)
      return out;
    const hueOf = (color: string) => {
      const rgb = (color.match(/\d+(\.\d+)?/g) ?? []).map(Number);
      if (rgb.length < 3)
        return 'grey';
      const [r, g, b] = rgb;
      const max = Math.max(r, g, b);
      const min = Math.min(r, g, b);
      if (max - min <= 40)
        return 'grey';
      const h = max === r ? ((g - b) / (max - min) + 6) % 6 : max === g ? (b - r) / (max - min) + 2 :
        (r - g) / (max - min) + 4;
      const deg = h * 60;
      return deg < 15 || deg >= 345 ? 'red' : deg < 50 ? 'orange' : deg < 70 ? 'yellow' : deg < 170 ? 'green' :
        deg < 260 ? 'blue' : 'purple';
    };
    const seen = new Map<number, any>();
    const saved = grid.scrollTop;
    if (saved !== 0 && upTo !== 0) {
      grid.scrollTop = 0;
      await frames();
    }
    for (let top = 0, pass = 0; pass < 5000; pass++) {
      grid.querySelectorAll(cellSelector).forEach((cell) => {
        const card = cell.querySelector('.datagrid-card') as HTMLElement | null;
        if (card === null)
          return;
        out.total = Number(cell.getAttribute('aria-setsize') ?? 0);
        const place = Number(cell.getAttribute('aria-posinset') ?? 0);
        const after = getComputedStyle(card, '::after');
        const marked = card.classList.contains('datagrid-card-marked');
        seen.set(place, {
          place,
          id: (card.querySelector('.datagrid-header')?.textContent ?? '').trim(),
          mark: marked ? `${after.borderTopWidth} ${hueOf(after.borderTopColor)}` : '',
          current: card.classList.contains('datagrid-card-current'),
        });
      });
      let first = 1;
      while (seen.has(first))
        first++;
      if (seen.size >= out.total || first > (upTo ?? out.total) || top > grid.scrollHeight)
        break;
      top += Math.max(1, grid.clientHeight);
      grid.scrollTop = top;
      await frames();
    }
    if (grid.scrollTop !== saved) {
      grid.scrollTop = saved;
      await frames();
    }
    out.cards = [...seen.values()].sort((a, b) => a.place - b.place);
    return out;
  }, [upTo ?? null, CELL] as [number | null, string]) as Promise<Scan>;
}

function describe(s: Scan): string {
  if (!s.shown)
    return `no cards; the viewer says: ${s.message.join(' / ') || 'nothing'}`;
  return `${s.total} card(s): ${s.cards.map((c) => c.id).join(', ')}`;
}

/** Until the cards hold still: the same scroll position, width and first card's place over three frames. A layout
 * change (a panel docked or closed beside the viewer, a resize) moves them over the next frames, and a scroll closes
 * the viewer's menu. */
async function cardsStill(loc: Locator): Promise<void> {
  await loc.evaluate(async (el: Element, cellSelector: string) => {
    const grid = el.querySelector('.datagrid-cards') as HTMLElement | null;
    if (grid === null)
      return;
    let last = '';
    let same = 0;
    const t0 = Date.now();
    while (same < 3 && Date.now() - t0 < 3000) {
      await new Promise((resolve) => requestAnimationFrame(resolve));
      const r = grid.querySelector(cellSelector)?.getBoundingClientRect();
      const now = `${grid.scrollTop} ${grid.clientWidth} ${grid.clientHeight} ${r?.left} ${r?.top}`;
      same = now === last ? same + 1 : 0;
      last = now;
    }
  }, CELL);
}

/** The card showing `id`, scrolled into the viewer's window; the locator matches its `.datagrid-card`. A card is
 * keyed by its ID, so u2 reveals it; a card without one ("-") is looked for by scrolling. */
async function revealCard(page: Page, target: ElementRef, id: string): Promise<Locator> {
  const loc = await viewerOf(page, target);
  await cardsStill(loc);
  await expect.poll(() => loc.evaluate(async (el: Element, [want, cellSelector]: [string, string]) => {
    const frames = () => new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    const grid = el.querySelector('.datagrid-cards') as HTMLElement | null;
    if (grid === null || grid.style.visibility === 'hidden')
      return 'the viewer shows no cards';
    const idOf = (cell: Element) => (cell.querySelector('.datagrid-header')?.textContent ?? '').trim();
    const find = () => Array.from(grid.querySelectorAll(cellSelector)).find((c) => idOf(c) === want);
    const inView = async (cell: Element) => {
      const g = grid.getBoundingClientRect();
      const r = cell.getBoundingClientRect();
      if (r.top < g.top || r.bottom > g.bottom) {
        grid.scrollTop += r.top < g.top || r.height > g.height ? r.top - g.top : r.bottom - g.bottom;
        await frames();
      }
      return 'shown';
    };
    if (want !== '-' && find() === undefined) {
      await DG.U2.revealItem(grid, want);
      await frames();
    }
    let cell = find();
    if (cell !== undefined)
      return inView(cell);
    const saved = grid.scrollTop;
    const seen = new Set<string>();
    for (let top = 0, pass = 0; pass < 5000 && top <= grid.scrollHeight; pass++) {
      grid.scrollTop = top;
      top += Math.max(1, grid.clientHeight);
      await frames();
      grid.querySelectorAll(cellSelector).forEach((c) => seen.add(idOf(c)));
      cell = find();
      if (cell !== undefined)
        return inView(cell);
    }
    grid.scrollTop = saved;
    return `no card shows this ID; scrolled through ${grid.scrollHeight} px, ${grid.clientHeight} px at a ` +
      `time, the cards seen: ${[...seen].slice(0, 30).join(', ')}`;
  }, [id, CELL] as [string, string]), {message: `the card "${id}" in ${target.phrase}`}).toBe('shown');
  await cardsStill(loc);
  return cardIn(loc, id);
}

function cardIn(viewer: Locator, id: string): Locator {
  return viewer.locator('.datagrid-card').filter({has: viewer.page().locator('.datagrid-header',
    {hasText: new RegExp(`^\\s*${id.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}\\s*$`)})});
}

/** The labels beside the topmost row of cards on screen: the header line's, then one per line. */
async function labels(page: Page, target: ElementRef): Promise<string[]> {
  const loc = await viewerOf(page, target);
  return loc.evaluate((el: Element) => {
    const grid = el.querySelector('.datagrid-cards');
    if (grid === null)
      return [];
    const top = grid.getBoundingClientRect().top;
    const column = Array.from(grid.querySelectorAll('.datagrid-labels'))
      .filter((h) => h.getBoundingClientRect().bottom > top)
      .sort((a, b) => a.getBoundingClientRect().top - b.getBoundingClientRect().top)[0];
    return column ?
      Array.from(column.querySelectorAll('.datagrid-label-text')).map((t) => (t.textContent ?? '').trim()) : [];
  });
}

/** A label of the topmost row on screen, by its text (the header line's label included). */
async function labelOf(page: Page, target: ElementRef, label: string): Promise<Locator> {
  const loc = await viewerOf(page, target);
  await expect.poll(() => labels(page, target), {message: `the labels of ${target.phrase}`}).toContain(label);
  const index = (await labels(page, target)).indexOf(label);
  const first = await loc.evaluate((el: Element) => {
    const grid = el.querySelector('.datagrid-cards')!;
    const top = grid.getBoundingClientRect().top;
    const columns = Array.from(grid.querySelectorAll('.datagrid-labels'));
    const visible = columns.filter((h) => h.getBoundingClientRect().bottom > top)
      .sort((a, b) => a.getBoundingClientRect().top - b.getBoundingClientRect().top)[0];
    return columns.indexOf(visible);
  });
  return loc.locator('.datagrid-labels').nth(first).locator('.datagrid-label').nth(index);
}

/** The line of a card a label names: the labels and a card's lines come in the same order. */
async function lineOf(page: Page, target: ElementRef, id: string, label: string): Promise<Locator> {
  const card = await revealCard(page, target, id);
  const names = await labels(page, target);
  const index = names.indexOf(label) - 1;
  if (index < 0)
    throw new Error(`${target.phrase} has no "${label}" line; its labels: ${names.join(', ')}`);
  return card.locator('.datagrid-line').nth(index);
}

// --- set-up ---------------------------------------------------------------------------------------------------------

export const openDemo = Given('user opens the compound cards demo', async (page: Page) => {
  await shim(page);
  await page.evaluate(async () => {
    await grok.functions.call('Datagrid:datagridDemo');
  });
  await expect(page.locator(`${VIEWER} .datagrid-card`).first(), 'the cards of the demo')
    .toBeVisible({timeout: pollMs(60000)});
  // the table view makes its first row current a second after it opens: the step does it, so it lands now
  await page.evaluate(() => {
    const df = grok.shell.tv.dataFrame;
    if (df.currentRowIdx < 0)
      df.currentRowIdx = 0;
  });
}, {tier: 'api', description: 'Datagrid:datagridDemo: 360 compounds (Compounds), 12 of them selected, a Datagrid ' +
  'viewer docked beside the grid with eleven lines; done when its cards show'});

export const sortGrid = When('user sorts the grid by {string} {word}',
  async (page: Page, column: string, direction: string) => {
    if (direction !== 'ascending' && direction !== 'descending')
      throw new Error(`a grid sorts ascending or descending, not "${direction}"`);
    await page.evaluate(([c, asc]) => {
      grok.shell.tv.grid.sort([c], [asc]);
    }, [column, direction === 'ascending'] as [string, boolean]);
  }, {tier: 'api', description: 'the table view\'s grid sorted by one column (grid.sort); the UI path is the ' +
    'column header\'s menu'});

export const insertCopy = When('user inserts a selected copy of the row of card {string} above it',
  async (page: Page, id: string) => {
    await page.evaluate((want) => {
      const df = grok.shell.tv.dataFrame;
      const ids = df.col('Id');
      let row = -1;
      for (let i = 0; i < df.rowCount && row < 0; i++) {
        if (ids.get(i) === want)
          row = i;
      }
      if (row < 0)
        throw new Error(`no row has the Id ${want}`);
      df.rows.insertAt(row, 1);
      for (const col of df.columns.toList())
        col.set(row, col.get(row + 1), false);
      df.fireValuesChanged();
      df.selection.set(row, true);
    }, id);
  }, {tier: 'api', description: 'a second row of that compound, every value the same, inserted right above its row ' +
    'and selected (rows.insertAt; a table of measurements has a compound on several rows)'});

// --- the cards ------------------------------------------------------------------------------------------------------

export const cardsShown = Then('{widget} should show the cards {string}',
  async (page: Page, target: ElementRef, ids: string) => {
    const want = list(ids);
    let last: Scan | null = null;
    await expect.poll(async () => {
      last = await scan(page, target);
      return last.shown && last.total === last.cards.length ? last.cards.map((c) => c.id) : describe(last);
    }, {message: `the cards of ${target.phrase}, in order`}).toEqual(want);
  }, {description: 'exactly these IDs, in this order, as the cards show them under their structures (the grid ' +
    'scrolled through and back)'});

export const firstCards = Then('the first cards of {widget} should be {string}',
  async (page: Page, target: ElementRef, ids: string) => {
    const want = list(ids);
    await expect.poll(async () => {
      const s = await scan(page, target, want.length);
      return s.shown ? s.cards.slice(0, want.length).map((c) => c.id) : describe(s);
    }, {message: `the first ${want.length} cards of ${target.phrase}`}).toEqual(want);
  }, {description: 'the cards start with these IDs, in this order'});

export const cardCount = Then('{widget} should show {int} card(s)',
  async (page: Page, target: ElementRef, count: number) => {
    await expect.poll(async () => {
      const s = await scan(page, target, 0);
      return s.shown ? s.total : describe(s);
    }, {message: `the number of cards of ${target.phrase}`}).toBe(count);
  }, {description: 'the cards the viewer lays out (aria-setsize of its cards), none hidden behind a message'});

export const statusLine = Then('the status line of {widget} should read {string}',
  async (page: Page, target: ElementRef, text: string) => {
    const loc = await viewerOf(page, target);
    await expect.poll(() => loc.evaluate((el: Element) => {
      // the order's wrapper has no box of its own (display: contents): its caption is read, unless hidden with it
      const shown = (e: Element | null) => e !== null && e.closest('[hidden]') === null &&
        (e.textContent ?? '').trim() !== '';
      const count = el.querySelector('.datagrid-count');
      const order = el.querySelector('.datagrid-order-caption');
      return [count, order].filter(shown).map((e) => (e!.textContent ?? '').trim()).join(', ');
    }), {message: `the status line of ${target.phrase}`}).toBe(text);
  }, {description: 'what the line over the cards shows: the count, then the order with its ✕ while one is on, ' +
    'comma-separated ("12 cards, Custom order"; "12 cards" in the rows\' own order)'});

export const messageShown = Then('{widget} should show the message {string}',
  async (page: Page, target: ElementRef, text: string) => {
    await expect.poll(async () => {
      const s = await scan(page, target, 0);
      return s.shown && s.total > 0 ? describe(s) : s.message[0] ?? 'no message';
    }, {message: `what ${target.phrase} shows instead of cards`}).toBe(text);
  }, {description: 'the message is shown and no card is'});

async function expectMarks(page: Page, target: ElementRef, ids: string, mark: string, what: string): Promise<void> {
  await expect.poll(async () => {
    const s = await scan(page, target);
    if (!s.shown)
      return describe(s);
    const marked = s.cards.filter((c) => c.mark !== '');
    const wrong = marked.filter((c) => c.mark !== mark);
    return wrong.length > 0 ? `marked otherwise: ${wrong.map((c) => `${c.id} (${c.mark})`).join(', ')}` :
      marked.map((c) => c.id);
  }, {message: `the cards ${what} in ${target.phrase}, in card order`}).toEqual(list(ids));
}

export const pickedCards = Then('the picked cards of {widget} should be {string}',
  (page: Page, target: ElementRef, ids: string) =>
    expectMarks(page, target, ids, '2px blue', 'outlined as picked (a 2 px blue border)'),
  {description: 'the cards outlined as picked (Cherry pick: a 2 px blue border over the card), in card order; ' +
    '"" for none'});

export const selectedCards = Then('the cards marked as selected in {widget} should be {string}',
  (page: Page, target: ElementRef, ids: string) =>
    expectMarks(page, target, ids, '1px orange', 'marked as selected (a 1 px orange border)'),
  {description: 'the cards marked as selected (Select mode: a 1 px orange border and an orange tint), in card ' +
    'order; "" for none'});

export const currentCard = Then('the card {string} in {widget} should be marked as the current row',
  async (page: Page, id: string, target: ElementRef) => {
    const loc = await viewerOf(page, target);
    await expect.poll(() => loc.evaluate((el: Element, want: string) => {
      const grid = el.querySelector('.datagrid-cards') as HTMLElement | null;
      const cards = Array.from(el.querySelectorAll('.datagrid-card-current'));
      if (cards.length !== 1)
        return `${cards.length} cards marked current`;
      const id = (cards[0].querySelector('.datagrid-header')?.textContent ?? '').trim();
      if (id !== want)
        return `the card marked current is ${id}`;
      const g = grid!.getBoundingClientRect();
      const r = cards[0].getBoundingClientRect();
      return r.top >= g.top - 1 && r.bottom <= g.bottom + 1 ? 'marked and in view' :
        `marked, but out of view (${Math.round(r.top - g.top)} px from the top)`;
    }, id), {message: `the card ${target.phrase} marks as the current row`}).toBe('marked and in view');
  }, {description: 'the one card with the current-row border, scrolled into the viewer\'s window (auto scroll)'});

export const hoverOutline = Then('the card {string} in {widget} should be outlined under the pointer',
  async (page: Page, id: string, target: ElementRef) => {
    const card = await revealCard(page, target, id);
    await expect.poll(() => card.evaluate((e) => {
      if (!e.matches(':hover'))
        return 'the pointer is not on the card';
      const after = getComputedStyle(e, '::after');
      const [r, g, b] = (after.borderTopColor.match(/\d+/g) ?? []).map(Number);
      return `${after.borderTopWidth} ${b > r && b > g ? 'blue' : r > b ? 'orange or red' : 'grey'}`;
    }), {message: `the outline of card ${id} under the pointer`}).toBe('1px blue');
  }, {description: 'the card under the pointer gets a 1 px blue border (Cherry pick)'});

export const noCurrentCard = Then('no card of {widget} should be marked as the current row',
  async (page: Page, target: ElementRef) => {
    const loc = await viewerOf(page, target);
    await expect.poll(() => loc.locator('.datagrid-card-current').count(),
      {message: `cards of ${target.phrase} marked current`}).toBe(0);
  });

export const labelsAre = Then('the labels of {widget} should be {string}',
  async (page: Page, target: ElementRef, text: string) => {
    await expect.poll(() => labels(page, target),
      {message: `the labels beside the first row of cards of ${target.phrase}`}).toEqual(list(text));
  }, {description: 'the label column beside the topmost row of cards: the header line\'s label, then one per line, ' +
    'in order'});

export const labelsStart = Then('the labels of {widget} should start with {string}',
  async (page: Page, target: ElementRef, text: string) => {
    const want = list(text);
    await expect.poll(async () => (await labels(page, target)).slice(0, want.length),
      {message: `the first labels beside the first row of cards of ${target.phrase}`}).toEqual(want);
  });

export const sortArrow = Then('the {string} label of {widget} should show the sort arrow {string}',
  async (page: Page, label: string, target: ElementRef, arrow: string) => {
    const loc = await labelOf(page, target, label);
    await expect(loc.locator('.datagrid-sort'), `the sort arrow of the "${label}" label`).toHaveText(arrow);
  }, {description: '↑ ascending, ↓ descending'});

export const noSortArrow = Then('the {string} label of {widget} should show no sort arrow',
  async (page: Page, label: string, target: ElementRef) => {
    const loc = await labelOf(page, target, label);
    await expect(loc.locator('.datagrid-sort'), `the sort arrow of the "${label}" label`).toHaveText('');
  });

export const lineReads = Then('the {string} line of card {string} in {widget} should read {string}',
  async (page: Page, label: string, id: string, target: ElementRef, text: string) => {
    const line = await lineOf(page, target, id, label);
    await expect.poll(async () => ((await line.textContent()) ?? '').trim(),
      {message: `the "${label}" line of card ${id}`}).toBe(text);
  }, {description: 'the text the line shows: a value, or a joined line\'s values side by side ("312/50", "-" for an ' +
    'empty part); "" for an empty value'});

/** '#rrggbb' of a computed colour */
function hex(rgb: string): string {
  const [r, g, b] = (rgb.match(/\d+/g) ?? []).map(Number);
  return '#' + [r, g, b].map((x) => x.toString(16).padStart(2, '0')).join('');
}

export const lineColored = Then('the {string} line of card {string} in {widget} should be colored {string}',
  async (page: Page, label: string, id: string, target: ElementRef, color: string) => {
    const line = await lineOf(page, target, id, label);
    await expect.poll(async () =>
      hex(await line.locator('.datagrid-value').first().evaluate((e) => getComputedStyle(e).color)),
    {message: `the text colour of the "${label}" line of card ${id}`}).toBe(color.toLowerCase());
  }, {description: 'the colour the value is drawn in (its column\'s colour coding, darkened to read on white)'});

export const lineUncolored = Then('the {string} line of card {string} in {widget} should be in the default text color',
  async (page: Page, label: string, id: string, target: ElementRef) => {
    const line = await lineOf(page, target, id, label);
    await expect.poll(async () => line.locator('.datagrid-value').first().evaluate((e) => {
      const own = getComputedStyle(e).color;
      const text = getComputedStyle(e.closest('.datagrid')!).color;
      return own === text ? 'the default text colour' : `${own}, the default being ${text}`;
    }), {message: `the text colour of the "${label}" line of card ${id}`}).toBe('the default text colour');
  }, {description: 'no colour coding: the viewer\'s text colour'});

export const freshDot = Then('the {string} line of card {string} in {widget} should show a freshness dot',
  async (page: Page, label: string, id: string, target: ElementRef) => {
    const line = await lineOf(page, target, id, label);
    await expect(line.locator('.datagrid-fresh'), `the freshness dot of the "${label}" line of card ${id}`)
      .toBeVisible();
  });

export const noFreshDot = Then('the {string} line of card {string} in {widget} should show no freshness dot',
  async (page: Page, label: string, id: string, target: ElementRef) => {
    const line = await lineOf(page, target, id, label);
    await expect(line, `the "${label}" line of card ${id}`).toBeVisible();
    await expect(line.locator('.datagrid-fresh'), `a freshness dot on the "${label}" line of card ${id}`)
      .toHaveCount(0);
  });

export const structureDrawn = Then('card {string} in {widget} should show a structure drawing',
  async (page: Page, id: string, target: ElementRef) => {
    const card = await revealCard(page, target, id);
    await expect.poll(() => card.locator('.datagrid-structure').evaluate((box) => {
      const canvas = box.querySelector('canvas');
      if (canvas === null)
        return 'no drawing';
      const ctx = canvas.getContext('2d');
      if (ctx === null || canvas.width === 0 || canvas.height === 0)
        return 'an empty canvas';
      const data = ctx.getImageData(0, 0, canvas.width, canvas.height).data;
      let ink = 0;
      for (let i = 3; i < data.length; i += 4) {
        if (data[i] > 0)
          ink++;
      }
      return ink > 50 ? 'a drawing' : `a canvas with ${ink} painted pixels`;
    }), {message: `the structure box of card ${id}`}).toBe('a drawing');
  }, {description: 'the structure box at the top of the card holds a canvas the structure is painted on'});

export const noStructure = Then('card {string} in {widget} should show no structure drawing',
  async (page: Page, id: string, target: ElementRef) => {
    const card = await revealCard(page, target, id);
    await expect(card.locator('.datagrid-header'), `the ID line of card ${id}`).toBeVisible();
    await expect(card.locator('.datagrid-structure canvas'), `a drawing on card ${id}`).toHaveCount(0);
  });

export const noStructureBox = Then('the cards of {widget} should have no structure box',
  async (page: Page, target: ElementRef) => {
    const loc = await viewerOf(page, target);
    await expect(loc.locator('.datagrid-card').first(), `a card of ${target.phrase}`).toBeVisible();
    await expect(loc.locator('.datagrid-structure'), `structure boxes in ${target.phrase}`).toHaveCount(0);
  }, {description: 'the cards start with their ID line: no structure column to draw'});

const FONT_PARTS: Record<string, string> = {
  IDs: '.datagrid-header-value', labels: '.datagrid-label-text', values: '.datagrid-value'};

export const fontOf = Then('the {word} of {widget} should be drawn in {string}',
  async (page: Page, what: string, target: ElementRef, font: string) => {
    const selector = FONT_PARTS[what];
    if (!selector)
      throw new Error(`a Datagrid draws its ${Object.keys(FONT_PARTS).join(', ')} in a font, not its ${what}`);
    const loc = await viewerOf(page, target);
    const want = font.toLowerCase().split(/\s+/);
    await expect.poll(() => loc.locator(selector).first().evaluate((e) => {
      const s = getComputedStyle(e);
      const weight = Number(s.fontWeight) >= 600 ? 'bold' : 'normal';
      const family = s.fontFamily.split(',')[0].replace(/["']/g, '').trim();
      return [s.fontStyle === 'italic' ? 'italic' : '', weight, s.fontSize, family]
        .filter((p) => p !== '').join(' ').toLowerCase();
    }), {message: `the font of the ${what} of ${target.phrase}`})
      .toBe([want.includes('italic') ? 'italic' : '', want.includes('bold') ? 'bold' : 'normal',
        ...want.filter((w) => !['italic', 'bold', 'normal'].includes(w))].filter((p) => p !== '').join(' '));
  }, {description: 'IDs, labels or values: "[italic] [bold] <size>px <family>", as the browser computes it'});

export const perRow = Then('{widget} should lay out {int} card(s) per row',
  async (page: Page, target: ElementRef, count: number) => {
    const loc = await viewerOf(page, target);
    await expect.poll(() => loc.evaluate((el: Element, cellSelector: string) => {
      const cells = Array.from(el.querySelectorAll(`.datagrid-cards ${cellSelector}`)) as HTMLElement[];
      if (cells.length === 0)
        return 0;
      const tops = cells.map((c) => Math.round(c.getBoundingClientRect().top));
      const top = Math.min(...tops);
      return tops.filter((t) => t === top).length;
    }, CELL), {message: `cards in the first row of ${target.phrase}`}).toBe(count);
  }, {description: 'the cards side by side in the first row, after the label column'});

async function labelColumnWidth(page: Page, target: ElementRef): Promise<number> {
  const loc = await viewerOf(page, target);
  return loc.locator('.datagrid-labels').first().evaluate((e) => Math.round(e.getBoundingClientRect().width));
}

export const labelWidth = Then('the label column of {widget} should be {int} px wide',
  async (page: Page, target: ElementRef, width: number) => {
    await expect.poll(() => labelColumnWidth(page, target), {message: `the label column of ${target.phrase}`})
      .toBe(width);
  });

export const labelNarrower = Then('the label column of {widget} should be narrower than {int} px',
  async (page: Page, target: ElementRef, width: number) => {
    await expect.poll(() => labelColumnWidth(page, target), {message: `the label column of ${target.phrase}`})
      .toBeLessThan(width);
  });

export const firstCardWhole = Then('the first card of {widget} should be whole in view',
  async (page: Page, target: ElementRef) => {
    const loc = await viewerOf(page, target);
    await expect.poll(() => loc.evaluate((el: Element) => {
      const grid = el.querySelector('.datagrid-cards') as HTMLElement | null;
      const card = el.querySelector('.datagrid-card');
      if (grid === null || card === null)
        return 'no card';
      const g = grid.getBoundingClientRect();
      const r = card.getBoundingClientRect();
      const right = g.left + grid.clientWidth;
      return r.left >= g.left - 1 && r.right <= right + 1 ? 'whole' :
        `${Math.round(r.right - right)} px of it past the viewer's edge`;
    }), {message: `the first card of ${target.phrase}`}).toBe('whole');
  }, {description: 'the first card lies within the width the viewer shows, its scroll bar aside'});

export const cardSize = Then('the cards of {widget} should be {int} px wide and {int} px tall',
  async (page: Page, target: ElementRef, w: number, h: number) => {
    const loc = await viewerOf(page, target);
    await expect.poll(() => loc.locator('.datagrid-card').first().evaluate((e) => {
      const r = e.getBoundingClientRect();
      return `${Math.round(r.width)} x ${Math.round(r.height)}`;
    }), {message: `the size of a card of ${target.phrase}`}).toBe(`${w} x ${h}`);
  });

export const everyRowLabelled = Then('every row of cards of {widget} should start with the labels',
  async (page: Page, target: ElementRef) => {
    const loc = await viewerOf(page, target);
    await expect.poll(() => loc.evaluate((el: Element, cellSelector: string) => {
      const grid = el.querySelector('.datagrid-cards');
      if (grid === null)
        return 'no cards';
      const topOf = (e: Element) => Math.round(e.getBoundingClientRect().top);
      const rows = new Set(Array.from(grid.querySelectorAll(cellSelector)).map(topOf));
      const labelled = new Set(Array.from(grid.querySelectorAll('.datagrid-labels')).map(topOf));
      const missing = [...rows].filter((top) => !labelled.has(top));
      return rows.size < 2 ? `${rows.size} row(s) of cards on the page` :
        missing.length === 0 ? 'every row' : `${missing.length} of ${rows.size} rows without labels`;
    }, CELL), {message: `the rows of cards of ${target.phrase} that start with the label column`}).toBe('every row');
  }, {description: 'each row of cards on the page (two at least) has the label column at its start, level with it'});

export const noTooltip = Then('no tooltip should show', async (page: Page) => {
  // u2 shows a tooltip some 300 ms after the pointer came; one that would show has by then
  const deadline = Date.now() + 1500;
  while (Date.now() < deadline) {
    const shown = await page.evaluate(() => Array.from(document.querySelectorAll('[role="tooltip"], .d4-tooltip'))
      .filter((t) => getComputedStyle(t).display !== 'none' && getComputedStyle(t).visibility !== 'hidden' &&
        (t.textContent ?? '').trim() !== '')
      .map((t) => (t.textContent ?? '').trim().slice(0, 60)));
    if (shown.length > 0)
      throw new Error(`a tooltip showed: "${shown.join('", "')}"`);
    await page.waitForTimeout(100);
  }
}, {description: 'for 1.5 s after the pointer came, no tooltip with text shows (u2\'s show delay is some 300 ms)'});

export const tooltipDrawing = Then('the tooltip should show a structure drawing', async (page: Page) => {
  await expect.poll(() => page.evaluate(() => {
    const tips = Array.from(document.querySelectorAll('[role="tooltip"]')).filter((t) => {
      const s = getComputedStyle(t);
      return (t as HTMLElement).offsetParent !== null ||
        s.position === 'fixed' && s.visibility !== 'hidden' && s.display !== 'none';
    });
    const canvas = tips.map((t) => t.querySelector('canvas')).find((c) => c !== null);
    if (!canvas) {
      return tips.length === 0 ? 'no tooltip' :
        `a tooltip without a drawing: "${(tips[0].textContent ?? '').slice(0, 60)}"`;
    }
    const ctx = canvas.getContext('2d');
    if (ctx === null || canvas.width === 0)
      return 'an empty canvas';
    const data = ctx.getImageData(0, 0, canvas.width, canvas.height).data;
    let ink = 0;
    for (let i = 3; i < data.length; i += 4) {
      if (data[i] > 0)
        ink++;
    }
    return ink > 50 ? 'a drawing' : `a canvas with ${ink} painted pixels`;
  }), {message: 'the tooltip shown'}).toBe('a drawing');
}, {description: 'the visible tooltip holds a canvas with a structure painted on it'});

export const setColumnFormat = When('user sets the format of the {string} column to {string}',
  async (page: Page, column: string, format: string) => {
    await page.evaluate(([c, f]) => {
      const col = grok.shell.tv.dataFrame.col(c);
      if (col === null)
        throw new Error(`no "${c}" column`);
      col.meta.format = f;
    }, [column, format] as [string, string]);
  }, {tier: 'api', description: 'the column\'s format tag (what every viewer of the table formats its values by); ' +
    'the UI path is the column\'s Properties'});

export const scrollToCard = When('user scrolls {widget} to the card {string}',
  async (page: Page, target: ElementRef, id: string) => {
    const loc = await viewerOf(page, target);
    // a resize just before lays the cards out again on the next frames: the card found may be laid out anew under it
    await expect.poll(async () => {
      await revealCard(page, target, id);
      return loc.evaluate(async (el: Element, [want, cellSelector]: [string, string]) => {
        const grid = el.querySelector('.datagrid-cards') as HTMLElement;
        const find = () => Array.from(grid.querySelectorAll(cellSelector)).find((c) =>
          (c.querySelector('.datagrid-header')?.textContent ?? '').trim() === want);
        const cell = find();
        if (cell === undefined)
          return 'the card went out of the window';
        grid.scrollTop += cell.getBoundingClientRect().top - grid.getBoundingClientRect().top;
        await new Promise((resolve) => requestAnimationFrame(() => requestAnimationFrame(resolve)));
        const again = find();
        return again !== undefined &&
          Math.abs(again.getBoundingClientRect().top - grid.getBoundingClientRect().top) < 1 ?
          'at the top' : 'not at the top yet';
      }, [id, CELL] as [string, string]);
    }, {message: `the row of card ${id} at the top of ${target.phrase}`}).toBe('at the top');
  }, {tier: 'ui', description: 'the cards scrolled until the row of that card is the first on screen'});

export const firstRowOnScreen = Then('the first row of cards on screen in {widget} should hold the card {string}',
  async (page: Page, target: ElementRef, id: string) => {
    const loc = await viewerOf(page, target);
    await expect.poll(() => loc.evaluate((el: Element, cellSelector: string) => {
      const grid = el.querySelector('.datagrid-cards') as HTMLElement | null;
      if (grid === null)
        return [];
      const top = grid.getBoundingClientRect().top;
      const idOf = (c: Element) => (c.querySelector('.datagrid-header')?.textContent ?? '').trim();
      const cells = Array.from(grid.querySelectorAll(cellSelector))
        .map((c) => ({r: c.getBoundingClientRect(), id: idOf(c)}))
        .filter((c) => c.r.bottom > top + 1)
        .sort((a, b) => a.r.top - b.r.top || a.r.left - b.r.left);
      return cells.filter((c) => Math.abs(c.r.top - cells[0].r.top) < 1).map((c) => c.id);
    }, CELL), {message: `the cards of the first row on screen in ${target.phrase}`}).toContain(id);
  }, {description: 'the topmost row of cards the viewer shows, partly scrolled away or not, holds that card'});

// --- gestures -------------------------------------------------------------------------------------------------------

async function clickCard(page: Page, target: ElementRef, id: string, keys: string[] = []): Promise<void> {
  const card = await revealCard(page, target, id);
  await guideHop(page, card);
  // on the card's ID line, clear of the copy icon at its end: the ID line is on every card, a structure is not
  const line = card.locator('.datagrid-header');
  const box = (await line.boundingBox())!;
  await gestures.withKeys(page, keys, () =>
    line.click({position: {x: Math.min(12, box.width / 4), y: box.height / 2}}));
}

export const clickOnCard = When('user clicks the card {string} in {widget}',
  (page: Page, id: string, target: ElementRef) => clickCard(page, target, id),
  {tier: 'ui', description: 'a plain click on the card (on its ID line, away from the copy icon)'});

export const clickOnCardHolding = When('user clicks the card {string} in {widget} holding {key}',
  (page: Page, id: string, target: ElementRef, key: string) => clickCard(page, target, id, gestures.keysOf(key)),
  {tier: 'ui', description: 'Control means Command on macOS (toggle, with Shift too), Shift alone picks the range ' +
    'from the card clicked last'});

export const rightClickCard = When('user right-clicks the card {string} in {widget}',
  async (page: Page, id: string, target: ElementRef) => {
    const card = await revealCard(page, target, id);
    await guideHop(page, card);
    await card.locator('.datagrid-header').click({button: 'right'});
    await expect(page.locator(VIEWER_MENU).last(), 'the menu the right-click opens').toBeVisible();
  }, {tier: 'ui', description: 'opens the platform\'s viewer menu (the cards\' items first) at the card and leaves ' +
    'it open for "the open menu should list" and "picks … from the open menu"'});

export const dblclickLabel = When('user double-clicks the {string} label of {widget}',
  async (page: Page, label: string, target: ElementRef) => {
    const loc = await labelOf(page, target, label);
    await guideHop(page, loc);
    await loc.dblclick();
  }, {tier: 'ui', description: 'a label of the topmost row of cards on screen'});

/** Hovers `loc`, the pointer coming in from off the cards. A pointer left resting on the cards while they scrolled to
 * the next target (a step reveals it) can lose the next tooltip in u2's Tooltip: shown for the target, then hidden
 * before it is drawn, until the pointer leaves and comes back. A hand moves in from elsewhere; so does the step, by
 * the viewer's title bar. */
async function hoverAfresh(page: Page, target: ElementRef, loc: Locator, atStart = false): Promise<void> {
  const viewer = await viewerOf(page, target);
  await guideHop(page, loc);
  if (await viewer.evaluate((el) => el.matches(':hover'))) {
    const box = (await viewer.boundingBox())!;
    await page.mouse.move(box.x + box.width / 2, Math.max(0, box.y - 8));
  }
  if (!atStart) {
    await loc.hover();
    return;
  }
  const box = (await loc.boundingBox())!;
  await loc.hover({position: {x: Math.min(6, box.width / 4), y: box.height / 2}});
}

export const hoverLabel = When('user hovers over the {string} label of {widget}',
  async (page: Page, label: string, target: ElementRef) =>
    hoverAfresh(page, target, await labelOf(page, target, label)),
  {tier: 'ui'});

export const hoverLine = When('user hovers over the {string} line of card {string} in {widget}',
  async (page: Page, label: string, id: string, target: ElementRef) => {
    const line = await lineOf(page, target, id, label);
    // on the text: the line is as wide as the card, its value centred
    await hoverAfresh(page, target, line.locator('span').first());
  }, {tier: 'ui'});

export const hoverFreshDot = When(
  'user hovers over the freshness dot of the {string} line of card {string} in {widget}',
  async (page: Page, label: string, id: string, target: ElementRef) =>
    hoverAfresh(page, target, (await lineOf(page, target, id, label)).locator('.datagrid-fresh')),
  {tier: 'ui'});

export const hoverId = When('user hovers over the ID of card {string} in {widget}',
  async (page: Page, id: string, target: ElementRef) => {
    const card = await revealCard(page, target, id);
    // on the ID's start: the copy icon lies over the line's end, and over a cut ID's middle
    await hoverAfresh(page, target, card.locator('.datagrid-header-value, .datagrid-header .datagrid-missing').first(),
      true);
  }, {tier: 'ui', description: 'the pointer on the ID under the structure: the copy icon shows over the line\'s end'});

export const clickCopy = When('user clicks the copy icon of card {string} in {widget}',
  async (page: Page, id: string, target: ElementRef) => {
    const card = await revealCard(page, target, id);
    const icon = card.locator('.datagrid-copy');
    await expect(icon, `the copy icon of card ${id}, shown under the pointer`).toBeVisible();
    await guideHop(page, icon);
    await icon.click();
  }, {tier: 'ui'});

// --- drag and drop --------------------------------------------------------------------------------------------------

/** A seeded generator, so a drag's path is the same on every run. */
function seeded(text: string): () => number {
  let s = [...text].reduce((h, c) => (h * 31 + c.charCodeAt(0)) >>> 0, 2166136261);
  return () => {
    s = (s * 1664525 + 1013904223) >>> 0;
    return s / 4294967296;
  };
}

/** Where a hand presses a card: on its ID line, near its start (the copy icon lies over the line's end). */
async function pressPoint(card: Locator): Promise<{x: number, y: number}> {
  const box = (await card.locator('.datagrid-header').boundingBox())!;
  return {x: box.x + Math.min(14, box.width / 4), y: box.y + box.height / 2};
}

/** A hand's way from one point to another: eased, bowed to one side, trembling a little, a few ms a step. */
async function glide(page: Page, from: {x: number, y: number}, to: {x: number, y: number}, rand: () => number):
  Promise<void> {
  const steps = 24;
  const len = Math.hypot(to.x - from.x, to.y - from.y) || 1;
  const bow = (rand() - 0.5) * 32;
  for (let i = 1; i <= steps; i++) {
    const t = i / steps;
    const ease = t * t * (3 - 2 * t);
    const arc = Math.sin(Math.PI * t) * bow;
    const tremor = i === steps ? 0 : 1.5;
    await page.mouse.move(
      from.x + (to.x - from.x) * ease - (to.y - from.y) / len * arc + (rand() - 0.5) * 2 * tremor,
      from.y + (to.y - from.y) * ease + (to.x - from.x) / len * arc + (rand() - 0.5) * 2 * tremor);
    await page.waitForTimeout(15);
  }
}

/** Presses the card `id` and moves it over the left (before) or right (after) part of the card `onto`, both on
 * screen, then lets go unless `hold`. */
async function dragCard(page: Page, target: ElementRef, id: string, onto: string, side: string, hold = false):
  Promise<void> {
  if (side !== 'before' && side !== 'after')
    throw new Error(`a card is dropped before or after another, not "${side}"`);
  const loc = await viewerOf(page, target);
  const to = await revealCard(page, target, onto);
  const from = cardIn(loc, id);
  // the hand presses the ID line: that line, not the whole card, has to be on screen
  const pressable = await from.locator('.datagrid-header').evaluate((e) => {
    const g = e.closest('.datagrid-cards')!.getBoundingClientRect();
    const r = e.getBoundingClientRect();
    return r.top >= g.top - 1 && r.bottom <= g.bottom + 1;
  }).catch(() => false);
  if (!pressable) {
    throw new Error(`the ID line of card ${id} is not on screen beside ${onto}: a drag between them needs both in ` +
      `the viewer's window`);
  }
  const rand = seeded(`${id}>${onto}`);
  const start = await pressPoint(from);
  const box = (await to.boundingBox())!;
  const end = {x: box.x + box.width * (side === 'before' ? 0.2 : 0.8), y: box.y + box.height / 2};
  await guideHop(page, from);
  await page.mouse.move(start.x, start.y);
  await page.mouse.down();
  await glide(page, start, end, rand);
  if (!hold)
    await page.mouse.up();
}

export const dragCardTo = When('user drags the card {string} {word} the card {string} in {widget}',
  (page: Page, id: string, side: string, onto: string, target: ElementRef) => dragCard(page, target, id, onto, side),
  {tier: 'ui', description: 'pressed on its ID line, moved the way a hand moves (eased, bowed, trembling) over the ' +
    'left (before) or right (after) part of the other card, and let go: a picked card takes every picked one along'});

export const dragCardHeld = When('user drags the card {string} {word} the card {string} in {widget} and holds it',
  (page: Page, id: string, side: string, onto: string, target: ElementRef) =>
    dragCard(page, target, id, onto, side, true),
  {tier: 'ui', description: 'the same drag, the mouse button still down (for Escape, then "user lets go of the ' +
    'mouse button")'});

export const letGo = When('user lets go of the mouse button', async (page: Page) => {
  await page.mouse.up();
}, {tier: 'ui'});

export const trembleClick = When('user presses the card {string} in {widget} with a {int} px tremor and lets go',
  async (page: Page, id: string, target: ElementRef, px: number) => {
    const card = await revealCard(page, target, id);
    const at = await pressPoint(card);
    const rand = seeded(`tremor ${id}`);
    await guideHop(page, card);
    await page.mouse.move(at.x, at.y);
    await page.mouse.down();
    for (let i = 0; i < 8; i++) {
      await page.mouse.move(at.x + (rand() - 0.5) * 2 * px, at.y + (rand() - 0.5) * 2 * px);
      await page.waitForTimeout(15);
    }
    await page.mouse.up();
  }, {tier: 'ui', description: 'a press on the card\'s ID line that shakes within that many pixels before the ' +
    'release, as an unsteady hand clicks'});

// --- what the viewer extracts ---------------------------------------------------------------------------------------

export const currentTable = Then('the current view should show table {string}', async (page: Page, name: string) => {
  await expect.poll(() => page.evaluate(() => grok.shell.tv?.dataFrame?.name ?? 'no table view is current'),
    {message: 'the table of the current view'}).toBe(name);
}, {description: 'the view in front is a table view of that table (an extract opens one)'});

export const sameColumns = Then('table {string} should have the columns of table {string}',
  async (page: Page, table: string, source: string) => {
    await expect.poll(() => page.evaluate(([t, s]: [string, string]) => {
      const of = (name: string) => {
        const df = (grok.shell.tables as {name: string}[]).find((d) => d.name === name) as any;
        return df ? df.columns.toList().map((c: any) => `${c.name}: ${c.type}`) : [`no table ${name}`];
      };
      const [a, b] = [of(t), of(s)];
      return JSON.stringify(a) === JSON.stringify(b) ? 'the same' : `${a.join(', ')} | ${s}: ${b.join(', ')}`;
    }, [table, source] as [string, string]), {message: `the columns of ${table} against ${source}`}).toBe('the same');
  }, {description: 'the same column names and types, in the same order'});

export const extractedColumn = Then('the {string} column of table {string} should read {string}',
  async (page: Page, column: string, table: string, values: string) => {
    await expect.poll(() => page.evaluate(([c, t]: [string, string]) => {
      const df = (grok.shell.tables as {name: string}[]).find((d) => d.name === t) as any;
      return df?.col(c)?.toList().map(String) ?? null;
    }, [column, table] as [string, string]),
    {message: `the ${column} column of table ${table}`, timeout: pollMs(15000)}).toEqual(list(values));
  }, {description: 'the values of a column of an open table, top to bottom: what Extract to new table made of ' +
    'the cards, in card order'});

// --- the Columns dialog (src/settings/columns-dialog.ts) ------------------------------------------------------------

element('ellipsis of Columns property', {
  selector: '.grok-prop-panel [name="prop-columns"] .property-grid-ellipsis-editor-ellipsis',
  description: 'the "…" at the end of the Columns row of the property grid: it opens the Columns dialog'});

const COLUMNS_DIALOG = '[role="dialog"][data-u2-name="columns"]';
// a line of the dialog: a row of its records input, keyed by the line's default label
const LINE_ROWS = `${COLUMNS_DIALOG} [data-u2-name="lines"] [role="row"][data-u2-item]`;
const LINE_CONTROLS: Record<string, string> = {
  label: 'input[type="text"]', actions: '[aria-label="Line actions"]', 'export check': 'input[type="checkbox"]',
  'remove button': '[aria-label="Remove"]'};

/** The line of the Columns dialog showing that label (what its label box holds). */
async function dialogLine(page: Page, label: string): Promise<Locator> {
  await expect.poll(() => dialogLines(page), {message: 'the lines of the Columns dialog'}).toContain(label);
  const index = (await dialogLines(page)).indexOf(label);
  return page.locator(LINE_ROWS).nth(index);
}

function dialogLines(page: Page): Promise<string[]> {
  return page.locator(LINE_ROWS).evaluateAll((rows) =>
    rows.map((r) => (r.querySelector('input[type="text"]') as HTMLInputElement | null)?.value ?? ''));
}

export const linesAre = Then('the lines of the Columns dialog should be {string}',
  async (page: Page, text: string) => {
    await expect.poll(() => dialogLines(page), {message: 'the labels of the lines of the Columns dialog, in order'})
      .toEqual(list(text));
  }, {description: 'the label each line shows, top to bottom'});

export const pickerLists = Then('the column picker should list:', async (page: Page, table: string[][]) => {
  const want = table.map(([heading, options]) => `${heading}: ${list(options).join(', ')}`);
  await expect.poll(() => page.evaluate(() => {
    const shown = (e: Element) => (e as HTMLElement).offsetParent !== null ||
      getComputedStyle(e).position === 'fixed' && getComputedStyle(e).display !== 'none';
    // the shown list a combobox controls
    const popup = Array.from(document.querySelectorAll('[role="combobox"]'))
      .map((box) => document.getElementById(box.getAttribute('aria-controls') ?? ''))
      .filter((list): list is HTMLElement => list !== null && shown(list)).pop();
    if (!popup)
      return ['the picker shows no list'];
    return Array.from(popup.querySelectorAll('[role="group"]')).filter((g) => getComputedStyle(g).display !== 'none')
      .map((g) => {
        const heading = document.getElementById(g.getAttribute('aria-labelledby') ?? '');
        const options = Array.from(g.querySelectorAll('[role="option"]')).map((o) => (o.textContent ?? '').trim());
        return `${(heading?.textContent ?? '').trim()}: ${options.join(', ')}`;
      });
  }), {message: 'the headings of the column picker\'s list and the columns under each'}).toEqual(want);
}, {description: '| heading | columns, comma-separated | rows, in the order the list shows them'});

async function dragLine(page: Page, from: string, to: string, onto: boolean): Promise<void> {
  const handle = (await dialogLine(page, from)).locator('[data-u2-part="handle"]');
  const target = await dialogLine(page, to);
  await guideHop(page, handle);
  const h = (await handle.boundingBox())!;
  const t = (await target.boundingBox())!;
  await page.mouse.move(h.x + h.width / 2, h.y + h.height / 2);
  await page.mouse.down();
  // past the drag threshold first, then onto the middle of the line (a join) or its top edge (a move above it)
  await page.mouse.move(h.x + h.width / 2, h.y + h.height / 2 + (t.y > h.y ? 12 : -12), {steps: 3});
  await page.mouse.move(t.x + t.width / 2, onto ? t.y + t.height / 2 : t.y + 2, {steps: 8});
  await page.mouse.up();
}

export const dropLineOnto = When('user drops the {string} line onto the {string} line',
  (page: Page, from: string, to: string) => dragLine(page, from, to, true),
  {tier: 'ui', description: 'drags the line by its grip and lets it go on the middle of the other line: the two join'});

export const dragLineAbove = When('user drags the {string} line above the {string} line',
  (page: Page, from: string, to: string) => dragLine(page, from, to, false),
  {tier: 'ui', description: 'drags the line by its grip and lets it go on the top edge of the other line: it moves ' +
    'there'});

async function openActions(page: Page, label: string): Promise<void> {
  const button = (await dialogLine(page, label)).locator(LINE_CONTROLS.actions);
  await guideHop(page, button);
  await button.click();
  await expect(page.locator(MENU).last(), `the actions of the "${label}" line`).toBeVisible();
}

export const lineAction = When('user picks {string} from the actions of the {string} line',
  async (page: Page, path: string, label: string) => {
    await openActions(page, label);
    await viewers.pickMenuPath(page, path);
  }, {tier: 'ui', description: 'the ⋮ of the line, then the item ("Split", "Join with > pIC50", "Restore original ' +
    'label")'});

export const openLineActions = When('user opens the actions of the {string} line', (page: Page, label: string) =>
  openActions(page, label),
{tier: 'ui', description: 'leaves the menu open for "the open menu should list"'});

export const renameLine = When('user renames the {string} line to {string}',
  async (page: Page, label: string, to: string) => {
    const input = (await dialogLine(page, label)).locator(LINE_CONTROLS.label);
    await guideHop(page, input);
    if (to !== '') {
      await gestures.typeVerified(input, to, `the label of the "${label}" line`);
      return;
    }
    await input.click();
    await input.press('ControlOrMeta+a');
    await input.press('Backspace');
    await expect(input, `the label of the "${label}" line, cleared`).toHaveValue('');
  }, {tier: 'ui', description: 'types the new label over the old one in the line\'s label box ("" clears it)'});

export const removeLine = When('user removes the {string} line', async (page: Page, label: string) => {
  const button = (await dialogLine(page, label)).locator(LINE_CONTROLS['remove button']);
  await guideHop(page, button);
  await button.click();
}, {tier: 'ui', description: 'the line\'s − button'});

export const exportOff = When('user unchecks the export of the {string} line', async (page: Page, label: string) => {
  const box = (await dialogLine(page, label)).locator(LINE_CONTROLS['export check']);
  await guideHop(page, box);
  await box.uncheck();
}, {tier: 'ui'});

export const exported = Then('the {string} line should go to PowerPoint', async (page: Page, label: string) => {
  const box = (await dialogLine(page, label)).locator(LINE_CONTROLS['export check']);
  await expect(box, `the Export check of the "${label}" line`).toBeChecked();
}, {description: 'the line\'s Export check is on'});

export const leftOut = Then('the {string} line should be left out of PowerPoint', async (page: Page, label: string) => {
  const box = (await dialogLine(page, label)).locator(LINE_CONTROLS['export check']);
  await expect(box, `the Export check of the "${label}" line`).not.toBeChecked();
}, {description: 'the line\'s Export check is off'});

/** Where the keyboard focus is: '<control> of the "<label>" line', 'elsewhere in the Columns dialog' or 'outside
 * it'. */
async function focusInDialog(page: Page): Promise<string> {
  return page.evaluate(([dialog, rows, controls]) => {
    const active = document.activeElement;
    if (active === null || active.closest(dialog) === null)
      return `outside the Columns dialog (on ${active?.tagName.toLowerCase() ?? 'nothing'}` +
        `${active?.getAttribute('aria-label') ? ` "${active.getAttribute('aria-label')}"` : ''})`;
    const row = active.closest(rows);
    if (row !== null) {
      const label = (row.querySelector('input[type="text"]') as HTMLInputElement | null)?.value ?? '';
      for (const [name, selector] of Object.entries(controls)) {
        if (active.matches(selector) || active.closest(selector) !== null)
          return `${name} of the "${label}" line`;
      }
      return `elsewhere on the "${label}" line`;
    }
    return 'elsewhere in the Columns dialog';
  }, [COLUMNS_DIALOG, LINE_ROWS.slice(COLUMNS_DIALOG.length + 1), LINE_CONTROLS] as
    [string, string, Record<string, string>]);
}

export const focusInColumns = Then('the focus should be in the Columns dialog', async (page: Page) => {
  await expect.poll(() => focusInDialog(page), {message: 'where the keyboard focus is'})
    .not.toMatch(/^outside/);
}, {description: 'the keyboard focus is on a control of the dialog (not on the page behind it), so its keys reach it'});

export const focusOnLine = Then('the focus should be on the {string} line', async (page: Page, label: string) => {
  await expect.poll(() => focusInDialog(page), {message: 'where the keyboard focus is'})
    .toMatch(new RegExp(` the "${label.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')}" line$`));
}, {description: 'a control of that line of the Columns dialog (its label box, ⋮, Export check or −) has the focus'});

export const focusOnRemove = Then('the focus should be on the remove button of the {string} line',
  async (page: Page, label: string) => {
    await expect.poll(() => focusInDialog(page), {message: 'where the keyboard focus is'})
      .toBe(`remove button of the "${label}" line`);
  }, {description: 'the − of that line of the Columns dialog has the keyboard focus'});

export const columnsDialogs = Then('{int} Columns dialog(s) should be open', async (page: Page, count: number) => {
  await expect.poll(() => page.locator(COLUMNS_DIALOG).filter({visible: true}).count(),
    {message: 'the Columns dialogs open'}).toBe(count);
}, {description: 'the Columns dialogs on the page (a viewer has one: its "..." again brings the open one forward)'});

export const dialogInFront = Then('the dialog titled {string} should be in front',
  async (page: Page, title: string) => {
    const front = new RegExp(`^${title.replace(/[.*+?^${}()|[\]\\]/g, '\\$&')} \\(`);
    await expect.poll(() => page.evaluate(() => {
    const dialogs = Array.from(document.querySelectorAll('[role="dialog"], .d4-dialog')).filter((d) => {
      const s = getComputedStyle(d);
      return s.display !== 'none' && s.visibility !== 'hidden' && d.getBoundingClientRect().width > 0;
    });
    if (dialogs.length === 0)
      return 'no dialog open';
    // the stacking of what is open: the z-index, then the order in the page
    const z = (d: Element) => {
      for (let e: Element | null = d; e !== null; e = e.parentElement) {
        const value = Number.parseInt(getComputedStyle(e).zIndex, 10);
        if (!Number.isNaN(value))
          return value;
      }
      return 0;
    };
    const top = dialogs.reduce((a, b) => z(b) >= z(a) ? b : a);
    // a u2 dialog names its title in aria-labelledby, a platform one has a title element
    const titleOf = (d: Element) => ((document.getElementById(d.getAttribute('aria-labelledby') ?? '') ??
      d.querySelector('.d4-dialog-title'))?.textContent ?? '').trim();
    return `${titleOf(top)} (of ${dialogs.map(titleOf).join(', ')})`;
    }), {message: 'the dialog in front'}).toMatch(front);
  }, {description: 'of the open dialogs, the one stacked highest (z-index, then page order) has that title'});

export const renameTable = When('user renames the table to {string}', async (page: Page, name: string) => {
  await page.evaluate((n) => {
    grok.shell.tv.dataFrame.name = n;
  }, name);
}, {tier: 'api', description: 'the current table view\'s table gets that name (the UI path is the table\'s Name ' +
  'in the context panel)'});

export const pressAtFocus = When('user presses {key} where the focus is', async (page: Page, key: string) => {
  await page.keyboard.press(gestures.normalizeKey(key));
}, {tier: 'ui', description: 'the key goes to the focused element as typed ("user presses Escape" aims Escape at ' +
  'the topmost dialog instead)'});
