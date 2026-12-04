/* What a stage exports, from the view's own menu (Export), as other Datagrok apps do: the report, a page to print or
   save as PDF from the browser's print dialog (the stage's panels made a printed document, each chart as an image,
   then the study's details, notes and log), and the stage's files. Datagrok's viewers save themselves as PNG from
   their own menu; the echarts charts get the same two items on a right click. */
import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as echarts from 'echarts/core';

import {startMismatch} from '../plan/calendar';
import {addColorItem} from '../utils/colors';
import {entered, esc} from '../data/sheet';
import {provenance} from '../plan/plan-file';
import type {LogEntry} from '../data/study-file';
import {StudyMeta, animalsLine, dateOf, dateText, ofGroups} from '../data/study-meta';
import {isoToday, plainError} from '../utils/ui';
import {whenText} from '../utils/format';
import {PmxFigure, popupFor} from '../hub/handlers';
import {pageIndex} from '../utils/panels';

/** A menu item: its name (one that changes: read each time it is shown, the button's own label, so the two never
 *  differ), what it does, its group (Export unless named) and, for one not always available, why it is not now
 *  (null: it is). */
export type Exports = [string | (() => string), () => void | Promise<void>, string?, (() => string | null)?][];

/** An item's name as it is now. */
const itemText = (x: Exports[number]): string => typeof x[0] === 'function' ? x[0]() : x[0];

export const failed = (e: any) =>
  grok.shell.error(plainError(e, 'The export could not be made. Try again; if it fails again, reload the page.'));

/** Runs a menu item as the menu and the toolbox do: one not available now says why (the ribbon's menu shows it
 *  enabled, and with isEnabled it swallowed the click: QA pass 4, Reset colors did nothing, said nothing). */
export function runItem(x: Exports[number]): void {
  const why = x[3]?.();
  if (why)
    return void grok.shell.info(esc(`${itemText(x)}: ${why}.`));
  // clicks while it runs, and for a moment after (a download is done at once), are one click: one file, not three
  if (running.has(x[1]))
    return;
  running.add(x[1]);
  const started = Date.now();
  void Promise.resolve().then(x[1]).catch(failed).finally(() =>
    setTimeout(() => running.delete(x[1]), Math.max(0, ONE_CLICK_MS - (Date.now() - started))));
}

/** The items running now (their actions). */
const running = new Set<Exports[number][1]>();
/** How long after it starts an item ignores more clicks. */
export const ONE_CLICK_MS = 1000;

// a group 'Data > Open as table' is a submenu of Data
const where = (x: Exports[number]) => (x[2] ?? 'Export').split(' > ');

/** An entry of the File menu: an item (what it runs, its shortcut, why it is off now), a submenu, or a line. */
type FileEntry = {text: string, run: () => void, why: () => string | null, shortcut?: string} |
  {text: string, sub: FileEntry[]} | '-';

/** What File does beyond the stage's items: Open…, and Save (its words, off with a reason) where the stage saves. */
interface FileCore {
  /** File's first item where the stage has it: a new plan, in a view of its own */
  newPlan?: () => void;
  open: () => void;
  save?: {text: () => string, run: () => void, why: () => string | null};
  /** File › Share…, after Save as… (hub-view.ts shareItem): every stage that saves a record has it */
  share?: {run: () => void, why: () => string | null};
}

/** The groups of the stage's items that go to File, each a submenu; File's own (Save as…) come after Save. */
const FILE_GROUPS: [string, string[]][] = [['Export', ['Export']], ['Documents', ['Documents']],
  ['View', ['View', 'Data']]];

/** The File menu's entries: Open… and Save (with their shortcuts), the stage's File items (Save as…), then Export,
 *  Documents and View as submenus (Data's tables under View; a submenu of one item is that item, "CSV: Statistics"). */
export function fileEntries(items: Exports, core: FileCore): FileEntry[] {
  const item = (x: Exports[number], text = itemText(x)): FileEntry => ({text, run: () => runItem(x),
    why: () => x[3]?.() ?? null});
  const entries: FileEntry[] = [...core.newPlan ? [{text: 'New plan', run: core.newPlan, why: () => null}] : [],
    {text: 'Open…', run: core.open, why: () => null, shortcut: 'Ctrl+O'}];
  if (core.save)
    entries.push({text: core.save.text(), run: core.save.run, why: core.save.why, shortcut: 'Ctrl+S'});
  // (an item of a group neither File's submenus nor the toolbox take is File's, not lost)
  const known = new Set([...FILE_GROUPS.flatMap(([, g]) => g), ...TOOLBOX_SECTIONS]);
  entries.push(...items.filter((x) => !known.has(where(x)[0])).map((x) => item(x)));
  if (core.share)
    entries.push({text: 'Share…', run: core.share.run, why: core.share.why});
  for (const [name, groups] of FILE_GROUPS) {
    const mine = items.filter((x) => groups.includes(where(x)[0]));
    if (!mine.length)
      continue;
    const sub: FileEntry[] = [];
    const subs = new Map<string, FileEntry[]>();
    for (const x of mine) {
      const inner = where(x)[1];
      if (inner && mine.filter((y) => where(y)[1] === inner).length === 1) {
        sub.push(item(x, `${inner}: ${itemText(x)}`));
        continue;
      }
      if (inner && !subs.has(inner)) {
        subs.set(inner, []);
        sub.push({text: inner, sub: subs.get(inner)!});
      }
      (inner ? subs.get(inner)! : sub).push(item(x));
    }
    entries.push('-', {text: name, sub});
  }
  // (one line between the groups, none twice)
  return entries.filter((e, i, a) => e !== '-' || a[i - 1] !== '-');
}

/** A stage's view menu, the platform's own (dropdowns in the ribbon): File (fileEntries: Open…, Save, Save as…,
 *  Export and Documents), View (the page, its colours, its tables), Study (its details and actions) and Help; an
 *  item off now says why on hover. Ctrl+O opens a study while the view is current. `own` takes what stops
 *  watching the keys, for the view to call when it closes. Answers what builds the menu again (an item's name
 *  changed: the platform's menu shows the names it was given). */
export function stageMenu(view: DG.ViewBase, items: Exports, core: FileCore,
  links: {study: ToolLink[], help: ToolLink[]}, own: (dispose: () => void) => unknown): () => void {
  const build = () => view.ribbonMenu = menuOf(items, core, links);
  build();
  const onKey = (e: KeyboardEvent) => {
    if ((e.ctrlKey || e.metaKey) && !e.altKey && !e.shiftKey && e.key.toLowerCase() === 'o' &&
      grok.shell.v?.dart === view.dart) {
      e.preventDefault();
      e.stopPropagation();
      core.open();
      // (the shortcut is File's Open… too: the platform opened File for it, and left it open, QA 0.1.3 designer D17)
      setTimeout(closeMenus);
    }
  };
  document.addEventListener('keydown', onKey, true);
  own(() => document.removeEventListener('keydown', onKey, true));
  return build;
}

function menuOf(items: Exports, core: FileCore, links: {study: ToolLink[], help: ToolLink[]}): DG.Menu {
  const menu = DG.Menu.create();
  const add = (m: DG.Menu, x: FileEntry) => {
    if (x === '-')
      m.separator();
    else if ('sub' in x) {
      const g = m.group(x.text);
      x.sub.forEach((y) => add(g, y));
      g.endGroup();
    } else
      m.item(x.text, () => x.run(), null, {shortcut: x.shortcut, isEnabled: x.why});
  };
  const group = (name: string, entries: FileEntry[]) => {
    const kept = entries.filter((e, i, all) => e !== '-' || (i > 0 && i < all.length - 1));
    if (!kept.length)
      return;
    const g = menu.group(name);
    kept.forEach((e) => add(g, e));
    g.endGroup();
  };
  const linked = (l: ToolLink[]): FileEntry[] => l.map(([text, run]) => ({text, run, why: () => null}));
  const entries = fileEntries(items, core);
  const at = entries.findIndex((e) => e !== '-' && 'sub' in e && e.text === 'View');
  const viewSub = at < 0 ? [] : (entries[at] as {sub: FileEntry[]}).sub;
  group('File', at < 0 ? entries : entries.slice(0, at));
  group('View', viewSub);
  group('Study', [...linked(links.study.filter(([t]) => t !== 'Open…')),
    ...items.filter((x) => where(x)[0] === 'Study').map((x): FileEntry => ({text: itemText(x),
      run: () => runItem(x), why: () => x[3]?.() ?? null}))]);
  group('Help', linked(links.help));
  return menu;
}

/** Closes the platform's menus open now (a ribbon menu's dropdown, a right-click menu); whether one was open.
 *  ponytail: the platform has no call to close a menu it opened itself: a click outside, as the user closes one, and
 *  what is left of it then taken off the page (by its class); a call, when the platform gives one. */
export function closeMenus(): boolean {
  const open = () => [...document.querySelectorAll<HTMLElement>('.d4-menu-popup')]
    .filter((m) => m.offsetParent && !m.closest('[role="menubar"]'));
  // the ribbon's File, View… opened by a click: its dropdown lives in the menu bar, which the platform keeps (taken
  // off the page, the menu would be gone for good): hidden until the pointer comes back to its item (QA 0.1.3 round 3
  // designer prev 17, File stayed open after Esc and a click elsewhere)
  const dropped = [...document.querySelectorAll<HTMLElement>('[role="menubar"] .d4-vert-menu')]
    .filter((m) => m.offsetParent);
  if (!open().length && !dropped.length)
    return false;
  for (const type of ['mousedown', 'mouseup', 'click'])
    document.body.dispatchEvent(new MouseEvent(type, {bubbles: true, cancelable: true}));
  open().forEach((m) => m.remove());
  for (const m of dropped.filter((x) => x.offsetParent)) {
    const item = m.closest<HTMLElement>('.d4-menu-item-horz') ?? m.parentElement;
    item?.dispatchEvent(new MouseEvent('mouseleave'));
    item?.dispatchEvent(new MouseEvent('mouseout', {bubbles: true}));
    if (!m.offsetParent)
      continue;
    m.style.display = 'none';
    item?.addEventListener('mouseenter', () => m.style.display = '', {once: true});
  }
  return true;
}

/** Why a button the File menu stands for (Save) is off now: hidden, or off with its reason; null: on. */
export const reasonOf = (b: HTMLElement, hidden = 'Open a study first') => b.hidden ? hidden :
  b.getAttribute('aria-disabled') === 'true' ? b.getAttribute('aria-description') ?? 'Not available now' : null;

/** A toolbox link: its text, what it does, its tooltip. */
export type ToolLink = [string, () => void, string?];

/** A toolbox: sections of links, each open (the Overview's and every page's); a section with no link is left out;
 *  a section may be an element of its own (the page's index). */
export function toolbox(sections: [string, ToolLink[] | HTMLElement][]): HTMLElement {
  const acc = ui.accordion('pmx-toolbox');
  for (const [title, links] of sections.filter(([, l]) => l instanceof HTMLElement || l.length)) {
    const body = links instanceof HTMLElement ? links : ui.divV(links.map(([text, run, tip]) =>
      ui.link(text, () => run(), tip)), {style: {gap: '6px'}});
    acc.addPane(title, () => body, true);
  }
  return acc.root;
}

/** The toolbox groups of a stage's items: the study's (Propose groups…) and the view's (tables, colours). */
const TOOLBOX_SECTIONS = ['Study', 'View'];

/** A page's toolbox: the page's index (On this page: each panel, a hidden one with "+ show"), then its actions: `study`
 *  (Open…, the study's details), its Study and View items (Customize this page), `help` last; what File holds (Save,
 *  the exports, the documents) is not listed. `page`: the stage's panels (panelGrid, panelTabs). */
export function stageToolbox(items: Exports, study: ToolLink[], help: ToolLink[], page?: HTMLElement): HTMLElement {
  const section = (x: Exports[number]) => where(x)[0] === 'Data' ? 'View' : where(x)[0];
  const label = (x: Exports[number]) => where(x)[1] ? `${where(x)[1]}: ${itemText(x)}` : itemText(x);
  const link = ([text, run, tip]: ToolLink) => ui.link(text, () => run(), tip);
  // (an item whose name changes, named again by relabel)
  const live: [HTMLElement, Exports[number]][] = [];
  const of = (s: string) => items.filter((x) => section(x) === s).map((x) => {
    const l = link([label(x), () => runItem(x)]);
    if (typeof x[0] === 'function')
      live.push([l, x]);
    return l;
  });
  // (Open… is File's)
  const box = ui.divV([...study.filter(([t]) => t !== 'Open…').map(link), ...TOOLBOX_SECTIONS.flatMap(of),
    ...help.map(link)], {style: {gap: '6px'}});
  const root = toolbox([...page ? [['On this page', pageIndex(page)] as [string, HTMLElement]] : [], ['Actions', box]]);
  relabels.set(root, () => live.forEach(([l, x]) => l.textContent = label(x)));
  return root;
}

type Relabel = () => void;
const relabels = new WeakMap<HTMLElement, Relabel>();

/** A stage's toolbox (stageToolbox) with its items' names as they are now (the ribbon's button renamed: "Open the
 *  followed study" in the ribbon and "Follow this study" in the toolbox, QA 0.1.3 browser check). */
export const relabel = (toolboxRoot: HTMLElement) => relabels.get(toolboxRoot)?.();

/** Saves a text, a file's bytes or a data URL as a file; the browser shows its own download, nothing added (QA dev
 *  0.1.3). One that could not be made is said as an error. */
export function download(name: string, content: string | Uint8Array, type = 'text/plain'): void {
  try {
    if (typeof content === 'string' && content.startsWith('data:')) { // (a chart's image: already a URL)
      const a = document.createElement('a');
      a.href = content;
      a.download = name;
      a.click();
    } else {
      // a CSV with a BOM, or Excel on Windows reads its UTF-8 (mm³, −, —) as "mmÂ³" (QA dev 0.1.3); not the
      // modelling dataset, whose first character must be NONMEM's "@" (IGNORE=@)
      const bom = type === 'text/csv' && typeof content === 'string' && !content.startsWith('@') ? '﻿' : '';
      DG.Utils.download(name, typeof content === 'string' ? bom + content : content.slice(), type);
    }
  } catch (e) {
    grok.shell.error(esc(plainError(e, `"${name}" could not be downloaded. Try again.`)));
  }
}

export const pngOf = (chart: echarts.ECharts) =>
  chart.getDataURL({type: 'png', pixelRatio: 2, backgroundColor: '#fff'});

/** The legend item under a mouse event on `chart`: its name and its series' colour (null: not on a legend item). */
function legendItemAt(chart: echarts.ECharts, e: MouseEvent): {name: string, color: string} | null {
  const r = chart.getDom().getBoundingClientRect();
  // ponytail: echarts marks a legend item's group only with its private __legendDataIndex; if a version drops it,
  // the menu simply has no colour item
  let el: any = chart.getZr().handler.findHover(e.clientX - r.left, e.clientY - r.top)?.target;
  while (el && el.__legendDataIndex === undefined)
    el = el.parent;
  const name = el?.children?.().find((c: any) => c.type === 'text')?.style?.text;
  // a series' colour: its own (the KM, spider and waterfall charts) or its items' (the band charts)
  const series = ((chart.getOption().series ?? []) as {name?: string, color?: unknown, itemStyle?: {color?: unknown}}[])
    .find((s) => s.name === name);
  const color = series?.itemStyle?.color ?? series?.color;
  return typeof name === 'string' && typeof color === 'string' ? {name, color} : null;
}

/** The height drawn of `chart`'s first legend, in pixels (0: none, or not measurable). */
function legendHeight(chart: echarts.ECharts): number {
  // ponytail: echarts' getModel / getViewOfComponentModel are internal (not in its typings); if a version drops
  // them, the height reads 0 and the plot keeps its screen margin
  const c = chart as any;
  const model = c.getModel?.()?.getComponent?.('legend');
  const h = model ? c.getViewOfComponentModel?.(model)?.group?.getBoundingRect?.()?.height : 0;
  return Number.isFinite(h) ? h : 0;
}

/** An echarts chart's right-click menu: the figure's actions (handlers.ts: Save as PNG, Copy as image), named after
 *  its panel; on a group's legend item, Change color… first, the platform's colour picker, the colour then the
 *  study's (a canvas cannot be bound: the menu is built from the same actions). */
export function chartMenu(host: HTMLElement): void {
  host.addEventListener('contextmenu', (e) => {
    const chart = echarts.getInstanceByDom(host);
    // a right click the chart has taken for itself (an animal's menu on its bar) is not the figure's
    if (!chart || e.defaultPrevented)
      return;
    e.preventDefault();
    const name = host.closest<HTMLElement>('.pmx-panel')?.dataset.panel ?? 'figure';
    const item = legendItemAt(chart, e);
    popupFor(new PmxFigure(name, {chart: host}), {causedBy: e}, (menu) => {
      if (item && addColorItem(menu, item.name, item.color))
        menu.separator();
    });
  });
}

/** A chart as an image: echarts' own, a Datagrok viewer drawn by the platform's html2canvas; null: not drawn. */
async function imageOf(el: HTMLElement): Promise<string | null> {
  const chart = echarts.getInstanceByDom(el);
  if (chart) {
    // a scrolled legend ("1/2" and arrows) would leave groups off the paper: every group shown for the image; a
    // legend in more than one row (that one, or one wrapped at the sheet's width) pushes the plot down by its extra
    // rows, else they print over the plot's top labels and gridline (QA pass 4); the screen's put back after
    // drawn at the sheet's width whatever its width on screen: a chart pictured narrow (a panel just shown, a side
    // column) came out blown up to the page, its legend 60 px high (QA 0.1.3); its screen size put back after
    // the screen's size read before: the sheet-wide drawing widens the element itself, so a check after it found
    // the sheet's width and left the live chart cut at 680 px (QA 0.1.5 night r1)
    const [width, height] = [el.clientWidth, el.clientHeight > 0 ? el.clientHeight : 360];
    const resized = width !== SHEET_WIDTH;
    if (resized)
      chart.resize({width: SHEET_WIDTH, height, animation: {duration: 0}});
    try {
      return pictured(chart);
    } finally {
      if (resized)
        chart.resize({width: width > 0 ? width : 'auto', height, animation: {duration: 0}});
    }
  }
  return pictureOf(el);
}

/** The width a figure is drawn at for the report (CSS px): the A4 sheet's text width (210 mm less the @page's 15 mm
 *  margins), so a chart's 12 px label prints at 9 pt, by the type scale's text; and never shown wider (its img's
 *  max-width), so a wide window does not blow its legend up either (QA 0.1.5 V1-5: 960 px drawn, scaled up). */
export const SHEET_WIDTH = Math.round((210 - 2 * 15) / 25.4 * 96);

function pictured(chart: echarts.ECharts): string {
  const option = chart.getOption();
  const legends = (option.legend ?? []) as {type?: string, itemHeight?: number}[];
  const grids = (option.grid ?? []) as {top?: unknown}[];
  const scrolled = legends.some((l) => l.type === 'scroll');
  if (scrolled)
    chart.setOption({legend: legends.map((l) => ({...l, type: 'plain'}))}, {replaceMerge: ['legend']});
  // (one row: the item's height and the legend's padding, 5 above and below, echarts' defaults)
  const extra = legends.length ? Math.max(0, legendHeight(chart) - (legends[0].itemHeight ?? 14) - 10) : 0;
  if (extra > 0)
    chart.setOption({grid: grids.map((g) => typeof g.top === 'number' ? {top: g.top + extra} : {})});
  try {
    return pngOf(chart);
  } finally {
    if (extra > 0)
      chart.setOption({grid: grids.map((g) => typeof g.top === 'number' ? {top: g.top} : {})});
    if (scrolled)
      chart.setOption({legend: legends}, {replaceMerge: ['legend']});
  }
}

/** A Datagrok viewer drawn by the platform's html2canvas; null: not drawn. */
async function pictureOf(el: HTMLElement): Promise<string | null> {
  try {
    await DG.Utils.loadJsCss(['/js/common/html2canvas.min.js']);
    const h2c = (window as any).html2canvas;
    return (await h2c(el, {backgroundColor: '#fff', scale: 2, logging: false})).toDataURL('image/png');
  } catch {
    return null;
  }
}

/** A table as HTML: its header row, then its rows, every cell as text. */
/** `text` without its sentences (or a sentence's part after a colon) on how to work the screen: click, drag, hover,
 *  switch or turn on, toggle, scroll. A report, a PDF or an export is read, not worked. */
function withoutUiSteps(text: string): string {
  const ui = /\b(double-click|right-click|click|drag|hover|switch (on|off)|turn (on|off)|toggle|scroll)\b/i;
  if (!ui.test(text))
    return text;
  return text.split(/(?<=[.!?])(?=\s)/).flatMap((s) => {
    if (!ui.test(s))
      return [s];
    const head = s.split(/:\s/)[0];
    return head !== s && !ui.test(head) ? [`${head}.`] : [];
  }).join('');
}

export const htmlTable =(head: string[], rows: unknown[][]) =>
  `<table><tr>${head.map((h) => `<th>${esc(h)}</th>`).join('')}` +
  `</tr>${rows.map((r) => `<tr>${r.map((c) => `<td>${esc(c)}</td>`).join('')}</tr>`).join('')}</table>`;

/** The report: `content` (the stage's results) as shown, its charts as images, after a title; then the study's
 *  details, its notes by day and its log. */
export async function reportHtml(o: {title: string, stage: string, meta: StudyMeta | null, content: HTMLElement,
  log?: LogEntry[], annex?: [string, HTMLElement][],
  /** the study's groups: details kept for another name (a group renamed, a plan's "Control") are not printed */
  groups?: string[],
  /** the atlas of the plan the report rests on: a hash, null when the plan records none; undefined: no plan */
  planAtlas?: string | null,
  /** the table's last measured day: day 0's date is not printed when the table runs past today's study day */
  lastDay?: number | null}): Promise<string> {
  const charts = [...o.content.querySelectorAll<HTMLElement>('[_echarts_instance_], .d4-viewer')]
    .filter((el) => el.offsetParent !== null && !el.parentElement?.closest('[_echarts_instance_], .d4-viewer'));
  const images = await Promise.all(charts.map(imageOf));
  charts.forEach((el, i) => el.dataset.pmxFigure = String(i));
  // a choice inside the text ("Randomize on a Monday"): printed as the words it shows (read before the copy, which
  // does not keep what was picked); the form's own inputs (.ui-input-root) still go below
  // (a u2 input with no caption of its own is such a choice too, Plan's weekday: its whole root is printed as the
  // words, or the paper's removal of input roots took them with it, "Randomize on a (day 0)", QA 0.1.5 night r1)
  const choices = [...o.content.querySelectorAll<HTMLSelectElement | HTMLInputElement>(
    'select, input[type="text"], input[type="number"], input:not([type])')].map((el) => {
    const root = el.closest<HTMLElement>('.u2-input-root');
    const holder = root && !root.querySelector('.u2-input-label')?.textContent?.trim() ? root : el;
    holder.dataset.pmxValue = el instanceof HTMLSelectElement ? el.selectedOptions[0]?.text ?? '' : el.value;
    return holder;
  });
  // text the screen sets smaller than its body (a note, a clarification, a chart's legend): the paper's caption size
  const small = smallText(o.content);
  small.forEach((el) => el.dataset.pmxSmall = '');
  const page = o.content.cloneNode(true) as HTMLElement;
  charts.forEach((el) => delete el.dataset.pmxFigure);
  choices.forEach((el) => delete el.dataset.pmxValue);
  small.forEach((el) => delete el.dataset.pmxSmall);
  for (const el of page.querySelectorAll<HTMLElement>('[data-pmx-value]'))
    el.replaceWith(Object.assign(document.createElement('b'), {textContent: el.dataset.pmxValue}));
  // the page says what it shows; its sentences on how to work the screen (a hint's, a chart's note) are not printed
  const walker = document.createTreeWalker(page, NodeFilter.SHOW_TEXT);
  for (let n = walker.nextNode(); n; n = walker.nextNode())
    n.textContent = withoutUiSteps(n.textContent ?? '');
  for (const el of page.querySelectorAll<HTMLElement>('[data-pmx-figure]')) {
    const src = images[Number(el.dataset.pmxFigure)];
    const img = document.createElement(src ? 'img' : 'p');
    if (src)
      Object.assign(img, {src, alt: 'figure'});
    else
      img.textContent = '(this figure could not be drawn)';
    Object.assign(img.style, {width: '100%', height: 'auto'});
    img.style.setProperty('max-width', `${SHEET_WIDTH}px`, 'important'); // (a page stylesheet's max-width won)
    // the screen's fixed heights around a chart (ui.ts sized) would let the image, scaled to the sheet's width, run
    // over what follows it (the growth chart over the calendar's heading)
    for (let p = el.parentElement; p && p !== page.parentElement; p = p.parentElement)
      p.style.height = '';
    el.replaceWith(img);
  }
  forPaper(page);

  const m = o.meta;
  const prov = await provenance().catch(() => undefined);
  const planSaid = o.planAtlas === undefined || o.planAtlas === prov?.atlas ? '' :
    `; its plan: atlas ${o.planAtlas === null ? 'not recorded' : o.planAtlas.slice(0, 12)}`;
  // a day 0 dated after the measurements it should precede is not this table's: said, and no day dated from it
  const mismatch = startMismatch(m?.start ?? null, o.lastDay);
  const day0 = mismatch ? null : dateOf(m?.start ?? null, 0);
  // the host strain in the header, a report's first question; none recorded: nothing (an internal check is not the
  // client's copy's header, QA 0.1.4 CRO-11: the checklists ask for it)
  const given = m?.animals?.strain?.trim() ?? '';
  const strain = given ? `${m?.animals?.species || 'mouse'}, ${given}` : '';
  const sub = [m?.id, o.stage, strain, mismatch ?? (day0 ? `Day 0: ${dateText(day0, true)}` : ''),
    prov ? `PMX Studio ${prov.app}, atlas ${prov.atlas.slice(0, 12)}${planSaid}` : '',
    `Exported ${isoToday()} by ${grok.shell.user?.login ?? ''}`].filter((x) => x);
  const groups = m ? ofGroups(m, o.groups) : [];
  const details = !m ? '' : '<h2>Study details</h2>' + [m.description ? `<p>${esc(m.description)}</p>` : '',
    htmlTable(['Owner', 'Run by', 'Tags', 'Blinded entry'], [[m.owner, m.runBy, m.tags.join(', '),
      m.blinded ? 'yes' : 'no']]),
    // the animals as the details give them (species, strain, sex, age, weight, source)
    animalsLine(m.animals).filled ? htmlTable(['Animals'], [[animalsLine(m.animals).filled]]) : '',
    groups.length ? htmlTable(['Group', 'Compound', 'Dose', 'Route', 'Schedule'], groups.map((g) =>
      [g.group, g.compound, g.dose === null ? '' : `${entered(g.dose)} ${g.unit}`, g.route, g.schedule])) :
      ''].join('');
  const notes = !m?.notes.length ? '' : '<h2>Notebook</h2>' + htmlTable(['Day', 'Kind', 'Animal', 'Note', 'Who'],
    [...m.notes].sort((a, b) => a.day - b.day).map((n) => {
      const d = day0 ? dateOf(m.start, n.day) : null;
      return [`${n.day}${d ? ` (${dateText(d)})` : ''}`, n.kind, n.animal, n.text, n.who];
    }));
  // what the stage keeps off screen (text and tables, no charts): under its title
  const annex = (o.annex ?? []).map(([h, el]) => `<h2>${esc(h)}</h2>${el.outerHTML}`).join('');
  // (in the reader's time, its zone said, as Monitor's log: the UTC of the file read an hour off, CRO-11)
  const local = (iso: string) => Number.isFinite(Date.parse(iso)) ? whenText(new Date(iso)) :
    iso.slice(0, 16).replace('T', ' ');
  const zone = Intl.DateTimeFormat().resolvedOptions().timeZone;
  const log = !o.log?.length ? '' : '<h2>Log</h2>' + htmlTable([`When (${zone})`, 'Who', 'What'],
    o.log.map((l) => [local(l.when), l.who, l.what]));
  // the app's own styles (what the screen hides stays hidden), then the paper's over them
  const styles = [...document.querySelectorAll('style, link[rel="stylesheet"]')].map((s) => s.outerHTML).join('\n');
  // signed by the app on every page, in place of the browser's URL and date (a page with margin boxes has none)
  const signature = [prov ? `PMX Studio ${prov.app}` : 'PMX Studio', o.title, isoToday()].filter((x) => x).join(' · ');
  return `<!doctype html><html><head><meta charset="utf-8"><title>${esc(o.title)}</title>${styles}
<style>${paperCss(signature)}
</style></head><body class="pmx-paper">
<h1>${esc(o.title)}</h1><div class="pmx-report-sub">${sub.map(esc).join(' · ')}</div>
${page.outerHTML}${annex}${details}${notes}${log}
</body></html>`;
}

/** Text as a CSS string, safe inside a style element. */
const cssString = (s: string) => `"${s.replace(/[\\"]/g, '\\$&').replace(/[<>\n]/g, ' ')}"`;

/** The report's type scale, on paper: one size for titles, one for the text, one for captions and table notes. */
const PAPER_TYPE = {title: '12pt', body: '9.5pt', caption: '8pt'};

/** The report as a printed document, not a copy of the screen: A4 with the app's signature and the page number in
 *  the margins, the type scale everywhere, the panels one under the other, the figures as a table, no card nor tinted
 *  box, and tables across the page, each row's name on the left and its values centred. (The top margin's boxes,
 *  empty, keep Chrome's own header off the page, its date and title; ours at the bottom replace its URL and page.) */
const paperCss = (signature: string) => `
@page{size:A4;margin:16mm 15mm 18mm;@top-left{content:""}@top-center{content:""}@top-right{content:""}
  @bottom-left{content:${cssString(signature)};font:${PAPER_TYPE.caption} Roboto,system-ui,sans-serif;color:#666}
  @bottom-right{content:"Page " counter(page) " of " counter(pages);
    font:${PAPER_TYPE.caption} Roboto,system-ui,sans-serif;color:#666}}
html,body{height:auto;overflow:visible;background:#fff;width:auto!important;min-width:0!important}
body.pmx-paper{margin:0;color:#1f2a37}
.pmx-paper *{font-family:Roboto,system-ui,sans-serif!important;font-size:${PAPER_TYPE.body}!important;
  line-height:1.4!important;max-width:100%!important;min-width:0!important;box-sizing:border-box}
.pmx-paper h1{font-size:${PAPER_TYPE.title}!important;font-weight:600;margin:0 0 2pt}
.pmx-paper h2,.pmx-paper h3,.pmx-paper .u2-section-title{font-size:${PAPER_TYPE.title}!important;font-weight:600;
  color:#1f2a37!important}
.pmx-paper h2,.pmx-paper .pmx-panel .pmx-block-header{margin:18pt 0 6pt!important;padding:0 0 3pt!important;
  border-bottom:0.75pt solid #1f2a37}
.pmx-paper .pmx-report-sub,.pmx-paper [data-pmx-small],.pmx-paper [data-pmx-small] *,.pmx-paper .pmx-r-caption,
.pmx-paper .pmx-note,.pmx-paper .pmx-note *,.pmx-paper .pmx-result-sub{font-size:${PAPER_TYPE.caption}!important;
  color:#555!important}
.pmx-paper .pmx-report-sub{margin-bottom:10pt}
.pmx-paper .pmx-grid,.pmx-paper .pmx-tabbed{display:block!important}
.pmx-paper .pmx-panel{margin:0 0 6pt;break-inside:avoid}
.pmx-paper .u2-card,.pmx-paper .pmx-info-note{border:0!important;box-shadow:none!important;background:none!important;
  padding:0!important;outline:0!important}
.pmx-paper img{display:block;break-inside:avoid;margin:4pt 0}
.pmx-paper table{width:100%!important;table-layout:auto!important;border-collapse:collapse;margin:4pt 0 6pt}
.pmx-paper tr{break-inside:avoid}
.pmx-paper th,.pmx-paper td{height:auto!important;padding:2.5pt 5pt!important;border:0;
  border-bottom:0.5pt solid #d5d9de;
  text-align:center!important;vertical-align:top!important;white-space:normal!important;overflow:visible!important;
  overflow-wrap:break-word;hyphens:manual;background:none!important}
.pmx-paper th{font-weight:600!important;border-bottom:0.75pt solid #1f2a37;position:static!important}
.pmx-paper th:first-child,.pmx-paper td:first-child{text-align:left!important}
.pmx-paper td>.u2-div{display:inline-flex!important;text-align:inherit}
.pmx-paper .pmx-r-flag{font-size:${PAPER_TYPE.caption}!important;vertical-align:super;line-height:0!important;
  margin-left:1pt}
`;

/** The elements of `root` with text of their own set smaller than `root`'s (a note, a chart's caption). */
function smallText(root: HTMLElement): HTMLElement[] {
  const base = parseFloat(getComputedStyle(root).fontSize);
  if (!root.isConnected || !(base > 0))
    return [];
  return [...root.querySelectorAll<HTMLElement>('*')].filter((el) => [...el.childNodes]
    .some((n) => n.nodeType === Node.TEXT_NODE && n.textContent!.trim()) &&
    parseFloat(getComputedStyle(el).fontSize) < base - 0.5);
}

/** The screen made a document (dev QA 0.1.3, user 1): what is for working left out (buttons, switches, inputs, the
 *  change badges, the (i) and the panels folded on screen), links as their words, the figures' cards as a table of
 *  figure and value, and a group over the welfare limits marked † with the limits in a note under its table. */
export function forPaper(page: HTMLElement): void {
  page.querySelectorAll('button, input, select, textarea, [hidden], [role="switch"], .pmx-noprint, .ui-input-root, ' +
    '.u2-input-root, .u2-stat-delta, .pmx-hint-link, .pmx-panel.is-folded, .pmx-info, .pmx-chevron, ' +
    '.pmx-panel-summary, .u2-section-chevron, .u2-section-actions, .pmx-lab-mark, .grok-icon, i.fa, i[class*="fa-"]')
    .forEach((e) => e.remove());
  for (const a of page.querySelectorAll<HTMLElement>('a, .d4-link-action, .u2-link'))
    a.replaceWith(...a.childNodes);
  page.querySelectorAll('[role="button"], [tabindex]').forEach((e) => {
    e.removeAttribute('role');
    e.removeAttribute('tabindex');
  });
  // the figures: one table per row of cards, each card a line (its label, its value and what it says under it)
  const cards = [...page.querySelectorAll<HTMLElement>('.u2-stat-card')];
  for (const grid of new Set(cards.map((c) => c.parentElement!))) {
    const mine = cards.filter((c) => c.parentElement === grid);
    const table = document.createElement('table');
    table.className = 'pmx-r-figures';
    for (const c of mine) {
      const row = table.insertRow();
      row.insertCell().textContent = c.querySelector('.u2-stat-label')?.textContent ?? '';
      const value = row.insertCell();
      value.textContent = c.querySelector('.u2-stat-value')?.textContent ?? '';
      for (const s of [...c.querySelectorAll('.pmx-stat-sub')].filter((x) => x.textContent)) {
        value.append(Object.assign(document.createElement('div'), {className: 'pmx-r-caption',
          textContent: s.textContent}));
      }
    }
    mine[0].before(table);
    mine.forEach((c) => c.remove());
    if ([...grid.children].every((c) => c === table))
      grid.replaceWith(table);
  }
  // over the welfare limits: † after the result, the groups and their limits in a note under the table
  const marks = [...page.querySelectorAll<HTMLElement>('.pmx-nci-mark')];
  for (const table of new Set(marks.map((m) => m.closest('table') ?? m.parentElement!))) {
    const mine = marks.filter((m) => (m.closest('table') ?? m.parentElement) === table);
    for (const m of mine)
      m.replaceWith(Object.assign(document.createElement('span'), {className: 'pmx-r-flag', textContent: '†'}));
    table.after(Object.assign(document.createElement('p'), {className: 'pmx-r-caption', textContent: '† Over the ' +
      `welfare limits: ${mine.map((m) => `${m.dataset.group}, ${m.dataset.criteria}`).join('; ')}.`}));
  }
}
