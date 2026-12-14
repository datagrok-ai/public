import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {test as libraryTest, waitUntil} from '@datagrok-libraries/test/src/test';
import {Control, VirtualGrid} from '@datagrok-libraries/u2';
import {byKind, user} from '@datagrok-libraries/u2/testing';
import {DataGridViewer} from '../viewer/data-grid-viewer';
import {_package} from '../package-test';

export const VIEWER_TYPE = 'Datagrid';

/** Card lines of SPGI's columns, one column each: an integer, floats, text. */
export const LINES = ['CAST Idea ID', 'Average Mass', 'TPSA', 'Series', 'Competition assay'];

/** The test library's `test`, failing too on an error logged while the test runs or on a u2 report of misuse (a
 * warning starting "u2"): what goes wrong out of the test's sight, in an event handler or an effect. */
export function test(name: string, body: () => Promise<void>): void {
  libraryTest(name, async () => {
    const logged: string[] = [];
    const [error, warn] = [console.error, console.warn];
    console.error = (...args: unknown[]) => {
      logged.push(args.map(String).join(' '));
      error(...args);
    };
    console.warn = (...args: unknown[]) => {
      const text = args.map(String).join(' ');
      if (text.startsWith('u2'))
        logged.push(text);
      warn(...args);
    };
    try {
      await body();
    } finally {
      [console.error, console.warn] = [error, warn];
    }
    if (logged.length > 0)
      throw new Error(`logged while the test ran: ${logged.join(' | ')}`);
  });
}

/** SPGI (3624 compounds, `Structure` a molecule column) in a table view of its own. */
export async function openSpgi(name = 'SPGI'): Promise<DG.TableView> {
  const df = await grok.dapi.files.readCsv('System:DemoFiles/chem/SPGI.csv');
  df.name = name;
  await df.meta.detectSemanticTypes();
  return grok.shell.addTableView(df);
}

/** The package's demo compounds (360 rows), as the file has them: no tags, no colour coding, no viewer. */
export async function openCompounds(): Promise<DG.TableView> {
  const df = await _package.files.readCsv('demo/compounds.csv');
  df.name = 'compounds';
  await df.meta.detectSemanticTypes();
  return grok.shell.addTableView(df);
}

/** A datagrid added to `tv`, once its cards are built; `lines` are its card lines, one column each. */
export async function addCards(tv: DG.TableView, lines?: string[], options: object = {}): Promise<DataGridViewer> {
  const added = tv.addViewer(VIEWER_TYPE, lines === undefined ? options :
    {columns: JSON.stringify(lines.map((column) => ({columns: [column]}))), ...options});
  return await viewerOf(added);
}

/** The datagrid behind a platform viewer handle, once the package has made it: the handle a view hands out first
 * stands in for it while the package loads. */
export async function viewerOf(handle: DG.Viewer): Promise<DataGridViewer> {
  const made = () => DG.toJs(handle.dart) as DataGridViewer;
  await waitUntil(() => made().cards != null, 'the datagrid was not made', 10000);
  return made();
}

/** The viewer's card grid. */
export function gridOf(viewer: DataGridViewer): VirtualGrid<number> {
  return Control.forElement(viewer.root.querySelector('.datagrid-cards')) as VirtualGrid<number>;
}

/** The rendered card elements, in card order. */
export function cardElements(viewer: DataGridViewer): HTMLElement[] {
  const grid = gridOf(viewer);
  return viewer.cards!.cards.peek().map((_, i) => grid.cellAt(i)?.querySelector('.datagrid-card') as HTMLElement)
    .filter((card) => card !== null && card !== undefined);
}

/** The header values the rendered cards show, in card order. */
export function shownIds(viewer: DataGridViewer): string[] {
  return cardElements(viewer).map((card) => card.querySelector('.datagrid-header')!.textContent!.trim());
}

export function select(df: DG.DataFrame, rows: number[]): void {
  df.selection.init((i) => rows.includes(i));
}

/** Waits until the viewer has `count` cards (any, by default) and the grid has drawn them: it lays out once it has
 * been measured. */
export async function rendered(viewer: DataGridViewer, count?: number): Promise<void> {
  await waitUntil(() => {
    const cards = viewer.cards!.cards.peek().length;
    return (count === undefined || cards === count) && (cards === 0 || gridOf(viewer).renderedCount > 0);
  }, `the datagrid did not render ${count ?? 'its'} cards`, 5000);
}

/** The message shown instead of the cards, '' when the cards show. */
export function messageOf(viewer: DataGridViewer): string {
  return (viewer.root.querySelector('.datagrid-message')?.textContent ?? '').trim();
}

/** The u2 controls of `kind` ('menu', 'dialog', 'tooltip') shown on the page. */
export function shown(kind: string): HTMLElement[] {
  try {
    return byKind(document, kind).filter((el) => el.checkVisibility());
  } catch {
    return [];
  }
}

/** The platform's popup menus shown on the page (a viewer's context menu is one). */
export function shownMenus(): HTMLElement[] {
  return [...document.querySelectorAll<HTMLElement>('.d4-menu-popup')].filter((menu) => menu.checkVisibility());
}

/** Right-clicks the viewer's cards at (x, y) and answers the menu that opens: the platform's viewer menu, the
 * cards' items first. The platform shows it a task later, where the last mouse press on the page was: the press
 * comes first, as a browser sends it. */
export async function openMenu(viewer: DataGridViewer, x = 400, y = 300): Promise<HTMLElement> {
  const before = shownMenus();
  const at = {bubbles: true, cancelable: true, button: 2, buttons: 2, clientX: x, clientY: y};
  const cards = viewer.root.querySelector('.datagrid')!;
  cards.dispatchEvent(new MouseEvent('mousedown', at));
  cards.dispatchEvent(new MouseEvent('contextmenu', at));
  await waitUntil(() => shownMenus().some((menu) => !before.includes(menu)), 'no menu opened', 3000);
  return shownMenus().at(-1)!;
}

/** Escape pressed with nothing focused: the platform's own Escape (on the window) clears the selection. */
export function pressEscape(): void {
  document.body.dispatchEvent(new KeyboardEvent('keydown', {key: 'Escape', keyCode: 27, bubbles: true}));
}

/** The menu's top items in the order they show (the platform orders its groups by CSS `order`). */
export function menuItems(menu: HTMLElement): HTMLElement[] {
  return [...menu.children].filter((el): el is HTMLElement => el.matches('.d4-menu-item') && el.checkVisibility())
    .sort((a, b) => a.getBoundingClientRect().top - b.getBoundingClientRect().top);
}

export function itemLabel(item: HTMLElement): string {
  return item.querySelector(':scope > .d4-menu-item-label')?.textContent?.trim() ?? '';
}

/** Clicks the menu's top item `label`, as a user picks it (`user.pick` would take a select the menu embeds). */
export function pick(menu: HTMLElement, label: string): void {
  const items = menuItems(menu);
  const item = items.find((el) => itemLabel(el) === label);
  if (item === undefined)
    throw new Error(`the menu has no "${label}"; it offers ${items.map(itemLabel).join(', ')}`);
  user.click(item);
}

/** Resolves once the current task is done, with what the viewer leaves to its end (auto scroll looks then): a check
 * that nothing happened is made after it. */
export function taskEnd(): Promise<void> {
  return new Promise((resolve) => setTimeout(resolve));
}

export function click(el: Element, keys: {shiftKey?: boolean, metaKey?: boolean, ctrlKey?: boolean} = {}): void {
  el.dispatchEvent(new MouseEvent('click', {bubbles: true, cancelable: true, ...keys}));
}

/** What `read` makes of the tooltip hovering `el` shows, once it shows; the pointer leaves `el` after. */
export async function tooltipOf<T>(el: Element, read: (tooltip: HTMLElement) => T | Promise<T>): Promise<T> {
  const tooltip = () => shown('tooltip').find((tip) => tip.childNodes.length > 0);
  el.dispatchEvent(new PointerEvent('pointerenter'));
  try {
    await waitUntil(() => tooltip() !== undefined, 'no tooltip showed', 3000);
    return await read(tooltip()!);
  } finally {
    el.dispatchEvent(new PointerEvent('pointerleave'));
  }
}
