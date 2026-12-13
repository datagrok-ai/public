/* The Models view's catalog: its reloads (the models pane publishes aria-busy and data-forge-catalog-load,
   ARCHITECTURE.md "Automation surface"), the cards or lines it shows and marks, its counter, its remembered mode and
   sort, what the table mode's grid draws, the top menu's groups, and the Share dialog's second account. The cards and
   lines themselves are the `catalog card` and `catalog line` kinds (elements.ts). */
import type {Page} from '@playwright/test';
import {Given, Then, When} from '@datagrok-libraries/bdd';
import {atFeatureEnd, type ElementRef, expect, gestures, locate, menuNames, openTopMenu, pollMs, viewers}
  from '@datagrok-libraries/bdd/runtime';
import {listOf, revokeSharingGrant, sharingAccount} from './grok-s.js';

declare const DG: any;
declare const grok: any;

interface CatalogLoad {load: number; busy: string | null; isShown: boolean}

/** The models pane of every open Models view, in the order of the shell's views: the load it shows, aria-busy, whether
 * it is shown. A hidden view's root is detached from the page, so the panes are read through the views. */
function catalogLoads(page: Page): Promise<CatalogLoad[]> {
  return page.evaluate(() => Array.from(grok.shell.views as any[])
    .map((v) => v.root?.querySelector('.forge-catalog') as Element | null)
    .filter((e): e is Element => e !== null && e !== undefined)
    .map((e) => ({load: Number(e.getAttribute('data-forge-catalog-load')), busy: e.getAttribute('aria-busy'),
      isShown: e.getClientRects().length > 0})));
}

const rememberedLoads = new WeakMap<Page, CatalogLoad[]>();

export const rememberCatalogLoads = When('user remembers the catalog loads', async (page: Page) => {
  let loads: CatalogLoad[] = [];
  await expect.poll(async () => {
    loads = await catalogLoads(page);
    return loads.length > 0 && loads.every((l) => l.busy !== 'true');
  }, {message: 'a catalog on the page, none of them reloading'}).toBe(true);
  rememberedLoads.set(page, loads);
}, {tier: 'api', description: 'once no catalog is reloading (aria-busy not true), the load every catalog of the page shows'});

async function expectReloaded(page: Page, isShownOnly: boolean): Promise<void> {
  const before = rememberedLoads.get(page);
  if (before === undefined)
    throw new Error('the catalog loads were not remembered');
  await expect.poll(async () => {
    const now = await catalogLoads(page);
    if (now.length !== before.length)
      return `${now.length} catalogs, ${before.length} remembered`;
    if (isShownOnly && !now.some((l) => l.isShown))
      return 'no catalog is shown';
    const late = now.map((l, i) => ({l, i})).filter(({l, i}) => (!isShownOnly || l.isShown) &&
      (l.load <= before[i].load || l.busy === 'true'));
    return late.length === 0 ? 'reloaded' :
      late.map(({l, i}) => `catalog ${i + 1}: load ${l.load} (remembered ${before[i].load}), busy ${l.busy}`).join('; ');
  }, {message: 'the catalogs\' loads against the remembered ones'}).toBe('reloaded');
}

export const everyCatalogReloaded = Then('every catalog should have reloaded', (page: Page) => expectReloaded(page, false),
  {description: 'the models pane of every open Models view (a hidden one too) shows a later load than remembered and is ' +
  'not reloading: the reload a change of the models starts in each open catalog has ended'});

export const shownCatalogReloaded = Then('the shown catalog should have reloaded', (page: Page) => expectReloaded(page, true),
  {description: 'the shown models pane shows a later load than remembered and is not reloading (Refresh reloads one)'});

interface ShownItems {busy: string | null; mode: string | null; names: string[]; marked: string[]}

/** The names of the shown catalog's cards or lines in their order, and of the ones it marks (`d4-current`: the current
 * and the selected models). */
function shownItems(page: Page): Promise<ShownItems | null> {
  return page.evaluate(() => {
    const pane = Array.from(document.querySelectorAll('.forge-catalog')).find((e) => e.getClientRects().length > 0);
    const body = pane?.querySelector('.grok-gallery-grid');
    if (pane === undefined || body === null || body === undefined)
      return null;
    const items = Array.from(body.children).filter((e) => e.matches('.grok-gallery-grid-item-wrapper, label.d4-link-label'));
    const nameOf = (e: Element) => ((e.matches('label') ? e : e.querySelector('.grok-gallery-grid-item-title'))
      ?.textContent ?? '').trim();
    return {busy: pane.getAttribute('aria-busy'), mode: body.getAttribute('mode'), names: items.map(nameOf),
      marked: items.filter((e) => e.classList.contains('d4-current')).map(nameOf)};
  });
}

async function expectItems(page: Page, list: string, suffix: string, isMarked: boolean): Promise<void> {
  const expected = listOf(list).join(', ');
  await expect.poll(async () => {
    const shown = await shownItems(page);
    if (shown === null)
      return 'no catalog is shown';
    if (shown.busy === 'true')
      return 'the catalog is reloading';
    if (shown.mode === 'Grid')
      return 'the catalog is in the table mode';
    return (isMarked ? shown.marked : shown.names).filter((n) => n.endsWith(suffix)).join(', ');
  }, {message: `the ${isMarked ? 'marked' : 'shown'} models of the catalog ending in "${suffix}", in order`})
    .toBe(expected);
}

/* The stand holds other models (other users' and other features'): a claim names the feature's own, by their suffix. */
export const catalogShowsExactly = Then('the catalog should show exactly {string} among the models ending in {string}',
  (page: Page, list: string, suffix: string) => expectItems(page, list, suffix, false),
  {description: 'the cards (or the list\'s lines) of the shown catalog whose names end in the suffix, in their order, ' +
  'are exactly the list (comma-separated; "" for none); read once the catalog is not reloading'});

export const catalogMarksExactly = Then('the catalog should mark exactly {string} among the models ending in {string}',
  (page: Page, list: string, suffix: string) => expectItems(page, list, suffix, true),
  {description: 'the cards (or lines) the shown catalog marks as current or selected (d4-current) whose names end in ' +
  'the suffix, in their order, are exactly the list'});

/* The counter reads "N" while every model is shown and "N / M" under a search or Applicable to; M is every model the
   catalog loaded, the stand's other models included, so it is compared with the catalog's own frame. */
export const counterShows = Then('the catalog counter should show {int} of the catalog\'s models', async (page: Page,
  n: number) => {
  await expect.poll(() => page.evaluate((shown) => {
    const pane = Array.from(document.querySelectorAll('.forge-catalog')).find((e) => e.getClientRects().length > 0);
    const view: any = Array.from(grok.shell.views as any[]).find((v) => v.root?.contains(pane));
    const total = view?.models?.rowCount;
    if (pane === undefined || typeof total !== 'number')
      return 'no catalog is shown';
    const text = (pane.querySelector('.grok-items-view-counts')?.textContent ?? '').trim();
    const expected = shown === total ? `${total}` : `${shown} / ${total}`;
    return text === expected ? 'as expected' : `"${text}", expected "${expected}"`;
  }, n), {message: 'the catalog counter'}).toBe('as expected');
}, {description: 'the counter of the shown catalog reads "N / M" (or "N" when N is every model), M being the rows of ' +
  'the catalog\'s frame'});

/** Deletes the account's setting [key] of the `grok.userSettings` storage [storage], read back gone, and writes the
 * value it had back at feature end, read back. */
async function resetSetting(page: Page, storage: string, key: string): Promise<void> {
  const before = await page.evaluate(([name, k]) => grok.userSettings.getValue(name, k) ?? null, [storage, key]);
  const write = (value: string | null) => page.evaluate(async ([name, k, v]) => {
    if (v === null)
      grok.userSettings.delete(name, k);
    else
      grok.userSettings.add(name, k, v);
    await grok.userSettings.flush();
    return grok.userSettings.getValue(name, k) ?? null;
  }, [storage, key, value] as [string, string, string | null]);
  expect(await write(null), `the "${key}" setting of "${storage}" after the reset`).toBeNull();
  atFeatureEnd(page, async () => {
    expect(await write(before), `the "${key}" setting of "${storage}" put back`).toBe(before);
  });
}

/* The view keeps its mode and sort in the account's settings (`gallery.ts` `store`), which outlive the page: the
   feature starts from the defaults and puts the account's own back at its end. */
export const catalogDefaults = Given('the Models view starts with cards sorted by Created, newest first',
  (page: Page) => resetSetting(page, 'Forge view', 'models'),
  {tier: 'api', description: 'deletes the account\'s "Forge view" setting of the catalog (its mode and sort), so a ' +
  'new Models view shows cards newest first; at feature end the setting it had is written back; both read back'});

/* Find best model keeps Search options' state, metric, strategy, limit and the Candidates the user changed in the
   account's settings (`find-settings.ts` `record`). */
export const findDefaults = Given('Find best model starts from its default search options', (page: Page) =>
  resetSetting(page, 'Forge Tune', 'Find best'),
{tier: 'api', description: 'deletes the account\'s "Find best" setting of "Forge Tune", so the Train view shows Find ' +
  'best model\'s defaults (Search options folded, Trials 100, the default Candidates); put back at feature end'});

/* LIB-PROMOTE: the library scrolls the current table view's grid only; a grid in a narrow pane (the model's Activity)
   draws, and so reports, only the columns in sight. */
export const scrollGridToColumn = When('user scrolls {widget} to the {string} column', async (page: Page,
  target: ElementRef, column: string) => {
  await viewers.onViewer(page, target, (el, c) => {
    const grid = DG.Widget.find(el);
    if (grid.dataFrame.col(c) === null)
      throw new Error(`the grid has no "${c}" column`);
    grid.scrollToCell(c, 0);
  }, column);
  await viewers.settle(page, target);
}, {tier: 'api', description: 'grid.scrollToCell on the first row of the column, then the grid settles'});

/* LIB-PROMOTE: the captions a grid draws over its columns, in order: what a reader sees as headers. Each is the text
   of the header cell the grid's hit test finds at its `header <column>` area; with showFriendlyName on the grid draws
   the name over the caption. */
export const gridShowsColumns = Then('{widget} should show the columns {string}', async (page: Page, target: ElementRef,
  list: string) => {
  await expect.poll(() => viewers.onViewer(page, target, (el) => {
    const grid = DG.Widget.find(el);
    if (grid.props.showFriendlyName === true)
      return 'showFriendlyName is on';
    const areas: Record<string, {x: number; y: number; width: number; height: number}> =
      grid.getWidgetStatus().hitAreas ?? {};
    const headers: string[] = [];
    for (let i = 0; i < grid.columns.length; i++) {
      const column = grid.columns.byIndex(i);
      if (!column.visible || !column.column)
        continue;
      const area = areas[`header ${column.name}`];
      const cell = area === undefined ? null : grid.hitTest(area.x + area.width / 2, area.y + area.height / 2);
      headers.push(cell?.isColHeader ? String(cell.customText) : '(no header drawn)');
    }
    return headers.join(', ');
  }, undefined), {message: `the column captions ${target.phrase} draws`}).toBe(list);
}, {description: 'the visible columns of the grid in order (no row header), each by the text of the header cell the ' +
  'grid finds at its header\'s area; showFriendlyName off'});

/* LIB-PROMOTE: "should be current" names the view in front; a command that may open a view again is claimed by the
   count of the open views of that name. */
export const openViewsNamed = Then('there should be {int} open view(s) named {string}', async (page: Page, n: number,
  name: string) => {
  await expect.poll(() => page.evaluate((v) => Array.from(grok.shell.views as any[]).filter((x) => x.name === v).length,
    name), {message: `the open views named "${name}"`}).toBe(n);
}, {description: 'grok.shell.views with that name, hidden ones included'});

/* LIB-PROMOTE: the library's top-menu claim finds the items it names; "only these" needs the group's items read. */
export const topMenuGroupExactly = Then('the {string} top menu group should list exactly {string}', async (page: Page,
  group: string, list: string) => {
  await openTopMenu(page, group, false);
  const {names} = menuNames(group);
  // A vertical group holds its items in a fixed wrapper; a group of the bar holds them directly.
  const parent = `[name="${names[names.length - 1]}"]`;
  const items = '.d4-menu-item-container > .d4-menu-item > .d4-menu-item-label';
  const labels = page.locator(`${parent} > .d4-menu-item-container-fixed > ${items}, ${parent} > ${items}`)
    .filter({visible: true});
  try {
    await expect.poll(async () => (await labels.allTextContents()).map((s) => s.trim()).filter((s) => s !== '').join(', '),
      {message: `the items of the ${group} menu`}).toBe(list);
  }
  finally {
    const size = page.viewportSize() ?? {width: 1280, height: 800};
    await page.mouse.move(size.width / 2, size.height / 2);
    await expect(page.locator('[role="menubar"] .d4-vert-menu').filter({visible: true}), 'the top menu closed').toHaveCount(0);
  }
}, {tier: 'ui', description: 'the group opened by the pointer: its visible items, in order, are exactly the list; the menu ' +
  'closes after'});

/* LIB-PROMOTE: the library claims one item of the open menu at a time; a model's menu is claimed whole. */
export const openMenuExactly = Then('the open menu should list exactly {string}', async (page: Page, list: string) => {
  const labels = page.locator('.d4-menu-popup').filter({visible: true}).last()
    .locator(':scope > .d4-menu-item > .d4-menu-item-label');
  await expect.poll(async () => (await labels.allTextContents()).map((s) => s.trim()).filter((s) => s !== '').join(', '),
    {message: 'the items of the open menu'}).toBe(listOf(list).join(', '));
}, {description: 'the top-level items of the last open popup menu, in order, are exactly the list (comma-separated)'});

/* LIB-PROMOTE: the library's sharing steps find the second account by its login with the punctuation stripped
   ("forgetester"); the platform shows the account by its friendly name ("Forge Tester"). The model shown in the
   context panel is the one shared: its grant is taken back first at feature end, should the scenario fail before it
   removes the grant itself; a deleted model's entity keeps its grants but no longer reaches the page, so after the
   delete a grant left fails the cleanup instead. */
export const pickSharingUserByName = When('user picks the sharing user by name in {element}', async (page: Page,
  target: ElementRef) => {
  const model = await page.evaluate(() => {
    const o: any = grok.shell.o;
    return o instanceof DG.DomainRow && o.typeName === 'forge.model' ? {id: String(o.id), name: String(o.values.name)} :
      null;
  });
  if (model === null)
    throw new Error('the context panel shows no Forge model to share');
  atFeatureEnd(page, () => revokeSharingGrant(page, model.id, model.name), true);
  const {login, name} = await sharingAccount();
  const editor = await gestures.editorOf(page, target);
  await editor.click();
  // The typeahead searches by the start of a word: the login's first word finds the account.
  await editor.pressSequentially(login.split(/[^a-z0-9]/i)[0]);
  const row = page.locator('.d4-user-selector-drop-down tr, .d4-tags-selector-drop-down tr').filter({hasText: name}).first();
  await expect(row, `the "${name}" row of the user typeahead`).toBeVisible({timeout: pollMs(15000)});
  await row.click();
  await expect((await locate(page, target)).first(), `${target.phrase} after the pick`).toContainText(name);
}, {tier: 'ui', description: 'types the first word of DATAGROK_SHARING_LOGIN, takes the typeahead row that shows the ' +
  'account\'s name and sees its chip'});

export const removeSharingUserByName = When('user removes the sharing user by name from {element}', async (page: Page,
  target: ElementRef) => {
  const {name} = await sharingAccount();
  const row = (await locate(page, target)).locator('[name^="div-permissions-row-"]').filter({hasText: name}).first();
  await expect(row, `the grant row of "${name}"`).toBeVisible({timeout: pollMs(15000)});
  await row.hover();
  await row.locator('[name="button-Remove"]').click();
  await expect(row, `the grant row of "${name}" after Remove`).toBeHidden();
}, {tier: 'ui', description: 'hovers the grant row of DATAGROK_SHARING_LOGIN\'s shown name and clicks its Remove button'});

export const namesSharingUser = Then('{element} should name the sharing user', async (page: Page, target: ElementRef) => {
  const {name} = await sharingAccount();
  await expect((await locate(page, target)).first(), `${target.phrase} and "${name}"`).toContainText(name);
}, {description: 'the element\'s text holds the shown name of DATAGROK_SHARING_LOGIN (its friendly name)'});
