import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {after, category, expect, expectArray, waitUntil} from '@datagrok-libraries/test/src/test';
import {byName, user} from '@datagrok-libraries/u2/testing';
import {MODES} from '../model';
import {LINES, addCards, cardElements, click, itemLabel, menuItems, openMenu, openSpgi, pick, pressEscape, rendered,
  select, shownMenus, taskEnd, test} from './viewer-utils';

/** `extracted` holds every column of `source`, of the same type and tags, its rows `rows` of `source` in that order. */
function sameRows(extracted: DG.DataFrame, source: DG.DataFrame, rows: number[]): void {
  expectArray(extracted.columns.names(), source.columns.names());
  expect(extracted.rowCount, rows.length);
  for (const column of source.columns.toList()) {
    const copy = extracted.col(column.name)!;
    expect(copy.type, column.type, column.name);
    const tags = (c: DG.Column) => JSON.stringify([...c.tags.entries()].sort());
    expect(tags(copy), tags(column), `the tags of ${column.name}`);
    expectArray(rows.map((_, i) => copy.getString(i)), rows.map((row) => column.getString(row)));
  }
}

/** The menu's top items: their label, " [off]" after one that is off. */
function itemsOf(menu: HTMLElement): string[] {
  return menuItems(menu).map((item) =>
    `${itemLabel(item)}${item.getAttribute('aria-disabled') === 'true' ? ' [off]' : ''}`);
}

/** Why the top item `label` is off: what the platform's tooltip shows while the pointer is over it. */
async function reasonOf(menu: HTMLElement, label: string): Promise<string> {
  const item = menuItems(menu).find((el) => itemLabel(el) === label)!;
  const tooltip = () => [...document.querySelectorAll<HTMLElement>('.d4-tooltip')]
    .find((tip) => tip.checkVisibility() && tip.textContent!.trim() !== '');
  item.dispatchEvent(new MouseEvent('mouseenter'));
  try {
    await waitUntil(() => tooltip() !== undefined, `no tooltip for "${label}"`, 3000);
    return tooltip()!.textContent!.trim();
  } finally {
    item.dispatchEvent(new MouseEvent('mouseleave'));
  }
}

function closeMenu(): void {
  pressEscape();
  expect(shownMenus().length, 0, 'Escape left the menu open');
}

category('Menu', () => {
  after(async () => grok.shell.closeAll());

  test('Cherry pick: the cards\' items first, with their counts and why the off ones are off, then the ' +
    'platform\'s viewer items', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1, 2]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 3);
    let menu = await openMenu(viewer);
    let items = itemsOf(menu);
    expectArray(items.slice(0, 11), [
      'Move to top [off]', 'Move to bottom [off]', 'Move up [off]', 'Move down [off]', 'Deselect picked rows [off]',
      'Order by...', 'Reset order [off]',
      'Export all to PowerPoint (3)', 'Export picked to PowerPoint [off]',
      'Extract all to new table (3)', 'Extract picked to new table [off]',
    ]);
    for (const platform of ['Pick Up / Apply', 'General', 'Properties...'])
      expect(items.slice(11).includes(platform), true, `the platform's "${platform}" after the cards' items`);
    expect(await reasonOf(menu, 'Move up'), 'Click a card to pick it first');
    expect(await reasonOf(menu, 'Reset order'), 'The cards are in their usual order');
    closeMenu();
    click(cardElements(viewer)[0]);
    click(cardElements(viewer)[2], {metaKey: true});
    menu = await openMenu(viewer);
    items = itemsOf(menu);
    expectArray(items.slice(0, 5), ['Move to top', 'Move to bottom', 'Move up', 'Move down',
      'Deselect picked rows (2)']);
    expectArray(items.slice(7, 11), ['Export all to PowerPoint (3)', 'Export picked to PowerPoint (2)',
      'Extract all to new table (3)', 'Extract picked to new table (2)']);
    closeMenu();
    tv.close();
  });

  test('Escape closes the menu and goes no further: the selection, Cherry pick\'s cards, stays', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1, 2]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 3);
    await openMenu(viewer);
    closeMenu();
    await taskEnd();
    expect(tv.dataFrame.selection.trueCount, 3);
    expect(viewer.cards!.cards.peek().length, 3);
    // what the menu's Escape must not reach: the platform's, with no menu open
    pressEscape();
    await waitUntil(() => tv.dataFrame.selection.trueCount === 0,
      'the platform\'s Escape cleared nothing: the test proves nothing', 3000);
    tv.close();
  });

  test('Select: "selected" items and no deselecting; the menu opens at the cursor and does not pick', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.filter.init((i) => i < 4);
    select(df, [1]);
    const viewer = await addCards(tv, LINES, {mode: MODES.select});
    await rendered(viewer, 4);
    const card = cardElements(viewer)[2].getBoundingClientRect();
    const menu = await openMenu(viewer, card.left + 20, card.top + 20);
    const items = itemsOf(menu);
    expect(items.some((item) => item.startsWith('Deselect')), false);
    expect(items.includes('Export selected to PowerPoint (1)'), true, items.join(', '));
    expect(items.includes('Extract selected to new table (1)'), true);
    // its corner at the cursor, unless the window's edge pushes it back over the cursor
    const box = menu.getBoundingClientRect();
    const at = {x: card.left + 20, y: card.top + 20};
    const placed = (start: number, end: number, cursor: number) =>
      Math.abs(start - cursor) <= 1 || (start < cursor && end > cursor);
    expect(placed(box.left, box.right, at.x) && placed(box.top, box.bottom, at.y), true,
      `opened at ${box.left}, ${box.top}; the cursor at ${at.x}, ${at.y}`);
    expectArray(Array.from(df.selection.getSelectedIndexes()), [1]);
    closeMenu();
    tv.close();
  });

  test('Move to top, bottom, up and down; Move up again moves further; Reset order restores the order', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1, 2, 3, 4]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 5);
    const order = () => viewer.cards!.cards.peek();
    click(cardElements(viewer)[3]);
    pick(await openMenu(viewer), 'Move up');
    expectArray(order(), [0, 1, 3, 2, 4]);
    pick(await openMenu(viewer), 'Move up');
    expectArray(order(), [0, 3, 1, 2, 4]);
    pick(await openMenu(viewer), 'Move to bottom');
    expectArray(order(), [0, 1, 2, 4, 3]);
    pick(await openMenu(viewer), 'Move to top');
    expectArray(order(), [3, 0, 1, 2, 4]);
    pick(await openMenu(viewer), 'Move down');
    expectArray(order(), [0, 3, 1, 2, 4]);
    expect(viewer.root.querySelector('.datagrid-order')!.textContent, 'Custom order');
    pick(await openMenu(viewer), 'Reset order');
    expectArray(order(), [0, 1, 2, 3, 4]);
    expect(viewer.cards!.marked.peek().has(3), true, 'the pick stays through the moves');
    tv.close();
  });

  test('the order strip\'s ✕ resets the order', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1, 2]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 3);
    click(cardElements(viewer)[2]);
    pick(await openMenu(viewer), 'Move to top');
    const strip = viewer.root.querySelector('.datagrid-order') as HTMLElement;
    expect(strip.hidden, false);
    user.click(byName(strip, 'Reset order'));
    expectArray(viewer.cards!.cards.peek(), [0, 1, 2]);
    expect(strip.hidden, true);
    tv.close();
  });

  test('Deselect picked rows deselects them in the viewer\'s own table', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    select(df, [0, 1, 2]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 3);
    click(cardElements(viewer)[0]);
    click(cardElements(viewer)[2], {metaKey: true});
    pick(await openMenu(viewer), 'Deselect picked rows (2)');
    expectArray(Array.from(df.selection.getSelectedIndexes()), [1]);
    await rendered(viewer, 1);
    expectArray([...viewer.cards!.marked.peek()], []);
    tv.close();
  });

  test('Extract picked to new table: every column of the table, the picked rows in card order, in a view of its ' +
    'own; types, tags and colour coding kept', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.col('TPSA')!.meta.colors.setLinear();
    df.col('Average Mass')!.meta.format = '0.0';
    select(df, [0, 1, 2, 3, 4, 5]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 6);
    click(cardElements(viewer)[4]);
    pick(await openMenu(viewer), 'Move to top');
    click(cardElements(viewer)[2], {metaKey: true});
    expectArray(viewer.cards!.markedRows(), [4, 1]);
    pick(await openMenu(viewer), 'Extract picked to new table (2)');
    await waitUntil(() => grok.shell.tv?.dataFrame !== df, 'no view of a new table', 3000);
    const extracted = grok.shell.tv.dataFrame;
    expect(extracted.name, `${df.name} (picked)`);
    sameRows(extracted, df, [4, 1]);
    expect(extracted.col('TPSA')!.meta.colors.getType(), DG.COLOR_CODING_TYPE.LINEAR);
    expect(extracted.col('Average Mass')!.meta.format, '0.0');
    tv.close();
  });

  test('Extract all to new table: every card in card order; off without cards, saying why', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    const viewer = await addCards(tv, LINES);
    const menu = await openMenu(viewer);
    expect(itemsOf(menu).includes('Extract all to new table [off]'), true, itemsOf(menu).join(', '));
    expect(await reasonOf(menu, 'Extract all to new table'), 'There are no cards');
    closeMenu();
    select(df, [2, 5, 7]);
    await rendered(viewer, 3);
    viewer.cards!.sortBy({label: 'TPSA', columns: ['TPSA'], ascending: false});
    const cards = [...viewer.cards!.cards.peek()];
    pick(await openMenu(viewer), 'Extract all to new table (3)');
    await waitUntil(() => grok.shell.tv?.dataFrame !== df, 'no view of a new table', 3000);
    expect(grok.shell.tv.dataFrame.name, `${df.name} (cards)`);
    sameRows(grok.shell.tv.dataFrame, df, cards);
    tv.close();
  });
});
