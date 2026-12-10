import * as grok from 'datagrok-api/grok';
import {after, category, expect, expectArray, waitUntil} from '@datagrok-libraries/test/src/test';
import {Control, TextArea} from '@datagrok-libraries/u2';
import {byItem, byName, byPart, state, user} from '@datagrok-libraries/u2/testing';
import {DataGridViewer} from '../viewer/data-grid-viewer';
import {LINES, addCards, openMenu, openSpgi, pick, rendered, select, shown, test} from './viewer-utils';

/** Opens "Order by..." from the viewer's menu and answers the dialog. */
async function openOrderBy(viewer: DataGridViewer): Promise<HTMLElement> {
  pick(await openMenu(viewer, 300, 300), 'Order by...');
  await waitUntil(() => openDialogs().length === 1, 'no Order by dialog', 3000);
  return openDialogs()[0];
}

function openDialogs(): HTMLElement[] {
  return shown('dialog').filter((dialog) => state(dialog).label === 'Order by');
}

/** The values of `column` in card order. */
function valuesOf(viewer: DataGridViewer, column: string): unknown[] {
  return viewer.cards!.cards.peek().map((row) => viewer.dataFrame.get(column, row));
}

category('Order by', () => {
  after(async () => grok.shell.closeAll());

  test('the column list: the lines (the viewer\'s Columns) first, then every other column grouped by the column ' +
    'group tag', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.col('Chemist')!.setTag('group', 'People');
    select(df, [0, 1, 2]);
    const viewer = await addCards(tv, LINES, {columnGroupTag: 'group'});
    await rendered(viewer, 3);
    const dialog = await openOrderBy(viewer);
    const choice = byName(dialog, 'Column');
    const labels = state(choice).items!.list.map((item) => item.label);
    expectArray(labels.slice(0, LINES.length), LINES);
    expect(labels.filter((label) => label === 'TPSA').length, 1, 'a line\'s column is listed once');
    expect(labels.some((label) => label.startsWith('~')), false);
    // u2's items name no group: the headings are read off the list the browser shows
    const groups = [...choice.querySelectorAll('optgroup')].map((group) => group.label);
    expect(groups[0], 'Columns', 'the viewer\'s Columns: its lines');
    expect(choice.querySelector('optgroup')!.childElementCount, LINES.length, 'the lines\' group holds the lines');
    expectArray(groups, ['Columns', 'Other', 'People']);
    user.click(byName(dialog, 'CANCEL'));
    await waitUntil(() => openDialogs().length === 0, 'CANCEL did not close the dialog', 3000);
    viewer.setOptions({columnGroupTag: ''});
    await waitUntil(() => viewer.settings!.columnGroupTag === '', 'the group tag stayed', 3000);
    const ungrouped = await openOrderBy(viewer);
    expectArray([...byName(ungrouped, 'Column').querySelectorAll('optgroup')].map((group) => group.label),
      ['Columns', 'Other columns']);
    user.click(byName(ungrouped, 'CANCEL'));
    await waitUntil(() => openDialogs().length === 0, 'CANCEL did not close the dialog', 3000);
    tv.close();
  });

  test('by a line or any column, ascending or descending; the chip names it', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    select(df, [0, 1, 2, 3, 4, 5]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 6);
    let dialog = await openOrderBy(viewer);
    user.pick(byName(dialog, 'Column'), 'TPSA');
    user.click(byItem(dialog, 'Descending'));
    user.click(byName(dialog, 'ORDER'));
    await waitUntil(() => openDialogs().length === 0, 'ORDER did not close the dialog', 3000);
    const tpsa = valuesOf(viewer, 'TPSA') as number[];
    expectArray(tpsa, [...tpsa].sort((a, b) => b - a));
    expect(viewer.root.querySelector('.datagrid-order')!.textContent, 'Sorted by TPSA');
    dialog = await openOrderBy(viewer);
    user.pick(byName(dialog, 'Column'), 'Num Heavy Atoms');
    user.click(byName(dialog, 'ORDER'));
    await waitUntil(() => openDialogs().length === 0, 'ORDER did not close the dialog', 3000);
    const atoms = valuesOf(viewer, 'Num Heavy Atoms') as number[];
    expectArray(atoms, [...atoms].sort((a, b) => a - b));
    expect(viewer.root.querySelector('.datagrid-order')!.textContent, 'Sorted by Num Heavy Atoms');
    tv.close();
  });

  test('by IDs: any separator, any case, matched cards first in typed order, unknown IDs named', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    select(df, [0, 1, 2, 3, 4]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 5);
    const id = (row: number) => df.get('Id', row) as string;
    const dialog = await openOrderBy(viewer);
    user.click(byItem(dialog, 'By IDs'));
    expect(state(byName(dialog, 'Column')).visible, false);
    user.type(byName(dialog, 'IDs'), `${id(3).toLowerCase()},  NOPE-1;${id(1)}\n\tNOPE-2 ${id(3)}`);
    await waitUntil(() => dialog.textContent!.includes('Not found: NOPE-1, NOPE-2'), 'the unknown IDs are not named',
      3000);
    const list = dialog.querySelector<HTMLElement>('.datagrid-not-found')!;
    expect(list.scrollHeight <= list.clientHeight && list.scrollWidth <= list.clientWidth, true, 'the list is cut');
    // the text as drawn, its first line's left edge, against the IDs box's
    const text = document.createRange();
    text.selectNodeContents(list);
    const box = (Control.forElement(byName(dialog, 'IDs')) as TextArea).box;
    expect(Math.round(text.getClientRects()[0].left - box.getBoundingClientRect().left), 0,
      'the list\'s text starts where the IDs box does');
    expect(dialog.textContent!.includes('2 IDs not found'), true, 'the footer counts them');
    user.click(byName(dialog, 'ORDER'));
    await waitUntil(() => openDialogs().length === 0, 'ORDER did not close the dialog', 3000);
    expectArray(viewer.cards!.cards.peek(), [3, 1, 0, 2, 4]);
    expect(viewer.root.querySelector('.datagrid-order')!.textContent, 'Custom order');
    tv.close();
  });

  test('by IDs: none typed or none known keeps ORDER off, saying why', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 2);
    const dialog = await openOrderBy(viewer);
    const footerHeight = () => Math.round(byPart(dialog, 'footer').getBoundingClientRect().height);
    const buttonsOnly = footerHeight();
    user.click(byItem(dialog, 'By IDs'));
    const ok = byName(dialog, 'ORDER');
    expect(ok.getAttribute('aria-description'), 'Type the IDs to put first');
    expect(footerHeight(), buttonsOnly, 'the reason takes one line beside the buttons');
    user.type(byName(dialog, 'IDs'), '   ');
    expect(ok.getAttribute('aria-description'), 'Type the IDs to put first');
    user.type(byName(dialog, 'IDs'), 'NOPE');
    await waitUntil(() => ok.getAttribute('aria-description') === 'No card has these IDs', 'ORDER is on', 3000);
    user.press(dialog, 'Escape');
    await waitUntil(() => openDialogs().length === 0, 'Escape did not close the dialog', 3000);
    expectArray(viewer.cards!.cards.peek(), [0, 1]);
    tv.close();
  });

  test('"Order by..." chosen again brings the open dialog to the front: one per viewer', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 2);
    const first = await openOrderBy(viewer);
    user.click(byItem(first, 'By IDs'));
    user.type(byName(first, 'IDs'), 'kept');
    pick(await openMenu(viewer, 300, 300), 'Order by...');
    await waitUntil(() => document.activeElement !== null && first.contains(document.activeElement),
      'the focus is not in the open dialog', 3000);
    expect(openDialogs().length, 1, 'one Order by dialog');
    expect(openDialogs()[0], first, 'the open one, as it was');
    expect(state(byName(first, 'IDs')).value, 'kept');
    user.press(first, 'Escape');
    await waitUntil(() => openDialogs().length === 0, 'Escape did not close the dialog', 3000);
    tv.close();
  });

  test('the ✕ closes the dialog and changes nothing', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 2);
    const dialog = await openOrderBy(viewer);
    user.click(byName(dialog, 'Close'));
    await waitUntil(() => openDialogs().length === 0, '✕ did not close the dialog', 3000);
    expect(viewer.cards!.order.peek().kind, 'source');
    tv.close();
  });
});
