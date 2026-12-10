import * as grok from 'datagrok-api/grok';
import {after, category, expect, expectArray, waitUntil} from '@datagrok-libraries/test/src/test';
import {byName, user} from '@datagrok-libraries/u2/testing';
import {MODES} from '../model';
import {DataGridViewer} from '../viewer/data-grid-viewer';
import {LINES, addCards, cardElements, click, gridOf, openMenu, openSpgi, pick, pressEscape, rendered, select,
  shownMenus, taskEnd, test} from './viewer-utils';

const order = (viewer: DataGridViewer) => [...viewer.cards!.cards.peek()];
const strip = (viewer: DataGridViewer) => viewer.root.querySelector<HTMLElement>('.datagrid-order')!;
// six cards on one row, so a drag moves sideways only, onto the halves of the cards
const ONE_ROW = {labelColumnWidth: 100, cardWidth: 120};

// the gesture itself (threshold, slots, caption, line, auto scroll, Escape) is u2's VirtualGrid `reorder`, tested there
category('Viewer: drag', () => {
  after(async () => grok.shell.closeAll());

  test('a drop puts the cards before the slot in their order, the rest keeping theirs: a custom order, as a move ' +
    'makes; Reset order restores', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1, 2, 3, 4, 5]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 6);
    const state = viewer.cards!;
    state.drop([4], 1);
    expectArray(order(viewer), [0, 4, 1, 2, 3, 5]);
    expect(state.order.peek().kind, 'custom');
    expect(strip(viewer).textContent, 'Custom order');
    // non-adjacent cards to the end, in their order; then to the start
    state.drop([0, 3, 5], 6);
    expectArray(order(viewer), [4, 1, 3, 0, 2, 5]);
    state.drop([3, 5], 0);
    expectArray(order(viewer), [0, 5, 4, 1, 3, 2]);
    user.click(byName(strip(viewer), 'Reset order'));
    expectArray(order(viewer), [0, 1, 2, 3, 4, 5]);
    tv.close();
  });

  test('an order starting or ending moves no card on the page, at the top or scrolled down: the status line above ' +
    'the cards is always there', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, Array.from({length: 60}, (_, i) => i));
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 60);
    const grid = gridOf(viewer);
    const status = viewer.root.querySelector<HTMLElement>('.datagrid-status')!;
    const cellTop = (i: number) => Math.round(grid.cellAt(i)!.getBoundingClientRect().top);
    for (const scrollTop of [0, 600]) {
      grid.root.scrollTop = scrollTop;
      const row = scrollTop === 0 ? 0 : 3 * grid.columns.peek();
      await waitUntil(() => grid.cellAt(row) !== null, `row ${row}'s card is not drawn`, 3000);
      const before = cellTop(row);
      expect(strip(viewer).hidden, true);
      viewer.cards!.drop([0], 3);
      expect(strip(viewer).hidden, false);
      expect(cellTop(row), before, `scrolled ${scrollTop}: the order starting moved the cards`);
      expect(grid.root.scrollTop, scrollTop);
      viewer.cards!.sortByLine(viewer.settings!.lines[1]);
      expect(cellTop(row), before, `scrolled ${scrollTop}: a sort moved the cards`);
      viewer.cards!.resetOrder();
      expect(cellTop(row), before, `scrolled ${scrollTop}: the order ending moved the cards`);
      expect(status.textContent, '60 cards');
    }
    tv.close();
  });

  test('dragged onto another card, a card lands beside it; a picked one takes every picked card along, in card ' +
    'order, and the picks stay; the drag opens no menu and picks nothing', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1, 2, 3, 4, 5]);
    const viewer = await addCards(tv, LINES, ONE_ROW);
    await rendered(viewer, 6);
    click(cardElements(viewer)[5]);
    const menu = await openMenu(viewer);
    user.drag(cardElements(viewer)[0], cardElements(viewer)[3]);
    expect(menu.isConnected && shownMenus().includes(menu), false, 'the menu stays open through a drag');
    expectArray(order(viewer), [1, 2, 3, 0, 4, 5]);
    expectArray([...viewer.cards!.marked.peek()], [5]);
    // the grid swallows a click in the task of a drag's release, as the browser makes one there
    await taskEnd();
    click(cardElements(viewer)[1], {metaKey: true});
    expectArray(viewer.cards!.markedRows(), [2, 5]);
    user.drag(cardElements(viewer)[5], cardElements(viewer)[0]);
    expectArray(order(viewer), [2, 5, 1, 3, 0, 4]);
    expectArray(viewer.cards!.markedRows(), [2, 5]);
    expect(strip(viewer).textContent, 'Custom order');
    tv.close();
  });

  test('Select: a selected card takes the selected cards along, the grid\'s order left for a custom one; the ' +
    'selection stays', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.filter.init((i) => i < 6);
    select(df, [2, 5]);
    const viewer = await addCards(tv, LINES, {mode: MODES.select, ...ONE_ROW});
    await rendered(viewer, 6);
    user.drag(cardElements(viewer)[5], cardElements(viewer)[0]);
    expectArray(order(viewer), [2, 5, 0, 1, 3, 4]);
    expect(strip(viewer).textContent, 'Custom order');
    expectArray(Array.from(df.selection.getSelectedIndexes()), [2, 5]);
    // a card not selected goes alone
    user.drag(cardElements(viewer)[2], cardElements(viewer)[5]);
    expectArray(order(viewer), [2, 5, 1, 3, 4, 0]);
    tv.close();
  });

  test('a move and a drop while a picked card is filtered out leave its place: back, it is where it was', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    select(df, [0, 1, 2, 3, 4, 5, 6, 7]);
    const viewer = await addCards(tv, LINES, ONE_ROW);
    await rendered(viewer, 8);
    click(cardElements(viewer)[1]);
    click(cardElements(viewer)[3], {metaKey: true});
    click(cardElements(viewer)[5], {metaKey: true});
    df.filter.set(3, false);
    await rendered(viewer, 7);
    pick(await openMenu(viewer), 'Move to top');
    expectArray(order(viewer), [1, 5, 0, 2, 4, 6, 7]);
    // the last card dropped first (the gesture's slots are the drag tests above)
    viewer.cards!.drop([6], 0);
    expectArray(order(viewer), [7, 1, 5, 0, 2, 4, 6]);
    df.filter.set(3, true);
    await rendered(viewer, 8);
    expectArray(order(viewer), [7, 1, 5, 3, 0, 2, 4, 6]);
    expect(order(viewer).indexOf(3), 3, 'the card that was 4th is 4th again');
    expectArray(viewer.cards!.markedRows(), [1, 5, 3]);
    tv.close();
  });

  test('an Escape pressed just after a drop, to be sure, goes no further: the selection, Cherry pick\'s cards, ' +
    'stays', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1, 2, 3, 4, 5]);
    const viewer = await addCards(tv, LINES, ONE_ROW);
    await rendered(viewer, 6);
    user.drag(cardElements(viewer)[0], cardElements(viewer)[3]);
    expectArray(order(viewer), [1, 2, 3, 0, 4, 5]);
    pressEscape();
    await taskEnd();
    expect(tv.dataFrame.selection.trueCount, 6);
    expectArray(order(viewer), [1, 2, 3, 0, 4, 5]);
    tv.close();
  });
});
