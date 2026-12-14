import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {after, category, expect, expectArray, waitUntil} from '@datagrok-libraries/test/src/test';
import {LINES, addCards, cardElements, click, gridOf, openSpgi, rendered, select, test} from './viewer-utils';

category('Viewer: reactions', () => {
  after(async () => grok.shell.closeAll());

  test('a value change, a renamed and a removed column update the cards in place, logging nothing', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    select(df, [0, 1]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 2);
    df.set('Series', 0, 'Renamed series');
    await waitUntil(() => cardElements(viewer)[0].textContent!.includes('Renamed series'),
      'a value change did not reach the card', 3000);
    viewer.cards!.sortByLine(viewer.settings!.lines[2]);
    const labels = () => [...viewer.root.querySelector('.datagrid-labels')!.querySelectorAll('.datagrid-label')]
      .map((l) => l.textContent);
    df.col('TPSA')!.name = 'Polar surface';
    await waitUntil(() => viewer.columns.includes('Polar surface'), 'the columns did not follow the rename', 3000);
    await waitUntil(() => labels().includes('Polar surface↑'), 'the sorted label did not follow the rename', 3000);
    expect(viewer.columns.includes('"TPSA"'), false);
    expect(viewer.root.querySelector('.datagrid-order')!.textContent, 'Sorted by Polar surface');
    df.columns.remove('Series');
    await waitUntil(() => !labels().includes('Series'), 'a removed column\'s line stayed', 3000);
    expect(cardElements(viewer)[0].querySelectorAll('.datagrid-line').length, LINES.length - 1);
    tv.close();
  });

  test('an option change keeps the scroll, the picks and the custom order (no rebuild)', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.selection.init((i) => i < 300);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 300);
    const grid = gridOf(viewer);
    expect(grid.renderedCount < 300, true, `virtualized: ${grid.renderedCount} of 300 cards drawn`);
    const root = viewer.root.firstElementChild;
    viewer.cards!.click(5, 'only');
    viewer.cards!.move('bottom');
    grid.root.scrollTop = 1500;
    grid.root.dispatchEvent(new Event('scroll'));
    const height = grid.cellAt(grid.columns.peek() * 5)?.offsetHeight ?? 1;
    const topCard = () => Math.floor(grid.root.scrollTop / height) * grid.columns.peek();
    const top = topCard();
    expect(top > 0, true);
    viewer.setOptions({valueFont: 'italic 14px Roboto', labelColumnWidth: 300, cardWidth: 150});
    await waitUntil(() => cardElements(viewer)[0]?.offsetWidth === 150 && !viewer.isRenderPending,
      'the new card width was not drawn', 3000);
    expect(viewer.root.firstElementChild, root, 'the viewer was not rebuilt');
    expect(gridOf(viewer), grid);
    expect(topCard(), top, 'the card at the top stays there');
    expectArray([...viewer.cards!.marked.peek()], [5]);
    expect(viewer.cards!.cards.peek()[299], 5, 'the custom order is kept');
    tv.close();
  });

  test('a view switch and back keeps the cards and their scroll', async () => {
    const tv = await openSpgi();
    tv.dataFrame.selection.init((i) => i < 200);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 200);
    const grid = gridOf(viewer);
    grid.root.scrollTop = 2000;
    grid.root.dispatchEvent(new Event('scroll'));
    const top = grid.root.scrollTop;
    const other = grok.shell.addTableView(DG.DataFrame.fromCsv('Id\nA'));
    await waitUntil(() => grok.shell.v === other, 'the other view did not open', 3000);
    grok.shell.v = tv;
    await waitUntil(() => grid.renderedCount > 0 && grid.root.scrollTop === top,
      `back in the view: ${grid.renderedCount} cards drawn, scrolled to ${grid.root.scrollTop}, was ${top}`, 3000);
    expect(viewer.cards!.cards.peek().length, 200);
    other.close();
    tv.close();
  });

  test('two viewers on one table: picks and order per viewer, selection shared', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1, 2]);
    const first = await addCards(tv, LINES);
    const second = await addCards(tv, LINES);
    await rendered(first, 3);
    await rendered(second, 3);
    click(cardElements(first)[2]);
    first.cards!.move('top');
    expectArray([...second.cards!.marked.peek()], []);
    expectArray(second.cards!.cards.peek(), [0, 1, 2]);
    expectArray(first.cards!.cards.peek(), [2, 0, 1]);
    first.cards!.removePicked();
    await rendered(second, 2);
    expectArray(second.cards!.cards.peek(), [0, 1]);
    tv.close();
  });
});
