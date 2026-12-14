import * as grok from 'datagrok-api/grok';
import {after, category, expect, expectArray, waitUntil} from '@datagrok-libraries/test/src/test';
import {MODES} from '../model';
import {LINES, addCards, cardElements, click, gridOf, openSpgi, rendered, select, shownMenus, taskEnd, test}
  from './viewer-utils';

category('Viewer: gestures', () => {
  after(async () => grok.shell.closeAll());

  test('marks: picked (Cherry pick), selected (Select), current row with auto scroll on', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    select(df, [0, 1, 2]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 3);
    const marked = () => cardElements(viewer).map((card) => card.classList.contains('datagrid-card-marked'));
    click(cardElements(viewer)[1]);
    expectArray(marked(), [false, true, false]);
    expect(df.selection.trueCount, 3, 'a pick does not change the selection');
    df.currentRowIdx = 2;
    expect(cardElements(viewer)[2].classList.contains('datagrid-card-current'), false, 'auto scroll is off');
    viewer.setOptions({autoScrollToCurrentRow: true});
    expect(cardElements(viewer)[2].classList.contains('datagrid-card-current'), true);
    df.filter.init((i) => i < 5);
    viewer.setOptions({mode: MODES.select});
    await rendered(viewer, 5);
    expectArray(marked(), [true, true, true, false, false]);
    expect(viewer.root.querySelector('.datagrid')!.classList.contains('datagrid-select'), true);
    tv.close();
  });

  test('Cherry pick: a click picks, Cmd or Ctrl toggles, Shift ranges from the last click, clicked again clears',
    async () => {
      const tv = await openSpgi();
      select(tv.dataFrame, [0, 1, 2, 3, 4, 5]);
      const viewer = await addCards(tv, LINES);
      await rendered(viewer, 6);
      const picked = () => [...viewer.cards!.marked.peek()];
      click(cardElements(viewer)[1]);
      click(cardElements(viewer)[4], {metaKey: true});
      expectArray(picked(), [1, 4]);
      click(cardElements(viewer)[2], {shiftKey: true});
      expectArray(picked(), [4, 3, 2]);
      click(cardElements(viewer)[3], {ctrlKey: true});
      expectArray(picked(), [4, 2]);
      click(cardElements(viewer)[0], {shiftKey: true, metaKey: true});
      expectArray(picked(), [4, 2, 0]);
      click(cardElements(viewer)[5]);
      expectArray(picked(), [5]);
      click(cardElements(viewer)[5]);
      expectArray(picked(), []);
      tv.close();
    });

  test('Shift with no card clicked since (Select: the selection changed elsewhere; Cherry pick: the clicked card ' +
    'went) ranges from the first marked card; after a click, from that card', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.filter.init((i) => i < 8);
    // short cards, all eight on screen
    const viewer = await addCards(tv, ['Series'], {mode: MODES.select});
    await rendered(viewer, 8);
    expect(cardElements(viewer).length, 8);
    const selected = () => Array.from(df.selection.getSelectedIndexes());
    select(df, [2, 5]);
    click(cardElements(viewer)[6], {shiftKey: true});
    expectArray(selected(), [2, 3, 4, 5, 6]);
    click(cardElements(viewer)[4], {shiftKey: true});
    expectArray(selected(), [2, 3, 4]);
    click(cardElements(viewer)[1]);
    click(cardElements(viewer)[3], {shiftKey: true});
    expectArray(selected(), [1, 2, 3]);
    select(df, [5, 7]);
    click(cardElements(viewer)[6], {shiftKey: true});
    expectArray(selected(), [5, 6]);

    viewer.setOptions({mode: MODES.cherryPick});
    select(df, [0, 1, 2, 3, 4, 5, 6, 7]);
    await rendered(viewer, 8);
    click(cardElements(viewer)[1]);
    click(cardElements(viewer)[5], {metaKey: true});
    df.selection.set(5, false);
    await rendered(viewer, 7);
    click(cardElements(viewer)[3], {shiftKey: true});
    expectArray([...viewer.cards!.marked.peek()], [1, 2, 3]);
    tv.close();
  });

  test('Ctrl+click on a Mac (a context menu event to the browser) toggles the card and opens no menu', async () => {
    const tv = await openSpgi();
    select(tv.dataFrame, [0, 1, 2]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 3);
    const macCtrlClick = (card: HTMLElement) => card.dispatchEvent(new MouseEvent('contextmenu',
      {bubbles: true, cancelable: true, button: 0, ctrlKey: true}));
    click(cardElements(viewer)[0]);
    macCtrlClick(cardElements(viewer)[2]);
    expectArray([...viewer.cards!.marked.peek()], [0, 2]);
    macCtrlClick(cardElements(viewer)[0]);
    expectArray([...viewer.cards!.marked.peek()], [2]);
    // the platform shows a menu a task after the event
    await taskEnd();
    expect(shownMenus().length, 0, 'no menu opened');
    tv.close();
  });

  test('Select gestures write the selection, deselecting filtered-out rows; a plain click makes the row current, ' +
    'a Cmd or Shift click does not', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.filter.init((i) => i < 6);
    select(df, [100]);
    const viewer = await addCards(tv, LINES, {mode: MODES.select});
    await rendered(viewer, 6);
    const selected = () => Array.from(df.selection.getSelectedIndexes());
    click(cardElements(viewer)[1]);
    expectArray(selected(), [1]);
    expect(df.currentRowIdx, 1, 'a plain click: its row is current');
    click(cardElements(viewer)[3], {metaKey: true});
    expectArray(selected(), [1, 3]);
    click(cardElements(viewer)[5], {shiftKey: true});
    expectArray(selected(), [3, 4, 5]);
    expect(df.currentRowIdx, 1, 'Cmd and Shift clicks leave the current row');
    click(cardElements(viewer)[3]);
    click(cardElements(viewer)[3]);
    expectArray(selected(), []);
    expect(df.currentRowIdx, 3);
    tv.close();
  });

  test('auto scroll on: a plain click makes its card current and scrolls nothing, the card being in view',
    async () => {
      const tv = await openSpgi();
      const df = tv.dataFrame;
      df.selection.init((i) => i < 300);
      const viewer = await addCards(tv, LINES, {autoScrollToCurrentRow: true});
      await rendered(viewer, 300);
      const grid = gridOf(viewer);
      grid.root.scrollTop = 2000;
      grid.root.dispatchEvent(new Event('scroll'));
      await taskEnd();
      const view = grid.root.getBoundingClientRect();
      const cards = viewer.cards!.cards.peek();
      const index = cards.findIndex((_, i) => {
        const box = grid.cellAt(i)?.getBoundingClientRect();
        return box !== undefined && box.top > view.top + 50 && box.bottom < view.bottom;
      });
      expect(index >= 0, true, 'a card wholly in view');
      const top = grid.root.scrollTop;
      click(grid.cellAt(index)!.querySelector('.datagrid-card')!);
      await taskEnd();
      expect(df.currentRowIdx, cards[index]);
      expect(viewer.cards!.current.peek(), cards[index]);
      expect(grid.root.scrollTop, top, 'nothing scrolled');
      tv.close();
    });

  test('picks survive selection, filter, resize and option changes; a card deselected or filtered out comes back ' +
    'picked', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    select(df, [0, 1, 2, 3]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 4);
    click(cardElements(viewer)[1]);
    click(cardElements(viewer)[2], {metaKey: true});
    df.selection.set(7, true);
    viewer.setOptions({cardWidth: 200, valueFont: 'italic 14px Roboto'});
    df.filter.set(9, false);
    await rendered(viewer, 5);
    const marked = () => [...viewer.cards!.marked.peek()].sort((a, b) => a - b);
    expectArray(marked(), [1, 2]);
    df.selection.set(1, false);
    await rendered(viewer, 4);
    expectArray(marked(), [2]);
    df.filter.set(2, false);
    await rendered(viewer, 3);
    expectArray(marked(), []);
    expectArray(viewer.cards!.markedRows(), []);
    df.selection.set(1, true);
    df.filter.set(2, true);
    await rendered(viewer, 5);
    expectArray(marked(), [1, 2]);
    expectArray(viewer.cards!.pickOrder(), [1, 2]);
    tv.close();
  });

  test('a label double-click sorts ascending, descending, then back, with an arrow on the label', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    select(df, [0, 1, 2, 3, 4, 5]);
    const viewer = await addCards(tv, LINES);
    await rendered(viewer, 6);
    const label = () => [...viewer.root.querySelectorAll('.datagrid-labels')][0]
      .querySelectorAll('.datagrid-label')[3] as HTMLElement;
    const tpsa = (rows: number[]) => rows.map((row) => df.col('TPSA')!.get(row));
    const sortedTpsa = (ascending: boolean) => tpsa([0, 1, 2, 3, 4, 5]).sort((a, b) => ascending ? a - b : b - a);
    label().dispatchEvent(new MouseEvent('dblclick', {bubbles: true}));
    expectArray(tpsa(viewer.cards!.cards.peek()), sortedTpsa(true));
    expect(label().querySelector('.datagrid-sort')!.textContent, '↑');
    label().dispatchEvent(new MouseEvent('dblclick', {bubbles: true}));
    expectArray(tpsa(viewer.cards!.cards.peek()), sortedTpsa(false));
    expect(label().querySelector('.datagrid-sort')!.textContent, '↓');
    expect(viewer.root.querySelector('.datagrid-order')!.textContent, 'Sorted by TPSA');
    label().dispatchEvent(new MouseEvent('dblclick', {bubbles: true}));
    expectArray(viewer.cards!.cards.peek(), [0, 1, 2, 3, 4, 5]);
    expect(label().querySelector('.datagrid-sort')!.textContent, '');
    expect((viewer.root.querySelector('.datagrid-order') as HTMLElement).hidden, true);
    tv.close();
  });

  test('auto scroll brings the current row\'s card into view, scrolling the least, down or up', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.selection.init((i) => i < 300);
    const viewer = await addCards(tv, LINES, {autoScrollToCurrentRow: true});
    await rendered(viewer, 300);
    const grid = gridOf(viewer);
    const edges = (row: number) => {
      const card = grid.cellAt(row)!.getBoundingClientRect();
      const box = grid.root.getBoundingClientRect();
      return {top: Math.round(card.top - box.top), bottom: Math.round(box.top + grid.root.clientHeight - card.bottom)};
    };
    df.currentRowIdx = 250;
    await waitUntil(() => grid.cellAt(250) !== null, 'the current row\'s card was not scrolled to', 3000);
    expect(edges(250).bottom, 0, 'from above: its bottom at the bottom');
    const above = 250 - grid.columns.peek();
    expect(edges(above).top >= 0, true, 'the card above is in view too');
    const scrolled = grid.root.scrollTop;
    df.currentRowIdx = above;
    await taskEnd();
    expect(grid.root.scrollTop, scrolled, 'a card in view does not scroll');
    df.currentRowIdx = 20;
    await waitUntil(() => grid.cellAt(20) !== null, 'the current row\'s card was not scrolled up to', 3000);
    expect(edges(20).top, 0, 'from below: its top at the top');
    df.currentRowIdx = 1000;
    await taskEnd();
    expect(edges(20).top, 0, 'a current row with no card does not scroll');
    tv.close();
  });

  test('auto scroll: the current card is scrolled to whenever its row of cards is not the one last ' +
    'scrolled to: the row became a card, a move took it to another row; a change leaving it there scrolls nothing',
  async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.selection.init((i) => i < 300);
    const viewer = await addCards(tv, LINES, {autoScrollToCurrentRow: true});
    await rendered(viewer, 300);
    const grid = gridOf(viewer);
    const inView = (row: number) => {
      const cell = grid.cellAt(viewer.cards!.cards.peek().indexOf(row));
      if (cell === null)
        return false;
      const card = cell.getBoundingClientRect();
      const box = grid.root.getBoundingClientRect();
      return card.top >= box.top - 1 && card.bottom <= box.top + grid.root.clientHeight + 1;
    };
    df.currentRowIdx = 1000;
    expect(grid.root.scrollTop, 0, 'no card, no scroll');
    df.selection.set(1000, true);
    await waitUntil(() => inView(1000), 'the current row became the last card: not scrolled to', 3000);
    viewer.cards!.click(1000, 'only');
    viewer.cards!.move('top');
    await waitUntil(() => inView(1000) && grid.root.scrollTop === 0, 'moved to the top: not followed', 3000);
    grid.root.scrollTop = 3000;
    grid.root.dispatchEvent(new Event('scroll'));
    const away = grid.root.scrollTop;
    df.selection.set(299, false);
    expect(viewer.cards!.cards.peek().length, 300);
    await taskEnd();
    expect(grid.root.scrollTop, away, 'the current card stayed on its row: the user\'s scroll is kept');
    tv.close();
  });

  test('auto scroll: a current card that goes and comes back on the row of cards last scrolled to ' +
    'scrolls nothing, nor a card before it that goes and comes back within one task: Select, filtered out and in; ' +
    'Cherry pick, deselected and selected again', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    for (const mode of [MODES.select, MODES.cherryPick]) {
      df.filter.init((i) => i < 300);
      df.selection.init((i) => i < 300);
      const viewer = await addCards(tv, LINES, {mode, autoScrollToCurrentRow: true});
      await rendered(viewer, 300);
      const grid = gridOf(viewer);
      df.currentRowIdx = 5;
      await waitUntil(() => grid.cellAt(5) !== null, `${mode}: the current card is not shown`, 3000);
      grid.root.scrollTop = 4000;
      grid.root.dispatchEvent(new Event('scroll'));
      const away = grid.root.scrollTop;
      expect(away > 0, true);
      const hide = (row: number, on: boolean) => mode === MODES.select ? df.filter.set(row, on) :
        df.selection.set(row, on);
      hide(5, false);
      expect(viewer.cards!.cards.peek().includes(5), false, `${mode}: the card went`);
      await taskEnd();
      expect(grid.root.scrollTop, away, `${mode}: gone, nothing scrolls`);
      hide(5, true);
      expect(viewer.cards!.cards.peek().indexOf(5), 5, `${mode}: back on its row`);
      await taskEnd();
      expect(grid.root.scrollTop, away, `${mode}: back on the row last scrolled to, nothing scrolls`);
      hide(0, false);
      hide(0, true);
      await taskEnd();
      expect(grid.root.scrollTop, away, `${mode}: a card before it out and in within one task, nothing scrolls`);
      viewer.close();
    }
    tv.close();
  });
});
