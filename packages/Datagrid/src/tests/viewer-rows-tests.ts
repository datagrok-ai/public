import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {after, category, expect, expectArray, waitUntil} from '@datagrok-libraries/test/src/test';
import {MODES} from '../model';
import {DataGridViewer} from '../viewer/data-grid-viewer';
import {LINES, addCards, cardElements, click, openSpgi, rendered, select, test} from './viewer-utils';

/** The lines but TPSA: rows 3, 4 and 5 of {@link sameCompound} read alike in them. */
const ALIKE = LINES.filter((line) => line !== 'TPSA');

/** A row as a user tells it apart: its compound and its TPSA. */
function rowName(df: DG.DataFrame, row: number): string {
  return `${df.get('Id', row)} ${df.get('TPSA', row)}`;
}

/** The row now named `name`. */
function rowOf(df: DG.DataFrame, name: string): number {
  return Array.from({length: df.rowCount}, (_, i) => i).find((i) => rowName(df, i) === name)!;
}

/** The picked cards in pick order and every card in card order, by {@link rowName}. */
function held(viewer: DataGridViewer): {picked: string[], cards: string[]} {
  const name = (row: number) => rowName(viewer.dataFrame, row);
  return {picked: viewer.cards!.pickOrder().map(name), cards: viewer.cards!.cards.peek().map(name)};
}

/** Selected rows 2, 4, 6 and 8 as cards; 8 and 4 picked (in that order) and moved to the top. */
async function pickedAndMoved(): Promise<{df: DG.DataFrame, viewer: DataGridViewer, tv: DG.TableView,
  expected: {picked: string[], cards: string[]}}> {
  const tv = await openSpgi();
  const df = tv.dataFrame;
  select(df, [2, 4, 6, 8]);
  const viewer = await addCards(tv, LINES);
  await rendered(viewer, 4);
  click(cardElements(viewer)[3]);
  click(cardElements(viewer)[1], {metaKey: true});
  viewer.cards!.move('top');
  const name = (row: number) => rowName(df, row);
  const expected = {picked: [name(8), name(4)], cards: [name(4), name(8), name(2), name(6)]};
  expectArray(held(viewer).picked, expected.picked);
  expectArray(held(viewer).cards, expected.cards);
  return {df, viewer, tv, expected};
}

/** Rows 0–7 of SPGI as cards of `lines`; rows 3, 4 and 5 one compound (row 3's Id, Structure and values of
 * {@link ALIKE}) with TPSA 11, 22 and 33, as the rows of a time-concentration table are. */
async function sameCompound(lines: string[]): Promise<{df: DG.DataFrame, viewer: DataGridViewer, tv: DG.TableView}> {
  const tv = await openSpgi();
  const df = tv.dataFrame;
  for (const column of ['Id', 'Structure', ...ALIKE]) {
    for (const row of [4, 5])
      df.set(column, row, df.get(column, 3));
  }
  [11, 22, 33].forEach((tpsa, i) => df.set('TPSA', 3 + i, tpsa));
  select(df, [0, 1, 2, 3, 4, 5, 6, 7]);
  const viewer = await addCards(tv, lines);
  await rendered(viewer, 8);
  return {df, viewer, tv};
}

category('Viewer: rows', () => {
  after(async () => grok.shell.closeAll());

  test('rows inserted at the start, in the middle and at the end keep the picks and the order on their compounds',
    async () => {
      const {df, viewer, tv, expected} = await pickedAndMoved();
      df.rows.insertAt(0, 2);
      expectArray(held(viewer).picked, expected.picked);
      expectArray(held(viewer).cards, expected.cards);
      df.rows.insertAt(rowOf(df, expected.cards[1]), 3);
      expectArray(held(viewer).picked, expected.picked);
      expectArray(held(viewer).cards, expected.cards);
      df.rows.addNew();
      df.rows.insertAt(df.rowCount, 2);
      expectArray(held(viewer).picked, expected.picked);
      expectArray(held(viewer).cards, expected.cards);
      tv.close();
    });

  test('a removed row that is no card changes nothing; a removed card goes, the rest keep picks and places',
    async () => {
      const {df, viewer, tv, expected} = await pickedAndMoved();
      df.rows.removeAt(0, 2);
      df.rows.removeAt(rowOf(df, expected.cards[2]) + 1);
      expectArray(held(viewer).picked, expected.picked);
      expectArray(held(viewer).cards, expected.cards);
      df.rows.removeAt(rowOf(df, expected.picked[0]));
      expectArray(held(viewer).picked, [expected.picked[1]]);
      expectArray(held(viewer).cards, expected.cards.filter((id) => id !== expected.picked[0]));
      const [kept, gone] = [expected.cards[0], expected.cards[3]];
      df.rows.removeWhereIdx((i) => i === rowOf(df, gone) || i === df.rowCount - 1);
      expectArray(held(viewer).picked, [kept]);
      expectArray(held(viewer).cards, [kept, expected.cards[2]]);
      tv.close();
    });

  test('rows of one compound shown alike keep their picks and places as rows come and go elsewhere: a row added ' +
    'at 1, then Move to top and the first row removed', async () => {
    const {df, viewer, tv} = await sameCompound(ALIKE);
    const texts = cardElements(viewer).slice(3, 6).map((card) => card.textContent);
    expect(texts.every((text) => text === texts[0]), true, `the three cards read alike: ${texts.join(' | ')}`);
    click(cardElements(viewer)[4]);
    const picked = held(viewer).picked;
    expect(picked[0].endsWith(' 22'), true, picked[0]);
    df.rows.insertAt(1);
    expectArray(held(viewer).picked, picked);
    viewer.cards!.move('top');
    const order = held(viewer).cards;
    expect(order[0], picked[0]);
    const first = rowName(df, 0);
    df.rows.removeAt(0);
    expectArray(held(viewer).picked, picked);
    expectArray(held(viewer).cards, order.filter((card) => card !== first));
    tv.close();
  });

  test('a custom order holding rows of one compound keeps each where it was: rows added before, between and ' +
    'after them, rows removed', async () => {
    const {df, viewer, tv} = await sameCompound(ALIKE);
    viewer.cards!.click(5, 'only');
    viewer.cards!.move('top');
    viewer.cards!.click(3, 'only');
    viewer.cards!.move('bottom');
    const {picked, cards} = held(viewer);
    expect(`${cards[0].split(' ')[1]} ${cards[4].split(' ')[1]} ${cards[7].split(' ')[1]}`, '33 22 11');
    const check = (step: string) => {
      expect(JSON.stringify(held(viewer)), JSON.stringify({picked, cards}), step);
    };
    df.rows.insertAt(4);
    check('a row added between the compound\'s rows');
    df.rows.insertAt(0, 2);
    check('rows added at the start');
    df.rows.insertAt(df.rowCount, 2);
    check('rows added at the end');
    df.rows.removeAt(0, 2);
    check('rows removed at the start');
    df.rows.removeAt(rowOf(df, cards[7]) + 1);
    check('the row added between them removed');
    tv.close();
  });

  test('rows of one compound, one ID, are cards of their own: a value changed in one shows on its card only, a pick ' +
    'and a move stay with it', async () => {
    const {df, viewer, tv} = await sameCompound(LINES);
    const tpsa = df.col('TPSA')!;
    // what each rendered card (the first ones) shows on the TPSA line, and whether it is picked, in card order
    const shown = () => cardElements(viewer).map((card) =>
      `${card.querySelectorAll('.datagrid-line')[2].textContent}${card.classList.contains('datagrid-card-marked') ?
        ' picked' : ''}`);
    const expected = (marked: number) => viewer.cards!.cards.peek().slice(0, shown().length).map((row) =>
      `${tpsa.getString(row)}${row === marked ? ' picked' : ''}`);
    expect(new Set([3, 4, 5].map((row) => df.get('Id', row))).size, 1, 'one ID');
    df.set('TPSA', 4, 44);
    await waitUntil(() => shown()[4] === tpsa.getString(4), 'the card of row 4 does not show its new value', 3000);
    expectArray(shown(), expected(-1));
    click(cardElements(viewer)[4]);
    df.set('TPSA', 3, 55);
    await waitUntil(() => shown()[3] === tpsa.getString(3), 'the card of row 3 does not show its new value', 3000);
    expectArray(shown(), expected(4));
    viewer.cards!.move('top');
    await waitUntil(() => viewer.cards!.cards.peek()[0] === 4 && shown()[0] === `${tpsa.getString(4)} picked`,
      'the moved card does not show its own row', 3000);
    expectArray(shown(), expected(4));
    tv.close();
  });

  test('rows of one compound that show other values stay told apart when one of them is removed', async () => {
    const {df, viewer, tv} = await sameCompound(LINES);
    viewer.cards!.click(4, 'only');
    viewer.cards!.move('top');
    const {picked, cards} = held(viewer);
    const gone = rowName(df, 3);
    df.rows.removeAt(3);
    expectArray(held(viewer).picked, picked);
    expectArray(held(viewer).cards, cards.filter((card) => card !== gone));
    tv.close();
  });

  test('of two rows alike in every shown value, the one removed leaves the other its pick and place', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    const lines = ['CAST Idea ID', 'TPSA', 'Series'];
    for (const column of ['Id', 'Structure', ...lines])
      df.set(column, 7, df.get(column, 6));
    select(df, Array.from({length: 12}, (_, i) => i));
    const viewer = await addCards(tv, lines);
    await rendered(viewer, 12);
    viewer.cards!.click(7, 'only');
    viewer.cards!.move('top');
    const {picked, cards} = held(viewer);
    df.rows.removeAt(6);
    expectArray(held(viewer).picked, picked);
    expectArray(held(viewer).cards, [...cards.slice(0, 7), ...cards.slice(8)]);
    expect(viewer.root.querySelector('.datagrid-order')!.textContent, 'Custom order');
    tv.close();
  });

  test('a custom order lasts while a row of it is in the table, its strip with it: its moved cards ' +
    'filtered out or deselected come back to their places; Order by IDs too; all its rows removed, it ends',
  async () => {
    const {df, viewer, tv, expected} = await pickedAndMoved();
    const strip = viewer.root.querySelector<HTMLElement>('.datagrid-order')!;
    const moved = [4, 8];
    const check = (cards: string[], step: string) => {
      expectArray(held(viewer).cards, cards);
      const shown = strip.hidden ? '' : strip.textContent;
      expect(`${viewer.cards!.order.peek().kind} ${shown}`, 'custom Custom order', step);
    };
    df.filter.init((i) => !moved.includes(i));
    check(expected.cards.slice(2), 'its moved cards filtered out');
    df.filter.setAll(true);
    check(expected.cards, 'filtered in again');
    for (const row of moved)
      df.selection.set(row, false);
    check(expected.cards.slice(2), 'its moved cards deselected');
    for (const row of moved)
      df.selection.set(row, true);
    check(expected.cards, 'selected again');
    viewer.cards!.orderByIds([df.get('Id', 6)]);
    const byIds = held(viewer).cards;
    df.filter.set(6, false);
    df.filter.set(6, true);
    check(byIds, 'Order by IDs, its card filtered out and in');
    df.rows.removeWhereIdx((i) => [2, 4, 6, 8].includes(i));
    expect(viewer.cards!.order.peek().kind, 'source', 'all its rows removed');
    expect(strip.hidden, true);
    tv.close();
  });

  test('a click, a toggle and a move read the keys of the rows they hold, not the table\'s: 200 000 rows',
    async () => {
      const df = DG.DataFrame.create(200000);
      df.columns.addNewString('Id').init((i) => `ID-${i}`);
      df.columns.addNewString('Series').init((i) => `S${i % 7}`);
      const tv = grok.shell.addTableView(df);
      df.selection.init((i) => i < 200);
      const viewer = await addCards(tv, ['Series']);
      await rendered(viewer, 200);
      viewer.cards!.click(5, 'only');
      const getString = DG.Column.prototype.getString;
      let reads = 0;
      DG.Column.prototype.getString = function(this: DG.Column, i: number) {
        reads++;
        return getString.call(this, i);
      };
      try {
        viewer.cards!.click(9, 'toggle');
        viewer.cards!.move('top');
        viewer.cards!.click(120, 'only');
        viewer.cards!.move('bottom');
      } finally {
        DG.Column.prototype.getString = getString;
      }
      expect(reads < 2000, true, `${reads} cell texts read`);
      expectArray(viewer.cards!.cards.peek().slice(0, 2), [5, 9]);
      tv.close();
    });

  test('with nothing picked or ordered, an ID edit, a row added and a row removed read no keys off the table: ' +
    '200 000 rows', async () => {
    const df = DG.DataFrame.create(200000);
    df.columns.addNewString('Id').init((i) => `ID-${i}`);
    df.columns.addNewString('Series').init((i) => `S${i % 7}`);
    const tv = grok.shell.addTableView(df);
    df.selection.init((i) => i < 200);
    const viewer = await addCards(tv, ['Series']);
    await rendered(viewer, 200);
    const getString = DG.Column.prototype.getString;
    let reads = 0;
    DG.Column.prototype.getString = function(this: DG.Column, i: number) {
      reads++;
      return getString.call(this, i);
    };
    try {
      df.set('Id', 100000, 'edited');
      df.rows.insertAt(150000);
      df.rows.removeAt(150000);
    } finally {
      DG.Column.prototype.getString = getString;
    }
    expect(reads < 2000, true, `${reads} cell texts read`);
    expect(viewer.cards!.cards.peek().length, 200);
    tv.close();
  });

  test('Select: a Shift range after an inserted row starts from the clicked compound', async () => {
    const tv = await openSpgi();
    const df = tv.dataFrame;
    df.filter.init((i) => i < 6);
    const viewer = await addCards(tv, LINES, {mode: MODES.select});
    await rendered(viewer, 6);
    const ids = [...viewer.cards!.cards.peek()].map((row) => df.get('Id', row) as string);
    click(cardElements(viewer)[1]);
    df.rows.insertAt(0, 1);
    df.filter.set(0, false);
    await rendered(viewer, 6);
    click(cardElements(viewer)[3], {shiftKey: true});
    const selected = Array.from(df.selection.getSelectedIndexes()).map((row) => df.get('Id', row));
    expectArray(selected, ids.slice(1, 4));
    tv.close();
  });
});
