import * as DG from 'datagrok-api/dg';
import {category, expect, expectArray, test} from '@datagrok-libraries/test/src/test';
import {MODES} from '../model';
import {Order, SOURCE_ORDER, SortBy, arrange, cycleSort, keepHidden, move, orderByIds, orderCaption, parseIds,
  remapRows, sourceRows, withHidden} from '../viewer/card-rows';

const bits = (n: number, on: number[]) => DG.BitSet.create(n, (i) => on.includes(i));
const byValue = (values: number[]) => (rows: readonly number[], by: SortBy) =>
  [...rows].sort((a, b) => by.ascending ? values[a] - values[b] : values[b] - values[a]);

/** Each key's rows of `table` (a key per row), in table order. */
function rowsOfKeys(table: string[]): Map<string, number[]> {
  const rows = new Map<string, number[]>();
  table.forEach((key, row) => rows.set(key, [...rows.get(key) ?? [], row]));
  return rows;
}

/** Where `remapRows` finds the `held` rows of `table` (most held first) once it reads `after`, as JSON
 * [[from, to], ...]. */
function remap(table: string[], held: number[], after: string[]): string {
  const moved = remapRows(new Map(held.map((row) => [row, table[row]])), rowsOfKeys(table), rowsOfKeys(after),
    after.length - table.length);
  return JSON.stringify([...moved.entries()]);
}

category('Card rows', () => {
  test('Cherry pick: selected and passing the filter, in table order, whatever the grid shows', async () => {
    const rows = sourceRows(MODES.cherryPick, bits(10, [7, 1, 4, 9]), bits(10, [1, 2, 4, 7, 8]), [8, 7, 4, 2, 1]);
    expectArray(rows, [1, 4, 7]);
  });

  test('Select: passing the filter, in the order of the grid', async () => {
    const rows = sourceRows(MODES.select, bits(10, [1]), bits(10, [1, 2, 4, 7]), [7, 2, 4, 1]);
    expectArray(rows, [7, 2, 4, 1]);
  });

  test('Select without a grid, or with a grid that lists rows late, keeps every filtered row', async () => {
    expectArray(sourceRows(MODES.select, bits(5, []), bits(5, [0, 3, 4]), null), [0, 3, 4]);
    expectArray(sourceRows(MODES.select, bits(5, []), bits(5, [0, 3, 4]), [4, 0]), [4, 0, 3]);
    // a row the grid lists but the filter left out is no card
    expectArray(sourceRows(MODES.select, bits(5, []), bits(5, [0, 3, 4]), [1, 4, 2, 0]), [4, 0, 3]);
  });

  test('a custom order keeps its cards, drops the ones gone and adds new ones at the end', async () => {
    const order: Order = {kind: 'custom', rows: [5, 2, 9, 1]};
    expectArray(arrange([1, 2, 3, 5, 8], order, byValue([])), [5, 2, 1, 3, 8]);
  });

  test('a move or a drop among the cards leaves a hidden row in its slot: back, it sits where it was', async () => {
    // rows 0..7 in table order, 3 filtered out
    const cards = [0, 1, 2, 4, 5, 6, 7];
    const full = withHidden(cards, [3]);
    expectArray(full, [0, 1, 2, 3, 4, 5, 6, 7]);
    // each before the first card after it in the table
    expectArray(withHidden([5, 0, 7], [1, 6, 9]), [1, 5, 0, 6, 7, 9]);
    const shown = new Set(cards);
    const moved: Order = {kind: 'custom', rows: keepHidden(full, shown, move(cards, new Set([1, 5]), 'top'))};
    expectArray(moved.rows, [1, 5, 0, 3, 2, 4, 6, 7]);
    expectArray(arrange(cards, moved, byValue([])), [1, 5, 0, 2, 4, 6, 7]);
    // then a drop of the last card first, the row still hidden
    const now = arrange(cards, moved, byValue([]));
    const dropped: Order = {kind: 'custom', rows: keepHidden(moved.rows, shown, [7, ...now.slice(0, 6)])};
    expectArray(arrange(cards, dropped, byValue([])), [7, 1, 5, 0, 2, 4, 6]);
    // back, at its index before the move and the drop: 3
    expectArray(arrange([0, 1, 2, 3, 4, 5, 6, 7], dropped, byValue([])), [7, 1, 5, 3, 0, 2, 4, 6]);
  });

  test('a sort works on the cards as they are: a new card lands at its sorted place', async () => {
    const values = [40, 10, 30, 20, 25];
    const order: Order = {kind: 'sorted', by: {label: 'v', columns: ['v'], ascending: true}};
    expectArray(arrange([0, 1, 2, 3], order, byValue(values)), [1, 3, 2, 0]);
    expectArray(arrange([0, 1, 2, 3, 4], order, byValue(values)), [1, 3, 4, 2, 0]);
    expectArray(arrange([3, 1, 0], SOURCE_ORDER, byValue(values)), [3, 1, 0]);
  });

  test('move to top and bottom keeps the picked cards in their order', async () => {
    const cards = [10, 11, 12, 13, 14];
    expectArray(move(cards, new Set([13, 11]), 'top'), [11, 13, 10, 12, 14]);
    expectArray(move(cards, new Set([13, 11]), 'bottom'), [10, 12, 14, 11, 13]);
  });

  test('move up and down: one place each, the edge and blocked cards stay, repeatable', async () => {
    const cards = [10, 11, 12, 13, 14];
    expectArray(move(cards, new Set([10, 12]), 'up'), [10, 12, 11, 13, 14]);
    expectArray(move(cards, new Set([11, 12]), 'up'), [11, 12, 10, 13, 14]);
    expectArray(move(move(cards, new Set([13]), 'up'), new Set([13]), 'up'), [10, 13, 11, 12, 14]);
    expectArray(move(cards, new Set([14, 12]), 'down'), [10, 11, 13, 12, 14]);
    expectArray(move(cards, new Set([12, 13]), 'down'), [10, 11, 14, 12, 13]);
    expectArray(move(cards, new Set(), 'up'), cards);
  });

  test('IDs split on white space, commas, semicolons and new lines; repeats dropped in any case', async () => {
    expectArray(parseIds(' a, b;c\nd\te  A ;; '), ['a', 'b', 'c', 'd', 'e']);
    expectArray(parseIds('   '), []);
  });

  test('Order by IDs: matched cards first in typed order, any case; unknown IDs reported', async () => {
    const ids = ['CPD-1', 'CPD-2', 'CPD-3', 'CPD-4'];
    const result = orderByIds([0, 1, 2, 3], (row) => ids[row], ['cpd-3', 'NOPE', 'CPD-1']);
    expectArray(result.rows, [2, 0, 1, 3]);
    expectArray(result.unknown, ['NOPE']);
  });

  test('Order by IDs puts every card of a repeated ID first', async () => {
    const ids = ['A', 'B', 'A'];
    expectArray(orderByIds([0, 1, 2], (row) => ids[row], ['a']).rows, [0, 2, 1]);
  });

  test('a label double-click cycles ascending, descending, none; another line starts ascending', async () => {
    const line = {label: 'IC50', columns: ['IC50 [nM]']};
    const asc = cycleSort(SOURCE_ORDER, line);
    expect(asc.kind === 'sorted' && asc.by.ascending, true);
    const desc = cycleSort(asc, line);
    expect(desc.kind === 'sorted' && !desc.by.ascending, true);
    expect(cycleSort(desc, line).kind, 'source');
    const other = cycleSort(desc, {label: 'LogD', columns: ['LogD']});
    expect(other.kind === 'sorted' && other.by.ascending && other.by.label === 'LogD', true);
    expect(cycleSort({kind: 'custom', rows: [1]}, line).kind, 'sorted');
  });

  test('remapRows: rows inserted before, between or after held rows move them by the block or not at all', async () => {
    const table = ['a', 'b', 'c', 'd', 'e', 'f'];
    expect(remap(table, [1, 4], ['x', 'y', ...table]), '[[1,3],[4,6]]');
    expect(remap(table, [1, 4], ['a', 'b', 'c', 'x', 'd', 'e', 'f']), '[[1,1],[4,5]]');
    expect(remap(table, [1, 4], [...table, 'x']), '[[1,1],[4,4]]');
  });

  test('remapRows: rows removed anywhere move held rows back; a removed held row is gone', async () => {
    const table = ['a', 'b', 'c', 'd', 'e', 'f'];
    expect(remap(table, [1, 4], ['b', 'c', 'd', 'e', 'f']), '[[1,0],[4,3]]');
    expect(remap(table, [1, 4], ['a', 'c', 'd', 'e', 'f']), '[[4,3]]');
    expect(remap(table, [1, 2, 5], ['a', 'c', 'e', 'f']), '[[2,1],[5,3]]');
    expect(remap(table, [0, 5], []), '[]');
  });

  test('remapRows: of rows with one key, the k-th before is the k-th after while rows of other keys come or go',
    async () => {
      const table = ['a', 'x', 'x', 'x', 'b'];
      expect(remap(table, [2], ['a', 'n', 'x', 'x', 'x', 'b']), '[[2,3]]', 'a row added before them');
      expect(remap(table, [2], [...table, 'n']), '[[2,2]]', 'a row added after them');
      expect(remap(table, [1, 2, 3], ['a', 'x', 'n', 'x', 'x', 'b']), '[[1,1],[2,3],[3,4]]',
        'a row added between them');
      expect(remap(table, [2], ['x', 'x', 'x', 'b']), '[[2,1]]', 'a row removed before them');
      expect(remap(table, [3, 1], ['a', 'x', 'x', 'x']), '[[1,1],[3,3]]', 'a row removed after them');
    });

  test('remapRows: a row of the key itself added or removed, the rest go where they moved least', async () => {
    const table = ['a', 'x', 'x', 'x'];
    expect(remap(table, [3], ['a', 'x', 'x']), '[[3,2]]', 'one before it removed');
    // the cards of the rows left read the same as the removed one's: which one stays cannot be told
    expect(remap(table, [2], ['a', 'x', 'x']), '[[2,2]]', 'it removed');
    expect(remap(table, [1, 3], ['a', 'x', 'x', 'x', 'x']), '[[1,1],[3,3]]', 'one added at the end');
  });

  test('remapRows: of rows alike, the ones holding least are taken as removed: rows not held, then the held last',
    async () => {
      const table = ['a', 'x', 'x', 'b'];
      expect(remap(table, [2, 0, 1, 3], ['a', 'x', 'b']), '[[0,0],[2,1],[3,2]]', 'the picked twin keeps its place');
      expect(remap(table, [1, 0, 2, 3], ['a', 'x', 'b']), '[[0,0],[1,1],[3,2]]', 'the other one picked');
      expect(remap(['x', 'x', 'x', 'b'], [2], ['x', 'x', 'b']), '[[2,1]]', 'rows not held go first');
    });

  test('the chip names the order', async () => {
    expect(orderCaption(SOURCE_ORDER), null);
    expect(orderCaption({kind: 'custom', rows: []}), 'Custom order');
    expect(orderCaption({kind: 'sorted', by: {label: 'LogD', columns: ['LogD'], ascending: false}}), 'Sorted by LogD');
  });
});
