import * as DG from 'datagrok-api/dg';
import {category, expect, expectArray, test} from '@datagrok-libraries/test/src/test';
import {parseKey, sortRows} from '../viewer/sorting';

/** The values of `column` in the order `sortRows` puts its rows. */
function sorted(column: DG.Column, ascending: boolean): string[] {
  const rows = Array.from({length: column.length}, (_, i) => i);
  return sortRows(rows, [column], ascending).map((row) => column.getString(row));
}

category('Sorting', () => {
  test('a displayed text reads as a number with $, a qualifier, an exponent or %', async () => {
    expect(parseKey('$5')?.value, 5);
    expect(parseKey('>100')?.value, 100);
    expect(parseKey('>100')?.qualifier, 4);
    expect(parseKey('<= 3.5')?.qualifier, 1);
    expect(parseKey('= 7')?.qualifier, 2);
    expect(parseKey('1e3')?.value, 1000);
    expect(parseKey('-2.5E-1')?.value, -0.25);
    expect(parseKey('12%')?.value, 12);
    expect(parseKey('.5')?.value, 0.5);
  });

  test('a comma is a thousands separator, never a decimal point', async () => {
    expect(parseKey('1,000')?.value, 1000);
    expect(parseKey('12,345,678.5')?.value, 12345678.5);
    expect(Number.isNaN(parseKey('1,5')!.value), true, '"1,5" is text');
  });

  test('empty and blank texts have no key; other texts are text', async () => {
    expect(parseKey(''), null);
    expect(parseKey('   '), null);
    expect(Number.isNaN(parseKey('abc')!.value), true);
    expect(parseKey('abc')!.text, 'abc');
  });

  test('numbers by value, text after numbers, empties last, both directions', async () => {
    const column = DG.Column.fromStrings('v', ['5', 'abc', '', '3', 'xyz', '1', '']);
    expectArray(sorted(column, true), ['1', '3', '5', 'abc', 'xyz', '', '']);
    expectArray(sorted(column, false), ['5', '3', '1', 'xyz', 'abc', '', '']);
  });

  test('qualifiers at one value: < <= = (none) >= > ascending, reversed descending, any input order', async () => {
    const column = DG.Column.fromStrings('v', ['>100', '100', '<100', '>=100', '<=100', '=100', '50', '200']);
    expectArray(sorted(column, true), ['50', '<100', '<=100', '100', '=100', '>=100', '>100', '200']);
    expectArray(sorted(column, false), ['200', '>100', '>=100', '100', '=100', '<=100', '<100', '50']);
    const reversed = DG.Column.fromStrings('v', ['200', '50', '=100', '<=100', '>=100', '<100', '100', '>100']);
    expectArray(sorted(reversed, true), ['50', '<100', '<=100', '=100', '100', '>=100', '>100', '200']);
  });

  test('a qualified number column sorts by value, then qualifier', async () => {
    const values = [DG.Qnum.greater(10), DG.Qnum.exact(10), DG.Qnum.less(10), DG.Qnum.exact(2)];
    const column = DG.Column.qnum('IC50', 4, values, false);
    const rows = sortRows([0, 1, 2, 3], [column], true);
    expectArray(rows, [3, 2, 1, 0]);
  });

  test('integer and float columns: by value, empty values last in both directions', async () => {
    for (const type of [DG.COLUMN_TYPE.INT, DG.COLUMN_TYPE.FLOAT]) {
      const column = DG.Column.fromList(type, 'v', [3, null, -1, 2, null]);
      expectArray(sortRows([0, 1, 2, 3, 4], [column], true), [2, 3, 0, 1, 4]);
      expectArray(sortRows([0, 1, 2, 3, 4], [column], false), [0, 3, 2, 1, 4]);
    }
  });

  test('numbers sort by value, not by their formatted text', async () => {
    const column = DG.Column.fromFloat32Array('x', new Float32Array([1.004, 1.001, 10, 9]));
    column.meta.format = '0.00';
    expectArray(sortRows([0, 1, 2, 3], [column], true), [1, 0, 3, 2]);
  });

  test('dates chronologically, empties last in both directions', async () => {
    const df = DG.DataFrame.fromCsv('d\n2024-03-01\n\n2023-12-31\n2024-01-15');
    const column = df.col('d')!;
    expect(column.type, DG.COLUMN_TYPE.DATE_TIME);
    expectArray(sortRows([0, 1, 2, 3], [column], true), [2, 3, 0, 1]);
    expectArray(sortRows([0, 1, 2, 3], [column], false), [0, 3, 2, 1]);
  });

  test('a joined line sorts by its first column, then the next; ties keep their order', async () => {
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'a', [2, 1, 2, 1, 2]),
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'b', [5, 9, 3, 9, 3]),
    ]);
    expectArray(sortRows([0, 1, 2, 3, 4], df.columns.toList(), true), [1, 3, 2, 4, 0]);
    expectArray(sortRows([0, 1, 2, 3, 4], df.columns.toList(), false), [0, 2, 4, 1, 3]);
  });
});
