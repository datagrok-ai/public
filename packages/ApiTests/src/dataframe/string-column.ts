import * as DG from 'datagrok-api/dg';
import {category, expect, expectArray, test} from '@datagrok-libraries/test/src/test';

function expectAgreesWithCategories(col: DG.StringColumn): void {
  const categories = col.getCategories();
  expectArray(categories, col.categories);
  expect(col.categoryCount, categories.length);
  for (let i = 0; i < categories.length; i++) {
    expect(col.getCategory(i), categories[i]);
    expect(col.getCategoryIndex(categories[i]), i);
  }
}

category('DataFrame: StringColumn', () => {
  test('string columns are StringColumns', async () => {
    const fromStrings = DG.Column.fromStrings('s', ['b', 'a']);
    const df = DG.DataFrame.fromColumns([fromStrings, DG.Column.fromFloat32Array('f', Float32Array.from([1, 2]))]);
    const columns: [string, DG.Column][] = [
      ['fromStrings', fromStrings],
      ['string', DG.Column.string('s', 3)],
      ['df.col', df.col('s')!],
      ['df.columns.byName', df.columns.byName('s')],
      ['df.columns iterated', df.columns.toList().find((c) => c.name === 's')!],
      ['clone', fromStrings.clone()],
    ];
    for (const [source, col] of columns) {
      expect(col instanceof DG.StringColumn, true, `${source}: not a StringColumn`);
      expect(col instanceof DG.Column, true, `${source}: not a Column`);
    }
    expect(df.col('f') instanceof DG.StringColumn, false);
    expect(df.col('f') instanceof DG.Column, true);
  });

  test('getCategory, categoryCount and getCategoryIndex agree with getCategories', async () => {
    const col = DG.Column.fromStrings('s', ['banana', '', 'apple', 'cherry', 'banana']) as DG.StringColumn;
    expectArray(col.getCategories(), ['apple', 'banana', 'cherry', '']);
    expectAgreesWithCategories(col);
    expect(col.getCategoryIndex(''), 3);
    expect(col.getCategoryIndex('apricot'), -1);
    expect(col.getCategoryIndex('a'), -1);
    expect(col.getCategoryIndex('zebra'), -1);
    expect(col.getCategory(col.getRawData()[2]), 'apple');
  });

  test('empty column has only the empty category', async () => {
    const col = DG.Column.string('s', 3);
    expectArray(col.getCategories(), ['']);
    expectAgreesWithCategories(col);
    expect(col.getCategoryIndex('x'), -1);
  });

  test('getCategoryIndex on many categories', async () => {
    const values = Array.from({length: 1000}, (_, i) => `v${(i * 7919) % 1000}`);
    const col = DG.Column.fromStrings('s', values) as DG.StringColumn;
    expect(col.categoryCount, 1000);
    expectAgreesWithCategories(col);
    expect(col.getCategoryIndex('v1000'), -1);
    expect(col.getCategoryIndex(''), col.getCategories().indexOf(''));
  });
});
