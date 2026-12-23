import * as DG from 'datagrok-api/dg';
import {category, expect, test} from '@datagrok-libraries/test/src/test';

category('Detector', () => {
  test('SingleEmptyCategory', async () => {
    const df: DG.DataFrame = DG.DataFrame.fromObjects([
      {col1: null},
      {col1: null},
      {col1: null},
      {col1: null},
      {col1: null},
    ])!;
    const col: DG.Column = df.col('col1')!;
    const res: boolean = DG.Detector.sampleCategories(col, (v) => false, 1);
    if (res)
      throw new Error('DG.Detector.sampleCategories() always returns true on single empty category.');
  });

  const strings = (values: string[]) => DG.Column.fromStrings('col1', values);
  const numbered = (n: number) => strings([...Array(n).keys()].map((i) => `v${String(i).padStart(6, '0')}`));

  test('Checks only the sampled categories', async () => {
    const seen: string[] = [];
    expect(DG.Detector.sampleCategories(numbered(1000), (s) => seen.push(s) > 0, 1, 10), true);
    expect(seen.length, 10);
    expect(seen[0], 'v000000');
    expect(seen[9], 'v000900');
  });

  test('Stops at the first failure over the ratio', async () => {
    let checks = 0;
    const fail = () => ++checks < 0;
    expect(DG.Detector.sampleCategories(numbered(1000), fail, 1, 10), false);
    expect(checks, 1);
    expect(DG.Detector.sampleCategories(numbered(1000), fail, 1, 10, 0.5), false);
    expect(checks, 7);
  });

  test('Short values are not checks', async () => {
    const isLong = (s: string) => s.length > 3;
    expect(DG.Detector.sampleCategories(strings(['a', 'long one', '']), isLong, 1, 10, 1, 2), true);
    expect(DG.Detector.sampleCategories(strings(['a', 'b', '']), () => true, 1, 10, 1, 2), false);
    expect(DG.Detector.sampleCategories(strings(['a', 'b']), () => true, 3), false);
  });
});
