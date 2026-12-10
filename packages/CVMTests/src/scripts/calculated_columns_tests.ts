import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {category, test, expect, expectExceptionAsync, waitUntil} from '@datagrok-libraries/test/src/test';

const languages = ['Python', 'R', 'NodeJS', 'Octave', 'Julia'];
const RECALC_TIMEOUT = 60000;

/** The script fails on the first row, where x is 0, and returns x + 1 on the others. */
const table = () => DG.DataFrame.fromCsv('x\n0\n3\n6');

for (const lang of languages) {
  const formula = `CVMTests:${lang}CalcColumnException(\${x})`;

  category(`Scripts: ${lang} calculated columns`, () => {
    test('A failed row stays empty, and is recalculated', async () => {
      const df = table();
      const col = await df.columns.addNewCalculated('y', formula, {type: 'int'});
      expect(col.isNone(0), true);
      expect(col.get(1), 4);
      expect(col.get(2), 7);

      df.col('x')!.set(0, 15);
      await waitUntil(() => col.get(0) === 16,
        () => `the row that stopped failing should be 16, got ${col.get(0)}`, RECALC_TIMEOUT);
      df.col('x')!.set(1, 0);
      await waitUntil(() => col.isNone(1),
        () => `the row that started failing should be empty, got ${col.get(1)}`, RECALC_TIMEOUT);
    }, {timeout: 300000});

    test('A failed row holds the error value, and its message is in the error column', async () => {
      const df = table();
      const col = await df.columns.addNewCalculated('y', formula,
        {type: 'int', onError: {mode: 'value', value: -1, errorColumn: 'y errors'}});
      const errors = df.col('y errors');
      expect(errors !== null, true);
      expect(col.get(0), -1);
      expect(col.get(1), 4);
      expect(`${errors!.get(0)}`.includes('exception'), true);
      expect(errors!.isNone(1), true);

      df.col('x')!.set(1, 0);
      await waitUntil(() => col.get(1) === -1 && `${errors!.get(1)}`.includes('exception'),
        () => `the row that started failing should be -1 with a message, got ${col.get(1)}, '${errors!.get(1)}'`,
        RECALC_TIMEOUT);
      df.col('x')!.set(0, 15);
      await waitUntil(() => col.get(0) === 16 && errors!.isNone(0),
        () => `the row that stopped failing should be 16 with no message, got ${col.get(0)}, '${errors!.get(0)}'`,
        RECALC_TIMEOUT);
    }, {timeout: 300000});

    test('Stop on error rejects on the first failed row and adds no column', async () => {
      const df = table();
      await expectExceptionAsync(async () => {
        await df.columns.addNewCalculated('y', formula, {type: 'int', onError: {mode: 'stop'}});
      });
      expect(df.columns.names().join(','), 'x');
    }, {timeout: 300000});
  });
}

category('Scripts: NodeJS kernels', () => {
  test('A failed script leaves its kernel to the next call', async () => {
    const pid = () => grok.functions.call('CVMTests:NodeJSKernelPid', {fail: false});
    const before = await pid();
    let error = '';
    try {
      await grok.functions.call('CVMTests:NodeJSKernelPid', {fail: true});
    } catch (e: any) {
      error = String(e?.message ?? e);
    }
    expect(error.includes('exception'), true);
    expect(await pid(), before);
  }, {timeout: 300000});
});
