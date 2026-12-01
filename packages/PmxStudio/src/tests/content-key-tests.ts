import * as DG from 'datagrok-api/dg';
import {category, expect, test} from '@datagrok-libraries/test/src/test';

import {contentKey} from '../utils/ui';
import {remembered} from '../analyze/analyze';
import {DEFAULT_CORRECTION} from '../engine/engine';
import {analysisKept} from '../data/study-file';

/** A study-like table: every column type the views compare (QA dev 0.1.3: 200k rows compared as text). */
function table(volumes: number[], groups = ['V', 'V', 'T'], flags = [true, false, true]): DG.DataFrame {
  return DG.DataFrame.fromColumns([
    DG.Column.fromStrings('group', groups),
    DG.Column.fromFloat64Array('volume', Float64Array.from(volumes)),
    DG.Column.fromInt32Array('day', Int32Array.from([0, 2, 4])),
    DG.Column.fromList(DG.COLUMN_TYPE.BOOL, 'flag', flags),
  ]);
}

category('Content keys', () => {
  test('the same content gives the same key, any change another', async () => {
    const key = contentKey(table([100, 150.5, 90]));
    expect(contentKey(table([100, 150.5, 90])), key, 'two tables with the same values');
    expect(contentKey(table([100, 150.5, 91])) === key, false, 'a volume changed');
    expect(contentKey(table([100, 150.5, 90], ['V', 'T', 'T'])) === key, false, 'a group changed');
    expect(contentKey(table([100, 150.5, 90], ['V', 'V', 'T'], [true, true, true])) === key, false,
      'a flag changed');
    const longer = table([100, 150.5, 90]);
    longer.rows.addNew();
    expect(contentKey(longer) === key, false, 'a row added');
    const renamed = table([100, 150.5, 90]);
    renamed.col('volume')!.name = 'vol';
    expect(contentKey(renamed) === key, false, 'a column renamed');
  });

  test('remembered: a study\'s columns as hashes, one call for the same content', async () => {
    let calls = 0;
    const f = remembered(async (_: {day: Float64Array, animal: string[]}) => ++calls);
    const animals = Array.from({length: 300}, (_, i) => `A-${i}`);
    const at = (days: number[], names = animals) => f({day: Float64Array.from(days), animal: names});
    await at([0, 2, 4]);
    await at([0, 2, 4]);
    expect(calls, 1, 'the same columns: the call remembered');
    await at([0, 2, 5]);
    expect(calls, 2, 'a day changed: called again');
    await at([0, 2, 4], animals.map((a, i) => i === 299 ? 'A-x' : a));
    expect(calls, 3, 'one animal of 300 changed: called again');
    // (an element's end counts: the same characters split otherwise are other names)
    const split = animals.map((a, i) => i === 0 ? 'A-0A' : i === 1 ? '-1' : a);
    await at([0, 2, 4], split);
    expect(calls, 4, 'names split otherwise: called again');
  });
});

category('Default method (0.1.4)', () => {
  test('new studies default to Dunnett-Welch; one saved before 0.1.4 with no method keeps Bonferroni', async () => {
    expect(DEFAULT_CORRECTION, 'dunnett-welch');
    const app = (v: string) => ({provenance: {app: v}});
    expect(analysisKept({...app('0.1.3')}).correction, 'bonferroni', 'saved by 0.1.3, no method');
    expect(analysisKept({}).correction, 'bonferroni', 'no provenance: older still');
    expect(analysisKept({...app('0.1.3'), analysis: {correction: 'holm'}}).correction, 'holm', 'its own kept');
    // (expect(x, undefined) cannot be used: the test library's expected defaults to true)
    expect(analysisKept({...app('0.1.3'), plan: {inputs: {correction: 'none'}} as any}).correction === undefined, true,
      'its plan\'s method applies (the form reads the plan)');
    expect(analysisKept({...app('0.1.4')}).correction === undefined, true, 'saved by 0.1.4: the default of today');
    expect(analysisKept({...app('0.2.0')}).correction === undefined, true);
  });
});
