import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';
import {setGroups, getGroups, GroupAssignment, seedAnnotationDialogInputs,
  setOrganism, getOrganism, applyAnnotation, reportConditions} from '../analysis/experiment-setup';
import {medianNormalize, quantileNormalize, vsnNormalize} from '../analysis/normalization';
import {imputeMinProb, imputeKnn, imputeZero, imputeMean, imputeMedian} from '../analysis/imputation';
import {runDifferentialExpression, getDefaultComparison}
  from '../analysis/differential-expression';
import {SEMTYPE} from '../utils/proteomics-types';
import {floatRaw} from '../utils/raw-buffers';

/** Build a test DataFrame with protein IDs and intensity columns for two groups. */
function makeTestDf(
  nProteins: number,
  group1Names: string[],
  group2Names: string[],
  group1Values?: number[][],
  group2Values?: number[][],
): DG.DataFrame {
  const cols: DG.Column[] = [];
  cols.push(DG.Column.fromStrings('Protein ID',
    Array.from({length: nProteins}, (_, i) => `P${i}`)));

  const allNames = [...group1Names, ...group2Names];
  const allValues = group1Values && group2Values ?
    [...group1Values, ...group2Values] : undefined;

  for (let c = 0; c < allNames.length; c++) {
    const values = new Float32Array(nProteins);
    if (allValues && allValues[c]) {
      for (let r = 0; r < nProteins; r++)
        values[r] = allValues[c][r];
    }
    const col = DG.Column.fromFloat32Array(allNames[c], values);
    col.semType = SEMTYPE.INTENSITY;
    cols.push(col);
  }
  return DG.DataFrame.fromColumns(cols);
}

// ── Experiment Setup ────────────────────────────────────────────────

category('Experiment Setup', () => {
  test('setGroups persists group assignments as tag', async () => {
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0']),
      DG.Column.fromFloat32Array('s1', new Float32Array([1])),
    ]);
    const groups: GroupAssignment = {
      group1: {name: 'Control', columns: ['s1']},
      group2: {name: 'Treatment', columns: ['s2']},
    };
    setGroups(df, groups);
    const raw = df.getTag('proteomics.groups');
    expect(raw !== null && raw !== '', true);
    const parsed = JSON.parse(raw!);
    expect(parsed.group1.name, 'Control');
    expect(parsed.group2.name, 'Treatment');
  });

  test('getGroups returns null for untagged DataFrame', async () => {
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0']),
    ]);
    const result = getGroups(df);
    expect(result, null);
  });

  test('getOrganism returns undefined until set, then round-trips the code', async () => {
    const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('id', ['P0'])]);
    expect(getOrganism(df) === undefined, true);
    setOrganism(df, 'rnorvegicus');
    expect(getOrganism(df), 'rnorvegicus');
  });

  test('applyAnnotation persists the organism alongside the groups', async () => {
    const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('id', ['P0'])]);
    applyAnnotation(df, {
      group1: {name: 'Control', columns: ['s1', 's2']},
      group2: {name: 'Treatment', columns: ['s3', 's4']},
      organism: 'rnorvegicus',
    });
    expect(getOrganism(df), 'rnorvegicus');
    expect(getGroups(df)!.group1.name, 'Control');
    // Organism is optional — omitting it leaves the tag untouched.
    const df2 = DG.DataFrame.fromColumns([DG.Column.fromStrings('id', ['P0'])]);
    applyAnnotation(df2, {
      group1: {name: 'A', columns: ['s1']},
      group2: {name: 'B', columns: ['s2']},
    });
    expect(getOrganism(df2) === undefined, true);
  });

  test('getGroups round-trips GroupAssignment correctly', async () => {
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0']),
    ]);
    const groups: GroupAssignment = {
      group1: {name: 'Control', columns: ['s1', 's2', 's3']},
      group2: {name: 'Treatment', columns: ['s4', 's5', 's6']},
    };
    setGroups(df, groups);
    const retrieved = getGroups(df);
    expect(retrieved !== null, true);
    expect(retrieved!.group1.name, 'Control');
    expect(retrieved!.group2.name, 'Treatment');
    expect(retrieved!.group1.columns.length, 3);
    expect(retrieved!.group2.columns.length, 3);
    expect(retrieved!.group1.columns[0], 's1');
    expect(retrieved!.group2.columns[2], 's6');
  });

  test('seedAnnotationDialogInputs returns Control/Treatment defaults when no tag', async () => {
    const df = makeTestDf(3, ['s1', 's2'], ['s3', 's4']);
    const seed = seedAnnotationDialogInputs(df, ['s1', 's2', 's3', 's4']);
    expect(seed.group1Name, 'Control');
    expect(seed.group2Name, 'Treatment');
    expect(seed.group1Cols.length, 0);
    expect(seed.group2Cols.length, 0);
  });

  test('seedAnnotationDialogInputs reads names + columns from existing groups', async () => {
    const df = makeTestDf(3, ['s1', 's2'], ['s3', 's4']);
    setGroups(df, {
      group1: {name: 'DMD', columns: ['s1', 's2']},
      group2: {name: 'WT', columns: ['s3', 's4']},
    });
    const seed = seedAnnotationDialogInputs(df, ['s1', 's2', 's3', 's4']);
    expect(seed.group1Name, 'DMD');
    expect(seed.group2Name, 'WT');
    expect(seed.group1Cols.length, 2);
    expect(seed.group2Cols.length, 2);
    expect(seed.group1Cols[0].name, 's1');
    expect(seed.group2Cols[1].name, 's4');
  });

  test('seedAnnotationDialogInputs drops column refs not in the DataFrame', async () => {
    const df = makeTestDf(3, ['s1', 's2'], ['s3', 's4']);
    setGroups(df, {
      group1: {name: 'DMD', columns: ['s1', 'gone', 's2']},
      group2: {name: 'WT', columns: ['also-gone', 's3', 's4']},
    });
    const seed = seedAnnotationDialogInputs(df, ['s1', 's2', 's3', 's4']);
    expect(seed.group1Cols.length, 2);
    expect(seed.group2Cols.length, 2);
    expect(seed.group1Cols.map((c) => c.name).join(','), 's1,s2');
    expect(seed.group2Cols.map((c) => c.name).join(','), 's3,s4');
  });

  test('seedAnnotationDialogInputs drops column refs not in available list', async () => {
    const df = makeTestDf(3, ['s1', 's2'], ['s3', 's4']);
    setGroups(df, {
      group1: {name: 'A', columns: ['s1', 's2']},
      group2: {name: 'B', columns: ['s3', 's4']},
    });
    const seed = seedAnnotationDialogInputs(df, ['s1', 's3']);
    expect(seed.group1Cols.length, 1);
    expect(seed.group2Cols.length, 1);
    expect(seed.group1Cols[0].name, 's1');
    expect(seed.group2Cols[0].name, 's3');
  });

  test('reportConditions groups a Report\'s runs by condition, and nothing else', async () => {
    const cols = ['log2(A6-EHT_1)', 'log2(V2_EHT_1)', 'log2(A6-EHT_2)', 'log2(V2_EHT_2)', 'log2(2D_1)'];
    const df = makeTestDf(3, cols, []);
    expect(reportConditions(df, cols).size, 0);
    df.setTag('proteomics.source', 'spectronaut');
    const conditions = reportConditions(df, cols);
    expect(JSON.stringify([...conditions]), JSON.stringify([
      ['A6-EHT', ['log2(A6-EHT_1)', 'log2(A6-EHT_2)']],
      ['V2_EHT', ['log2(V2_EHT_1)', 'log2(V2_EHT_2)']],
      ['2D', ['log2(2D_1)']],
    ]));
  });

  test('seedAnnotationDialogInputs falls back to defaults when stored names are empty', async () => {
    const df = makeTestDf(3, ['s1', 's2'], ['s3', 's4']);
    setGroups(df, {
      group1: {name: '', columns: ['s1', 's2']},
      group2: {name: '', columns: ['s3', 's4']},
    });
    const seed = seedAnnotationDialogInputs(df, ['s1', 's2', 's3', 's4']);
    expect(seed.group1Name, 'Control');
    expect(seed.group2Name, 'Treatment');
  });
});

// ── Normalization ───────────────────────────────────────────────────

category('Normalization', () => {
  test('median normalization shifts column medians to zero', async () => {
    const col = DG.Column.fromFloat32Array('intensity', new Float32Array([2, 4, 6, 8, 10]));
    col.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2', 'P3', 'P4']),
      col,
    ]);
    // Median of [2,4,6,8,10] is 6
    medianNormalize(df, ['intensity']);
    const c = df.col('intensity')!;
    // Values should be shifted by -6: [-4, -2, 0, 2, 4]
    expect(Math.abs(c.get(0) - (-4)) < 0.01, true);
    expect(Math.abs(c.get(1) - (-2)) < 0.01, true);
    expect(Math.abs(c.get(2) - 0) < 0.01, true);
    expect(Math.abs(c.get(3) - 2) < 0.01, true);
    expect(Math.abs(c.get(4) - 4) < 0.01, true);
  });

  test('median normalization skips null values', async () => {
    // 5 values: [2, null, 6, 8, null] -- non-null median of [2,6,8] = 6
    const col = DG.Column.fromFloat32Array('intensity',
      new Float32Array([2, DG.FLOAT_NULL, 6, 8, DG.FLOAT_NULL]));
    col.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2', 'P3', 'P4']),
      col,
    ]);
    medianNormalize(df, ['intensity']);
    const c = df.col('intensity')!;
    // Nulls should remain null
    expect(c.isNone(1), true);
    expect(c.isNone(4), true);
    // Non-null values shifted by -median
    expect(!c.isNone(0), true);
    expect(!c.isNone(2), true);
    expect(!c.isNone(3), true);
  });

  test('normalization sets proteomics.normalized tag', async () => {
    const col = DG.Column.fromFloat32Array('intensity', new Float32Array([1, 2, 3]));
    col.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2']),
      col,
    ]);
    medianNormalize(df, ['intensity']);
    expect(df.getTag('proteomics.normalized'), 'true');
  });

  test('quantile normalization aligns column distributions', async () => {
    // Three columns with different distributions -- after quantile norm, sorted non-null values should match
    const c1 = DG.Column.fromFloat32Array('s1', new Float32Array([5, 2, 3, 6]));
    const c2 = DG.Column.fromFloat32Array('s2', new Float32Array([4, 14, 8, 2]));
    const c3 = DG.Column.fromFloat32Array('s3', new Float32Array([3, 1, 9, 7]));
    c1.semType = SEMTYPE.INTENSITY;
    c2.semType = SEMTYPE.INTENSITY;
    c3.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2', 'P3']),
      c1, c2, c3,
    ]);
    quantileNormalize(df, ['s1', 's2', 's3']);
    // After quantile normalization, sorted values across columns should be the same
    const vals1 = [df.col('s1')!.get(0), df.col('s1')!.get(1), df.col('s1')!.get(2), df.col('s1')!.get(3)];
    const vals2 = [df.col('s2')!.get(0), df.col('s2')!.get(1), df.col('s2')!.get(2), df.col('s2')!.get(3)];
    const vals3 = [df.col('s3')!.get(0), df.col('s3')!.get(1), df.col('s3')!.get(2), df.col('s3')!.get(3)];
    vals1.sort((a, b) => a - b);
    vals2.sort((a, b) => a - b);
    vals3.sort((a, b) => a - b);
    for (let i = 0; i < 4; i++) {
      expect(Math.abs(vals1[i] - vals2[i]) < 0.01, true);
      expect(Math.abs(vals1[i] - vals3[i]) < 0.01, true);
    }
  });

  test('quantile normalization preserves null values', async () => {
    const c1 = DG.Column.fromFloat32Array('s1', new Float32Array([5, DG.FLOAT_NULL, 3, 6]));
    const c2 = DG.Column.fromFloat32Array('s2', new Float32Array([4, 14, 8, DG.FLOAT_NULL]));
    c1.semType = SEMTYPE.INTENSITY;
    c2.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2', 'P3']),
      c1, c2,
    ]);
    quantileNormalize(df, ['s1', 's2']);
    expect(df.col('s1')!.isNone(1), true);
    expect(df.col('s2')!.isNone(3), true);
    // Non-null values should still be present
    expect(!df.col('s1')!.isNone(0), true);
    expect(!df.col('s2')!.isNone(0), true);
  });

  test('quantile normalization sets proteomics.normalized tag', async () => {
    const c1 = DG.Column.fromFloat32Array('s1', new Float32Array([1, 2, 3]));
    const c2 = DG.Column.fromFloat32Array('s2', new Float32Array([4, 5, 6]));
    c1.semType = SEMTYPE.INTENSITY;
    c2.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2']),
      c1, c2,
    ]);
    quantileNormalize(df, ['s1', 's2']);
    expect(df.getTag('proteomics.normalized'), 'true');
  });

  test('quantile normalization with < 2 columns returns without error', async () => {
    const c1 = DG.Column.fromFloat32Array('s1', new Float32Array([1, 2, 3]));
    c1.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2']),
      c1,
    ]);
    // Should not throw
    quantileNormalize(df, ['s1']);
    // Values should be unchanged
    expect(Math.abs(df.col('s1')!.get(0) - 1) < 0.01, true);
  });

  test('quantile normalization is NaN/Infinity-safe when the fullest column has < 2 values', async () => {
    // maxValid < 2 → the rank interpolation would divide by (maxValid - 1) = 0.
    // The guard must bail out, leaving the few observed values untouched (no NaN).
    const c1 = DG.Column.fromFloat32Array('s1', new Float32Array([5, DG.FLOAT_NULL, DG.FLOAT_NULL]));
    const c2 = DG.Column.fromFloat32Array('s2', new Float32Array([DG.FLOAT_NULL, 8, DG.FLOAT_NULL]));
    c1.semType = SEMTYPE.INTENSITY;
    c2.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2']),
      c1, c2,
    ]);
    quantileNormalize(df, ['s1', 's2']);
    // No NaN/Infinity; nulls preserved; the lone observed values survive.
    expect(Number.isFinite(df.col('s1')!.get(0)), true);
    expect(Number.isFinite(df.col('s2')!.get(1)), true);
    expect(df.col('s1')!.isNone(1), true);
    expect(df.col('s2')!.isNone(0), true);
  });

  test('quantile normalization tolerates a single-value column next to a full one', async () => {
    // s2 has exactly one observed value: without the length < 2 guards, its
    // per-column rank division (n - 1) = 0 would write NaN into that cell.
    const c1 = DG.Column.fromFloat32Array('s1', new Float32Array([5, 3, 6, 2]));
    const c2 = DG.Column.fromFloat32Array('s2',
      new Float32Array([8, DG.FLOAT_NULL, DG.FLOAT_NULL, DG.FLOAT_NULL]));
    c1.semType = SEMTYPE.INTENSITY;
    c2.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2', 'P3']),
      c1, c2,
    ]);
    quantileNormalize(df, ['s1', 's2']);
    // s1 fully normalized without NaN; s2's single value preserved, nulls intact.
    for (let i = 0; i < 4; i++)
      expect(Number.isFinite(df.col('s1')!.get(i)), true);
    expect(Number.isFinite(df.col('s2')!.get(0)), true);
    expect(Math.abs(df.col('s2')!.get(0) - 8) < 0.01, true);
    expect(df.col('s2')!.isNone(1), true);
  });

  test('vsnNormalize replaces the log2 columns with vsn glog2 and keeps missing values missing', async () => {
    // 300 proteins, 4 samples; sample k is scaled by 2^k, which vsn's per-sample calibration removes.
    const n = 300;
    let seed = 1;
    const rand = (): number => (seed = (seed * 16807) % 2147483647) / 2147483647;
    const base = Array.from({length: n}, () => Math.pow(2, 10 + 10 * rand()));
    const cols: DG.Column[] = [];
    const names: string[] = [];
    for (let k = 0; k < 4; k++) {
      const raw = Float32Array.from(base, (b, i) => k === 0 && i === 0 ? 0 : b * Math.pow(2, k) * (0.9 + 0.2 * rand()));
      cols.push(DG.Column.fromFloat32Array(`s${k}`, raw));
      const log2 = DG.Column.fromFloat32Array(`log2(s${k})`, raw.map((v) => v > 0 ? Math.log2(v) : DG.FLOAT_NULL));
      log2.semType = SEMTYPE.INTENSITY;
      cols.push(log2);
      names.push(`log2(s${k})`);
    }
    const df = DG.DataFrame.fromColumns(cols);
    await vsnNormalize(df, names);
    expect(df.getTag('proteomics.normalized'), 'true');
    expect(df.col('log2(s0)')!.isNone(0), true);
    const median = (name: string): number => {
      const v = Array.from(df.col(name)!.getRawData() as Float32Array)
        .filter((x) => x !== DG.FLOAT_NULL).sort((a, b) => a - b);
      return v[v.length >> 1];
    };
    // Before vsn the medians are 3 log2 units apart; after it, within a fraction of one.
    expect(Math.abs(median('log2(s3)') - median('log2(s0)')) < 0.3, true);
  });

  test('vsnNormalize falls back to quantile when vsn cannot fit', async () => {
    // Two proteins are far too few for vsn's fit.
    const c1 = DG.Column.fromFloat32Array('log2(s1)', new Float32Array([5, 2]));
    const c2 = DG.Column.fromFloat32Array('log2(s2)', new Float32Array([4, 14]));
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromFloat32Array('s1', new Float32Array([32, 4])),
      DG.Column.fromFloat32Array('s2', new Float32Array([16, 16384])),
      c1, c2,
    ]);
    await vsnNormalize(df, ['log2(s1)', 'log2(s2)']);
    expect(df.getTag('proteomics.normalized'), 'true');
    // Quantile normalization leaves both columns with identical sorted values.
    const sorted1 = Array.from(df.col('log2(s1)')!.getRawData() as Float32Array).sort((a, b) => a - b);
    const sorted2 = Array.from(df.col('log2(s2)')!.getRawData() as Float32Array).sort((a, b) => a - b);
    expect(sorted1.every((v, i) => Math.abs(v - sorted2[i]) < 1e-6), true);
  });
});

// ── Imputation ──────────────────────────────────────────────────────

category('Imputation', () => {
  test('MinProb imputation fills all NaN values', async () => {
    const values = new Float32Array([10, DG.FLOAT_NULL, 14, DG.FLOAT_NULL, 12]);
    const col = DG.Column.fromFloat32Array('intensity', values);
    col.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2', 'P3', 'P4']),
      col,
    ]);
    imputeMinProb(df, ['intensity']);
    const c = df.col('intensity')!;
    for (let i = 0; i < c.length; i++)
      expect(c.isNone(i), false);
  });

  test('imputed values are below the observed mean', async () => {
    // Known values: [10, 12, 14, 16] mean=13, with nulls to impute
    const values = new Float32Array([10, 12, 14, 16, DG.FLOAT_NULL, DG.FLOAT_NULL]);
    const col = DG.Column.fromFloat32Array('intensity', values);
    col.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2', 'P3', 'P4', 'P5']),
      col,
    ]);
    const observedMean = 13; // (10+12+14+16)/4
    imputeMinProb(df, ['intensity'], 1.8, 0.3);
    const c = df.col('intensity')!;
    // Imputed values (indices 4 and 5) should be well below the observed mean
    expect(c.get(4) < observedMean, true);
    expect(c.get(5) < observedMean, true);
  });

  test('imputation sets proteomics.imputed tag', async () => {
    const col = DG.Column.fromFloat32Array('intensity',
      new Float32Array([1, DG.FLOAT_NULL, 3]));
    col.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2']),
      col,
    ]);
    imputeMinProb(df, ['intensity']);
    expect(df.getTag('proteomics.imputed'), 'true');
  });

  test('kNN imputation fills missing values using nearest neighbors', async () => {
    // 5 rows, 3 columns. Row 2 (P2) has missing col s2.
    // P0: [10, 20, 30], P1: [11, 21, 31], P3: [12, 22, 32], P4: [100, 200, 300]
    // P2: [10.5, null, 30.5] -- nearest neighbors are P0, P1, P3 (not P4)
    // Expected imputed s2 for P2: average of neighbors' s2 values ~ (20+21+22)/3 = 21
    const c1 = DG.Column.fromFloat32Array('s1', new Float32Array([10, 11, 10.5, 12, 100]));
    const c2 = DG.Column.fromFloat32Array('s2', new Float32Array([20, 21, DG.FLOAT_NULL, 22, 200]));
    const c3 = DG.Column.fromFloat32Array('s3', new Float32Array([30, 31, 30.5, 32, 300]));
    c1.semType = SEMTYPE.INTENSITY;
    c2.semType = SEMTYPE.INTENSITY;
    c3.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2', 'P3', 'P4']),
      c1, c2, c3,
    ]);
    const count = await imputeKnn(df, ['s1', 's2', 's3'], 3);
    expect(count, 1);
    // The imputed value should be close to 21 (average of 3 nearest neighbors' s2 values)
    const imputed = df.col('s2')!.get(2);
    expect(Math.abs(imputed - 21) < 1, true);
  });

  test('kNN imputation falls back to column mean when no neighbors have values', async () => {
    // All rows missing in s2 except row 0
    // Row 1 and 2 are missing s2, and row 0 has it
    const c1 = DG.Column.fromFloat32Array('s1', new Float32Array([10, DG.FLOAT_NULL, DG.FLOAT_NULL]));
    const c2 = DG.Column.fromFloat32Array('s2', new Float32Array([20, DG.FLOAT_NULL, DG.FLOAT_NULL]));
    c1.semType = SEMTYPE.INTENSITY;
    c2.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2']),
      c1, c2,
    ]);
    const count = await imputeKnn(df, ['s1', 's2'], 10);
    // Should have imputed 4 values (rows 1 and 2, both columns)
    // Row 1 and 2 are all-missing, so they should get column means
    expect(count >= 2, true);
  });

  test('kNN imputation matches the sort-every-row reference on random data with ties', async () => {
    // The reference is the original algorithm: distances to every row, stable sort, first k.
    let seed = 11;
    const rnd = (): number => (seed = (seed * 16807) % 2147483647) / 2147483647;
    const nRows = 120;
    const nCols = 6;
    const k = 5;
    const data: number[][] = [];
    for (let c = 0; c < nCols; c++) {
      // Rounded values make equal distances common, so tie order is exercised.
      data.push(Array.from({length: nRows}, () => rnd() < 0.2 ? NaN : Math.round(rnd() * 4)));
    }
    const ref = data.map((col) => col.slice());
    const miss = (r: number, c: number): boolean => Number.isNaN(data[c][r]);
    const means = data.map((col) => {
      const v = col.filter((x) => !Number.isNaN(x));
      return v.length ? v.reduce((a, b) => a + b, 0) / v.length : NaN;
    });
    for (let r = 0; r < nRows; r++) {
      if (!data.some((_, c) => miss(r, c))) continue;
      if (data.every((_, c) => miss(r, c))) {
        for (let c = 0; c < nCols; c++) if (isFinite(means[c])) ref[c][r] = means[c];
        continue;
      }
      const d: {row: number; dist: number}[] = [];
      for (let o = 0; o < nRows; o++) {
        if (o === r) continue;
        let s2 = 0;
        let n = 0;
        for (let c = 0; c < nCols; c++)
          if (!miss(r, c) && !miss(o, c)) {s2 += (data[c][r] - data[c][o]) ** 2; n++;}

        if (n > 0) d.push({row: o, dist: Math.sqrt(s2 / n)});
      }
      d.sort((a, b) => a.dist - b.dist);
      const nb = d.slice(0, k);
      for (let c = 0; c < nCols; c++) {
        if (!miss(r, c)) continue;
        const vals = nb.filter((x) => !miss(x.row, c)).map((x) => data[c][x.row]);
        const v = vals.length ? vals.reduce((a, b) => a + b, 0) / vals.length : means[c];
        if (isFinite(v)) ref[c][r] = v;
      }
    }
    const df = DG.DataFrame.fromColumns(data.map((col, c) => DG.Column.fromFloat32Array(`s${c}`,
      Float32Array.from(col, (x) => Number.isNaN(x) ? DG.FLOAT_NULL : x))));
    await imputeKnn(df, data.map((_, c) => `s${c}`), k);
    let mismatches = 0;
    for (let c = 0; c < nCols; c++) {
      const got = df.col(`s${c}`)!.getRawData() as Float32Array;
      for (let r = 0; r < nRows; r++)
        if (Math.abs(got[r] - Math.fround(ref[c][r])) > 1e-5) mismatches++;
    }
    expect(mismatches, 0);
  });

  test('kNN imputation returns correct count and sets tag', async () => {
    const c1 = DG.Column.fromFloat32Array('s1', new Float32Array([1, 2, DG.FLOAT_NULL, 4]));
    const c2 = DG.Column.fromFloat32Array('s2', new Float32Array([5, DG.FLOAT_NULL, 7, 8]));
    c1.semType = SEMTYPE.INTENSITY;
    c2.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2', 'P3']),
      c1, c2,
    ]);
    const count = await imputeKnn(df, ['s1', 's2'], 3);
    expect(count, 2);
    expect(df.getTag('proteomics.imputed'), 'true');
    // All values should be filled
    for (let i = 0; i < 4; i++) {
      expect(df.col('s1')!.isNone(i), false);
      expect(df.col('s2')!.isNone(i), false);
    }
  });

  test('imputeZero replaces all nulls with 0', async () => {
    const c1 = DG.Column.fromFloat32Array('s1', new Float32Array([1, DG.FLOAT_NULL, 3, DG.FLOAT_NULL]));
    c1.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2', 'P3']),
      c1,
    ]);
    const count = imputeZero(df, ['s1']);
    expect(count, 2);
    expect(Math.abs(df.col('s1')!.get(1) - 0) < 0.01, true);
    expect(Math.abs(df.col('s1')!.get(3) - 0) < 0.01, true);
    expect(df.getTag('proteomics.imputed'), 'true');
  });

  test('imputeMean replaces all nulls with column mean', async () => {
    // Values: [2, null, 6, null] -- mean of non-null = (2+6)/2 = 4
    const c1 = DG.Column.fromFloat32Array('s1', new Float32Array([2, DG.FLOAT_NULL, 6, DG.FLOAT_NULL]));
    c1.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2', 'P3']),
      c1,
    ]);
    const count = imputeMean(df, ['s1']);
    expect(count, 2);
    expect(Math.abs(df.col('s1')!.get(1) - 4) < 0.01, true);
    expect(Math.abs(df.col('s1')!.get(3) - 4) < 0.01, true);
    expect(df.getTag('proteomics.imputed'), 'true');
  });

  test('imputeMedian replaces all nulls with column median', async () => {
    // Values: [2, null, 6, 10, null] -- median of [2,6,10] = 6
    const c1 = DG.Column.fromFloat32Array('s1', new Float32Array([2, DG.FLOAT_NULL, 6, 10, DG.FLOAT_NULL]));
    c1.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', ['P0', 'P1', 'P2', 'P3', 'P4']),
      c1,
    ]);
    const count = imputeMedian(df, ['s1']);
    expect(count, 2);
    expect(Math.abs(df.col('s1')!.get(1) - 6) < 0.01, true);
    expect(Math.abs(df.col('s1')!.get(4) - 6) < 0.01, true);
    expect(df.getTag('proteomics.imputed'), 'true');
  });

  test('MinProb imputation never yields NaN or Infinity', async () => {
    // Box-Muller draws u1 in (0, 1]; were it ever 0, log(0) = -Infinity would
    // poison an imputed cell. Impute a large column so randomNormal runs many
    // hundreds of times, and assert every filled value is finite.
    const n = 2000;
    const values = new Float32Array(n);
    for (let i = 0; i < n; i++)
      values[i] = (i % 2 === 0) ? DG.FLOAT_NULL : (10 + (i % 7));
    const col = DG.Column.fromFloat32Array('intensity', values);
    col.semType = SEMTYPE.INTENSITY;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('id', Array.from({length: n}, (_, i) => `P${i}`)),
      col,
    ]);
    const imputed = imputeMinProb(df, ['intensity']);
    expect(imputed > 0, true);
    const c = df.col('intensity')!;
    for (let i = 0; i < n; i++) {
      expect(c.isNone(i), false);
      expect(Number.isFinite(c.get(i)), true);
    }
  });
});

// ── Differential Expression ─────────────────────────────────────────

category('Differential Expression', () => {
  test('DE produces correct log2FC sign for known groups', async () => {
    // Group 1 (control) values ~5, Group 2 (treatment) values ~10
    const g1Names = ['ctrl1', 'ctrl2', 'ctrl3'];
    const g2Names = ['treat1', 'treat2', 'treat3'];
    const nProteins = 5;
    const g1Vals = g1Names.map(() => Array.from({length: nProteins}, () => 5.0));
    const g2Vals = g2Names.map(() => Array.from({length: nProteins}, () => 10.0));
    const df = makeTestDf(nProteins, g1Names, g2Names, g1Vals, g2Vals);
    await runDifferentialExpression(df, g1Names, g2Names, 'Control', 'Treatment');
    const fcCol = df.col('log2FC')!;
    // log2FC = mean(group2) - mean(group1) = 10 - 5 = 5 (positive)
    for (let i = 0; i < nProteins; i++)
      expect(fcCol.get(i) > 0, true);
  });

  test('DE produces valid p-values between 0 and 1', async () => {
    const g1Names = ['ctrl1', 'ctrl2', 'ctrl3'];
    const g2Names = ['treat1', 'treat2', 'treat3'];
    const nProteins = 3;
    const g1Vals = [
      [4.8, 5.1, 5.3],
      [4.9, 5.0, 5.2],
      [5.1, 4.8, 5.0],
    ];
    const g2Vals = [
      [9.8, 10.1, 10.3],
      [9.9, 10.0, 10.2],
      [10.1, 9.8, 10.0],
    ];
    const df = makeTestDf(nProteins, g1Names, g2Names, g1Vals, g2Vals);
    await runDifferentialExpression(df, g1Names, g2Names, 'Control', 'Treatment');
    const pCol = df.col('p-value')!;
    const adjCol = df.col('adj.p-value')!;
    for (let i = 0; i < nProteins; i++) {
      expect(pCol.get(i) >= 0 && pCol.get(i) <= 1, true);
      expect(adjCol.get(i) >= 0 && adjCol.get(i) <= 1, true);
    }
  });

  test('a protein missing a whole group gets a null p-value', async () => {
    // limma tests a protein with one value per group (the prior supplies the
    // variance), but a protein with no value in one group has no contrast.
    const g1Names = ['ctrl1', 'ctrl2', 'ctrl3'];
    const g2Names = ['treat1', 'treat2', 'treat3'];
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('Protein ID', ['P0', 'P1', 'P2']),
      DG.Column.fromFloat32Array('ctrl1', new Float32Array([DG.FLOAT_NULL, 5.0, 6.0])),
      DG.Column.fromFloat32Array('ctrl2', new Float32Array([DG.FLOAT_NULL, 5.2, 6.1])),
      DG.Column.fromFloat32Array('ctrl3', new Float32Array([DG.FLOAT_NULL, 4.9, 5.8])),
      DG.Column.fromFloat32Array('treat1', new Float32Array([10.0, 7.0, 6.2])),
      DG.Column.fromFloat32Array('treat2', new Float32Array([10.5, 7.1, 5.9])),
      DG.Column.fromFloat32Array('treat3', new Float32Array([9.5, 6.8, 6.0])),
    ]);
    await runDifferentialExpression(df, g1Names, g2Names, 'Control', 'Treatment');
    const pCol = df.col('p-value')!;
    expect(pCol.isNone(0), true);
    expect(df.col('log2FC')!.isNone(0), true);
    expect(pCol.isNone(1), false);
  });

  test('significant column marks proteins passing both thresholds', async () => {
    // Protein 0: large FC, small p (should be significant)
    // Protein 1: small FC, large p (should not be significant)
    const g1Names = ['ctrl1', 'ctrl2', 'ctrl3'];
    const g2Names = ['treat1', 'treat2', 'treat3'];
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('Protein ID', ['P_significant', 'P_not_significant']),
      // Group 1 control values
      DG.Column.fromFloat32Array('ctrl1', new Float32Array([5.0, 5.0])),
      DG.Column.fromFloat32Array('ctrl2', new Float32Array([5.1, 5.1])),
      DG.Column.fromFloat32Array('ctrl3', new Float32Array([4.9, 4.9])),
      // Group 2: Protein 0 has large difference, Protein 1 is the same
      DG.Column.fromFloat32Array('treat1', new Float32Array([12.0, 5.2])),
      DG.Column.fromFloat32Array('treat2', new Float32Array([12.1, 4.8])),
      DG.Column.fromFloat32Array('treat3', new Float32Array([11.9, 5.0])),
    ]);
    await runDifferentialExpression(df, g1Names, g2Names, 'Control', 'Treatment', 1.0, 0.05);
    const sigCol = df.col('significant')!;
    // Protein 0: FC ~ 7, very significant
    expect(sigCol.get(0), true);
    // Protein 1: FC ~ 0, not significant
    expect(sigCol.get(1), false);
  });

  test('DE sets proteomics.de_complete tag', async () => {
    const g1Names = ['ctrl1', 'ctrl2', 'ctrl3'];
    const g2Names = ['treat1', 'treat2', 'treat3'];
    const nProteins = 2;
    const g1Vals = g1Names.map(() => Array.from({length: nProteins}, () => 5.0));
    const g2Vals = g2Names.map(() => Array.from({length: nProteins}, () => 10.0));
    const df = makeTestDf(nProteins, g1Names, g2Names, g1Vals, g2Vals);
    await runDifferentialExpression(df, g1Names, g2Names, 'Control', 'Treatment');
    expect(df.getTag('proteomics.de_complete'), 'true');
  });

  // R3/D-09: report-import DE direction default (13-05)

  test('D-09: DE dialog defaults to the declared (group1 = numerator) contrast', async () => {
    // Spectronaut report order: group1 = the parser's first condition = the
    // declared Numerator (e.g. DMD), group2 = WT. The dialog default must be
    // `${g1} vs ${g2}` (which the OK-handler maps to numerator = g1), NOT the
    // alphabetical `${g2} vs ${g1}` that previously caused the mirror defect.
    expect(getDefaultComparison('DMD', 'WT'), 'DMD vs WT');
    expect(getDefaultComparison('WT', 'DMD'), 'WT vs DMD');
  });

  test('D-09: contrast is direction-only — reversing flips sign, not |log2FC|', async () => {
    const g1 = ['dmd1', 'dmd2', 'dmd3'];
    const g2 = ['wt1', 'wt2', 'wt3'];
    const n = 3;
    const g1v = g1.map(() => Array.from({length: n}, () => 9.0)); // group1 high
    const g2v = g2.map(() => Array.from({length: n}, () => 4.0)); // group2 low

    // Declared default (numerator = group1 = DMD): OK-handler calls
    // runDifferentialExpression(df, denominatorCols, numeratorCols, ...) and
    // log2FC = mean(numerator) - mean(denominator).
    const dfDeclared = makeTestDf(n, g1, g2, g1v, g2v);
    await runDifferentialExpression(dfDeclared, g2, g1, 'WT', 'DMD');
    const declared = dfDeclared.col('log2FC')!.get(0) as number;

    // Reversed selection (manual override): numerator = group2 = WT.
    const dfReversed = makeTestDf(n, g1, g2, g1v, g2v);
    await runDifferentialExpression(dfReversed, g1, g2, 'DMD', 'WT');
    const reversed = dfReversed.col('log2FC')!.get(0) as number;

    expect(declared > 0, true); // DMD higher → positive in declared orientation
    expect(reversed < 0, true); // sign flips under reversal
    expect(Math.abs(Math.abs(declared) - Math.abs(reversed)) < 1e-6, true); // |unchanged|
  });

  test('DE assigns correct semantic types', async () => {
    const g1Names = ['ctrl1', 'ctrl2', 'ctrl3'];
    const g2Names = ['treat1', 'treat2', 'treat3'];
    const nProteins = 2;
    const g1Vals = g1Names.map(() => Array.from({length: nProteins}, () => 5.0));
    const g2Vals = g2Names.map(() => Array.from({length: nProteins}, () => 10.0));
    const df = makeTestDf(nProteins, g1Names, g2Names, g1Vals, g2Vals);
    await runDifferentialExpression(df, g1Names, g2Names, 'Control', 'Treatment');
    expect(df.col('log2FC')!.semType, SEMTYPE.LOG2FC);
    expect(df.col('p-value')!.semType, SEMTYPE.P_VALUE);
    expect(df.col('adj.p-value')!.semType, SEMTYPE.P_VALUE);
  });
});


// ── DEqMS ───────────────────────────────────────────────────────────

/** 40 proteins, 3 vs 3, peptide counts 1..10; protein 0 shifts by 4 log2 units. */
function deqmsFrame(): DG.DataFrame {
  const n = 40;
  let seed = 11;
  const noise = (): number => {
    seed = (seed * 16807) % 2147483647;
    return seed / 2147483647 - 0.5;
  };
  const g1Names = ['ctrl1', 'ctrl2', 'ctrl3'];
  const g2Names = ['treat1', 'treat2', 'treat3'];
  const counts = Array.from({length: n}, (_, i) => 1 + (i % 10));
  const g1Vals = g1Names.map(() => counts.map((c) => 20 + noise() * 2 / Math.sqrt(c)));
  const g2Vals = g2Names.map(() => counts.map((c, i) => 20 + (i === 0 ? 4 : 0) + noise() * 2 / Math.sqrt(c)));
  const df = makeTestDf(n, g1Names, g2Names, g1Vals, g2Vals);
  df.columns.add(DG.Column.fromInt32Array('Peptides', Int32Array.from(counts)));
  return df;
}

category('DEqMS', () => {
  const g1 = ['ctrl1', 'ctrl2', 'ctrl3'];
  const g2 = ['treat1', 'treat2', 'treat3'];

  test('DEqMS with a peptide count column tags the method and finds the shifted protein', async () => {
    const df = deqmsFrame();
    await runDifferentialExpression(df, g1, g2, 'Control', 'Treatment', 1.0, 0.05, df.col('Peptides')!);
    expect(df.getTag('proteomics.de_method'), 'deqms');
    expect(df.col('significant')!.get(0), true);
    const p = floatRaw(df.col('p-value')!);
    for (let i = 0; i < df.rowCount; i++)
      expect(p[i] >= 0 && p[i] <= 1, true);
  });

  test('DEqMS p-values differ from limma on the same data', async () => {
    const limmaDf = deqmsFrame();
    await runDifferentialExpression(limmaDf, g1, g2, 'Control', 'Treatment');
    const deqmsDf = deqmsFrame();
    await runDifferentialExpression(deqmsDf, g1, g2, 'Control', 'Treatment', 1.0, 0.05, deqmsDf.col('Peptides')!);
    expect(limmaDf.getTag('proteomics.de_method'), 'limma');
    const a = floatRaw(limmaDf.col('p-value')!);
    const b = floatRaw(deqmsDf.col('p-value')!);
    expect(Array.from(a).some((v, i) => Math.abs(v - b[i]) > 1e-6 * v), true);
    // Same contrast, so the fold changes are identical.
    expect(limmaDf.col('log2FC')!.get(5), deqmsDf.col('log2FC')!.get(5));
  });

  test('DEqMS tests a constant protein as unchanged, as R does', async () => {
    // Rounding leaves a constant protein a variance of ~1e-15, not 0, so DEqMS
    // (R and this port alike) fits it into the trend and gives it p ~ 1.
    const df = deqmsFrame();
    for (const name of [...g1, ...g2]) df.col(name)!.set(3, 21);
    await runDifferentialExpression(df, g1, g2, 'Control', 'Treatment', 1.0, 0.05, df.col('Peptides')!);
    expect(floatRaw(df.col('p-value')!)[3] > 0.99, true);
  });
});
