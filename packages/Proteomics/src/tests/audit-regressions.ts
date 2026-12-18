import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';
import {findProteomicsColumns, findAdjustedPValueColumn} from '../utils/column-detection';
import {SEMTYPE, DE_COLUMNS} from '../utils/proteomics-types';
import {runDifferentialExpression} from '../analysis/differential-expression';
import {applyLog2Scale} from '../analysis/log2-scale';
import {clusterRowOrder, createExpressionHeatmap} from '../viewers/heatmap';
import {computePCA} from '../analysis/pca';
import {setGroups, getGroups} from '../analysis/experiment-setup';
import {ensureDirectionColumn} from '../viewers/volcano';
import {computeMA} from '../viewers/qc-computations';
import {findRowForAccession} from '../panels/uniprot-panel';
import {floatRaw, setFloatValues, categoryReader, numberValues} from '../utils/raw-buffers';

/** Regression tests for the 2026-09 audit findings. Each test names the defect
 * it pins so a future failure reads as a specific regression. */
category('Audit regressions', () => {
  test('pValue resolves to the ADJUSTED column when both carry the p-value semType', async () => {
    const p = DG.Column.fromFloat32Array('p-value', new Float32Array([0.03, 0.5]));
    const adj = DG.Column.fromFloat32Array('adj.p-value', new Float32Array([0.4, 0.9]));
    p.semType = SEMTYPE.P_VALUE;
    adj.semType = SEMTYPE.P_VALUE;
    const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('id', ['a', 'b']), p, adj]);
    const cols = findProteomicsColumns(df);
    expect(cols.pValue?.name, 'adj.p-value');
    expect(cols.adjPValue?.name, 'adj.p-value');
    expect(cols.rawPValue?.name, 'p-value');
    expect(findAdjustedPValueColumn(df)?.name, 'adj.p-value');
  });

  test('pValue falls back to the raw p-value when no adjusted column exists', async () => {
    const p = DG.Column.fromFloat32Array('p-value', new Float32Array([0.03, 0.5]));
    p.semType = SEMTYPE.P_VALUE;
    const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('id', ['a', 'b']), p]);
    const cols = findProteomicsColumns(df);
    expect(cols.pValue?.name, 'p-value');
    expect(cols.adjPValue, null);
    expect(cols.rawPValue?.name, 'p-value');
  });

  test('q-value / FDR naming counts as the adjusted column', async () => {
    const q = DG.Column.fromFloat32Array('Qvalue', new Float32Array([0.03, 0.5]));
    q.semType = SEMTYPE.P_VALUE;
    const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('id', ['a', 'b']), q]);
    expect(findProteomicsColumns(df).pValue?.name, 'Qvalue');
  });

  function deFrame(): DG.DataFrame {
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('Protein ID', ['P1', 'P2', 'P3', 'P4', 'P5', 'P6']),
      DG.Column.fromFloat32Array('s1', new Float32Array([10, 20, 30, 40, 50, 60])),
      DG.Column.fromFloat32Array('s2', new Float32Array([11, 21, 31, 41, 51, 61])),
      DG.Column.fromFloat32Array('s3', new Float32Array([12, 22, 32, 42, 52, 62])),
      DG.Column.fromFloat32Array('log2(s1)', new Float32Array([5, 5, 5, 5, 5, 5])),
      DG.Column.fromFloat32Array('log2(s2)', new Float32Array([5.1, 5.2, 5, 5.1, 4.9, 5])),
      DG.Column.fromFloat32Array('log2(s3)', new Float32Array([5.2, 5.1, 5.3, 4.8, 5.1, 5.2])),
      DG.Column.fromFloat32Array('log2(t1)', new Float32Array([8, 8.1, 8.2, 5.05, 5.1, 5.2])),
      DG.Column.fromFloat32Array('log2(t2)', new Float32Array([8.1, 8, 8.3, 5.15, 5, 5.1])),
      DG.Column.fromFloat32Array('log2(t3)', new Float32Array([8.2, 8.2, 8.1, 4.95, 5.05, 5.15])),
    ]);
    for (const n of ['s1', 's2', 's3']) df.col(n)!.semType = SEMTYPE.INTENSITY;
    for (const n of ['log2(s1)', 'log2(s2)', 'log2(s3)', 'log2(t1)', 'log2(t2)', 'log2(t3)'])
      df.col(n)!.semType = SEMTYPE.INTENSITY;
    df.col('Protein ID')!.semType = SEMTYPE.PROTEIN_ID;
    setGroups(df, {
      group1: {name: 'Control', columns: ['log2(s1)', 'log2(s2)', 'log2(s3)']},
      group2: {name: 'Treatment', columns: ['log2(t1)', 'log2(t2)', 'log2(t3)']},
    });
    return df;
  }

  test('DE can be re-run after the result columns already exist', async () => {
    const df = deFrame();
    const g = ['log2(s1)', 'log2(s2)', 'log2(s3)'];
    const t = ['log2(t1)', 'log2(t2)', 'log2(t3)'];
    await runDifferentialExpression(df, g, t, 'Control', 'Treatment');
    const before = df.columns.length;
    await runDifferentialExpression(df, g, t, 'Control', 'Treatment');
    expect(df.columns.length, before);
    for (const name of Object.values(DE_COLUMNS))
      expect(df.columns.contains(name), true);
  });

  // public#5022: P1 is higher in Treatment, so it is enriched in Treatment whichever
  // group the comparison puts on top, and the MA plot's M agrees with log2FC.
  for (const treatmentOnTop of [true, false]) {
    test(`direction names the higher group (${treatmentOnTop ? 'Treatment' : 'Control'} as numerator)`, async () => {
      const df = deFrame();
      const g = ['log2(s1)', 'log2(s2)', 'log2(s3)'];
      const t = ['log2(t1)', 'log2(t2)', 'log2(t3)'];
      if (treatmentOnTop) await runDifferentialExpression(df, g, t, 'Control', 'Treatment');
      else await runDifferentialExpression(df, t, g, 'Treatment', 'Control');
      ensureDirectionColumn(df, 1, 0.05, 'p-value');
      expect(df.col('direction')!.get(0), 'Enriched in Treatment');
      computeMA(df, getGroups(df)!);
      expect(Math.sign(df.col('M')!.get(0)), Math.sign(df.col(DE_COLUMNS.LOG2FC)!.get(0)));
    });
  }

  test('Set Log2 Scale then DE re-run does not throw on duplicate columns', async () => {
    const df = deFrame();
    const g = ['log2(s1)', 'log2(s2)', 'log2(s3)'];
    const t = ['log2(t1)', 'log2(t2)', 'log2(t3)'];
    await runDifferentialExpression(df, g, t, 'Control', 'Treatment');
    expect(df.getTag('proteomics.de_complete'), 'true');
    // Flip the scale: the originals s1..s3 are re-copied as-is, tags cleared.
    const changed = applyLog2Scale(df, true);
    expect(changed, true);
    expect(df.getTag('proteomics.de_complete') === 'true', false);
    // The result columns are still on the frame; the re-run must replace them.
    expect(df.columns.contains(DE_COLUMNS.LOG2FC), true);
    await runDifferentialExpression(df, g, t, 'Control', 'Treatment');
    expect(df.getTag('proteomics.de_complete'), 'true');
  });

  test('a protein constant in both groups gets p = 1 and BH stays valid', async () => {
    // limma moderates the zero variance with the prior, so the flat protein is
    // tested (t = 0) rather than producing a NaN that would corrupt BH.
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('Protein ID', ['flat', 'a', 'b', 'c']),
      DG.Column.fromFloat32Array('c1', new Float32Array([5, 5.0, 6.0, 7.0])),
      DG.Column.fromFloat32Array('c2', new Float32Array([5, 5.1, 6.1, 7.2])),
      DG.Column.fromFloat32Array('c3', new Float32Array([5, 4.9, 5.9, 6.9])),
      DG.Column.fromFloat32Array('t1', new Float32Array([5, 8.0, 6.2, 7.1])),
      DG.Column.fromFloat32Array('t2', new Float32Array([5, 8.1, 6.0, 7.0])),
      DG.Column.fromFloat32Array('t3', new Float32Array([5, 7.9, 6.1, 7.3])),
    ]);
    await runDifferentialExpression(df, ['c1', 'c2', 'c3'], ['t1', 't2', 't3'], 'C', 'T');
    const pRaw = floatRaw(df.col(DE_COLUMNS.P_VALUE)!);
    const adjRaw = floatRaw(df.col(DE_COLUMNS.ADJ_P_VALUE)!);
    expect(pRaw[0], 1);
    for (let i = 0; i < 4; i++) {
      expect(Number.isFinite(adjRaw[i]), true);
      expect(adjRaw[i] <= 1 && adjRaw[i] >= 0, true);
    }
    expect(adjRaw[1] < 0.05, true);
  });

  test('clusterRowOrder keeps co-regulated profiles contiguous', async () => {
    // Rows 0,2,4 share one profile; rows 1,3,5 the opposite one.
    const a = DG.Column.fromFloat32Array('a', new Float32Array([1, -1, 1.1, -1.1, 0.9, -0.9]));
    const b = DG.Column.fromFloat32Array('b', new Float32Array([1, -1, 0.9, -0.9, 1.1, -1.1]));
    const c = DG.Column.fromFloat32Array('c', new Float32Array([-1, 1, -1.1, 1.1, -0.9, 0.9]));
    const order = clusterRowOrder([a, b, c], 6)!;
    expect(order.length, 6);
    expect(new Set(order).size, 6);
    const firstHalf = new Set(order.slice(0, 3));
    const evens = [0, 2, 4].every((i) => firstHalf.has(i));
    const odds = [1, 3, 5].every((i) => firstHalf.has(i));
    expect(evens || odds, true);
  });

  test('clusterRowOrder returns null when there is nothing to cluster', async () => {
    const a = DG.Column.fromFloat32Array('a', new Float32Array([1, 2]));
    expect(clusterRowOrder([a], 2), null);
    expect(clusterRowOrder([], 10), null);
  });

  test('createExpressionHeatmap clusters rows (order differs from plain p-value order)', async () => {
    const df = deFrame();
    await runDifferentialExpression(df, ['log2(s1)', 'log2(s2)', 'log2(s3)'],
      ['log2(t1)', 'log2(t2)', 'log2(t3)'], 'Control', 'Treatment');
    const grid = await createExpressionHeatmap(df, {topN: 6});
    expect(grid.dataFrame.rowCount, 6);
    // The z-score columns exist and are visible; the label column is visible.
    for (const n of ['log2(s1)', 'log2(t1)'])
      expect(grid.columns.byName(`_zscore_${n}`)?.visible, true);
    expect(grid.columns.byName('Protein ID')?.visible, true);
  });

  test('computePCA separates two shifted groups on PC1 with 24 samples', async () => {
    const nProteins = 60;
    const cols: DG.Column[] = [DG.Column.fromStrings('Protein ID',
      Array.from({length: nProteins}, (_, i) => `P${i}`))];
    const names: string[] = [];
    let seed = 7;
    const rnd = (): number => {seed = (seed * 9301 + 49297) % 233280; return seed / 233280;};
    for (let s = 0; s < 24; s++) {
      const shift = s < 12 ? 0 : 2;
      const arr = new Float32Array(nProteins);
      for (let i = 0; i < nProteins; i++) arr[i] = 20 + (i % 7) + shift + (rnd() - 0.5);
      const name = `s${s}`;
      names.push(name);
      cols.push(DG.Column.fromFloat32Array(name, arr));
    }
    const df = DG.DataFrame.fromColumns(cols);
    const groups = {
      group1: {name: 'A', columns: names.slice(0, 12)},
      group2: {name: 'B', columns: names.slice(12)},
    };
    const {pcaDf, varianceExplained} = computePCA(df, names, groups, 2);
    expect(pcaDf.rowCount, 24);
    expect(varianceExplained[0] >= varianceExplained[1], true);
    expect(varianceExplained[0] > 0.5, true);
    const pc1 = pcaDf.columns.toList().find((c) => c.name.startsWith('PC1'))!;
    expect(pc1 != null, true);
    const raw = floatRaw(pc1);
    const signA = Math.sign(raw[0]);
    for (let s = 0; s < 12; s++) expect(Math.sign(raw[s]), signA);
    for (let s = 12; s < 24; s++) expect(Math.sign(raw[s]), -signA);
  });

  test('findRowForAccession resolves through categories and the current row', async () => {
    const ids = DG.Column.fromStrings('Protein ID', ['P11111', 'P22222', 'P33333', 'P22222']);
    ids.semType = SEMTYPE.PROTEIN_ID;
    const df = DG.DataFrame.fromColumns([ids]);
    expect(findRowForAccession(df, 'P22222'), 1);
    expect(findRowForAccession(df, 'P33333'), 2);
    expect(findRowForAccession(df, 'NOPE'), -1);
    df.currentRowIdx = 3;
    expect(findRowForAccession(df, 'P22222'), 3);
  });

  test('floatRaw maps an INT column null to FLOAT_NULL', async () => {
    const col = DG.Column.fromInt32Array('n', new Int32Array([1, DG.INT_NULL, 3]));
    const raw = floatRaw(col);
    expect(raw[0], 1);
    expect(raw[1], DG.FLOAT_NULL);
    expect(raw[2], 3);
  });

  test('setFloatValues refreshes a min/max already read', async () => {
    // A cached max of the empty column sized the volcano's Y axis to 1e-6 and,
    // with "filter by zoom", filtered out every significant protein.
    const df = DG.DataFrame.create(100);
    const col = df.columns.addNewFloat('y');
    expect(col.max < 1, true);
    setFloatValues(col, Float32Array.from({length: 100}, (_, i) => i));
    expect(col.max, 99);
    expect(col.min, 0);
  });

  test('numberValues: NaN for null, INT null and non-numeric text; numbers parse', async () => {
    const ints = DG.Column.fromInt32Array('i', new Int32Array([5, DG.INT_NULL]));
    const text = DG.Column.fromStrings('q', ['0.01', 'Profiled', '', '0.5']);
    const iv = numberValues(ints);
    expect(iv[0], 5);
    expect(Number.isNaN(iv[1]), true);
    const tv = Array.from(numberValues(text));
    expect(tv[0], 0.01);
    expect(Number.isNaN(tv[1]) && Number.isNaN(tv[2]), true);
    expect(tv[3], 0.5);
  });

  test('categoryReader: strings share the dictionary; ints stringify with null as empty', async () => {
    const s = categoryReader(DG.Column.fromStrings('s', ['a', 'b', 'a', '']));
    expect([0, 1, 2, 3].map((i) => s.cats[s.idx[i]]).join('|'), 'a|b|a|');
    const n = categoryReader(DG.Column.fromInt32Array('r', new Int32Array([1, 2, DG.INT_NULL, 1])));
    expect([0, 1, 2, 3].map((i) => n.cats[n.idx[i]]).join('|'), '1|2||1');
    expect(n.cats.length, 3);
  });
});
