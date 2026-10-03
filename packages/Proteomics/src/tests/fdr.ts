import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';
import {storeyPi0, storeyQValues, applyStoreyQValues, FDR_METHOD_TAG, setSignificanceMetric} from '../analysis/fdr';
import {findProteomicsColumns, significanceLabel} from '../utils/column-detection';
import {DE_COLUMNS} from '../utils/proteomics-types';

// Benjamini & Hochberg's worked example (m = 25). Reference values computed independently:
// BH gives 0.025, 0.1, 0.21, 0.21, 0.21, 0.25 for the six smallest; 8 p-values exceed 0.5, so
// pi0 = (8 + 1) / (25 * 0.5) = 0.72 and the Storey q-values are BH scaled by 0.72.
const P = [0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216, 0.222, 0.251, 0.269,
  0.275, 0.34, 0.341, 0.384, 0.569, 0.594, 0.696, 0.762, 0.94, 0.942, 0.975, 0.986];

const near = (a: number, b: number): boolean => Math.abs(a - b) < 1e-9;

category('FDR', () => {
  test('storeyPi0 on the BH example is 0.72', async () => {
    expect(near(storeyPi0(P), 0.72), true);
  });

  test('storeyQValues on the BH example are BH scaled by pi0', async () => {
    const q = storeyQValues(P);
    const expected = [0.018, 0.072, 0.1512, 0.1512, 0.1512, 0.18];
    for (let i = 0; i < expected.length; i++)
      expect(near(q[i], expected[i]), true);
  });

  test('storeyQValues: no p-value above lambda keeps pi0 positive; pi0 capped at 1 is BH', async () => {
    // (0 + 1) / (4 * 0.5) = 0.5 → q = 0.5 * BH, not 0: BH of the smallest is 4 * 0.01 / 1.
    const q = storeyQValues([0.01, 0.02, 0.03, 0.04]);
    expect(near(storeyPi0([0.01, 0.02, 0.03, 0.04]), 0.5), true);
    expect(q.every((v) => v > 0 && v <= 1), true);
    // three of four above 0.5 → (3 + 1) / 2 → capped at 1 → plain BH: 4 * 0.01 / 1 = 0.04
    expect(near(storeyQValues([0.01, 0.6, 0.7, 0.8])[0], 0.04), true);
  });

  test('storeyQValues keeps input order and is monotone in p', async () => {
    const p = [0.5, 0.001, 0.9, 0.04];
    const q = storeyQValues(p);
    expect(q[1] <= q[3] && q[3] <= q[0] && q[0] <= q[2], true);
  });

  test('applyStoreyQValues rewrites adj.p-value and significant, untested rows stay null', async () => {
    const n = P.length + 1;
    const p = new Float32Array(n);
    const fc = new Float32Array(n).fill(2);
    P.forEach((v, i) => p[i] = v);
    p[n - 1] = DG.FLOAT_NULL;
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromFloat32Array(DE_COLUMNS.LOG2FC, fc),
      DG.Column.fromFloat32Array(DE_COLUMNS.P_VALUE, p),
      DG.Column.fromFloat32Array(DE_COLUMNS.ADJ_P_VALUE, new Float32Array(n)),
      DG.Column.fromList(DG.COLUMN_TYPE.BOOL, DE_COLUMNS.SIGNIFICANT, new Array(n).fill(false)),
    ]);
    const pi0 = applyStoreyQValues(df, 1, 0.05);
    expect(near(pi0, 0.72), true);
    const adj = df.col(DE_COLUMNS.ADJ_P_VALUE)!;
    expect(Math.abs(adj.get(0) - 0.018) < 1e-6, true);
    expect(adj.isNone(n - 1), true);
    // Only the smallest q (0.018) is <= 0.05; the next is 0.072.
    let sig = 0;
    for (let i = 0; i < n; i++) if (df.col(DE_COLUMNS.SIGNIFICANT)!.get(i)) sig++;
    expect(sig, 1);
    expect(df.getTag(FDR_METHOD_TAG), 'Storey');
  });

  test('setSignificanceMetric: p-value makes the raw column the one the analysis gates on', async () => {
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromFloat32Array(DE_COLUMNS.LOG2FC, new Float32Array([2, 2, -3])),
      DG.Column.fromFloat32Array(DE_COLUMNS.ADJ_P_VALUE, new Float32Array([0.01, 0.2, 0.3])),
      DG.Column.fromFloat32Array(DE_COLUMNS.P_VALUE, new Float32Array([0.001, 0.02, 0.03])),
      DG.Column.fromList(DG.COLUMN_TYPE.BOOL, DE_COLUMNS.SIGNIFICANT, [true, false, false]),
    ]);
    const sigCount = () => [0, 1, 2].filter((i) => df.col(DE_COLUMNS.SIGNIFICANT)!.get(i)).length;
    expect(findProteomicsColumns(df).pValue!.name, DE_COLUMNS.ADJ_P_VALUE);
    expect(significanceLabel(df), 'Q-value');

    setSignificanceMetric(df, 'p-value', 1, 0.05);
    expect(findProteomicsColumns(df).pValue!.name, DE_COLUMNS.P_VALUE);
    expect(significanceLabel(df), 'P-value');
    expect(sigCount(), 3);

    setSignificanceMetric(df, 'adj.p-value', 1, 0.05);
    expect(findProteomicsColumns(df).pValue!.name, DE_COLUMNS.ADJ_P_VALUE);
    expect(sigCount(), 1);
  });

  test('setSignificanceMetric: a frame without a raw p-value stays on the adjusted one', async () => {
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromFloat32Array(DE_COLUMNS.LOG2FC, new Float32Array([2])),
      DG.Column.fromFloat32Array(DE_COLUMNS.ADJ_P_VALUE, new Float32Array([0.01])),
      DG.Column.fromList(DG.COLUMN_TYPE.BOOL, DE_COLUMNS.SIGNIFICANT, [true]),
    ]);
    setSignificanceMetric(df, 'p-value', 1, 0.05);
    expect(findProteomicsColumns(df).pValue!.name, DE_COLUMNS.ADJ_P_VALUE);
    expect(significanceLabel(df), 'Q-value');
  });
});
