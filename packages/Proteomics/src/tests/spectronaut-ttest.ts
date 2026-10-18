import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';
import {welchLinearDE, spectronautQValues} from '../stats/welch-linear';
import {runSpectronautTTestInWorker} from '../analysis/differential-expression';
import {medianNormalize} from '../analysis/normalization';
import {log2TransformColumns, copyAsLog2Columns} from '../parsers/shared-utils';
import {FDR_METHOD_TAG} from '../analysis/fdr';
import {DE_COLUMNS} from '../utils/proteomics-types';
import {loadStats} from '../stats/wasm';

// Five proteins, 3 denominator vs 4 numerator samples, linear; NaN = missing.
const DEN = [[1000, 1200, 1100], [500, 520, NaN], [800, 810, 790], [300, NaN, NaN], [2000, 2100, 1900]];
const NUM = [[2000, 2600, 2300, 2100], [400, 480, 450, 430], [805, 795, 812, 800], [600, 650, 700, 640],
  [2000, 2000, 2000, 2000]];
// R: log2(mean(num) / mean(den)) and t.test(num, den) (Welch).
const R_FC = [1.03242147769238, -0.212993723334198, 0.00539998774258968, 1.10991769207804, 0];
const R_P = [0.00130008590099489, 0.0232902816371321, 0.685584039352058, NaN, 1];
const R_DF = [4.03225806451613, 3.99748110831234, 3.52535438776589, NaN, 2];

function close(actual: number, expected: number, what: string, tol: number = 1e-9): void {
  if (Number.isNaN(expected)) {
    expect(Number.isNaN(actual), true, `${what}: expected untested, got ${actual}`);
    return;
  }
  const rel = Math.abs(actual - expected) / Math.max(Math.abs(expected), 1e-12);
  expect(rel < tol, true, `${what}: ${actual} vs R ${expected}`);
}

function matrix(transform: (v: number) => number): Float64Array {
  return Float64Array.from(DEN.flatMap((d, g) => [...d, ...NUM[g]]), transform);
}

/** The fixture as a frame: original columns plus their `log2(...)` copies, the way the
 *  parsers leave it. `alreadyLog2` stores log2 values in the originals and copies them. */
function fixtureFrame(alreadyLog2: boolean): {df: DG.DataFrame; den: string[]; num: string[]} {
  const names = [...DEN[0].map((_, s) => `den${s + 1}`), ...NUM[0].map((_, s) => `num${s + 1}`)];
  const cols = names.map((name, s) => DG.Column.fromFloat32Array(name, Float32Array.from(DEN, (d, g) => {
    const v = s < 3 ? d[s] : NUM[g][s - 3];
    return Number.isNaN(v) ? DG.FLOAT_NULL : alreadyLog2 ? Math.log2(v) : v;
  })));
  const df = DG.DataFrame.fromColumns([DG.Column.fromStrings('Protein', DEN.map((_, g) => `P${g}`)), ...cols]);
  (alreadyLog2 ? copyAsLog2Columns : log2TransformColumns)(df, names);
  return {df, den: names.slice(0, 3).map((n) => `log2(${n})`), num: names.slice(3).map((n) => `log2(${n})`)};
}

category('Spectronaut t-test', () => {
  test('Welch t-test on linear values matches R t.test', async () => {
    const r = welchLinearDE(matrix((v) => v), 7, 3, await loadStats());
    for (let g = 0; g < DEN.length; g++) {
      close(r.logFC[g], R_FC[g], `protein ${g} log2FC`);
      close(r.pValue[g], R_P[g], `protein ${g} p-value`);
      close(r.df[g], R_DF[g], `protein ${g} df`);
    }
  });

  test('Missing and non-positive values count as missing', async () => {
    const zeros = welchLinearDE(matrix((v) => Number.isNaN(v) ? 0 : v), 7, 3, await loadStats());
    for (let g = 0; g < DEN.length; g++)
      close(zeros.pValue[g], R_P[g], `protein ${g} p-value with zeros for missing`);
  });

  test('Storey q-values are min(1, pi0 x BH) with an uncapped pi0', async () => {
    // R: pi0 <- sum(p > 0.5) / (0.5 * length(p)); pmin(1, pi0 * p.adjust(p, "BH"))
    const q = spectronautQValues(Float64Array.from([0.001, 0.02, 0.04, 0.3, 0.6, 0.7, 0.9, 0.95]));
    [0.008, 0.08, 0.106666666666667, 0.6, 0.933333333333333, 0.933333333333333, 0.95, 0.95]
      .forEach((e, i) => close(q[i], e, `q[${i}], pi0 = 1`));
    const high = spectronautQValues(Float64Array.from([0.001, 0.6, 0.7, 0.8, 0.9, NaN]));
    [0.008, 1, 1, 1, 1, NaN].forEach((e, i) => close(high[i], e, `q[${i}], pi0 = 1.6`));
  });

  test('Runs on the original intensities, untouched by normalization', async () => {
    const {df, den, num} = fixtureFrame(false);
    medianNormalize(df, [...den, ...num]);
    await runSpectronautTTestInWorker(df, den, num);
    const p = df.col(DE_COLUMNS.P_VALUE)!;
    const fc = df.col(DE_COLUMNS.LOG2FC)!;
    for (let g = 0; g < DEN.length; g++) {
      close(p.isNone(g) ? NaN : p.get(g), R_P[g], `protein ${g} p-value`, 1e-6); // float32 column
      expect(Math.abs(fc.get(g) - R_FC[g]) < 1e-6, true, `protein ${g} log2FC ${fc.get(g)} vs ${R_FC[g]}`);
    }
    expect(df.getTag('proteomics.de_method'), 'spectronaut-ttest');
    expect(df.getTag(FDR_METHOD_TAG), 'Storey');
    expect(df.getTag('proteomics.de_complete'), 'true');
  });

  test('Originals imported as already log2 are tested on the linear scale', async () => {
    const {df, den, num} = fixtureFrame(true);
    await runSpectronautTTestInWorker(df, den, num);
    const p = df.col(DE_COLUMNS.P_VALUE)!;
    for (let g = 0; g < DEN.length; g++) {
      const expected = R_P[g];
      if (Number.isNaN(expected)) continue;
      // float32 log2 storage rounds the linear values, so allow 1e-4 relative.
      expect(Math.abs(p.get(g) - expected) / expected < 1e-4, true, `protein ${g} p-value ${p.get(g)} vs ${expected}`);
    }
  });
});
