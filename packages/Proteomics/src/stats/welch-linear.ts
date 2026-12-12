/**
 * Spectronaut's Candidates statistics: an unpaired Welch t-test per protein on linear
 * (not log2) quantities, the log2 ratio of the group means, and Storey q-values with a
 * fixed lambda of 0.5 and no smoother. Spectronaut's manual names only "unpaired Student's
 * t-test"; the rest was reverse-engineered from a Report + Candidates export pair and
 * matches its Pvalue, Degrees Of Freedom, AVG Log2 Ratio and Qvalue to float precision
 * (tools/stats-validation/spectronaut-compare.ts).
 */
import {StatsWasm} from './wasm';

/** Per-protein Welch statistics; NaN where a protein is untested. */
export interface WelchLinearResult {
  /** log2(mean(group 2) / mean(group 1)) of the linear quantities. */
  logFC: Float64Array;
  pValue: Float64Array;
  adjPValue: Float64Array;
  /** Welch–Satterthwaite degrees of freedom. */
  df: Float64Array;
  /** Mean linear quantity of group 1 and group 2 (Spectronaut's AVG Group Quantity). */
  mean1: Float64Array;
  mean2: Float64Array;
  /** Observed samples in both groups (Spectronaut's # of Ratios). */
  observations: Float64Array;
}

/** Group 2 vs group 1 on linear quantities (proteins × samples, row-major, NaN or a
 *  non-positive value = missing). A protein needs two observations in each group and a
 *  non-zero variance to be tested; with one observation per group it still gets a fold
 *  change. */
export function welchLinearDE(
  expr: Float64Array, nSamples: number, nGroup1: number, stats: StatsWasm,
): WelchLinearResult {
  const nGenes = expr.length / nSamples;
  const logFC = new Float64Array(nGenes).fill(NaN);
  const t = new Float64Array(nGenes).fill(NaN);
  const df = new Float64Array(nGenes).fill(NaN);
  const mean1 = new Float64Array(nGenes).fill(NaN);
  const mean2 = new Float64Array(nGenes).fill(NaN);
  const observations = new Float64Array(nGenes);
  const groupStats = (row: number, from: number, to: number): [number, number, number] => {
    let n = 0; let sum = 0;
    for (let s = from; s < to; s++) {
      const v = expr[row + s];
      if (v > 0) {n++; sum += v;}
    }
    const mean = sum / n;
    let ss = 0;
    for (let s = from; s < to; s++) {
      const v = expr[row + s];
      if (v > 0) ss += (v - mean) * (v - mean);
    }
    return [n, mean, n > 1 ? ss / (n - 1) : NaN];
  };
  for (let g = 0; g < nGenes; g++) {
    const row = g * nSamples;
    const [n1, m1, v1] = groupStats(row, 0, nGroup1);
    const [n2, m2, v2] = groupStats(row, nGroup1, nSamples);
    observations[g] = n1 + n2;
    if (n1 > 0) mean1[g] = m1;
    if (n2 > 0) mean2[g] = m2;
    if (n1 === 0 || n2 === 0) continue;
    logFC[g] = Math.log2(m2 / m1);
    if (n1 < 2 || n2 < 2) continue;
    const a = v1 / n1;
    const b = v2 / n2;
    if (!(a + b > 0)) continue;
    df[g] = (a + b) * (a + b) / (a * a / (n1 - 1) + b * b / (n2 - 1));
    t[g] = (m2 - m1) / Math.sqrt(a + b);
  }
  const pValue = stats.studentTTwoSided(t, df);
  return {logFC, pValue, adjPValue: spectronautQValues(pValue), df, mean1, mean2, observations};
}

/** Storey q-values as Spectronaut computes them: min(1, pi0 × BH), with
 *  pi0 = #{p > 0.5} / (0.5 m) over the tested proteins and BH itself capped at 1. pi0 is
 *  not capped, so the largest q equals pi0 when pi0 < 1 and q-values exceed BH when
 *  pi0 > 1. Unlike `storeyPi0` in analysis/fdr.ts there is no +1 in the count; it is used
 *  only when no p-value exceeds 0.5, where pi0 = 0 would make every q-value 0. NaN
 *  p-values stay NaN. */
export function spectronautQValues(p: Float64Array): Float64Array {
  const q = new Float64Array(p.length).fill(NaN);
  const tested: number[] = [];
  let above = 0;
  for (let i = 0; i < p.length; i++) {
    if (!Number.isFinite(p[i])) continue;
    tested.push(i);
    if (p[i] > 0.5) above++;
  }
  const m = tested.length;
  if (m === 0) return q;
  const pi0 = Math.max(above, 1) / (0.5 * m);
  tested.sort((a, b) => p[a] - p[b]);
  let bh = 1;
  for (let k = m - 1; k >= 0; k--) {
    const i = tested[k];
    bh = Math.min(bh, m * p[i] / (k + 1));
    q[i] = Math.min(1, pi0 * bh);
  }
  return q;
}
