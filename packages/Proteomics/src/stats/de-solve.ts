/**
 * Two-group differential expression on plain arrays: limma, DEqMS when peptide counts
 * are given, or Spectronaut's Welch t-test on linear quantities. Free of `datagrok-api`
 * so a Web Worker can run it.
 */
import {welchLinearDE, WelchLinearResult} from './welch-linear';
import {StatsWasm} from './wasm';

/** Input of {@link solveTwoGroupDE}. */
export interface DESolveInput {
  /** Proteins × samples, row-major; NaN marks a missing value. Group 1 samples come first. */
  expr: Float64Array;
  nSamples: number;
  /** Number of group-1 (denominator) samples. */
  nGroup1: number;
  /** Peptide count per protein; given → DEqMS, absent → limma. */
  counts?: Float64Array;
  /** `welch-linear`: Spectronaut's test; `expr` then holds linear, not log2, values. */
  method?: 'welch-linear';
}

/** Per-protein result of {@link solveTwoGroupDE}; NaN where a protein is untested. */
export interface DESolveResult {
  /** mean(group 2) − mean(group 1) of the log2 values; log2 of the ratio of the linear
   *  means under `welch-linear`. */
  logFC: Float64Array;
  pValue: Float64Array;
  adjPValue: Float64Array;
  /** Spectronaut's extra Candidates columns, under `welch-linear` only. */
  welch?: Pick<WelchLinearResult, 'df' | 'mean1' | 'mean2' | 'observations'>;
}

/** Fits group 2 vs group 1 and moderates the variances with limma or DEqMS, or runs
 *  Spectronaut's Welch t-test. */
export function solveTwoGroupDE(input: DESolveInput, stats: StatsWasm): DESolveResult {
  const {expr, nSamples, nGroup1, counts} = input;
  if (input.method === 'welch-linear') {
    const {logFC, pValue, adjPValue, ...welch} = welchLinearDE(expr, nSamples, nGroup1, stats);
    return {logFC, pValue, adjPValue, welch};
  }
  const out = stats.twoGroupDE(expr, nSamples, nGroup1, counts ?? new Float64Array(0));
  const n = out.length / 3;
  return {logFC: out.slice(0, n), pValue: out.slice(n, 2 * n), adjPValue: out.slice(2 * n)};
}
