/**
 * Two-group differential expression on plain arrays: limma, or DEqMS when
 * peptide counts are given. Free of `datagrok-api` so a Web Worker can run it.
 */
import {lmFit, eBayes, topTable} from './limma';
import {spectraCountEBayes, spectraCountTable} from './deqms';

/** Input of {@link solveTwoGroupDE}. */
export interface DESolveInput {
  /** Proteins × samples, row-major; NaN marks a missing value. Group 1 samples come first. */
  expr: Float64Array;
  nSamples: number;
  /** Number of group-1 (denominator) samples. */
  nGroup1: number;
  /** Peptide count per protein; given → DEqMS, absent → limma. */
  counts?: Float64Array;
}

/** Per-protein result of {@link solveTwoGroupDE}; NaN where a protein is untested. */
export interface DESolveResult {
  /** mean(group 2) − mean(group 1). */
  logFC: Float64Array;
  pValue: Float64Array;
  adjPValue: Float64Array;
}

/** Fits group 2 vs group 1 and moderates the variances with limma or DEqMS. */
export function solveTwoGroupDE(input: DESolveInput): DESolveResult {
  const {expr, nSamples, nGroup1, counts} = input;
  const design = Array.from({length: nSamples}, (_, s) => [1, s < nGroup1 ? 0 : 1]);
  const lm = lmFit(expr, nSamples, design);
  const stats = counts ? spectraCountTable(spectraCountEBayes(lm, counts, [1]), 1) : topTable(eBayes(lm, [1]), 1);
  const logFC = Float64Array.from({length: lm.nGenes}, (_, g) => lm.coefficients[g * 2 + 1]);
  return {logFC, pValue: stats.pValue, adjPValue: stats.adjPValue};
}
