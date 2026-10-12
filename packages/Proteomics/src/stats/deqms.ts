// SPDX-License-Identifier: GPL-3.0-only
// Translated from DEqMS::spectraCounteBayes / outputResult (DEqMS 1.30, Yafeng Zhu, LGPL).
// Licensed under GPL-3.0, not the repository MIT license: see CREDITS.md and LICENSES/GPL-3.0.txt.
/**
 * Peptide-count-aware variance moderation — port of `DEqMS::spectraCounteBayes`
 * (DEqMS 1.30, fit.method = "loess") and the `sca.*` columns of `outputResult`.
 *
 * Instead of limma's single prior variance, the prior is a loess trend of
 * log(σ²) against log2(peptide count), so proteins quantified from more
 * peptides are shrunk towards a smaller variance.
 *
 * One deliberate difference from R: DEqMS pairs `fitted(loess)` with the genes
 * by position, but loess drops genes with zero residual df (σ = NA), so in R
 * every gene after the first such gene gets another gene's trend value. Here
 * each gene gets its own; genes with zero residual df stay untested, as in R.
 */
import {LmFit} from './limma/lm-fit';
import {adjustBH} from './limma/ebayes';
import {digamma, trigamma, studentTTwoSided} from './limma/special-functions';
import {loessFitted} from './loess';

/** Result of {@link spectraCountEBayes}. Per-gene × per-coefficient arrays are row-major. */
export interface SpectraCountFit {
  nGenes: number;
  nCoef: number;
  /** Prior df d0, one value for all genes. */
  dfPrior: number;
  /** Count-dependent prior variance s0² per gene. */
  s2Prior: Float64Array;
  s2Post: Float64Array;
  /** d0 + residual df (no cap, unlike limma). */
  dfTotal: Float64Array;
  t: Float64Array;
  pValue: Float64Array;
}

/**
 * DEqMS moderation of an {@link LmFit}.
 *
 * @param fit Linear model fit (from `lmFit`).
 * @param counts Peptide (or PSM) count per gene; must be finite.
 * @param pValueCoefs Coefficients (0-based) to compute p-values for; default all, NaN for the rest.
 */
export function spectraCountEBayes(fit: LmFit, counts: Float64Array, pValueCoefs?: number[]): SpectraCountFit {
  const {nGenes, nCoef, sigma, dfResidual, coefficients, stdevUnscaled} = fit;
  let allZero = true;
  for (let g = 0; g < nGenes; g++) {
    if (!Number.isFinite(counts[g])) throw new Error('NA values found in peptide counts');
    if (counts[g] !== 0) allZero = false;
  }
  // DEqMS only adds the pseudocount when EVERY count is zero (`min(count == 0)`).
  const count = allZero ? counts.map((c) => c + 1) : counts;

  const fitted: number[] = [];
  const xs: number[] = [];
  const ys: number[] = [];
  for (let g = 0; g < nGenes; g++) {
    if (dfResidual[g] > 0) {
      fitted.push(g);
      xs.push(Math.log2(count[g]));
      ys.push(Math.log(sigma[g] * sigma[g]));
    }
  }
  if (ys.some((v) => !Number.isFinite(v)))
    throw new Error('A protein has zero variance or a peptide count of zero; DEqMS cannot fit its trend');
  const trend = loessFitted(Float64Array.from(xs), Float64Array.from(ys));

  // Gene-wise log-variance and its predicted value on the moment (log) scale.
  // Residual df take few distinct values; the special functions are cached per value.
  const byHalf = new Map<number, {shift: number; trigamma: number}>();
  const egPred = new Float64Array(nGenes).fill(NaN);
  let sum = 0;
  for (let r = 0; r < fitted.length; r++) {
    const g = fitted[r];
    const half = dfResidual[g] / 2;
    let fn = byHalf.get(half);
    if (fn === undefined) {
      fn = {shift: -digamma(half) + Math.log(half), trigamma: trigamma(half)};
      byHalf.set(half, fn);
    }
    egPred[g] = trend[r] + fn.shift;
    sum += (ys[r] + fn.shift - egPred[g]) ** 2 - fn.trigamma;
  }
  const meanMyfct = sum / fitted.length;

  // d0 by DEqMS's grid search over 0.1, 0.2, ...: it stops one step after the
  // distance |mean − trigamma(d0/2)| first rises, then takes the grid minimum.
  const numGenes = fitted.length;
  let best = Infinity;
  let d0 = NaN;
  const dists: number[] = [];
  for (let i = 1; i <= numGenes * 10; i++) {
    const dist = Math.abs(meanMyfct - trigamma(i / 10 / 2));
    dists.push(dist);
    if (dist < best) {
      best = dist;
      d0 = i / 10;
    }
    if (i > 2 && dists[i - 3] < dists[i - 2]) break;
  }

  const s2Prior = new Float64Array(nGenes);
  const s2Post = new Float64Array(nGenes);
  const dfTotal = new Float64Array(nGenes);
  const t = new Float64Array(nGenes * nCoef);
  const pValue = new Float64Array(nGenes * nCoef).fill(NaN);
  const wantP = Uint8Array.from({length: nCoef}, (_, j) => !pValueCoefs || pValueCoefs.includes(j) ? 1 : 0);
  const priorShift = digamma(d0 / 2) - Math.log(d0 / 2);
  for (let g = 0; g < nGenes; g++) {
    const df = dfResidual[g] > 0 ? dfResidual[g] : NaN;
    s2Prior[g] = Math.exp(egPred[g] + priorShift);
    s2Post[g] = (d0 * s2Prior[g] + df * sigma[g] * sigma[g]) / (d0 + df);
    dfTotal[g] = d0 + df;
    for (let j = 0; j < nCoef; j++) {
      const k = g * nCoef + j;
      t[k] = coefficients[k] / (stdevUnscaled[k] * Math.sqrt(s2Post[g]));
      if (wantP[j]) pValue[k] = studentTTwoSided(t[k], dfTotal[g]);
    }
  }
  return {nGenes, nCoef, dfPrior: d0, s2Prior, s2Post, dfTotal, t, pValue};
}

/** `outputResult(fit, coef)`'s `sca.t`, `sca.P.Value` and `sca.adj.pval` for coefficient `coef` (0-based). */
export function spectraCountTable(fit: SpectraCountFit, coef: number):
  {t: Float64Array; pValue: Float64Array; adjPValue: Float64Array} {
  const {nGenes, nCoef} = fit;
  const t = Float64Array.from({length: nGenes}, (_, g) => fit.t[g * nCoef + coef]);
  const pValue = Float64Array.from({length: nGenes}, (_, g) => fit.pValue[g * nCoef + coef]);
  return {t, pValue, adjPValue: adjustBH(pValue)};
}
