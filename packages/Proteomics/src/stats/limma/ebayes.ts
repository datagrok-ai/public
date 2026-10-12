// SPDX-License-Identifier: GPL-3.0-only
// Translated from limma::eBayes / topTable (limma 3.68, Gordon Smyth et al., GPL >= 2).
// Licensed under GPL-3.0, not the repository MIT license: see CREDITS.md and LICENSES/GPL-3.0.txt.
/**
 * Moderated t-statistics — port of `limma::eBayes` (trend = FALSE,
 * robust = FALSE) and the per-coefficient columns of `limma::topTable`.
 * The B-statistic (`lods`) is not ported.
 */
import {LmFit} from './lm-fit';
import {squeezeVar} from './squeeze-var';
import {studentTTwoSided} from './special-functions';

/** Result of {@link eBayes}. Per-gene × per-coefficient arrays are row-major. */
export interface EBayesFit extends LmFit {
  dfPrior: number;
  s2Prior: number;
  /** Posterior (moderated) variance per gene. */
  s2Post: Float64Array;
  /** Residual df + prior df, capped at the pooled residual df. */
  dfTotal: Float64Array;
  /** Moderated t per gene × coefficient. */
  t: Float64Array;
  /** Two-sided p-value of the moderated t per gene × coefficient. */
  pValue: Float64Array;
}

/** Empirical Bayes moderation of the standard errors of an {@link LmFit}. p-values are
 * computed for the coefficients in `pValueCoefs` (0-based; default all) and are NaN for
 * the rest: a two-group test reads only the group coefficient, and the p-value is the
 * costliest step per gene. */
export function eBayes(fit: LmFit, pValueCoefs?: number[]): EBayesFit {
  const {nGenes, nCoef, coefficients, stdevUnscaled, sigma, dfResidual} = fit;
  const s2 = new Float64Array(nGenes);
  let dfPooled = 0;
  for (let g = 0; g < nGenes; g++) {
    s2[g] = sigma[g] * sigma[g];
    dfPooled += dfResidual[g];
  }
  if (dfPooled === 0) throw new Error('No residual degrees of freedom in linear model fits');
  const sq = squeezeVar(s2, dfResidual);

  const dfTotal = new Float64Array(nGenes);
  const t = new Float64Array(nGenes * nCoef);
  const pValue = new Float64Array(nGenes * nCoef).fill(NaN);
  const wantP = Uint8Array.from({length: nCoef}, (_, j) => !pValueCoefs || pValueCoefs.includes(j) ? 1 : 0);
  for (let g = 0; g < nGenes; g++) {
    dfTotal[g] = Math.min(dfResidual[g] + sq.dfPrior, dfPooled);
    const sPost = Math.sqrt(sq.varPost[g]);
    for (let j = 0; j < nCoef; j++) {
      const k = g * nCoef + j;
      t[k] = coefficients[k] / stdevUnscaled[k] / sPost;
      if (wantP[j]) pValue[k] = studentTTwoSided(t[k], dfTotal[g]);
    }
  }
  return {...fit, dfPrior: sq.dfPrior, s2Prior: sq.varPrior, s2Post: sq.varPost, dfTotal, t, pValue};
}

/** Benjamini–Hochberg adjusted p-values; NaN entries stay NaN and do not count — R's `p.adjust(p, 'BH')`.
 * Tied p-values all take the value at the first of them in decreasing order, so the result
 * depends only on the sorted values: they are sorted natively, then each p finds its own. */
export function adjustBH(p: Float64Array): Float64Array {
  let n = 0;
  for (let i = 0; i < p.length; i++) if (!Number.isNaN(p[i])) n++;
  const sorted = new Float64Array(n);
  for (let i = 0, j = 0; i < p.length; i++) if (!Number.isNaN(p[i])) sorted[j++] = p[i];
  sorted.sort();
  // adj[j] is the adjusted value at ascending position j, i.e. decreasing rank r = n − 1 − j.
  const adj = new Float64Array(n);
  let cummin = Infinity;
  for (let r = 0; r < n; r++) {
    const j = n - 1 - r;
    cummin = Math.min(cummin, (n / (n - r)) * sorted[j]);
    adj[j] = Math.min(1, cummin);
  }
  const out = new Float64Array(p.length).fill(NaN);
  for (let i = 0; i < p.length; i++) {
    const v = p[i];
    if (Number.isNaN(v)) continue;
    // The last ascending position holding v is the first in decreasing order.
    let lo = 0;
    let hi = n - 1;
    while (lo < hi) {
      const mid = (lo + hi + 1) >> 1;
      if (sorted[mid] <= v) lo = mid;
      else hi = mid - 1;
    }
    out[i] = adj[lo];
  }
  return out;
}

/** One coefficient's columns of `topTable(fit, coef, sort.by = 'none')`. */
export interface TopTable {
  logFC: Float64Array;
  t: Float64Array;
  pValue: Float64Array;
  adjPValue: Float64Array;
}

/** Extracts coefficient `coef` (0-based) from an {@link EBayesFit}, with BH adjustment. */
export function topTable(fit: EBayesFit, coef: number): TopTable {
  const {nGenes, nCoef} = fit;
  const logFC = new Float64Array(nGenes);
  const t = new Float64Array(nGenes);
  const pValue = new Float64Array(nGenes);
  for (let g = 0; g < nGenes; g++) {
    logFC[g] = fit.coefficients[g * nCoef + coef];
    t[g] = fit.t[g * nCoef + coef];
    pValue[g] = fit.pValue[g * nCoef + coef];
  }
  return {logFC, t, pValue, adjPValue: adjustBH(pValue)};
}
