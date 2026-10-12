// SPDX-License-Identifier: GPL-3.0-only
// Translated from limma::squeezeVar / fitFDist (limma 3.68, Gordon Smyth et al., GPL >= 2).
// Licensed under GPL-3.0, not the repository MIT license: see CREDITS.md and LICENSES/GPL-3.0.txt.
/**
 * Empirical Bayes variance moderation — port of limma's `squeezeVar`,
 * `fitFDist` and `fitFDistUnequalDF1` (limma 3.68, no covariate, robust = FALSE).
 *
 * The genes' sample variances are modelled as a scaled F distribution; its
 * scale is the prior variance s0² and its denominator df is the prior df d0.
 * limma picks the estimator the way `squeezeVar(legacy = NULL)` does: the
 * moment estimator of `fitFDist` when every gene has the same residual df, the
 * maximum-likelihood `fitFDistUnequalDF1` when missing values make them differ.
 */
import {logmdigamma, trigamma, trigammaInverse, lgamma} from './special-functions';
import {optimize} from './optimize';

/** Prior estimated by {@link squeezeVar}. */
export interface VariancePrior {
  /** Prior degrees of freedom d0 (may be Infinity). */
  dfPrior: number;
  /** Prior variance s0². */
  varPrior: number;
}

/** Result of {@link squeezeVar}. */
export interface SqueezedVariances extends VariancePrior {
  /** Posterior variances (d·s² + d0·s0²) / (d + d0). */
  varPost: Float64Array;
}

/** R's `median`, NaN-free input. */
export function median(values: ArrayLike<number>): number {
  const sorted = Float64Array.from(values).sort();
  const n = sorted.length;
  if (n === 0) return NaN;
  const mid = n >> 1;
  return n % 2 ? sorted[mid] : (sorted[mid - 1] + sorted[mid]) / 2;
}

/** Moment estimator of the scaled-F prior — `limma::fitFDist` without a covariate. */
export function fitFDist(x: Float64Array, df1: Float64Array): VariancePrior {
  const n = x.length;
  if (n === 0) return {varPrior: NaN, dfPrior: NaN};
  if (n === 1) return {varPrior: x[0], dfPrior: 0};
  const xs: number[] = [];
  const ds: number[] = [];
  for (let i = 0; i < n; i++) {
    if (Number.isFinite(df1[i]) && df1[i] > 1e-15 && Number.isFinite(x[i]) && x[i] > -1e-15) {
      xs.push(Math.max(x[i], 0));
      ds.push(df1[i]);
    }
  }
  const nok = xs.length;
  if (nok === 1) return {varPrior: xs[0], dfPrior: 0};
  let m = median(xs);
  if (m === 0) m = 1;
  let emean = 0;
  const e = new Float64Array(nok);
  for (let i = 0; i < nok; i++) {
    xs[i] = Math.max(xs[i], 1e-5 * m);
    e[i] = Math.log(xs[i]) + logmdigamma(ds[i] / 2);
    emean += e[i];
  }
  emean /= nok;
  let evar = 0;
  let meanTrigamma = 0;
  for (let i = 0; i < nok; i++) {
    evar += (e[i] - emean) ** 2;
    meanTrigamma += trigamma(ds[i] / 2);
  }
  evar = evar / (nok - 1) - meanTrigamma / nok;
  if (evar > 0) {
    const df2 = 2 * trigammaInverse(evar);
    return {dfPrior: df2, varPrior: Math.exp(emean - logmdigamma(df2 / 2))};
  }
  let mean = 0;
  for (const v of xs) mean += v;
  return {dfPrior: Infinity, varPrior: mean / nok};
}

/**
 * Maximum-likelihood estimator of the scaled-F prior for unequal residual df —
 * `limma::fitFDistUnequalDF1` without a covariate, robust = FALSE.
 */
export function fitFDistUnequalDF1(x: Float64Array, df1In: Float64Array): VariancePrior {
  const n = x.length;
  const df1 = Float64Array.from(df1In);
  // Missing variances and near-zero df are carried at zero weight, as limma does.
  let priorWeights: Float64Array | null = null;
  const xv = Float64Array.from(x);
  for (let i = 0; i < n; i++) {
    if (Number.isNaN(xv[i]) || df1[i] < 0.01) {
      priorWeights ??= new Float64Array(n).fill(1);
      priorWeights[i] = 0;
      if (Number.isNaN(xv[i])) xv[i] = 0;
      if (df1[i] < 0.01) df1[i] = 1;
    }
  }
  const informative: number[] = [];
  for (let i = 0; i < n; i++)
    if (xv[i] > 0 && (priorWeights === null || priorWeights[i] !== 0)) informative.push(xv[i]);
  if (informative.length < 2) return {varPrior: NaN, dfPrior: NaN};

  const m = median(informative);
  const d1 = Float64Array.from(df1, (v) => v / 2);
  // Residual df take few distinct values, so the special functions of d1 are evaluated
  // once per value.
  const distinctD1 = [...new Set(d1)];
  const d1Slot = Int32Array.from(d1, (v) => distinctD1.indexOf(v));
  const logmdigammaD1 = distinctD1.map(logmdigamma);
  const invTrigammaD1 = distinctD1.map((v) => 1 / trigamma(v));
  const d1x = new Float64Array(n);
  let sw = 0;
  let swe = 0;
  for (let i = 0; i < n; i++) {
    const xpos = Math.max(xv[i], 1e-12 * m);
    d1x[i] = d1[i] * xpos;
    const e = Math.log(xpos) + logmdigammaD1[d1Slot[i]];
    const w = invTrigammaD1[d1Slot[i]] * (priorWeights ? priorWeights[i] : 1);
    sw += w;
    swe += w * e;
  }
  const emean = swe / sw;

  const lgammaRatio = new Float64Array(distinctD1.length);
  const minusTwiceLogLik = (par: number): number => {
    const d2 = par / (1 - par);
    const d2s20 = d2 * Math.exp(emean - logmdigamma(d2));
    const logD2s20 = Math.log(d2s20);
    const lgd2 = lgamma(d2);
    for (let u = 0; u < distinctD1.length; u++) lgammaRatio[u] = lgamma(distinctD1[u] + d2) - lgd2;
    let sum = 0;
    for (let i = 0; i < n; i++) {
      const w = priorWeights ? priorWeights[i] : 1;
      if (w === 0) continue;
      sum += w * (-(d1[i] + d2) * Math.log1p(d1x[i] / d2s20) - d1[i] * logD2s20 + lgammaRatio[d1Slot[i]]);
    }
    return -2 * sum;
  };
  const par = optimize(minusTwiceLogLik, 0.5, 0.9998);
  const d2 = par / (1 - par);
  return {dfPrior: 2 * d2, varPrior: Math.exp(emean - logmdigamma(d2))};
}

/**
 * Squeezes gene-wise variances towards a common prior — `limma::squeezeVar`
 * (no covariate, robust = FALSE, legacy = NULL).
 *
 * @param variances Sample variances s² (σ² from {@link lmFit}); NaN allowed where df = 0.
 * @param df Residual df of each variance.
 */
export function squeezeVar(variances: Float64Array, df: Float64Array): SqueezedVariances {
  const n = variances.length;
  if (n < 3) return {varPost: Float64Array.from(variances), varPrior: NaN, dfPrior: 0};
  const v = Float64Array.from(variances);
  let minDf = Infinity;
  let maxDf = -Infinity;
  for (let i = 0; i < n; i++) {
    if (df[i] === 0) v[i] = 0;
    else if (df[i] > 0) {
      minDf = Math.min(minDf, df[i]);
      maxDf = Math.max(maxDf, df[i]);
    }
  }
  const prior = minDf === maxDf ? fitFDist(v, df) : fitFDistUnequalDF1(v, df);
  if (Number.isNaN(prior.dfPrior)) throw new Error('Could not estimate prior df');
  const varPost = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    varPost[i] = Number.isFinite(prior.dfPrior) ?
      (df[i] * v[i] + prior.dfPrior * prior.varPrior) / (df[i] + prior.dfPrior) :
      prior.varPrior;
  }
  return {...prior, varPost};
}
