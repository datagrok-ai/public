// SPDX-License-Identifier: GPL-3.0-only
// Translated from limma::lmFit (limma 3.68, Gordon Smyth et al., GPL >= 2).
// Licensed under GPL-3.0, not the repository MIT license: see CREDITS.md and LICENSES/GPL-3.0.txt.
/**
 * Gene-wise linear model fits — port of `limma::lmFit` (its `lm.series` path,
 * unweighted). Each gene is fitted on its observed samples only, so a gene with
 * missing values gets its own residual df, exactly as limma does.
 *
 * The QR follows LINPACK `dqrdc2` (R's `lm.fit`, tol = 1e-7): Householder
 * reflections with limited pivoting that moves a negligible column to the end.
 * That pivoting is what decides which coefficients are estimable when a gene is
 * missing a whole group. Genes share a factorisation when they share a
 * missingness pattern, so a complete matrix costs one QR in total.
 */

/** Result of {@link lmFit}. Per-gene × per-coefficient arrays are row-major. */
export interface LmFit {
  nGenes: number;
  nCoef: number;
  /** Estimated coefficients; NaN where a coefficient is not estimable for that gene. */
  coefficients: Float64Array;
  /** Unscaled standard errors, sqrt(diag((XᵀX)⁻¹)); NaN where not estimable. */
  stdevUnscaled: Float64Array;
  /** Residual standard deviation; NaN when the gene has no residual df. */
  sigma: Float64Array;
  /** Residual degrees of freedom (observed samples − rank). */
  dfResidual: Float64Array;
}

const QR_TOL = 1e-7;

interface PatternQr {
  /** Observed sample indices. */
  obs: Int32Array;
  n: number;
  /** Householder vectors and R, column-major n × p. */
  qr: Float64Array;
  qraux: Float64Array;
  /** pivot[j] = original column at position j. */
  pivot: Int32Array;
  rank: number;
  /** sqrt(diag((RᵀR)⁻¹)) for the first `rank` pivoted columns. */
  stdevUnscaled: Float64Array;
}

function norm(a: Float64Array, from: number, to: number): number {
  let s = 0;
  for (let i = from; i < to; i++) s += a[i] * a[i];
  return Math.sqrt(s);
}

function factorize(design: number[][], obs: Int32Array, p: number): PatternQr {
  const n = obs.length;
  const qr = new Float64Array(n * p);
  for (let j = 0; j < p; j++)
    for (let i = 0; i < n; i++) qr[j * n + i] = design[obs[i]][j];
  const qraux = new Float64Array(p);
  const work1 = new Float64Array(p);
  const work2 = new Float64Array(p);
  const pivot = new Int32Array(p);
  for (let j = 0; j < p; j++) {
    pivot[j] = j;
    qraux[j] = norm(qr, j * n, j * n + n);
    work1[j] = qraux[j];
    work2[j] = qraux[j] === 0 ? 1 : qraux[j];
  }
  const col = new Float64Array(n);
  let k = p + 1;
  const lup = Math.min(n, p);
  for (let l = 0; l < lup; l++) {
    // Cycle negligible columns to the end (dqrdc2's limited pivoting).
    while (l + 1 < k && qraux[l] < work2[l] * QR_TOL) {
      col.set(qr.subarray(l * n, l * n + n));
      const [qa, w1, w2, pv] = [qraux[l], work1[l], work2[l], pivot[l]];
      for (let j = l + 1; j < p; j++) {
        qr.copyWithin((j - 1) * n, j * n, j * n + n);
        qraux[j - 1] = qraux[j]; work1[j - 1] = work1[j]; work2[j - 1] = work2[j]; pivot[j - 1] = pivot[j];
      }
      qr.set(col, (p - 1) * n);
      qraux[p - 1] = qa; work1[p - 1] = w1; work2[p - 1] = w2; pivot[p - 1] = pv;
      k--;
    }
    if (l === n - 1) break;
    const cl = l * n;
    let nrmxl = norm(qr, cl + l, cl + n);
    if (nrmxl === 0) continue;
    if (qr[cl + l] !== 0) nrmxl = Math.sign(qr[cl + l]) * Math.abs(nrmxl);
    for (let i = l; i < n; i++) qr[cl + i] /= nrmxl;
    qr[cl + l] += 1;
    for (let j = l + 1; j < p; j++) {
      const cj = j * n;
      let dot = 0;
      for (let i = l; i < n; i++) dot += qr[cl + i] * qr[cj + i];
      const t = -dot / qr[cl + l];
      for (let i = l; i < n; i++) qr[cj + i] += t * qr[cl + i];
      if (qraux[j] === 0) continue;
      const tt = Math.max(1 - (Math.abs(qr[cj + l]) / qraux[j]) ** 2, 0);
      if (Math.abs(tt) < 1e-6) {
        qraux[j] = norm(qr, cj + l + 1, cj + n);
        work1[j] = qraux[j];
      } else
        qraux[j] *= Math.sqrt(tt);
    }
    qraux[l] = qr[cl + l];
    qr[cl + l] = -nrmxl;
  }
  const rank = Math.min(k - 1, n);

  // (RᵀR)⁻¹ diagonal = squared row norms of R⁻¹ (R is upper triangular).
  const rinv = new Float64Array(rank * rank);
  for (let j = 0; j < rank; j++) {
    rinv[j * rank + j] = 1 / qr[j * n + j];
    for (let i = j - 1; i >= 0; i--) {
      let s = 0;
      for (let m = i + 1; m <= j; m++) s += qr[m * n + i] * rinv[m * rank + j];
      rinv[i * rank + j] = -s / qr[i * n + i];
    }
  }
  const stdevUnscaled = new Float64Array(rank);
  for (let i = 0; i < rank; i++) {
    let s = 0;
    for (let j = i; j < rank; j++) s += rinv[i * rank + j] ** 2;
    stdevUnscaled[i] = Math.sqrt(s);
  }
  return {obs, n, qr, qraux, pivot, rank, stdevUnscaled};
}

/**
 * Fits `y_g = X β_g + ε` for every gene g.
 *
 * @param expr Expression values, genes × samples row-major; NaN marks a missing value.
 * @param nSamples Number of samples (columns of `expr`, rows of `design`).
 * @param design Design matrix, one row per sample.
 */
export function lmFit(expr: Float64Array, nSamples: number, design: number[][]): LmFit {
  const nGenes = expr.length / nSamples;
  const p = design[0].length;
  const coefficients = new Float64Array(nGenes * p).fill(NaN);
  const stdevUnscaled = new Float64Array(nGenes * p).fill(NaN);
  const sigma = new Float64Array(nGenes).fill(NaN);
  const dfResidual = new Float64Array(nGenes);

  const patterns = new Map<number | string, PatternQr>();
  const mask = new Uint8Array(nSamples);
  const y = new Float64Array(nSamples);
  // A number key is exact up to 2^53, i.e. 53 samples; past that, a string.
  const numericKey = nSamples <= 53;
  for (let g = 0; g < nGenes; g++) {
    const row = g * nSamples;
    let nObs = 0;
    let bits = 0;
    for (let s = 0; s < nSamples; s++) {
      mask[s] = Number.isFinite(expr[row + s]) ? 1 : 0;
      nObs += mask[s];
      bits = bits * 2 + mask[s];
    }
    if (nObs === 0) continue;
    const key = numericKey ? bits : mask.join('');
    let f = patterns.get(key);
    if (f === undefined) {
      const obs = new Int32Array(nObs);
      for (let s = 0, i = 0; s < nSamples; s++) if (mask[s]) obs[i++] = s;
      f = factorize(design, obs, p);
      patterns.set(key, f);
    }
    const {n, qr, qraux, pivot, rank, obs} = f;
    for (let i = 0; i < n; i++) y[i] = expr[row + obs[i]];

    // effects = Qᵀy (LINPACK dqrsl).
    for (let l = 0; l < Math.min(rank, n - 1); l++) {
      if (qraux[l] === 0) continue;
      const cl = l * n;
      const diag = qr[cl + l];
      qr[cl + l] = qraux[l];
      let dot = 0;
      for (let i = l; i < n; i++) dot += qr[cl + i] * y[i];
      const t = -dot / qr[cl + l];
      for (let i = l; i < n; i++) y[i] += t * qr[cl + i];
      qr[cl + l] = diag;
    }
    // Back-substitute R β = effects[0:rank].
    for (let i = rank - 1; i >= 0; i--) {
      let s = y[i];
      for (let m = i + 1; m < rank; m++) s -= qr[m * n + i] * coefficients[g * p + pivot[m]];
      coefficients[g * p + pivot[i]] = s / qr[i * n + i];
      stdevUnscaled[g * p + pivot[i]] = f.stdevUnscaled[i];
    }
    const df = n - rank;
    dfResidual[g] = df;
    if (df > 0) {
      let rss = 0;
      for (let i = rank; i < n; i++) rss += y[i] * y[i];
      sigma[g] = Math.sqrt(rss / df);
    }
  }
  return {nGenes, nCoef: p, coefficients, stdevUnscaled, sigma, dfResidual};
}
