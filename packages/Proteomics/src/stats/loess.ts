/**
 * One-predictor local regression matching R's `loess(y ~ x, span, degree)` with
 * its defaults (family = "gaussian", surface = "interpolate", cell = 0.2).
 *
 * R does not fit at every point: it builds a k-d tree over x, fits the local
 * polynomial only at the cell vertices (value and slope), and evaluates by cubic
 * Hermite interpolation between them. Matching R's numbers means reproducing
 * that tree, so this follows the 1-D path of the dloess Fortran R ships
 * (`ehg126`/`ehg124`/`ehg125` build, `ehg127`/`ehg139` fit, `ehg128` evaluate).
 *
 * Derived from dloess by Cleveland, Grosse and Shyu:
 *   Copyright (c) 1989, 1992 by AT&T.
 *   Permission to use, copy, modify, and distribute this software for any
 *   purpose without fee is hereby granted, provided that this entire notice
 *   is included in all copies of any software which is or includes a copy
 *   or modification of this software and in all copies of the supporting
 *   documentation for such software.
 *   THIS SOFTWARE IS BEING PROVIDED "AS IS", WITHOUT ANY EXPRESS OR IMPLIED
 *   WARRANTY. IN PARTICULAR, NEITHER THE AUTHORS NOR AT&T MAKE ANY
 *   REPRESENTATION OR WARRANTY OF ANY KIND CONCERNING THE MERCHANTABILITY
 *   OF THIS SOFTWARE OR ITS FITNESS FOR ANY PARTICULAR PURPOSE.
 */

/** Options of {@link loessFitted}; the defaults are R's. */
export interface LoessOptions {
  span?: number;
  degree?: 0 | 1 | 2;
  cell?: number;
}

/** Fitted values of `loess(y ~ x)` at each x (R's `fitted()`). x and y must be finite. */
export function loessFitted(x: Float64Array, y: Float64Array, options: LoessOptions = {}): Float64Array {
  const {span = 0.75, degree = 2, cell = 0.2} = options;
  const n = x.length;
  const nf = Math.min(n, Math.floor(n * span + 1e-5));
  if (nf <= 0) throw new Error('span is too small');
  const sorted = Float64Array.from(x).sort();
  const tree = buildTree(sorted, Math.floor(n * (span * cell)), Math.max(200, n));
  const levels = distinctLevels(x, sorted);
  const dist = new Float64Array(n);
  const vval = tree.vertices.map((q) => localFit(x, y, levels, q, nf, span, degree, dist));
  const atLevel = levels.values.map((z) => evaluate(tree, vval, z));
  const out = new Float64Array(n);
  for (let i = 0; i < n; i++) out[i] = atLevel[levels.slot[i]];
  return out;
}

/** The distinct values of x and each point's index among them. A predictor such as
 * log2(peptide count) takes a few dozen values over 500K points, so per-point work that
 * depends on x alone is done once per value. */
interface Levels {
  values: Float64Array;
  slot: Int32Array;
}

function distinctLevels(x: Float64Array, sorted: Float64Array): Levels {
  let nv = 0;
  for (let i = 0; i < sorted.length; i++) if (i === 0 || sorted[i] !== sorted[i - 1]) nv++;
  const values = new Float64Array(nv);
  for (let i = 0, v = 0; i < sorted.length; i++) if (i === 0 || sorted[i] !== sorted[i - 1]) values[v++] = sorted[i];
  const slot = new Int32Array(x.length);
  for (let i = 0; i < x.length; i++) {
    let lo = 0;
    let hi = nv - 1;
    while (lo < hi) {
      const mid = (lo + hi) >> 1;
      if (values[mid] < x[i]) lo = mid + 1;
      else hi = mid;
    }
    slot[i] = lo;
  }
  return {values, slot};
}

interface KdTree {
  vertices: number[];
  /** Split value of an internal cell; NaN for a leaf. */
  split: number[];
  left: number[];
  right: number[];
  /** Lower and upper vertex index of each cell. */
  lower: number[];
  upper: number[];
}

/** `ehg126` + `ehg124` + `ehg125` for d = 1, on x sorted ascending. Ties at a split go to the upper cell. */
function buildTree(xs: Float64Array, fc: number, nvmax: number): KdTree {
  const n = xs.length;
  const alpha = xs[0];
  const beta = xs[n - 1];
  const mu = 0.005 * Math.max(beta - alpha, 1e-10 * Math.max(Math.abs(alpha), Math.abs(beta)) + 1e-30);
  const t: KdTree = {vertices: [alpha - mu, beta + mu], split: [], left: [], right: [], lower: [0], upper: [1]};
  const lo = [0];
  const hi = [n - 1];
  const ncmax = nvmax;
  for (let p = 0; p < lo.length; p++) {
    const l = lo[p];
    const u = hi[p];
    t.split[p] = NaN;
    const diam = t.vertices[t.upper[p]] - t.vertices[t.lower[p]];
    if (u - l + 1 <= fc || diam <= 0) continue;
    if (ncmax < lo.length + 2 || nvmax < t.vertices.length + 1) continue;
    let m = (l + u) >> 1;
    for (let offset = 0; m + offset < u && m + offset >= l;) {
      if (xs[m + offset] !== xs[m + offset + 1]) {
        m += offset;
        break;
      }
      offset = -offset;
      if (offset >= 0) offset++;
    }
    const xi = xs[m];
    if (t.vertices[t.lower[p]] === xi || t.vertices[t.upper[p]] === xi) continue;
    t.split[p] = xi;
    let vi = t.vertices.indexOf(xi);
    if (vi < 0) vi = t.vertices.push(xi) - 1;
    t.left[p] = lo.length;
    lo.push(l); hi.push(m);
    t.lower.push(t.lower[p]); t.upper.push(vi);
    t.right[p] = lo.length;
    lo.push(m + 1); hi.push(u);
    t.lower.push(vi); t.upper.push(t.upper[p]);
  }
  return t;
}

/** `ehg128` for d = 1: cubic Hermite interpolation inside the enclosing leaf cell. */
function evaluate(t: KdTree, vval: [number, number][], z: number): number {
  let j = 0;
  while (!Number.isNaN(t.split[j])) j = z <= t.split[j] ? t.left[j] : t.right[j];
  const v0 = t.vertices[t.lower[j]];
  const v1 = t.vertices[t.upper[j]];
  const [g0, s0] = vval[t.lower[j]];
  const [g1, s1] = vval[t.upper[j]];
  const h = (z - v0) / (v1 - v0);
  const phi0 = (1 - h) ** 2 * (1 + 2 * h);
  const phi1 = h ** 2 * (3 - 2 * h);
  const psi0 = h * (1 - h) ** 2;
  const psi1 = h ** 2 * (h - 1);
  return phi0 * g0 + phi1 * g1 + (psi0 * s0 + psi1 * s1) * (v1 - v0);
}

/** k-th smallest (0-based) of `a`, which it reorders. */
function select(a: Float64Array, k: number): number {
  let l = 0;
  let r = a.length - 1;
  while (l < r) {
    const pivot = a[k];
    let i = l;
    let j = r;
    while (i <= j) {
      while (a[i] < pivot) i++;
      while (pivot < a[j]) j--;
      if (i <= j) {
        const tmp = a[i]; a[i] = a[j]; a[j] = tmp;
        i++; j--;
      }
    }
    if (j < k) l = i;
    if (k < i) r = j;
  }
  return a[k];
}

/**
 * `ehg127`: tricube-weighted polynomial fit on the `nf` nearest points to `q`,
 * returning the fitted value and slope at q. Columns are equilibrated and the
 * system solved through the SVD of R with R's pseudo-inverse cut-off, so a
 * near-singular neighbourhood (few distinct x) resolves the way R's does.
 */
function localFit(x: Float64Array, y: Float64Array, levels: Levels, q: number, nf: number, span: number,
  degree: number, dist: Float64Array): [number, number] {
  const n = x.length;
  for (let i = 0; i < n; i++) dist[i] = (x[i] - q) ** 2;
  const rho = select(Float64Array.from(dist), nf - 1) * Math.max(1, span);
  if (!(rho > 0)) throw new Error('span too small: no points in a local neighbourhood');
  const k = degree + 1;
  // Weight and weighted design row per distinct x, as each point would compute them.
  const nv = levels.values.length;
  const wAt = new Float64Array(nv);
  const bAt = new Float64Array(nv * k);
  for (let v = 0; v < nv; v++) {
    const dx = levels.values[v] - q;
    const w = Math.sqrt((1 - Math.sqrt(dx ** 2 / rho) ** 3) ** 3);
    wAt[v] = w;
    for (let c = 0, p = 1; c < k; c++, p *= dx) bAt[v * k + c] = w * p;
  }
  let m = 0;
  for (let i = 0; i < n; i++) if (dist[i] < rho) m++;
  // Weighted design b (column-major m × k) and response eta.
  const b = new Float64Array(m * k);
  const eta = new Float64Array(m);
  for (let i = 0, r = 0; i < n; i++) {
    if (!(dist[i] < rho)) continue;
    const v = levels.slot[i];
    for (let c = 0; c < k; c++) b[c * m + r] = bAt[v * k + c];
    eta[r++] = wAt[v] * y[i];
  }
  const colnor = new Float64Array(k);
  for (let c = 0; c < k; c++) {
    let s = 0;
    for (let r = 0; r < m; r++) s += b[c * m + r] ** 2;
    s = Math.sqrt(s);
    colnor[c] = s > 0 ? s : 1;
    if (s > 0) for (let r = 0; r < m; r++) b[c * m + r] /= s;
  }
  // Householder QR of b; apply Qᵀ to eta.
  const R = new Float64Array(k * k);
  for (let c = 0; c < Math.min(k, m); c++) {
    let norm = 0;
    for (let r = c; r < m; r++) norm += b[c * m + r] ** 2;
    norm = Math.sqrt(norm);
    if (norm === 0) continue;
    const alpha = b[c * m + c] > 0 ? -norm : norm;
    b[c * m + c] -= alpha;
    let vnorm2 = 0;
    for (let r = c; r < m; r++) vnorm2 += b[c * m + r] ** 2;
    for (let cc = c + 1; cc < k; cc++) {
      let dot = 0;
      for (let r = c; r < m; r++) dot += b[c * m + r] * b[cc * m + r];
      const f = 2 * dot / vnorm2;
      for (let r = c; r < m; r++) b[cc * m + r] -= f * b[c * m + r];
    }
    let dot = 0;
    for (let r = c; r < m; r++) dot += b[c * m + r] * eta[r];
    const f = 2 * dot / vnorm2;
    for (let r = c; r < m; r++) eta[r] -= f * b[c * m + r];
    b[c * m + c] = alpha;
  }
  for (let i = 0; i < Math.min(k, m); i++)
    for (let j = i; j < k; j++) R[i * k + j] = b[j * m + i];

  const {u, sigma, v} = svd(R, k);
  const sigmaMax = Math.max(...sigma);
  const tol = sigmaMax * 100 * Number.EPSILON;
  const coef = new Float64Array(k);
  for (let j = 0; j < k; j++) {
    if (!(tol < sigma[j])) continue;
    let g = 0;
    for (let i = 0; i < k; i++) g += u[i * k + j] * eta[i];
    g /= sigma[j];
    for (let i = 0; i < k; i++) coef[i] += v[i * k + j] * g;
  }
  return [coef[0] / colnor[0], k > 1 ? coef[1] / colnor[1] : 0];
}

/** One-sided Jacobi SVD of a small square matrix A (row-major k × k): A = U Σ Vᵀ. */
function svd(A: Float64Array, k: number): {u: Float64Array; sigma: Float64Array; v: Float64Array} {
  const u = Float64Array.from(A);
  const v = new Float64Array(k * k);
  for (let i = 0; i < k; i++) v[i * k + i] = 1;
  for (let sweep = 0; sweep < 60; sweep++) {
    let rotated = false;
    for (let p = 0; p < k - 1; p++) {
      for (let q = p + 1; q < k; q++) {
        let alpha = 0; let beta = 0; let gamma = 0;
        for (let i = 0; i < k; i++) {
          alpha += u[i * k + p] ** 2;
          beta += u[i * k + q] ** 2;
          gamma += u[i * k + p] * u[i * k + q];
        }
        if (Math.abs(gamma) <= 1e-15 * Math.sqrt(alpha * beta)) continue;
        rotated = true;
        const zeta = (beta - alpha) / (2 * gamma);
        const t = Math.sign(zeta || 1) / (Math.abs(zeta) + Math.sqrt(1 + zeta * zeta));
        const c = 1 / Math.sqrt(1 + t * t);
        const s = c * t;
        for (let i = 0; i < k; i++) {
          const up = u[i * k + p]; const uq = u[i * k + q];
          u[i * k + p] = c * up - s * uq; u[i * k + q] = s * up + c * uq;
          const vp = v[i * k + p]; const vq = v[i * k + q];
          v[i * k + p] = c * vp - s * vq; v[i * k + q] = s * vp + c * vq;
        }
      }
    }
    if (!rotated) break;
  }
  const sigma = new Float64Array(k);
  for (let j = 0; j < k; j++) {
    let s = 0;
    for (let i = 0; i < k; i++) s += u[i * k + j] ** 2;
    sigma[j] = Math.sqrt(s);
    if (sigma[j] > 0) for (let i = 0; i < k; i++) u[i * k + j] /= sigma[j];
  }
  return {u, sigma, v};
}
