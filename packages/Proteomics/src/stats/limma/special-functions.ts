// SPDX-License-Identifier: GPL-3.0-only
// Translated from limma::trigammaInverse (GPL >= 2) and statmod::logmdigamma (Gordon Smyth et al., GPL-2 | GPL-3).
// Licensed under GPL-3.0, not the repository MIT license: see CREDITS.md and LICENSES/GPL-3.0.txt.
/**
 * Special functions at the precision limma's empirical Bayes needs.
 *
 * sci-comp's `distributions` wraps jstat, whose incomplete beta stops at a
 * 3e-7 relative tolerance (Numerical Recipes `betacf`). Moderated-t p-values
 * reach 1e-12 and below, so they are computed here to ~1e-14 instead.
 */

const LN_SQRT_2PI = 0.5 * Math.log(2 * Math.PI);

/** ln Γ(x) for x > 0: recurrence up to x ≥ 15, then the Stirling series. */
export function lgamma(x: number): number {
  let shift = 0;
  while (x < 15) {
    shift += Math.log(x);
    x += 1;
  }
  const x2 = 1 / (x * x);
  const series = (1 / 12 + x2 * (-1 / 360 + x2 * (1 / 1260 + x2 * (-1 / 1680 + x2 * (1 / 1188))))) / x;
  return (x - 0.5) * Math.log(x) - x + LN_SQRT_2PI + series - shift;
}

/** Digamma ψ(x) for x > 0. */
export function digamma(x: number): number {
  let acc = 0;
  while (x < 10) {
    acc -= 1 / x;
    x += 1;
  }
  const x2 = 1 / (x * x);
  return acc + Math.log(x) - 0.5 / x -
    x2 * (1 / 12 - x2 * (1 / 120 - x2 * (1 / 252 - x2 * (1 / 240 - x2 * (1 / 132 - x2 * 691 / 32760)))));
}

/** Trigamma ψ′(x) for x > 0. */
export function trigamma(x: number): number {
  let acc = 0;
  while (x < 10) {
    acc += 1 / (x * x);
    x += 1;
  }
  const x2 = 1 / (x * x);
  return acc + 1 / x + x2 / 2 +
    (1 / 6 - x2 * (1 / 30 - x2 * (1 / 42 - x2 * (1 / 30 - x2 * (5 / 66 - x2 * 691 / 2730))))) * x2 / x;
}

/** Tetragamma ψ″(x) for x > 0 — R's `psigamma(x, deriv = 2)`. */
export function tetragamma(x: number): number {
  let acc = 0;
  while (x < 10) {
    acc -= 2 / (x * x * x);
    x += 1;
  }
  const x2 = 1 / (x * x);
  return acc - x2 - x2 / x -
    x2 * x2 * (1 / 2 - x2 * (1 / 6 - x2 * (1 / 6 - x2 * (3 / 10 - x2 * (5 / 6 - x2 * 691 / 210)))));
}

/** log(x) − ψ(x), port of `statmod::logmdigamma` (avoids cancellation for large x). */
export function logmdigamma(x: number): number {
  if (!(x > 0)) return NaN;
  if (x < 5) {
    return Math.log(x / (x + 5)) + logmdigamma(x + 5) +
      1 / x + 1 / (x + 1) + 1 / (x + 2) + 1 / (x + 3) + 1 / (x + 4);
  }
  const t = 1 / (x * x);
  const tail = t * (-1 / 12 + t * (1 / 120 + t * (-1 / 252 + t * (1 / 240 + t * (-1 / 132 +
    t * (691 / 32760 + t * (-1 / 12 + 3617 * t / 8160)))))));
  return 1 / (2 * x) - tail;
}

/** Inverse of trigamma by Newton's method — port of `limma::trigammaInverse`. */
export function trigammaInverse(x: number): number {
  if (Number.isNaN(x) || x < 0) return NaN;
  if (x > 1e7) return 1 / Math.sqrt(x);
  if (x < 1e-6) return 1 / x;
  let y = 0.5 + 1 / x;
  for (let iter = 0; iter <= 50; iter++) {
    const tri = trigamma(y);
    const dif = tri * (1 - tri / x) / tetragamma(y);
    y += dif;
    if (-dif / y < 1e-8) break;
  }
  return y;
}

/** Continued fraction for the incomplete beta (modified Lentz). */
function betaContinuedFraction(x: number, a: number, b: number): number {
  const tiny = 1e-300;
  let c = 1;
  let d = 1 - (a + b) * x / (a + 1);
  if (Math.abs(d) < tiny) d = tiny;
  d = 1 / d;
  let h = d;
  for (let m = 1; m <= 10000; m++) {
    const m2 = 2 * m;
    let aa = m * (b - m) * x / ((a + m2 - 1) * (a + m2));
    d = 1 + aa * d;
    if (Math.abs(d) < tiny) d = tiny;
    c = 1 + aa / c;
    if (Math.abs(c) < tiny) c = tiny;
    d = 1 / d;
    h *= d * c;
    aa = -(a + m) * (a + b + m) * x / ((a + m2) * (a + m2 + 1));
    d = 1 + aa * d;
    if (Math.abs(d) < tiny) d = tiny;
    c = 1 + aa / c;
    if (Math.abs(c) < tiny) c = tiny;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < 1e-16) break;
  }
  return h;
}

/**
 * Regularised incomplete beta I_x(a, b), taking both `x` and `y = 1 − x` so a
 * caller that knows `y` exactly (e.g. t²/(ν+t²)) loses nothing to cancellation.
 */
export function incompleteBeta(x: number, y: number, a: number, b: number,
  logBeta: number = lgamma(a) + lgamma(b) - lgamma(a + b)): number {
  if (x <= 0) return 0;
  if (y <= 0) return 1;
  const logFront = a * Math.log(x) + b * Math.log(y) - logBeta;
  if (x < (a + 1) / (a + b + 2))
    return Math.exp(logFront) * betaContinuedFraction(x, a, b) / a;
  return 1 - Math.exp(logFront) * betaContinuedFraction(y, b, a) / b;
}

/** ln B(ν/2, 1/2) by ν. A gene set's df take a handful of values, and the three lgamma
 * calls cost about as much as the continued fraction. */
const logBetaByDf = new Map<number, number>();

/** Two-sided Student-t p-value, 2·P(T_ν > |t|) — R's `2 * pt(-abs(t), df)`. */
export function studentTTwoSided(t: number, df: number): number {
  if (Number.isNaN(t) || Number.isNaN(df)) return NaN;
  if (!Number.isFinite(df)) return erfcHalfSqrt2(Math.abs(t));
  const t2 = t * t;
  let logBeta = logBetaByDf.get(df);
  if (logBeta === undefined) {
    if (logBetaByDf.size > 1024) logBetaByDf.clear();
    logBeta = lgamma(df / 2) + lgamma(0.5) - lgamma(df / 2 + 0.5);
    logBetaByDf.set(df, logBeta);
  }
  return incompleteBeta(df / (df + t2), t2 / (df + t2), df / 2, 0.5, logBeta);
}

/** 2·(1 − Φ(|z|)) for the infinite-df limit. */
function erfcHalfSqrt2(z: number): number {
  // P(χ²₁ > z²) = Q(1/2, z²/2); continued fraction of the upper incomplete gamma.
  const x = z * z / 2;
  if (x === 0) return 1;
  if (x < 1.5) return 1 - lowerGammaHalfSeries(x);
  const tiny = 1e-300;
  let b = x + 0.5;
  let c = 1 / tiny;
  let d = 1 / b;
  let h = d;
  for (let i = 1; i <= 10000; i++) {
    const an = -i * (i - 0.5);
    b += 2;
    d = an * d + b;
    if (Math.abs(d) < tiny) d = tiny;
    c = b + an / c;
    if (Math.abs(c) < tiny) c = tiny;
    d = 1 / d;
    const del = d * c;
    h *= del;
    if (Math.abs(del - 1) < 1e-16) break;
  }
  return Math.exp(-x + 0.5 * Math.log(x) - lgamma(0.5)) * h;
}

/** Regularised lower incomplete gamma P(1/2, x) by series. */
function lowerGammaHalfSeries(x: number): number {
  let ap = 0.5;
  let del = 1 / 0.5;
  let sum = del;
  for (let n = 0; n < 10000; n++) {
    ap += 1;
    del *= x / ap;
    sum += del;
    if (Math.abs(del) < Math.abs(sum) * 1e-16) break;
  }
  return sum * Math.exp(-x + 0.5 * Math.log(x) - lgamma(0.5));
}
