import {CycleSeries, Injection, InjectionWindow} from './types';

/**
 * A response drop larger than this fraction of the cycle's range is the regeneration (the surface
 * stripped back to its baseline); the cycle is fitted only up to the sample before it. Biacore X100
 * cycle exports carry capture, injection and regeneration in one trace (a measured run: a ~3200 RU drop
 * against a ~3200 RU range, over one or two samples); an aligned T200 export has no drop above 0.1
 * of its range.
 */
const REGENERATION_DROP_FRACTION = 0.5;
/** The regeneration drop may take this many samples, and the response stays down for the next
 * {@link REGENERATION_HOLD} (an injection spike comes straight back). */
const REGENERATION_SPAN = 5;
const REGENERATION_HOLD = 20;

/** The injection end is searched for this many seconds after its start, past the injection's own
 * refractive-index jump at the start. */
const START_GUARD_S = 5;

/** Unaligned cycles: spikes shorter than this many samples on each side are filtered out. */
const MEDIAN_HALF_WIDTH = 3;
/** Unaligned cycles: slopes are taken over this many seconds. */
const SLOPE_S = 10;
/** Unaligned cycles: an injection boundary keeps the cycles apart for at least this long; a flow
 * spike does not. */
const EVENT_S = 20;
/** Unaligned cycles: the shortest injection. */
const MIN_INJECTION_S = 30;
/** Unaligned cycles: the start and end must move the cycles in opposite directions at least this
 * consistently (Pearson correlation of their per-cycle changes), and their pair must score this
 * many times the next best pair. */
const MAX_START_END_CORRELATION = -0.7;
const MIN_PAIR_MARGIN = 2;

/** Single-cycle runs: a sample-to-sample change this many times the cycle's typical one, in most
 * cycles at once, is a flow spike; the flow switches at every injection boundary, blanks included. */
const SPIKE_FACTOR = 8;
/** Single-cycle runs: samples closer than this many seconds belong to one spike. */
const SPIKE_GAP_S = 5;
/** Single-cycle runs: the slopes either side of a spike skip this many seconds next to it. */
const SPIKE_GUARD_S = 2;
/** Single-cycle runs: the injections share one contact time to within this many seconds. */
const CONTACT_TOLERANCE_S = 10;

/**
 * Finds the analyte injection shared by the cycles.
 *
 * Biacore exports aligned at the injection start (T200 "Cycle: N" curves; time runs from about
 * -60 s) put the injection start at 0. Its end is where the bulk refractive index steps back as
 * buffer replaces analyte: the largest sample-to-sample jump after the start, taken in each cycle
 * and agreed on by the median. Exports that are not aligned (X100 cycle curves, from 1 s, with the
 * capture and regeneration in the trace) are read by {@link contrastWindow}; when it finds no single
 * injection (a single-cycle kinetics run injects several times), `source` is `'none'` and the user
 * sets the window.
 */
export function detectInjectionWindow(cycles: CycleSeries[]): InjectionWindow {
  const usable = cycles.filter((c) => c.t.length > 2);
  const dataEnd = median(usable.map(regenerationCut).filter((v): v is number => v !== null));
  const count = Math.max(0, ...usable.map((c) => c.steps?.length ?? 0));
  if (count > 1) {
    const injections = spikeInjections(usable, count, dataEnd);
    if (injections === null)
      return {start: null, end: null, dataEnd, source: 'none'};
    const [first, last] = [injections[0], injections[count - 1]];
    return {start: first.start, end: last.end, dataEnd, injections, source: 'flow-spikes'};
  }
  const aligned = usable.length > 0 && usable.every((c) => c.t[0] < 0 && c.t[c.t.length - 1] > 0);
  if (!aligned) {
    const w = contrastWindow(usable, dataEnd);
    return w === null ? {start: null, end: null, dataEnd, source: 'none'} :
      {...w, dataEnd, source: 'cycle-contrast'};
  }

  const start = 0;
  const ends: number[] = [];
  for (const c of usable) {
    const last = dataEnd ?? c.t[c.t.length - 1];
    let best = -1;
    let bestJump = 0;
    for (let i = 0; i + 1 < c.t.length; i++) {
      if (c.t[i] <= start + START_GUARD_S || c.t[i + 1] >= last)
        continue;
      const jump = Math.abs(c.y[i + 1] - c.y[i]);
      if (jump > bestJump) {
        bestJump = jump;
        best = i;
      }
    }
    if (best >= 0)
      ends.push(c.t[best]);
  }
  const end = median(ends);
  return {start, end, dataEnd, source: end === null ? 'none' : 'aligned-export'};
}

/**
 * The injection of unaligned cycles, read off how the cycles differ. Everything but the analyte is
 * common to the cycles of a run (the capture, the drift, the flow spikes) while the analyte response
 * grows with its concentration, so the injection is where the cycles' slopes part: at its start the
 * concentrated cycles rise, at its end the same cycles fall. Candidates are the times the slopes stay
 * apart for {@link EVENT_S} after the capture has settled; the window is the pair whose per-cycle
 * changes are most opposed. Null when no pair stands out (fewer than 3 cycles, a single-cycle
 * kinetics run).
 */
function contrastWindow(cycles: CycleSeries[], dataEnd: number | null): {start: number, end: number} | null {
  const lengths = cycles.map((c) => c.t.length);
  const typical = median(lengths) ?? 0;
  const run = cycles.filter((c) => c.t.length >= 0.8 * typical);
  if (run.length < 3)
    return null;
  const dt = median(run.map((c) => (c.t[c.t.length - 1] - c.t[0]) / (c.t.length - 1)))!;
  const t0 = Math.max(...run.map((c) => c.t[0]));
  const t1 = Math.min(...run.map((c) => Math.min(c.t[c.t.length - 1], regenerationCut(c) ?? Infinity)),
    dataEnd ?? Infinity);
  const n = Math.floor((t1 - t0) / dt) + 1;
  const w = Math.round(SLOPE_S / dt);
  const a = Math.round(EVENT_S / dt);
  if (n < 2 * (w + a) + MIN_INJECTION_S / dt)
    return null;
  const time = (i: number) => t0 + i * dt;
  const ys = run.map((c) => medianFilter(resample(c, t0, dt, n), MEDIAN_HALF_WIDTH));

  // slope of each cycle over the next w samples, and how far apart the cycles' slopes are
  const m = n - w;
  const slopes = ys.map((y) => Float64Array.from({length: m}, (_, i) => (y[i + w] - y[i]) / (w * dt)));
  const spread = Float64Array.from({length: m}, (_, i) => iqr(slopes.map((s) => s[i])));
  const common = Float64Array.from({length: m}, (_, i) => median(slopes.map((s) => s[i]))!);

  // settled once the slopes agree again after the capture
  const k = captureEnd(common);
  const quiet = 3 * (median(Array.from(spread.subarray(k))) ?? 0);
  let settled = k;
  while (settled < m - w && spread.subarray(settled, settled + w).some((v) => v >= quiet))
    settled++;

  const score = new Float64Array(m);
  for (let i = settled; i < m - a; i++) {
    const before = Array.from(spread.subarray(Math.max(settled, i - 2 * a), Math.max(settled + 1, i - w / 2)));
    score[i] = mean(spread.subarray(i, i + a)) - (median(before) ?? 0);
  }
  const candidates: number[] = [];
  const byScore = Array.from({length: m - a - settled}, (_, j) => settled + j).sort((x, y) => score[y] - score[x]);
  for (const i of byScore) {
    if (score[i] <= 0 || candidates.length === 8)
      break;
    if (candidates.every((j) => Math.abs(i - j) * dt > EVENT_S + 5))
      candidates.push(i);
  }

  const change = (i: number) => {
    const d = ys.map((y) => y[Math.min(n - 1, i + a)] - y[i]);
    const mid = median(d)!;
    return d.map((v) => v - mid);
  };
  const pairs: {s: number, e: number, r: number, value: number}[] = [];
  for (const s of candidates) {
    for (const e of candidates) {
      if ((e - s) * dt < MIN_INJECTION_S)
        continue;
      const r = correlation(change(s), change(e));
      pairs.push({s, e, r, value: -r * (score[s] + score[e])});
    }
  }
  pairs.sort((x, y) => y.value - x.value);
  const [best, next] = pairs;
  const ambiguous = next !== undefined && next.value > 0 && best.value < MIN_PAIR_MARGIN * next.value;
  if (!best || best.r > MAX_START_END_CORRELATION || ambiguous)
    return null;
  return {start: time(stepAt(ys, best.s, a)), end: time(stepAt(ys, best.e, a))};
}

/**
 * The `count` injections of a single-cycle kinetics run (its layout lists a concentration per
 * injection). The flow switches at every injection start and end, so each boundary is a spike in
 * nearly every cycle, blanks included; washes make spikes too. After a start the analyte cycles,
 * less their buffer blank, rise faster than before it, after an end they fall faster: the
 * injections are the `count` spike pairs after the capture, in order and with one shared contact
 * time, whose slope changes add up the most. Null when no such series exists.
 */
function spikeInjections(cycles: CycleSeries[], count: number, dataEnd: number | null): Injection[] | null {
  const typical = median(cycles.map((c) => c.t.length)) ?? 0;
  const run = cycles.filter((c) => c.t.length >= 0.8 * typical);
  if (run.length < 3)
    return null;
  const dt = median(run.map((c) => (c.t[c.t.length - 1] - c.t[0]) / (c.t.length - 1)))!;
  const t0 = Math.max(...run.map((c) => c.t[0]));
  const t1 = Math.min(...run.map((c) => Math.min(c.t[c.t.length - 1], regenerationCut(c) ?? Infinity)),
    dataEnd ?? Infinity);
  const n = Math.floor((t1 - t0) / dt) + 1;
  const time = (i: number) => t0 + i * dt;
  const ys = run.map((c) => resample(c, t0, dt, n));

  // spikes: the cycles' sample-to-sample changes, each against its typical change, median over cycles
  const steps = ys.map((y) => {
    const d = Float64Array.from({length: n - 1}, (_, i) => Math.abs(y[i + 1] - y[i]));
    const scale = median(Array.from(d)) || 1;
    return d.map((v) => v / scale);
  });
  const w = Math.round(SLOPE_S / dt);
  const g = Math.round(SPIKE_GUARD_S / dt);
  const common = Float64Array.from({length: n - w}, (_, i) => median(ys.map((y) => y[i + w] - y[i]))!);
  const spikes: number[] = [];
  for (let i = Math.max(w + g, captureEnd(common) + w); i < n - 1 - w - g; i++) {
    if (median(steps.map((s) => s[i]))! > SPIKE_FACTOR && !(i - spikes[spikes.length - 1] <= SPIKE_GAP_S / dt))
      spikes.push(i);
  }

  // how much faster the analyte cycles, less their analyte's blank, rise after a spike than before it
  const blanks = run.filter((c) => c.concentration === 0);
  const contrast = run.flatMap((c, k) => {
    if (!(c.concentration > 0))
      return [];
    const own = blanks.filter((b) => b.analyte === c.analyte);
    const blank = own.filter((b) => b.cycle < c.cycle).pop() ?? own.find((b) => b.cycle > c.cycle);
    const b = blank ? ys[run.indexOf(blank)] : null;
    return [Float64Array.from(ys[k], (v, i) => v - (b ? b[i] : 0))];
  });
  if (contrast.length === 0)
    return null;
  const jump = (i: number) => median(contrast.map((y) =>
    (y[i + 1 + g + w] - y[i + 1 + g]) / (w * dt) - (y[i - g] - y[i - g - w]) / (w * dt)))!;
  type Pair = {s: number, e: number, value: number};
  type Series = {value: number, chosen: Pair[]};
  // a weak low-concentration injection may barely bend the curves, so no spike is ruled out by its sign
  const pairs: Pair[] = spikes.flatMap((s) => spikes.filter((e) => (e - s) * dt >= MIN_INJECTION_S)
    .map((e) => ({s, e, value: jump(s) - jump(e)})));
  let best: Series | null = null;
  for (const contact of new Set(pairs.map((p) => p.e - p.s))) {
    const fits = pairs.filter((p) => Math.abs(p.e - p.s - contact) * dt <= CONTACT_TOLERANCE_S)
      .sort((x, y) => x.s - y.s);
    // most valuable series of k consecutive injections ending with fits[i]
    const dp: (Series | undefined)[][] = fits.map((p) => [{value: p.value, chosen: [p]}]);
    for (let k = 1; k < count; k++) {
      fits.forEach((p, i) => {
        let top: Series | undefined;
        for (let j = 0; j < i; j++) {
          const prev = dp[j][k - 1];
          if (prev && fits[j].e < p.s && (!top || prev.value > top.value))
            top = prev;
        }
        dp[i][k] = top && {value: top.value + p.value, chosen: [...top.chosen, p]};
      });
    }
    for (const row of dp) {
      const series = row[count - 1];
      if (series && (!best || series.value > best.value))
        best = series;
    }
  }
  return best === null ? null : best.chosen.map((p) => ({start: time(p.s + 1), end: time(p.e + 1)}));
}

/** Where the capture ends: past the run's steepest common rise, once it has slowed to 2 % of its slope. */
function captureEnd(common: Float64Array): number {
  let k = 0;
  for (let i = 1; i < common.length; i++) {
    if (common[i] > common[k])
      k = i;
  }
  const steepest = common[k];
  while (k < common.length && common[k] > 0.02 * steepest)
    k++;
  return k;
}

/** Within `a` samples from `from`, the sample after which the cycles' one-sample changes differ most:
 * where the refractive-index step of the injection boundary is. */
function stepAt(ys: Float64Array[], from: number, a: number): number {
  let best = from;
  let bestSpread = -1;
  for (let i = Math.max(0, from - a); i < Math.min(ys[0].length - 1, from + a); i++) {
    const v = iqr(ys.map((y) => y[i + 1] - y[i]));
    if (v > bestSpread) {
      bestSpread = v;
      best = i;
    }
  }
  return best + 1;
}

/** `c` linearly interpolated at `t0 + i·dt`, `i < n`. */
function resample(c: CycleSeries, t0: number, dt: number, n: number): Float64Array {
  const out = new Float64Array(n);
  let j = 0;
  for (let i = 0; i < n; i++) {
    const t = t0 + i * dt;
    while (j + 2 < c.t.length && c.t[j + 1] < t)
      j++;
    const span = c.t[j + 1] - c.t[j];
    const f = span > 0 ? Math.min(1, Math.max(0, (t - c.t[j]) / span)) : 0;
    out[i] = c.y[j] + f * (c.y[j + 1] - c.y[j]);
  }
  return out;
}

function medianFilter(y: Float64Array, h: number): Float64Array {
  return Float64Array.from(y, (_, i) => median(Array.from(y.subarray(Math.max(0, i - h), i + h + 1)))!);
}

/** The time of the last sample before the regeneration drop, or null when the cycle has none. */
export function regenerationCut(c: CycleSeries): number | null {
  let lo = Infinity;
  let hi = -Infinity;
  for (const v of c.y) {
    if (v < lo) lo = v;
    if (v > hi) hi = v;
  }
  const threshold = REGENERATION_DROP_FRACTION * (hi - lo);
  for (let i = 0; i + 1 < c.y.length; i++) {
    for (let j = i + 1; j <= Math.min(c.y.length - 1, i + REGENERATION_SPAN); j++) {
      if (c.y[i] - c.y[j] > threshold &&
        c.y[i] - mean(c.y.subarray(j, j + REGENERATION_HOLD)) > threshold)
        return c.t[i];
    }
  }
  return null;
}

/** Why a window cannot be fitted, or null when it can. */
export function windowProblem(w: InjectionWindow): string | null {
  if (w.start === null || w.end === null)
    return 'Set the injection start and end';
  if (!(w.end > w.start))
    return 'The injection must end after it starts';
  const list = w.injections ?? [];
  if (list.some((x, k) => !(x.end > x.start) || (k > 0 && !(x.start > list[k - 1].end))))
    return 'Each injection must end after it starts and before the next one';
  if (w.dataEnd !== null && !(w.dataEnd > w.end))
    return 'The data must continue past the injection end (dissociation)';
  return null;
}

/** `395-582, 760-941`: each injection's start and end, in seconds. */
export function formatInjections(list: Injection[]): string {
  return list.map((x) => `${x.start}-${x.end}`).join(', ');
}

/** The injections of {@link formatInjections}'s text, or null when it does not read as such. */
export function parseInjections(text: string): Injection[] | null {
  const list = text.split(',').filter((p) => p.trim() !== '').map((p) => {
    const m = p.trim().match(/^(-?[\d.]+)\s*[-–]\s*(-?[\d.]+)$/);
    return m ? {start: Number(m[1]), end: Number(m[2])} : null;
  });
  return list.length > 0 && list.every((x) => x !== null && Number.isFinite(x.start) && Number.isFinite(x.end)) ?
    list as Injection[] : null;
}

function mean(xs: ArrayLike<number>): number {
  let s = 0;
  for (let i = 0; i < xs.length; i++)
    s += xs[i];
  return s / xs.length;
}

function iqr(xs: number[]): number {
  const s = [...xs].sort((a, b) => a - b);
  const q = (p: number) => {
    const x = p * (s.length - 1);
    const lo = Math.floor(x);
    return s[lo] + (x - lo) * ((s[lo + 1] ?? s[lo]) - s[lo]);
  };
  return q(0.75) - q(0.25);
}

function correlation(a: number[], b: number[]): number {
  const ma = mean(a);
  const mb = mean(b);
  let ab = 0;
  let aa = 0;
  let bb = 0;
  for (let i = 0; i < a.length; i++) {
    ab += (a[i] - ma) * (b[i] - mb);
    aa += (a[i] - ma) ** 2;
    bb += (b[i] - mb) ** 2;
  }
  return aa > 0 && bb > 0 ? ab / Math.sqrt(aa * bb) : 0;
}

function median(xs: number[]): number | null {
  if (xs.length === 0)
    return null;
  const s = [...xs].sort((a, b) => a - b);
  const m = s.length >> 1;
  return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
}
