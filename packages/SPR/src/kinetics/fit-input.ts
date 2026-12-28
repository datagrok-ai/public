import type {CruxTable} from '../crux/binding-service';
import {CycleSeries, CycleStatus, InjectionWindow} from './types';

/** Seconds before the injection whose mean response is each cycle's zero (pyKinGenie aligns the
 * association to the baseline the same way before fitting). */
export const BASELINE_ALIGN_S = 10;

/** Seconds of baseline before the injection that go into the fit input and the drift estimate. */
export const BASELINE_KEEP_S = 60;

/**
 * Most samples per phase (baseline, association, dissociation) of a cycle in the fit input. A
 * T200 export samples at 10 Hz (8400 samples a cycle): the fit's cost grows with the samples and
 * its information hardly at all, so a phase is cut into at most this many consecutive bins and
 * each bin enters as its mean time and response. Bins never straddle the injection start or end.
 */
export const MAX_POINTS_PER_PHASE = 150;

/** One cycle as it enters (or stays out of) the fit. */
export interface CyclePlan {
  cycle: number;
  analyte: string;
  concentration: number;
  status: CycleStatus;
  /** Response the cycle was shifted by (its pre-injection level), RU. */
  baseline: number;
  /** Slope of the pre-injection baseline, RU/min. */
  baselineDriftPerMin: number;
  /** Highest baseline-corrected response in the injection, RU. */
  rmaxObserved: number;
  /** Time of the cycle's last sample in the fit input, s. */
  lastTime: number;
  /** The buffer blank subtracted from the cycle, or null. */
  reference: number | null;
  /** Single-cycle kinetics: the concentration of each injection, else null. */
  steps: number[] | null;
}

export interface FitInput {
  table: CruxTable;
  plans: CyclePlan[];
  /** Multiplier from the long DF's concentration units to the units sent to Crux (M → µM: 1e6). */
  concentrationScale: number;
}

/** The analyte name a fit reports for cycles whose layout gave none. */
export const UNNAMED_ANALYTE = 'Analyte';

/**
 * The long table `binding.fit_kinetics` takes: per fitted cycle, its samples from the baseline
 * before the injection to the data end, baseline-corrected, with the concentration stepped on
 * during the injection and off around it. `trace` is the cycle, `sample` the analyte, so each
 * analyte gets one global fit over its concentration series. A single-cycle kinetics window has
 * several injections, each at its step's concentration, and pyKinGenie fits each such trace as one
 * single-cycle run.
 *
 * Cycles with no concentration, a zero concentration (buffer blanks) or excluded by the user stay
 * out of the fit but keep a plan, so every input cycle is accounted for.
 *
 * With `subtractBlanks`, each fitted cycle has a buffer blank of its analyte subtracted (double
 * referencing), both zeroed before the injection: what the blank shares with the cycle (the
 * captured ligand still settling, bulk steps, flow spikes) leaves the curve, the analyte's binding
 * stays. The blank is the analyte's nearest one run before the cycle, else the nearest after it.
 */
export function buildFitInput(
  cycles: CycleSeries[], window: InjectionWindow, excluded: number[], concentrationUnits: string,
  subtractBlanks = true,
): FitInput {
  if (window.start === null || window.end === null)
    throw new Error('The injection window is not set');
  const start = window.start;
  const end = window.end;
  const injections = window.injections ?? [{start, end}];
  const dataEnd = window.dataEnd ?? Infinity;
  const scale = toMicromolar(concentrationUnits) ?? 1;

  const time: number[] = [];
  const signal: number[] = [];
  const concentration: number[] = [];
  const trace: string[] = [];
  const sample: string[] = [];
  const plans: CyclePlan[] = [];

  // sorted by analyte, then concentration (the order Crux reports one Rmax per cycle in)
  const name = (c: CycleSeries) => c.analyte || UNNAMED_ANALYTE;
  const ordered = [...cycles].sort((a, b) => name(a).localeCompare(name(b)) ||
    (a.concentration - b.concentration) || (a.cycle - b.cycle));
  for (let c of ordered) {
    const plan: CyclePlan = {
      cycle: c.cycle, analyte: c.analyte || UNNAMED_ANALYTE, concentration: c.concentration,
      status: 'fitted', baseline: NaN, baselineDriftPerMin: NaN, rmaxObserved: NaN, lastTime: NaN,
      reference: null, steps: c.steps ?? null,
    };
    const steps = window.injections ? c.steps : [c.concentration];
    plans.push(plan);
    if (excluded.includes(c.cycle))
      plan.status = 'excluded';
    else if (!Number.isFinite(c.concentration))
      plan.status = 'no_concentration';
    else if (c.concentration === 0)
      plan.status = 'blank';
    else if (steps?.length !== injections.length)
      plan.status = 'no_steps';

    const blank = subtractBlanks && plan.status === 'fitted' ? referenceBlank(c, cycles, excluded, start) : null;
    if (blank) {
      plan.reference = blank.cycle;
      c = {...c, y: minusBlank(c, blank, start)};
    }

    const from = start - BASELINE_KEEP_S;
    const keep: number[] = [];
    for (let i = 0; i < c.t.length; i++) {
      if (c.t[i] >= from && c.t[i] <= dataEnd && Number.isFinite(c.y[i]))
        keep.push(i);
    }
    const inInjection = keep.filter((i) => injections.some((w) => c.t[i] >= w.start && c.t[i] < w.end));
    const afterInjection = keep.filter((i) => c.t[i] >= end);
    if (inInjection.length < 3 || afterInjection.length < 3) {
      if (plan.status === 'fitted')
        plan.status = 'no_data';
      continue;
    }

    const base = keep.filter((i) => c.t[i] < start);
    const alignIdx = base.filter((i) => c.t[i] >= start - BASELINE_ALIGN_S);
    plan.baseline = alignIdx.length > 0 ? mean(alignIdx.map((i) => c.y[i])) : c.y[inInjection[0]];
    plan.baselineDriftPerMin = base.length >= 3 ?
      60 * slope(base.map((i) => c.t[i]), base.map((i) => c.y[i])) : NaN;
    plan.rmaxObserved = Math.max(...inInjection.map((i) => c.y[i] - plan.baseline));
    plan.lastTime = c.t[keep[keep.length - 1]];
    if (plan.status !== 'fitted')
      continue;
    // pyKinGenie bounds each dissociation's start between a fifth and five times its highest
    // response, and throws for the whole analyte when that is not above the baseline
    const dissociation = bins(afterInjection, MAX_POINTS_PER_PHASE).map((bin) => mean(bin.map((i) => c.y[i])));
    if (Math.max(...dissociation) <= plan.baseline) {
      plan.status = 'no_response';
      continue;
    }

    // the baseline, then each injection at its concentration and the buffer flow after it
    const phases: [number[], number][] = [[base, 0]];
    injections.forEach((w, k) => {
      const next = injections[k + 1]?.start ?? Infinity;
      phases.push([keep.filter((i) => c.t[i] >= w.start && c.t[i] < w.end), steps![k] * scale]);
      phases.push([keep.filter((i) => c.t[i] >= w.end && c.t[i] < next), 0]);
    });
    const label = `Cycle ${c.cycle}`;
    for (const [phase, conc] of phases) {
      for (const bin of bins(phase, MAX_POINTS_PER_PHASE)) {
        time.push(mean(bin.map((i) => c.t[i])));
        signal.push(mean(bin.map((i) => c.y[i])) - plan.baseline);
        concentration.push(conc);
        trace.push(label);
        sample.push(plan.analyte);
      }
    }
  }
  return {
    table: {names: ['time', 'signal', 'concentration', 'trace', 'sample'],
      columns: [time, signal, concentration, trace, sample]},
    plans,
    concentrationScale: scale,
  };
}

/** A dissociation has lost its bound analyte once it falls to this fraction of its response at the
 * injection end. */
export const DECAYED_FRACTION = 0.05;

/**
 * Where the dissociations stop carrying binding: the time each analyte's strongest cycle falls to
 * {@link DECAYED_FRACTION} of its response at the injection end, rounded up to the second, the latest
 * over the analytes; null when an analyte's strongest cycle never gets there (a slow off-rate keeps
 * the whole dissociation). Past it only the surface moves, and on X100 capture runs it settles below
 * the baseline by an amount that grows with the cycle's analyte (to -6.5 RU in a measured run), which a
 * binding model cannot follow: fitted to the regeneration, 1:1 misses by 12 % of the peak.
 */
export function decayedEnd(cycles: CycleSeries[], window: InjectionWindow, subtractBlanks: boolean): number | null {
  if (window.start === null || window.end === null)
    return null;
  const end = window.end;
  const {table: {columns: [time, signal, , trace, sample]}} = buildFitInput(cycles, window, [], '', subtractBlanks);
  const traces = new Map<string, {sample: string, t: number[], y: number[]}>();
  for (let i = 0; i < time.length; i++) {
    const key = trace[i] as string;
    if (!traces.has(key))
      traces.set(key, {sample: sample[i] as string, t: [], y: []});
    traces.get(key)!.t.push(time[i] as number);
    traces.get(key)!.y.push(signal[i] as number);
  }
  const strongest = new Map<string, {level: number, t: number[], y: number[]}>();
  for (const tr of traces.values()) {
    const last = tr.t.findIndex((t) => t >= end) - 1;
    const level = last >= 0 ? tr.y[last] : NaN;
    if (level > (strongest.get(tr.sample)?.level ?? 0))
      strongest.set(tr.sample, {level, t: tr.t, y: tr.y});
  }
  let cut: number | null = null;
  for (const s of strongest.values()) {
    const i = s.t.findIndex((t, k) => t >= end && s.y[k] <= DECAYED_FRACTION * s.level);
    if (i < 0)
      return null;
    cut = Math.max(cut ?? -Infinity, Math.ceil(s.t[i]));
  }
  return cut;
}

/** The buffer blank of `c`'s analyte to subtract from it: the nearest one before it, else after. */
function referenceBlank(c: CycleSeries, cycles: CycleSeries[], excluded: number[], start: number): CycleSeries | null {
  const blanks = cycles.filter((b) => b.concentration === 0 && b.analyte === c.analyte &&
    !excluded.includes(b.cycle) && b.t.length > 1 && b.t[0] < start && b.t[b.t.length - 1] > start);
  const before = blanks.filter((b) => b.cycle < c.cycle).sort((a, b) => b.cycle - a.cycle);
  const after = blanks.filter((b) => b.cycle > c.cycle).sort((a, b) => a.cycle - b.cycle);
  return before[0] ?? after[0] ?? null;
}

/** `c` minus `blank` interpolated at `c`'s times, the blank zeroed by its mean over the
 * {@link BASELINE_ALIGN_S} before `start` (so `c` keeps its own level). NaN where the blank has no data. */
function minusBlank(c: CycleSeries, blank: CycleSeries, start: number): Float64Array {
  const pre = Array.from(blank.y).filter((_, i) => blank.t[i] >= start - BASELINE_ALIGN_S && blank.t[i] < start);
  const zero = pre.length > 0 ? mean(pre) : 0;
  const out = new Float64Array(c.t.length);
  let j = 0;
  for (let i = 0; i < c.t.length; i++) {
    const t = c.t[i];
    if (t < blank.t[0] || t > blank.t[blank.t.length - 1]) {
      out[i] = NaN;
      continue;
    }
    while (j + 2 < blank.t.length && blank.t[j + 1] < t)
      j++;
    const span = blank.t[j + 1] - blank.t[j];
    const f = span > 0 ? Math.min(1, Math.max(0, (t - blank.t[j]) / span)) : 0;
    out[i] = c.y[i] - (blank.y[j] + f * (blank.y[j + 1] - blank.y[j]) - zero);
  }
  return out;
}

const MOLAR_TO_MICROMOLAR: Record<string, number> = {'M': 1e6, 'mM': 1e3, 'µM': 1, 'nM': 1e-3, 'pM': 1e-6};

/** Multiplier from `units` to µM, the unit Crux's binding functions read; null for a non-molar unit
 * (a mass concentration is fitted as given and KD comes back in it). */
export function toMicromolar(units: string): number | null {
  return MOLAR_TO_MICROMOLAR[units] ?? null;
}

/** `idx` cut into at most `max` consecutive groups of (nearly) equal size. */
function bins(idx: number[], max: number): number[][] {
  const n = Math.ceil(idx.length / max);
  const out: number[][] = [];
  for (let k = 0; k < idx.length; k += n)
    out.push(idx.slice(k, k + n));
  return out;
}

function mean(xs: number[]): number {
  return xs.reduce((a, b) => a + b, 0) / xs.length;
}

/** Least-squares slope of y on x. */
export function slope(x: number[], y: number[]): number {
  const mx = mean(x);
  const my = mean(y);
  let sxy = 0;
  let sxx = 0;
  for (let i = 0; i < x.length; i++) {
    sxy += (x[i] - mx) * (y[i] - my);
    sxx += (x[i] - mx) ** 2;
  }
  return sxx > 0 ? sxy / sxx : NaN;
}
