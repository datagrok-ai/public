import type {CruxTable} from '../crux/binding-service';
import {CyclePlan} from './fit-input';
import {
  MAX_BASELINE_DRIFT_RU_PER_MIN, MAX_KD_OVER_TOP_CONCENTRATION, MAX_RELATIVE_RESIDUAL, MIN_DISSOCIATED_FRACTION,
  MIN_RISING_FRACTION, MIN_RMAX_OVER_RESIDUAL,
} from './qc-thresholds';
import {FitStatus, InjectionWindow, KineticModel} from './types';

/** One analyte's global fit, in the long DF's concentration units (`concentrationUnits`). */
export interface AnalyteFit {
  analyte: string;
  model: KineticModel;
  status: FitStatus;
  message: string;
  cycles: number;
  /** Association rate, 1 / (concentration unit · s). */
  ka: number | null;
  /** Dissociation rate, 1 / s. */
  kd: number | null;
  /** Equilibrium dissociation constant, concentration units. */
  KD: number | null;
  KDLow: number | null;
  KDHigh: number | null;
  kdLow: number | null;
  kdHigh: number | null;
  /** Relative standard errors, %. */
  KDError: number | null;
  kdError: number | null;
  /** Fitted Rmax: the shared one, or the median over the cycles. RU. */
  rmax: number | null;
  rmaxObserved: number | null;
  halfLife: number | null;
  /** Residual RMS over the largest response, %. */
  residualPct: number | null;
  /** The model's other parameters (the two sites' KD, kc, ...), in the long DF's units. */
  extra: ModelParam[];
}

/** What a parameter measures, which decides its display unit. */
export type ParamKind = 'concentration' | 'association' | 'rate' | 'response' | 'fraction' | 'other';

export interface ModelParam {
  name: string;
  kind: ParamKind;
  value: number;
}

/** One cycle's part in the fit. */
export interface CycleFit extends CyclePlan {
  rmax: number | null;
  residualRms: number | null;
}

export interface KineticsResult {
  analytes: AnalyteFit[];
  cycles: CycleFit[];
  /** Fitted curves: per fitted cycle, association and dissociation, time from the injection start. */
  curves: CruxTable;
}

const KD_KEY = 'Kd [µM]';
const KOFF_KEY = 'k_off [1/s]';
/** 1:1 models derive kon from KD and koff; induced fit fits it. */
const KON_KEYS = ['(Derived) k_on [1/µM/s]', 'k_on [1/(s*µM)]'];
/** The per-cycle (or shared) Rmax: `Rmax_PL` is the bivalent model's 1:1 complex. */
const RMAX_KEYS = ['Smax', 'Rmax', 'Rmax_PL'];
const KC_KEY = 'k_c [1/s]';
const KREV_KEY = 'k_rev [1/s]';

/** A parameter only the model's own fit reports. pyKinGenie runs a model past 1:1 only when its
 * per-cycle single-exponential check passes; otherwise it says `failed` and leaves the 1:1 fit's numbers. */
const MODEL_SIGNATURE: Partial<Record<KineticModel, string>> = {
  one_to_one_mtl: 'Ktr',
  one_to_one_if: KC_KEY,
  two_to_one: 'Rmax_PL',
  heterogeneous_ligand: 'Kd1 [µM]',
};

/** The other parameters of pyKinGenie's models, by its column names, as the kinetics table names them. */
const OTHER_PARAMS: Record<string, {name: string, kind: ParamKind}> = {
  'Ktr': {name: 'ktr', kind: 'other'},
  [KC_KEY]: {name: 'kc', kind: 'rate'},
  [KREV_KEY]: {name: 'krev', kind: 'rate'},
  'Rmax_LPL': {name: 'Rmax bridged', kind: 'response'},
  'Kd1 [µM]': {name: 'KD1', kind: 'concentration'},
  'Kd2 [µM]': {name: 'KD2', kind: 'concentration'},
  'k_off1 [1/s]': {name: 'kd1', kind: 'rate'},
  'k_off2 [1/s]': {name: 'kd2', kind: 'rate'},
  '(Derived) k_on1 [1/µM/s]': {name: 'ka1', kind: 'association'},
  '(Derived) k_on2 [1/µM/s]': {name: 'ka2', kind: 'association'},
  'fraction_site1': {name: 'Site 1 fraction', kind: 'fraction'},
};

interface LongRow {section: string; sample: string; row: number; column: string; value: number | null; text: string}

function longRows(t: CruxTable): LongRow[] {
  const ix = (n: string) => t.names.indexOf(n);
  const [s, a, r, c, v, x] = ['section', 'sample', 'row', 'column', 'value', 'text'].map(ix);
  return t.columns[0].map((_, i) => ({
    section: t.columns[s][i] as string, sample: t.columns[a][i] as string, row: t.columns[r][i] as number,
    column: t.columns[c][i] as string, value: t.columns[v][i] as number | null, text: (t.columns[x][i] ?? '') as string,
  }));
}

/**
 * Reads `binding.fit_kinetics` (parameters) and `binding.fit_kinetics_curves` (curves) into
 * per-analyte and per-cycle results, converts the concentration-dependent numbers back from the
 * units sent to Crux (`scale` = sent / long-DF units), and applies the QC rules.
 *
 * Kinetic rows are one per Rmax group: one per cycle, in the order the fit input lists the
 * analyte's cycles (by concentration), or one per analyte when Rmax is shared.
 */
export function readKineticsResult(
  params: CruxTable, curves: CruxTable, plans: CyclePlan[], window: InjectionWindow,
  model: KineticModel, scale: number,
): KineticsResult {
  const rows = longRows(params);
  const fitted = plans.filter((p) => p.status === 'fitted');
  const analytes = [...new Set(fitted.map((p) => p.analyte))];
  const residuals = curveResiduals(curves);

  const cycles: CycleFit[] = plans.map((p) => ({...p, rmax: null,
    residualRms: residuals.get(`Cycle ${p.cycle}`)?.rms ?? null}));
  const out: AnalyteFit[] = [];

  for (const analyte of analytes) {
    const mine = rows.filter((r) => r.sample === analyte);
    const status = mine.find((r) => r.section === 'status')?.text ?? '';
    const kin = mine.filter((r) => r.section === 'kinetics');
    const err = mine.filter((r) => r.section === 'error');
    const ci = mine.filter((r) => r.section === 'ci95');
    const first = (sec: LongRow[], key: string) => sec.find((r) => r.row === 0 && r.column === key)?.value ?? null;
    const myCycles = cycles.filter((c) => c.analyte === analyte && c.status === 'fitted');

    const rmaxKey = RMAX_KEYS.find((k) => kin.some((r) => r.column === k));
    const smax = kin.filter((r) => r.column === rmaxKey).sort((a, b) => a.row - b.row).map((r) => r.value);
    if (smax.length === myCycles.length)
      myCycles.forEach((c, i) => c.rmax = smax[i]);
    else if (smax.length === 1)
      myCycles.forEach((c) => c.rmax = smax[0]);

    const kd = first(kin, KOFF_KEY);
    const ka = mul(KON_KEYS.map((k) => first(kin, k)).find((v) => v !== null) ?? null, scale);
    const kc = first(kin, KC_KEY);
    const krev = first(kin, KREV_KEY);
    // induced fit: the encounter complex's kd/ka, lowered by the share of complexes that isomerize
    const KD = kin.some((r) => r.column === KD_KEY) ? div(first(kin, KD_KEY), scale) :
      ka !== null && kd !== null && kc !== null && krev !== null && ka > 0 ? kd / ka * krev / (kc + krev) : null;
    // pyKinGenie leaves the previous fit's errors in place when a model reports none (induced fit)
    const reported = (key: string) => kin.some((r) => r.column === key) ? first(err, key) : null;
    const ciRow = (param: string) => {
      const row = ci.find((r) => r.column === 'Parameter' && r.text === param)?.row;
      const at = (col: string) => ci.find((r) => r.row === row && r.column === col)?.value ?? null;
      return row === undefined ? [null, null] : [at('95% CI lower'), at('95% CI upper')];
    };
    const [KDLow, KDHigh] = ciRow(KD_KEY).map((v) => div(v, scale));
    const [kdLow, kdHigh] = ciRow(KOFF_KEY);
    const extra: ModelParam[] = [];
    for (const r of kin) {
      if (r.row !== 0 || r.value === null || [KD_KEY, KOFF_KEY, ...KON_KEYS, ...RMAX_KEYS].includes(r.column))
        continue;
      const known = OTHER_PARAMS[r.column] ?? {name: r.column, kind: 'other'};
      const values = kin.filter((x) => x.column === r.column && x.value !== null).map((x) => x.value!);
      const value = known.kind === 'response' ? median(values)! : known.kind === 'concentration' ? r.value / scale :
        known.kind === 'association' ? r.value * scale : r.value;
      extra.push({...known, value});
    }

    const fit: AnalyteFit = {
      analyte, model, status: 'ok', message: '', cycles: myCycles.length,
      ka, kd, KD, KDLow, KDHigh, kdLow, kdHigh,
      KDError: reported(KD_KEY), kdError: reported(KOFF_KEY),
      rmax: median(myCycles.map((c) => c.rmax).filter((v): v is number => v !== null)),
      rmaxObserved: max(myCycles.map((c) => c.rmaxObserved)),
      halfLife: kd !== null && kd > 0 ? Math.LN2 / kd : null,
      residualPct: null, extra,
    };
    const signature = MODEL_SIGNATURE[model];
    if (kin.length === 0 || (signature !== undefined && !kin.some((r) => r.column === signature))) {
      out.push({...fit, status: 'failed', ka: null, kd: null, KD: null, KDLow: null, KDHigh: null, kdLow: null,
        kdHigh: null, KDError: null, kdError: null, rmax: null, halfLife: null, extra: [],
        message: kin.length === 0 ? 'The fit did not converge' : 'pyKinGenie did not fit this model: its ' +
          'single-exponential check of each association failed, which it requires past 1:1. Fit 1:1 instead'});
      myCycles.forEach((c) => c.rmax = null);
      continue;
    }
    applyQc(fit, myCycles, residuals, window, status);
    out.push(fit);
  }
  return {analytes: out, cycles, curves};
}

function applyQc(
  fit: AnalyteFit, cycles: CycleFit[], residuals: Map<string, {rms: number, sumSq: number, n: number, max: number}>,
  window: InjectionWindow, upstreamStatus: string,
): void {
  const notes: string[] = [];
  const flag = (status: FitStatus, note: string) => {
    // the first identifiability verdict wins; a warning never overrides one
    if (fit.status === 'ok' || (fit.status === 'qc_warning' && status !== 'qc_warning'))
      fit.status = status;
    notes.push(note);
  };

  let sumSq = 0;
  let n = 0;
  let peak = 0;
  for (const c of cycles) {
    const r = residuals.get(`Cycle ${c.cycle}`);
    if (r) {
      sumSq += r.sumSq;
      n += r.n;
      peak = Math.max(peak, r.max);
    }
  }
  const rms = n > 0 ? Math.sqrt(sumSq / n) : null;

  // ahead of the residual: a series with nothing bound fits poorly too
  const noBinding = (note: string) => {
    flag('no_binding', note);
    fit.ka = fit.kd = fit.KD = fit.kdLow = fit.kdHigh = fit.KDLow = fit.KDHigh = fit.halfLife = null;
    fit.KDError = fit.kdError = null;
  };
  const highest = Math.max(...cycles.map((c) => c.concentration));
  if (fit.KD !== null && fit.KD > MAX_KD_OVER_TOP_CONCENTRATION * highest)
    noBinding(`KD would be over ${MAX_KD_OVER_TOP_CONCENTRATION}× the highest concentration: no binding to measure`);
  else if (fit.rmax !== null && rms !== null && fit.rmax < MIN_RMAX_OVER_RESIDUAL * rms) {
    noBinding(`fitted Rmax (${fit.rmax.toFixed(1)} RU) is under ${MIN_RMAX_OVER_RESIDUAL}× the residual RMS ` +
      `(${rms.toFixed(1)} RU): no binding above the noise`);
  }

  if (rms !== null && peak > 0) {
    fit.residualPct = 100 * rms / peak;
    if (fit.residualPct > 100 * MAX_RELATIVE_RESIDUAL)
      flag('poor_fit', `residual RMS is ${fit.residualPct.toFixed(1)} % of the largest response`);
  }

  // one injection's contact time (a single-cycle run's injections share it)
  const first = window.injections?.[0] ?? window;
  const tAssoc = first.end! - first.start!;
  // the shortest dissociation any cycle has
  const lastTime = Math.min(...cycles.map((c) => c.lastTime - window.end!));
  if (fit.kd !== null && Number.isFinite(lastTime) &&
      1 - Math.exp(-fit.kd * lastTime) < MIN_DISSOCIATED_FRACTION) {
    flag('koff_unidentifiable', `only ${(100 * (1 - Math.exp(-fit.kd * lastTime))).toFixed(1)} % dissociated ` +
      `in ${lastTime.toFixed(0)} s: kd and KD are not determined`);
    fit.kd = fit.KD = fit.kdLow = fit.kdHigh = fit.KDLow = fit.KDHigh = fit.halfLife = null;
  }

  const lowest = Math.min(...cycles.flatMap((c) => c.steps?.filter((s) => s > 0) ?? [c.concentration]));
  if (fit.ka !== null && fit.kd !== null && Number.isFinite(lowest)) {
    const kObs = fit.ka * lowest + fit.kd;
    const rising = 3 / (kObs * tAssoc);
    if (rising < MIN_RISING_FRACTION) {
      flag('kon_unidentifiable', `the association plateaus in ${(100 * rising).toFixed(0)} % of the injection ` +
        'even at the lowest concentration: ka and KD are not determined');
      fit.ka = fit.KD = fit.KDLow = fit.KDHigh = null;
    }
  }

  const drifting = cycles.filter((c) => Math.abs(c.baselineDriftPerMin) > MAX_BASELINE_DRIFT_RU_PER_MIN);
  if (drifting.length > 0) {
    flag('qc_warning', `baseline drift above ${MAX_BASELINE_DRIFT_RU_PER_MIN} RU/min in cycle` +
      `${drifting.length === 1 ? '' : 's'} ${drifting.map((c) => c.cycle).join(', ')}`);
  }
  if (upstreamStatus === 'failed') {
    flag('qc_warning', 'the single-exponential check of each association (pyKinGenie) failed on at least ' +
      'one cycle, often a nearly flat low-concentration one');
  }
  fit.message = notes.join('; ');
}

/** Per trace: residual RMS, sum of squares, fitted samples and largest |response| of the fitted curves. */
function curveResiduals(curves: CruxTable): Map<string, {rms: number, sumSq: number, n: number, max: number}> {
  const ix = (n: string) => curves.names.indexOf(n);
  const [tr, s, f] = [ix('trace'), ix('signal'), ix('fitted')];
  const acc = new Map<string, {rms: number, sumSq: number, n: number, max: number}>();
  if (tr < 0)
    return acc;
  for (let i = 0; i < curves.columns[tr].length; i++) {
    const fitted = curves.columns[f][i] as number | null;
    const signal = curves.columns[s][i] as number | null;
    if (fitted === null || signal === null)
      continue;
    const key = curves.columns[tr][i] as string;
    const e = acc.get(key) ?? {rms: 0, sumSq: 0, n: 0, max: 0};
    e.sumSq += (signal - fitted) ** 2;
    e.n++;
    e.max = Math.max(e.max, Math.abs(signal));
    acc.set(key, e);
  }
  for (const e of acc.values())
    e.rms = Math.sqrt(e.sumSq / e.n);
  return acc;
}

function div(v: number | null, d: number): number | null {
  return v === null ? null : v / d;
}

function mul(v: number | null, m: number): number | null {
  return v === null ? null : v * m;
}

function median(xs: number[]): number | null {
  if (xs.length === 0)
    return null;
  const s = [...xs].sort((a, b) => a - b);
  const m = s.length >> 1;
  return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
}

function max(xs: number[]): number | null {
  const f = xs.filter(Number.isFinite);
  return f.length ? Math.max(...f) : null;
}
