/**
 * Phase 16 SPC math + tag helpers.
 *
 * Pure TS layer — zero shell / UI side effects. AppData I/O lives in
 * `src/analysis/spc-storage.ts` (Plan 16-03); viewers live in
 * `src/viewers/spc-dashboard.ts` (Plan 16-06). The eight Nelson 1984 rules come from Crux's
 * `spc` crate (the stats wasm); Wheeler 1992 gives the n=2 MR-chart constants.
 *
 * Belt-and-braces (Phase 15 D-05): {@link setSpcStatus} persists a single-row
 * string column `~spc_metrics_meta` carrying `JSON.stringify(metrics)`. One
 * column keeps the published-project allowlist small and survives the
 * serializer-strip pattern that loses df tags.
 */
import * as DG from 'datagrok-api/dg';

import {GroupAssignment} from './experiment-setup';
import {floatRaws} from '../utils/raw-buffers';
import {loadStats} from '../stats/wasm';

/** Run-identity payload persisted in `proteomics.spc_run_meta` JSON tag. */
export interface RunMeta {
  instrument_id: string;
  acquisition_datetime: string;
}

/** Per-run rollup written to AppData runs.csv and surfaced on every analyzed df. */
export interface SpcMetrics {
  median_intensity: number;
  missing_pct: number;
  control_corr: number;
  protein_count: number;
  sample_count: number;
  computed_at: string;
}

export type SpcStatus = 'pass' | 'flagged' | 'out_of_control';

/** One run's evaluated rules, with status classification per D-04. */
export interface SpcRuleResult {
  status: SpcStatus;
  rulesTripped: string[];
}

export type NelsonRuleId = 'nelson_1' | 'nelson_2' | 'nelson_3' | 'nelson_4'
                          | 'nelson_5' | 'nelson_6' | 'nelson_7' | 'nelson_8';

/** Per-metric enabled flags (used by the simple form of evaluateNelsonRules). */
export type FlatRulesEnabled = Record<NelsonRuleId, boolean>;

/** Four-metric rules-enabled grid persisted in baseline-<instrument_id>.json. */
export interface SpcRulesEnabled {
  median_intensity: FlatRulesEnabled;
  missing_pct: FlatRulesEnabled;
  control_corr: FlatRulesEnabled;
  protein_count: FlatRulesEnabled;
}

/** Mean + standard deviation for one metric over a locked baseline window. */
export interface MetricBaseline {
  mean: number;
  sd: number;
}

/** Four-metric baseline snapshot stored on baseline-<instrument_id>.json. */
export interface BaselineSnapshot {
  median_intensity: MetricBaseline;
  missing_pct: MetricBaseline;
  control_corr: MetricBaseline;
  protein_count: MetricBaseline;
}

/** Result of iteratively pruning 3σ outliers from a baseline window. */
export interface IterativeBaselineResult {
  mean: number;
  sd: number;
  includedCount: number;
  excludedIndices: number[];
  iterationTrace: Array<{iter: number; dropped: number[]}>;
}

/** Wheeler 1992 control-chart constants for n=2 (used by Plan 16-06 MR-chart). */
export const WHEELER_D2 = 1.128;
export const WHEELER_D4 = 3.267;

/** Phase 16 explicit ban (Pitfall 5) — Spectronaut Candidates carry pre-computed DE
 *  with no per-sample intensities, so SPC cannot be computed from them. */
const SPECTRONAUT_CANDIDATES_REFUSAL =
  'SPC requires per-sample intensities. Re-import this analysis from the Spectronaut PG ' +
  'report (not the Candidates report) to compute SPC.';

const BELT_AND_BRACES_COLUMN = '~spc_metrics_meta';

// =====================================================================================
// Run-meta tag helpers (mirror setGroups/getGroups in experiment-setup.ts).
// =====================================================================================

export function setRunMeta(df: DG.DataFrame, meta: RunMeta): void {
  df.setTag('proteomics.spc_run_meta', JSON.stringify(meta));
}

export function getRunMeta(df: DG.DataFrame): RunMeta | null {
  const raw = df.getTag('proteomics.spc_run_meta');
  if (!raw) return null;
  try {
    return JSON.parse(raw) as RunMeta;
  } catch {
    return null;
  }
}

// =====================================================================================
// Source-gate (Pitfall 5 — Spectronaut Candidates hard refusal).
// =====================================================================================

export function assertSpcEligible(df: DG.DataFrame): void {
  const source = df.getTag('proteomics.source');
  if (source === 'spectronaut-candidates')
    throw new Error(SPECTRONAUT_CANDIDATES_REFUSAL);
}

// =====================================================================================
// Metric math (NaN-tolerant; matches qc-computations.ts semantics).
// =====================================================================================

function isMissing(v: number): boolean {
  return v === DG.FLOAT_NULL || Number.isNaN(v);
}

function median(values: number[]): number {
  if (values.length === 0) return NaN;
  const sorted = values.slice().sort((a, b) => a - b);
  const n = sorted.length;
  const mid = Math.floor(n / 2);
  return (n % 2 === 0) ? (sorted[mid - 1] + sorted[mid]) / 2 : sorted[mid];
}

function pearson(xs: number[], ys: number[]): number {
  const n = xs.length;
  if (n < 3) return NaN;
  let sumX = 0; let sumY = 0;
  for (let i = 0; i < n; i++) {sumX += xs[i]; sumY += ys[i];}
  const mx = sumX / n;
  const my = sumY / n;
  let num = 0; let dx2 = 0; let dy2 = 0;
  for (let i = 0; i < n; i++) {
    const dx = xs[i] - mx;
    const dy = ys[i] - my;
    num += dx * dy;
    dx2 += dx * dx;
    dy2 += dy * dy;
  }
  const denom = Math.sqrt(dx2 * dy2);
  return denom === 0 ? NaN : num / denom;
}

function resolveCols(df: DG.DataFrame, names: string[]): DG.Column[] {
  const out: DG.Column[] = [];
  for (const name of names) {
    const c = df.col(name);
    if (c !== null) out.push(c);
  }
  return out;
}

export function computeSpcMetrics(
  df: DG.DataFrame, groups: GroupAssignment, runMeta: RunMeta,
): SpcMetrics {
  // Use runMeta so a future refactor can persist it alongside the metrics
  // without breaking the public signature; intentionally not stored here.
  void runMeta;

  const g1Cols = resolveCols(df, groups.group1.columns);
  const g2Cols = resolveCols(df, groups.group2.columns);
  const g1Raw = floatRaws(g1Cols);
  const intensityRaw = g1Raw.concat(floatRaws(g2Cols));
  const sampleCount = groups.group1.columns.length + groups.group2.columns.length;

  // Median: flat array of all non-null intensity cells.
  const allValues: number[] = [];
  const rowCount = df.rowCount;
  let missingCells = 0;
  let totalCells = 0;
  let rowsWithData = 0;
  for (let r = 0; r < rowCount; r++) {
    let rowHasData = false;
    for (const raw of intensityRaw) {
      totalCells++;
      const v = raw[r];
      if (isMissing(v))
        missingCells++;
      else {
        allValues.push(v);
        rowHasData = true;
      }
    }
    if (rowHasData) rowsWithData++;
  }

  const medianIntensity = median(allValues);
  const missingPct = totalCells === 0 ? NaN : (missingCells / totalCells) * 100;

  // Pairwise Pearson over Group 1 controls.
  let controlCorr = NaN;
  if (g1Raw.length >= 2) {
    let sum = 0;
    let pairCount = 0;
    for (let i = 0; i < g1Raw.length; i++) {
      for (let j = i + 1; j < g1Raw.length; j++) {
        const ci = g1Raw[i];
        const cj = g1Raw[j];
        const xs: number[] = [];
        const ys: number[] = [];
        for (let r = 0; r < rowCount; r++) {
          if (!isMissing(ci[r]) && !isMissing(cj[r])) {
            xs.push(ci[r]);
            ys.push(cj[r]);
          }
        }
        const r = pearson(xs, ys);
        if (!Number.isNaN(r)) {
          sum += r;
          pairCount++;
        }
      }
    }
    controlCorr = pairCount === 0 ? NaN : sum / pairCount;
  }

  return {
    median_intensity: medianIntensity,
    missing_pct: missingPct,
    control_corr: controlCorr,
    protein_count: rowsWithData,
    sample_count: sampleCount,
    computed_at: new Date().toISOString(),
  };
}

// =====================================================================================
// Nelson rules (Crux `spc`; 1984 definitions).
// =====================================================================================

export function defaultRulesEnabled(): FlatRulesEnabled {
  return {
    nelson_1: true, nelson_2: false, nelson_3: false, nelson_4: false,
    nelson_5: true, nelson_6: false, nelson_7: false, nelson_8: false,
  };
}

export function defaultRulesEnabledAllMetrics(): SpcRulesEnabled {
  const d = defaultRulesEnabled();
  return {
    median_intensity: {...d}, missing_pct: {...d},
    control_corr: {...d}, protein_count: {...d},
  };
}

const RULE_IDS: NelsonRuleId[] = [
  'nelson_1', 'nelson_2', 'nelson_3', 'nelson_4',
  'nelson_5', 'nelson_6', 'nelson_7', 'nelson_8',
];

/**
 * Simple form — Nelson's eight rules (Crux's `spc` crate, in the stats wasm) on a single metric's
 * series, read at its newest point: a rule trips there when that point completes its pattern.
 * `enabled` is a flat record (no per-metric grid). For the aggregate form used by the dashboard
 * layer, see {@link evaluateNelsonRulesAllMetrics}.
 */
export async function evaluateNelsonRules(
  series: number[],
  baselineMean: number,
  baselineSd: number,
  enabled: FlatRulesEnabled,
  metricLabel?: string,
): Promise<SpcRuleResult> {
  if (series.length === 0 || !Number.isFinite(baselineSd) || baselineSd === 0)
    return {status: 'pass', rulesTripped: []};
  const z = Float64Array.from(series, (v) => (v - baselineMean) / baselineSd);
  const flags = (await loadStats()).nelsonRules(z);
  const rulesTripped = RULE_IDS
    .filter((id, k) => enabled[id] && flags[k * z.length + z.length - 1] === 1)
    .map((id) => metricLabel ? `${id}@${metricLabel}` : id);
  return {status: classifyStatus(rulesTripped), rulesTripped};
}

/**
 * Aggregate form — evaluates rules across all four metrics. Used by the dashboard
 * and storage layers; the simple form above is the test-facing entry point.
 */
export async function evaluateNelsonRulesAllMetrics(
  newMetrics: SpcMetrics,
  priorSeries: {
    median_intensity: number[]; missing_pct: number[];
    control_corr: number[]; protein_count: number[];
  },
  baseline: BaselineSnapshot,
  enabled: SpcRulesEnabled,
): Promise<SpcRuleResult> {
  const tripped: string[] = [];
  const metricNames: Array<keyof BaselineSnapshot> = [
    'median_intensity', 'missing_pct', 'control_corr', 'protein_count',
  ];
  for (const m of metricNames) {
    const newValue = newMetrics[m];
    if (!Number.isFinite(newValue)) continue; // D-03: NaN metric = unavailable, skip
    const series = priorSeries[m].concat([newValue]);
    const r = await evaluateNelsonRules(series, baseline[m].mean, baseline[m].sd, enabled[m], m);
    for (const trip of r.rulesTripped) tripped.push(trip);
  }
  return {status: classifyStatus(tripped), rulesTripped: tripped};
}

export function classifyStatus(rulesTripped: string[]): SpcStatus {
  if (rulesTripped.length === 0) return 'pass';
  for (const t of rulesTripped)
    if (t.startsWith('nelson_1@') || t === 'nelson_1') return 'out_of_control';

  return 'flagged';
}

// =====================================================================================
// Iterative baseline (3σ outlier removal, capped at 2 iterations per Pitfall 6).
// =====================================================================================

function meanSd(values: number[]): {mean: number; sd: number} {
  const n = values.length;
  if (n === 0) return {mean: NaN, sd: NaN};
  let sum = 0;
  for (const v of values) sum += v;
  const mean = sum / n;
  let sse = 0;
  for (const v of values) {
    const d = v - mean;
    sse += d * d;
  }
  // Sample standard deviation (n-1) when n>1; population (n) when n=1.
  const sd = n > 1 ? Math.sqrt(sse / (n - 1)) : 0;
  return {mean, sd};
}

const MAX_BASELINE_ITERATIONS = 2;

export function computeIterativeBaseline(
  values: number[], iterateOutliers: boolean,
): IterativeBaselineResult {
  const includedIdx = new Set<number>();
  for (let i = 0; i < values.length; i++) includedIdx.add(i);
  const iterationTrace: Array<{iter: number; dropped: number[]}> = [];
  let mean = NaN;
  let sd = NaN;

  if (!iterateOutliers) {
    ({mean, sd} = meanSd(values));
    return {
      mean, sd, includedCount: values.length, excludedIndices: [], iterationTrace,
    };
  }

  for (let iter = 1; iter <= MAX_BASELINE_ITERATIONS; iter++) {
    const current = Array.from(includedIdx).map((i) => values[i]);
    const stats = meanSd(current);
    mean = stats.mean;
    sd = stats.sd;
    if (!Number.isFinite(sd) || sd === 0) break;
    const dropped: number[] = [];
    for (const i of includedIdx) {
      const z = (values[i] - mean) / sd;
      if (Math.abs(z) > 3) dropped.push(i);
    }
    if (dropped.length === 0) break;
    for (const i of dropped) includedIdx.delete(i);
    iterationTrace.push({iter, dropped});
    // Recompute after dropping for the final returned mean/sd.
    const updated = Array.from(includedIdx).map((i) => values[i]);
    ({mean, sd} = meanSd(updated));
  }

  const excluded: number[] = [];
  for (let i = 0; i < values.length; i++)
    if (!includedIdx.has(i)) excluded.push(i);

  return {
    mean, sd,
    includedCount: includedIdx.size,
    excludedIndices: excluded,
    iterationTrace,
  };
}

// =====================================================================================
// Status persistence on the analyzed df (tags + belt-and-braces column).
// =====================================================================================

function ensureFreshStringColumn(df: DG.DataFrame, name: string): DG.Column {
  if (df.columns.contains(name))
    df.columns.remove(name);
  return df.columns.addNewString(name);
}

export function setSpcStatus(
  df: DG.DataFrame, metrics: SpcMetrics, ruleResult: SpcRuleResult,
): void {
  df.setTag('proteomics.spc_metrics', JSON.stringify(metrics));
  df.setTag('proteomics.spc_status', ruleResult.status);
  df.setTag('proteomics.spc_rules_tripped', JSON.stringify(ruleResult.rulesTripped));

  // Belt-and-braces (Phase 15 D-05) — single column carries the JSON so a
  // published Project's serializer-strip can be recovered from this column
  // even if df tags don't survive.
  const col = ensureFreshStringColumn(df, BELT_AND_BRACES_COLUMN);
  const payload = JSON.stringify({
    metrics, status: ruleResult.status, rulesTripped: ruleResult.rulesTripped,
  });
  if (df.rowCount === 0) {
    // Empty df has no row to write — the column still pins the schema.
    return;
  }
  col.set(0, payload);
}

/**
 * Recovers metrics from the belt-and-braces column when tags are missing
 * (Phase 15 D-05 fallback — protects against the serializer-strip pattern).
 */
export function recoverSpcMetricsFromColumn(df: DG.DataFrame): SpcMetrics | null {
  if (!df.columns.contains(BELT_AND_BRACES_COLUMN)) return null;
  const col = df.col(BELT_AND_BRACES_COLUMN);
  if (!col || df.rowCount === 0) return null;
  const raw = col.get(0);
  if (typeof raw !== 'string' || raw.length === 0) return null;
  try {
    const parsed = JSON.parse(raw);
    return parsed && parsed.metrics ? (parsed.metrics as SpcMetrics) : null;
  } catch {
    return null;
  }
}
