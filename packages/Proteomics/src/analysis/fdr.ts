import * as DG from 'datagrok-api/dg';

import {DE_COLUMNS, MetricKind, SIGNIFICANCE_METRIC_TAG} from '../utils/proteomics-types';
import {findProteomicsColumns} from '../utils/column-detection';
import {floatRaw} from '../utils/raw-buffers';

export const FDR_METHOD_TAG = 'proteomics.fdr_method';

/** Estimate of the share of true null hypotheses: the p-values above lambda are taken to be
 * uniform nulls. The +1 is Storey, Taylor & Siegmund's (2004) finite-sample form, which keeps
 * pi0 above 0 when no p-value exceeds lambda (pi0 = 0 would make every q-value 0). Capped at
 * 1. A fixed lambda = 0.5, not the R qvalue package's spline smoother over a lambda grid, so
 * values can differ slightly from it. */
export function storeyPi0(p: ArrayLike<number>, lambda: number = 0.5): number {
  if (p.length === 0) return 1;
  let above = 0;
  for (let i = 0; i < p.length; i++)
    if (p[i] > lambda) above++;
  return Math.min(1, (above + 1) / (p.length * (1 - lambda)));
}

/** Storey q-values: the Benjamini–Hochberg step-up scaled by pi0, made monotone from the
 * largest p-value down and capped at 1. With pi0 = 1 this is exactly BH. */
export function storeyQValues(p: ArrayLike<number>, lambda: number = 0.5): Float64Array {
  const m = p.length;
  const q = new Float64Array(m);
  if (m === 0) return q;
  const pi0 = storeyPi0(p, lambda);
  const order = Array.from({length: m}, (_, i) => i).sort((a, b) => p[a] - p[b]);
  let running = 1;
  for (let k = m - 1; k >= 0; k--) {
    const i = order[k];
    running = Math.min(running, pi0 * m * p[i] / (k + 1));
    q[i] = Math.min(1, running);
  }
  return q;
}

/** Replaces the adjusted p-values a DE run wrote with Storey q-values computed from its raw
 * p-values, and recomputes `significant` against them. Rows without a raw p-value stay
 * untested. Returns pi0 so the caller can report it. */
export function applyStoreyQValues(df: DG.DataFrame, fcThreshold: number, pThreshold: number): number {
  const pCol = df.col(DE_COLUMNS.P_VALUE);
  const adjCol = df.col(DE_COLUMNS.ADJ_P_VALUE);
  const fcCol = df.col(DE_COLUMNS.LOG2FC);
  const sigCol = df.col(DE_COLUMNS.SIGNIFICANT);
  if (!pCol || !adjCol || !fcCol || !sigCol)
    throw new Error('Storey q-values need the p-value, adj.p-value, log2FC and significant columns');

  const pRaw = floatRaw(pCol);
  const fcRaw = floatRaw(fcCol);
  const tested: number[] = [];
  const pTested: number[] = [];
  for (let i = 0; i < pRaw.length; i++) {
    if (pRaw[i] === DG.FLOAT_NULL || !Number.isFinite(pRaw[i])) continue;
    tested.push(i);
    pTested.push(pRaw[i]);
  }
  const q = storeyQValues(pTested);
  const adj = new Float32Array(df.rowCount).fill(DG.FLOAT_NULL);
  for (let j = 0; j < tested.length; j++)
    adj[tested[j]] = q[j];

  adjCol.init((i) => adj[i]);
  sigCol.init((i) => adj[i] !== DG.FLOAT_NULL && fcRaw[i] !== DG.FLOAT_NULL &&
    Math.abs(fcRaw[i]) >= fcThreshold && adj[i] <= pThreshold);
  df.setTag(FDR_METHOD_TAG, 'Storey');
  df.fireValuesChanged();
  return storeyPi0(pTested);
}

/** Makes `metric` the column the whole analysis gates on (volcano, enrichment, export,
 * heatmap ranking) and rewrites `significant` against it. A frame without a raw p-value
 * stays on the adjusted one. */
export function setSignificanceMetric(
  df: DG.DataFrame, metric: MetricKind, fcThreshold: number, pThreshold: number,
): void {
  df.setTag(SIGNIFICANCE_METRIC_TAG, metric);
  const cols = findProteomicsColumns(df);
  const sigCol = df.col(DE_COLUMNS.SIGNIFICANT);
  if (!sigCol || !cols.pValue || !cols.log2fc) return;
  const pRaw = floatRaw(cols.pValue);
  const fcRaw = floatRaw(cols.log2fc);
  sigCol.init((i) => pRaw[i] !== DG.FLOAT_NULL && fcRaw[i] !== DG.FLOAT_NULL &&
    Math.abs(fcRaw[i]) >= fcThreshold && pRaw[i] <= pThreshold);
}
