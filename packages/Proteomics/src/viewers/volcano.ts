import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';
import * as rxjs from 'rxjs';
import {debounceTime} from 'rxjs/operators';
import {findColumn, significanceLabel} from '../utils/column-detection';
import {SEMTYPE, DIRECTION_COLORS_BASE, DEFAULT_FC_THRESHOLD,
  DEFAULT_P_THRESHOLD, DE_COLUMNS, MetricKind, SIGNIFICANCE_METRIC_TAG} from '../utils/proteomics-types';
import {floatRaw, setFloatValues} from '../utils/raw-buffers';
import {parseAccession} from '../panels/uniprot-panel';
import {getGroups, setGroups, getOrganism} from '../analysis/experiment-setup';
import {setSignificanceMetric} from '../analysis/fdr';
import {
  getSubcellularLocations,
  LOCATION_COLORS,
  ProgressCb,
} from '../analysis/subcellular-location';
import {categoryReader} from '@datagrok-libraries/utils/src/string-categories';

/** -log10 of the smallest representable positive double, used as a sentinel for
 * p-values that underflow to literal 0 (e.g. from t-test extreme inputs).
 * Plotting at this height keeps the point visible but clearly off-scale,
 * rather than colliding with real values like p = 1e-10. */
const UNDERFLOW_NEGLOG10 = -Math.log10(Number.MIN_VALUE);

/** Active color dimension on the volcano (significance categories vs subcellular location). */
export type ColorDim = 'significance' | 'location';

/** Stable, generic column names. The Y/color bindings keep these names across
 * a metric/color toggle; only the values change in place (Pitfall 5 — never
 * early-return on existence, never remove+re-add a bound column). */
const NEG_LOG_COL = 'negLog10P';
const DIRECTION_COL = 'direction';
export const LOCATION_COL = 'Subcellular Location';

/** Module-level subscription store mirrors `enrichment-viewers.ts:9` —
 * disposed at the start of every createVolcanoPlot to prevent stacked
 * overlays / frozen counters on viewer re-entry (Pitfall 6). */
let activeVolcanoSubscriptions: rxjs.Subscription[] = [];

/** Marker class on a volcano's scatter root; scopes the axis-chip-hiding
 * stylesheet so it only affects our volcanoes, never other scatterplots. */
const VOLCANO_ROOT_CLASS = 'proteomics-volcano';

/** Injects the scoped stylesheet that hides the platform's X/Y axis
 * column-selector chips inside a volcano (they duplicated our custom axis
 * labels). `.d4-vertical` (Y) and `.d4-bottom-center` (X) only — the color
 * (`.d4-vertical-right`) and size selectors stay. Idempotent: injected once. */
function ensureVolcanoStyles(): void {
  const id = 'proteomics-volcano-styles';
  if (document.getElementById(id)) return;
  const style = document.createElement('style');
  style.id = id;
  style.textContent =
    `.${VOLCANO_ROOT_CLASS} .d4-column-selector.d4-vertical,` +
    `.${VOLCANO_ROOT_CLASS} .d4-column-selector.d4-bottom-center{display:none !important;}`;
  document.head.appendChild(style);
}

/** Resolves the significance column for the requested metric. `p-value` falls
 * back to `adj.p-value` when the raw p-value column is absent (D-06 guard — no
 * throw, stays on adj.p-value). Throws only when adj.p-value itself is missing
 * (genuinely no DE result). */
function pickMetricColumn(df: DG.DataFrame, metric: MetricKind): DG.Column {
  if (metric === 'p-value') {
    const p = df.col(DE_COLUMNS.P_VALUE);
    if (p) return p;
  }
  const adj = df.col(DE_COLUMNS.ADJ_P_VALUE);
  if (!adj)
    throw new Error('adj.p-value column not found');
  return adj;
}

/** Ensures the -log10(metric) column exists and reflects `metric`. The column
 * name is FIXED so the scatter Y binding is stable; values are ALWAYS re-init
 * in place so a metric toggle updates the axis without rebinding. */
export function ensureNegLog10Column(
  df: DG.DataFrame, metric: MetricKind = 'adj.p-value',
): string {
  const pCol = pickMetricColumn(df, metric);
  const col = df.col(NEG_LOG_COL) ?? df.columns.addNewFloat(NEG_LOG_COL);
  const pRaw = floatRaw(pCol);
  const values = new Float32Array(pRaw.length);
  for (let i = 0; i < values.length; i++) {
    const p = pRaw[i];
    values[i] = p === DG.FLOAT_NULL || !Number.isFinite(p) ? DG.FLOAT_NULL :
      p > 0 ? -Math.log10(p) : UNDERFLOW_NEGLOG10;
  }
  setFloatValues(col, values);
  return NEG_LOG_COL;
}

/** LOCKED color contract (D-04, CONTEXT.md §"Specifics"): magenta = numerator
 * (group1), cyan = denominator (group2), gray = NS. Keys are derived per call
 * from `getGroups(df)`; the ARGB ints are the invariant base, now sourced from
 * `proteomics-types` and re-exported here for existing importers. */
export {DIRECTION_COLORS_BASE};

/** Up/down labels (tab-separated) for a frame showing several comparisons at once; empty
 * when one contrast is shown. Every rebuild of the direction column honors it, so Volcano
 * Options or a QC view does not snap the legend back to a single contrast. */
const MIXED_LABELS_TAG = 'proteomics.direction_mixed_labels';

/** Ensures the direction column, classified against the chosen `metric` (same
 * column the Y axis uses, so dots and coloring never disagree). Updated in
 * place — never remove+re-add (preserves viewer/grid bindings). D-04 migration:
 * category strings derive from `getGroups(df)` (`Enriched in {g1}` / `Enriched
 * in {g2}` / `Not significant`), color map is the LOCKED magenta/cyan/gray. */
export function ensureDirectionColumn(
  df: DG.DataFrame,
  fcThreshold: number,
  pThreshold: number,
  metric: MetricKind = 'adj.p-value',
): string {
  const fcCol = df.col('log2FC');
  if (!fcCol)
    throw new Error('log2FC column not found');
  const pCol = pickMetricColumn(df, metric);

  const groups = getGroups(df);
  const mixed = df.getTag(MIXED_LABELS_TAG)?.split('\t');
  const g1Label = mixed?.length === 2 ? mixed[0] :
    groups ? `Enriched in ${groups.group1.name}` : 'Enriched in group1';
  const g2Label = mixed?.length === 2 ? mixed[1] :
    groups ? `Enriched in ${groups.group2.name}` : 'Enriched in group2';
  const nsLabel = 'Not significant';

  // Raw buffers, not isNone(i)/get(i): refreshVolcanoContrast re-runs this on
  // every filter change, and four native calls per row is ~1.8M round trips on
  // a 440K-row multi-comparison Candidates file.
  const n = df.rowCount;
  const fcRaw = floatRaw(fcCol);
  const pRaw = floatRaw(pCol);
  const vals: string[] = new Array(n);
  for (let i = 0; i < n; i++) {
    const fc = fcRaw[i];
    const p = pRaw[i];
    if (fc === DG.FLOAT_NULL || p === DG.FLOAT_NULL) {vals[i] = nsLabel; continue;}
    if (p <= pThreshold && fc > fcThreshold) vals[i] = g1Label;
    else if (p <= pThreshold && fc < -fcThreshold) vals[i] = g2Label;
    else vals[i] = nsLabel;
  }

  const col = df.col(DIRECTION_COL) ?? df.columns.addNewString(DIRECTION_COL);
  col.init((i) => vals[i]);
  col.meta.colors.setCategorical({
    [g1Label]: DIRECTION_COLORS_BASE.enrichedG1,
    [g2Label]: DIRECTION_COLORS_BASE.enrichedG2,
    [nsLabel]: DIRECTION_COLORS_BASE.notSig,
  });
  return DIRECTION_COL;
}

/** FNV-1a 32-bit hex hash. Deterministic, dependency-free, fast enough for the
 * ~8k-accession stable-sorted join that ensureLocationColumn feeds it. Used
 * only as a cache-invalidation key on the Subcellular Location column. */
function fnv1aHex(s: string): string {
  let h = 0x811c9dc5;
  for (let i = 0; i < s.length; i++) {
    h ^= s.charCodeAt(i);
    h = (h + ((h << 1) + (h << 4) + (h << 7) + (h << 8) + (h << 24))) >>> 0;
  }
  return h.toString(16).padStart(8, '0');
}

/** Cache-invalidation key on the Subcellular Location COLUMN (not the
 * DataFrame). This is the first column-level tag in the package — the
 * DataFrame tag convention covers whole-pipeline workflow state, while
 * per-column cache-invalidation metadata belongs on the column. Documented
 * in 13-08 SUMMARY.md as a new convention. */
const LOCATION_HASH_TAG = 'proteomics.location_acc_hash';

/** Ensures the 'Subcellular Location' categorical column using the shared
 * verbatim-CK-omics service (13-04). Bulk-init string column, the LOCKED 11+1
 * palette via setCategorical, semType = SUBCELLULAR_LOCATION. In place.
 *
 * Short-circuits when the column already exists AND its accession-set hash
 * tag matches the current accession set — skipping the entire fetch+init
 * pipeline. The palette and semType survive on the column object across
 * the short-circuit because `col.meta.colors.setCategorical` and
 * `col.semType` are set on the same column object as last run.
 *
 * `progress` is forwarded to getSubcellularLocations for the fetch phases
 * AND fired once for the 'init-column' phase so the dialog's pi can advance
 * past the post-fetch bulk-init. */
export async function ensureLocationColumn(
  df: DG.DataFrame, progress?: ProgressCb,
): Promise<string> {
  const idCol = findColumn(df, SEMTYPE.PROTEIN_ID,
    ['primary protein id', 'protein id', 'protein ids', 'accession', 'uniprot']) ??
    df.col('Primary Protein ID') ?? df.col('Protein ID');

  const n = df.rowCount;
  const accForRow: (string | null)[] = new Array(n).fill(null);
  const accessions = new Set<string>();
  if (idCol && idCol.type === DG.COLUMN_TYPE.STRING) {
    // Parse each DISTINCT id once, then one pass over the category indices.
    const cats = idCol.categories;
    const accForCat: (string | null)[] = cats.map((c) => c ? parseAccession(c) : null);
    const raw = idCol.getRawData() as Int32Array;
    for (let i = 0; i < n; i++) {
      const acc = accForCat[raw[i]];
      accForRow[i] = acc;
      if (acc) accessions.add(acc);
    }
  } else if (idCol) {
    for (let i = 0; i < n; i++) {
      const raw = idCol.get(i) as string | null;
      const acc = raw ? parseAccession(raw) : null;
      accForRow[i] = acc;
      if (acc) accessions.add(acc);
    }
  }

  // Stable-sorted join → deterministic across calls regardless of row order.
  const currentHash = fnv1aHex([...accessions].sort().join('|'));

  const existing = df.col(LOCATION_COL);
  if (existing && existing.getTag(LOCATION_HASH_TAG) === currentHash) {
    // Short-circuit: column already populated for this exact accession set.
    // Fire 'init-column' so the dialog's pi can advance to 100% and close
    // cleanly without sitting at 0%.
    progress?.(1, 1, 'init-column');
    return LOCATION_COL;
  }

  // Organism (set by the enrichment dialog, persisted as a df tag) narrows the
  // gene-fallback pass so non-human data isn't mis-colored from human entries.
  const locByAcc = await getSubcellularLocations(
    [...accessions], getOrganism(df), progress);
  const vals: string[] = new Array(n);
  for (let i = 0; i < n; i++) {
    const acc = accForRow[i];
    vals[i] = (acc && locByAcc.get(acc)) || 'Unknown';
  }

  const col = existing ?? df.columns.addNewString(LOCATION_COL);
  col.init((i) => vals[i]);
  col.meta.colors.setCategorical(LOCATION_COLORS);
  col.semType = SEMTYPE.SUBCELLULAR_LOCATION;
  // Column-level cache-invalidation tag — see plan 13-08 patterns-established.
  col.setTag(LOCATION_HASH_TAG, currentHash);
  // Final progress tick after bulk-init so the dialog's pi advances past
  // the network phase into 'init-column' done.
  progress?.(1, 1, 'init-column');
  return LOCATION_COL;
}

/** Replaces (never stacks) the volcano threshold lines: horizontal at the
 * significance cutoff and the ±fold-change verticals. */
function applyThresholdLines(
  df: DG.DataFrame, yColName: string, fcThreshold: number, pThreshold: number,
): void {
  const hLine = -Math.log10(pThreshold);
  const yFormulaPrefix = `\${${yColName}}`;
  const fcFormulaPrefix = `\${log2FC}`;
  df.meta.formulaLines.items = df.meta.formulaLines.items.filter((line) => {
    const f = line.formula ?? '';
    return !(typeof f === 'string' &&
      (f.startsWith(yFormulaPrefix) || f.startsWith(fcFormulaPrefix)));
  });
  df.meta.formulaLines.addLine({formula: `${yFormulaPrefix} = ${hLine}`,
    title: `${significanceLabel(df)} = ${pThreshold}`, color: '#888888', width: 1, visible: true});
  df.meta.formulaLines.addLine({formula: `${fcFormulaPrefix} = ${fcThreshold}`,
    title: `log2FC = ${fcThreshold}`, color: '#888888', width: 1, visible: true});
  df.meta.formulaLines.addLine({formula: `${fcFormulaPrefix} = ${-fcThreshold}`,
    title: `log2FC = ${-fcThreshold}`, color: '#888888', width: 1, visible: true});
}

/** UI-SPEC §"Copywriting": Y-axis label depends on the active metric;
 * defaults to adj.p-value mode when the tag is absent. */
function yAxisLabelForMetric(metric: MetricKind | null | undefined): string {
  return metric === 'p-value' ? '-Log10(p-value)' : '-Log10(Q-value)';
}

/** G2 dialog-preload contract: every input in the Volcano Options dialog is
 * seeded from {@link readVolcanoState}. Source-of-truth precedence:
 *   1. `sp.getOptions().look.colorColumnName` → colorDim
 *   2. `df.tag(SIGNIFICANCE_METRIC_TAG)` → metric (set by recomputeVolcano)
 * Pitfall 2 — the dialog snapshots at open time; OK uses input values, never
 * a re-read of sp.getOptions. */
export interface VolcanoState {
  metric: MetricKind;
  colorDim: ColorDim;
}

export function readVolcanoState(df: DG.DataFrame, sp: DG.ScatterPlotViewer): VolcanoState {
  const opts = sp.getOptions() as any;
  const look = opts?.look ?? {};
  const colorDim: ColorDim = look.colorColumnName === LOCATION_COL ? 'location' : 'significance';
  const metric = (df.getTag(SIGNIFICANCE_METRIC_TAG) as MetricKind | null) ?? 'adj.p-value';
  return {metric, colorDim};
}

/** Volcano title synthesis from `proteomics.groups` per UI-SPEC §"Copywriting":
 * `Volcano Plot: {g1} vs {g2}`, or `Volcano Plot` when groups are unset. */
function synthesizeVolcanoTitle(df: DG.DataFrame): string {
  const groups = getGroups(df);
  return groups ?
    `Volcano Plot: ${groups.group1.name} vs ${groups.group2.name}` :
    'Volcano Plot';
}

/** Thresholds the volcano was last drawn with, persisted so the filter-driven
 * contrast refresh redraws the direction column with the SAME cutoffs the user
 * chose in Volcano Options rather than snapping back to the defaults. */
export const VOLCANO_FC_TAG = 'proteomics.volcano_fc_threshold';
export const VOLCANO_P_TAG = 'proteomics.volcano_p_threshold';

function persistVolcanoThresholds(df: DG.DataFrame, fc: number, p: number): void {
  df.setTag(VOLCANO_FC_TAG, String(fc));
  df.setTag(VOLCANO_P_TAG, String(p));
}

/** Reads the persisted thresholds, falling back to the package defaults. */
export function readVolcanoThresholds(df: DG.DataFrame): {fcThreshold: number; pThreshold: number} {
  const parse = (tag: string, fallback: number): number => {
    const v = parseFloat(df.getTag(tag) ?? '');
    return Number.isFinite(v) ? v : fallback;
  };
  return {
    fcThreshold: parse(VOLCANO_FC_TAG, DEFAULT_FC_THRESHOLD),
    pThreshold: parse(VOLCANO_P_TAG, DEFAULT_P_THRESHOLD),
  };
}

/** Distinct non-empty values of `col` among the filtered-in rows, stopping as
 * soon as `limit` of them are seen — callers only need to tell apart "one" from
 * "several", so this stays cheap even with no filter applied. */
function distinctFilteredValues(df: DG.DataFrame, col: DG.Column, limit: number): string[] {
  if (col.type !== DG.COLUMN_TYPE.STRING) return [];
  const raw = col.getRawData();
  const categories = categoryReader(col);
  const seen = new Uint8Array(categories.count);
  const out: string[] = [];
  const filtered = df.filter.getSelectedIndexes();
  for (let k = 0; k < filtered.length; k++) {
    const c = raw[filtered[k]];
    if (seen[c]) continue;
    seen[c] = 1;
    const value = categories.get(c);
    if (value) {
      out.push(value);
      if (out.length >= limit) break;
    }
  }
  return out;
}

/**
 * Re-points the volcano at whichever contrast the user has filtered down to.
 *
 * A Spectronaut Candidates export can stack dozens of comparisons in one frame
 * (the Cytokinetics CSI file is 45 of them, 9,798 proteins each). The parser can
 * only name ONE contrast at import — it reads the first row's Numerator /
 * Denominator — so the title and the `direction` legend labels described an
 * arbitrary comparison no matter which one was on screen. This re-derives them
 * from the rows that are actually visible.
 *
 * Exactly one comparison filtered in → `proteomics.groups`, the direction
 * labels + colors, and the title all move to that contrast (`{num} / {den}` is
 * split on `/`, keeping the parser's numerator-is-group1 convention). Several
 * still visible → the plot is a mixture, so the title says how many rather than
 * claiming a contrast it isn't showing; the legend labels are left alone
 * because there is no single honest pair to relabel them to.
 *
 * Returns true when the direction column was rebuilt (the counter overlay reads
 * its categories, so the caller must refresh it).
 */
export function refreshVolcanoContrast(
  df: DG.DataFrame, sp: DG.ScatterPlotViewer, comparisonCol: DG.Column,
): boolean {
  const active = distinctFilteredValues(df, comparisonCol, Number.MAX_SAFE_INTEGER);

  if (active.length > 1) {
    sp.setOptions({title: `Volcano Plot: ${active.length} comparisons`});
    return relabelMixedDirections(df, active);
  }
  if (active.length === 0) {
    sp.setOptions({title: synthesizeVolcanoTitle(df)});
    return false;
  }

  // Same delimiter and shape the Candidates parser uses (`{num} / {den}`,
  // exactly two parts): splitting on the first bare '/' would cut a condition
  // name that itself contains a slash.
  const parts = active[0].split(' / ');
  if (parts.length !== 2) return false;
  const g1Name = parts[0].trim();
  const g2Name = parts[1].trim();
  if (!g1Name || !g2Name) return false;

  const groups = getGroups(df);
  const titleIsCurrent = ((sp.getOptions() as any)?.look?.title ?? '')
    .startsWith(`Volcano Plot: ${g1Name} vs ${g2Name}`);
  if (groups && groups.group1.name === g1Name && groups.group2.name === g2Name && titleIsCurrent)
    return false; // already showing this contrast — don't rebuild a 440K-row column

  df.setTag(MIXED_LABELS_TAG, '');
  setGroups(df, {
    group1: {name: g1Name, columns: groups?.group1.columns ?? []},
    group2: {name: g2Name, columns: groups?.group2.columns ?? []},
  });

  const metric = (df.getTag(SIGNIFICANCE_METRIC_TAG) as MetricKind | null) ?? 'adj.p-value';
  const {fcThreshold, pThreshold} = readVolcanoThresholds(df);
  ensureDirectionColumn(df, fcThreshold, pThreshold, metric);
  sp.setOptions({title: synthesizeVolcanoTitle(df)});
  return true;
}

/** Direction labels that stay true while several comparisons are plotted together.
 * `proteomics.groups` keeps the last single contrast: no pair describes the mix. */
export function mixedDirectionLabels(comparisons: string[]): {up: string; down: string} {
  const pairs = comparisons.map((c) => c.split(' / ').map((s) => s.trim()));
  const numerators = [...new Set(pairs.map((p) => p[0]))];
  const denominators = [...new Set(pairs.map((p) => p[1]))];
  if (denominators.length !== 1 || pairs.some((p) => p.length !== 2 || !p[0] || !p[1]))
    return {up: 'Enriched in numerator', down: 'Enriched in denominator'};
  const up = numerators.length <= 3 ?
    `Enriched in ${numerators.join(', ')}` : `Enriched in numerator (${numerators.length} comparisons)`;
  return {up, down: `Enriched in ${denominators[0]}`};
}

function relabelMixedDirections(df: DG.DataFrame, comparisons: string[]): boolean {
  const labels = mixedDirectionLabels(comparisons);
  const tag = `${labels.up}\t${labels.down}`;
  if (df.col(DIRECTION_COL) && df.getTag(MIXED_LABELS_TAG) === tag)
    return false; // a full-frame rewrite per filter event is what the early-out is for
  df.setTag(MIXED_LABELS_TAG, tag);
  const metric = (df.getTag(SIGNIFICANCE_METRIC_TAG) as MetricKind | null) ?? 'adj.p-value';
  const {fcThreshold, pThreshold} = readVolcanoThresholds(df);
  ensureDirectionColumn(df, fcThreshold, pThreshold, metric);
  return true;
}

/** Disposes every subscription in `activeVolcanoSubscriptions` and removes any
 * axis-label / counter overlays attached to `sp.root`. Called at the start of
 * every createVolcanoPlot so re-entry never stacks DOM or strands subscribers
 * pointing at a detached viewer (Pitfall 6). */
function disposeVolcanoAttachments(sp?: DG.ScatterPlotViewer): void {
  for (const s of activeVolcanoSubscriptions) s.unsubscribe();
  activeVolcanoSubscriptions = [];
  activeCounterRecompute = null;
  if (sp) {
    for (const sel of [
      '[data-volcano-axis-x]', '[data-volcano-axis-y]', '[data-volcano-counter]',
      '[data-volcano-busy]',
    ])
      sp.root.querySelectorAll(sel).forEach((el) => el.remove());
    sp.removeStatusProvider(COUNTER_STATUS);
  }
}

/** Re-reads the Y-axis label DOM (if present) from the current metric tag.
 * Called by recomputeVolcano after the tag is persisted so the label reflects
 * the new metric immediately (sp.onPropertyChanged doesn't fire when only the
 * tag changes — the yColumnName stays stable). */
function refreshVolcanoAxisLabel(sp: DG.ScatterPlotViewer, df: DG.DataFrame): void {
  const yLabel = sp.root.querySelector<HTMLElement>('[data-volcano-axis-y]');
  if (yLabel) {
    const metric = df.getTag(SIGNIFICANCE_METRIC_TAG) as MetricKind | null;
    yLabel.textContent = yAxisLabelForMetric(metric);
  }
}

/** D-06 live counter overlay: floating div anchored bottom-right of the
 * volcano. Heading + Total + per-category counts (significance categories
 * when color = direction, subcellular location categories when color =
 * Subcellular Location). Counts iterate `df.filter` only (selection toggles
 * trigger a recompute defensively but never change the displayed counts —
 * CONTEXT D-06). Subscriptions are pushed into `activeVolcanoSubscriptions`
 * so disposeVolcanoAttachments tears them down on re-entry (Pitfall 6). */
let activeCounterRecompute: (() => void) | null = null;

/** Repaints the counter overlay immediately. The overlay's own subscription is
 * debounced at 50ms while the contrast refresh runs at 100ms, so relabelling
 * the direction column would otherwise land AFTER the counter had already
 * recomputed and leave stale category rows on screen for a beat. */
export function refreshVolcanoCounter(): void {
  activeCounterRecompute?.();
}

const COUNTER_STATUS = 'proteomics-volcano-counter';

function attachCounterOverlay(sp: DG.ScatterPlotViewer, df: DG.DataFrame): void {
  const host = sp.root;
  host.style.position = host.style.position || 'relative';

  const overlay = ui.divV([]);
  overlay.dataset.volcanoCounter = 'true';
  Object.assign(overlay.style, {
    position: 'absolute', bottom: '8px', right: '8px',
    padding: '8px 16px', background: 'rgba(255,255,255,0.85)',
    borderRadius: '4px', fontSize: '0.9em',
    pointerEvents: 'none', zIndex: '5',
  } as Partial<CSSStyleDeclaration>);
  host.appendChild(overlay);

  // The counter is plain DOM, so it publishes its numbers as viewer readings too:
  // behavioral tests claim them through getWidgetStatus().
  let readings: {[key: string]: number} = {};
  sp.addStatusProvider(COUNTER_STATUS, () => ({values: readings}));

  const recompute = (): void => {
    const total = df.filter.trueCount;
    const colorColName = sp.props.colorColumnName;
    const colorCol = colorColName ? df.col(colorColName) : null;

    // Iterate categories from the column's own category list so zero-count
    // categories still render (D-06: empty filter still shows zeros, not
    // just the categories present in the filtered subset).
    const counts = new Map<string, number>();
    let perCategoryEnabled = false;
    if (colorCol && (colorColName === DIRECTION_COL || colorColName === LOCATION_COL)) {
      perCategoryEnabled = true;
      // Tally against the raw category indices over the filter's cached index
      // list. The previous shape — a full 0..rowCount scan with
      // df.filter.get(i) / colorCol.get(i) per row — made every filter change
      // O(rows) across the JS/native boundary, which stalls the volcano on
      // 500K-row frames.
      const cats = colorCol.categories;
      const raw = colorCol.getRawData();
      const catCounts = new Int32Array(cats.length);
      const filtered = df.filter.getSelectedIndexes();
      for (let k = 0; k < filtered.length; k++)
        catCounts[raw[filtered[k]]]++;
      // Empty categories are the string column's null slot: they were skipped
      // by the old isNone(i) guard, so they stay listed at zero.
      for (let c = 0; c < cats.length; c++)
        counts.set(cats[c], cats[c] ? catCounts[c] : 0);
    }

    readings = {'visible proteins': total};
    for (const [cat, n] of counts)
      if (cat) readings[`visible proteins: ${cat}`] = n;

    overlay.replaceChildren();
    const heading = ui.divText('Visible Proteins');
    heading.style.fontWeight = 'bold';
    overlay.appendChild(heading);
    overlay.appendChild(ui.divText(`Total: ${total.toLocaleString()}`));
    if (perCategoryEnabled) {
      for (const [cat, n] of counts)
        overlay.appendChild(ui.divText(`${cat}: ${n.toLocaleString()}`));
    }
  };

  recompute();
  activeCounterRecompute = recompute;
  activeVolcanoSubscriptions.push(
    df.onFilterChanged.pipe(debounceTime(50)).subscribe(recompute),
    df.onSelectionChanged.pipe(debounceTime(50)).subscribe(recompute),
    sp.onPropertyValueChanged.pipe(debounceTime(50)).subscribe(recompute),
  );
}

/** Attaches DOM overlays for X and Y axis labels (the scatter has no
 * xAxisCustomTitle / yAxisCustomTitle prop). X label is invariant; Y label is
 * driven from SIGNIFICANCE_METRIC_TAG and re-rendered by refreshVolcanoAxisLabel. */
function attachAxisLabels(sp: DG.ScatterPlotViewer, df: DG.DataFrame): void {
  const host = sp.root;
  host.style.position = host.style.position || 'relative';

  const xLabel = ui.divText('Log2 Fold Change');
  xLabel.dataset.volcanoAxisX = 'true';
  Object.assign(xLabel.style, {
    position: 'absolute', bottom: '4px', left: '50%',
    transform: 'translateX(-50%)', fontSize: '0.85em',
    pointerEvents: 'none', background: 'rgba(255,255,255,0.7)',
    padding: '0 4px', zIndex: '4',
  } as Partial<CSSStyleDeclaration>);
  host.appendChild(xLabel);

  const metric = df.getTag(SIGNIFICANCE_METRIC_TAG) as MetricKind | null;
  const yLabel = ui.divText(yAxisLabelForMetric(metric));
  yLabel.dataset.volcanoAxisY = 'true';
  Object.assign(yLabel.style, {
    position: 'absolute', left: '4px', top: '50%',
    transform: 'translateY(-50%) rotate(-90deg)',
    transformOrigin: 'left center', fontSize: '0.85em',
    pointerEvents: 'none', background: 'rgba(255,255,255,0.7)',
    padding: '0 4px', zIndex: '4',
  } as Partial<CSSStyleDeclaration>);
  host.appendChild(yLabel);

  // Defensive: refresh on any property change as a secondary trigger
  // (recomputeVolcano calls refreshVolcanoAxisLabel directly — this catches
  // any external prop edit, e.g. user changes color column via property panel).
  activeVolcanoSubscriptions.push(
    sp.onPropertyValueChanged.pipe(debounceTime(50))
      .subscribe(() => refreshVolcanoAxisLabel(sp, df)),
  );
}

/** 13-10 in-volcano busy overlay. Centered card on `sp.root` showing a phase
 * label and an optional detail line; updated per ProgressCb tick from the
 * caller (e.g. volcanoOptions during a first-time subcellular-location fetch).
 *
 * The TaskBarProgressIndicator at the bottom of the platform shell is too easy
 * to miss while the user stares at a stale-looking volcano (post-13-08 UAT
 * Test 3). This overlay anchors progress on the surface the user is actually
 * watching. Tagged with `data-volcano-busy` so disposeVolcanoAttachments
 * sweeps it on createVolcanoPlot re-entry. */
export function showVolcanoBusy(sp: DG.ScatterPlotViewer, label: string): void {
  // Idempotent: replace any pre-existing overlay rather than stacking.
  hideVolcanoBusy(sp);

  const host = sp.root;
  host.style.position = host.style.position || 'relative';

  const overlay = ui.divV([]);
  overlay.dataset.volcanoBusy = 'true';
  Object.assign(overlay.style, {
    position: 'absolute', top: '50%', left: '50%',
    transform: 'translate(-50%, -50%)',
    padding: '12px 20px', background: 'rgba(255,255,255,0.95)',
    border: '1px solid #ccc', borderRadius: '6px',
    boxShadow: '0 2px 8px rgba(0,0,0,0.15)',
    fontSize: '0.95em', textAlign: 'center',
    pointerEvents: 'none', zIndex: '6',
    maxWidth: '320px',
  } as Partial<CSSStyleDeclaration>);

  const labelDiv = ui.divText(label);
  labelDiv.style.fontWeight = 'bold';
  labelDiv.style.marginBottom = '4px';
  const detailDiv = ui.divText('');
  detailDiv.style.fontSize = '0.85em';
  detailDiv.style.color = '#666';
  overlay.appendChild(labelDiv);
  overlay.appendChild(detailDiv);
  host.appendChild(overlay);
}

export function updateVolcanoBusy(
  sp: DG.ScatterPlotViewer, label: string, detail?: string,
): void {
  const overlay = sp.root.querySelector<HTMLElement>('[data-volcano-busy]');
  if (!overlay) return; // already torn down — caller raced detach
  const [labelDiv, detailDiv] = Array.from(overlay.children) as HTMLElement[];
  if (labelDiv) labelDiv.textContent = label;
  if (detailDiv) detailDiv.textContent = detail ?? '';
}

export function hideVolcanoBusy(sp: DG.ScatterPlotViewer): void {
  sp.root.querySelectorAll('[data-volcano-busy]').forEach((el) => el.remove());
}

/** Column that drives the volcano's point labels. Sparse: it holds the chosen
 * display name only for the labeled rows and '' everywhere else. `~`-prefixed so
 * it stays out of the grid. Labels bind to THIS column (showLabelsFor='All')
 * instead of to df.selection, so labeling no longer hijacks the user's selection
 * — that coupling surfaced as the confusing orange "N selected" on open and let
 * the enrichment cross-link wipe the labels. */
export const VOLCANO_LABEL_COL = '~Volcano label';
/** df.temp key holding the last top-N label set written by applyTopNLabels. */
const LABEL_KEY_TEMP = 'proteomics.volcano_label_key';
/** Persisted top-N label count so the options dialog + search path can read it. */
export const VOLCANO_TOPN_TAG = 'proteomics.volcano_top_n';

/** Optional pinned axis maxima, stored as df tags so they survive the metric /
 * color toggles that re-enter recomputeVolcano (tag-based state, like the metric
 * and top-N). Empty = auto-scale. X is the symmetric |log2FC| bound (pins
 * xMin=-xMax, xMax=+xMax); Y pins the −log10(p) maximum with yMin at 0. Lets
 * analysts fix identical axes across contrasts for side-by-side comparison
 * (CK x_max_var / y_max_var). */
export const VOLCANO_XMAX_TAG = 'proteomics.volcano_x_max';
export const VOLCANO_YMAX_TAG = 'proteomics.volcano_y_max';

/** Reads the pinned axis maxima; a tag that is absent, non-numeric, or ≤ 0 reads
 * as null (auto-scale). */
export function getVolcanoAxisMax(df: DG.DataFrame): {xMax: number | null; yMax: number | null} {
  const parse = (tag: string): number | null => {
    const v = parseFloat(df.getTag(tag) ?? '');
    return Number.isFinite(v) && v > 0 ? v : null;
  };
  return {xMax: parse(VOLCANO_XMAX_TAG), yMax: parse(VOLCANO_YMAX_TAG)};
}

/** Persists the pinned axis maxima; null / non-positive clears the tag (auto). */
export function setVolcanoAxisMax(df: DG.DataFrame, xMax: number | null, yMax: number | null): void {
  const write = (tag: string, v: number | null) =>
    df.setTag(tag, v != null && Number.isFinite(v) && v > 0 ? String(v) : '');
  write(VOLCANO_XMAX_TAG, xMax);
  write(VOLCANO_YMAX_TAG, yMax);
}

/** Applies the pinned axis bounds from the df tags onto the scatterplot. When a
 * bound is unset, resets that axis to the data's actual min/max (a fit-to-data
 * reset) rather than NaN — the platform rejects a NaN viewport ("Viewport can't
 * be infinite"). Called by createVolcanoPlot and every recomputeVolcano so a
 * metric / color toggle keeps the pinned axes. */
export function applyVolcanoAxisBounds(sp: DG.ScatterPlotViewer, df: DG.DataFrame): void {
  const {xMax, yMax} = getVolcanoAxisMax(df);
  if (xMax != null) {
    sp.props.xMin = -xMax;
    sp.props.xMax = xMax;
  } else {
    const fc = df.col('log2FC');
    if (fc != null && Number.isFinite(fc.min) && Number.isFinite(fc.max)) {
      const pad = Math.max((fc.max - fc.min) * 0.05, 1e-6);
      sp.props.xMin = fc.min - pad;
      sp.props.xMax = fc.max + pad;
    }
  }
  if (yMax != null) {
    sp.props.yMin = 0;
    sp.props.yMax = yMax;
  } else {
    const y = df.col(NEG_LOG_COL);
    if (y != null && Number.isFinite(y.max)) {
      sp.props.yMin = 0;
      sp.props.yMax = y.max * 1.05 + 1e-6;
    }
  }
}

/** Display Name (Plan 14-01) is canonical; Gene name is the pre-14-01 fallback. */
function findLabelSource(df: DG.DataFrame): DG.Column | null {
  return findColumn(df, SEMTYPE.DISPLAY_NAME, ['display name']) ??
    findColumn(df, SEMTYPE.GENE_SYMBOL, ['gene name', 'gene symbol']);
}

/** Ranks filtered-in rows by significance (−log10p desc, |log2FC| desc) and
 * returns the top-N row indices. Excludes FLOAT_NULL on either axis. */
function topNBySignificance(df: DG.DataFrame, n: number): number[] {
  if (n <= 0) return [];
  const yCol = df.col(NEG_LOG_COL);
  const fcCol = df.col(DE_COLUMNS.LOG2FC);
  if (!yCol || !fcCol) return [];
  const yRaw = floatRaw(yCol);
  const fcRaw = floatRaw(fcCol);

  // Filtered-in rows come from the BitSet's cached index list; a 0..rowCount
  // scan with df.filter.get(i) plus a per-row Array.push is O(rows) of native
  // calls and reallocation on 500K-row frames.
  const filtered = df.filter.getSelectedIndexes();
  const candidates = new Int32Array(filtered.length);
  let m = 0;
  for (let k = 0; k < filtered.length; k++) {
    const i = filtered[k];
    if (yRaw[i] === DG.FLOAT_NULL || fcRaw[i] === DG.FLOAT_NULL) continue;
    candidates[m++] = i;
  }
  const kept = candidates.subarray(0, m);
  kept.sort((a, b) => {
    const dy = yRaw[b] - yRaw[a]; // higher -log10(p) first
    if (dy !== 0) return dy;
    return Math.abs(fcRaw[b]) - Math.abs(fcRaw[a]);
  });
  return Array.from(kept.subarray(0, Math.min(n, m)));
}

/** Reads the persisted top-N label count (default 15). */
export function getVolcanoTopN(df: DG.DataFrame): number {
  const n = parseInt(df.getTag(VOLCANO_TOPN_TAG) ?? '', 10);
  return Number.isFinite(n) && n >= 0 ? n : 15;
}

/** D-03 top-N point labels — decoupled from df.selection (Pitfall: selection-as-
 * labels conflated the orange highlight with the label set and let the
 * enrichment cross-link wipe it). Populates the sparse {@link VOLCANO_LABEL_COL}
 * with the top-N proteins by significance (plus any `extraRows`, e.g. search
 * matches), '' everywhere else, and binds it as the scatter's label source. The
 * user's selection is never touched. `n=0` with no `extraRows` clears labels. */
export function applyTopNLabels(
  df: DG.DataFrame,
  sp: DG.ScatterPlotViewer,
  n: number = 15,
  extraRows?: Iterable<number>,
): void {
  df.setTag(VOLCANO_TOPN_TAG, String(n));
  const src = findLabelSource(df);
  if (!src) return; // nothing to label with → don't add an empty technical column

  // ensureFreshFloat-style idempotency: reuse the column if present, else add.
  const existed = !!df.col(VOLCANO_LABEL_COL);
  const labelCol = df.col(VOLCANO_LABEL_COL) ?? df.columns.addNewString(VOLCANO_LABEL_COL);

  const show = new Set<number>(topNBySignificance(df, n));
  if (extraRows) for (const i of extraRows) show.add(i);

  // This runs on every debounced filter change. Rewriting a 500K-row string
  // column when the top-N set did not move is pure cost, so key the last
  // written set on the frame and skip the init when it matches.
  const key = `${src.name}|${[...show].sort((a, b) => a - b).join(',')}`;
  const temp = (df as any).temp as Record<string, unknown> | undefined;
  const unchanged = existed && temp && temp[LABEL_KEY_TEMP] === key;
  if (!unchanged) {
    // Bulk init (memory feedback_dg_column_bulk_init — never per-row set).
    labelCol.init((i) => show.has(i) ? String(src.get(i) ?? '') : '');
    if (temp) temp[LABEL_KEY_TEMP] = key;
  }

  sp.props.labelColumnNames = [VOLCANO_LABEL_COL];
  sp.props.showLabelsFor = 'All';
}

/** Creates a volcano plot (ScatterPlotViewer). Defaults match the client
 * CK-omics figure: metric = adj.p-value, color = significance (magenta/cyan/
 * gray per D-04). G1 title is synthesized from `proteomics.groups`, D-03
 * top-N labels are seeded into `df.selection`, label binding prefers
 * `Display Name` (Plan 14-01 contract) with `Gene name` as a graceful fallback
 * for DataFrames predating Plan 14-01. */
export function createVolcanoPlot(
  df: DG.DataFrame,
  options?: {fcThreshold?: number; pThreshold?: number; topNLabels?: number; title?: string},
): DG.ScatterPlotViewer {
  const fcThreshold = options?.fcThreshold ?? DEFAULT_FC_THRESHOLD;
  const pThreshold = options?.pThreshold ?? DEFAULT_P_THRESHOLD;

  // Re-entry contract — dispose every overlay / subscription from a prior
  // createVolcanoPlot call BEFORE attaching new ones (Pitfall 6). We do this
  // again AFTER the new sp is built (with sp passed in) so any orphan DOM on
  // the new sp.root from a previous render is cleared too.
  disposeVolcanoAttachments();

  const initialMetric: MetricKind = (df.getTag(SIGNIFICANCE_METRIC_TAG) as MetricKind | null) ?? 'adj.p-value';
  df.setTag(SIGNIFICANCE_METRIC_TAG, initialMetric);

  persistVolcanoThresholds(df, fcThreshold, pThreshold);
  const yColName = ensureNegLog10Column(df, initialMetric);
  const colorColName = ensureDirectionColumn(df, fcThreshold, pThreshold, initialMetric);

  const sp = df.plot.scatter({
    x: 'log2FC',
    y: yColName,
    color: colorColName,
  });

  applyThresholdLines(df, yColName, fcThreshold, pThreshold);
  sp.props.showViewerFormulaLines = true;
  // Keep filtered-out proteins visible (light gray) so a filter narrows focus
  // without dropping the surrounding context.
  sp.props.showFilteredOutPoints = true;

  // Hide the platform's interactive axis column-selector chips. They render the
  // raw column name ('log2FC' / 'negLog10P') next to each axis and collided with
  // our custom rotated axis labels below (the two overlapping Y titles the fix
  // targets). The `showXSelector`/`showYSelector` props don't suppress them on
  // the current runtime, so we hide the chips with a scoped stylesheet keyed off
  // a marker class; the color/size selectors and canvas ticks are untouched.
  // attachAxisLabels supplies the sole, pretty axis titles.
  ensureVolcanoStyles();
  sp.root.classList.add(VOLCANO_ROOT_CLASS);

  // G1 title synthesis — runs AFTER any caller-passed options.title so the
  // contract is the synthesized string. Callers that need an explicit title
  // can read the synthesized value back via sp.getOptions().look.title.
  const title = options?.title ?? synthesizeVolcanoTitle(df);
  sp.setOptions({title});

  const subsBefore = activeVolcanoSubscriptions.length;
  attachAxisLabels(sp, df);
  attachCounterOverlay(sp, df);
  const ownSubs = activeVolcanoSubscriptions.slice(subsBefore);
  const ownRecompute = activeCounterRecompute;
  applyVolcanoAxisBounds(sp, df);

  // Release this volcano's subscriptions when IT closes, not when the next
  // volcano is created: a closed viewer otherwise keeps recomputing counts into
  // a detached node on every filter change for the life of the frame.
  const closeSub = grok.events.onViewerClosed.subscribe((args) => {
    const v: any = (args as any)?.args?.viewer;
    if (!v || v.dart !== (sp as any).dart) return;
    for (const sub of ownSubs) sub.unsubscribe();
    activeVolcanoSubscriptions = activeVolcanoSubscriptions.filter((sub) => !ownSubs.includes(sub));
    if (activeCounterRecompute === ownRecompute) activeCounterRecompute = null;
    closeSub.unsubscribe();
  });

  // D-03 (decoupled): label the top-N by significance via the sparse label
  // column — NOT via df.selection. topNLabels=0 opts out (no labels).
  applyTopNLabels(df, sp, options?.topNLabels ?? 15);

  return sp;
}

/** Single synchronized recompute: re-runs the metric-parameterized Y and
 * direction helpers and the threshold lines together, then points the scatter
 * at the chosen color dimension. After a Q↔P toggle the Y values, up/down/NS
 * classes and the threshold line all move together — they never disagree.
 * `colorDim`: 'significance' → direction column, 'location' → the locked
 * Subcellular-Location palette. `metric` 'p-value' is guarded (falls back to
 * adj.p-value when the column is absent). */
export async function recomputeVolcano(
  df: DG.DataFrame,
  sp: DG.ScatterPlotViewer,
  metric: MetricKind,
  colorDim: ColorDim,
  fcThreshold = DEFAULT_FC_THRESHOLD,
  pThreshold = DEFAULT_P_THRESHOLD,
  progress?: ProgressCb,
): Promise<void> {
  // Persist BEFORE the column-recompute path so the axis-label refresh below
  // sees the new metric. The metric is frame-wide: enrichment and export follow it.
  setSignificanceMetric(df, metric, fcThreshold, pThreshold);
  persistVolcanoThresholds(df, fcThreshold, pThreshold);

  const yName = ensureNegLog10Column(df, metric);
  const dirName = ensureDirectionColumn(df, fcThreshold, pThreshold, metric);
  applyThresholdLines(df, yName, fcThreshold, pThreshold);

  // Assigning a column property rebinds the scatter even when the name is unchanged
  // (~150 ms per axis on 500K rows), and the names rarely change here.
  const colorName = colorDim === 'location' ? await ensureLocationColumn(df, progress) : dirName;
  if (sp.props.xColumnName !== 'log2FC') sp.props.xColumnName = 'log2FC';
  if (sp.props.yColumnName !== yName) sp.props.yColumnName = yName;
  if (sp.props.colorColumnName !== colorName) sp.props.colorColumnName = colorName;

  refreshVolcanoAxisLabel(sp, df);
  applyVolcanoAxisBounds(sp, df);
}
