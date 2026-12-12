import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import * as rxjs from 'rxjs';
import {findColumn, findProteomicsColumns} from '../utils/column-detection';
import {SEMTYPE} from '../utils/proteomics-types';
import {categoryReader, floatRaw, setFloatValues} from '../utils/raw-buffers';

/** Module-level subscriptions for cleanup on re-open. */
let activeSubscriptions: rxjs.Subscription[] = [];

/** Default number of terms each dot/bar chart shows (per direction). */
export const CHART_TOP_N = 15;

/** Value/color column the dot + bar charts read. Kept as a plain (non-`~`)
 * name because it is a viewer VALUE binding — a missing value column hard-fails
 * a bar chart on reopen (the original "Column negLog10FDR does not exist" bug). */
export const NEG_LOG10_FDR_COL = 'negLog10FDR';
/** Hidden marker column (auto-hidden via `~` prefix, ignored by the publish
 * shape contract) flagging the top-N terms per direction. Used only inside the
 * per-viewer formula filter, where a parse failure degrades to "show all"
 * rather than crashing — so the `~` name is safe here but not for the value. */
export const CHART_TOP_MARKER_COL = '~enrichChartTop';

/**
 * Adds the two derived columns the enrichment dot/bar charts bind to, directly
 * onto `enrichDf` (idempotent — ensureFreshFloat pattern):
 *   - `negLog10FDR` — -log10(FDR); dot color + bar value. FDR=0 (underflow /
 *     extreme enrichment) maps to the float-underflow ceiling so it stays
 *     visible without colliding with real values like FDR=1e-10.
 *   - `~enrichChartTop` — true for the top-N terms by FDR (ascending) within
 *     each Direction, or overall when there is no Direction column.
 *
 * Both charts bind to `enrichDf` itself rather than to cloned subsets: docked
 * viewers rebind to their host view's primary frame on project reopen, so the
 * columns they read must live on that frame (else the bar chart fatal-errors).
 * Keeping everything on one frame also stops the subset tables from leaking
 * into a published project's table tree.
 */
export function prepareEnrichmentChartColumns(enrichDf: DG.DataFrame, topN: number = CHART_TOP_N): void {
  const fdrCol = enrichDf.col('FDR');
  if (!fdrCol) return;

  const UNDERFLOW_NEGLOG10 = -Math.log10(Number.MIN_VALUE);
  const fdrRaw = fdrCol.getRawData() as Float32Array | Float64Array;
  if (enrichDf.columns.contains(NEG_LOG10_FDR_COL)) enrichDf.columns.remove(NEG_LOG10_FDR_COL);
  const negLogCol = enrichDf.columns.addNewFloat(NEG_LOG10_FDR_COL);
  negLogCol.init((i) => fdrRaw[i] > 0 ? -Math.log10(fdrRaw[i]) : UNDERFLOW_NEGLOG10);
  // Keep it out of the reviewer's grid (best-effort; `~` isn't usable on a
  // viewer value binding). If the tag is stripped on round-trip the only cost
  // is one extra, meaningful numeric column in the grid.
  negLogCol.setTag('.hidden', 'true');

  // Rank terms by FDR (ascending) within each direction and mark the top N.
  const dirCol = enrichDf.col('Direction');
  const groups = new Map<string, {idx: number; fdr: number}[]>();
  for (let i = 0; i < enrichDf.rowCount; i++) {
    if (fdrCol.isNone(i)) continue;
    const key = dirCol ? String(dirCol.get(i)) : '';
    if (!groups.has(key)) groups.set(key, []);
    groups.get(key)!.push({idx: i, fdr: fdrCol.get(i) as number});
  }
  const topMask = new Array<boolean>(enrichDf.rowCount).fill(false);
  for (const arr of groups.values()) {
    arr.sort((a, b) => a.fdr - b.fdr);
    for (let k = 0; k < Math.min(topN, arr.length); k++)
      topMask[arr[k].idx] = true;
  }
  if (enrichDf.columns.contains(CHART_TOP_MARKER_COL)) enrichDf.columns.remove(CHART_TOP_MARKER_COL);
  enrichDf.columns.addNewBool(CHART_TOP_MARKER_COL).init((i) => topMask[i]);
}

/** Per-viewer formula filter: the top-N marked terms, optionally narrowed to one
 * regulation direction. Degrades to "show all rows" if the platform drops the
 * formula on reopen — never a missing-column crash. */
function chartFilter(direction?: 'Up' | 'Down'): string {
  const clauses = [`\${${CHART_TOP_MARKER_COL}}`];
  if (direction) clauses.push(`\${Direction} == "${direction}"`);
  return clauses.join(' and ');
}

/**
 * Creates an enrichment dot plot bound to the shared enrichment frame.
 * X = Gene Ratio, Y = Term Name, size = Gene Count, color = -log10(FDR).
 * Pass `direction` to split into Up/Down via a per-viewer formula filter.
 */
export function createEnrichmentDotPlot(enrichDf: DG.DataFrame, direction?: 'Up' | 'Down'): DG.ScatterPlotViewer {
  const sp = DG.Viewer.scatterPlot(enrichDf, {
    x: 'Gene Ratio',
    y: 'Term Name',
    sizeColumnName: 'Gene Count',
    colorColumnName: NEG_LOG10_FDR_COL,
    markerMinSize: 5,
    markerMaxSize: 25,
    filter: chartFilter(direction),
    title: direction ? `Enrichment — ${direction}` : 'Enrichment Dot Plot',
  } as any);
  return sp;
}

/**
 * Creates an enrichment bar chart (top terms ranked by -log10(FDR)) bound to the
 * shared enrichment frame. Pass `direction` to split into Up/Down.
 */
export function createEnrichmentBarChart(enrichDf: DG.DataFrame, direction?: 'Up' | 'Down'): DG.Viewer {
  const bar = DG.Viewer.barChart(enrichDf, {
    splitColumnName: 'Term Name',
    valueColumnName: NEG_LOG10_FDR_COL,
    valueAggrType: 'avg',
    barSortType: 'by value',
    barSortOrder: 'desc',
    orientation: 'Horizontal',
    filter: chartFilter(direction),
    title: direction ? `Top Enriched — ${direction}` : 'Top Enriched Terms',
  } as any);
  return bar;
}

/** Per-term mean log2FC (directionality). Plain (non-`~`) name because it is a
 * viewer VALUE binding — a missing value column hard-fails a bar chart on reopen
 * (same contract as `negLog10FDR`). Positive = up-regulated direction. */
export const MEAN_LOG2FC_COL = 'Mean log2FC';

/** Each enrichment term's member genes, parsed once from its comma-separated
 * `Intersection` (empty for a term without one). */
export function termMembers(enrichDf: DG.DataFrame): string[][] {
  const col = enrichDf.col('Intersection');
  const out: string[][] = [];
  for (let r = 0; r < enrichDf.rowCount; r++) {
    out.push(!col || col.isNone(r) ? [] :
      String(col.get(r)).split(',').map((g) => g.trim()).filter(Boolean));
  }
  return out;
}

/** The protein table's DE result keyed by gene: each gene's protein rows plus the
 * raw log2FC / p-value / adjusted p-value buffers. */
export interface ProteinGeneIndex {
  rows: Map<string, number[]>;
  fc: Float32Array | Float64Array | null;
  p: Float32Array | Float64Array | null;
  adj: Float32Array | Float64Array | null;
}

/**
 * Indexes `proteinDf`'s rows by gene symbol, or returns null without a gene column.
 * Only the rows enrichment queries are indexed — the filtered rows when a filter
 * is active, which is one comparison of a multi-comparison file — so a term's
 * members are read from the same comparison the term was enriched in.
 */
export function indexProteinGenes(proteinDf: DG.DataFrame): ProteinGeneIndex | null {
  const cols = findProteomicsColumns(proteinDf);
  if (!cols.geneName) return null;
  const {cats, idx} = categoryReader(cols.geneName);
  const filtered = proteinDf.filter.trueCount < proteinDf.rowCount ? proteinDf.filter.getSelectedIndexes() : null;
  const n = filtered ? filtered.length : proteinDf.rowCount;
  const byCat: (number[] | undefined)[] = new Array(cats.length);
  for (let k = 0; k < n; k++) {
    const i = filtered ? filtered[k] : k;
    (byCat[idx[i]] ??= []).push(i);
  }
  const rows = new Map<string, number[]>();
  for (let c = 0; c < cats.length; c++) {
    const gene = (cats[c] ?? '').trim();
    if (!gene || !byCat[c]) continue;
    const existing = rows.get(gene);
    if (existing) existing.push(...byCat[c]!);
    else rows.set(gene, byCat[c]!);
  }
  const raw = (c: DG.Column | null) => c ? floatRaw(c) : null;
  return {rows, fc: raw(cols.log2fc), p: raw(cols.rawPValue), adj: raw(cols.adjPValue)};
}

/**
 * Adds `Mean log2FC` per term onto `enrichDf` (idempotent — remove-then-add): the
 * mean log2FC over the term's `Intersection` member genes, joined from `proteinDf`'s
 * DE result. A gene mapping to several protein rows is averaged first. No-op if the
 * protein df lacks a gene or log2FC column; terms with no member log2FC are null.
 */
export function prepareDirectionalityColumn(enrichDf: DG.DataFrame, proteinDf: DG.DataFrame): void {
  if (!enrichDf.col('Intersection')) return;
  const index = indexProteinGenes(proteinDf);
  const fc = index?.fc;
  if (!index || !fc) return;

  const geneFc = new Map<string, number>();
  for (const [gene, rows] of index.rows) {
    let sum = 0; let n = 0;
    for (const i of rows)
      if (fc[i] !== DG.FLOAT_NULL && Number.isFinite(fc[i])) {sum += fc[i]; n++;}
    if (n > 0) geneFc.set(gene, sum / n);
  }

  const members = termMembers(enrichDf);
  const means = new Float64Array(enrichDf.rowCount);
  for (let r = 0; r < means.length; r++) {
    let sum = 0; let n = 0;
    for (const gene of members[r]) {
      const v = geneFc.get(gene);
      if (v !== undefined) {sum += v; n++;}
    }
    means[r] = n > 0 ? sum / n : DG.FLOAT_NULL;
  }

  if (enrichDf.columns.contains(MEAN_LOG2FC_COL)) enrichDf.columns.remove(MEAN_LOG2FC_COL);
  setFloatValues(enrichDf.columns.addNewFloat(MEAN_LOG2FC_COL), means);
}

/**
 * Diverging bar chart of per-term `Mean log2FC` (up-regulated pathways extend one
 * way, down-regulated the other), filtered to the shared top-N marker. Reads the
 * `Mean log2FC` column prepared by `prepareDirectionalityColumn` — guard on its
 * presence before docking (the publish path may not have prepared it).
 */
export function createDirectionalityBarChart(enrichDf: DG.DataFrame): DG.Viewer {
  return DG.Viewer.barChart(enrichDf, {
    splitColumnName: 'Term Name',
    valueColumnName: MEAN_LOG2FC_COL,
    valueAggrType: 'avg',
    barSortType: 'by value',
    barSortOrder: 'desc',
    orientation: 'Horizontal',
    colorColumnName: MEAN_LOG2FC_COL,
    filter: chartFilter(),
    title: 'Pathway Direction — Mean log2FC',
  } as any);
}

/**
 * Builds a leading-edge DataFrame for one term: its `Intersection` member proteins
 * with `Gene`, `log2FC`, `p-value`, `adj.p-value`, sorted by |log2FC| descending.
 * Always returns a df (0 rows when the term has no resolvable members) so a bound
 * grid can refresh in place on current-row change. Pass a prebuilt `index` when
 * calling repeatedly against the same protein table.
 */
export function buildLeadingEdgeDf(
  enrichDf: DG.DataFrame, proteinDf: DG.DataFrame, termRowIdx: number,
  index: ProteinGeneIndex | null = indexProteinGenes(proteinDf),
): DG.DataFrame {
  const intersectionCol = enrichDf.col('Intersection');
  const genes = intersectionCol && termRowIdx >= 0 && !intersectionCol.isNone(termRowIdx) ?
    new Set(String(intersectionCol.get(termRowIdx)).split(',').map((g) => g.trim()).filter(Boolean)) :
    new Set<string>();

  const memberGenes: string[] = [];
  const memberRows: number[] = [];
  if (index) {
    for (const gene of genes)
      for (const i of index.rows.get(gene) ?? []) {memberGenes.push(gene); memberRows.push(i);}
  }
  const read = (buf: Float32Array | Float64Array | null, i: number): number =>
    buf && Number.isFinite(buf[i]) ? buf[i] : DG.FLOAT_NULL;
  const absFc = (k: number): number => {
    const v = read(index?.fc ?? null, memberRows[k]);
    return v === DG.FLOAT_NULL ? -1 : Math.abs(v);
  };
  const order = memberRows.map((_, k) => k).sort((a, b) => absFc(b) - absFc(a));

  const n = order.length;
  const fcBuf = new Float32Array(n);
  const pBuf = new Float32Array(n);
  const adjBuf = new Float32Array(n);
  for (let k = 0; k < n; k++) {
    const i = memberRows[order[k]];
    fcBuf[k] = read(index?.fc ?? null, i);
    pBuf[k] = read(index?.p ?? null, i);
    adjBuf[k] = read(index?.adj ?? null, i);
  }
  const df = DG.DataFrame.fromColumns([
    DG.Column.fromStrings('Gene', order.map((k) => memberGenes[k])),
    DG.Column.fromFloat32Array('log2FC', fcBuf),
    DG.Column.fromFloat32Array('p-value', pBuf),
    DG.Column.fromFloat32Array('adj.p-value', adjBuf),
  ]);
  df.name = 'Leading edge';
  return df;
}

/**
 * Builds a hub-gene DataFrame: each member gene and how many enriched terms it
 * appears in (a gene counts once per term), sorted descending.
 */
export function buildHubGeneDf(enrichDf: DG.DataFrame): DG.DataFrame {
  const counts = new Map<string, number>();
  for (const genes of termMembers(enrichDf))
    for (const g of new Set(genes)) counts.set(g, (counts.get(g) ?? 0) + 1);
  const entries = [...counts.entries()].sort((a, b) => b[1] - a[1]);
  const df = DG.DataFrame.fromColumns([
    DG.Column.fromStrings('Gene', entries.map((e) => e[0])),
    DG.Column.fromList('int', 'Term Count', entries.map((e) => e[1])),
  ]);
  df.name = 'Hub genes';
  return df;
}

/**
 * Wires enrichment term interactions to the protein DataFrame, keyed on each
 * term's comma-separated `Intersection` member genes → protein rows. All three
 * enrichment charts (grid, dot plot, bar chart) share `enrichDf`, so this single
 * full-frame wiring covers interactions in any of them.
 *
 * Everything drives the volcano's `selection` — the only channel the scatterplot
 * paints visibly for a *set* of proteins (verified live: programmatic
 * `rows.highlight` / `mouseOverRowFunc` do not render). Two channels feed that
 * one selection, with the multi-term selection winning:
 *  - (1)+(3) enrichment **selection** (dot-plot rubber-band, shift/ctrl-click
 *    bars, ctrl-click grid rows) → the UNION of member proteins across every
 *    selected term. An empty enrichment selection clears the volcano selection.
 *  - (2) enrichment **current row** (a single clicked term) → that term's member
 *    proteins, but ONLY when no terms are selected. While a multi-term selection
 *    is active it governs, and current-row changes are ignored — so a trailing
 *    current-row event (fired alongside a select gesture) can't clobber the union.
 *
 * The enrichment **filter** is intentionally NOT reflected (4) — filtering terms
 * declutters the enrichment view; it must not repaint the volcano.
 */
export function wireEnrichmentToVolcano(
  enrichDf: DG.DataFrame,
  proteinDf: DG.DataFrame,
): rxjs.Subscription {
  const geneCol = findColumn(proteinDf, SEMTYPE.GENE_SYMBOL, ['gene name', 'gene symbol']);
  if (!geneCol) return rxjs.Subscription.EMPTY;

  // Build gene -> protein-row index once, bucketing by raw category index so
  // the row scan touches only a typed array — geneCol.get(i)/isNone(i) per row
  // crosses the JS/native boundary once per protein and is the slow half of
  // opening this dashboard on a large frame.
  const cats = geneCol.categories;
  const raw = geneCol.getRawData();
  const catRows: (number[] | undefined)[] = new Array(cats.length);
  for (let i = 0; i < proteinDf.rowCount; i++) {
    const c = raw[i];
    (catRows[c] ??= []).push(i);
  }
  const geneToRows = new Map<string, number[]>();
  for (let c = 0; c < cats.length; c++) {
    const rows = catRows[c];
    if (!rows) continue;
    const gene = (cats[c] ?? '').trim();
    if (!gene) continue; // empty category == the column's null slot
    const existing = geneToRows.get(gene);
    if (existing) // two categories can trim to the same gene
      for (const r of rows) existing.push(r);
    else
      geneToRows.set(gene, rows);
  }

  // Union of protein rows whose gene is a member of ANY of the given enrichment
  // term rows (via each term's comma-separated Intersection string).
  const proteinRowsForTerms = (termRows: Int32Array | number[]): Set<number> => {
    const out = new Set<number>();
    const intersectionCol = enrichDf.col('Intersection');
    if (!intersectionCol) return out;
    for (const r of termRows) {
      if (r < 0 || intersectionCol.isNone(r)) continue;
      const memberGenesStr = intersectionCol.get(r) as string;
      if (!memberGenesStr) continue;
      for (const gene of memberGenesStr.split(',').map((g) => g.trim()).filter(Boolean)) {
        const rows = geneToRows.get(gene);
        if (rows) for (const row of rows) out.add(row);
      }
    }
    return out;
  };

  // Replace the volcano selection with exactly `rows` (empty set → cleared).
  const selectProteins = (rows: Set<number>): void => {
    // One native call for the whole mask; selection.set(row) per member
    // protein was ~90K calls per click on a multi-comparison Candidates frame.
    proteinDf.selection.init((i) => rows.has(i), true);
  };

  // (1)+(3) Selected terms → union of member proteins; no selection → cleared.
  const applySelection = (): void => {
    const termRows = enrichDf.selection.getSelectedIndexes();
    selectProteins(termRows.length > 0 ? proteinRowsForTerms(termRows) : new Set());
  };

  // (2) Single current term → that term's member proteins, but only while no
  // terms are selected; an active multi-term selection governs and wins.
  const applyCurrentRow = (): void => {
    if (enrichDf.selection.trueCount > 0) return;
    const idx = enrichDf.currentRowIdx;
    selectProteins(idx >= 0 ? proteinRowsForTerms([idx]) : new Set());
  };

  // Synchronous on purpose: callers (and the cross-link tests) expect the
  // protein selection to reflect the term selection immediately. Each event
  // costs one native call now that the mask ships via selection.init.
  const sub = new rxjs.Subscription();
  sub.add(enrichDf.onSelectionChanged.subscribe(() => applySelection()));
  sub.add(enrichDf.onCurrentRowChanged.subscribe(() => applyCurrentRow()));
  // Tear down with either frame; callers that drop the returned handle (project
  // reopen) would otherwise keep the protein row map and listeners alive.
  const isLinked = (df: DG.DataFrame) => (df as any)?.dart === (enrichDf as any).dart ||
    (df as any)?.dart === (proteinDf as any).dart;
  sub.add(grok.events.onTableRemoved.subscribe((e) => {
    if (isLinked(e.args.dataFrame)) sub.unsubscribe();
  }));
  return sub;
}

/** True when `enrichDf` carries a Direction column with at least one row in
 * `direction`. Drives the Up/Down 2×2 vs single-chart layout choice. */
function hasDirection(enrichDf: DG.DataFrame, direction: 'Up' | 'Down'): boolean {
  const dirCol = enrichDf.col('Direction');
  if (!dirCol) return false;
  const cat = dirCol.categories.indexOf(direction);
  return cat >= 0 && (dirCol.getRawData() as Int32Array).includes(cat);
}

/**
 * Opens a full enrichment visualization dashboard with dot plot, bar chart,
 * and cross-DataFrame selection wiring to the protein table. When the result
 * carries an R2 Direction column with both Up and Down rows, the Up and Down
 * dot+bar charts are docked side-by-side; otherwise the original single
 * dot+bar layout is used. The Phase-9 volcano cross-link is unchanged.
 */
export function openEnrichmentVisualization(
  enrichDf: DG.DataFrame,
  proteinDf: DG.DataFrame,
): DG.TableView {
  // Clean up previous subscriptions
  for (const sub of activeSubscriptions)
    sub.unsubscribe();
  activeSubscriptions = [];

  // Find or reuse the enrichment results table view. Match by stable .dart
  // identity, NOT `=== enrichDf`: grok.shell.tableViews returns a fresh toJs
  // wrapper per access, so strict-equality misses an already-open view and
  // spawns a duplicate "Enrichment Results (2)" tab (precedent: the protein-TV
  // lookup that used to live here; 13-07 SUMMARY).
  let existing: DG.TableView | undefined;
  for (const v of grok.shell.tableViews)
    if ((v.dataFrame as any)?.dart === (enrichDf as any).dart) {existing = v; break;}

  const tv = existing ?? grok.shell.addTableView(enrichDf);

  // Dock the dot/bar charts onto the ENRICHMENT results view — not the protein
  // view where the volcano lives — so the volcano tab stays uncluttered
  // (light-touch declutter). Surface this view FIRST: docking onto a
  // backgrounded host leaves zero-dimension dock splitters and crashes the Dart
  // scatter plot's smart-labels with
  //   "Failed to execute 'drawImage'... canvas with width or height of 0".
  grok.shell.v = tv;
  const chartHost = tv;

  // D-14 — surface the smart-filter transform stats above the grid when it
  // actually dropped rows. Tag is set only by runEnrichmentPipeline when
  // kept < total; the banner copy is locked in 14-UI-SPEC.md §"Copywriting".
  if (enrichDf.getTag('proteomics.enrichment_smart_filtered') === 'true') {
    const kept = enrichDf.getTag('proteomics.enrichment_smart_filtered_kept') ?? '?';
    const total = enrichDf.getTag('proteomics.enrichment_smart_filtered_total') ?? '?';
    const parents = enrichDf.getTag('proteomics.enrichment_smart_filtered_dropped_parents') ?? '?';
    const cap = enrichDf.getTag('proteomics.enrichment_smart_filtered_cap') ?? '15';
    const banner = ui.divText(
      `Smart pathway filter active: showing ${kept} of ${total} terms ` +
      `(dropped ${parents} generic parents, capped at ${cap} per source). ` +
      `Re-run with the filter off to see all.`);
    banner.dataset.smartFilterBanner = 'true';
    tv.dockManager.dock(banner, DG.DOCK_TYPE.TOP, null, 'Smart Filter Info', 0.1);
  }

  // Dock the dot/bar charts (extracted so the publish path reuses the exact
  // 2×2) and cross-link the frame. Every chart binds to `enrichDf` itself, so
  // the single full-frame wiring covers all of them (and keeps the Intersection
  // column the Phase-9 wiring keys on).
  // Directionality: add per-term Mean log2FC (needs the protein DE result) before
  // docking, so dockEnrichmentCharts can add the diverging bar off the prepared column.
  prepareDirectionalityColumn(enrichDf, proteinDf);
  dockEnrichmentCharts(chartHost, enrichDf);
  activeSubscriptions.push(wireEnrichmentToVolcano(enrichDf, proteinDf));
  // Drill-down: leading-edge proteins for the current term + hub genes.
  activeSubscriptions.push(dockEnrichmentDrillDown(chartHost, enrichDf, proteinDf));

  // The dot/bar charts, the merged enrichment grid, and the smart-filter banner
  // all share this enrichment tab; the volcano stays on its own (protein) tab.
  // The cross-link keeps the two tabs in sync on selection.
  return tv;
}

/** Docks the directional (Up|Down 2×2) or single Dot+Bar enrichment charts onto
 * `host`. Every chart binds to `enrichDf` itself — the derived `negLog10FDR` /
 * `~enrichChartTop` columns are added to that frame and the Up/Down split is a
 * per-viewer formula filter. No cloned subsets, so nothing leaks into a
 * published project's table tree and the charts survive a project round-trip
 * (docked viewers rebind to their host frame on reopen). Pure layout — no
 * subscriptions, no focus changes — shared by the live and publish paths. */
export function dockEnrichmentCharts(host: DG.TableView, enrichDf: DG.DataFrame): void {
  prepareEnrichmentChartColumns(enrichDf);

  if (hasDirection(enrichDf, 'Up') && hasDirection(enrichDf, 'Down')) {
    // Balanced 2×2: [Up Dot | Down Dot] over [Up Bar | Down Bar]. Split the
    // chart region into the two columns FIRST, THEN drop each bar under its dot
    // — docking the bars before the split carved up only the top-left cell and
    // produced a lopsided layout.
    const upDotNode = host.dockManager.dock(
      createEnrichmentDotPlot(enrichDf, 'Up'), DG.DOCK_TYPE.RIGHT, null, 'Up — Dot Plot', 0.6);
    const downDotNode = host.dockManager.dock(
      createEnrichmentDotPlot(enrichDf, 'Down'), DG.DOCK_TYPE.RIGHT, upDotNode, 'Down — Dot Plot', 0.5);
    host.dockManager.dock(
      createEnrichmentBarChart(enrichDf, 'Up'), DG.DOCK_TYPE.DOWN, upDotNode, 'Up — Bar Chart', 0.5);
    host.dockManager.dock(
      createEnrichmentBarChart(enrichDf, 'Down'), DG.DOCK_TYPE.DOWN, downDotNode, 'Down — Bar Chart', 0.5);
    dockDirectionalityBar(host, enrichDf);
    return;
  }

  // Single-direction or no Direction column → one Dot + Bar.
  const dotNode = host.dockManager.dock(
    createEnrichmentDotPlot(enrichDf), DG.DOCK_TYPE.RIGHT, null, 'Dot Plot', 0.5);
  host.dockManager.dock(
    createEnrichmentBarChart(enrichDf), DG.DOCK_TYPE.DOWN, dotNode, 'Bar Chart', 0.5);
  dockDirectionalityBar(host, enrichDf);
}

/** Docks the diverging Mean-log2FC bar under the enrichment charts, but only when
 * the column has been prepared (publish path may skip preparation). Layout ratio
 * is a first cut — needs a runtime pass to tune against the 2×2. */
function dockDirectionalityBar(host: DG.TableView, enrichDf: DG.DataFrame): void {
  if (!enrichDf.columns.contains(MEAN_LOG2FC_COL)) return;
  host.dockManager.dock(
    createDirectionalityBarChart(enrichDf), DG.DOCK_TYPE.DOWN, null, 'Pathway Direction', 0.3);
}

/**
 * Docks a compact drill-down accordion on the enrichment view: a leading-edge
 * grid (the current term's member proteins with DE stats, updated in place on
 * current-row change) plus a lazily-built hub-gene pane (genes ranked by how many
 * enriched terms they drive). Returns the current-row subscription for cleanup.
 *
 * The leading-edge pane is expanded and eager (it is the primary drill-down, and
 * must exist so the current-row handler can refresh it even while collapsed); the
 * hub pane is lazy per the UI tab/accordion contract. Data-URI safe: reuses one
 * grid and reassigns its `dataFrame` rather than re-creating viewers per click.
 */
export function dockEnrichmentDrillDown(
  host: DG.TableView, enrichDf: DG.DataFrame, proteinDf: DG.DataFrame,
): rxjs.Subscription {
  const termNameCol = enrichDf.col('Term Name');
  const index = indexProteinGenes(proteinDf);
  const leadGrid = DG.Viewer.grid(buildLeadingEdgeDf(enrichDf, proteinDf, enrichDf.currentRowIdx, index));
  const header = ui.h3('');
  leadGrid.root.style.flex = '1';
  const leadPanel = ui.divV([header, leadGrid.root], {style: {height: '100%'}});
  leadPanel.dataset.leadingEdgePanel = 'true';

  const refreshLead = (): void => {
    const idx = enrichDf.currentRowIdx;
    const term = idx >= 0 && termNameCol && !termNameCol.isNone(idx) ?
      String(termNameCol.get(idx)) : '(no term selected)';
    const df = buildLeadingEdgeDf(enrichDf, proteinDf, idx, index);
    leadGrid.dataFrame = df;
    header.textContent = `Leading edge — ${term} (${df.rowCount} proteins)`;
  };
  refreshLead();

  const acc = ui.accordion();
  acc.addPane('Leading-edge proteins', () => leadPanel, true);
  // Hub-gene share reflects annotation density as much as biological importance.
  acc.addPane('Hub genes', () => DG.Viewer.grid(buildHubGeneDf(enrichDf)).root, false);

  host.dockManager.dock(acc.root, DG.DOCK_TYPE.RIGHT, null, 'Drill-down', 0.25);
  return enrichDf.onCurrentRowChanged.subscribe(() => refreshLead());
}
