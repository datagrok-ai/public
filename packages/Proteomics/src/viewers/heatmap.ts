import * as DG from 'datagrok-api/dg';
import {getGroups} from '../analysis/experiment-setup';
import {findColumn} from '../utils/column-detection';
import {SEMTYPE, DE_COLUMNS} from '../utils/proteomics-types';
import {floatRaw} from '../utils/raw-buffers';

/**
 * Leaf order of a complete-linkage hierarchical clustering over `rows` points
 * whose coordinates are the per-column values in `cols` (missing → 0, i.e. the
 * column mean in z-score space). Returns null when there is nothing to
 * cluster. O(n²) memory, O(n³) worst-case time — fine for the top-N heatmap.
 *
 * Merge order is deterministic (lowest index wins ties), and at each merge the
 * child whose nearest outside neighbour is closer is placed first, which keeps
 * similar profiles adjacent across cluster boundaries.
 */
export function clusterRowOrder(cols: DG.Column[], rows: number): number[] | null {
  if (rows < 3 || cols.length === 0) return null;
  const raws = cols.map(floatRaw);
  const d = cols.length;
  const point = (i: number): Float64Array => {
    const p = new Float64Array(d);
    for (let c = 0; c < d; c++) {
      const v = raws[c][i];
      p[c] = v === DG.FLOAT_NULL || !Number.isFinite(v) ? 0 : v;
    }
    return p;
  };
  const pts: Float64Array[] = [];
  for (let i = 0; i < rows; i++) pts.push(point(i));

  // Pairwise Euclidean distances, upper triangle in a flat array.
  const dist = new Float64Array(rows * rows);
  for (let i = 0; i < rows; i++) {
    for (let j = i + 1; j < rows; j++) {
      let s = 0;
      for (let c = 0; c < d; c++) { const t = pts[i][c] - pts[j][c]; s += t * t; }
      const v = Math.sqrt(s);
      dist[i * rows + j] = v;
      dist[j * rows + i] = v;
    }
  }

  // Agglomerate: each cluster keeps its member list (in leaf order) and the
  // complete-linkage distance to every other live cluster.
  const members: number[][] = [];
  const alive: boolean[] = new Array(rows).fill(true);
  for (let i = 0; i < rows; i++) members.push([i]);
  const cd = dist.slice(); // cluster-to-cluster distances, complete linkage
  let live = rows;
  while (live > 1) {
    let best = Infinity; let a = -1; let b = -1;
    for (let i = 0; i < rows; i++) {
      if (!alive[i]) continue;
      for (let j = i + 1; j < rows; j++) {
        if (!alive[j]) continue;
        const v = cd[i * rows + j];
        if (v < best) { best = v; a = i; b = j; }
      }
    }
    if (a < 0) break;
    // Orientation: put the child that is closer to the rest of the data first.
    const nearest = (k: number): number => {
      let m = Infinity;
      for (let i = 0; i < rows; i++) {
        if (!alive[i] || i === a || i === b) continue;
        m = Math.min(m, cd[k * rows + i]);
      }
      return m;
    };
    const merged = nearest(a) <= nearest(b) ? members[a].concat(members[b]) : members[b].concat(members[a]);
    members[a] = merged;
    alive[b] = false;
    live--;
    for (let i = 0; i < rows; i++) {
      if (!alive[i] || i === a) continue;
      const v = Math.max(cd[a * rows + i], cd[b * rows + i]);
      cd[a * rows + i] = v;
      cd[i * rows + a] = v;
    }
  }
  const root = members.findIndex((_, i) => alive[i]);
  return root >= 0 ? members[root] : null;
}

/** Z-score normalize a value given mean and standard deviation. */
function zScore(value: number, mean: number, std: number): number {
  return std > 0 ? (value - mean) / std : 0;
}

/**
 * Creates an expression heatmap (Grid in heatmap mode) on a cloned DataFrame
 * containing only the top-N most significant proteins. The clone isolates
 * the heatmap's filter, z-score columns, and sort order from the original
 * DataFrame so that other viewers (volcano plot) are not affected.
 *
 * Rows are ordered by client-side hierarchical clustering (complete linkage,
 * Euclidean distance on the z-score profiles); when clustering is not possible
 * (fewer than three rows, or no z-score columns) rows are sorted by adj.p-value.
 *
 * Z-score normalization uses statistics computed across ALL rows of the original
 * DataFrame for statistical correctness, but z-score columns are only added to the
 * cloned DataFrame.
 */
export async function createExpressionHeatmap(
  df: DG.DataFrame,
  options?: {topN?: number; labelCol?: string; title?: string},
): Promise<DG.Grid> {
  const topN = options?.topN ?? 50;
  const labelColName = options?.labelCol ?? 'Gene Name';

  // 1. Check prerequisites
  if (df.getTag('proteomics.de_complete') !== 'true')
    throw new Error('Differential expression must be run first');

  const groups = getGroups(df);
  if (!groups)
    throw new Error('Experimental groups must be annotated first');

  // 2. Select top N proteins by adj.p-value (ascending)
  const adjPCol = df.col(DE_COLUMNS.ADJ_P_VALUE);
  if (!adjPCol)
    throw new Error('adj.p-value column not found');

  // Collect row indices with non-null adj.p-value, sorted ascending. Read the
  // raw buffer and rank an Int32Array of indices: isNone(i)/get(i) per row are
  // native round-trips, and the old {idx, pVal} objects allocated once per row.
  // floatRaw normalizes an INT-typed column's null sentinel to FLOAT_NULL.
  const adjPRaw = floatRaw(adjPCol);
  const ranked = new Int32Array(df.rowCount);
  let m = 0;
  for (let i = 0; i < df.rowCount; i++)
    if (adjPRaw[i] !== DG.FLOAT_NULL) ranked[m++] = i;

  const kept = ranked.subarray(0, m);
  kept.sort((a, b) => adjPRaw[a] - adjPRaw[b]);

  const topNIndices = new Set<number>();
  for (let i = 0; i < Math.min(topN, m); i++)
    topNIndices.add(kept[i]);

  // 3. Clone the DataFrame with only top-N rows (filter isolation).
  // BitSet.create(length, predicate) fills a JS buffer and ships it in one
  // native call; `filter.set(idx, true)` per index is a native call each, and
  // each one fires a change notification.
  const heatmapDf = df.clone(DG.BitSet.create(df.rowCount, (i) => topNIndices.has(i)));

  // 4. Compute z-score columns on the cloned DataFrame
  // Statistics (mean, std) are computed across ALL rows of the original df for correctness,
  // then z-scores are computed on the cloned rows only.
  const allIntensityCols = [...groups.group1.columns, ...groups.group2.columns];
  const zScoreColNames: string[] = [];

  for (const colName of allIntensityCols) {
    const zColName = `_zscore_${colName}`;
    zScoreColNames.push(zColName);

    const srcColOrig = df.col(colName);
    if (!srcColOrig) continue;

    // Compute mean and std across all non-null values in the ORIGINAL column.
    // Use direct typed-array access to skip the per-row JS->native interop.
    const origRaw = floatRaw(srcColOrig);
    let sum = 0;
    let sumSq = 0;
    let count = 0;
    for (let i = 0; i < df.rowCount; i++) {
      const v = origRaw[i];
      if (v !== DG.FLOAT_NULL) {
        sum += v;
        sumSq += v * v;
        count++;
      }
    }

    const colMean = count > 0 ? sum / count : 0;
    const variance = count > 1 ? (sumSq - sum * sum / count) / (count - 1) : 0;
    const colStd = Math.sqrt(variance);

    // Apply z-scores to the cloned DataFrame
    const srcColClone = heatmapDf.col(colName);
    if (!srcColClone) continue;

    const srcRaw = floatRaw(srcColClone);
    const zCol = heatmapDf.columns.addNewFloat(zColName);
    zCol.init((i) => srcRaw[i] === DG.FLOAT_NULL ? DG.FLOAT_NULL : zScore(srcRaw[i], colMean, colStd));
  }

  // 5. Create Grid on the cloned DataFrame
  const grid = heatmapDf.plot.grid();

  // 6. Column visibility -- hide everything, then show label + z-score columns
  for (let i = 0; i < grid.columns.length; i++) {
    const gc = grid.columns.byIndex(i);
    if (gc) gc.visible = false;
  }

  // Show label column (gene symbol preferred, protein ID as fallback)
  const labelCol = findColumn(heatmapDf, SEMTYPE.GENE_SYMBOL, [labelColName.toLowerCase(), 'gene symbol'])
    ?? findColumn(heatmapDf, SEMTYPE.PROTEIN_ID, ['protein id', 'majority protein id', 'accession']);
  if (labelCol) {
    const labelGc = grid.columns.byName(labelCol.name);
    if (labelGc) labelGc.visible = true;
  }

  // Show z-score columns in group order (control left, treatment right)
  const group1ZCols = groups.group1.columns.map((c) => `_zscore_${c}`);
  const group2ZCols = groups.group2.columns.map((c) => `_zscore_${c}`);

  for (const zColName of [...group1ZCols, ...group2ZCols]) {
    const gc = grid.columns.byName(zColName);
    if (gc) gc.visible = true;
  }

  // 7. Order rows by hierarchical clustering on the z-score profiles so
  // co-regulated proteins sit together. Runs client-side: the heatmap holds at
  // most top-N rows (tens to a few hundred), so complete-linkage agglomeration
  // on an N×N distance matrix is instant and needs neither the Dendrogram
  // package nor an R/Python round trip. (The previous Dendrogram call passed a
  // Grid and a string[] where a DataFrame and ColumnList were expected, threw
  // every time, and was silently caught — no heatmap was ever clustered.)
  const zCols = zScoreColNames.map((n) => heatmapDf.col(n)).filter((c): c is DG.Column => c != null);
  const order = clusterRowOrder(zCols, heatmapDf.rowCount);
  if (order)
    grid.setRowOrder(order);
  else
    grid.sort([DE_COLUMNS.ADJ_P_VALUE]);

  // 8. Configure Grid for heatmap display
  grid.props.isHeatmap = true;
  grid.props.isGrid = false;

  if (options?.title)
    grid.setOptions({title: options.title});

  return grid;
}
