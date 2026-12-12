import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {floatRaws} from '../utils/raw-buffers';

import {SEMTYPE} from '../utils/proteomics-types';
import {getGroups, GroupAssignment} from './experiment-setup';
import {ChoiceInput, NumberInput, Form, computed} from '@datagrok-libraries/u2';
import {columnsInput} from '@datagrok-libraries/u2/dg';
import {showU2Dialog} from '../utils/u2-dialog';
import '../../css/proteomics.css';

/** Generates a random number from a normal distribution using Box-Muller transform. */
function randomNormal(mean: number, stdev: number): number {
  // Draw u1 in (0, 1] rather than [0, 1): Math.random() can return exactly 0,
  // which would give log(0) = -Infinity and an Infinity/NaN draw.
  const u1 = 1 - Math.random();
  const u2 = Math.random();
  const z = Math.sqrt(-2 * Math.log(u1)) * Math.cos(2 * Math.PI * u2);
  return mean + stdev * z;
}

/** Imputes missing values using the MinProb method (Perseus-style).
 * Draws random values from a downshifted normal distribution
 * simulating low-abundance proteins below detection limit.
 * Returns the total number of imputed values. */
export function imputeMinProb(
  df: DG.DataFrame,
  colNames: string[],
  downshift: number = 1.8,
  width: number = 0.3,
): number {
  let totalImputed = 0;

  for (const name of colNames) {
    const col = df.col(name);
    if (!col) continue;
    if (col.type !== DG.COLUMN_TYPE.FLOAT) continue;

    const avg = col.stats.avg;
    const stdev = col.stats.stdev;
    if (isNaN(avg) || isNaN(stdev) || stdev === 0) continue;

    const imputeMean = avg - downshift * stdev;
    const imputeSd = width * stdev;

    const raw = col.getRawData() as Float32Array | Float64Array;
    for (let i = 0; i < df.rowCount; i++) {
      if (raw[i] === DG.FLOAT_NULL) {
        raw[i] = randomNormal(imputeMean, imputeSd);
        totalImputed++;
      }
    }
  }

  df.fireValuesChanged();
  df.setTag('proteomics.imputed', 'true');
  return totalImputed;
}

/** Imputes missing values using k-nearest neighbor averaging.
 * For each row with missing values, finds the k nearest rows by mean-squared
 * distance (RMSE) over the columns where both rows have valid values, then
 * averages those neighbors' values. Normalizing by sharedCount keeps distances
 * comparable across rows with different numbers of shared observations.
 * Falls back to the column mean when no neighbors have values for a column;
 * if a column is entirely missing, leaves the cell null.
 * Shows a progress indicator and yields to the browser between batches of rows:
 * the search is O(rows² × samples), ~10K proteins × 70 samples, and done in one
 * synchronous pass it froze the tab for most of a minute.
 * Returns the total number of imputed values. */
export async function imputeKnn(
  df: DG.DataFrame,
  colNames: string[],
  k: number = 10,
): Promise<number> {
  const cols = colNames.map((n) => df.col(n))
    .filter((c) => c != null && c.type === DG.COLUMN_TYPE.FLOAT) as DG.Column[];
  if (cols.length === 0) return 0;

  // Cache the underlying typed arrays for direct in-place writes — avoids the
  // JS→native bridge per cell in the inner imputation loops below.
  const rawArrays = cols.map((c) => c.getRawData() as Float32Array | Float64Array);

  const nRows = df.rowCount;
  const nCols = cols.length;

  // Row-major values and missing mask in flat buffers: the distance loop walks
  // one row against every other, so contiguous rows keep it in cache.
  const matrix = new Float64Array(nRows * nCols);
  const missing = new Uint8Array(nRows * nCols);
  for (let c = 0; c < nCols; c++) {
    const raw = rawArrays[c];
    for (let r = 0; r < nRows; r++) {
      const v = raw[r];
      if (v === DG.FLOAT_NULL || !Number.isFinite(v)) missing[r * nCols + c] = 1;
      else matrix[r * nCols + c] = v;
    }
  }

  // Compute column means (from non-missing values) as fallback.
  // Use NaN for all-missing columns so downstream consumers can detect "no signal"
  // rather than silently filling missing cells with a literal 0 (a valid log2 intensity).
  const colMeans = new Float64Array(nCols);
  for (let c = 0; c < nCols; c++) {
    let sum = 0;
    let count = 0;
    for (let r = 0; r < nRows; r++) {
      if (!missing[r * nCols + c]) {
        sum += matrix[r * nCols + c];
        count++;
      }
    }
    colMeans[c] = count > 0 ? sum / count : NaN;
  }

  const rowsWithMissing: number[] = [];
  for (let r = 0; r < nRows; r++) {
    for (let c = 0; c < nCols; c++) {
      if (missing[r * nCols + c]) {
        rowsWithMissing.push(r);
        break;
      }
    }
  }

  const pi = DG.TaskBarProgressIndicator.create('kNN imputation...');
  let totalImputed = 0;
  // The k nearest so far, ascending by distance. A row enters only when strictly
  // closer than the current k-th, and after any equal distance already held, so
  // ties resolve to the lower row index — what a stable sort of all rows gave.
  const nnRow = new Int32Array(k);
  const nnDist = new Float64Array(k);
  const observed = new Int32Array(nCols);
  let lastYield = performance.now();

  try {
    for (let idx = 0; idx < rowsWithMissing.length; idx++) {
      if (performance.now() - lastYield > 50) {
        pi.update(Math.round((idx / rowsWithMissing.length) * 100), `Row ${idx + 1}/${rowsWithMissing.length}`);
        await new Promise((resolve) => setTimeout(resolve, 0));
        lastYield = performance.now();
      }
      const r = rowsWithMissing[idx];
      const base = r * nCols;

      let hasAnyValid = false;
      for (let c = 0; c < nCols; c++)
        if (!missing[base + c]) {hasAnyValid = true; break;}

      if (!hasAnyValid) {
        // All-missing row: use column means, but leave null if the column itself was all-missing
        for (let c = 0; c < nCols; c++) {
          if (isFinite(colMeans[c])) {
            rawArrays[c][r] = colMeans[c];
            totalImputed++;
          }
        }
        continue;
      }

      let nObserved = 0;
      for (let c = 0; c < nCols; c++)
        if (!missing[base + c]) observed[nObserved++] = c;

      let found = 0;
      for (let other = 0; other < nRows; other++) {
        if (other === r) continue;
        const ob = other * nCols;
        let sumSq = 0;
        let sharedCount = 0;
        for (let j = 0; j < nObserved; j++) {
          const c = observed[j];
          if (!missing[ob + c]) {
            const diff = matrix[base + c] - matrix[ob + c];
            sumSq += diff * diff;
            sharedCount++;
          }
        }
        if (sharedCount === 0) continue;
        const dist = Math.sqrt(sumSq / sharedCount);
        if (found === k && dist >= nnDist[k - 1]) continue;
        let pos = found < k ? found : k - 1;
        while (pos > 0 && nnDist[pos - 1] > dist) {
          nnDist[pos] = nnDist[pos - 1];
          nnRow[pos] = nnRow[pos - 1];
          pos--;
        }
        nnDist[pos] = dist;
        nnRow[pos] = other;
        if (found < k) found++;
      }

      // For each missing column in this row, average neighbors' values
      for (let c = 0; c < nCols; c++) {
        if (!missing[base + c]) continue;
        let sum = 0;
        let count = 0;
        for (let j = 0; j < found; j++) {
          const nb = nnRow[j] * nCols + c;
          if (!missing[nb]) {
            sum += matrix[nb];
            count++;
          }
        }
        const val = count > 0 ? sum / count : colMeans[c];
        if (isFinite(val)) {
          rawArrays[c][r] = val;
          totalImputed++;
        }
      }
    }
  } finally {
    pi.close();
  }

  df.fireValuesChanged();
  df.setTag('proteomics.imputed', 'true');
  return totalImputed;
}

/** Imputes missing values by replacing them with zero.
 * Returns the total number of imputed values. */
export function imputeZero(df: DG.DataFrame, colNames: string[]): number {
  let totalImputed = 0;
  for (const name of colNames) {
    const col = df.col(name);
    if (!col || col.type !== DG.COLUMN_TYPE.FLOAT) continue;
    const raw = col.getRawData() as Float32Array | Float64Array;
    for (let i = 0; i < df.rowCount; i++) {
      if (raw[i] === DG.FLOAT_NULL) {
        raw[i] = 0;
        totalImputed++;
      }
    }
  }
  df.fireValuesChanged();
  df.setTag('proteomics.imputed', 'true');
  return totalImputed;
}

/** Imputes missing values by replacing them with the column mean.
 * Returns the total number of imputed values. */
export function imputeMean(df: DG.DataFrame, colNames: string[]): number {
  let totalImputed = 0;
  for (const name of colNames) {
    const col = df.col(name);
    if (!col || col.type !== DG.COLUMN_TYPE.FLOAT) continue;
    const avg = col.stats.avg;
    if (isNaN(avg)) continue;
    const raw = col.getRawData() as Float32Array | Float64Array;
    for (let i = 0; i < df.rowCount; i++) {
      if (raw[i] === DG.FLOAT_NULL) {
        raw[i] = avg;
        totalImputed++;
      }
    }
  }
  df.fireValuesChanged();
  df.setTag('proteomics.imputed', 'true');
  return totalImputed;
}

/** Imputes missing values by replacing them with the column median.
 * Returns the total number of imputed values. */
export function imputeMedian(df: DG.DataFrame, colNames: string[]): number {
  let totalImputed = 0;
  for (const name of colNames) {
    const col = df.col(name);
    if (!col || col.type !== DG.COLUMN_TYPE.FLOAT) continue;
    const med = col.stats.med;
    if (isNaN(med)) continue;
    const raw = col.getRawData() as Float32Array | Float64Array;
    for (let i = 0; i < df.rowCount; i++) {
      if (raw[i] === DG.FLOAT_NULL) {
        raw[i] = med;
        totalImputed++;
      }
    }
  }
  df.fireValuesChanged();
  df.setTag('proteomics.imputed', 'true');
  return totalImputed;
}

/** Per-row count of non-null intensities in each group, from the raw buffers
 * (one native call per column, none per cell). */
function countValidPerGroup(df: DG.DataFrame, groups: GroupAssignment): {g1: Int16Array; g2: Int16Array} {
  const n = df.rowCount;
  const count = (names: string[]): Int16Array => {
    const out = new Int16Array(n);
    const cols = names.map((nm) => df.col(nm)).filter((c): c is DG.Column => c != null);
    for (const raw of floatRaws(cols)) {
      for (let r = 0; r < n; r++)
        if (raw[r] !== DG.FLOAT_NULL && Number.isFinite(raw[r])) out[r]++;
    }
    return out;
  };
  return {g1: count(groups.group1.columns), g2: count(groups.group2.columns)};
}

/** Shows a dialog for imputing missing values with method selection,
 * conditional parameters, and valid-values protein filter. */
export function showImputationDialog(df: DG.DataFrame): void {
  if (df.getTag('proteomics.imputed') === 'true') {
    grok.shell.warning('Missing values already imputed');
    return;
  }

  const log2ColNames = df.columns.toList()
    .filter((c) => c.semType === SEMTYPE.INTENSITY && c.name.startsWith('log2('))
    .map((c) => c.name);

  showU2Dialog('Impute Missing Values', 'imputeMissingValues', () => {
    // Method selector
    const methodInput = new ChoiceInput({
      label: 'Method',
      value: 'MinProb',
      items: ['MinProb', 'kNN', 'Zero', 'Mean', 'Median'],
      nullable: false,
    });

    // Column picker
    const colsInput = columnsInput('Intensity columns', df,
      {value: log2ColNames, filter: (c: DG.Column) => log2ColNames.includes(c.name)});

    // MinProb-specific inputs
    const downshiftInput = new NumberInput({label: 'Downshift', value: 1.8,
      tooltipText: 'Standard deviations to shift left from mean (Perseus default: 1.8)'});
    const widthInput = new NumberInput({label: 'Width', value: 0.3,
      tooltipText: 'Fraction of standard deviation for imputation distribution (Perseus default: 0.3)'});

    // kNN-specific input
    const kInput = new NumberInput({label: 'k (neighbors)', value: 10, mode: 'int'});

    // Valid-values filter
    const minValidInput = new NumberInput({label: 'Min valid values per group', value: 2, mode: 'int'});
    const filterCountDiv = ui.divText('', 'proteomics-dialog-note');

    // Per-row valid-value counts per group, computed ONCE from the raw buffers
    // when the dialog opens. The count preview re-runs on every keystroke in the
    // threshold input; scanning rows × columns with isNone() there was ten
    // million native calls per keystroke on a real report.
    const groupsForFilter = getGroups(df);
    const validCounts = groupsForFilter ? countValidPerGroup(df, groupsForFilter) : null;

    const filterCount = computed(() => {
      const threshold = minValidInput.value ?? 0;
      if (threshold === 0 || !validCounts)
        return `Will keep all ${df.rowCount} proteins`;
      let kept = 0;
      for (let r = 0; r < df.rowCount; r++) {
        // Protein passes if ANY group has >= threshold valid values
        if (validCounts.g1[r] >= threshold || validCounts.g2[r] >= threshold)
          kept++;
      }
      const removed = df.rowCount - kept;
      return `Will keep ${kept}/${df.rowCount} proteins (${removed} removed)`;
    });

    const form = new Form()
      .add(methodInput).add(colsInput)
      .add(downshiftInput).add(widthInput).add(kInput)
      .add(minValidInput).addElement(filterCountDiv);
    // Method-specific parameters show only for their method.
    form.effect(() => {
      const method = methodInput.value;
      downshiftInput.root.style.display = widthInput.root.style.display = method === 'MinProb' ? '' : 'none';
      kInput.root.style.display = method === 'kNN' ? '' : 'none';
      filterCountDiv.textContent = filterCount.value;
    });
    return {form, onOK: async () => {
      const selected = colsInput.peek();
      const method = methodInput.peek();

      // Apply valid-values filter if threshold > 0 and groups exist. The
      // counts were taken at dialog open; nothing mutates the frame in between.
      const threshold = minValidInput.peek() ?? 0;
      if (threshold > 0 && validCounts) {
        const remove = new Uint8Array(df.rowCount);
        let removed = 0;
        for (let r = 0; r < df.rowCount; r++) {
          if (validCounts.g1[r] < threshold && validCounts.g2[r] < threshold) {
            remove[r] = 1;
            removed++;
          }
        }
        if (removed > 0) {
          // removeWhereIdx takes a plain index predicate; removeWhere allocates
          // a Row per row and calls back from Dart, plus a BitSet.get each.
          df.rows.removeWhereIdx((i) => remove[i] === 1);
          grok.shell.info(`Filtered: removed ${removed} proteins below threshold`);
        }
      }

      // Dispatch to selected imputation method. Imputation runs AFTER the valid-values
      // filter above, which has already mutated df.rows — if imputation throws, the
      // filter cannot be reverted, so surface the partial state clearly.
      let count = 0;
      try {
        switch (method) {
        case 'MinProb':
          count = imputeMinProb(df, selected, downshiftInput.peek()!, widthInput.peek()!);
          break;
        case 'kNN':
          count = await imputeKnn(df, selected, kInput.peek()!);
          break;
        case 'Zero':
          count = imputeZero(df, selected);
          break;
        case 'Mean':
          count = imputeMean(df, selected);
          break;
        case 'Median':
          count = imputeMedian(df, selected);
          break;
        }
      } catch (e: any) {
        grok.shell.error(`Imputation failed: ${e?.message ?? e}. ` +
          'Valid-values filter was already applied; data remains filtered but un-imputed.');
        return;
      }

      grok.shell.info(`Imputed ${count} missing values across ${selected.length} columns (${method})`);
    }};
  });
}
