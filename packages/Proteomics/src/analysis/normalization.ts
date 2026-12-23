import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {floatRaw} from '../utils/raw-buffers';
import {vsnInWorker} from './differential-expression';

import {SEMTYPE} from '../utils/proteomics-types';
import {unpivotIntensities} from '../viewers/qc-computations';
import {ChoiceInput, Form} from '@datagrok-libraries/u2';
import {columnsInput} from '@datagrok-libraries/u2/dg';
import {showU2Dialog} from '../utils/u2-dialog';
import '../../css/proteomics.css';

/** Median-centers each specified column in-place.
 * Subtracts the column median from every non-null value.
 * Uses getRawData() for bulk array access instead of per-element get/set. */
export function medianNormalize(df: DG.DataFrame, colNames: string[]): void {
  for (const name of colNames) {
    const col = df.col(name);
    if (!col) continue;
    if (col.type !== DG.COLUMN_TYPE.FLOAT) {
      console.warn(`medianNormalize: skipping non-float column "${name}" (type=${col.type})`);
      continue;
    }

    const median = col.stats.med;
    if (isNaN(median)) continue;

    const raw = col.getRawData() as Float32Array | Float64Array;
    for (let i = 0; i < raw.length; i++) {
      if (raw[i] !== DG.FLOAT_NULL)
        raw[i] -= median;
    }
  }
  df.fireValuesChanged();
  df.setTag('proteomics.normalized', 'true');
}

/** Row mask for the normalization preview: every row up to `cap`, else an even
 * stride through the frame so the sampled distribution mirrors the full one. */
function previewRowMask(rowCount: number, cap: number = 20000): DG.BitSet {
  if (rowCount <= cap) return DG.BitSet.create(rowCount, () => true);
  const stride = Math.ceil(rowCount / cap);
  return DG.BitSet.create(rowCount, (i) => i % stride === 0);
}

/** Quantile-normalizes the specified columns in-place.
 * Aligns all column distributions to the same shape by replacing values
 * with rank-based averages. Missing values are preserved.
 * Uses getRawData() for bulk array access in tight loops. */
export function quantileNormalize(df: DG.DataFrame, colNames: string[]): void {
  if (colNames.length < 2) return;

  const cols = colNames.map((n) => df.col(n))
    .filter((c) => c != null && c.type === DG.COLUMN_TYPE.FLOAT) as DG.Column[];
  if (cols.length < 2) return;

  const nRows = df.rowCount;

  // For each column, collect indices of non-missing values and sort by value
  const colData: {indices: number[]; raw: Float32Array | Float64Array}[] = [];
  for (const col of cols) {
    const raw = col.getRawData() as Float32Array | Float64Array;
    const indices: number[] = [];
    for (let i = 0; i < nRows; i++) {
      if (raw[i] !== DG.FLOAT_NULL)
        indices.push(i);
    }
    // Sort indices by value (ascending)
    indices.sort((a, b) => raw[a] - raw[b]);
    colData.push({indices, raw});
  }

  // Find the maximum number of non-null values across columns
  const maxValid = Math.max(...colData.map((d) => d.indices.length));
  // Need at least 2 values in the most-populated column: the rank interpolation
  // below divides by (maxValid - 1), and quantile normalization is undefined for
  // a single quantile point.
  if (maxValid < 2) return;

  // Compute rank means using scaled rank alignment
  // For each rank position r (0..maxValid-1), compute the mean of values
  // at the corresponding fractional position in each column
  const rankMeans = new Float64Array(maxValid);
  for (let r = 0; r < maxValid; r++) {
    let sum = 0;
    let count = 0;
    for (const d of colData) {
      if (d.indices.length < 2) continue;
      // Map rank r in [0..maxValid-1] to position in this column's sorted values
      const pos = (r / (maxValid - 1)) * (d.indices.length - 1);
      // Interpolate between floor and ceil positions
      const lo = Math.floor(pos);
      const hi = Math.min(Math.ceil(pos), d.indices.length - 1);
      const frac = pos - lo;
      const val = (1 - frac) * d.raw[d.indices[lo]] + frac * d.raw[d.indices[hi]];
      sum += val;
      count++;
    }
    rankMeans[r] = sum / count;
  }

  // Replace each column's sorted values with the corresponding rank mean
  for (const d of colData) {
    const n = d.indices.length;
    // n < 2: a single-value column has no rank spread; (r / (n - 1)) would be
    // 0/0 = NaN. Leave its lone value unchanged rather than corrupting it.
    if (n < 2) continue;
    for (let r = 0; r < n; r++) {
      // Map this column's rank to the global rank mean position
      const globalPos = (r / (n - 1)) * (maxValid - 1);
      const lo = Math.floor(globalPos);
      const hi = Math.min(Math.ceil(globalPos), maxValid - 1);
      const frac = globalPos - lo;
      const val = (1 - frac) * rankMeans[lo] + frac * rankMeans[hi];
      d.raw[d.indices[r]] = val;
    }
  }

  df.fireValuesChanged();
  df.setTag('proteomics.normalized', 'true');
}

/** Variance-stabilizing normalization (vsn's `justvsn`, in the Web Worker) of the raw
 * intensities behind the `log2(...)` columns, whose values it replaces with vsn's glog2.
 * Falls back to quantile normalization when there are no raw columns or vsn fails. */
export async function vsnNormalize(df: DG.DataFrame, colNames: string[]): Promise<void> {
  const rawColNames: string[] = [];
  const log2ColNames: string[] = [];
  for (const name of colNames) {
    if (name.startsWith('log2(') && name.endsWith(')') && df.col(name.slice(5, -1))) {
      rawColNames.push(name.slice(5, -1));
      log2ColNames.push(name);
    }
  }
  const fallback = (warning: string): void => {
    if (colNames.length < 2) {
      grok.shell.warning(`${warning}; quantile normalization needs at least 2 columns, so the data is left as is`);
      return;
    }
    grok.shell.warning(`${warning} — using quantile normalization`);
    quantileNormalize(df, colNames);
  };
  if (rawColNames.length === 0) {
    fallback('No raw intensity columns found for VSN');
    return;
  }

  // MaxQuant writes 0 for a missing intensity and an INT column's null is INT_NULL: both
  // must reach vsn as missing, or its glog turns them into low "observations" and erases the
  // missingness the imputation step handles.
  const nRows = df.rowCount;
  const nSamples = rawColNames.length;
  const x = new Float64Array(nRows * nSamples);
  rawColNames.forEach((name, s) => {
    const raw = floatRaw(df.col(name)!);
    for (let r = 0; r < nRows; r++) {
      const v = raw[r];
      x[r * nSamples + s] = v === DG.FLOAT_NULL || !Number.isFinite(v) || v <= 0 ? NaN : v;
    }
  });

  let h: Float64Array;
  try {
    h = await vsnInWorker(x, nSamples);
  } catch (e: any) {
    console.warn('VSN failed, using quantile fallback:', e);
    fallback(`VSN failed (${e?.message ?? e})`);
    return;
  }
  log2ColNames.forEach((name, s) => {
    const dstRaw = df.col(name)!.getRawData() as Float32Array | Float64Array;
    for (let r = 0; r < nRows; r++) {
      const v = h[r * nSamples + s];
      if (Number.isFinite(v)) dstRaw[r] = v;
    }
  });
  df.fireValuesChanged();
  df.setTag('proteomics.normalized', 'true');
}

/** Shows a dialog for normalizing intensity columns.
 * Supports Median Centering, Quantile, and VSN methods with reactive box plot preview.
 * Displays an inline warning when Spectronaut pre-normalized data is detected. */
export function showNormalizationDialog(df: DG.DataFrame): void {
  if (df.getTag('proteomics.normalized') === 'true') {
    grok.shell.warning('Data already normalized');
    return;
  }

  const log2ColNames = df.columns.toList()
    .filter((c) => c.semType === SEMTYPE.INTENSITY && c.name.startsWith('log2('))
    .map((c) => c.name);

  // Pre-normalized warning banner (NORM-04)
  const warningDiv = ui.div([], 'proteomics-warning-banner');
  warningDiv.style.display = df.getTag('proteomics.preNormalized') === 'true' ? '' : 'none';
  warningDiv.textContent =
    'This data may be pre-normalized (Spectronaut). Additional normalization may distort results.';

  showU2Dialog('Normalize', 'normalize', () => {
    // Method selector (NORM-03)
    const methodInput = new ChoiceInput({
      label: 'Method',
      value: 'Median Centering',
      items: ['Median Centering', 'Quantile', 'VSN'],
      nullable: false,
    });

    // Column picker
    const colsInput = columnsInput('Intensity columns', df,
      {value: log2ColNames, filter: (c: DG.Column) => log2ColNames.includes(c.name)});

    // Box plot preview container
    const plotContainer = ui.div([], 'proteomics-norm-preview');

    function updatePreview(method: string | null, selected: string[]): void {
      plotContainer.innerHTML = '';
      if (selected.length === 0) return;

      // Preview on a strided sample of rows: the box plot needs the shape of each
      // sample's distribution, not every protein, and cloning + normalizing +
      // unpivoting a 500K-row frame on every input change froze the dialog.
      const clone = df.clone(previewRowMask(df.rowCount), selected);
      if (method === 'Median Centering')
        medianNormalize(clone, selected);
      else if (method === 'Quantile')
        quantileNormalize(clone, selected);
      // VSN runs in the worker on OK; the preview shows the distributions before it.

      const longDf = unpivotIntensities(clone, selected);
      const boxPlot = DG.Viewer.boxPlot(longDf, {
        valueColumnName: 'Intensity', categoryColumnName: 'Sample',
      } as any);
      boxPlot.root.style.width = '100%';
      boxPlot.root.style.height = '220px';
      plotContainer.appendChild(boxPlot.root);
    }

    const form = new Form().add(methodInput).add(colsInput).addElement(plotContainer);
    form.effect(() => updatePreview(methodInput.value, colsInput.value));
    return {form, onOK: async () => {
      const selected = colsInput.peek();
      const method = methodInput.peek();
      if (method === 'Median Centering')
        medianNormalize(df, selected);
      else if (method === 'Quantile')
        quantileNormalize(df, selected);
      else if (method === 'VSN')
        await vsnNormalize(df, selected);
      grok.shell.info(`Normalized ${selected.length} columns (${method})`);
    }, lead: [warningDiv]};
  });
}
