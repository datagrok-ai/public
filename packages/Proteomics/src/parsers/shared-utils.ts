import * as DG from 'datagrok-api/dg';
import {SEMTYPE} from '../utils/proteomics-types';

/** Creates log2-transformed copies of the specified columns.
 * Original columns get SEMTYPE.INTENSITY. New log2 columns get SEMTYPE.INTENSITY
 * and names prefixed with 'log2(...)'.
 * Zero, negative, and null values produce DG.FLOAT_NULL in the log2 column. */
export function log2TransformColumns(df: DG.DataFrame, colNames: string[]): void {
  let nonFiniteCount = 0;
  for (const name of colNames) {
    const col = df.col(name);
    if (!col) continue;
    col.semType = SEMTYPE.INTENSITY;
    const log2Name = `log2(${name})`;
    const log2Col = df.columns.addNewFloat(log2Name);
    // Read the source through its raw buffer. `col.isNone(i)` + `col.get(i)`
    // inside init() are two JS/native round-trips per row per sample — tens of
    // millions of them on a 500K-row report with 20 samples. The raw buffer
    // carries the type's own null sentinel, so the null test comes for free.
    const raw = col.type === DG.COLUMN_TYPE.FLOAT ? col.getRawData() as Float32Array | Float64Array
      : col.type === DG.COLUMN_TYPE.INT ? col.getRawData() as Int32Array : null;
    const rawNull = col.type === DG.COLUMN_TYPE.INT ? DG.INT_NULL : DG.FLOAT_NULL;
    if (raw != null) {
      log2Col.init((i) => {
        const val = raw[i];
        if (val === rawNull) return DG.FLOAT_NULL;
        if (Number.isNaN(val)) { nonFiniteCount++; return DG.FLOAT_NULL; }
        return val > 0 ? Math.log2(val) : DG.FLOAT_NULL;
      });
    } else {
      log2Col.init((i) => {
        if (col.isNone(i)) return DG.FLOAT_NULL;
        const val = Number(col.get(i));
        if (isNaN(val)) { nonFiniteCount++; return DG.FLOAT_NULL; }
        return val > 0 ? Math.log2(val) : DG.FLOAT_NULL;
      });
    }
    log2Col.semType = SEMTYPE.INTENSITY;
  }
  if (nonFiniteCount > 0)
    console.warn(`log2TransformColumns: ${nonFiniteCount} non-numeric value(s) dropped to null`);
}

/** Copies intensity columns with log2() prefix for already-transformed data.
 * No math transformation -- just copies values into log2-named columns
 * for downstream compatibility. Sets both original and log2 column
 * semType = SEMTYPE.INTENSITY. */
export function copyAsLog2Columns(df: DG.DataFrame, colNames: string[]): void {
  for (const name of colNames) {
    const col = df.col(name);
    if (!col) continue;
    col.semType = SEMTYPE.INTENSITY;
    const log2Name = `log2(${name})`;
    const log2Col = df.columns.addNewFloat(log2Name);
    // Raw-buffer copy — see log2TransformColumns on why not col.get(i).
    const raw = col.type === DG.COLUMN_TYPE.FLOAT ? col.getRawData() as Float32Array | Float64Array
      : col.type === DG.COLUMN_TYPE.INT ? col.getRawData() as Int32Array : null;
    const rawNull = col.type === DG.COLUMN_TYPE.INT ? DG.INT_NULL : DG.FLOAT_NULL;
    if (raw != null)
      log2Col.init((i) => raw[i] === rawNull ? DG.FLOAT_NULL : raw[i]);
    else
      log2Col.init((i) => col.isNone(i) ? DG.FLOAT_NULL : Number(col.get(i)));
    log2Col.semType = SEMTYPE.INTENSITY;
  }
}

/** Creates a primary (first semicolon-delimited entry) column if semicolons
 * are detected in source data. Skips creation entirely if no semicolons found. */
export function addPrimaryColumnIfNeeded(
  df: DG.DataFrame, sourceColName: string, newName: string, semType: string,
): void {
  const srcCol = df.col(sourceColName);
  if (!srcCol) return;

  // Both the semicolon scan and the split run once per DISTINCT value off the
  // category dictionary; only the final row pass is O(rows), and it is a
  // typed-array lookup rather than a srcCol.get(i) native call per row.
  if (srcCol.type !== DG.COLUMN_TYPE.STRING) return;
  const cats = srcCol.categories;
  const primaryByCat: (string | null)[] = new Array(cats.length);
  let hasSemicolon = false;
  for (let c = 0; c < cats.length; c++) {
    const val = cats[c];
    if (typeof val !== 'string' || val.length === 0) { primaryByCat[c] = null; continue; }
    const idx = val.indexOf(';');
    if (idx >= 0) hasSemicolon = true;
    primaryByCat[c] = idx >= 0 ? val.substring(0, idx) : val;
  }
  if (!hasSemicolon) return;

  const raw = srcCol.getRawData();
  const newCol = df.columns.addNewString(newName);
  newCol.init((i) => primaryByCat[raw[i]]);
  newCol.semType = semType;
}

/** Detects whether intensity columns appear to be log2-transformed.
 * Samples up to 200 non-null numeric values across the specified columns.
 * Heuristic: values >= 1000 suggest raw intensities; values in [0, 30] suggest log2. */
export function detectLog2Status(
  df: DG.DataFrame, colNames: string[],
): {isLog2: boolean; message: string} {
  let inLog2Range = 0;
  let inRawRange = 0;
  let total = 0;
  const maxSamples = 200;

  const numericCols = colNames
    .map((n) => df.col(n))
    .filter((c): c is DG.Column => c !== null &&
      (c.type === DG.COLUMN_TYPE.FLOAT || c.type === DG.COLUMN_TYPE.INT || c.type === DG.COLUMN_TYPE.BIG_INT));

  // Spread the sample budget across the FULL height of every column with a
  // stride, rather than taking the first 200 contiguous rows. A contiguous scan
  // biases toward whatever sits at the top of the frame — for a low-dynamic-range
  // raw dataset (e.g. iBAQ with a long low-abundance head) that head is dominated
  // by small values that look log2-scaled, so the high (>=1000) values that prove
  // the data is raw never got sampled and the transform was wrongly skipped.
  const totalCells = numericCols.length * df.rowCount;
  const stride = totalCells > maxSamples ? Math.max(1, Math.floor(totalCells / maxSamples)) : 1;

  // Only count values that fall in either bucket — ambiguous "middle" values
  // (e.g. 31..999) carry no signal about scale, and counting them in `total`
  // makes the ratios below unreliable on heterogeneous datasets.
  for (const col of numericCols) {
    for (let i = 0; i < df.rowCount && total < maxSamples; i += stride) {
      if (col.isNone(i)) continue;
      const val = Number(col.get(i));
      if (val >= 0 && val <= 30) { inLog2Range++; total++; } else if (val >= 1000) { inRawRange++; total++; }
    }
    if (total >= maxSamples) break;
  }

  if (total === 0)
    return {isLog2: false, message: 'No intensity values found'};
  // A value >= 1000 cannot be a log2-transformed abundance (those top out near
  // ~40), so the PRESENCE of raw-range values means the data is raw even when
  // most sampled values sit in [0, 30] and superficially look log2. Require a
  // small floor (>= 2 values and > 2% of the sample) so a lone corrupt outlier
  // in genuinely log2 data can't flip the verdict.
  if (inRawRange >= 2 && inRawRange / total > 0.02)
    return {isLog2: false, message: 'Data appears to be raw intensities'};
  if (inLog2Range / total > 0.8)
    return {isLog2: true, message: 'Data appears to be already log2-transformed'};
  return {isLog2: false, message: 'Could not determine data scale'};
}

/** Detects delimiter by checking the first line for tab vs comma prevalence.
 * Returns '\t' or ','. */
export function detectDelimiter(text: string): string {
  const newlineIdx = text.indexOf('\n');
  const firstLine = newlineIdx >= 0 ? text.substring(0, newlineIdx) : text;
  const tabs = (firstLine.match(/\t/g) || []).length;
  const commas = (firstLine.match(/,/g) || []).length;
  return tabs > commas ? '\t' : ',';
}

/** Scans string columns for names containing protein-related keywords.
 * Returns the first matching column, or null. */
export function autoSuggestProteinIdColumn(df: DG.DataFrame): DG.Column | null {
  const keywords = ['protein', 'accession', 'uniprot'];
  for (const col of df.columns.toList()) {
    if (col.type !== DG.COLUMN_TYPE.STRING) continue;
    const lower = col.name.toLowerCase();
    for (const kw of keywords) {
      if (lower.includes(kw))
        return col;
    }
  }
  return null;
}

/** Scans string columns for names containing gene-related keywords.
 * Returns the first matching column, or null. */
export function autoSuggestGeneNameColumn(df: DG.DataFrame): DG.Column | null {
  const keywords = ['gene', 'symbol', 'gene_name', 'genename'];
  for (const col of df.columns.toList()) {
    if (col.type !== DG.COLUMN_TYPE.STRING) continue;
    const lower = col.name.toLowerCase();
    for (const kw of keywords) {
      if (lower.includes(kw))
        return col;
    }
  }
  return null;
}

/** Scans numeric column names for intensity-related keywords.
 * Returns all matching column names. */
export function autoSuggestIntensityColumns(df: DG.DataFrame): string[] {
  const keywords = ['intensity', 'lfq', 'ibaq', 'tmt', 'reporter', 'abundance'];
  const result: string[] = [];
  for (const col of df.columns.toList()) {
    if (col.type !== DG.COLUMN_TYPE.FLOAT && col.type !== DG.COLUMN_TYPE.INT &&
      col.type !== DG.COLUMN_TYPE.BIG_INT) continue;
    const lower = col.name.toLowerCase();
    for (const kw of keywords) {
      if (lower.includes(kw)) {
        result.push(col.name);
        break;
      }
    }
  }
  return result;
}

/**
 * Clears `df.filter` bits for rows whose value in any of `cols` satisfies
 * `matches`. Vendor parsers use this to drop contaminant / decoy / reverse
 * hits at import.
 *
 * Two deliberate shapes, both load-bearing on large reports (Davit,
 * 2026-09-02):
 *  - the predicate runs once per distinct value off the column's category
 *    dictionary, not once per row;
 *  - the row pass touches only the raw Int32 category buffer and commits via
 *    one bitwise `df.filter.and(...)`, instead of a `df.filter.set(i, ...)`
 *    native call per excluded row.
 *
 * Non-string columns are skipped: the callers all compared against string
 * literals, so those columns matched nothing before either.
 */
export function excludeRowsByValue(
  df: DG.DataFrame,
  cols: readonly DG.Column[],
  matches: (value: string) => boolean,
): void {
  const excluded = new Uint8Array(df.rowCount);
  let anyExcluded = false;

  for (const col of cols) {
    if (col.type !== DG.COLUMN_TYPE.STRING) continue;
    const cats = col.categories;
    const hitCat = new Uint8Array(cats.length);
    let anyCat = false;
    for (let c = 0; c < cats.length; c++)
      if (typeof cats[c] === 'string' && matches(cats[c])) { hitCat[c] = 1; anyCat = true; }

    if (!anyCat) continue;

    const raw = col.getRawData();
    for (let i = 0; i < df.rowCount; i++)
      if (hitCat[raw[i]]) { excluded[i] = 1; anyExcluded = true; }
  }

  if (!anyExcluded) return;
  // BitSet.init fills a JS buffer and ships it in a single native call; `and`
  // composes with any exclusion an earlier pass already applied.
  df.filter.and(DG.BitSet.create(df.rowCount, (i) => excluded[i] === 0), false);
}
