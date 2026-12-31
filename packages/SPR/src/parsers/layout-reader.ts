import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {LayoutMetadata} from './types';
import {COLUMN_NAMES, TAG_NAMES, DF_TAG_NAMES} from './constants';

/** ExcelJS `ValueType.Formula` numeric tag (the library defines this enum at runtime only). */
const EXCELJS_VALUE_TYPE_FORMULA = 6;

/** Result of attempting to find a sibling layout XLSX for an X100 CSV. */
export interface LayoutDiscoveryResult {
  /** The chosen layout file, or null if none matched. */
  layoutFile: DG.FileInfo | null;
  /** Sibling folder that was searched; null when the file has no server path. */
  folderPath: string | null;
  /** XLSX siblings found in the folder (regardless of name match). */
  xlsxSiblings: string[];
  /** Error from `grok.dapi.files.list`, if the call threw. */
  listError?: unknown;
}

/**
 * Discovers a layout XLSX file in the same folder as the given X100 CSV.
 *
 * Strategy:
 * 1. Resolve the folder from `file.fullPath` (returns no-folder result if missing).
 * 2. List the folder without a server-side searchPattern, then filter client-side by
 *    `extension === 'xlsx'`. The third arg to `grok.dapi.files.list` is inconsistently
 *    honored across packages — Boltz1, DiffStudio, and Bio all filter client-side, and
 *    so do we, to avoid silently-empty results.
 * 3. Prefer a layout whose name *starts with* the CSV's stem suffix + `_layout`
 *    (e.g. `MCK_layout.xlsx` for `FC2-1_MCK.csv`). Fall back to any XLSX containing
 *    "layout" anywhere in its name.
 *
 * Returns a structured result so the caller can log what folder was searched and
 * which siblings were found, instead of guessing at silent nulls.
 */
export async function discoverLayoutFile(file: DG.FileInfo): Promise<LayoutDiscoveryResult> {
  const fullPath = file.fullPath;
  if (!fullPath)
    return {layoutFile: null, folderPath: null, xlsxSiblings: []};

  const slashIdx = fullPath.lastIndexOf('/');
  if (slashIdx === -1)
    return {layoutFile: null, folderPath: null, xlsxSiblings: []};

  const folderPath = fullPath.substring(0, slashIdx);
  if (!folderPath)
    return {layoutFile: null, folderPath: null, xlsxSiblings: []};

  let siblings: DG.FileInfo[];
  try {
    siblings = await grok.dapi.files.list(folderPath, false);
  } catch (e) {
    return {layoutFile: null, folderPath, xlsxSiblings: [], listError: e};
  }

  const xlsxSiblings = siblings.filter((s) => s.extension.toLowerCase() === 'xlsx');
  if (xlsxSiblings.length === 0)
    return {layoutFile: null, folderPath, xlsxSiblings: []};

  const xlsxNames = xlsxSiblings.map((s) => s.fileName);

  // 1) Prefer "<stem-suffix>_layout.xlsx" -- e.g. FC2-1_MCK.csv -> MCK_layout.xlsx.
  // Names like just "MCK.csv" (no underscore) yield stemSuffix === csvStem, which is fine.
  const csvStem = file.fileName.replace(/\.[^.]+$/, '');
  const stemSuffix = csvStem.includes('_') ? csvStem.substring(csvStem.lastIndexOf('_') + 1) : csvStem;
  if (stemSuffix) {
    const stemPattern = `${stemSuffix.toLowerCase()}_layout`;
    const stemMatch = xlsxSiblings.find((s) => s.fileName.toLowerCase().startsWith(stemPattern));
    if (stemMatch)
      return {layoutFile: stemMatch, folderPath, xlsxSiblings: xlsxNames};
  }

  // 2) Any XLSX whose name contains "layout"
  const layoutMatch = xlsxSiblings.find((s) => s.fileName.toLowerCase().includes('layout'));
  if (layoutMatch)
    return {layoutFile: layoutMatch, folderPath, xlsxSiblings: xlsxNames};

  return {layoutFile: null, folderPath, xlsxSiblings: xlsxNames};
}

/**
 * Parses a layout XLSX file into an array of LayoutMetadata entries.
 * Supports two formats:
 *   - MCK: No header row, columns A=analyte, D=concentration, one row per cycle
 *   - SCK: Row 1 = "SCK" label, header row with "Conc" columns, data rows below
 *
 * Handles Excel formula cells by reading the cached result value. All
 * concentrations are returned in MOLAR (see `toMolar` / `LayoutMetadata`).
 */
export async function readLayoutXlsx(xlsxBytes: Uint8Array): Promise<LayoutMetadata[]> {
  // Lazy-load ExcelJS from Datagrok runtime
  await DG.Utils.loadJsCss(['/js/common/exceljs.min.js']);
  const ExcelJSLib = (window as any).ExcelJS;
  if (!ExcelJSLib)
    throw new Error('ExcelJS failed to load from /js/common/exceljs.min.js');

  const workbook = new ExcelJSLib.Workbook();
  await workbook.xlsx.load(xlsxBytes.buffer);

  const worksheet = workbook.worksheets[0];
  if (!worksheet)
    throw new Error('Layout XLSX has no worksheets');

  // Detect format: if cell A1 is "SCK", it's SCK format
  const a1Value = getCellValue(worksheet.getCell(1, 1));
  if (typeof a1Value === 'string' && a1Value.trim().toUpperCase() === 'SCK')
    return parseSckLayout(worksheet);
  else
    return parseMckLayout(worksheet);
}

/**
 * Merges layout metadata into parsed X100 DataFrames.
 *
 * Maps layout rows to cycle numbers: a layout with a row per cycle maps from the first cycle (an SCK
 * run); otherwise layout row 0 maps to cycleNumbers[1], skipping the startup cycle an MCK run does
 * not list.
 *
 * For long-format: populates Concentration and Analyte columns based on Cycle value.
 * For wide-format: sets 'concentration' and 'analyte' tags on Y (response) columns.
 */
export function mergeLayoutMetadata(
  longDf: DG.DataFrame,
  wideDf: DG.DataFrame,
  metadata: LayoutMetadata[],
  cycleNumbers: number[],
  layoutFileName: string = '',
): void {
  // Record provenance on the long DF so the ribbon and "Attach layout..." action can read it back.
  longDf.tags[DF_TAG_NAMES.LAYOUT_FILE_NAME] = layoutFileName;
  // readLayoutXlsx converts every concentration to molar at the parse boundary
  longDf.tags[DF_TAG_NAMES.CONCENTRATION_UNITS] = 'M';

  const cycleToMeta = new Map<number, LayoutMetadata>();
  const nonBaselineCycles = metadata.length === cycleNumbers.length ? cycleNumbers : cycleNumbers.slice(1);

  if (metadata.length !== nonBaselineCycles.length) {
    console.warn(
      `SPR: Layout has ${metadata.length} entries but data has ${nonBaselineCycles.length} ` +
      `non-baseline cycles. Mapping available entries.`,
    );
  }

  const mapCount = Math.min(metadata.length, nonBaselineCycles.length);
  for (let i = 0; i < mapCount; i++)
    cycleToMeta.set(nonBaselineCycles[i], metadata[i]);
  const steps = [...cycleToMeta].filter(([, m]) => m.steps).map(([c, m]) => [c, m.steps]);
  longDf.tags[DF_TAG_NAMES.INJECTION_STEPS] = JSON.stringify(Object.fromEntries(steps));

  // Update long-format DataFrame.
  //
  // Use `col.init(fn)` instead of per-row `col.set(...)` so the platform fires one change
  // event per column rather than one per row. With 37k+ rows and a live scatter plot
  // listening for value changes (which happens whenever the user attaches a layout *after*
  // the view has already been opened on an empty Concentration column), the per-row path
  // chains into a re-render storm that freezes the tab and eventually OOMs the renderer.
  const cycleCol = longDf.col(COLUMN_NAMES.CYCLE);
  const concCol = longDf.col(COLUMN_NAMES.CONCENTRATION);
  const analyteCol = longDf.col(COLUMN_NAMES.ANALYTE);

  if (cycleCol && concCol && analyteCol) {
    const cycleRaw = cycleCol.getRawData();
    // NaN in `meta.concentration` (unparseable layout cell) and unmapped cycles
    // (baseline / Buffer blanks) must route through null. `col.init` returning
    // `null` on a Float32 column writes the platform FLOAT_NULL sentinel
    // (2.6789344063684636e-34) into the raw buffer WITHOUT syncing the null
    // bitmask, so `concCol.get(row)` then returns that raw 2.68e-34 instead of
    // null. Any consumer guarding `c > 0` reads the sentinel as a valid
    // concentration and fits a blank. Init the values, then explicitly
    // `set(i, null)` every null row so the bitmask matches the buffer and
    // `.get()` returns null.
    concCol.init((r: number) => {
      const meta = cycleToMeta.get(cycleRaw[r]);
      if (!meta) return null;
      return isNaN(meta.concentration) ? null : meta.concentration;
    });
    for (let r = 0; r < cycleRaw.length; r++) {
      const meta = cycleToMeta.get(cycleRaw[r]);
      if (!meta || isNaN(meta.concentration))
        concCol.set(r, null);
    }
    analyteCol.init((r: number) => {
      const meta = cycleToMeta.get(cycleRaw[r]);
      return meta ? meta.analyte : null;
    });
  }

  // Update wide-format DataFrame: set tags on Y (response) columns.
  // X100 wide-format columns are named "Cycle=N_Fc=M-M_Y"; no T200 columns will match.
  const cycleYColRe = /^Cycle=(\d+)_Fc=[\d-]+_Y$/;
  for (const col of wideDf.columns) {
    const match = col.name.match(cycleYColRe);
    if (match) {
      const cycleNum = parseInt(match[1], 10);
      const meta = cycleToMeta.get(cycleNum);
      if (meta) {
        col.setTag(TAG_NAMES.CONCENTRATION, String(meta.concentration));
        col.setTag(TAG_NAMES.ANALYTE, meta.analyte);
      }
    }
  }
}

// --- Internal helpers ---

/** Resolves a cell value, handling formula cells which store result in .result. */
function getCellValue(cell: any): any {
  if (!cell || cell.value === null || cell.value === undefined)
    return null;

  // ExcelJS formula cell: value is {formula: string, result: ...}
  if (cell.type === EXCELJS_VALUE_TYPE_FORMULA || (typeof cell.value === 'object' && 'formula' in cell.value))
    return cell.value.result;

  return cell.value;
}

/** Extracts a numeric value from a cell, handling formulas and string numbers. */
function getCellNumber(cell: any): number {
  const val = getCellValue(cell);
  if (val === null || val === undefined)
    return NaN;
  if (typeof val === 'number')
    return val;
  if (typeof val === 'string')
    return parseFloat(val);
  return NaN;
}

/**
 * Molar (M) scale factor per concentration unit token. The long-DF
 * `Concentration` column and the wide-DF tags are MOLAR; Biacore X100 layout
 * XLSX files are not (MCK = bare nM, SCK = unit stated in the header), so every
 * layout value is converted here at the parse boundary.
 */
const MOLAR_SCALE: Record<string, number> = {
  'm': 1,
  'mm': 1e-3,
  'um': 1e-6,
  'µm': 1e-6, // µM (micro sign U+00B5)
  'μm': 1e-6, // μM (Greek small letter mu U+03BC)
  'nm': 1e-9,
  'pm': 1e-12,
};

/**
 * MCK layout column D has no unit cell. For the small-molecule Biacore X100
 * workflow these bare numbers are **nanomolar** (e.g. the textbook
 * `128 / 25.6 / 5.12 / 1.024 / 0.1024` 5× nM titration series for trans-Zeatin).
 */
const MCK_DEFAULT_SCALE = MOLAR_SCALE.nm;

/**
 * Converts a layout concentration to MOLAR.
 *
 * `0` (buffer blank) and `NaN` (unparseable cell) pass through UNSCALED — the
 * `concCol.init` null-routing in `mergeLayoutMetadata` depends on NaN staying
 * NaN, and a buffer blank must remain exactly 0 so the degenerate-input gate
 * still fires on it.
 */
function toMolar(value: number, scale: number): number {
  if (!Number.isFinite(value) || value === 0)
    return value;
  return value * scale;
}

/**
 * Extracts the molar scale factor from an SCK `Conc (n) (unit)` header cell.
 * Matches the parenthesised unit token (`µM`/`μM`, `nM`, `mM`, `pM`, `M`);
 * falls back to µM — the historical SCK export unit — when no parseable token
 * is present, so legacy unit-less SCK layouts still land in molar.
 */
function sckHeaderScale(headerText: string): number {
  const m = headerText.match(/\(\s*([a-zµμ]?m)\s*\)\s*$/i);
  if (m) {
    const tok = m[1].toLowerCase();
    if (tok in MOLAR_SCALE)
      return MOLAR_SCALE[tok];
  }
  return MOLAR_SCALE.um;
}

/**
 * MCK layout: No header, columns A=analyte, D=concentration (bare nM — see
 * `MCK_DEFAULT_SCALE`). Each row = one cycle in order. Concentration is
 * returned in MOLAR.
 */
function parseMckLayout(worksheet: any): LayoutMetadata[] {
  const result: LayoutMetadata[] = [];

  worksheet.eachRow((row: any, _rowNumber: number) => {
    const analyte = getCellValue(row.getCell(1));
    if (analyte === null || analyte === undefined || String(analyte).trim() === '')
      return;

    result.push({
      concentration: toMolar(getCellNumber(row.getCell(4)), MCK_DEFAULT_SCALE),
      analyte: String(analyte).trim(),
    });
  });

  return result;
}

/**
 * SCK layout: Row 1 = "SCK" label, row 3+ = header with "Conc" columns.
 * Data rows have analyte in column A and concentration values under the "Conc"
 * columns. Each data row produces multiple LayoutMetadata entries (one per
 * concentration column). The concentration UNIT is stated in each header cell
 * (`Conc (n) (µM)`); it is parsed per-column and applied so concentrations are
 * returned in MOLAR.
 *
 * The header is identified solely by `Conc` cells. Substring labels like
 * "Capture 1" appear on sub-step rows above the real header and used to
 * false-positive into `headerRowNum`, which left the column lookup empty and
 * silently fell back to columns C–G across every row -- feeding "Conc (n) (µM)"
 * strings (parsed as NaN) and the buffer-row zeros into the merge while the
 * real injection concentrations dropped past the cycle count.
 */
function parseSckLayout(worksheet: any): LayoutMetadata[] {
  const result: LayoutMetadata[] = [];

  let headerRowNum = -1;
  worksheet.eachRow((row: any, rowNumber: number) => {
    if (headerRowNum !== -1) return;
    for (let c = 1; c <= row.cellCount; c++) {
      const val = getCellValue(row.getCell(c));
      if (typeof val === 'string' && val.toLowerCase().includes('conc')) {
        headerRowNum = rowNumber;
        break;
      }
    }
  });

  if (headerRowNum === -1) {
    console.warn('SPR: SCK layout header row not found');
    return result;
  }

  const headerRow = worksheet.getRow(headerRowNum);
  const concCols: number[] = [];
  // Per-column molar scale, parsed from each "Conc (n) (unit)" header cell.
  const colScale = new Map<number, number>();
  for (let c = 1; c <= headerRow.cellCount; c++) {
    const val = getCellValue(headerRow.getCell(c));
    if (typeof val === 'string' && val.toLowerCase().includes('conc')) {
      concCols.push(c);
      colScale.set(c, sckHeaderScale(val));
    }
  }

  if (concCols.length === 0) {
    console.warn('SPR: SCK layout header row has no "Conc" cells');
    return result;
  }

  worksheet.eachRow((row: any, rowNumber: number) => {
    if (rowNumber <= headerRowNum) return;

    const analyte = getCellValue(row.getCell(1));
    if (analyte === null || analyte === undefined || String(analyte).trim() === '')
      return;

    const steps = concCols.map((c) => toMolar(getCellNumber(row.getCell(c)), colScale.get(c) ?? MOLAR_SCALE.um));
    result.push({concentration: Math.max(...steps), analyte: String(analyte).trim(), steps});
  });

  return result;
}
