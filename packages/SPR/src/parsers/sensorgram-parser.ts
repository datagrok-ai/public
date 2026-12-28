import * as DG from 'datagrok-api/dg';

import {COLUMN_NAMES} from './constants';

/**
 * One header column's position and any format-specific per-column metadata.
 * Returned from a format's `parseHeader` callback for each header cell that should be kept.
 */
export interface ParsedColumnInfo<TMeta> {
  cycleNum: number;
  axis: 'X' | 'Y';
  colIndex: number;
  meta: TMeta;
}

/** A cycle's X/Y column index pair plus that cycle's format-specific metadata. */
export interface CyclePair<TMeta> {
  xIdx: number;
  yIdx: number;
  meta: TMeta;
}

/** Per-row metadata that ends up in the long DataFrame's Concentration / Analyte columns. */
export interface LongRowMeta {
  concentration: number;
  analyte: string;
}

export interface SensorgramParseOptions<TMeta> {
  /** Column delimiter for both the header row and data rows (e.g. ',' for CSV, '\t' for TSV). */
  delimiter: string;
  /** Human-readable format name; used in error messages only. */
  formatName: string;
  /**
   * Parse one trimmed header cell. Return `null` for cells that should be ignored (e.g. unmatched
   * trailing columns); return a `ParsedColumnInfo` for cells that contribute a sensorgram X or Y axis.
   */
  parseHeader: (trimmedHeader: string, colIndex: number) => ParsedColumnInfo<TMeta> | null;
  /**
   * Optional. If the format embeds analyte / concentration in headers, return them here for each
   * cycle pair. If omitted, the long DataFrame's Concentration column is left as zeros and the
   * Analyte column is left as empty strings -- to be populated later by a layout-merge step.
   */
  metaExtractor?: (pair: CyclePair<TMeta>) => LongRowMeta;
}

export interface SensorgramParseResult<TMeta> {
  longDf: DG.DataFrame;
  wideDf: DG.DataFrame;
  wideColumns: DG.Column[];
  columnInfos: ParsedColumnInfo<TMeta>[];
  sortedCycleNums: number[];
}

/**
 * Shared backbone for Biacore sensorgram parsers (X100 CSV, T200 TXT).
 *
 * Steps:
 * 1. Normalize line endings (CR-only / CRLF / LF) and drop empty lines.
 * 2. Split the header row, run each cell through `parseHeader` to collect `ParsedColumnInfo`s.
 * 3. Tokenize data rows into a `number[][]` (missing cells -> NaN).
 * 4. Group column infos into per-cycle X/Y pairs; cycle numbers are preserved verbatim and sorted ascending.
 * 5. Build the wide DataFrame (one Float32 column per original header).
 * 6. Build the long DataFrame by walking each cycle's pair and emitting one row per valid time-point.
 *
 * Format-specific concerns (delimiter, header regex, per-cycle metadata, post-build column/df tags)
 * stay in the caller -- this helper only handles the structural backbone.
 */
export function parseSensorgramContent<TMeta>(
  content: string,
  options: SensorgramParseOptions<TMeta>,
): SensorgramParseResult<TMeta> {
  // Normalize line endings: CR-only -> LF, CRLF -> LF
  const lines = content.replace(/\r\n?/g, '\n').split('\n').filter((l) => l.length > 0);

  if (lines.length < 2)
    throw new Error(`${options.formatName} file must have at least a header row and one data row`);

  // Parse header row
  const headers = lines[0].split(options.delimiter);
  const columnInfos: ParsedColumnInfo<TMeta>[] = [];
  for (let i = 0; i < headers.length; i++) {
    const info = options.parseHeader(headers[i].trim(), i);
    if (info !== null)
      columnInfos.push(info);
  }

  if (columnInfos.length === 0)
    throw new Error(`No valid ${options.formatName} column headers found`);

  // Parse all data rows into a 2D number array
  const dataRows: number[][] = [];
  for (let r = 1; r < lines.length; r++) {
    const cells = lines[r].split(options.delimiter);
    const row: number[] = new Array(headers.length);
    for (let c = 0; c < headers.length; c++)
      row[c] = c < cells.length ? parseFloat(cells[c]) : NaN;
    dataRows.push(row);
  }

  // Group columns into X/Y pairs by cycle number; first column seen for a cycle seeds its metadata
  const cycleMap = new Map<number, CyclePair<TMeta>>();
  for (const info of columnInfos) {
    if (!cycleMap.has(info.cycleNum))
      cycleMap.set(info.cycleNum, {xIdx: -1, yIdx: -1, meta: info.meta});
    const entry = cycleMap.get(info.cycleNum)!;
    if (info.axis === 'X')
      entry.xIdx = info.colIndex;
    else
      entry.yIdx = info.colIndex;
  }
  const sortedCycleNums = Array.from(cycleMap.keys()).sort((a, b) => a - b);

  // Build wide-format DataFrame with original column names
  const wideColumns: DG.Column[] = [];
  for (let c = 0; c < headers.length; c++) {
    const values = new Float32Array(dataRows.length);
    for (let r = 0; r < dataRows.length; r++)
      values[r] = dataRows[r][c];
    wideColumns.push(DG.Column.fromFloat32Array(headers[c].trim(), values));
  }
  const wideDf = DG.DataFrame.fromColumns(wideColumns);
  wideDf.name = 'SPR Wide Format';

  // Build long-format DataFrame: walk cycle pairs, skip rows with NaN time/response (trailing empties)
  const allTime: number[] = [];
  const allResponse: number[] = [];
  const allCycle: number[] = [];
  const allConcentration: number[] = [];
  const allAnalyte: string[] = [];

  for (const cycleNum of sortedCycleNums) {
    const pair = cycleMap.get(cycleNum)!;
    if (pair.xIdx === -1 || pair.yIdx === -1) {
      console.warn(`SPR: ${options.formatName} cycle ${cycleNum} is missing an X or Y column; skipping.`);
      continue;
    }

    // Default to NaN when the format doesn't embed metadata -- a later merge step fills it in.
    // Using NaN (not 0) keeps "no metadata" distinguishable from a real control well at 0 M.
    const rowMeta = options.metaExtractor ? options.metaExtractor(pair) : {concentration: NaN, analyte: ''};

    for (let r = 0; r < dataRows.length; r++) {
      const t = dataRows[r][pair.xIdx];
      const resp = dataRows[r][pair.yIdx];
      if (isNaN(t) || isNaN(resp))
        continue;
      allTime.push(t);
      allResponse.push(resp);
      allCycle.push(cycleNum);
      allConcentration.push(rowMeta.concentration);
      allAnalyte.push(rowMeta.analyte);
    }
  }

  const timeCol = DG.Column.fromFloat32Array(COLUMN_NAMES.TIME, new Float32Array(allTime));
  const responseCol = DG.Column.fromFloat32Array(COLUMN_NAMES.RESPONSE, new Float32Array(allResponse));
  const cycleCol = DG.Column.fromInt32Array(COLUMN_NAMES.CYCLE, new Int32Array(allCycle));
  const concCol = DG.Column.fromFloat32Array(COLUMN_NAMES.CONCENTRATION, new Float32Array(allConcentration));
  const analyteCol = DG.Column.fromStrings(COLUMN_NAMES.ANALYTE, allAnalyte);

  // `fromFloat32Array` propagates NaN bits but doesn't sync the platform's null bitmask
  // -- the scatter plot (even when not coloring by this column) crashes with `NaN.toInt()`
  // on any numeric column that has NaN cells without a matching null bit. Re-set explicitly
  // so the bitmask matches the buffer and "no layout metadata" stays distinguishable from 0.
  for (let i = 0; i < allConcentration.length; i++) {
    if (isNaN(allConcentration[i]))
      concCol.set(i, null);
  }

  timeCol.setTag(DG.TAGS.UNITS, 's');
  responseCol.setTag(DG.TAGS.UNITS, 'RU');

  const longDf = DG.DataFrame.fromColumns([timeCol, responseCol, cycleCol, concCol, analyteCol]);
  longDf.name = 'SPR Sensorgram';

  return {longDf, wideDf, wideColumns, columnInfos, sortedCycleNums};
}
