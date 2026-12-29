import * as DG from 'datagrok-api/dg';

import {parseSensorgramContent} from './sensorgram-parser';
import {DF_TAG_NAMES, TAG_NAMES} from './constants';
import {getFirstLine} from './utils';

/** Per-column metadata for T200: analyte and concentration parsed directly from the header. */
interface T200ColumnMeta {
  analyte: string;
  concentration: number;
}

/** Detection regex: first column must start with "Cycle: {number}" (ASCII-only, encoding-tolerant). */
const T200_DETECTION_RE = /^Cycle:\s+\d+/;

/**
 * Parsing regex: extract cycle number, analyte, concentration, and axis from column header.
 * Matches: "Cycle: 15  AE.A244  1.562_X" or "Cycle: 19  AE.A244  25 \xB5g_X"
 * The .*_ portion skips any unit suffix (which may contain non-ASCII bytes).
 */
const T200_HEADER_RE = /^Cycle:\s+(\d+)\s+(\S+)\s+([\d.Ee+-]+).*_([XY])$/;

/**
 * Checks whether the given file content is a Biacore T200 TXT export.
 * Inspects only the first line for the characteristic "Cycle: N" tab-delimited header pattern.
 * Rejects X100 CSV headers (which use "Cycle=N_Fc=N-N" pattern).
 */
export function isT200Content(content: string): boolean {
  const firstLine = getFirstLine(content);
  // Reject X100 pattern (belt and suspenders)
  if (firstLine.startsWith('Cycle='))
    return false;
  return T200_DETECTION_RE.test(firstLine);
}

/**
 * Parses Biacore T200 TXT content into long-format and wide-format DataFrames.
 *
 * Key difference from X100: T200 headers embed analyte name and concentration directly,
 * so the long-format DataFrame is fully populated without needing a layout XLSX, and the
 * same metadata is mirrored as tags on each Y column of the wide DataFrame.
 *
 * - Tab-delimited columns with CRLF line endings
 * - ISO-8859-1 encoded; parser uses ASCII-only regex for robustness
 * - Skips trailing NaN/empty rows per cycle (variable-length data)
 *
 * @returns longDf (Time, Response, Cycle, Concentration, Analyte) and wideDf (original columns)
 */
export function parseT200Content(content: string): {longDf: DG.DataFrame; wideDf: DG.DataFrame} {
  const {longDf, wideDf, wideColumns, columnInfos} = parseSensorgramContent<T200ColumnMeta>(content, {
    delimiter: '\t',
    formatName: 'T200 TXT',
    parseHeader: (header, colIndex) => {
      const match = header.match(T200_HEADER_RE);
      if (!match) return null;
      return {
        cycleNum: parseInt(match[1], 10),
        axis: match[4] as 'X' | 'Y',
        colIndex,
        meta: {analyte: match[2], concentration: parseFloat(match[3])},
      };
    },
    metaExtractor: (pair) => ({
      concentration: pair.meta.concentration,
      analyte: pair.meta.analyte,
    }),
  });

  // Mirror per-cycle metadata as tags on each Y (response) column of the wide DF
  for (const info of columnInfos) {
    if (info.axis === 'Y') {
      const col = wideColumns[info.colIndex];
      col.setTag(TAG_NAMES.CONCENTRATION, String(info.meta.concentration));
      col.setTag(TAG_NAMES.ANALYTE, info.meta.analyte);
    }
  }

  const units = t200ConcentrationUnits(columnInfos.map((c) => wideColumns[c.colIndex].name));
  if (units)
    longDf.tags[DF_TAG_NAMES.CONCENTRATION_UNITS] = units;
  return {longDf, wideDf};
}

/**
 * The concentration unit the T200 headers carry after the number ("Cycle: 19  AE.A244  25 µg_X").
 * The export cuts each header to a fixed width, so the unit survives only on some cycles and only
 * its start: a mass unit (µg, ng, mg) is a mass concentration per mL, the unit Biacore reports
 * protein analytes in; a molar prefix (nM, µM) stays as written. Returns '' when no header has one.
 */
export function t200ConcentrationUnits(headers: string[]): string {
  const tokens = headers
    .map((h) => h.match(/^Cycle:\s+\d+\s+\S+\s+[\d.Ee+-]+\s*(.*)_[XY]$/)?.[1] ?? '')
    // the export is ISO-8859-1: the micro sign arrives as \xB5, as "Âµ" read as UTF-8, or replaced
    .map((u) => u.replace(/Â?\u00B5|\uFFFD/g, 'µ').trim())
    .filter((u) => u.length > 0)
    .sort((a, b) => b.length - a.length);
  const u = tokens[0] ?? '';
  const mass = u.match(/^([µunm])g/);
  if (mass)
    return `${mass[1] === 'u' ? 'µ' : mass[1]}g/mL`;
  const molar = u.match(/^([pnµum]?)M/);
  if (molar)
    return `${molar[1] === 'u' ? 'µ' : molar[1]}M`;
  // "100 µ_X": only the prefix survived; read it as the mass unit the longer headers spell out
  return u.startsWith('µ') ? 'µg/mL' : '';
}
