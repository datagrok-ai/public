import * as DG from 'datagrok-api/dg';

import {parseSensorgramContent} from './sensorgram-parser';
import {TAG_NAMES} from './constants';
import {getFirstLine} from './utils';

/** Per-column metadata for X100: the flow cell identifier embedded in each header. */
interface X100ColumnMeta {
  flowCell: string;
}

/** Detection regex: first line must start with Cycle=N_Fc=N-N_X, */
const X100_DETECTION_RE = /^Cycle=\d+_Fc=\d+-\d+_X,/;

/** Parsing regex: extract cycle number, flow cell, and axis from column header. */
const X100_HEADER_RE = /^Cycle=(\d+)_Fc=([\d-]+)_([XY])$/;

/**
 * Checks whether the given file content is a Biacore X100 CSV export.
 * Inspects only the first line for the characteristic header pattern.
 */
export function isX100Content(content: string): boolean {
  return X100_DETECTION_RE.test(getFirstLine(content));
}

/**
 * Parses Biacore X100 CSV content into long-format and wide-format DataFrames.
 *
 * - Handles CR-only line terminators (classic Mac encoding from Biacore X100)
 * - Preserves non-contiguous cycle numbers (never renumbers)
 * - Skips trailing NaN/empty rows per cycle (variable-length data)
 *
 * X100 headers carry only the flow cell -- concentration/analyte come from a sibling layout XLSX,
 * so the long DF's Concentration / Analyte columns are left empty here and filled in later by
 * `mergeLayoutMetadata`. The flow cell (constant per file) is attached as a tag on the long DF.
 *
 * @returns longDf (Time, Response, Cycle, Concentration, Analyte), wideDf (original columns), and cycleNumbers (sorted)
 */
export function parseX100Content(
  content: string,
): {longDf: DG.DataFrame; wideDf: DG.DataFrame; cycleNumbers: number[]} {
  const {longDf, wideDf, columnInfos, sortedCycleNums} = parseSensorgramContent<X100ColumnMeta>(content, {
    delimiter: ',',
    formatName: 'X100 CSV',
    parseHeader: (header, colIndex) => {
      const match = header.match(X100_HEADER_RE);
      if (!match) return null;
      return {
        cycleNum: parseInt(match[1], 10),
        axis: match[3] as 'X' | 'Y',
        colIndex,
        meta: {flowCell: match[2]},
      };
    },
  });

  // Flow cell is constant per file -- take it from the first parsed column.
  // Safe: parseSensorgramContent throws if columnInfos is empty.
  longDf.setTag(TAG_NAMES.FLOW_CELL, columnInfos[0].meta.flowCell);

  return {longDf, wideDf, cycleNumbers: sortedCycleNums};
}
