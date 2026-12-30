import * as DG from 'datagrok-api/dg';

import {COLUMN_NAMES, DF_TAG_NAMES} from '../parsers/constants';
import {CycleSeries} from './types';

/** The cycles of a sensorgram long DF, each sorted by time, in the order the instrument emitted them. */
export function cyclesFromLongDf(df: DG.DataFrame): CycleSeries[] {
  const time = df.col(COLUMN_NAMES.TIME)!;
  const resp = df.col(COLUMN_NAMES.RESPONSE)!;
  const cycle = df.col(COLUMN_NAMES.CYCLE)!;
  const conc = df.col(COLUMN_NAMES.CONCENTRATION);
  const analyte = df.col(COLUMN_NAMES.ANALYTE);
  const t = time.getRawData();
  const y = resp.getRawData();
  const c = cycle.getRawData();

  const rows = new Map<number, number[]>();
  for (let i = 0; i < df.rowCount; i++) {
    let list = rows.get(c[i]);
    if (!list)
      rows.set(c[i], list = []);
    list.push(i);
  }
  const steps: Record<string, number[]> = JSON.parse(df.getTag(DF_TAG_NAMES.INJECTION_STEPS) || '{}');
  const out: CycleSeries[] = [];
  for (const [num, idx] of rows) {
    idx.sort((a, b) => t[a] - t[b]);
    const first = idx.find((i) => conc && !conc.isNone(i));
    const named = idx.find((i) => analyte && !analyte.isNone(i) && analyte.get(i) !== '');
    out.push({
      cycle: num,
      analyte: named === undefined ? '' : analyte!.get(named),
      concentration: first === undefined ? NaN : conc!.get(first),
      ...(steps[num] ? {steps: steps[num]} : {}),
      t: Float64Array.from(idx, (i) => t[i]),
      y: Float64Array.from(idx, (i) => y[i]),
    });
  }
  return out;
}

export function concentrationUnits(df: DG.DataFrame): string {
  return df.getTag(DF_TAG_NAMES.CONCENTRATION_UNITS) ?? '';
}
