import * as DG from 'datagrok-api/dg';

import {toMicromolar} from './fit-input';
import {KineticsResult, ParamKind} from './kinetics-result';
import {analyteSensorgrams, cycleSensorgrams, sensorgramColumn} from './sensorgram-cells';
import {CYCLE_STATUS_TEXT, KINETIC_MODELS} from './types';

/** Tags on the kinetics tables. */
export const KINETICS_TAGS = {
  /** On both kinetics tables: the `spr.kineticsId` of the long DF they were fitted from. */
  SOURCE: 'spr.kineticsSource',
  /** On the long DF: an id the kinetics tables point back to. */
  ID: 'spr.kineticsId',
} as const;

/** How a long DF's concentration unit is shown in the kinetics tables: molar units as nM. */
interface DisplayUnits {
  /** Label of a concentration (KD). */
  conc: string;
  /** Multiplier from the long DF's unit to `conc`. */
  toConc: number;
  /** Label of an association rate, and the multiplier from 1/(long DF unit · s) to it. */
  ka: string;
  toKa: number;
}

function displayUnits(units: string): DisplayUnits {
  const um = toMicromolar(units);
  if (um !== null)
    return {conc: 'nM', toConc: um * 1e3, ka: '1/(M·s)', toKa: 1e6 / um};
  const conc = units || 'conc. units';
  return {conc, toConc: 1, ka: `1/(${conc}·s)`, toKa: 1};
}

function floats(name: string, values: (number | null)[], units?: string, format?: string): DG.Column {
  const col = DG.Column.float(name, values.length);
  col.init((i) => values[i] ?? null);
  if (units)
    col.setTag(DG.TAGS.UNITS, units);
  if (format)
    col.meta.format = format;
  return col;
}

/**
 * "SPR Kinetics": one row per analyte: its global fit (rates, KD with its 95 % interval, Rmax),
 * the QC verdict in `Status` and why in `Message`. Undetermined numbers (an unidentifiable rate)
 * are empty cells, not numbers.
 */
export function buildKineticsDf(r: KineticsResult, units: string, name: string): DG.DataFrame {
  const u = displayUnits(units);
  const a = r.analytes;
  const conc = (v: number | null) => v === null ? null : v * u.toConc;
  const cols = [
    DG.Column.fromStrings('Analyte', a.map((x) => x.analyte)),
    sensorgramColumn(analyteSensorgrams(r)),
    DG.Column.fromStrings('Model', a.map((x) => KINETIC_MODELS[x.model])),
    DG.Column.fromInt32Array('Cycles', Int32Array.from(a, (x) => x.cycles)),
    DG.Column.fromStrings('Status', a.map((x) => x.status)),
    floats('ka', a.map((x) => x.ka === null ? null : x.ka * u.toKa), u.ka, '0.00E+0'),
    floats('kd', a.map((x) => x.kd), '1/s', '0.00E+0'),
    floats(`KD (${u.conc})`, a.map((x) => conc(x.KD)), u.conc, '0.###'),
    // Datagrok column names ignore case: the KD columns carry their unit to stay apart from kd's
    floats(`KD (${u.conc}) 95% low`, a.map((x) => conc(x.KDLow)), u.conc, '0.###'),
    floats(`KD (${u.conc}) 95% high`, a.map((x) => conc(x.KDHigh)), u.conc, '0.###'),
    floats('kd 95% low', a.map((x) => x.kdLow), '1/s', '0.00E+0'),
    floats('kd 95% high', a.map((x) => x.kdHigh), '1/s', '0.00E+0'),
    floats('Rmax', a.map((x) => x.rmax), 'RU', '0.0'),
    floats('Rmax observed', a.map((x) => x.rmaxObserved), 'RU', '0.0'),
    floats('t½', a.map((x) => x.halfLife), 's', '0'),
    floats('Residual %', a.map((x) => x.residualPct), '%', '0.00'),
    floats(`KD (${u.conc}) error %`, a.map((x) => x.KDError), '%', '0.00'),
    floats('kd error %', a.map((x) => x.kdError), '%', '0.00'),
  ];
  const extras = new Map(a.flatMap((x) => x.extra.map((p) => [p.name, p.kind] as const)));
  for (const [param, kind] of extras) {
    const values = a.map((x) => x.extra.find((p) => p.name === param)?.value ?? null);
    cols.push(paramColumn(param, kind, values, u));
  }
  cols.push(DG.Column.fromStrings('Message', a.map((x) => x.message)));
  const df = DG.DataFrame.fromColumns(cols);
  df.name = name;
  return df;
}

/** A model parameter in its display unit; a concentration's unit is in the name, since Datagrok
 * column names ignore case (KD1 and kd1). */
function paramColumn(name: string, kind: ParamKind, values: (number | null)[], u: DisplayUnits): DG.Column {
  const scaled = (k: number) => values.map((v) => v === null ? null : v * k);
  switch (kind) {
  case 'concentration': return floats(`${name} (${u.conc})`, scaled(u.toConc), u.conc, '0.###');
  case 'association': return floats(name, scaled(u.toKa), u.ka, '0.00E+0');
  case 'rate': return floats(name, values, '1/s', '0.00E+0');
  case 'response': return floats(name, values, 'RU', '0.0');
  case 'fraction': return floats(name, values, undefined, '0.000');
  default: return floats(name, values, undefined, '0.00E+0');
  }
}

/** "SPR Kinetics Cycles": every cycle of the run, fitted or why not, with its own QC numbers. */
export function buildCyclesDf(r: KineticsResult, units: string, name: string): DG.DataFrame {
  const c = [...r.cycles].sort((x, y) => x.cycle - y.cycle);
  const u = displayUnits(units);
  const curves = cycleSensorgrams(r);
  const df = DG.DataFrame.fromColumns([
    DG.Column.fromInt32Array('Cycle', Int32Array.from(c, (x) => x.cycle)),
    sensorgramColumn(c.map((x) => curves.get(x.cycle) ?? '')),
    DG.Column.fromStrings('Analyte', c.map((x) => x.analyte)),
    floats(`Concentration (${u.conc})`,
      c.map((x) => Number.isFinite(x.concentration) ? x.concentration * u.toConc : null), u.conc, '0.###'),
    DG.Column.fromStrings('Status', c.map((x) => CYCLE_STATUS_TEXT[x.status])),
    DG.Column.fromStrings('Blank subtracted', c.map((x) => x.reference === null ? '' : `Cycle ${x.reference}`)),
    floats('Rmax', c.map((x) => x.rmax), 'RU', '0.0'),
    floats('Rmax observed', c.map((x) => Number.isFinite(x.rmaxObserved) ? x.rmaxObserved : null), 'RU', '0.0'),
    floats('Baseline', c.map((x) => Number.isFinite(x.baseline) ? x.baseline : null), 'RU', '0.0'),
    floats('Baseline drift', c.map((x) => Number.isFinite(x.baselineDriftPerMin) ? x.baselineDriftPerMin : null),
      'RU/min', '0.000'),
    floats('Residual RMS', c.map((x) => x.residualRms), 'RU', '0.000'),
  ]);
  df.name = name;
  // docked as a viewer, this table never gets the id the shell gives an opened one, and Curves caches a
  // cell's chart by table id and name: without an id a re-fit's cells show the previous fit
  df.id = DG.Utils.uuid4();
  return df;
}
