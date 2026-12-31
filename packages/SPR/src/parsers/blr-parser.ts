import * as DG from 'datagrok-api/dg';
import * as CFB from 'cfb';

import {COLUMN_NAMES, DF_TAG_NAMES, TAG_NAMES} from './constants';

/** A Biacore T200 Control result file (`.blr`) is an OLE2 compound file. */
const CFB_MAGIC = [0xd0, 0xcf, 0x11, 0xe0, 0xa1, 0xb1, 0x1a, 0xe1];

/** `FileTag`'s `ConcUnit` to molar. The file states the unit its `Sample_N_Conc#` values are in. */
const CONC_TO_MOLAR: Record<string, number> = {
  'M': 1, 'mM': 1e-3, '\u00b5M': 1e-6, 'uM': 1e-6, 'nM': 1e-9, 'pM': 1e-12,
};

/** One curve of one cycle: a flow cell's sensorgram, or a subtracted pair's. */
interface BlrCurve {
  /** `3`, or `4-3` for the reference-subtracted pair. */
  flowCell: string;
  analyte: string;
  /** Molar, `NaN` when the file states none. */
  concentration: number;
  t: Float64Array;
  y: Float64Array;
}

interface BlrCycle {
  cycleNum: number;
  curves: BlrCurve[];
  /** The cycle's sample injection and the regeneration after it, from its event log; seconds. */
  events: BlrEvents | null;
}

/** What a cycle's event log says about its valve switches, in seconds from the cycle's start. */
interface BlrEvents {
  start: number;
  end: number;
  /** The regeneration that ends the usable data, or null when the cycle has none. */
  regeneration: number | null;
}

/** Event-log codes: the instrument starts and ends an injection, whatever it injects. */
const EVENT_INJECTION_START = 33;
const EVENT_INJECTION_END = 34;

/** True for the OLE2 signature every `.blr` starts with. Content, never the extension. */
export function isBlrBytes(bytes: Uint8Array): boolean {
  return bytes.length > 512 && CFB_MAGIC.every((b, i) => bytes[i] === b);
}

/** The streams of the compound file by path, with the container name stripped. */
function readStreams(bytes: Uint8Array): Map<string, Uint8Array> {
  const cf = CFB.read(bytes, {type: 'buffer'});
  const streams = new Map<string, Uint8Array>();
  cf.FullPaths.forEach((path: string, i: number) => {
    const content = (cf.FileIndex[i] as any)?.content;
    if (content)
      streams.set(path.replace(/^[^/]*\//, ''), new Uint8Array(content));
  });
  return streams;
}

/** The control software writes Windows-1252 text; `key=value` a line. */
function keyValues(raw: Uint8Array | undefined): Record<string, string> {
  const out: Record<string, string> = {};
  if (!raw) return out;
  let text = '';
  for (let i = 0; i < raw.length; i++) text += String.fromCharCode(raw[i]);
  for (const line of text.split(/\r\n|\r|\n/)) {
    const eq = line.indexOf('=');
    if (eq > 0) out[line.slice(0, eq).trim()] = line.slice(eq + 1).trim();
  }
  return out;
}

/** `XYData`: two int32 flags, the count, then the times and the responses as float32. */
function readXyData(raw: Uint8Array): {t: Float64Array, y: Float64Array} {
  const v = new DataView(raw.buffer, raw.byteOffset, raw.byteLength);
  const n = v.getInt32(8, true);
  const t = new Float64Array(n);
  const y = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    // float32 times: round to 0.1 ms so every curve of a cycle shares one time axis
    t[i] = Math.round(v.getFloat32(12 + 4 * i, true) * 1e4) / 1e4;
    y[i] = v.getFloat32(12 + 4 * (n + i), true);
  }
  return {t, y};
}

/** `Segment N`: two int32 flags, x0, dx, the y offset and scale (float64), the count, float32 y. */
function readSegment(raw: Uint8Array): {t: Float64Array, y: Float64Array} {
  const v = new DataView(raw.buffer, raw.byteOffset, raw.byteLength);
  const x0 = v.getFloat64(8, true);
  const dx = v.getFloat64(16, true);
  const yOffset = v.getFloat64(24, true);
  const yScale = v.getFloat64(32, true);
  const n = v.getInt32(40, true);
  const t = new Float64Array(n);
  const y = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    t[i] = Math.round((x0 + dx * i) * 1e4) / 1e4;
    y[i] = yOffset + yScale * v.getFloat32(44 + 4 * i, true);
  }
  return {t, y};
}

/** Joins the parts of a curve stored as consecutive `Segment N` streams. */
function concat(parts: {t: Float64Array, y: Float64Array}[]): {t: Float64Array, y: Float64Array} {
  if (parts.length === 1) return parts[0];
  const n = parts.reduce((s, p) => s + p.t.length, 0);
  const t = new Float64Array(n);
  const y = new Float64Array(n);
  let at = 0;
  for (const p of parts) {
    t.set(p.t, at);
    y.set(p.y, at);
    at += p.t.length;
  }
  return {t, y};
}

/**
 * A cycle's `EventLog`: lines `F<ms>;<code>;<field><value>;...`, one per valve switch, with the
 * injection's label in field `i` ("Sample 1", "Regeneration 1"). This is the run's own record of
 * when the analyte flowed, exact to the instrument's own clock, so the kinetics never has to read
 * the injection off the curves. Null when the cycle logged no sample injection (an immobilization).
 */
export function readEvents(raw: Uint8Array | undefined): BlrEvents | null {
  if (!raw)
    return null;
  let text = '';
  for (let i = 0; i < raw.length; i++) text += String.fromCharCode(raw[i]);
  let start: number | null = null;
  let end: number | null = null;
  const regenerations: number[] = [];
  for (const line of text.split(/\r\n|\r|\n/)) {
    const m = /^F(\d+);(\d+);(.*)$/.exec(line.trim());
    if (!m)
      continue;
    const seconds = parseInt(m[1], 10) / 1000;
    const code = parseInt(m[2], 10);
    const label = m[3].split(';').find((f) => f.startsWith('i'))?.slice(1) ?? '';
    const sample = /^sample\b/i.test(label);
    if (code === EVENT_INJECTION_START && sample && start === null)
      start = seconds;
    else if (code === EVENT_INJECTION_END && sample)
      end = seconds;
    else if (code === EVENT_INJECTION_START && /^regenerat/i.test(label))
      regenerations.push(seconds);
  }
  if (start === null || end === null || !(end > start))
    return null;
  // one before the injection conditions the surface: only one after it ends the cycle's data
  const injected = end;
  return {start, end, regeneration: regenerations.find((s) => s > injected) ?? null};
}

/** The molar concentration of a curve's sample injection, `NaN` when the file states none. */
function concentrationOf(keywords: Record<string, string>, toMolar: number): number {
  const stated = keywords['Sample_1_Conc#'] ?? '';
  if (stated !== '') {
    const value = parseFloat(stated);
    return isNaN(value) ? NaN : value * toMolar;
  }
  // a startup or buffer cycle injects no analyte: a real zero, not a missing value
  const sample = (keywords['Sample_1_Sample'] ?? '').toLowerCase();
  const step = (keywords['AssayStep'] ?? '').toLowerCase();
  return step === 'startup' || sample === 'buffer' || sample === 'blank' ? 0 : NaN;
}

/** Every cycle of the run, in instrument order, with its curves. */
function readCycles(streams: Map<string, Uint8Array>, toMolar: number): BlrCycle[] {
  const cycleNums = new Set<number>();
  for (const path of streams.keys()) {
    const m = /^_Cycle (\d+)\//.exec(path);
    if (m) cycleNums.add(parseInt(m[1], 10));
  }

  const cycles: BlrCycle[] = [];
  for (const cycleNum of [...cycleNums].sort((a, b) => a - b)) {
    const prefix = `_Cycle ${cycleNum}/_Window 1/`;
    const curveNums = new Set<number>();
    for (const path of streams.keys()) {
      const m = new RegExp(`^${prefix}_Curve (\\d+)/`).exec(path);
      if (m) curveNums.add(parseInt(m[1], 10));
    }

    const curves: BlrCurve[] = [];
    for (const k of [...curveNums].sort((a, b) => a - b)) {
      const base = `${prefix}_Curve ${k}/`;
      // the keyword stream's name starts with a control character
      const keywords = keyValues(streams.get(`${base}\u0003Keywords`) ?? streams.get(`${base}Keywords`));
      const xy = streams.get(`${base}XYData`);
      let data: {t: Float64Array, y: Float64Array} | null = null;
      if (xy)
        data = readXyData(xy);
      else {
        const segments: {n: number, raw: Uint8Array}[] = [];
        for (const [path, raw] of streams) {
          const m = new RegExp(`^${base}Segment (\\d+)$`).exec(path);
          if (m) segments.push({n: parseInt(m[1], 10), raw});
        }
        if (segments.length)
          data = concat(segments.sort((a, b) => a.n - b.n).map((s) => readSegment(s.raw)));
      }
      if (!data || data.t.length === 0)
        continue;
      curves.push({
        flowCell: (keywords['Fc'] ?? String(k)).replace(/\s+/g, ''),
        analyte: keywords['Sample_1_Sample'] ?? '',
        concentration: concentrationOf(keywords, toMolar),
        t: data.t,
        y: data.y,
      });
    }
    if (curves.length)
      cycles.push({cycleNum, curves, events: readEvents(streams.get(`_Cycle ${cycleNum}/EventLog`))});
  }
  return cycles;
}

/**
 * The injection the cycles agree on, from their event logs: the median start, end and regeneration
 * over the cycles that logged one (they differ by a sample or two). Null when none did, or when the
 * cycles disagree by more than {@link EVENT_SPREAD_S} — a run whose cycles inject at different times
 * is no one window, and the kinetics then reads the injection off the curves as it always has.
 */
function eventWindow(cycles: BlrCycle[]): {start: number, end: number, dataEnd: number | null} | null {
  const logged = cycles.map((c) => c.events).filter((e): e is BlrEvents => e !== null);
  if (logged.length === 0)
    return null;
  const starts = logged.map((e) => e.start);
  const ends = logged.map((e) => e.end);
  if (spread(starts) > EVENT_SPREAD_S || spread(ends) > EVENT_SPREAD_S)
    return null;
  const regenerations = logged.map((e) => e.regeneration).filter((v): v is number => v !== null);
  return {
    start: median(starts),
    end: median(ends),
    dataEnd: regenerations.length === logged.length ? median(regenerations) : null,
  };
}

/** How far apart the cycles' injections may be and still count as one window, seconds. */
const EVENT_SPREAD_S = 5;

function spread(xs: number[]): number {
  return Math.max(...xs) - Math.min(...xs);
}

function median(xs: number[]): number {
  const sorted = [...xs].sort((a, b) => a - b);
  return sorted[Math.floor(sorted.length / 2)];
}

/** The curve a cycle's sensorgram is read from: the reference-subtracted pair where the run has
 *  one (`4-3`), otherwise the last flow cell. That is the curve the kinetic fit wants. */
function sensorgramCurve(curves: BlrCurve[]): BlrCurve {
  return curves.find((c) => c.flowCell.includes('-')) ?? curves[curves.length - 1];
}

/** What to tell the user about the concentrations of `longDf`, read from the `.blr` `fileName`, when they
 * are not molar; null when they are, or when the run has none (an immobilization). */
export function concentrationWarning(longDf: DG.DataFrame, fileName: string): string | null {
  const units = longDf.getTag(DF_TAG_NAMES.CONCENTRATION_UNITS) ?? '';
  const conc = longDf.col(COLUMN_NAMES.CONCENTRATION)!;
  let any = false;
  for (let r = 0; r < conc.length && !any; r++)
    any = !conc.isNone(r) && conc.get(r) > 0;
  if (units === 'M' || !any)
    return null;
  return units === '' ?
    `SPR: ${fileName} states no concentration unit. Concentrations are kept as written, and KD is reported ` +
      'in the same, unknown unit.' :
    `SPR: ${fileName} states its concentrations in "${units}", which is not a molar unit. ` +
      'They are kept as written, and KD is reported in that unit.';
}

/**
 * A Biacore T200 Control result file (`.blr`): every cycle's sensorgrams, with the analyte and
 * the concentration the instrument recorded, so the run needs no layout workbook.
 *
 * @returns longDf (Time, Response, Cycle, Concentration, Analyte) of the subtracted curve of each
 * cycle, wideDf (every curve of every cycle, named as an X100 export's columns), and cycleNumbers.
 * Concentrations are molar, unless the file states a unit that is not (`mg/ml`) or none at all: those
 * stay as written, and the long DF is tagged with the file's unit, or with none.
 */
export function parseBlrContent(bytes: Uint8Array): {
  longDf: DG.DataFrame; wideDf: DG.DataFrame; cycleNumbers: number[];
} {
  const streams = readStreams(bytes);
  const concUnit = keyValues(streams.get('FileTag'))['ConcUnit'] ?? '';
  const toMolar = CONC_TO_MOLAR[concUnit];

  const cycles = readCycles(streams, toMolar ?? 1);
  if (cycles.length === 0)
    throw new Error('SPR: no cycles with sensorgrams in this Biacore result file.');

  const allTime: number[] = [];
  const allResponse: number[] = [];
  const allCycle: number[] = [];
  const allConcentration: number[] = [];
  const allAnalyte: string[] = [];
  const wideColumns: DG.Column[] = [];

  // the cycles of a run differ in length by a few samples; a DataFrame's columns do not, so the
  // wide table is as long as its longest curve and the rest trail off in nulls
  const rows = Math.max(...cycles.flatMap((c) => c.curves.map((v) => v.t.length)));
  const padded = (name: string, values: Float64Array): DG.Column => {
    const out = new Float32Array(rows);
    out.set(values);
    const col = DG.Column.fromFloat32Array(name, out);
    // null, not NaN: a raw NaN bypasses the null bitmask and crashes a scatter plot of the column
    for (let r = values.length; r < rows; r++)
      col.set(r, null);
    return col;
  };

  for (const cycle of cycles) {
    for (const curve of cycle.curves) {
      const name = `Cycle=${cycle.cycleNum}_Fc=${curve.flowCell}`;
      wideColumns.push(padded(`${name}_X`, curve.t));
      const y = padded(`${name}_Y`, curve.y);
      // the same tags an X100 wide table carries after a layout merge, so the wide view reads alike
      y.setTag(TAG_NAMES.CONCENTRATION, String(curve.concentration));
      y.setTag(TAG_NAMES.ANALYTE, curve.analyte);
      wideColumns.push(y);
    }
    const curve = sensorgramCurve(cycle.curves);
    for (let i = 0; i < curve.t.length; i++) {
      allTime.push(curve.t[i]);
      allResponse.push(curve.y[i]);
      allCycle.push(cycle.cycleNum);
      allConcentration.push(curve.concentration);
      allAnalyte.push(curve.analyte);
    }
  }

  const timeCol = DG.Column.fromFloat32Array(COLUMN_NAMES.TIME, Float32Array.from(allTime));
  const responseCol = DG.Column.fromFloat32Array(COLUMN_NAMES.RESPONSE, Float32Array.from(allResponse));
  const concCol = DG.Column.fromFloat32Array(COLUMN_NAMES.CONCENTRATION, Float32Array.from(allConcentration));
  timeCol.setTag(DG.TAGS.UNITS, 's');
  responseCol.setTag(DG.TAGS.UNITS, 'RU');
  // `fromFloat32Array` carries the NaN bits but not the platform's null bitmask: a NaN
  // concentration must read as null, not as the raw float sentinel, or the scatter plot throws
  for (let r = 0; r < allConcentration.length; r++)
    if (isNaN(allConcentration[r])) concCol.set(r, null);

  const longDf = DG.DataFrame.fromColumns([
    timeCol,
    responseCol,
    DG.Column.fromInt32Array(COLUMN_NAMES.CYCLE, Int32Array.from(allCycle)),
    concCol,
    DG.Column.fromStrings(COLUMN_NAMES.ANALYTE, allAnalyte),
  ]);
  // the fit scales by this tag: molar as converted above, else the file's own unit, which it fits
  // as given and reports KD in
  const units = toMolar === undefined ? concUnit : 'M';
  if (units)
    longDf.tags[DF_TAG_NAMES.CONCENTRATION_UNITS] = units;
  const flowCells = new Set(cycles.map((c) => sensorgramCurve(c.curves).flowCell));
  if (flowCells.size === 1)
    longDf.setTag(TAG_NAMES.FLOW_CELL, [...flowCells][0]);
  // the run logged when the analyte flowed: the kinetics takes that over reading it off the curves
  const window = eventWindow(cycles);
  if (window)
    longDf.tags[DF_TAG_NAMES.INJECTION_WINDOW] = JSON.stringify(window);

  return {longDf, wideDf: DG.DataFrame.fromColumns(wideColumns), cycleNumbers: cycles.map((c) => c.cycleNum)};
}
