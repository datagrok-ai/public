import * as DG from 'datagrok-api/dg';

/** A numeric column's values as a float buffer with `DG.FLOAT_NULL` as the ONE
 * null sentinel, whatever the column's own type. FLOAT columns return their
 * backing buffer (no copy); INT columns are converted once, mapping
 * `DG.INT_NULL` to `DG.FLOAT_NULL`, so callers never read the INT sentinel
 * (−2147483648) as a real value. Non-numeric columns throw. */
export function floatRaw(col: DG.Column): Float32Array | Float64Array {
  if (col.type === DG.COLUMN_TYPE.FLOAT)
    return col.getRawData() as Float32Array | Float64Array;
  if (col.type === DG.COLUMN_TYPE.INT) {
    const src = col.getRawData() as Int32Array;
    const out = new Float64Array(src.length);
    for (let i = 0; i < src.length; i++)
      out[i] = src[i] === DG.INT_NULL ? DG.FLOAT_NULL : src[i];
    return out;
  }
  throw new Error(`floatRaw: column "${col.name}" is ${col.type}, not numeric`);
}

/** `floatRaw` for a list of columns, in order. */
export function floatRaws(cols: DG.Column[]): (Float32Array | Float64Array)[] {
  return cols.map(floatRaw);
}

/** Replaces a FLOAT column's values with `values` (`DG.FLOAT_NULL` for missing) and fires one
 * change event. Hands the buffer to the column without copying, so the caller must not write
 * to `values` afterwards. Several times faster than `col.init` on 500K rows, which calls back
 * into JS per value. Both calls are needed: `setRawData(buf, false)` leaves a previously read
 * `col.min`/`col.max` cached (the volcano sized its Y axis from that stale max and, with
 * "filter by zoom" on, hid every significant protein), and `setRawData(buf, true)` drops the
 * cache but does not fire `onValuesChanged`. */
export function setFloatValues(col: DG.Column, values: Float32Array | Float64Array): void {
  const raw = col.getRawData();
  const buf = raw.constructor === values.constructor ? values :
    raw instanceof Float64Array ? Float64Array.from(values) : Float32Array.from(values);
  col.setRawData(buf, true);
  col.fireValuesChanged();
}

/** A column's distinct values as strings, and each row's index into them; '' for
 * null. STRING columns hand over their dictionary and raw index buffer; numeric
 * columns are stringified once per distinct value. Lets a caller run an
 * expensive per-value test once per distinct value instead of once per row. */
export function categoryReader(col: DG.Column): {cats: string[]; idx: Int32Array} {
  if (col.type === DG.COLUMN_TYPE.STRING)
    return {cats: col.categories, idx: col.getRawData() as Int32Array};
  const numeric = col.type === DG.COLUMN_TYPE.FLOAT || col.type === DG.COLUMN_TYPE.INT;
  const raw = numeric ? floatRaw(col) : null;
  const cats: string[] = [];
  const seen = new Map<string, number>();
  const idx = new Int32Array(col.length);
  for (let i = 0; i < col.length; i++) {
    const s = raw ? (raw[i] === DG.FLOAT_NULL ? '' : String(raw[i])) :
      (col.isNone(i) ? '' : String(col.get(i)));
    let c = seen.get(s);
    if (c === undefined) {c = cats.length; cats.push(s); seen.set(s, c);}
    idx[i] = c;
  }
  return {cats, idx};
}

/** A column's values as numbers, NaN for null or anything that does not parse
 * as a number. STRING columns parse each distinct value once. */
export function numberValues(col: DG.Column): Float64Array {
  const out = new Float64Array(col.length);
  if (col.type === DG.COLUMN_TYPE.FLOAT || col.type === DG.COLUMN_TYPE.INT) {
    const raw = floatRaw(col);
    for (let i = 0; i < out.length; i++) out[i] = raw[i] === DG.FLOAT_NULL ? NaN : raw[i];
    return out;
  }
  const {cats, idx} = categoryReader(col);
  const parsed = cats.map((c) => c.trim() === '' ? NaN : Number(c));
  for (let i = 0; i < out.length; i++) out[i] = parsed[idx[i]];
  return out;
}
