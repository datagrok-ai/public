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
 * into JS per value. */
export function setFloatValues(col: DG.Column, values: Float32Array | Float64Array): void {
  const raw = col.getRawData();
  const buf = raw.constructor === values.constructor ? values :
    raw instanceof Float64Array ? Float64Array.from(values) : Float32Array.from(values);
  col.setRawData(buf, false);
  col.fireValuesChanged();
}
