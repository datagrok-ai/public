import * as DG from 'datagrok-api/dg';

/** Where a non-empty value sorts: numbers (dates as their time) by value, then by qualifier, before text. */
interface SortKey {
  /** NaN for text. */
  value: number;
  /** `<` 0, `<=` 1, `=` or none 2, `>=` 3, `>` 4: at one value, "less than" sorts first. */
  qualifier: number;
  text: string;
}

const EXACT = 2;
const QUALIFIERS: {[q: string]: number} = {'<': 0, '<=': 1, '=': EXACT, '': EXACT, '>=': 3, '>': 4};
const QNUM_QUALIFIERS: {[q: number]: number} = {[DG.QNUM_LESS]: 0, [DG.QNUM_EXACT]: EXACT, [DG.QNUM_GREATER]: 4};
// an optional `$`, a qualifier, a number (commas only as thousands separators: "1,000" is a thousand, "1,5" text),
// an exponent and an optional `%`
const NUMBER = /^\$?\s*(<=|>=|<|>|=)?\s*(-?(?:\d{1,3}(?:,\d{3})+(?:\.\d+)?|\d*\.?\d+)(?:e[+-]?\d+)?)\s*%?$/i;

/** The key of a displayed text: a number when it reads as one, text otherwise; null for an empty one. */
export function parseKey(text: string): SortKey | null {
  const trimmed = text.trim();
  if (trimmed === '')
    return null;
  const match = NUMBER.exec(trimmed);
  if (match === null)
    return {value: NaN, qualifier: EXACT, text: trimmed};
  return {value: Number(match[2].replace(/,/g, '')), qualifier: QUALIFIERS[match[1] ?? ''], text: trimmed};
}

/** The key of a cell: numbers and dates by their value, anything else by the text the card shows. */
function sortKey(column: DG.Column, row: number): SortKey | null {
  if (column.isNone(row))
    return null;
  switch (column.type) {
  case DG.COLUMN_TYPE.QNUM: {
    const x = column.get(row);
    return {value: DG.Qnum.getValue(x), qualifier: QNUM_QUALIFIERS[DG.Qnum.getQ(x)], text: ''};
  }
  case DG.COLUMN_TYPE.INT:
  case DG.COLUMN_TYPE.FLOAT:
  case DG.COLUMN_TYPE.BIG_INT:
    return {value: Number(column.get(row)), qualifier: EXACT, text: ''};
  case DG.COLUMN_TYPE.DATE_TIME:
    return {value: column.get(row).valueOf(), qualifier: EXACT, text: ''};
  default:
    return parseKey(column.getString(row));
  }
}

/** Two keys of one column. Whatever the direction, a number sorts before text and an empty value last: only numbers
 * among numbers and text among text turn around. */
function compareKeys(x: SortKey | null, y: SortKey | null, ascending: boolean): number {
  if (x === null || y === null)
    return x === y ? 0 : x === null ? 1 : -1;
  const xText = Number.isNaN(x.value);
  if (xText !== Number.isNaN(y.value))
    return xText ? 1 : -1;
  const c = xText ? x.text.localeCompare(y.text) : x.value - y.value || x.qualifier - y.qualifier;
  return ascending ? c : -c;
}

/** The keys of `rows` in one column, by place in `rows`: numbers straight from the column's raw data (NaN for an
 * empty value), a string column's keys once per category; others a row at a time. A million rows go through here. */
function columnKeys(column: DG.Column, rows: readonly number[]): Float64Array | (SortKey | null)[] {
  if (column.type === DG.COLUMN_TYPE.INT || column.type === DG.COLUMN_TYPE.FLOAT) {
    const raw = column.getRawData();
    const none = column.type === DG.COLUMN_TYPE.INT ? DG.INT_NULL : DG.FLOAT_NULL;
    const values = new Float64Array(rows.length);
    for (let i = 0; i < rows.length; i++) {
      const value = raw[rows[i]];
      values[i] = value === none ? NaN : value;
    }
    return values;
  }
  if (column.type === DG.COLUMN_TYPE.STRING) {
    const raw = column.getRawData();
    const byCategory = column.categories.map(parseKey);
    return rows.map((row) => byCategory[raw[row]]);
  }
  return rows.map((row) => sortKey(column, row));
}

/** `rows` sorted by the values of `columns` (a joined line sorts by its first column, then the next); ties keep
 * their order. */
export function sortRows(rows: readonly number[], columns: DG.Column[], ascending: boolean): number[] {
  const keys = columns.map((column) => columnKeys(column, rows));
  const places = Array.from({length: rows.length}, (_, i) => i);
  places.sort((a, b) => {
    for (const k of keys) {
      let c: number;
      if (k instanceof Float64Array) {
        const x = k[a];
        const y = k[b];
        // an empty value last, either way
        c = Number.isNaN(x) || Number.isNaN(y) ? (Number.isNaN(x) ? 1 : 0) - (Number.isNaN(y) ? 1 : 0) :
          ascending ? x - y : y - x;
      } else
        c = compareKeys(k[a], k[b], ascending);
      if (c !== 0)
        return c;
    }
    return 0;
  });
  return places.map((i) => rows[i]);
}
