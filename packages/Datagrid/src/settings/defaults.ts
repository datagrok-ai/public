import * as DG from 'datagrok-api/dg';
import {ColumnLine, columnsOf} from '../model';

/** The group of a column without a value of the grouping tag. */
const UNGROUPED = 'Other';

/** The pickers' group of a column: its value of the tag `groupTag`, else "Other"; '' when there is no tag. */
export function columnGroup(column: DG.Column, groupTag: string): string {
  return groupTag ? column.getTag(groupTag) || UNGROUPED : '';
}

/** How many lines {@link automaticLines} picks. */
const AUTOMATIC_LINES = 5;
/** The column types {@link automaticLines} picks from, first to last: measured results (qualified numbers, then
 * decimals), integers, then text. Dates and booleans never. */
const AUTOMATIC_TYPES: string[] = [DG.COLUMN_TYPE.QNUM, DG.COLUMN_TYPE.FLOAT, DG.COLUMN_TYPE.INT,
  DG.COLUMN_TYPE.STRING];

/** The lines a table's cards show while the viewer's `columns` holds none: the columns `defaultColumns` (JSON, a
 * table name to its column names) lists for the table, in that order, by the table's own names (`df.col` ignores
 * case), each once, those the table lacks left out. A table it lists nothing for gets {@link automaticLines}. */
export function defaultLines(df: DG.DataFrame, defaultColumns: string, header: DG.Column | null): ColumnLine[] {
  const names = listedColumns(df.name, defaultColumns);
  if (names === null)
    return automaticLines(df, header);
  const found = names.map((name) => typeof name === 'string' ? df.col(name)?.name : undefined);
  return [...new Set(found.filter((name): name is string => name !== undefined))].map((name) => ({columns: [name]}));
}

/** What `defaultColumns` lists for the table `name`; null for no list, or a setting that is no JSON object. */
function listedColumns(name: string, defaultColumns: string): unknown[] | null {
  let map: unknown;
  try {
    map = JSON.parse(defaultColumns);
  } catch {
    return null;
  }
  const names = typeof map === 'object' && map !== null && Object.hasOwn(map, name) ?
    (map as Record<string, unknown>)[name] : null;
  return Array.isArray(names) ? names : null;
}

/** Up to five columns a viewer nobody configured shows, in table order: qualified numbers and decimals first, then
 * integers, text only where numbers run out (each in table order). Never a molecule, the header column, a `~`
 * column, an ID ({@link isId}), a flag (an integer of at most two values) or a column with no value. */
export function automaticLines(df: DG.DataFrame, header: DG.Column | null): ColumnLine[] {
  const rank = (column: DG.Column) => AUTOMATIC_TYPES.indexOf(column.type === DG.COLUMN_TYPE.BIG_INT ?
    DG.COLUMN_TYPE.INT : column.type);
  const all = columnsOf(df);
  const ordered = all.filter((column) => rank(column) >= 0 && column.semType !== DG.SEMTYPE.MOLECULE &&
    column.name !== header?.name && !column.name.startsWith('~')).sort((a, b) => rank(a) - rank(b));
  const picked: DG.Column[] = [];
  // the statistics are read only for the columns it comes to
  for (const column of ordered) {
    if (picked.length === AUTOMATIC_LINES)
      break;
    const integer = rank(column) === AUTOMATIC_TYPES.indexOf(DG.COLUMN_TYPE.INT);
    if (!isId(column) && !(integer && column.stats.uniqueCount <= 2) &&
      column.stats.missingValueCount < column.length)
      picked.push(column);
  }
  return all.filter((column) => picked.includes(column)).map((column) => ({columns: [column.name]}));
}

/** A column of IDs: named `id`, or ending in ` id` or `_id` in any case or in `ID` (`CompoundID`, not `Acid`); or
 * integers all different. */
function isId(column: DG.Column): boolean {
  const integer = column.type === DG.COLUMN_TYPE.INT || column.type === DG.COLUMN_TYPE.BIG_INT;
  return /(^|[\s_])id$/i.test(column.name) || column.name.endsWith('ID') ||
    (integer && column.length > 1 && column.stats.uniqueCount === column.length);
}

/** `Structure` when it is a molecule column, else the first molecule column. */
export function defaultStructureColumn(df: DG.DataFrame): DG.Column | null {
  const molecules = columnsOf(df).filter((column) => column.semType === DG.SEMTYPE.MOLECULE);
  return molecules.find((column) => column.name === 'Structure') ?? molecules[0] ?? null;
}

/** A column named `ID` (any case), else the first column that is neither a molecule nor hidden by a `~`. */
export function defaultHeaderColumn(df: DG.DataFrame): DG.Column | null {
  const candidates = columnsOf(df)
    .filter((column) => column.semType !== DG.SEMTYPE.MOLECULE && !column.name.startsWith('~'));
  return candidates.find((column) => column.name.toLowerCase() === 'id') ?? candidates[0] ?? null;
}
