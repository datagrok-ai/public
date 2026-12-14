import * as DG from 'datagrok-api/dg';
import {ColumnLine, Line, columnsOf} from '../model';
import {columnGroup} from './defaults';

const SEPARATOR = ' / ';

/** The label of a line nobody renamed: its column names joined with " / ". */
export function defaultLabel(columns: string[]): string {
  return columns.join(SEPARATOR);
}

/** The label a line shows: the custom one, else the default one. */
export function labelOf(line: ColumnLine): string {
  return line.label?.trim() || defaultLabel(line.columns);
}

/** A line holding only what differs from the defaults: a label unlike the default one, `export` only when false. */
export function columnLine(columns: string[], label?: string, exported = true): ColumnLine {
  const line: ColumnLine = {columns};
  const custom = label?.trim();
  if (custom && custom !== defaultLabel(columns))
    line.label = custom;
  if (!exported)
    line.export = false;
  return line;
}

/** The lines stored in `columns`; null while it holds none (the table's defaults apply) or holds no JSON list.
 * A column belongs to one line: a later line naming it again leaves it out. */
export function parseLines(json: unknown): ColumnLine[] | null {
  if (typeof json !== 'string' || json.trim() === '')
    return null;
  let parsed: unknown;
  try {
    parsed = JSON.parse(json);
  } catch {
    return null;
  }
  if (!Array.isArray(parsed))
    return null;
  const used = new Set<string>();
  const lines: ColumnLine[] = [];
  for (const entry of parsed) {
    if (typeof entry !== 'object' || entry === null || !Array.isArray(entry.columns))
      continue;
    const columns = [...new Set<unknown>(entry.columns)]
      .filter((c): c is string => typeof c === 'string' && !used.has(c));
    columns.forEach((c) => used.add(c));
    const label = typeof entry.label === 'string' ? entry.label : undefined;
    if (columns.length > 0)
      lines.push(columnLine(columns, label, entry.export !== false));
  }
  return lines;
}

export function serializeLines(lines: ColumnLine[]): string {
  return JSON.stringify(lines.map((line) => columnLine(line.columns, line.label, line.export !== false)));
}

/** The lines with the table's own column names (`df.col` ignores case), without the columns it lacks, and without
 * the lines left with none. */
export function pruneLines(lines: ColumnLine[], df: DG.DataFrame): ColumnLine[] {
  return found(lines, df).map(({line, columns}) =>
    columnLine(columns.map((column) => column.name), line.label, line.export !== false));
}

export function resolveLines(lines: ColumnLine[], df: DG.DataFrame): Line[] {
  return found(lines, df).map(({line, columns}) => ({columns,
    label: line.label?.trim() || defaultLabel(columns.map((column) => column.name)), export: line.export !== false}));
}

/** Each line with the columns of it `df` has; a line left with none is gone. */
function found(lines: ColumnLine[], df: DG.DataFrame): {line: ColumnLine, columns: DG.Column[]}[] {
  return lines.flatMap((line) => {
    const columns = line.columns.map((name) => df.col(name)).filter((column): column is DG.Column => column !== null);
    return columns.length === 0 ? [] : [{line, columns}];
  });
}

/** The lines after a column was renamed: what they store follows it; a default label follows by itself. */
export function renameColumn(lines: ColumnLine[], from: string, to: string): ColumnLine[] {
  return lines.map((line) => line.columns.includes(from) ?
    {...line, columns: line.columns.map((name) => name === from ? to : name)} : line);
}

/** The line `moved` and `target` make when one is put onto the other: `moved`'s columns first, `target`'s export
 * choice. Its label stays the default one unless either line was renamed; then it reads both labels, so nothing typed
 * is lost. */
export function joinLine(moved: ColumnLine, target: ColumnLine): ColumnLine {
  const renamed = [moved, target].some((line) => labelOf(line) !== defaultLabel(line.columns));
  return columnLine([...moved.columns, ...target.columns],
    renamed ? `${labelOf(moved)}${SEPARATOR}${labelOf(target)}` : undefined, target.export !== false);
}

/** Splits a joined line back into one line per column, in its place and order, each keeping its export choice. */
export function splitLine(lines: ColumnLine[], index: number): ColumnLine[] {
  return lines.flatMap((line, i) => i !== index ? [line] :
    line.columns.map((name) => columnLine([name], undefined, line.export !== false)));
}

export interface ColumnChoice {
  column: string;
  /** The column's group by `groupTag`; '' without one. */
  group: string;
}

/** What the column pickers offer: the columns not hidden by a `~`; with a `groupTag`, by group, in table order within
 * a group. */
export function columnChoices(df: DG.DataFrame, groupTag: string): ColumnChoice[] {
  return columnsOf(df).filter((column) => !column.name.startsWith('~'))
    .map((column) => ({column: column.name, group: columnGroup(column, groupTag)}))
    .sort((a, b) => a.group.localeCompare(b.group));
}
