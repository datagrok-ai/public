import * as DG from 'datagrok-api/dg';

/** The tag of a table's creation script (core `Tags.CreationScript`): an extract drops it, as the platform's does, so
 * the new table is not taken for one its source makes again. */
const CREATION_SCRIPT = '.script';

/** A new table holding every column of `df`, its rows those of `rows` in that order, named `name`. As the platform's
 * own extract: a clone, so each column keeps its type, format, colour coding and every other tag, and the table its
 * tags but its id and creation script. */
export function extractRows(df: DG.DataFrame, rows: readonly number[], name: string): DG.DataFrame {
  const mask = DG.BitSet.create(df.rowCount);
  for (const row of rows)
    mask.set(row, true, false);
  const table = df.clone(mask);
  table.name = name;
  table.tags.delete(CREATION_SCRIPT);
  // the clone holds the rows in table order; the cards may be in another
  if (rows.some((row, i) => i > 0 && row < rows[i - 1])) {
    for (const column of table.columns.toList()) {
      const source = df.col(column.name)!;
      column.init((i) => source.get(rows[i]));
    }
  }
  return table;
}
