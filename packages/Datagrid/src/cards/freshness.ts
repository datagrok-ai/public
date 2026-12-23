import * as DG from 'datagrok-api/dg';
import {columnsOf} from '../model';

const FRESH_MS = 7 * 24 * 60 * 60 * 1000;

/** The datetime column dating `column`'s values: the first in the table with the same value of the tag `tag` (the
 * column itself when it is that datetime column); null without a tag, or when the column has no value of it or the
 * table no such column. */
export function freshnessDateColumn(column: DG.Column, tag: string): DG.Column | null {
  const id = tag ? column.getTag(tag) : '';
  if (!id)
    return null;
  return columnsOf(column.dataFrame)
    .find((c) => c.type === DG.COLUMN_TYPE.DATE_TIME && c.getTag(tag) === id) ?? null;
}

/** The tooltip of a value's freshness dot, the date column and the age ("IC50 Date: 3 hours ago"), when `row`'s date
 * in `dateColumn` is 0 to 7 days before `now`; null (no dot) for no date, an older one or one in the future. */
export function freshnessTooltip(dateColumn: DG.Column, row: number, now: number = Date.now()): string | null {
  if (dateColumn.isNone(row))
    return null;
  const age = now - dateColumn.get(row).valueOf();
  return age >= 0 && age <= FRESH_MS ? `${dateColumn.name}: ${timeAgo(age)}` : null;
}

/** An age (up to days) as the platform's `relative` date format writes it: "just now", "1 minute ago",
 * "3 hours ago". */
function timeAgo(ms: number): string {
  const seconds = Math.floor(ms / 1000);
  if (seconds < 10)
    return 'just now';
  const [count, unit]: [number, string] = seconds < 60 ? [seconds, 'second'] :
    seconds < 3600 ? [Math.floor(seconds / 60), 'minute'] :
      seconds < 86400 ? [Math.floor(seconds / 3600), 'hour'] : [Math.floor(seconds / 86400), 'day'];
  return `${count} ${unit}${count === 1 ? '' : 's'} ago`;
}
