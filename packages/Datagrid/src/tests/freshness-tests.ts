import * as DG from 'datagrok-api/dg';
import {category, expect, test} from '@datagrok-libraries/test/src/test';
import {freshnessDateColumn, freshnessTooltip} from '../cards/freshness';

const TAG = 'measurement';
const SECOND = 1000;
const MINUTE = 60 * SECOND;
const HOUR = 60 * MINUTE;
const DAY = 24 * HOUR;
const NOW = 1620908359680;

/** A datetime column of `dates` (ms; null for none), its freshness tag `id` when given. */
function dates(name: string, values: (number | null)[], id?: string): DG.Column {
  const column = DG.Column.dateTime(name, values.length);
  values.forEach((ms, i) => {
    if (ms !== null)
      column.set(i, ms);
  });
  if (id !== undefined)
    column.setTag(TAG, id);
  return column;
}

function numbers(name: string, id?: string): DG.Column {
  const column = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, name, [1]);
  if (id !== undefined)
    column.setTag(TAG, id);
  return column;
}

/** The tooltip for a date `age` ms before NOW (negative: after). */
const tooltipAt = (age: number) => freshnessTooltip(dates('d', [NOW - age]), 0, NOW);

category('Freshness', () => {
  test('the date column has the value column\'s value of the freshness tag, also at index 0; no tag, none',
    async () => {
      const df = DG.DataFrame.fromColumns([dates('IC50 Date', [NOW], 'A'), numbers('IC50', 'A'),
        numbers('Other', 'B'), numbers('Untagged')]);
      expect(freshnessDateColumn(df.col('IC50')!, TAG)?.name, 'IC50 Date');
      expect(freshnessDateColumn(df.col('IC50 Date')!, TAG)?.name, 'IC50 Date', 'a dated column dates itself');
      expect(freshnessDateColumn(df.col('Other')!, TAG), null, 'no datetime column with its id');
      expect(freshnessDateColumn(df.col('Untagged')!, TAG), null);
      expect(freshnessDateColumn(df.col('IC50')!, ''), null, 'no freshness tag');
      expect(freshnessDateColumn(df.col('IC50')!, 'another'), null, 'another tag');
    });

  test('of several date columns with the id, the first in the table', async () => {
    const df = DG.DataFrame.fromColumns([numbers('Value', 'C'), dates('Untagged date', [NOW]),
      dates('Other date', [NOW], 'D'), dates('First date', [NOW], 'C'), dates('Second date', [NOW], 'C')]);
    expect(freshnessDateColumn(df.col('Value')!, TAG)?.name, 'First date');
  });

  test('a dot for dates 0 to 7 days old, its tooltip the date column and the age', async () => {
    expect(freshnessTooltip(dates('IC50 Date', [NOW - 3 * HOUR]), 0, NOW), 'IC50 Date: 3 hours ago');
    expect(tooltipAt(0), 'd: just now');
    expect(tooltipAt(3 * HOUR), 'd: 3 hours ago');
    expect(tooltipAt(7 * DAY), 'd: 7 days ago', 'exactly 7 days is fresh');
    expect(tooltipAt(7 * DAY + 1), null);
    expect(tooltipAt(8 * DAY), null);
    expect(tooltipAt(-1), null, 'a date in the future');
    expect(tooltipAt(-HOUR), null, 'a date in the future');
  });

  test('the week\'s edges: one week ago and one second ago are fresh, eight days ago is not', async () => {
    expect(tooltipAt(1000 * 60 * 60 * 24 * 7) !== null, true, 'one week ago');
    expect(tooltipAt(1000) !== null, true, 'one second ago');
    expect(tooltipAt(1000 * 60 * 60 * 24 * 8), null, 'eight days ago');
  });

  test('no dot without a date', async () => {
    const column = dates('d', [null, NOW]);
    expect(freshnessTooltip(column, 0, NOW), null);
    expect(freshnessTooltip(column, 1, NOW), 'd: just now');
  });

  test('the age as the platform writes relative times', async () => {
    expect(tooltipAt(9 * SECOND), 'd: just now');
    expect(tooltipAt(10 * SECOND), 'd: 10 seconds ago');
    expect(tooltipAt(MINUTE), 'd: 1 minute ago');
    expect(tooltipAt(59 * MINUTE + 59 * SECOND), 'd: 59 minutes ago');
    expect(tooltipAt(HOUR), 'd: 1 hour ago');
    expect(tooltipAt(DAY - 1), 'd: 23 hours ago');
    expect(tooltipAt(DAY), 'd: 1 day ago');
    expect(tooltipAt(2 * DAY + 5 * HOUR), 'd: 2 days ago');
  });

  test('the current time by default', async () => {
    expect(freshnessTooltip(dates('d', [Date.now() - 3 * HOUR - MINUTE]), 0), 'd: 3 hours ago');
  });
});
