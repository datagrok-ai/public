import * as DG from 'datagrok-api/dg';
import {category, expect, test} from '@datagrok-libraries/test/src/test';
import dayjs from 'dayjs';

category('Logger', () => {
  // Empties the session's console capture on the way; a report on an earlier error still has its own slice.
  test('console slice keeps the lines around its time', async () => {
    const previous = DG.Logger.useErrorSlices(30000);
    try {
      const id = `console-slice-${Math.random().toString(36).slice(2)}`;
      const now = Date.now();
      const logAt = (offset: number, name: string) =>
        console.log(`${dayjs(now + offset).format('YYYY-MM-DD HH:mm:ss.SSS')} ${id} ${name}`);
      const names = (lines: {message: string}[]) =>
        lines.filter((l) => l.message.includes(id)).map((l) => l.message.split(id)[1].trim()).join();
      const kept = () => names(JSON.parse(DG.Logger.getConsoleOutput()));

      logAt(-60000, 'old');
      logAt(-20000, 'before');
      const slice = DG.Logger.sliceAround(now);
      const expired = DG.Logger.sliceAround(now - 10000);
      logAt(-8000, 'late');
      logAt(1000, 'after');
      logAt(60000, 'later');
      console.log(`${id} 12,345 rows in 1.234 s`);

      expect(names(slice.lines), 'before,late,after,12,345 rows in 1.234 s', 'the slice');
      expect(names(expired.lines), 'before', 'a slice whose end has passed');
      expect(kept(), 'old,before,late,after,later,12,345 rows in 1.234 s', 'the lines logged in the last 30 s, whatever their time');
      DG.Logger.useErrorSlices(0);
      expect(kept(), '', 'the kept lines once none are kept');
      expect(names(slice.lines), 'before,late,after,12,345 rows in 1.234 s', 'the slice once its lines left the console capture');
    }
    finally {
      DG.Logger.useErrorSlices(previous);
    }
  }, {owner: 'dkovalyov@datagrok.ai', skipReason: typeof process !== 'undefined' ? 'NodeJS environment'
    : typeof DG.Logger.useErrorSlices !== 'function' ? 'The platform\'s js-api has no console slices yet' : undefined});
});
