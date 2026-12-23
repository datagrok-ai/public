/* Steps the third round of "Work with data" how-to clips (features/howto/05-data, 12-16) need and the library's
   vocabulary lacks. The earlier rounds' steps are in howto-data.ts and howto-data-2.ts. */
import type {Page} from '@playwright/test';
import {Given} from '@datagrok-libraries/bdd';

/** A wide demo table cut down off camera to the few columns a clip is about, so that a table a command makes from
 * it (a diff, a join) is narrow enough to read at 1280x720. Columns are removed, not hidden: a command reads the
 * table, not the grid. */
export const keepOnlyColumns = Given('the table keeps only the columns {string}', async (page: Page, list: string) => {
  const keep = list.split(',').map((s) => s.trim()).filter((s) => s.length > 0);
  const missing = await page.evaluate((names) => {
    const df = (window as any).grok.shell.t;
    const absent = names.filter((n: string) => !df.columns.contains(n));
    if (absent.length === 0) {
      for (const n of df.columns.names() as string[])
        if (!names.includes(n))
          df.columns.remove(n);
    }
    return absent;
  }, keep);
  if (missing.length > 0)
    throw new Error(`the current table has no columns ${missing.join(', ')}`);
}, {tier: 'api', description: 'removes every other column of the current table (the grid follows); the columns ' +
  'named must all be there'});
