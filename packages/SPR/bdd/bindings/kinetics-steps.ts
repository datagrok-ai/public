import type {Page} from '@playwright/test';
import {Then} from '@datagrok-libraries/bdd';
import {expect, pollMs} from '@datagrok-libraries/bdd/runtime';

declare const grok: any;

/** A column of the current view's Cycles table by cycle number, as the grid displays it; a string says what is
 * missing. The grid is docked over a table the shell does not list, so no library step reaches it. */
function cyclesColumn(page: Page, column: string): Promise<Record<string, string> | string> {
  return page.evaluate((name) => {
    const grid: any = [...(grok.shell.tv?.viewers ?? [])]
      .find((v: any) => v.root.getAttribute('name') === 'spr-cycles-grid');
    if (!grid)
      return `the current view "${grok.shell.v?.name}" has no Cycles table`;
    const df = grid.dataFrame;
    const col = df.col(name);
    if (!col)
      return `the Cycles table has no "${name}" column; it has: ${df.columns.names().join(', ')}`;
    return Object.fromEntries(Array.from({length: df.rowCount}, (_, i) =>
      [String(df.get('Cycle', i)), col.isNone(i) ? '' : col.getString(i)]));
  }, column);
}

export const cyclesShow = Then('the {string} column of the Cycles table should be {string} for cycles {string}', async (page: Page, column: string, value: string, cycles: string) => {
  const wanted = Object.fromEntries(cycles.split(',').map((c) => [c.trim(), value]));
  await expect.poll(async () => {
    const all = await cyclesColumn(page, column);
    return typeof all === 'string' ? all : Object.fromEntries(Object.keys(wanted).map((c) => [c, all[c] ?? 'no such cycle']));
  }, {message: `"${column}" of cycles ${cycles} in the Cycles table`}).toEqual(wanted);
}, {description: 'every listed cycle (comma-separated numbers) of the current Kinetics view\'s Cycles table holds the value, as displayed'});

export const cyclesShareRmax = Then('the fitted cycles of the Cycles table should have {word} Rmax', async (page: Page, sharing: string) => {
  if (sharing !== 'one' && sharing !== 'different')
    throw new Error(`"${sharing}" is not a way to share Rmax: one or different`);
  await expect.poll(async () => {
    const [status, rmax] = [await cyclesColumn(page, 'Status'), await cyclesColumn(page, 'Rmax')];
    if (typeof status === 'string' || typeof rmax === 'string')
      return typeof status === 'string' ? status : rmax;
    const values = Object.keys(status).filter((c) => status[c] === 'fitted').map((c) => rmax[c]);
    if (values.length < 2 || values.includes(''))
      return `Rmax of the fitted cycles: ${values.map((v) => v || 'empty').join(', ') || 'no fitted cycle'}`;
    const distinct = new Set(values).size;
    return distinct === 1 ? 'one' : distinct === values.length ? 'different' : `${distinct} values over ${values.length} cycles`;
  }, {message: 'the Rmax of the fitted cycles in the Cycles table'}).toBe(sharing);
}, {description: '`one` value for all of them (a shared Rmax) or `different` ones (one per cycle); an empty Rmax or fewer than two fitted cycles fails'});

export const fitDone = Then('the kinetics fit should be done within {int} seconds', async (page: Page, seconds: number) => {
  await expect.poll(() => page.evaluate(() => {
    const el = Array.from(document.querySelectorAll<HTMLElement>('[name="kinetics-state"]')).find((e) => e.offsetParent !== null);
    return !el ? 'no kinetics ribbon in the current view' : el.dataset.state === 'done' ? 'done' : `${el.dataset.state}: ${el.textContent}`;
  }), {message: 'the state of the kinetics fit on the ribbon', timeout: pollMs(seconds * 1000)}).toBe('done');
}, {description: 'the current sensorgram\'s ribbon state, for a model whose fit outlasts a claim\'s default budget'});
