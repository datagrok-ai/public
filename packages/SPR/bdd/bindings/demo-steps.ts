import type {Page} from '@playwright/test';
import {Given, Then} from '@datagrok-libraries/bdd';
import {expect, silent} from '@datagrok-libraries/bdd/runtime';

declare const grok: any;

export const demoRows = Given('the Kinetics view shows every analyte, and its Cycles table starts at cycle {int}', async (page: Page, cycle: number) => {
  silent(page);
  await page.evaluate((n) => {
    for (const tv of grok.shell.tableViews) {
      const cycles: any = [...tv.viewers].find((v: any) => v.root.getAttribute('name') === 'spr-cycles-grid');
      if (!cycles)
        continue;
      tv.grid.props.rowHeight = 46;
      const df = cycles.dataFrame;
      for (let i = 0; i < df.rowCount; i++) {
        if (df.get('Cycle', i) === n)
          cycles.scrollToCell('Cycle', i);
      }
    }
  }, cycle);
}, {tier: 'api', description: 'low rows in the per-analyte table, and the per-cycle one scrolled to a cycle; not in the video'});

/** The Kinetics view docked beside the sensorgram is on screen without being the current view. */
export const analyteStatus = Then('the Kinetics table should give {string} the status {string} and a KD of {string} nM', async (page: Page, analyte: string, status: string, kd: string) => {
  await expect.poll(() => page.evaluate((name) => {
    const df: any = grok.shell.tables.find((t: any) => t.col('Analyte') && t.col('KD (nM)') && t.col('Model'));
    if (!df)
      return 'no Kinetics table is open';
    const i = df.col('Analyte').toList().indexOf(name);
    if (i < 0)
      return `no ${name} in the Kinetics table`;
    const v = df.col('KD (nM)');
    return `${df.get('Status', i)}, ${v.isNone(i) ? 'empty' : v.get(i).toFixed(2)}`;
  }, analyte)).toBe(`${status}, ${kd}`);
}, {description: 'an analyte\'s QC status and KD, to two decimals, in the open Kinetics table, whichever view is current'});
