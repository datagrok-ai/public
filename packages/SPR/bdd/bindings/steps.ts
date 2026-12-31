import type {Page} from '@playwright/test';
import {Given} from '@datagrok-libraries/bdd';
import {silent} from '@datagrok-libraries/bdd/runtime';

declare const grok: any;

/** A guide starts on a bare shell: no table, and no Home view showing the account's pinned items. */
export const emptyWorkspace = Given('the workspace is empty', async (page: Page) => {
  silent(page);
  await page.evaluate(() => {
    grok.shell.closeAll();
    for (const v of [...grok.shell.views])
      v.close();
  });
}, {tier: 'api', description: 'closes every view, Home included, so nothing the account pinned is on screen; not in the video'});

/** Puts back the Home view `the workspace is empty` closed, so the shell reset after the scenario
 * finds it (it waits for Home to be current). */
export const homeBack = Given('the Home view is open again', async (page: Page) => {
  silent(page);
  await page.evaluate(() => { grok.shell.addView((window as any).DG.View.createByType('datagrok')); });
  await page.waitForFunction(() => grok.shell.v?.type === 'datagrok');
}, {tier: 'api', description: 'reopens the Home view after a guide that started without it; not in the video'});
