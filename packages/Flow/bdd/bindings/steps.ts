/* The steps only Flow can define: the way into the app and the set-up a film never shows (a flow loaded from a
   fixture, the Files tab scrolled to a file). Gestures and claims are the library's: `grok-bdd list-steps`. */
import {readFileSync} from 'node:fs';
import {dirname, join} from 'node:path';
import {fileURLToPath} from 'node:url';
import type {Page} from '@playwright/test';
import {Given} from '@datagrok-libraries/bdd';
import {expect, pollMs, silent} from '@datagrok-libraries/bdd/runtime';

declare const grok: any;
declare const DG: any;

const FIXTURES = join(dirname(fileURLToPath(import.meta.url)), '..', 'fixtures');

/** The view of the current Flow app, once its editor is built. */
async function flowReady(page: Page): Promise<void> {
  await page.waitForFunction(() => document.querySelector('[data-testid="ff-canvas"]') != null &&
    (grok.shell.v?.root as any)?.__ffView?.flow != null, null, {timeout: pollMs(60000)});
}

export const flowAppOpen = Given('the Flow app is open', async (page: Page) => {
  silent(page);
  await page.evaluate(async () => {
    const app = DG.Func.find({tags: ['app']}).find((f: any) => f.name === 'Flow' || f.friendlyName === 'Flow');
    if (!app)
      throw new Error('the Flow app is not registered on the stand');
    const view = await app.apply({});
    if (view?.root && !Array.from(grok.shell.views).some((v: any) => v.dart === view.dart))
      grok.shell.addView(view);
  });
  await flowReady(page);
  await page.evaluate(async () => {
    const view = (grok.shell.v.root as any).__ffView;
    // a person opening Flow sees an empty canvas with the start panel; whatever the account's last flow kept
    // (autorun, the overview map) is not part of it
    view.confirmReplace = async () => true;
    // nor the account's own saved flows: the start panel is what an account without any shows (no Recent flows)
    while (view.recentFlowsLoading)
      await new Promise((r) => setTimeout(r, 50));
    view.refreshRecentFlows = async () => { view.recentFlowsHost.innerHTML = ''; };
    view.recentFlowsHost.innerHTML = '';
    await view.newFlow();
    view.applyAutorunSetting(false);
    view.setMinimapCollapsed(true);
    grok.shell.windows.showContextPanel = false;
    grok.shell.windows.showHelp = false;
  });
}, {tier: 'api', enters: 'Flow app', description: 'runs the Flow app function and starts a new, empty flow (the ' +
  'start panel shows, without the account\'s recent flows), autorun off and the overview map folded; off camera in ' +
  'a film. Needs Flow on the stand'});

export const flowLoaded = Given('the flow {string} is loaded', async (page: Page, fixture: string) => {
  silent(page);
  const json = readFileSync(join(FIXTURES, fixture), 'utf8');
  await page.evaluate(async (text) => {
    const view = (grok.shell.v.root as any).__ffView;
    await view.loadFromJson(text);
    view.setMinimapCollapsed(true);
  }, json);
  // a loaded flow runs its live steps (a file, a viewer) at once: the film starts when they are done
  await expect.poll(() => page.evaluate(() => {
    const nodes = Array.from(document.querySelectorAll('.ff-node[data-testid="ff-node"]')) as HTMLElement[];
    return nodes.length > 0 && nodes.every((n) => n.dataset.status !== 'running') &&
      nodes.some((n) => n.dataset.status === 'completed');
  }), {message: 'the live steps of the loaded flow finished', timeout: pollMs(60000)}).toBe(true);
  await page.evaluate(() => (grok.shell.v.root as any).__ffView.fitToScreen());
}, {tier: 'api', description: 'loads a .flow document from bdd/fixtures and waits for the steps that run on load ' +
  '(Open File, viewers) to finish; off camera in a film'});

export const filesTabShows = Given('the Files tab shows {string} of the {string} connection',
  async (page: Page, file: string, connection: string) => {
    silent(page);
    const tab = page.locator('[data-testid="ff-browser-tab-files"]');
    await tab.click();
    const conn = page.locator(`[data-testid="ff-browser-files"] [data-conn="${connection}"]`);
    if (!await conn.locator('.d4-tree-view-tri-expanded').first().isVisible().catch(() => false))
      await conn.locator('.d4-tree-view-tri').first().click();
    const row = page.locator(`[data-testid="ff-browser-files"] [data-testid="ff-files-file-${file.toLowerCase()
      .replace(/[^a-z0-9]+/g, '-').replace(/^-+|-+$/g, '')}"]`).first();
    await row.waitFor({timeout: pollMs(30000)});
    await row.evaluate((el) => el.scrollIntoView({block: 'center'}));
  }, {tier: 'api', description: 'the Files tab of Flow\'s catalog open, the connection expanded and the file ' +
    'scrolled into view; off camera in a film'});

/** Zooms the canvas and moves the steps already there to its top-left corner, `left` px from its edge, so the
 *  ones a film adds find room to their right. */
async function zoomCanvas(page: Page, percent: number, left: number): Promise<void> {
  silent(page);
  await page.evaluate(async ([k, x]) => {
    const flow = (grok.shell.v.root as any).__ffView.flow;
    const area = flow.area.area;
    await area.zoom(k);
    const nodes = flow.getNodes();
    if (nodes.length === 0)
      return;
    const minX = Math.min(...nodes.map((n: any) => n.pos.x));
    const minY = Math.min(...nodes.map((n: any) => n.pos.y));
    await area.translate(x - minX * k, 40 - minY * k);
  }, [percent / 100, left]);
}

export const canvasZoomed = Given('the canvas is zoomed to {int}%', (page: Page, percent: number) =>
  zoomCanvas(page, percent, 16),
{tier: 'api', description: 'the canvas zoom, the steps on it moved to its top-left corner; off camera in a film'});

export const canvasZoomedClearOfTutorials = Given('the canvas is zoomed to {int}%, clear of the tutorials button',
  (page: Page, percent: number) => zoomCanvas(page, percent, 90),
{tier: 'api', description: 'the canvas zoom, the steps on it moved to its top-left corner but right of the ' +
  'tutorials button, which they would meet once the preview panel makes the canvas short; off camera in a film'});
