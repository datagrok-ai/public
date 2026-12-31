import {readFileSync} from 'node:fs';
import {resolve} from 'node:path';
import type {Page} from '@playwright/test';
import {Given, Then} from '@datagrok-libraries/bdd';
import {atFeatureEnd, expect, fixtureFamilies, isStaleFixture, pollMs, RUN_SUFFIX, viewers}
  from '@datagrok-libraries/bdd/runtime';

declare const grok: any;

const SHARE = 'System:AppData/Spr';

async function deleteFromShare(page: Page, path: string): Promise<void> {
  await page.evaluate(async (p) => {
    if (await grok.dapi.files.exists(p))
      await grok.dapi.files.delete(p);
  }, path);
  await expect.poll(() => page.evaluate((p) => grok.dapi.files.exists(p), path),
    {message: `${path} on the server`, timeout: pollMs(30000)}).toBe(false);
}

/** A fixture folder of the package's own share: a stand's account may have no home folder, and the
 * layout discovery lists the folder the export is in, so each case needs a folder of its own. */
export const filesInShareFolder = Given('the files {string} of the project are in the {string} folder of the SPR share', async (page: Page, files: string, folder: string) => {
  const families = fixtureFamilies([folder]);
  if (families.length === 0)
    throw new Error(`the folder "${folder}" is deleted at feature end, so its name takes {time}`);
  const folders: string[] = await page.evaluate(async (share) =>
    (await grok.dapi.files.list(`${share}/`, false)).filter((f: any) => f.isDirectory).map((f: any) => String(f.name)), SHARE);
  for (const name of folders.filter((n) => isStaleFixture({name: n, friendlyName: '', createdOn: Number(RUN_SUFFIX.exec(n)?.[1]) || 0}, families)))
    await deleteFromShare(page, `${SHARE}/${name}`);

  const path = `${SHARE}/${folder}`;
  atFeatureEnd(page, () => deleteFromShare(page, path));
  for (const file of files.split(',').map((f) => f.trim())) {
    const target = `${path}/${file.split('/').pop()}`;
    atFeatureEnd(page, () => deleteFromShare(page, target));
    const bytes = readFileSync(resolve(process.env.BDD_ROOT ?? process.cwd(), file)).toString('base64');
    await page.evaluate(async ([b64, p]) => {
      await grok.dapi.files.write(p, Array.from(Uint8Array.from(atob(b64), (c) => c.charCodeAt(0))));
    }, [bytes, target] as [string, string]);
  }
}, {tier: 'api', description: 'comma-separated files of the bdd project written into a new folder of System:AppData/Spr; the folder is deleted at feature end, verified gone, and one a killed run left over an hour ago goes first'});

/** Claims a warning balloon since the last balloon check; the balloons it did not want go back on the floor. */
export const importWarned = Then('the SPR import should have warned {string}', async (page: Page, text: string) => {
  let shown: {type: string; message: string}[] = [];
  const wanted = (b: {type: string; message: string}): boolean => b.type === 'warning' && b.message.includes(text);
  try {
    await expect.poll(async () => {
      shown = shown.concat(await viewers.takeBalloons(page));
      return shown.some(wanted) || `balloons: ${shown.map((b) => `${b.type}: ${b.message}`).join(' | ') || 'none'}`;
    }, {message: `a warning balloon containing "${text}"`, timeout: pollMs(5000)}).toBe(true);
  } finally {
    const others = shown.filter((b) => !wanted(b));
    if (others.length > 0)
      await viewers.putBalloons(page, others as any);
  }
}, {description: 'a warning balloon containing the text, since the previous balloon check'});

/** The color column and axis the sensorgram's scatter plot runs with, as the plugin set them. */
export const sensorgramColoring = Then('the sensorgram should be colored by {string} on a {word} scale', async (page: Page, column: string, scale: string) => {
  await expect.poll(() => page.evaluate(() => {
    const plots = [...(grok.shell.tv?.viewers ?? [])].filter((v: any) => v.type === 'Scatter plot');
    return plots.length === 1 ? `${plots[0].props.colorColumnName}, ${plots[0].props.colorAxisType}` :
      `${plots.length} scatter plots in the current view`;
  }), {message: 'the color column and color axis of the sensorgram\'s scatter plot'}).toBe(`${column}, ${scale}`);
}, {description: 'the one scatter plot of the current view: its color column and its color axis type (linear, logarithmic)'});
