/* Proteomics' own steps. Everything generic (clicks, readings, legend, filters, menus) is the
   library's — `grok-bdd list-steps` prints it all. */
import {resolve} from 'node:path';
import type {Page} from '@playwright/test';
import {Given, Then} from '@datagrok-libraries/bdd';
import {expect, pollMs} from '@datagrok-libraries/bdd/runtime';

/** Setup for scenarios that test what comes after the import: the importer's own function,
 * answered through the browser's file chooser as the menu command is. The menu path itself has
 * its own scenario (import.feature); walking the main menu in every Background only adds the
 * menu's hover timing to every scenario. */
export const candidatesImported = Given('the {string} file of the project is imported as Spectronaut Candidates',
  async (page: Page, file: string) => {
    const chooser = page.waitForEvent('filechooser', {timeout: pollMs(15000)});
    await page.evaluate(() => { void (window as any).grok.functions.call('Proteomics:ImportSpectronautCandidates', {}); });
    await (await chooser).setFiles(resolve(process.env.BDD_ROOT ?? process.cwd(), file));
  }, {tier: 'api', description: 'calls the Spectronaut Candidates importer and answers its file chooser with a file of the bdd project'});

export const reportImported = Given('the {string} file of the project is imported as a Spectronaut Report',
  async (page: Page, file: string) => {
    const chooser = page.waitForEvent('filechooser', {timeout: pollMs(15000)});
    await page.evaluate(() => { void (window as any).grok.functions.call('Proteomics:ImportSpectronaut', {}); });
    await (await chooser).setFiles(resolve(process.env.BDD_ROOT ?? process.cwd(), file));
  }, {tier: 'api', description: 'calls the Spectronaut Report importer and answers its file chooser with a file of the bdd project'});

/** The pipeline's state lives in `proteomics.*` tags on the frame; a step that finished shows
 * there first. */
export const tableTag = Then('the current table should have the {string} tag equal to {string}',
  async (page: Page, tag: string, value: string) => {
    let last: string | null = null;
    try {
      await expect.poll(async () => last = await page.evaluate(
        (t) => (window as any).grok.shell.t?.getTag(t) ?? null, tag), {timeout: pollMs(30000)}).toBe(value);
    }
    catch {
      throw new Error(`the current table's "${tag}" tag is ${last === null ? 'not set' : `"${last}"`}, not "${value}"`);
    }
  }, {description: 'polls the current table\'s tag until it holds the value (the pipeline records each finished step as a tag)'});
