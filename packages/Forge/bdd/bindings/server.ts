/* What a Forge feature leaves on the server, and the claims about it. Every read goes through `grok s` (grok-s.ts) and
   names the feature's own data: a model by its exact name, the runs by the table they were trained on; a global count is
   never a claim, since the user trains on the same stand and four workers train at once. A model is deleted the Forge
   way, in the page (`Forge:deleteModel`: the row, its model file folder, its uploaded training copy, its applications);
   `grok s functions run` would run on the server, where a JS package function does not exist. */
import type {Page} from '@playwright/test';
import {Given, Then, When} from '@datagrok-libraries/bdd';
import {type ElementRef, expect, locate, viewers} from '@datagrok-libraries/bdd/runtime';
import {MINUTE_FORMAT, PREDICTION_TAG} from '../../src/constants.js';
import {applicationCount, countOf, expectCreatedModel, expectModelCount, grokS, guardIdentity, knownModel, listOf,
  MODEL, modelNumber, newestApplication, newestRun, quoted, requireModelRow, RUN, runOf, SERVER_POLL, sharesOf,
  sharingAccount, sweepAtFeatureEnd, sweepModels, sweepRuns, valueAt} from './grok-s.js';
import {PANE_SEED, readingText, requireShownRun, settled, shownSeed} from './results-state.js';

declare const grok: any;

export const noModelsNamed = Given('no Forge models named {string} are on the server', async (page: Page, list: string) => {
  const names = listOf(list);
  await sweepModels(page, names);
  sweepAtFeatureEnd(page, names, []);
}, {tier: 'api', description: 'grok s domains query forge.model by the names (comma-separated) and their families older ' +
  'than an hour; each deleted in the page with Forge:deleteModel, now and at feature end; the rows, the model file ' +
  'folders and the training copies read back gone'});

export const noRunsOf = Given('no Forge training runs of the table(s) {string} are on the server', async (page: Page,
  list: string) => {
  const tables = listOf(list);
  await sweepRuns(page, tables);
  sweepAtFeatureEnd(page, [], tables);
}, {tier: 'api', description: 'grok s domains delete forge.training_run --filter dataset_name = each table (comma-' +
  'separated), and the tables of their families older than an hour, now and at feature end; the count read back 0'});

export const modelCount = Then('{int} Forge model(s) named {string} should be on the server', async (page: Page, n: number, name: string) => {
  await guardIdentity(page);
  await expectModelCount(name, n, `Forge models named "${name}"`);
}, {tier: 'api', description: 'grok s domains count forge.model --filter name = …'});

const isEmpty = (v: unknown) => v === null || v === undefined || v === '';

/** `| field | value |` rows against [row]: `empty`, `present`, `number` (a finite number, not below 0), or the value
 * as text. Returns the mismatches. */
function mismatches(row: Record<string, unknown>, table: string[][]): string[] {
  const wrong: string[] = [];
  for (const [field, expected] of table) {
    const actual = valueAt(row, field);
    const holds = expected === 'empty' ? isEmpty(actual) : expected === 'present' ? !isEmpty(actual) :
      expected === 'number' ? typeof actual === 'number' && Number.isFinite(actual) && actual >= 0 :
        !isEmpty(actual) && (typeof actual === 'object' ? JSON.stringify(actual) : String(actual)) === expected;
    if (!holds)
      wrong.push(`${field} is ${JSON.stringify(actual)}, not ${expected}`);
  }
  return wrong;
}

/** Polls the row [read] gives (or why there is none) until the | field | value | rows of [table] hold of it. */
async function expectFields(page: Page, read: () => Promise<Record<string, unknown> | string>, table: string[][],
  message: string): Promise<void> {
  await guardIdentity(page);
  await expect.poll(async () => {
    const row = await read();
    return typeof row === 'string' ? [row] : mismatches(row, table);
  }, {...SERVER_POLL, message}).toEqual([]);
}

export const readingIsStoredMetric = Then('the {string} reading of {widget} should be the {string} of the Forge model ' +
  '{string} on the server to three decimals', async (page: Page, name: string, target: ElementRef, path: string,
  model: string) => {
  await guardIdentity(page);
  const value = await modelNumber(model, path);
  await expect.poll(() => readingText(page, target, name),
    {message: `"${name}" of ${target.phrase} against ${path} of "${model}" (${value})`}).toBe(value.toFixed(3));
}, {tier: 'api', description: 'a grid cell\'s text against the dotted path of the model row (grok s), formatted with ' +
  'three decimals'});

export const newestRunShouldHave = Then('the newest training run of the table {string} should have:', (page: Page,
  table: string, fields: string[][]) =>
  expectFields(page, () => newestRun(table), fields, `the newest training run of the table "${table}"`),
{tier: 'api', description: '| field | value | rows against the newest forge.training_run row of the table (grok s ' +
  'domains query --sort !created_on --limit 1)'});

export const shownIsNewestRun = Then('the shown training should be the newest training run of the table {string}, with:',
  async (page: Page, table: string, fields: string[][]) => {
    await guardIdentity(page);
    const shown = await requireShownRun(page);
    await expect.poll(async () => {
      const row = await newestRun(table);
      if (typeof row === 'string')
        return [row];
      return row.id === shown ? mismatches(row, fields) : [`the newest run is ${String(row.id)}, the view shows ${shown}`];
    }, {...SERVER_POLL, message: `the shown training and the newest training run of the table "${table}"`}).toEqual([]);
  }, {tier: 'api', description: 'the run id the results show (data-forge-run-id) is the newest forge.training_run row of ' +
  'the table, and | field | value | rows hold of it'});

const rememberedRuns = new WeakMap<Page, Map<string, number>>();

export const rememberRunCount = When('user remembers the training run count of the table {string}', async (page: Page, table: string) => {
  await guardIdentity(page);
  await settled(page);
  const map = rememberedRuns.get(page) ?? new Map<string, number>();
  rememberedRuns.set(page, map);
  map.set(table, await countOf(RUN, `dataset_name = ${quoted(table)}`));
}, {tier: 'api', description: 'once the Train view has settled (aria-busy not true), grok s domains count ' +
  'forge.training_run --filter dataset_name = the table'});

async function expectRunCount(page: Page, table: string, more: number): Promise<void> {
  await guardIdentity(page);
  await settled(page);
  const before = rememberedRuns.get(page)?.get(table);
  if (before === undefined)
    throw new Error(`the training run count of "${table}" was not remembered`);
  await expect.poll(() => countOf(RUN, `dataset_name = ${quoted(table)}`),
    {...SERVER_POLL, message: `training runs of "${table}", ${before} remembered`}).toBe(before + more);
}

export const runCountAsRemembered = Then('the training run count of the table {string} should be as remembered',
  (page: Page, table: string) => expectRunCount(page, table, 0),
  {tier: 'api', description: 'read once the Train view has settled (aria-busy not true, valid or not): a run it ' +
  'records is written before its result is shown'});

export const runCountOneMore = Then('the training run count of the table {string} should be one more than remembered',
  (page: Page, table: string) => expectRunCount(page, table, 1),
  {tier: 'api', description: 'read once the Train view has settled, as above'});

/* A row a user makes by hand in the Domains view (its ribbon's New model...): the required columns, no model file. */
export const handMadeRow = Given('a Forge model row {string} without a model file is on the server', async (page: Page, name: string) => {
  await guardIdentity(page);
  sweepAtFeatureEnd(page, [name], []);
  await grokS(['domains', 'insert', MODEL, `name=${name}`, 'engine_name=XGBoost', 'engine_namespace=Eda',
    'engine_kind=function', 'task=classification', 'target_name=Species', 'storage_mode=none']);
  await expectCreatedModel(name, `the hand-made Forge model row "${name}"`);
}, {tier: 'api', description: 'grok s domains insert forge.model with the name, XGBoost, Eda, function, classification, ' +
  'Species and storage none (no blob, no features, no metrics); swept at feature end'});

export const applicationsCount = Then('the model {string} should have {int} application(s) on the server',
  async (page: Page, name: string, n: number) => {
    await guardIdentity(page);
    const {id} = await knownModel(name);
    await expect.poll(() => applicationCount(id), {...SERVER_POLL, message: `applications of the model "${name}" (${id})`})
      .toBe(n);
  }, {tier: 'api', description: 'grok s domains count forge.application --filter model_id = the model\'s id (the id ' +
  'last read by its name once the model is deleted)'});

export const newestApplicationShouldHave = Then('the newest application of the model {string} should have:',
  (page: Page, name: string, fields: string[][]) => expectFields(page,
    async () => newestApplication((await knownModel(name)).id), fields, `the newest application of the model "${name}"`),
  {tier: 'api', description: '| field | value | rows (empty, present, number or the value as text) against the ' +
  'newest forge.application row of the model (grok s domains query --sort !created_on --limit 1)'});

export const startsWithNewestApplication = Then('{element} should start with the time of the newest application of the ' +
  'model {string}', async (page: Page, target: ElementRef, name: string) => {
  await guardIdentity(page);
  const {id} = await knownModel(name);
  const row = await newestApplication(id);
  if (typeof row === 'string')
    throw new Error(row);
  const when = await page.evaluate(([iso, format]) => (window as any).dayjs(iso).format(format) as string,
    [String(row.created_on), MINUTE_FORMAT]);
  await expect.poll(async () => ((await (await locate(page, target)).first().textContent()) ?? '').trim(),
    {message: `${target.phrase} against the newest application of "${name}" (${String(row.created_on)})`})
    .toMatch(new RegExp(`^${when}`));
}, {tier: 'api', description: 'the element\'s text starts with the created_on of the model\'s newest forge.application ' +
  'row (grok s), in the product\'s minute format (MINUTE_FORMAT, YYYY-MM-DD HH:mm) and the page\'s time zone'});

async function expectSharedWithSharingUser(page: Page, name: string, shared: boolean): Promise<void> {
  await guardIdentity(page);
  const [{id}, user] = await Promise.all([knownModel(name), sharingAccount()]);
  await expect.poll(async () => (await sharesOf(id)).some((s) => s.groupId === user.groupId),
    {...SERVER_POLL, message: `a grant of ${user.name} on the Forge model "${name}"`}).toBe(shared);
}

export const sharedWithSharingUser = Then('the Forge model {string} should be shared with the sharing user on the server',
  (page: Page, name: string) => expectSharedWithSharingUser(page, name, true),
  {tier: 'api', description: 'grok s shares list <id> has a row of the personal group of DATAGROK_SHARING_LOGIN'});

export const notSharedWithSharingUser = Then('the Forge model {string} should not be shared with the sharing user on the server',
  (page: Page, name: string) => expectSharedWithSharingUser(page, name, false),
  {tier: 'api', description: 'grok s shares list <id> has no row of the personal group of DATAGROK_SHARING_LOGIN'});

export const columnTaggedWithModel = Then('the {string} column should be tagged with the id of the Forge model {string}',
  async (page: Page, column: string, name: string) => {
    await guardIdentity(page);
    const {id} = await knownModel(name);
    const tag = await viewers.evaluate(page, ([c, t]) => String((window as any).__bdd.col(c).getTag(t) ?? ''),
      [column, PREDICTION_TAG]);
    expect(tag, `the ${PREDICTION_TAG} tag of "${column}"`).toBe(id);
  }, {tier: 'api', description: 'the column\'s prediction tag (PREDICTION_TAG) is the id of the model row read by its name'});

async function expectSeedOfModel(page: Page, name: string, where: string): Promise<void> {
  await guardIdentity(page);
  const [shown, model] = await Promise.all([shownSeed(page, where), requireModelRow(name)]);
  expect(shown, `the seed ${where} shows, against the seed of the Forge model "${name}"`).toBe(String(model.seed));
}

export const shownSeedIsRuns = Then('the shown seed should be the seed of the shown training on the server',
  async (page: Page) => {
    await guardIdentity(page);
    const shown = await requireShownRun(page);
    const [seed, row] = await Promise.all([shownSeed(page), runOf(shown)]);
    if (typeof row === 'string')
      throw new Error(row);
    expect(seed, `the seed in the Performance panel, against the seed of the training run ${shown}`)
      .toBe(String(row.seed));
  }, {tier: 'api', description: 'the seed in the Performance panel of the results against the seed column of the ' +
  'training_run row whose result the view shows (data-forge-run-id)'});

export const paneSeedIsModels = Then('the seed in the context panel should be the seed of the Forge model {string} on ' +
  'the server', (page: Page, name: string) => expectSeedOfModel(page, name, PANE_SEED),
{tier: 'api', description: 'the seed in the model\'s Performance pane against the seed column of the model row'});
