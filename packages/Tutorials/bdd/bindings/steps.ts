/* The steps only Tutorials defines: starting a tutorial from its card, the running tutorial's
   progress and completion, the completion record it writes, and closing it. Everything a tutorial
   asks the learner to do is ordinary platform UI and uses the library's vocabulary; step entries,
   cards and the panel are named in elements.ts. */
import {type Page, test} from '@playwright/test';
import {Given, Then, When} from '@datagrok-libraries/bdd';
import {type ElementRef, atFeatureEnd, expect, guideHop, locate, pollMs, reportedServices, serviceGap} from '@datagrok-libraries/bdd/runtime';

declare const grok: any;
declare const DG: any;

const DATA_STORAGE_KEY = 'tutorials';

/** Closes the running tutorial through its own Close button (which rejects the step it waits on and
 * closes its table, its bar and its steps panel) and the Tutorials views: a tutorial left running keeps
 * listening to the platform's events and would take the next feature's gestures as its steps. */
const TUTORIAL_CLOSE = '.tutorials-bar button:has(.fa-times-circle), .tutorials-root-header button:has(.fa-times-circle)';

async function closeTutorials(page: Page): Promise<void> {
  await page.evaluate((selector) => {
    (document.querySelector(selector) as HTMLElement | null)?.click();
    for (const v of Array.from(grok.shell.views) as any[]) {
      if (v.root.classList.contains('tutorials-view'))
        v.close();
    }
  }, TUTORIAL_CLOSE);
  await expect.poll(() => page.evaluate(() => document.querySelector('.tutorials-root, .tutorials-view, .tutorials-bar') == null &&
    document.querySelectorAll('.grok-tutorial-entry').length === 0), {message: 'the Tutorials app closed'}).toBe(true);
}

const closesAtEnd = new WeakSet<Page>();

function closeAtFeatureEnd(page: Page): void {
  if (closesAtEnd.has(page))
    return;
  closesAtEnd.add(page);
  atFeatureEnd(page, async () => {
    closesAtEnd.delete(page);
    await closeTutorials(page);
  });
}

export const tutorialsOpen = Given('the Tutorials app is open', async (page: Page) => {
  await closeTutorials(page);
  closeAtFeatureEnd(page);
  await openTutorialsView(page);
}, {tier: 'api', description: 'the app\'s view is shown (no running tutorial left from before); it closes at feature end'});

async function openTutorialsView(page: Page): Promise<void> {
  await page.evaluate(async () => grok.shell.addView(await grok.functions.call('Tutorials:trackOverview')));
  await expect(page.locator('.tutorials-view .tutorials-card').first(), 'the Tutorials view with its cards').toBeVisible({timeout: pollMs(30000)});
}

export const tutorialsClosed = Given('the Tutorials app is closed', async (page: Page) => {
  await closeTutorials(page);
  closeAtFeatureEnd(page);
}, {tier: 'api', description: 'no Tutorials view, bar or panel on the page, so the feature opens it the way a user does; closed again at feature end'});

export const startTutorial = When('user starts the {string} tutorial', async (page: Page, name: string) => {
  const card = page.locator(`.tutorials-view .tutorials-card[aria-label="${name.replace(/"/g, '\\"')}"]`);
  if (!await card.isVisible()) {
    await closeTutorials(page);
    closeAtFeatureEnd(page);
    await openTutorialsView(page);
  }
  await guideHop(page, card);
  await card.click({timeout: pollMs(30000)});
  await expect(page.locator('.tutorials-bar-title'), 'the running tutorial\'s title').toHaveText(name, {timeout: pollMs(60000)});
  await expect(page.locator('.tutorials-bar-step'), 'the first step in the tutorial bar')
    .toHaveText(/\S/, {timeout: pollMs(60000)});
  const stepList = page.locator('.tutorials-bar .fa-list');
  await guideHop(page, stepList);
  await stepList.click();
  await expect(page.locator('.grok-tutorial-entry[aria-current="step"]').first(), 'the first step of the tutorial').toBeVisible({timeout: pollMs(60000)});
}, {tier: 'ui', description: 'clicks the tutorial\'s card in the Tutorials view (opening the view first if needed), waits for its first step and opens its step list'});

/** Opens the step list from the bar; clicked in the page, so a dialog a step opened does not block it. */
async function showStepList(page: Page): Promise<void> {
  await page.evaluate(() => {
    if (document.querySelector('.tutorials-root') == null)
      (document.querySelector('.tutorials-bar .fa-list') as HTMLElement | null)?.click();
  });
}

/* A tutorial with a service prerequisite reads the service health the stand reports before it starts
   (Tutorial.checkService) and refuses to start unless the service is reported running, so a dev stack,
   which reports no health at all, refuses too. This gate is as strict as that check; the library's
   service gate lets such a stand go on. */
export const tutorialServiceReported = Given('the stand reports the {string} service the tutorial requires', async (page: Page, service: string) => {
  const gap = serviceGap(await reportedServices(page), service, true);
  test.skip(gap !== '', `the tutorial will not start: the stand does not report the ${service} service running (${gap})`);
}, {tier: 'api', description: 'a capability gate as strict as the tutorial\'s own prerequisite check: a stand that reports no service health skips too'});

export const tutorialNotCompleted = Given('the {string} tutorial is not completed yet', async (page: Page, name: string) => {
  await page.evaluate(([key, n]) => {
    if (grok.userSettings.getValue(key, n) != null)
      grok.userSettings.delete(key, n);
  }, [DATA_STORAGE_KEY, name]);
}, {tier: 'api', description: 'drops the tutorial\'s completion record in the page; pair with `the "tutorials" user settings are put back at feature end` first'});

export const tutorialProgress = Then('the tutorial progress should be {int} of {int}', async (page: Page, value: number, max: number) => {
  const read = () => page.evaluate(() => {
    const ring = document.querySelector('.tutorials-bar [role="progressbar"]');
    const count = document.querySelector('.tutorials-bar-count')?.textContent ?? '';
    return ring ? `${count} | ${ring.getAttribute('aria-valuenow')} of ${ring.getAttribute('aria-valuemax')} done` +
      (ring.classList.contains('tutorials-bar-ring-done') ? ', finished' : '') : 'no progress ring';
  });
  await expect.poll(read, {message: 'the tutorial progress (count | ring)'})
    .toMatch(new RegExp(`^(Step ${value}/${max} \\| ${value - 1} of ${max} done|${value}/${max} \\| ${value} of ${max} done, finished)$`));
}, {description: 'the bar\'s "Step N/M" count is on step N, and its ring shows the N-1 steps done before it — or all M, with the finished mark, once the tutorial is completed'});

export const tutorialCompleted = Then('the {string} tutorial should be completed', async (page: Page, name: string) => {
  await expect(page.locator('.tutorials-bar-section'), 'the congratulations in the tutorial bar')
    .toHaveText('Congratulations!');
  await expect(page.locator('.tutorials-bar [role="progressbar"]'), 'the finished mark on the progress ring')
    .toHaveClass(/tutorials-bar-ring-done/);
  await showStepList(page);
  await expect.poll(() => page.evaluate(() => Array.from(document.querySelectorAll('.grok-tutorial-entry[role="checkbox"]'))
    .filter((e) => e.getAttribute('aria-checked') !== 'true').map((e) => e.getAttribute('aria-label'))), {message: 'steps not done'}).toEqual([]);
  await expect.poll(() => page.evaluate(([key, n]) => {
    const record = grok.userSettings.getValue(key, n);
    return record ? JSON.parse(record).isCompleted === true : false;
  }, [DATA_STORAGE_KEY, name]), {message: `the completion record of "${name}"`}).toBe(true);
}, {description: 'the congratulations are shown, the progress ring carries the finished mark, every step listed is done, and the tutorial\'s record says completed'});

export const tutorialStepsListed = Then('the tutorial should have listed {int} steps', async (page: Page, count: number) => {
  await showStepList(page);
  await expect.poll(() => page.locator('.grok-tutorial-entry[role="checkbox"]').count(), {message: 'step entries listed'}).toBe(count);
}, {description: 'the number of step entries the running tutorial has shown so far'});

export const cardDone = Then('the {string} tutorial card should show it is done', async (page: Page, name: string) => {
  await expect(page.locator(`.tutorials-card[aria-label="${name.replace(/"/g, '\\"')}"]`), `the "${name}" card`)
    .toHaveAttribute('data-status', 'done', {timeout: pollMs(30000)});
}, {description: 'the card\'s own status, as the runner read the completion record'});

export const closeTutorial = When('user closes the tutorial', async (page: Page) => {
  await page.locator(TUTORIAL_CLOSE).click();
  await expect(page.locator('.grok-tutorial-entry'), 'the step entries of the closed tutorial').toHaveCount(0);
}, {tier: 'ui', description: 'the Close button in the running tutorial\'s header'});


/** A step entry by its instruction exactly as shown — a {string}, since instructions quote what the
 * learner types ('Name a column "BMI"'), which an element phrase cannot hold. A tutorial names a
 * modifier as the learner's keyboard labels it (`platformKeyMap`, src/tracks/shortcuts.ts), so on a Mac
 * the Ctrl and Alt a feature writes read Command and Option. */
async function stepEntry(page: Page, instruction: string) {
  await showStepList(page);
  const mac = await page.evaluate(() => navigator.platform.toLowerCase().includes('mac'));
  const shown = mac ? instruction.replace(/\bCtrl\b/g, 'Command').replace(/\bAlt\b/g, 'Option') : instruction;
  return page.locator(`.grok-tutorial-entry[role="checkbox"][aria-label="${shown.replace(/"/g, '\\"')}"]`);
}

export const stepDone = Then('the tutorial step {string} should be done', async (page: Page, instruction: string) => {
  const entries = await stepEntry(page, instruction);
  await expect.poll(async () => {
    const states = await entries.evaluateAll((els) => els.map((e) => `${e.getAttribute('aria-checked')}${e.getAttribute('aria-invalid') === 'true' ? ' invalid' : ''}`));
    return states.length === 0 ? 'not listed' : states.includes('true') ? 'done' : states.join(', ');
  }, {message: `the tutorial step "${instruction}"`}).toBe('done');
  // A step listens only while it is listed (Tutorial.action lists it and subscribes in one task), and after a
  // step is done the tutorial runs its own code before it lists the next one: a gesture made in that gap — a
  // hover, a current-row change — is lost. So the claim also waits until the next step is listed.
  await expect.poll(() => entries.first().evaluate((entry) => {
    const done = Array.from(document.querySelectorAll('.grok-tutorial-entry[role="checkbox"]'))
      .filter((e) => e.getAttribute('aria-label') === entry.getAttribute('aria-label') && e.getAttribute('aria-checked') === 'true')
      .map((e) => Number((e as HTMLElement).dataset.step));
    const next = Math.max(...done) + 1;
    const max = Number(document.querySelector('.tutorials-bar [role="progressbar"]')?.getAttribute('aria-valuemax'));
    if (next >= max || document.querySelector('.tutorials-bar-section')?.textContent === 'Congratulations!' ||
        document.querySelector(`.grok-tutorial-entry[role="checkbox"][data-step="${next}"]`))
      return 'listed';
    return `step ${next + 1} of ${max} not listed yet`;
  }), {message: `the step after "${instruction}"`, timeout: pollMs(60000)}).toBe('listed');
}, {description: 'the entry with exactly this instruction is listed and checked (aria-checked) — not shown as could-not-complete — and the tutorial has listed the step after it, so a gesture for that step is heard'});

export const stepCurrent = Then('the tutorial step {string} should be current', async (page: Page, instruction: string) => {
  const entries = await stepEntry(page, instruction);
  await expect.poll(() => entries.evaluateAll((els) => els.length === 0 ? 'not listed' : els.some((e) => e.getAttribute('aria-current') === 'step') ? 'current' : 'not current'),
    {message: `the tutorial step "${instruction}"`}).toBe('current');
}, {description: 'the entry the tutorial is waiting on (aria-current): a step listens only once it is current, so a gesture it checks comes after this'});

export const stepDoneTimes = Then('the tutorial step {string} should be done {int} times', async (page: Page, instruction: string, times: number) => {
  const entries = await stepEntry(page, instruction);
  await expect.poll(() => entries.evaluateAll((els) => els.filter((e) => e.getAttribute('aria-checked') === 'true').length),
    {message: `checked entries "${instruction}"`}).toBe(times);
}, {description: 'for an instruction a tutorial repeats ("Open scatter plot"): that many of its entries are checked'});

export const stepNotDone = Then('the tutorial step {string} should not be done yet', async (page: Page, instruction: string) => {
  const entries = await stepEntry(page, instruction);
  await expect.poll(() => entries.evaluateAll((els) => els.length === 0 ? 'not listed' : els.every((e) => e.getAttribute('aria-checked') === 'false') ? 'pending' : 'done'),
    {message: `the tutorial step "${instruction}"`}).toBe('pending');
}, {description: 'the entry is listed and still unchecked — the claim that pairs with a gesture which must not tick it'});


/* The compute tutorials explain a view with a guided tour (ui-describer.ts): one popup per page, with
   "next" until the last, which has "done" (labelled "OK", "ok" or "clear" on a one-page tour). How many
   pages there are follows the view (one per viewer), so the step reads the tour, not a count. */
export const walkTour = When('user goes through the tour to its end', async (page: Page) => {
  const next = page.locator('[name="button-tour-next"]').filter({visible: true});
  const done = page.locator('[name="button-tour-done"]').filter({visible: true});
  await expect(next.or(done).first(), 'a tour popup').toBeVisible();
  for (let pages = 1; await next.count() > 0; pages++) {
    if (pages > 20)
      throw new Error('the tour still offers "next" after 20 pages');
    await next.first().click();
    await expect(next.or(done).first(), `tour page ${pages + 1}`).toBeVisible();
  }
  await done.first().click();
  await expect(next.or(done), 'the tour after "done"').toHaveCount(0);
}, {tier: 'ui', description: '"next" on every page of the guided tour, then "done" — the tour closes'});

export const stepListedTimes = Then('the tutorial step {string} should be listed {int} times', async (page: Page, instruction: string, times: number) => {
  const entries = await stepEntry(page, instruction);
  await expect.poll(() => entries.count(), {message: `entries "${instruction}"`}).toBe(times);
}, {description: 'for an instruction a tutorial repeats: its Nth entry is on the list — the tutorial has prepared that step'});

export const entityTypeExists = Then('the entity type {string} should exist', async (page: Page, type: string) => {
  await expect.poll(() => page.evaluate(async (type) => (await grok.dapi.entityTypes.list()).some((t: any) => t.name === type), type),
    {message: `the "${type}" entity type on the server`}).toBe(true);
}, {tier: 'api', description: 'the entity type is saved on the server'});

export const stickySchemaExists = Then('the Sticky Meta schema {string} should exist', async (page: Page, schema: string) => {
  await expect.poll(() => page.evaluate(async (schema) => (await grok.dapi.stickyMeta.getSchemas()).some((s: any) => s.name === schema), schema),
    {message: `the "${schema}" schema on the server`}).toBe(true);
}, {tier: 'api', description: 'the schema is saved on the server'});

/** What other packages add to the Tutorials view, read as the app reads it at init (`tutorialsInit`): a track
 * function's track, and a tutorial function's track (its `track` option, else its package's friendly name). */
const registeredByPackages = (page: Page): Promise<{tracks: string[]; tutorials: number}> => page.evaluate(() => {
  const tracks = new Set<string>();
  for (const f of DG.Func.find({tags: ['track']}))
    tracks.add(String(f.options['name']));
  const tutorials = DG.Func.find({tags: ['tutorial']});
  for (const f of tutorials)
    tracks.add(String(f.options['track'] ?? f.package.friendlyName));
  return {tracks: Array.from(tracks), tutorials: tutorials.length};
});

const shownInView = (page: Page, selector: string): Promise<string[]> => page.evaluate((s) =>
  Array.from(document.querySelectorAll(s)).filter((e) => (e as HTMLElement).offsetParent !== null)
    .map((e) => (e.closest('[data-name]') as HTMLElement | null)?.getAttribute('data-name') ?? '').sort(), selector);

export const tracksShown = Then('the Tutorials view should show the tracks {string} and every track another package registers',
  async (page: Page, list: string) => {
    const builtIn = list.split(',').map((s) => s.trim()).filter(Boolean);
    const {tracks} = await registeredByPackages(page);
    const expected = Array.from(new Set([...builtIn, ...tracks])).sort();
    await expect.poll(() => shownInView(page, '.tutorials-track[data-name]'),
      {message: `the tracks of the Tutorials view (built in: ${builtIn.join(', ')}; registered by packages: ${tracks.join(', ') || 'none'})`})
      .toEqual(expected);
  }, {description: 'the visible tracks are exactly the built-in ones named and the tracks the stand\'s packages register (track and tutorial functions), so a package installed on the stand changes no claim'});

export const cardsShown = Then('the Tutorials view should show {int} built-in tutorial cards and a card for every tutorial another package registers',
  async (page: Page, builtIn: number) => {
    const {tutorials} = await registeredByPackages(page);
    await expect.poll(async () => (await shownInView(page, '.tutorials-card[role="button"]')).length,
      {message: `the tutorial cards of the Tutorials view (${builtIn} built in, ${tutorials} registered by packages)`})
      .toBe(builtIn + tutorials);
  }, {description: 'the visible cards are the built-in tutorials counted and one per tutorial function of the stand\'s packages'});

export const cliffMoleculeIsCurrent = Then('{element} should show the current row', async (page: Page, target: ElementRef) => {
  const label = await (await locate(page, target)).getAttribute('aria-label') ?? '';
  const row = Number(/ of row (\d+)$/.exec(label)?.[1] ?? 0);
  if (row === 0)
    throw new Error(`${target.phrase} names no row: its label is "${label}"`);
  await expect.poll(() => page.evaluate(() => grok.shell.t?.currentRowIdx ?? -1), {message: `the current row (${target.phrase} is row ${row})`})
    .toBe(row - 1);
}, {description: 'an element named by its row ("molecule of row 12", numbered as the grid numbers rows) shows the table\'s current row'});
