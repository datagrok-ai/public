import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import { before, category, test, assure, expect, waitUntil } from '@datagrok-libraries/test/src/test';
import { Tutorial } from '@datagrok-libraries/tutorials/src/tutorial';
import { Track } from '@datagrok-libraries/tutorials/src/track';
import { chem } from '../tracks/chem';
import { eda } from '../tracks/eda';
import { _package } from '../package';


class TestTutorial extends Tutorial {
  name = 'Test tutorial';
  description = 'Test description';
  icon = '';
  steps = 1;

  protected _run(): Promise<void> {
    throw new Error('Method "_run" not implemented.');
  }
}

/** Skips the steps of a chem tutorial up to [step], closing the Context Panel when [closeAt] is current, and
 * checks that [step] starts and waits for the learner instead of failing the tutorial. */
async function reachStepWithContextPanelClosed(name: string, closeAt: string, step: string): Promise<void> {
  // the test bundle does not initialize package.ts' _package, which the tutorials load their tables from
  const ownWebRoot = _package.dart == null;
  if (ownWebRoot) {
    const webRoot = DG.Func.find({package: 'Tutorials', name: 'demoApp'})[0].package.webRoot;
    _package.webRoot = webRoot.endsWith('/') ? webRoot : `${webRoot}/`;
  }
  const tutorial = chem.tutorials.find((t) => t.name === name)!;
  const entry = (label: string) => tutorial.root.querySelector(`.grok-tutorial-entry[aria-label="${label}"]`);
  const failed = () => tutorial.root.textContent!.includes('This tutorial can\'t continue');
  const current = () => tutorial.root.querySelector('.grok-tutorial-entry[aria-current="step"]')
    ?.getAttribute('aria-label');
  // a run closed midway still records the tutorial as not completed: the account's record goes back
  const status = await grok.userSettings.getValue(Tutorial.DATA_STORAGE_KEY, tutorial.name);
  const skipDelay = Tutorial.SKIP_DELAY_MS;
  Tutorial.SKIP_DELAY_MS = 0;
  const run = tutorial.start();
  try {
    // each check skips the current step, until [step] starts or the tutorial fails
    await waitUntil(() => {
      if (entry(step) != null || failed())
        return true;
      if (entry(closeAt)?.getAttribute('aria-current') === 'step')
        grok.shell.windows.showContextPanel = false;
      (tutorial.root.querySelector('.grok-tutorial-entry[aria-current="step"] .fa-step-forward') as HTMLElement | null)
        ?.click();
      return false;
    }, () => `"${name}" did not reach "${step}", stopped at "${current()}"`, 90000, 100);
    expect(failed(), false, `"${name}" failed at "${current()}"`);
    expect(entry(step)!.getAttribute('aria-current'), 'step');
    expect(grok.shell.windows.showContextPanel, true);
  } finally {
    Tutorial.SKIP_DELAY_MS = skipDelay;
    tutorial.close();
    await run.catch(() => {});
    if (status == null)
      await grok.userSettings.delete(Tutorial.DATA_STORAGE_KEY, tutorial.name);
    else
      await grok.userSettings.add(Tutorial.DATA_STORAGE_KEY, tutorial.name, status);
    if (ownWebRoot)
      _package.webRoot = undefined as unknown as string;
    grok.shell.windows.showContextPanel = true;
    grok.shell.closeAll();
  }
  expect(tutorial.root.isConnected, false, 'the tutorial\'s steps are left in the document');
  expect(Array.from(document.querySelectorAll('.tutorials-bar-title')).some((t) => t.textContent === name), false,
    'the tutorial\'s bar is left in the document');
}

/** Waits on a dialog that never opens, so the only way out of its step is closing the tutorial. */
class ClosedMidStepTutorial extends Tutorial {
  name = 'Closed mid-step tutorial';
  description = 'Test description';
  icon = '';
  steps = 2;
  demoTable = '';
  ranPastClosedStep = false;

  protected async _run(): Promise<void> {
    const dlg = await this.openDialog('Open the dialog', 'A dialog that never opens');
    this.ranPastClosedStep = true;
    await this.dlgInputAction(dlg, 'Set "Name" to "x"', 'Name', 'x');
  }
}

category('Tutorials', () => {
  const tutorial = new TestTutorial();
  const track = new Track('Test track', [tutorial], 'test-track-url');

  test('Create a track', async () => {
    expect(track.name, 'Test track');
    expect(track.helpUrl, 'test-track-url');
    expect(track.tutorials.length, 1);
    expect(track.tutorials[0].name, tutorial.name);
  });

  test('Run a tutorial', async () => {
    try {
      await tutorial.start();
    } catch (e) {
      expect(e instanceof Error ? e.message : e, 'Method "_run" not implemented.');
    }
  });

  test('Activity Cliffs: clicking a cliff line works with the Context Panel closed', async () => {
    await reachStepWithContextPanelClosed('Activity Cliffs', 'Hover over the green line to see the pair of molecules',
      'Click on the green line connecting that molecule pair');
  }, {timeout: 120000});

  test('Closing the Viewers tutorial at the search step removes its hint', async () => {
    const tutorial = eda.tutorials.find((t) => t.name === 'Viewers')!;
    const step = 'Type "Sunburst" in the search box';
    const current = () => tutorial.root.querySelector('.grok-tutorial-entry[aria-current="step"]')
      ?.getAttribute('aria-label');
    const status = await grok.userSettings.getValue(Tutorial.DATA_STORAGE_KEY, tutorial.name);
    const skipDelay = Tutorial.SKIP_DELAY_MS;
    Tutorial.SKIP_DELAY_MS = 0;
    const run = tutorial.start();
    try {
      // each check skips the current step, which opens the viewer gallery, until the search step is up
      await waitUntil(() => {
        if (current() === step)
          return true;
        tutorial.root.querySelector<HTMLElement>('.grok-tutorial-entry[aria-current="step"] .fa-step-forward')
          ?.click();
        return false;
      }, () => `"${tutorial.name}" did not reach "${step}", stopped at "${current()}"`, 30000, 100);
      // the step's own hint, by its text: another one left on screen is not what this checks
      const searchHint = () => Array.from(document.querySelectorAll('.ui-hint-popup'))
        .find((h) => h.textContent!.includes('Type Sunburst here'));
      await waitUntil(() => searchHint() != null, 'The search box hint did not show');
      const hint = searchHint()!;
      // the gallery stays open: its own closing would take the hint with it
      tutorial.close();
      await run;
      expect(hint.isConnected, false, 'the search box hint is left in the document');
    } finally {
      Tutorial.SKIP_DELAY_MS = skipDelay;
      if (!tutorial.closed)
        tutorial.close();
      await run.catch(() => {});
      DG.Dialog.getOpenDialogs().forEach((dlg) => dlg.close());
      if (status == null)
        await grok.userSettings.delete(Tutorial.DATA_STORAGE_KEY, tutorial.name);
      else
        await grok.userSettings.add(Tutorial.DATA_STORAGE_KEY, tutorial.name, status);
      grok.shell.closeAll();
    }
  }, {timeout: 60000});

  test('Closing a tutorial mid-step stops it', async () => {
    const closing = new ClosedMidStepTutorial();
    new Track('Closing track', [closing], '');
    try {
      const run = closing.start();
      await waitUntil(() => closing.root.querySelector('.grok-tutorial-entry[aria-current="step"]') != null,
        'The first step did not show', 10000);
      closing.close();
      await run;
      expect(closing.ranPastClosedStep, false);
    } finally {
      // a closed run still records the tutorial as not completed
      await grok.userSettings.delete(Tutorial.DATA_STORAGE_KEY, closing.name);
    }
  });
});
