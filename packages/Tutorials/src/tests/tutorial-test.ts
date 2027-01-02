import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import { before, category, test, assure, expect, waitUntil } from '@datagrok-libraries/test/src/test';
import { Tutorial } from '@datagrok-libraries/tutorials/src/tutorial';
import { Track } from '@datagrok-libraries/tutorials/src/track';
import { TutorialRunner, TutorialSubstitute } from '../tutorial-runner';
import { describeElements } from '../tracks/compute/tutorials/utils';
import { chem } from '../tracks/chem';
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

/** Its only step ends at once, or waits until the tutorial is closed. */
class OneStepTutorial extends Tutorial {
  description = '';
  icon = '';
  steps = 1;
  waits = false;

  constructor(readonly name: string, public demoTable: string = '') {
    super();
  }

  protected async _run(): Promise<void> {
    await this.action('The only step', this.waits ? new Promise<void>(() => {}) : Promise.resolve());
  }
}

const failure = (t: Tutorial) => t.root.querySelector('.tutorials-failure');

/** What the app keeps in a track for a tutorial of another package. */
function substituteFor(tutorial: Tutorial, loading?: Promise<void>): TutorialSubstitute {
  const name = `test${tutorial.name.replace(/\W/g, '')}`;
  grok.functions.register({signature: `object ${name}()`, isAsync: true, run: async () => {
    await loading;
    return tutorial;
  }});
  return new TutorialSubstitute(tutorial.name, '', '', DG.Func.find({name})[0]);
}

const bar = () => document.querySelector<HTMLElement>('.tutorials-bar');
const atStep = (step: string) => waitUntil(() => bar()?.textContent?.includes(step) === true, `"${step}" did not start`, 10000);
const isCompleted = (t: Tutorial) => {
  const record = grok.userSettings.getValue(Tutorial.DATA_STORAGE_KEY, t.name);
  return record != null && JSON.parse(record).isCompleted;
};
const forget = (...tutorials: Tutorial[]) =>
  tutorials.forEach((t) => grok.userSettings.delete(Tutorial.DATA_STORAGE_KEY, t.name));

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

  test('Closing a tutorial mid-step stops it', async () => {
    const closing = new ClosedMidStepTutorial();
    new Track('Closing track', [closing], '');
    const run = closing.start();
    await waitUntil(() => closing.root.querySelector('.grok-tutorial-entry[aria-current="step"]') != null,
      'The first step did not show', 10000);
    closing.close();
    await run;
    expect(closing.ranPastClosedStep, false);
  });

  test('Closing a completed tutorial midway keeps it completed', async () => {
    const t = new OneStepTutorial('Test: taken again');
    new Track('Test track', [t], '');
    try {
      await TutorialRunner.run(t);
      t.close();
      t.waits = true;
      const again = TutorialRunner.run(t);
      await atStep('The only step');
      t.close();
      await again;
      expect(isCompleted(t), true);
    } finally {
      forget(t);
    }
  });

  test('The introduction is shown again when a tutorial is started again', async () => {
    const t = new class extends OneStepTutorial {
      protected async _run(): Promise<void> {
        this.describe('Test: introduction');
        this.title('Test: section', true);
        await super._run();
      }
    }('Test: introduction');
    t.waits = true;
    new Track('Test track', [t], '');
    for (let i = 0; i < 2; i++) {
      const run = TutorialRunner.run(t);
      await atStep('The only step');
      const shown = t.root.textContent!.includes('Test: introduction');
      t.close();
      await run;
      expect(shown, true);
    }
  });

  test('Closing a tutorial leaves the table of the same name that the user opened', async () => {
    const t = new OneStepTutorial('Test: own table', 'demog.csv');
    new Track('Test track', [t], '');
    t.waits = true;
    const run = TutorialRunner.run(t);
    await atStep('The only step');
    const name = t.t!.name;
    grok.shell.closeTable(t.t!);
    const own = await grok.data.getDemoTable('demog.csv');
    const view = grok.shell.addTableView(own);
    try {
      expect(own.name, name);
      t.close();
      await run;
      expect(Array.from(grok.shell.tableViews).some((v) => v.dataFrame.dart === own.dart), true);
    } finally {
      t.close();
      view.close();
    }
  });

  test('A failed tutorial offers Restart', async () => {
    const t = new OneStepTutorial('Test: failed');
    new Track('Test track', [t], '');
    const action = t.action;
    t.action = async () => {throw new Error('Test: the step broke');};
    try {
      await TutorialRunner.run(t);
      const restart = Array.from(document.querySelectorAll<HTMLElement>('.tutorials-failure button'))
        .find((b) => b.textContent === 'Restart');
      expect(restart != null, true, 'the message is not in the document');
      t.action = action;
      restart!.click();
      await waitUntil(() => isCompleted(t), 'Restart did not run the tutorial', 10000);
    } finally {
      t.close();
      forget(t);
    }
    expect(bar() == null && !t.root.isConnected, true);
  });

  test('A tutorial closed while its body loads a table leaves none', async () => {
    const t = new OneStepTutorial('Test: closed while loading');
    new Track('Test track', [t], '');
    t.action = async () => {
      const loading = grok.data.getDemoTable('demog.csv');
      t.close();
      t.t = await loading;
      grok.shell.addTableView(t.t);
    };
    await TutorialRunner.run(t);
    expect(Array.from(grok.shell.tables).some((df) => df.dart === t.t!.dart), false);
  });

  test('A finished tutorial of another package can be closed', async () => {
    const t = new OneStepTutorial('Test: other package');
    const substitute = substituteFor(t);
    new Track('Test track', [substitute], '');
    try {
      await TutorialRunner.run(substitute);
      bar()!.querySelector<HTMLElement>('button .fa-times-circle')!.closest('button')!.click();
      expect(bar() == null, true);
    } finally {
      bar()?.remove();
      forget(t);
    }
  });

  test('The next tutorial runs when it is of another package', async () => {
    const t = new OneStepTutorial('Test: before');
    const next = new OneStepTutorial('Test: next of other package');
    next.waits = true;
    new Track('Test track', [t, substituteFor(next)], '');
    forget(t, next);
    try {
      await TutorialRunner.run(t);
      Array.from(bar()!.querySelectorAll('button')).find((b) => b.textContent === 'Start')!.click();
      await atStep('The only step');
      expect(bar()!.textContent!.includes(next.name), true);
      expect(isCompleted(next), false);
    } finally {
      next.close();
      forget(t, next);
    }
  });

  test('A tutorial of another package that loads late gives way to one started after it', async () => {
    const late = new OneStepTutorial('Test: late');
    const t = new OneStepTutorial('Test: started after it');
    late.waits = t.waits = true;
    let load = () => {};
    const substitute = substituteFor(late, new Promise<void>((resolve) => load = resolve));
    new Track('Test track', [substitute, t], '');
    const lateRun = TutorialRunner.run(substitute);
    const run = TutorialRunner.run(t);
    try {
      await atStep('The only step');
      load();
      const bars = () => document.querySelectorAll('.tutorials-bar').length;
      await Promise.race([lateRun, waitUntil(() => bars() > 1, 'The late tutorial neither ran nor gave way', 10000)]);
      expect(bars(), 1);
      expect(t.closed, false);
    } finally {
      late.close();
      t.close();
      await run;
    }
  });

  test('A finished tutorial docked without the bar makes room for the next one', async () => {
    const [first, second] = ['Test: docked', 'Test: docked next'].map((name) => new OneStepTutorial(name));
    new Track('Test track', [first, second], '');
    try {
      for (const t of [first, second]) {
        grok.shell.dockManager.dock(t.root, DG.DOCK_TYPE.LEFT, null, t.name, 0.25);
        await t.start();
      }
      expect(first.root.isConnected, false);
      expect(second.root.isConnected, true);
    } finally {
      first.close();
      second.close();
      forget(first, second);
    }
    expect(second.root.isConnected, false);
  });

  test('CANCEL in a dialog is not taken for OK', async () => {
    let dialog!: DG.Dialog;
    const t = new class extends OneStepTutorial {
      protected async _run(): Promise<void> {
        dialog = DG.Dialog.create('Test: cancelled').onOK(() => {}).show();
        await this.dialogOkAction(dialog, 'Confirm');
      }
    }('Test: cancel');
    new Track('Test track', [t], '');
    const run = TutorialRunner.run(t);
    try {
      await atStep('Confirm');
      const cancelled = dialog;
      cancelled.getButton('CANCEL').click();
      await run;
      expect(failure(t) != null, true);
      expect(isCompleted(t), false);
      failure(t)!.querySelector('button')!.click();
      await waitUntil(() => dialog !== cancelled, 'Restart did not run the tutorial', 10000);
      await atStep('Confirm');
      dialog.getButton('OK').click();
      await waitUntil(() => isCompleted(t), 'OK did not complete the step', 10000);
    } finally {
      dialog?.close();
      t.close();
      forget(t);
    }
  });

  test('A step that opens a view returns the one the learner opened', async () => {
    const earlier = grok.shell.addTableView(DG.DataFrame.fromCsv('a\n1'));
    const other = grok.shell.addView(DG.View.create());
    let returned: DG.View | null = null;
    const t = new class extends OneStepTutorial {
      protected async _run(): Promise<void> {
        returned = await this.openViewByType('Open a table', DG.VIEW_TYPE.TABLE_VIEW);
      }
    }('Test: view');
    new Track('Test track', [t], '');
    const run = TutorialRunner.run(t);
    let opened: DG.TableView | null = null;
    try {
      await atStep('Open a table');
      opened = grok.shell.addTableView(DG.DataFrame.fromCsv('b\n1'));
      await run;
      expect(returned!.root === opened.root, true);
    } finally {
      t.close();
      forget(t);
      opened?.close();
      other.close();
      earlier.close();
    }
  });

  test('Closing a tutorial removes the tour of its elements', async () => {
    const view = grok.shell.addView(DG.View.create());
    const t = new class extends OneStepTutorial {
      protected async _run(): Promise<void> {
        describeElements([view.root], ['Test: tour'], this);
        await super._run();
      }
    }('Test: tour');
    t.waits = true;
    new Track('Test track', [t], '');
    const popup = () => document.querySelector('.ui-hint-popup');
    const run = TutorialRunner.run(t);
    try {
      await atStep('The only step');
      expect(popup() != null, true);
      t.close();
      await run;
      expect(popup() == null, true);
    } finally {
      t.close();
      popup()?.remove();
      view.close();
    }
  });
});
