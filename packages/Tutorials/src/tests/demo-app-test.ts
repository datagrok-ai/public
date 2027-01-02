import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import {category, test, expect, before, waitUntil} from '@datagrok-libraries/test/src/test';
import {DemoScript} from '@datagrok-libraries/tutorials/src/demo-script';
import {DemoView} from '../demo-app/demo-app';
import {_package} from '../package';

const addView = () => grok.shell.addView(DG.View.create()) as DG.View;
const rootOf = (script: DemoScript): HTMLElement => script['_root'];
const marks = (script: DemoScript) => Array.from(rootOf(script).querySelectorAll('.grok-tutorial-entry > i'));
/** Runs the next step of the demo script to its end. */
async function runStep(script: DemoScript): Promise<void> {
  const done = () => marks(script).filter((m) => m.matches('.fa-check, .fa-times')).length;
  const before = done();
  rootOf(script).querySelector<HTMLElement>('.grok-tutorial-entry > .fa-play')!.click();
  await waitUntil(() => done() === before + 1, 'The step did not end', 10000);
}

category('Demo App', () => {
  before(async () => {
    // The test bundle does not initialize package.ts' _package, which DemoView reads card images from
    if (_package.dart == null)
      _package.webRoot = DG.Func.find({package: 'Tutorials', name: 'demoApp'})[0].package.webRoot;
  });

  test('Demo that leaves no current view does not throw', async () => {
    const demoView = new DemoView(false);
    const prev = grok.shell.addView(DG.View.create());
    prev.temp['demoApp'] = 'previousDemo';
    const func = {
      name: 'emptyDemo',
      description: '',
      options: {},
      package: {name: 'Tutorials'},
      // The demo leaves no current view: the shell reports none until the test ends
      apply: async () => Object.defineProperty(grok.shell, 'v', {get: () => null, configurable: true}),
    };
    try {
      let error: Error | null = null;
      try {
        await demoView.startDemoFunc(func, 'Test | Empty Demo');
      } catch (e: any) {
        error = e;
      }
      expect(error?.message ?? null, null);
      expect(demoView.currentView == null, true);
    } finally {
      delete (grok.shell as any).v;
      if (Array.from(grok.shell.views).includes(prev))
        prev.close();
    }
  });

  test('A demo script names the views it opens, not those of the user', async () => {
    const own = addView();
    const name = own.name;
    const current = addView();
    let opened!: DG.View;
    const script = new DemoScript('Test script', '')
      .step('Opens a view', async () => {opened = addView();})
      .step('Opens nothing', async () => {});
    try {
      await script.start();
      await runStep(script);
      expect(opened.name, 'Test script');
      grok.shell.v = own;
      await runStep(script);
      expect(own.name, name);
    } finally {
      script.cancelScript();
      opened?.close();
      current.close();
      own.close();
    }
  });

  test('A cancelled demo script closes its panel', async () => {
    const script = new DemoScript('Test script', '').step('Nothing', async () => {});
    const showToolbox = grok.shell.windows.showToolbox;
    // clients without core#3512 leave the content of the closed one of three tabs on the screen
    grok.shell.windows.showToolbox = false;
    try {
      await script.start();
      expect(rootOf(script).isConnected, true);
      script.cancelScript();
      expect(rootOf(script).isConnected, false);
    } finally {
      grok.shell.windows.showToolbox = showToolbox;
    }
  });

  test('Only the views of a running demo script are closed with it', async () => {
    let opened!: DG.View;
    let late!: DG.View;
    let finish!: () => void;
    const script = new DemoScript('Test script', '')
      .step('Opens a view', async () => {opened = addView();})
      .step('Ends after the script', () => new Promise<void>((resolve) => finish = resolve));
    try {
      await script.start();
      await runStep(script);
      expect(opened.temp['demoApp'], 'Test script');
      rootOf(script).querySelector<HTMLElement>('.grok-tutorial-entry > .fa-play')!.click();
      script.cancelScript();
      late = addView();
      finish();
      await DG.delay(0);
      expect(late.temp['demoApp'] == null, true);
    } finally {
      script.cancelScript();
      opened?.close();
      late?.close();
    }
  });

  test('A failed step of a demo script is not marked as done', async () => {
    const script = new DemoScript('Test script', '').step('Fails', async () => {throw new Error('Test: failed step');});
    try {
      await script.start();
      await runStep(script);
      expect(marks(script)[0].classList.contains('fa-times'), true);
    } finally {
      script.cancelScript();
    }
  });
});
