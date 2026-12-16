import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import {category, test, expect, before} from '@datagrok-libraries/test/src/test';
import {DemoView} from '../demo-app/demo-app';
import {_package} from '../package';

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
      apply: async () => grok.shell.closeAll(),
    };
    await demoView.startDemoFunc(func, 'Test | Empty Demo');
    expect(grok.shell.v == null, true);
    expect(demoView.currentView == null, true);
  });
});
