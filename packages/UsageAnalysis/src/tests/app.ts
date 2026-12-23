import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import {before, after, category, test, expect, waitUntil} from '@datagrok-libraries/test/src/test';
import {ViewHandler} from '../view-handler';
import {PackagesView} from '../tabs/packages';
import {Filter} from '../tabs/ua';
import {TestTrack} from '../test-track/app';


category('App', () => {
  let handler: ViewHandler;

  before(async () => {
    handler = new ViewHandler();
    grok.shell.addView(handler.view);
    await handler.init();
  });

  test('open', async () => {
    expect(handler.view != null, true, 'view not created');
    expect(handler.view.tabs != null, true, 'tabs not initialized');
  });

  const tabs = ['Overview', 'Packages', 'Functions', 'Events', 'Clicks', 'Log', 'System Activity', 'Errors', 'Projects'];

  for (const tab of tabs) {
    test(tab, async () => {
      handler.changeTab(tab);
      const view = handler.getCurrentView();
      expect(view.name === tab, true, `expected tab "${tab}", got "${view.name}"`);
      await waitUntil(() => view.root.children.length > 0, `"${tab}" failed to initialize`, 30000);
    });
  }

  test('Errors: top errors and their incident', async () => {
    const errors = (await grok.dapi.admin.getMetrics({date: 'this month', limit: 5, errorsBy: 'signature'})).errors;
    expect(errors.now.count >= errors.top.length, true);
    for (const e of errors.top)
      expect(typeof e.signature, 'string');
    const signature = errors.top[0]?.signature ?? '000000000000';
    const problem = await grok.dapi.admin.getProblem(`error-incident:${signature.substring(0, 12)}`);
    expect(problem === null || problem.kind === 'error-incident', true);
  });

  test('Log: the timeline of the current session', async () => {
    const session = (await grok.dapi.users.currentSession()).id;
    const rows = await grok.dapi.log.getTimeline({session, from: new Date(Date.now() - 3600000), to: new Date(), limit: 5});
    expect(Array.isArray(rows), true);
  });
  test('a project reopens the tab, its sub-view and the filters', async () => {
    // a tag filter is shown on the Functions tab only, so it is applied only once that tab is current
    const tag: string | undefined = (handler as any).toolbox?.tagsInput?.choices?._store?.choices?.[0]?.value;
    expect(typeof tag, 'string', 'the stand should offer a function tag to filter by');
    const reopened = new ViewHandler();
    reopened.view.loadStateMap({tab: 'Functions', rout: '/ExecutionTime', filters: {date: 'this month', tags: [tag!]}});
    expect(reopened.saveState()?.rout, '/ExecutionTime', 'a save while the app loads keeps the state it restores');
    grok.shell.addView(reopened.view);
    try {
      await reopened.init();
      await waitUntil(() => reopened.getCurrentView().name === 'Functions' && reopened.getCurrentView().rout === '/ExecutionTime',
        'the tab and its sub-view were not restored', 30000);
      const path = reopened.view.path;
      expect(path.includes('date=this%20month'), true, `the date filter was not applied: ${path}`);
      expect(path.includes('groups='), true, `the groups filter is not in the address: ${path}`);
      // Choices.js trims the value of a selected item
      expect(new URLSearchParams(path.split('?')[1] ?? '').get('tags'), tag!.trim().toLowerCase(),
        `the tag filter of the Functions tab was not applied: ${path}`);
    } finally {
      reopened.view.close();
    }
  });
  for (const [pane, tab] of [['Log events summary', 'Events'], ['Functions', 'Functions']]) {
    test(`Packages: Details of ${pane} opens ${tab} that was never opened`, async () => {
      const fresh = new ViewHandler();
      grok.shell.addView(fresh.view);
      let error: unknown = null;
      const onRejection = (e: PromiseRejectionEvent) => error = e.reason;
      window.addEventListener('unhandledrejection', onRejection);
      try {
        await fresh.init();
        const {uaToolbox, systemId} = fresh.getCurrentView();
        const user = DG.User.current();
        const now = Date.now();
        const filter: Filter = {time_start: Math.floor((now - 3600000) / 1000), time_end: Math.floor(now / 1000),
          groups: [user.group.id], users: [user.id], packages: [systemId]};
        const date = [new Date(now - 3600000), new Date(now)];
        const a = DG.Accordion.create();
        if (tab === 'Events')
          PackagesView.getLogsPane(a, filter, date, uaToolbox, 'Packages');
        else
          PackagesView.getFunctionsPane(a, filter, date, ['Core'], uaToolbox, 'Packages');
        grok.shell.o = ui.div([a.root]);
        await waitUntil(() => a.root.querySelector('.ua-details-button') != null, 'the Details button did not show', 30000);
        (a.root.querySelector('.ua-details-button') as HTMLElement).click();
        await waitUntil(() => error != null || fresh.getCurrentView().name === tab, `Details did not open ${tab}`, 30000);
        expect(error == null, true, `Details failed: ${error instanceof Error ? error.message : error}`);
        expect(uaToolbox.drilldown === fresh.getCurrentView(), true, `${tab} is not the drilldown`);
        expect(fresh.getCurrentView().viewers.every((v) => v.activated), true, `the ${tab} viewers were not loaded`);
      } finally {
        window.removeEventListener('unhandledrejection', onRejection);
        fresh.view.close();
      }
    });
  }
}, {clear: false, timeout: 60000});

category('Test Track', () => {
  test('report: clearing the current row keeps the selection sync', async () => {
    const testTrack = new TestTrack();
    const df = DG.DataFrame.fromObjects([{category: 'Charts', name: 'Scatter plot'}])!;
    df.currentRowIdx = 0;
    const view = grok.shell.addTableView(df);
    try {
      testTrack.tableViewReport = view;
      (testTrack as any).addOnReportSubscription();
      df.currentRowIdx = -1;
      // rxjs closes a subscription whose handler threw
      expect(testTrack.reportSelection?.closed, false, 'the report selection handler failed on a cleared current row');
    } finally {
      testTrack.reportSelection?.unsubscribe();
      testTrack.testTrackSelection?.unsubscribe();
      view.close();
    }
  });
});
