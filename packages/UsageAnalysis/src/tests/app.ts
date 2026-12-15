import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import {before, after, category, test, expect, waitUntil, settled} from '@datagrok-libraries/test/src/test';
import {ViewHandler} from '../view-handler';
import {PackagesView} from '../tabs/packages';
import {Filter} from '../tabs/ua';
import {UaQueryViewer} from '../viewers/abstract/ua-query-viewer';


async function loadedChart(handler: ViewHandler, tab: string, name: string): Promise<DG.Viewer> {
  let v: UaQueryViewer | undefined;
  await waitUntil(() => {
    v = handler.getCurrentView().viewers.find((x) => x.name === name);
    return handler.getCurrentView().name === tab && v?.viewer != null &&
      Object.keys(v.viewer.getWidgetStatus().hitAreas).some((k) => k.startsWith('bar '));
  }, `"${name}" on ${tab} drew no bars`, 30000);
  return v!.viewer!;
}

function clickChart(viewer: DG.Viewer, bar: string | null): void {
  const areas = viewer.getWidgetStatus().hitAreas;
  const canvas = viewer.root.querySelector('canvas')!;
  const r = canvas.getBoundingClientRect();
  let x: number;
  let y: number;
  if (bar != null)
    [x, y] = [areas[bar].x + areas[bar].width / 2, areas[bar].y + areas[bar].height / 2];
  else {
    const bars = Object.entries(areas).filter(([k]) => k.startsWith('bar ')).map(([, a]) => a);
    [x, y] = [r.width - 2, r.height - 2];
    expect(bars.every((a) => x < a.x || x > a.x + a.width || y < a.y || y > a.y + a.height), true,
      'the corner of the chart is covered by a bar');
  }
  canvas.dispatchEvent(new MouseEvent('click', {bubbles: true, button: 0, clientX: r.left + x, clientY: r.top + y}));
}

const firstBar = (viewer: DG.Viewer): string =>
  Object.keys(viewer.getWidgetStatus().hitAreas).find((k) => k.startsWith('bar '))!;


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

  test('Overview: a bar click narrows the other chart, a click on empty space restores it', async () => {
    handler.changeTab('Overview');
    const packages = await loadedChart(handler, 'Overview', 'PackageStats');
    const users = await loadedChart(handler, 'Overview', 'UserStats');
    const shows = (v: DG.Viewer, rowSource: string, title: string) =>
      v.props.rowSource === rowSource && v.props.title === title;
    const pkg = firstBar(packages);
    const usersOfPackage = `Users activity in ${pkg.substring(4)} package`;
    grok.shell.o = null;
    clickChart(packages, pkg);
    await waitUntil(() => shows(users, DG.RowSet.Filtered, usersOfPackage),
      `a click on ${pkg} did not narrow Users activity: ${users.props.title}`, 10000);
    await waitUntil(() => grok.shell.o instanceof HTMLElement && grok.shell.o.textContent!.includes('Total'),
      'the Context Panel does not show the selection summary', 10000);

    await settled(users);
    const user = firstBar(users);
    clickChart(users, user);
    await waitUntil(() => shows(packages, DG.RowSet.Filtered, `Package used by ${user.substring(4)}`),
      `a click on ${user} did not narrow the packages: ${packages.props.title}`, 10000);
    expect(shows(users, DG.RowSet.Filtered, usersOfPackage), true,
      `the click on ${user} also reset Users activity: ${users.props.title}`);

    clickChart(packages, null);
    await waitUntil(() => shows(users, DG.RowSet.All, 'Users activity'),
      `a click on empty space did not restore Users activity: ${users.props.title}`, 10000);
    clickChart(packages, null);
    await waitUntil(() => shows(packages, DG.RowSet.All, 'Packages unique users'),
      `a second click on empty space did not restore the packages: ${packages.props.title}`, 10000);
    expect(packages.dataFrame.filter.trueCount, packages.dataFrame.rowCount, 'the filter was not cleared');
  });

  test('Projects: a bar selects the project in the other viewers', async () => {
    handler.changeTab('Projects');
    const bars = await loadedChart(handler, 'Projects', 'Unique Users Per Project');
    const view = handler.getCurrentView();
    const others = ['Projects Usage', 'Daily Project Access'].map((n) => view.viewers.find((v) => v.name === n)!);
    await waitUntil(() => others.every((v) => v.viewer != null), 'the Projects viewers did not load', 30000);
    const bar = firstBar(bars);
    const project = bar.substring(4);
    clickChart(bars, bar);
    for (const v of others) {
      const df = v.viewer!.dataFrame;
      const col = df.getCol('project_name');
      await waitUntil(() => df.selection.anyTrue &&
        df.selection.getSelectedIndexes().every((i) => col.get(i) === project),
      `${v.name} did not select ${project}`, 10000);
    }
  });

  test('Errors: a bar filters the errors to its signature, a second click clears the filter', async () => {
    handler.changeTab('Errors');
    const top = await loadedChart(handler, 'Errors', 'Top Errors');
    const view = handler.getCurrentView();
    const errors = view.viewers.find((v) => v.name === 'Event Errors')!;
    await waitUntil(() => errors.viewer != null, 'Event Errors did not load', 30000);
    const df = errors.viewer!.dataFrame;
    // the issue's error is not the top one: a bar below the first one shows the filter is by signature, not position
    const bars = Object.keys(top.getWidgetStatus().hitAreas).filter((k) => k.startsWith('bar '));
    const bar = bars[1] ?? bars[0];
    const t = top.dataFrame;
    const signatures = new Set([...Array(t.rowCount).keys()].filter((i) => t.get('error', i) === bar.substring(4))
      .map((i) => t.get('signature', i)));
    const matching = [...Array(df.rowCount).keys()]
      .filter((i) => signatures.has(df.get('error_stack_trace_hash', i) ?? '')).length;
    clickChart(top, bar);
    await waitUntil(() => df.filter.trueCount === matching, `a click on ${bar} did not filter the errors`, 10000);
    clickChart(top, bar);
    await waitUntil(() => df.filter.trueCount === df.rowCount, 'a second click did not clear the filter', 10000);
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
