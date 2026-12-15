import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import {before, after, category, test, expect, waitUntil} from '@datagrok-libraries/test/src/test';
import {BehaviorSubject} from 'rxjs';
import {UaFilter} from '../filter';
import {UaToolbox} from '../ua-toolbox';
import {UaView} from '../tabs/ua';
import {OverviewView} from '../tabs/overview';
import {ProjectsView} from '../tabs/projects';
import {ErrorsView} from '../tabs/errors';


// The tabs run on these tables instead of the queries: what the bar charts do on a click does not depend on the database.
const queries: {[name: string]: () => DG.DataFrame} = {
  'UsageAnalysis:PackagesUsageOverview': () => DG.DataFrame.fromCsv(
    `package,user,count,time_start,time_end,pid,uid,ugid
DiffStudio,alice,30,2026-12-14T10:00:00,2026-12-14T11:00:00,p1,u1,g1
DiffStudio,bob,20,2026-12-14T10:00:00,2026-12-14T11:00:00,p1,u2,g2
Chem,alice,10,2026-12-14T12:00:00,2026-12-14T13:00:00,p2,u1,g1
Bio,carol,5,2026-12-14T12:00:00,2026-12-14T13:00:00,p3,u3,g3`),
  'UsageAnalysis:UniqueUsersOverview': () => DG.DataFrame.fromCsv('date,count\n2026-12-14,3'),
  'UsageAnalysis:AccessCountPerPeriodPerProject': () => DG.DataFrame.fromCsv(
    'period,project_name,access_count\n2026-12-14,Alpha,5\n2026-12-14,Beta,3\n2026-12-15,Gamma,1'),
  'UsageAnalysis:UniqueUsersPerProject': () => DG.DataFrame.fromCsv(
    'project_name,unique_users\nAlpha,5\nBeta,3\nGamma,1'),
  'UsageAnalysis:DailyProjectAccess': () => DG.DataFrame.fromCsv(
    'project_name,access_date,user_name\nAlpha,2026-12-14,alice\nBeta,2026-12-14,bob\nGamma,2026-12-15,carol'),
  'UsageAnalysis:EventErrors': () => DG.DataFrame.fromCsv(
    `id,event_time,user,error_message,is_reported,error_stack_trace_hash,incident_key
e1,2026-12-14T10:00:00,alice,Null check,false,s1,k1
e2,2026-12-14T10:05:00,bob,Null check,false,s1,k1
e3,2026-12-14T10:10:00,alice,Null check,false,s1,k1
e4,2026-12-14T11:00:00,carol,Range error,false,s2,k2
e5,2026-12-14T11:30:00,bob,Range error,false,s2,k2
e6,2026-12-14T12:00:00,alice,Timeout,false,s3,k3`),
  'UsageAnalysis:EventsSources': () => DG.DataFrame.fromCsv('source,time_start,count\nerror,2026-12-14T10:00:00,6'),
};

const metrics = {errors: {now: {count: 6}, top: [{message: 'Null check', signature: 's1', count: 3},
  {message: 'Range error', signature: 's2', count: 2}, {message: 'Timeout', signature: 's3', count: 1}],
bySource: {'client': 6}}};

async function openTab(view: UaView): Promise<UaView> {
  const filter = new UaFilter();
  view.setToolbox({filterStream: new BehaviorSubject(filter), getFilter: () => filter,
    rootAccordion: ui.accordion()} as unknown as UaToolbox);
  grok.shell.addView(view);
  await view.tryToInitViewers();
  return view;
}

async function chart(view: UaView, name: string): Promise<DG.Viewer> {
  await waitUntil(() => {
    const v = view.viewers.find((x) => x.name === name)?.viewer;
    return v != null && Object.keys(v.getWidgetStatus().hitAreas).some((k) => k.startsWith('bar '));
  }, `"${name}" drew no bars`, 10000);
  return view.viewers.find((x) => x.name === name)!.viewer!;
}

async function table(view: UaView, name: string): Promise<DG.DataFrame> {
  await waitUntil(() => view.viewers.find((x) => x.name === name)?.viewer != null, `"${name}" did not load`, 10000);
  return view.viewers.find((x) => x.name === name)!.viewer!.dataFrame;
}

/** Clicks the bar [bar] of [viewer], or the bottom right corner of the chart, clear of the bars, when [bar] is null. */
function click(viewer: DG.Viewer, bar: string | null): void {
  const areas = viewer.getWidgetStatus().hitAreas;
  const canvas = viewer.root.querySelector('canvas')!;
  const r = canvas.getBoundingClientRect();
  let [x, y] = [r.width - 2, r.height - 2];
  if (bar != null) {
    expect(areas[bar] != null, true, `no ${bar} in ${Object.keys(areas)}`);
    [x, y] = [areas[bar].x + areas[bar].width / 2, areas[bar].y + areas[bar].height / 2];
  }
  else {
    expect(Object.entries(areas).filter(([k]) => k.startsWith('bar '))
      .every(([, a]) => x < a.x || x > a.x + a.width || y < a.y || y > a.y + a.height), true, 'a bar covers the corner');
  }
  canvas.dispatchEvent(new MouseEvent('click', {bubbles: true, button: 0, clientX: r.left + x, clientY: r.top + y}));
}


category('Bar clicks', () => {
  let call: typeof grok.functions.call;
  let getMetrics: (options?: any) => Promise<DG.ServerMetrics>;

  before(async () => {
    call = grok.functions.call;
    grok.functions.call = (async (name: string, params?: object) =>
      queries[name] ? queries[name]() : call.call(grok.functions, name, params)) as typeof grok.functions.call;
    const admin = Object.getPrototypeOf(grok.dapi.admin);
    getMetrics = admin.getMetrics;
    admin.getMetrics = async () => metrics;
  });

  after(async () => {
    grok.functions.call = call;
    Object.getPrototypeOf(grok.dapi.admin).getMetrics = getMetrics;
    grok.shell.closeAll();
  });

  test('Overview: a bar click narrows the other chart, a click on empty space restores it', async () => {
    const view = await openTab(new OverviewView());
    const packages = await chart(view, 'PackageStats');
    const users = await chart(view, 'UserStats');
    const shows = (v: DG.Viewer, rowSource: string, title: string) =>
      v.props.rowSource === rowSource && v.props.title === title;
    grok.shell.o = null;

    click(packages, 'bar DiffStudio');
    await waitUntil(() => shows(users, DG.RowSet.Filtered, 'Users activity in DiffStudio package'),
      `a click on DiffStudio did not narrow Users activity: ${users.props.title}`, 5000);
    await waitUntil(() => grok.shell.o instanceof HTMLElement && grok.shell.o.textContent!.includes('Total'),
      'the Context Panel does not show the selection summary', 5000);

    click(users, 'bar alice');
    await waitUntil(() => shows(packages, DG.RowSet.Filtered, 'Package used by alice'),
      `a click on alice did not narrow the packages: ${packages.props.title}`, 5000);
    expect(shows(users, DG.RowSet.Filtered, 'Users activity in DiffStudio package'), true,
      `the click on alice also reset Users activity: ${users.props.title}`);

    // each click on empty space takes one narrowing back, the first one too
    click(packages, null);
    await waitUntil(() => shows(users, DG.RowSet.All, 'Users activity'),
      `a click on empty space did not restore Users activity: ${users.props.title}`, 5000);
    click(packages, null);
    await waitUntil(() => shows(packages, DG.RowSet.All, 'Packages unique users'),
      `a second click on empty space did not restore the packages: ${packages.props.title}`, 5000);
    expect(packages.dataFrame.filter.trueCount, packages.dataFrame.rowCount, 'the filter was not cleared');
  });

  test('Projects: a bar selects the project in the other viewers', async () => {
    const view = await openTab(new ProjectsView());
    const bars = await chart(view, 'Unique Users Per Project');
    const others = [await table(view, 'Projects Usage'), await table(view, 'Daily Project Access')];
    click(bars, 'bar Beta');
    for (const df of others) {
      const col = df.getCol('project_name');
      await waitUntil(() => df.selection.anyTrue && df.selection.getSelectedIndexes().every((i) => col.get(i) === 'Beta'),
        `a click on Beta did not select it in ${df.columns.names()}`, 5000);
    }
  });

  test('Errors: a bar filters the errors to its signature, a second click clears the filter', async () => {
    const view = await openTab(new ErrorsView());
    const top = await chart(view, 'Top Errors');
    const df = await table(view, 'Event Errors');
    const hash = df.getCol('error_stack_trace_hash');
    // not the first error: the filter goes by the clicked error, not by the grid's first row
    click(top, 'bar Range error');
    await waitUntil(() => df.filter.trueCount === 2 && df.filter.getSelectedIndexes().every((i) => hash.get(i) === 's2'),
      `a click on Range error did not filter the errors to its signature: ${df.filter.trueCount} rows`, 5000);
    click(top, 'bar Range error');
    await waitUntil(() => df.filter.trueCount === df.rowCount,
      `a second click on Range error did not clear the filter: ${df.filter.trueCount} rows`, 5000);
  });
});
