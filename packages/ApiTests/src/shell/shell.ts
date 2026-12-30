import { before, category, expect, expectArray, expectExceptionAsync, test, waitUntil }
  from '@datagrok-libraries/test/src/test';
import * as grok from 'datagrok-api/grok';
// import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';

category('Shell', () => {
  const nodeSkip = typeof process !== 'undefined' ? 'NodeJS environment' : undefined;
  let demog: DG.DataFrame;

  before(async () => {
    demog = grok.data.demo.demog();
  });
  test('addTableView', async () => {
    const v = grok.shell.addTableView(demog);
    expect(grok.shell.v, v);
    expect(grok.shell.v instanceof DG.TableView, true);
    expect((grok.shell.v as DG.TableView).dataFrame, demog);
    expect(grok.shell.t, v.dataFrame);
    v.close();
    expect(grok.shell.v != v, true);
  }, {skipReason: nodeSkip});

  test('a view made with View.create is the one the shell gives back', async () => {
    const view = DG.View.create();
    const removed: DG.View[] = [];
    const sub = grok.events.onViewRemoved.subscribe((v) => removed.push(v));
    try {
      grok.shell.addView(view);
      expect(grok.shell.v === view, true);
      view.close();
      expect(removed.includes(view), true);
    }
    finally {
      sub.unsubscribe();
    }
  }, {skipReason: nodeSkip});

  test('closing a view cancels its subs after onViewRemoved', async () => {
    const view = grok.shell.addTableView(grok.data.demo.demog(10));
    const viewer = view.scatterPlot();
    const seen: string[] = [];
    for (const [name, subs] of [['view', view.subs], ['viewer', viewer.subs]] as const)
      subs.push(grok.events.onCustomEvent('api-tests-ping').subscribe(() => seen.push(name)));
    view.subs.push(grok.events.onViewRemoved.subscribe((v) => {
      if (v === view)
        seen.push('removed');
    }));
    grok.events.fireCustomEvent('api-tests-ping', {});
    expect(seen.join(), 'view,viewer');
    view.close();
    grok.events.fireCustomEvent('api-tests-ping', {});
    expect(seen.join(), 'view,viewer,removed');
  }, {skipReason: nodeSkip});

  test('a JS viewer added by type keeps the subs of its constructor until the close', async () => {
    let pings = 0;
    class PingViewer extends DG.JsViewer {
      constructor() {
        super();
        this.subs.push(grok.events.onCustomEvent('api-tests-ping').subscribe(() => pings++));
      }
    }
    grok.shell.registerViewer('ApiTestsPingViewer', '', () => new PingViewer());
    const view = grok.shell.addTableView(grok.data.demo.demog(10));
    view.addViewer('ApiTestsPingViewer');
    grok.events.fireCustomEvent('api-tests-ping', {});
    expect(pings, 1);
    view.close();
    grok.events.fireCustomEvent('api-tests-ping', {});
    expect(pings, 1);
  }, {skipReason: nodeSkip});

  test('tables lists two tables with one name', async () => {
    const tables = [3, 5].map((n) => grok.shell.addTable(grok.data.demo.demog(n)));
    try {
      tables.forEach((t) => t.name = 'api-tests-same-name');
      expect(tables.every((t) => grok.shell.tables.includes(t)), true);
    }
    finally {
      tables.forEach((t) => grok.shell.closeTable(t));
    }
  }, {skipReason: nodeSkip});

  test('autostartsCompleted', async () => {
    const p = grok.shell.autostartsCompleted;
    expect(p instanceof Promise, true);
    await p;
  }, {skipReason: nodeSkip});

  test('addView', async () => {
    let view = DG.View.create();
    const v = grok.shell.addView(view);
    //@ts-ignore
    expect(grok.shell.v?.id, v.id);
    v.close();
    //@ts-ignore
    expect(grok.shell.v?.id != view.id, true);
  }, {skipReason: nodeSkip});

  test('tables', async () => {
    grok.shell.closeAll();
    const t = grok.shell.addTable(grok.data.demo.demog(10));
    const t2 = grok.shell.addTable(grok.data.demo.demog(100));
    const t3 = grok.shell.addTable(grok.data.demo.demog(1000));
    expectArray(grok.shell.tables.map(e => e.name), [t.name, t2.name, t3.name]);
    grok.shell.closeTable(t);
    expect(grok.shell.tables.length, 2)
  }, {skipReason: nodeSkip});

  test('closeTable', async () => {
    grok.shell.closeAll();
    const t = grok.shell.addTableView(demog);
    grok.shell.closeTable(t.dataFrame);
    expect(grok.shell.tables.length, 0)
  }, {skipReason: nodeSkip});

  test('tableByName', async () => {
    grok.shell.closeAll();
    const t = grok.shell.addTableView(demog);
    expect(grok.shell.table(demog.name), t.dataFrame)
  }, {skipReason: nodeSkip});

  test('dockManager', async () => {
    grok.shell.closeAll();
    let v = ui.div([ui.span(["dock manager test"])], { classes: "dockManagerTest" });
    let docked = grok.shell.dockManager.dock(v);
    expect(grok.shell.dockManager.documentContainer !== undefined, true);
    expect(document.querySelector(".dockManagerTest"), v);
    grok.shell.dockManager.close(docked);
    expect(document.querySelector(".dockManagerTest"), null);
  }, {skipReason: nodeSkip});

  test('closeAll', async () => {
    grok.shell.addTableView(demog);
    grok.shell.addTable(grok.data.demo.demog(10));
    grok.shell.closeAll();
    const views = Array.from(grok.shell.views);
    expect(views.length == 0 || views.every((v) => v.name === 'Datagrok' || v.name === 'Home' || v.name == 'Test Manager'), true);
    expect(document.querySelector(".dockManagerTest"), null);
  }, {skipReason: nodeSkip});

  test('ViewBase rename after toDart-toJs conversion', async () => {
    const view = DG.toJs(DG.toDart(new DG.ViewBase())) as DG.ViewBase;
    const testName = 'TestViewName';
    view.name = testName;
    expect(view.name, testName);
  }, {skipReason: typeof process !== 'undefined' ? 'NodeJS environment' : undefined});

  test('getSetVar', async () => {
    let x  = { test: 'test1' };
    //@ts-ignore
    grok.shell.setVar('a', 'b');
    //@ts-ignore
    grok.shell.setVar('b', 2);
    grok.shell.setVar('c', x);
    expect('b', grok.shell.getVar('a'));
    expect(2, grok.shell.getVar('b'));
    //@ts-ignore
    expect(x?.test, grok.shell.getVar('c')?.test);
  });

  test('clearDirtyFlag', async () => {
    grok.shell.addTableView(grok.data.demo.demog(1000))
    await waitUntil(() => grok.shell.project.isDirty, 'The project did not become dirty');
    expect(grok.shell.project.isDirty, true);
    grok.shell.clearDirtyFlag();
    expect(grok.shell.project.isDirty, false);
  }, {skipReason: nodeSkip});

  test('createByType', async () => {
    const v = DG.View.createByType(DG.View.PACKAGES);
    expect(v.root instanceof HTMLElement, true);
    v.close();
    await expectExceptionAsync(async () => {
      DG.View.createByType('unknown-view-type');
    }, (e) => `${e?.message ?? e}`.includes('Unknown view type: unknown-view-type'));
  }, {skipReason: nodeSkip});

  test('createByTypeAsync', async () => {
    const v = await DG.View.createByTypeAsync(DG.View.PACKAGES);
    expect(v.root instanceof HTMLElement, true);
    v.close();
    await expectExceptionAsync(async () => {
      DG.View.createByType('App');
    }, (e) => `${e?.message ?? e}`.includes('created asynchronously'));
    await expectExceptionAsync(async () => {
      await DG.View.createByTypeAsync('App');
    }, (e) => `${e?.message ?? e}`.includes('The view has no application address'));
  }, {skipReason: nodeSkip});

  test('sideBar', async () => {
    grok.shell.sidebar.addPane('testSideBarElement', ()=>ui.div());
    let pane = document.querySelector('[name="testSideBarElement"]');
    expect(pane !== null, true);
    grok.shell.sidebar.clear();
    pane = document.querySelector('[name="testSideBarElement"]');
    expect(pane === null, true);
  }, {skipReason: nodeSkip});
}, { owner: 'aparamonov@datagrok.ai' });
