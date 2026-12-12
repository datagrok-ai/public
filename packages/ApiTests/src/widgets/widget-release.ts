import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {category, expect, test, waitUntil, settled} from '@datagrok-libraries/test/src/test';

/** Tracks ResizeObservers and document `copy` listeners until {@link restore}. What other code on the page makes
 * meanwhile is told apart by attribution: {@link during} names what a synchronous call made, {@link observing} the
 * observers watching an element inside given roots. */
function trackListeners() {
  const OrigRO = window.ResizeObserver;
  const observers = new Map<ResizeObserver, Set<Element>>();
  const copyListeners = new Set<unknown>();
  let made: Set<unknown> | null = null;
  window.ResizeObserver = class extends OrigRO {
    constructor(cb: ResizeObserverCallback) {
      super(cb);
      observers.set(this, new Set());
      made?.add(this);
    }

    observe(target: Element, options?: ResizeObserverOptions): void {
      observers.get(this)?.add(target);
      super.observe(target, options);
    }

    disconnect(): void {
      observers.delete(this);
      super.disconnect();
    }
  };
  const origAdd = EventTarget.prototype.addEventListener;
  const origRemove = EventTarget.prototype.removeEventListener;
  EventTarget.prototype.addEventListener = function(type: string, fn: any, o?: any) {
    if (this === document && type === 'copy') {
      copyListeners.add(fn);
      made?.add(fn);
    }
    return origAdd.call(this, type, fn, o);
  };
  EventTarget.prototype.removeEventListener = function(type: string, fn: any, o?: any) {
    if (this === document && type === 'copy')
      copyListeners.delete(fn);
    return origRemove.call(this, type, fn, o);
  };
  return {
    /** Runs [fn], adding the observers and copy listeners it makes to [into]. */
    during<T>(into: Set<unknown>, fn: () => T): T {
      made = into;
      try {
        return fn();
      } finally {
        made = null;
      }
    },
    /** How many of [made] are still connected or listening. */
    alive: (made: Set<unknown>) =>
      [...made].filter((x) => observers.has(x as ResizeObserver) || copyListeners.has(x)).length,
    /** Connected observers watching an element inside one of [roots]. */
    observing: (roots: Element[]) => [...observers.values()]
      .filter((targets) => [...targets].some((t) => roots.some((r) => r.contains(t)))).length,
    restore: () => {
      window.ResizeObserver = OrigRO;
      EventTarget.prototype.addEventListener = origAdd;
      EventTarget.prototype.removeEventListener = origRemove;
    },
  };
}

/** Waits until [now] reads [expected], then compares them, so a failure names what is left. */
async function expectReleased(now: () => {[k: string]: number}, expected: {[k: string]: number}): Promise<void> {
  const same = () => JSON.stringify(now()) === JSON.stringify(expected);
  const message = () => `expected ${JSON.stringify(expected)}, got ${JSON.stringify(now())}`;
  await waitUntil(same, message, 5000).catch(() => {});
  expect(JSON.stringify(now()), JSON.stringify(expected));
}

const registered = (roots: Element[]) => roots.filter((r) => DG.Widget.find(r) != null).length;

function rootOf(w: DG.Widget): Element | null {
  try {
    return w.root;
  } catch {
    return null;
  }
}

let viewerCounter = 0;

category('Widgets: release', () => {
  test('a JsViewer added by type and closed 20 times leaves nothing behind', async () => {
    class ReleaseProbeViewer extends DG.JsViewer {
      onTableAttached(): void {this.root.appendChild(ui.divText(`rows: ${this.dataFrame.rowCount}`));}
    }
    const name = `ReleaseProbeViewer${viewerCounter++}`;
    grok.shell.registerViewer(name, 'Release probe', () => new ReleaseProbeViewer());
    const live = () => DG.Widget.getAll().filter((w) => w instanceof ReleaseProbeViewer).length;
    const tracker = trackListeners();
    const tv = grok.shell.addTableView(grok.data.demo.demog(20));
    try {
      const open = tv.addViewer(name);
      expect(live(), 1, 'one open JsViewer is one widget');
      open.close();
      const made = new Set<unknown>();
      for (let i = 0; i < 20; i++)
        tracker.during(made, () => tv.addViewer(name).close());
      expect(made.size > 0, true, 'the viewers made observers and copy listeners');
      await expectReleased(() => ({viewers: live(), observersAndCopyListeners: tracker.alive(made)}),
        {viewers: 0, observersAndCopyListeners: 0});
    } finally {
      tracker.restore();
      tv.close();
    }
  });

  test('what a JsViewer constructor sets reaches the viewer the platform hosts', async () => {
    class ConstructorSetsViewer extends DG.JsViewer {
      constructor() {
        super();
        this.helpUrl = '/help/visualize/viewers/constructor-help.md';
        this.tags['constructor-tag'] = 'set in the constructor';
      }
    }
    const name = `ConstructorSetsViewer${viewerCounter++}`;
    grok.shell.registerViewer(name, 'Constructor sets', () => new ConstructorSetsViewer());
    const tv = grok.shell.addTableView(grok.data.demo.demog(20));
    try {
      const v = tv.addViewer(name);
      expect(v.helpUrl, '/help/visualize/viewers/constructor-help.md');
      expect(v.tags['constructor-tag'], 'set in the constructor');
      v.helpUrl = 'after-hosting.md';
      expect(v.tags['help.url'], 'after-hosting.md', 'the JS tags are the hosted viewer\'s');
    } finally {
      tv.close();
    }
  });

  test('20 GridCellWidgets made and detached leave nothing behind', async () => {
    const grid = DG.Grid.create(grok.data.demo.demog(20));
    const host = ui.div([], {style: {position: 'fixed', left: '0px', top: '0px', width: '220px'}});
    document.body.appendChild(host);
    const tracker = trackListeners();
    try {
      const made = new Set<unknown>();
      const roots: Element[] = [];
      for (let i = 0; i < 20; i++) {
        tracker.during(made, () => {
          const w = DG.GridCellWidget.fromGridCell(grid.cell('age', i), {width: 200, height: 40});
          host.appendChild(w.root);
          roots.push(w.root);
          w.detach();
          w.root.remove();
        });
      }
      expect(made.size > 0, true, 'the widgets made observers');
      await expectReleased(() => ({widgets: registered(roots), observers: tracker.alive(made)}),
        {widgets: 0, observers: 0});
    } finally {
      tracker.restore();
      host.remove();
      grid.detach();
    }
  }, {skipReason: 'detach' in DG.GridCellWidget.prototype ? undefined : 'datagrok-api without GridCellWidget.detach'});

  test('10 grids made in code and detached leave nothing behind', async () => {
    const df = grok.data.demo.demog(100);
    const host = ui.div([], {style: {position: 'fixed', left: '0px', top: '0px', width: '400px', height: '300px'}});
    document.body.appendChild(host);
    const tracker = trackListeners();
    try {
      const made = new Set<unknown>();
      const gridRoots: Element[] = [];
      const widgetRoots: Element[] = [];
      for (let i = 0; i < 10; i++) {
        const grid = tracker.during(made, () => {
          const g = DG.Grid.create(df);
          host.appendChild(g.root);
          return g;
        });
        await settled(grid);
        gridRoots.push(grid.root);
        const inGrid = (r: Element | null): r is Element => r != null && grid.root.contains(r);
        widgetRoots.push(...DG.Widget.getAll().map(rootOf).filter(inGrid));
        grid.detach();
        grid.root.remove();
      }
      expect(widgetRoots.length > gridRoots.length, true, 'the grids have widgets of their own (scroll bars)');
      await expectReleased(() => ({widgets: registered(widgetRoots), copyListenersAndObservers: tracker.alive(made),
        observersInGrids: tracker.observing(gridRoots)}),
      {widgets: 0, copyListenersAndObservers: 0, observersInGrids: 0});
    } finally {
      tracker.restore();
      host.remove();
    }
  });

  test('close() on a grid made in code does not throw and releases it', async () => {
    const host = ui.div([], {style: {position: 'fixed', left: '0px', top: '0px', width: '400px', height: '300px'}});
    document.body.appendChild(host);
    try {
      const grid = DG.Grid.create(grok.data.demo.demog(20));
      host.appendChild(grid.root);
      await settled(grid);
      grid.close();
      expect(DG.Widget.find(grid.root) == null, true);
    } finally {
      host.remove();
    }
  });

  test('detach() keeps a viewer docked in a table view', async () => {
    const tv = grok.shell.addTableView(grok.data.demo.demog(20));
    try {
      const sp = tv.addViewer(DG.VIEWER.SCATTER_PLOT);
      sp.detach();
      expect(DG.Widget.find(sp.root) != null, true, 'still a widget');
      expect(Array.from(tv.viewers).some((v) => v.root === sp.root), true, 'still in the view');
      sp.close();
      expect(Array.from(tv.viewers).some((v) => v.root === sp.root), false, 'closes as before');
    } finally {
      tv.close();
    }
  });
});
