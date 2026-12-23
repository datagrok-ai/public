import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {after, waitUntil, before, category, expect, test} from '@datagrok-libraries/test/src/test';
import {getOptions} from './utils';


category('Word cloud', () => {
  const TYPE = 'Word cloud';
  let df: DG.DataFrame;
  let tv: DG.TableView;

  before(async () => {
    df = grok.data.demo.demog(100);
    tv = grok.shell.addTableView(df);
  });

  test('Legacy columnColumnName layout', async () => {
    const viewer = tv.addViewer(TYPE, {wordColumnName: 'race'});
    await waitUntil(() => viewer.getOptions(true).look['wordColumnName'] === 'race', 'option not applied', 3000);
    const json = tv.saveLayout().toJson().replace(/"wordColumnName"/g, '"columnColumnName"');
    viewer.close();

    tv.loadLayout(DG.ViewLayout.fromJson(json));
    let restored: DG.Viewer | undefined;
    await waitUntil(() => (restored = Array.from(tv.viewers).find((v) => v.type === TYPE)) != null,
      'layout did not restore the viewer', 3000);
    expect((await getOptions(restored!)).wordColumnName, 'race');
  });

  test('Removed word column', async () => {
    const table = grok.data.demo.demog(100);
    const view = grok.shell.addTableView(table);
    try {
      const viewer = view.addViewer(TYPE, {wordColumnName: 'race'});
      await waitUntil(() => viewer.getOptions(true).look['wordColumnName'] === 'race', 'option not applied', 3000);
      table.columns.remove('race');
      await waitUntil(() => viewer.props['wordColumnName'] !== 'race', 'removed column kept', 3000);
      expect(table.col(viewer.props['wordColumnName']) !== null, true);
    }
    finally {
      view.close();
      grok.shell.closeTable(table);
    }
  });

  test('Switch to a smaller table', async () => {
    const big = grok.data.demo.demog(100);
    const small = grok.data.demo.demog(20);
    const view = grok.shell.addTableView(big);
    try {
      const viewer = await big.plot.fromType(TYPE, {wordColumnName: 'race'}) as any;
      view.dockManager.dock(viewer, DG.DOCK_TYPE.RIGHT);
      await waitUntil(() => !viewer.isRenderPending && viewer.wordCounts.size > 0, 'first render did not finish', 5000);
      viewer.dataFrame = small;
      await waitUntil(() => !viewer.isRenderPending, 'render after the switch did not finish', 5000);
      let total = 0;
      for (const count of viewer.wordCounts.values())
        total += count;
      expect(total, small.filter.trueCount);
    }
    finally {
      view.close();
      grok.shell.closeTable(big);
    }
  });

  after(async () => {
    tv.close();
    grok.shell.closeTable(df);
  });
});
