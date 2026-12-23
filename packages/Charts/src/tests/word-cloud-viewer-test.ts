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

  test('Non-string word column', async () => {
    const table = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('word', ['a', 'b', 'a']),
      DG.Column.fromList(DG.COLUMN_TYPE.INT, 'count', [1, null, 2]),
    ]);
    const view = grok.shell.addTableView(table);
    try {
      const viewer = view.addViewer(TYPE);
      await waitUntil(() => viewer.getOptions(true).look['wordColumnName'] === 'word', 'word column not set', 3000);
      viewer.setOptions({wordColumnName: 'count'});
      await waitUntil(() => viewer.getOptions(true).look['wordColumnName'] === 'count', 'option not applied', 3000);
      await waitUntil(() => viewer.root.querySelector('.d4-viewer-error') !== null,
        'no message for a non-string word column', 3000);
    }
    finally {
      view.close();
      grok.shell.closeTable(table);
    }
  });

  after(async () => {
    tv.close();
    grok.shell.closeTable(df);
  });
});
