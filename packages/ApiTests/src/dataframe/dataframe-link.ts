// import * as ui from 'datagrok-api/ui';
import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {before, category, expect, test, waitUntil} from '@datagrok-libraries/test/src/test';

category('DataFrame: Methods: Link', () => {
  let DF1: DG.DataFrame;
  let DF2: DG.DataFrame;

  before(async () => {
    DF1 = grok.data.demo.demog(10);
    DF2 = grok.data.demo.demog(20);
  });

  test('row to filter', async () => {
    const df1 = DF1.clone();
    const df2 = DF2.clone();
    const arr = [14, 4, 14, 1, 4, 14, 14, 14, 1, 14];
    grok.data.linkTables(df1, df2, ['sex', 'race'], ['sex', 'race'], [DG.SYNC_TYPE.CURRENT_ROW_TO_FILTER]);
    for (let i = 0; i < 10; i++) {
      df1.currentRowIdx = i;
      expect(df2.filter.trueCount, arr[i], 'row ' + (i + 1));
    }
  });

  test('row to row', async () => {
    const df1 = DF1.clone();
    const df2 = DF2.clone();
    grok.data.linkTables(df1, df2, ['subj'], ['subj'], [DG.SYNC_TYPE.CURRENT_ROW_TO_ROW]);
    for (let i = 0; i < 10; i++) {
      df1.currentRowIdx = i;
      expect(df2.currentRowIdx, i, 'row ' + (i + 1));
    }
  });

  test('row to selection', async () => {
    const df1 = DF1.clone();
    const df2 = DF2.clone();
    const arr = [4, 4, 2, 1, 4, 8, 8, 8, 1, 2];
    grok.data.linkTables(df1, df2, ['sex', 'race', 'disease'],
      ['sex', 'race', 'disease'], [DG.SYNC_TYPE.CURRENT_ROW_TO_SELECTION]);
    for (let i = 0; i < 10; i++) {
      df1.currentRowIdx = i;
      expect(df2.selection.trueCount, arr[i], 'row ' + (i + 1));
    }
  });

  test('filter to filter', async () => {
    const df1 = DF1.clone();
    const df2 = DF2.clone();
    const arr = [14, 4, 1, 1];
    const races = ['Caucasian', 'Asian', 'Black', 'Other'];
    const race = df1.getCol('race');
    grok.data.linkTables(df1, df2, ['race'], ['race'], [DG.SYNC_TYPE.FILTER_TO_FILTER]);
    for (let i = 0; i < 4; i++) {
      const r = races[i];
      df1.filter.init((j) => race.get(j) === r);
      expect(df2.filter.trueCount, arr[i], r);
    }
  });

  test('filter to selection', async () => {
    const df1 = DF1.clone();
    const df2 = DF2.clone();
    const arr = [14, 4, 1, 1];
    const races = ['Caucasian', 'Asian', 'Black', 'Other'];
    const race = df1.getCol('race');
    grok.data.linkTables(df1, df2, ['race'], ['race'], [DG.SYNC_TYPE.FILTER_TO_SELECTION]);
    for (let i = 0; i < 4; i++) {
      const r = races[i];
      df1.filter.init((j) => race.get(j) === r);
      expect(df2.selection.trueCount, arr[i], r);
    }
  });

  test('mouse-over to filter', async () => {
    const df1 = DF1.clone();
    const df2 = DF2.clone();
    const arr = [8, 3, 8, 7, 3, 7, 7, 7, 1, 8];
    grok.data.linkTables(df1, df2, ['sex', 'site'],
      ['sex', 'site'], [DG.SYNC_TYPE.MOUSE_OVER_ROW_TO_FILTER]);
    for (let i = 0; i < 10; i++) {
      df1.mouseOverRowIdx = i;
      expect(df2.filter.trueCount, arr[i], 'row ' + (i + 1));
    }
  });

  test('mouse-over to selection', async () => {
    const df1 = DF1.clone();
    const df2 = DF2.clone();
    const arr = [5, 4, 2, 9, 4, 9, 9, 9, 5, 2];
    grok.data.linkTables(df1, df2, ['sex', 'disease'],
      ['sex', 'disease'], [DG.SYNC_TYPE.MOUSE_OVER_ROW_TO_SELECTION]);
    for (let i = 0; i < 10; i++) {
      df1.mouseOverRowIdx = i;
      expect(df2.selection.trueCount, arr[i], 'row ' + (i + 1));
    }
  });

  test('selection to filter', async () => {
    const df1 = DF1.clone();
    const df2 = DF2.clone();
    const arr = [14, 4, 1, 1];
    const races = ['Caucasian', 'Asian', 'Black', 'Other'];
    const race = df1.getCol('race');
    grok.data.linkTables(df1, df2, ['race'], ['race'], [DG.SYNC_TYPE.SELECTION_TO_FILTER]);
    for (let i = 0; i < 4; i++) {
      const r = races[i];
      df1.selection.init((j) => race.get(j) === r);
      expect(df2.filter.trueCount, arr[i], r);
    }
  });

  test('selection to selection', async () => {
    const df1 = DF1.clone();
    const df2 = DF2.clone();
    const arr = [14, 4, 1, 1];
    const races = ['Caucasian', 'Asian', 'Black', 'Other'];
    const race = df1.getCol('race');
    grok.data.linkTables(df1, df2, ['race'], ['race'], [DG.SYNC_TYPE.SELECTION_TO_SELECTION]);
    for (let i = 0; i < 4; i++) {
      const r = races[i];
      df1.selection.init((j) => race.get(j) === r);
      expect(df2.selection.trueCount, arr[i], r);
    }
  });

  test('selection to filter: detach', async () => {
    const t1 = DG.DataFrame.fromColumns([DG.Column.fromStrings('k', ['a', 'b', 'c'])]);
    const t2 = DG.DataFrame.fromColumns([DG.Column.fromStrings('k', ['a', 'a', 'b', 'c', 'c', 'c'])]);
    const link = grok.data.linkTables(t1, t2, ['k'], ['k'], [DG.SYNC_TYPE.SELECTION_TO_FILTER]);
    expect(link instanceof DG.TableLink, true, 'linkTables returns a DG.TableLink');
    t1.selection.set(0, true);
    expect(t2.filter.trueCount, 2, 'the selection of "a" filters the target');
    link.detach();
    expect(t2.filter.trueCount, 6, 'detach shows every target row again');
    t1.selection.set(2, true);
    expect(t2.filter.trueCount, 6, 'a selection change after detach does not filter the target');
    link.detach();
    expect(t2.filter.trueCount, 6, 'a second detach changes nothing');
  });

  test('filter to filter: closing the source table releases the target', async () => {
    const df1 = DF1.clone();
    const df2 = DF2.clone();
    const race = df1.getCol('race');
    const tv1 = grok.shell.addTableView(df1);
    grok.shell.addTableView(df2);
    try {
      grok.data.linkTables(df1, df2, ['race'], ['race'], [DG.SYNC_TYPE.FILTER_TO_FILTER]);
      df1.filter.init((j) => race.get(j) === 'Asian');
      expect(df2.filter.trueCount, 4);
      tv1.close();
      await waitUntil(() => df2.filter.trueCount === df2.rowCount,
        () => `the target keeps ${df2.filter.trueCount} of ${df2.rowCount} rows after the source was closed`);
    }
    finally {
      grok.shell.closeTable(df1);
      grok.shell.closeTable(df2);
    }
  });

  const clusters = () => DG.DataFrame.fromCsv('id,name\n1,a\n2,b\n3,c');
  const compounds = () => DG.DataFrame.fromCsv('cluster_id,pIC50\n1,5.1\n1,6.2\n2,7.3\n3,4.4\n3,5.5\n3,6.6');

  test('addViewer: a column over the rows of another table', async () => {
    const t1 = clusters();
    const t2 = compounds();
    t2.name = 'compounds';
    grok.shell.addTable(t2);
    const view = grok.shell.addTableView(t1);
    try {
      const grid = view.grid;
      const col = grid.columns.addViewer(DG.VIEWER.HISTOGRAM, t2, ['id'], ['cluster_id'], {valueColumnName: 'pIC50'});
      expect(col.cellType, 'histogram');
      const rows = () => [0, 1, 2].map((i) => grid.cell(col.name, i).value.filter.trueCount).join();
      expect(rows(), '2,1,3', 'the rows of each cluster');
      t1.currentRowIdx = 0;
      expect(t2.filter.trueCount, 6, 'the column syncs nothing');
      t2.col('cluster_id')!.name = 'cluster';
      expect(rows(), '2,1,3', 'after a key column is renamed');
      const layout = view.saveLayout().toJson();
      view.resetLayout();
      view.loadLayout(DG.ViewLayout.fromJson(layout));
      await waitUntil(() => view.grid.col(col.name) != null, () => 'the layout has no viewer column');
      expect(view.grid.cell(col.name, 2).value.filter.trueCount, 3, 'after the layout is loaded');
      for (const [keys, tableKeys] of [[['id'], ['nope']], [['id', 'name'], ['cluster']], [[], []]]) {
        let error = null;
        try {
          view.grid.columns.addViewer(DG.VIEWER.HISTOGRAM, t2, keys, tableKeys);
        } catch (e) {
          error = e;
        }
        expect(error != null, true, `keys ${JSON.stringify([keys, tableKeys])} should be refused`);
      }
    } finally {
      view.close();
      grok.shell.closeTable(t1);
      grok.shell.closeTable(t2);
    }
  });
}, {owner: 'drizhinashvili@datagrok.ai'});
