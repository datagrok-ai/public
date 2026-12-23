import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';

import {category, expect, settled, test, testViewer, waitUntil} from '@datagrok-libraries/test/src/test';
import ThreeGlobe from 'three-globe';
import {GlobeViewer} from '../viewers/globe/globe-viewer';

const viewersToSkip: {[v: string]: string} = {
  // 'Globe': 'GROK-14320',
  'Surface plot':
    'GROK-18695: deterministic EXECUTION TIMEOUT in headless CI (echarts-gl WebGL); reproduces on echarts 5 and 6',
};

const chartsViewers = (): string[] =>
  DG.Func.find({package: 'Charts', meta: {role: DG.FUNC_TYPES.VIEWER}}).map((f) => f.friendlyName);

category('Viewers: Globe', () => {
  test('three-globe loaded after a 3D scatter plot builds its scene with the bundled three', async () => {
    const df = await grok.data.getDemoTable('geo/earthquakes.csv');
    const tv = grok.shell.addTableView(df);
    try {
      tv.addViewer(DG.VIEWER.SCATTER_PLOT_3D);
      await waitUntil(() => (globalThis as any).THREE != null, '3D scatter plot did not load three.js');
      // loaded only now, like the Charts bundle in a session that opened a 3D scatter plot first
      const {default: ThreeGlobe} = await import('three-globe');
      const foreign: string[] = [];
      let meshes = 0;
      new ThreeGlobe().traverse((obj: any) => {
        if (obj.material == null || obj.geometry == null)
          return;
        meshes++;
        for (const m of Array.isArray(obj.material) ? obj.material : [obj.material]) {
          if (typeof m.onBeforeRender !== 'function')
            foreign.push(`${obj.type} material ${m.type}`);
        }
        if (typeof obj.geometry.applyMatrix4 !== 'function')
          foreign.push(`${obj.type} geometry ${obj.geometry.type}`);
      });
      expect(meshes > 0, true);
      expect(foreign.join(', '), '');
    } finally {
      tv.close();
      grok.shell.closeTable(df);
    }
  });

  test('a latitude column other than a stored int or double one shows a message', async () => {
    // the test browser has no WebGL: everything but the WebGL scene is the viewer's own code
    class HeadlessGlobe extends GlobeViewer {
      init() {
        this.globe = new ThreeGlobe();
        this.renderer = {setSize: () => {}, dispose: () => {}} as any;
        this.camera = {updateProjectionMatrix: () => {}} as any;
        this.orbControls = {dispose: () => {}} as any;
        this.initialized = true;
      }
    }
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromType(DG.COLUMN_TYPE.BIG_INT, 'lat', 2),
      DG.Column.fromFloat32Array('latitude2', new Float32Array([10, 20])),
      DG.Column.fromFloat32Array('longitude', new Float32Array([30, 40])),
      DG.Column.fromFloat32Array('magnitude', new Float32Array([1, 2])),
    ]);
    const tv = grok.shell.addTableView(df);
    try {
      grok.shell.clearLastError();
      const viewer = new HeadlessGlobe();
      tv.addViewer(viewer);
      await waitUntil(() => !!viewer.latitudeColumnName, 'Globe did not pick a latitude column');
      expect(viewer.latitudeColumnName, 'latitude2');
      viewer.getProperty('latitudeColumnName')!.set(viewer, 'lat');
      await waitUntil(() => viewer.renderError !== null, 'Globe shows no message for a bigint latitude column');
      expect(viewer.renderError,
        'Latitude column "lat" is of type bigint: the Globe viewer requires an int or double column.');
      df.columns.addNewVirtual('latitude3', (i) => 10 * i, DG.TYPE.FLOAT);
      viewer.getProperty('latitudeColumnName')!.set(viewer, 'latitude3');
      await waitUntil(() => viewer.renderError?.includes('latitude3') === true,
        'Globe shows no message for a virtual latitude column');
      expect(viewer.renderError,
        'Latitude column "latitude3" is virtual: the Globe viewer requires an int or double column.');
      viewer.getProperty('latitudeColumnName')!.set(viewer, 'latitude2');
      await waitUntil(() => viewer.renderError === null, 'Globe keeps the message for a double latitude column');
      expect(viewer.points.length, 2);
      expect(await grok.shell.lastError ?? '', '');
    } finally {
      tv.close();
      grok.shell.closeTable(df);
    }
  });
});

category('Viewers: Multiplot', () => {
  test('clicking a category label or a timeline selects the rows of its category', async () => {
    const df = DG.DataFrame.fromCsv(`cat,start,end,test
a,1,3,p
b,2,5,q
a,4,6,p
c,5,8,q`);
    const tv = grok.shell.addTableView(df);
    try {
      const viewer: any = await df.plot.fromType('Multiplot', {});
      tv.addViewer(viewer);
      viewer.tables = {t: df};
      viewer.options = {xAxisMinMax: {}, series: [
        {tableName: 't', title: 'Events', type: 'timeLine', y: 'cat', x: ['start', 'end'], yType: 'category',
          height: '1flex', show: 1},
        {tableName: 't', title: 'Ends', type: 'line', x: 'start', y: 'end', yType: 'value', height: '1flex', show: 1},
        {tableName: 't', title: 'Tests', type: 'line', x: 'start', y: 'end', extraFields: ['test'],
          multiLineFieldIndex: 2, splitByColumnName: 'test', categories: [''], maxLimit: 1, height: '1flex', show: 1},
      ]};
      viewer.onTableAttached();
      viewer.updatePlotByCategory(2, ['p', 'q'], false);
      viewer.updatePlots();
      const click = (params: any) => viewer.echart.trigger('click', {...params, event: {event: new MouseEvent('click')}});

      click({componentType: 'yAxis', componentIndex: 0, value: 'a'});
      expect(df.selection.getSelectedIndexes().join(','), '0,2');

      click({componentType: 'series', componentIndex: 0, dataIndex: 1, value: [2, 5, 'b']});
      expect(df.selection.getSelectedIndexes().join(','), '1');

      // a tick of a value axis is not a category
      click({componentType: 'yAxis', componentIndex: 1, value: 5});
      expect(df.selection.trueCount, 0);

      // the second point of line 'q' is row 3
      click({componentType: 'series', componentIndex: 3, dataIndex: 1, value: [5, 8, 'q']});
      expect(df.selection.getSelectedIndexes().join(','), '3');
      expect(df.currentRowIdx, 3);

      // rows the filter hides are not drawn and not selected
      df.filter.set(2, false);
      click({componentType: 'yAxis', componentIndex: 0, value: 'a'});
      expect(df.selection.getSelectedIndexes().join(','), '0');
    } finally {
      tv.close();
      grok.shell.closeTable(df);
    }
  });
});

category('Viewers: Surface plot', () => {
  test('multi-line category labels are cut to one short line', async () => {
    // a table without columns makes the viewer skip drawing, which needs WebGL that headless CI lacks
    const viewer: any = await DG.DataFrame.create().plot.fromType('Surface plot', {});
    try {
      const molfile = `\n  test\n\n${Array.from({length: 40}, (_, i) => `line ${i}`).join('\n')}\nM  END`;
      const label: string = viewer.option.xAxis3D.axisLabel.formatter(molfile);
      expect(label.includes('\n'), false);
      expect(label.length <= 30, true);
    } finally {
      viewer.close();
    }
  });
});

category('Viewers', () => {
  const df = grok.data.demo.demog(100);

  for (const v of chartsViewers()) {
    test(v, async () => {
      await testViewer(v, await (async () => {
        if (['Sankey', 'Chord'].includes(v)) return (await grok.data.getDemoTable('energy_uk.csv'));
        else if (['Tree', 'Sunburst'].includes(v)) return (await grok.data.getDemoTable('demog.csv'));
        else if (v === 'Globe') return (await grok.data.getDemoTable('geo/earthquakes.csv'));
        return df.clone();
      })(), {detectSemanticTypes: true, arbitraryDfTest: v === 'Globe' ? false : undefined});
    }, v in viewersToSkip ? {skipReason: viewersToSkip[v]} : {});
  }
});

// The core viewers get the same two changes in the Dart "Viewers | Data Manipulation" tests.
category('Viewers: no rows', () => {
  for (const v of chartsViewers()) {
    test(v, async () => {
      const df = ['Sankey', 'Chord'].includes(v) ? await grok.data.getDemoTable('energy_uk.csv') :
        v === 'Globe' ? await grok.data.getDemoTable('geo/earthquakes.csv') : grok.data.demo.demog(100);
      const tv = grok.shell.addTableView(df);
      try {
        const viewer = tv.addViewer(v);
        await settled(viewer);
        grok.shell.clearLastError();
        df.filter.setAll(false);
        await settled(viewer);
        const shown = viewer.getWidgetStatus().values?.['rows shown'];
        if (shown !== undefined)
          expect(shown, 0);
        df.filter.setAll(true);
        df.rows.removeWhere(() => true);
        await settled(viewer);
        expect(await grok.shell.lastError ?? '', '');
      } finally {
        tv.close();
        grok.shell.closeTable(df);
      }
    }, v in viewersToSkip ? {skipReason: viewersToSkip[v]} : {});
  }
});
