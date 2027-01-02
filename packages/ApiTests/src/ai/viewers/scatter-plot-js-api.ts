import * as DG from 'datagrok-api/dg';
import {category, expect, expectArray, test, waitUntil} from '@datagrok-libraries/test/src/test';
import {ScatterPlotCurrentLineStyle, ScatterPlotLinesRenderer} from '@datagrok-libraries/utils/src/render-lines-on-sp';
import {demog, expectPropAndLook, look, subscribeAll, withAttachedViewer} from '../helpers';

// ScatterPlot JS API: factory, meta helpers, zoom, events, addViewer geometry.
category('AI: Viewers: ScatterPlot JS API', () => {
  test('df.plot.scatter shorthand returns typed ScatterPlotViewer', async () => {
    const df = demog();
    const v = df.plot.scatter({xColumnName: 'age', yColumnName: 'height', colorColumnName: 'race'});
    expect(v instanceof DG.ScatterPlotViewer, true);
    expect(v.dataFrame === df, true);
    expectPropAndLook(v, {xColumnName: 'age', yColumnName: 'height', colorColumnName: 'race'});
  });

  test('meta.formulaLines helper round-trip', async () => {
    const v = demog().plot.scatter({xColumnName: 'age', yColumnName: 'height'});
    const fl = v.meta.formulaLines;
    expect(fl.items.length, 0);
    fl.add({title: 'AI test line', formula: '${height} = ${age} + 100', type: 'line'});
    expect(fl.items.length, 1);
    expect(fl.items[0].title, 'AI test line');
    const parsed = JSON.parse(v.props['formulaLines']);
    expect(parsed.length, 1);
    expect(parsed[0].title, 'AI test line');
    fl.clear();
    expect(fl.items.length, 0);
  });

  test('meta.annotationRegions helper round-trip', async () => {
    const v = demog().plot.scatter({xColumnName: 'age', yColumnName: 'height'});
    const ar = v.meta.annotationRegions;
    expect(ar.items.length, 0);
    ar.add({header: 'AI test region', description: 'helper round-trip', opacity: 50});
    expect(ar.items.length, 1);
    expect(ar.items[0].header, 'AI test region');
    const parsed = JSON.parse(v.props['annotationRegions']);
    expect(parsed.length, 1);
    expect(parsed[0].header, 'AI test region');
    ar.clear();
    expect(ar.items.length, 0);
  });

  test('zoom() reflects xMin/xMax/yMin/yMax in attached look', async () => {
    await withAttachedViewer<DG.ScatterPlotViewer>(demog(), DG.VIEWER.SCATTER_PLOT,
      {xColumnName: 'age', yColumnName: 'height'}, (v) => {
        v.zoom(20, 150, 60, 200);
        const l = look(v);
        for (const k of ['xMin', 'xMax', 'yMin', 'yMax'])
          expect(k in l, true);
      });
  });

  test('viewport set to a non-finite rect throws and keeps the view', async () => {
    for (const type of [DG.VIEWER.SCATTER_PLOT, DG.VIEWER.DENSITY_PLOT, DG.VIEWER.BOX_PLOT]) {
      await withAttachedViewer<DG.Viewer & {viewport: DG.Rect}>(demog(), type, {}, (v) => {
        const before = v.viewport;
        let error = '';
        try {
          v.viewport = new DG.Rect(NaN, before.y, NaN, before.height);
        } catch (e) {
          error = `${e}`;
        }
        expect(error.includes('Viewport can\'t be infinite'), true);
        const after = v.viewport;
        expect([after.x, after.y, after.width, after.height].join(), [before.x, before.y, before.width, before.height].join());
      });
    }
  });

  test('zoom() to a non-finite area throws and keeps the view', async () => {
    await withAttachedViewer<DG.ScatterPlotViewer>(demog(), DG.VIEWER.SCATTER_PLOT,
      {xColumnName: 'age', yColumnName: 'height'}, (v) => {
        const before = v.viewport;
        let error = '';
        try {
          v.zoom(NaN, 150, 60, 200);
        } catch (e) {
          error = `${e}`;
        }
        expect(error.includes('Viewport can\'t be infinite'), true);
        const after = v.viewport;
        expect([after.x, after.y, after.width, after.height].join(), [before.x, before.y, before.width, before.height].join());
      });
  });

  test('Scatter event Observables are subscribable', async () => {
    const v = demog(20).plot.scatter({xColumnName: 'age', yColumnName: 'height'});
    subscribeAll([v.onZoomed, v.onResetView, v.onViewportChanged,
      v.onAfterDrawScene, v.onBeforeDrawScene, v.onPointClicked, v.onPointDoubleClicked])();
  });

  test('view.addViewer typed instance + viewBox/getInfo geometry', async () => {
    await withAttachedViewer<DG.ScatterPlotViewer>(demog(), DG.VIEWER.SCATTER_PLOT,
      {xColumnName: 'age', yColumnName: 'height'}, (v) => {
        expect(v instanceof DG.ScatterPlotViewer, true);
        expect(v.viewBox instanceof DG.Rect, true);
        const info = v.getInfo();
        expect('canvas' in info, true);
        expect('overlay' in info, true);
      });
  });

  test('ScatterPlotLinesRenderer finds the lines where they are drawn', async () => {
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromList(DG.TYPE.FLOAT, 'x', [0, 10, 0, 10, 0, 10]),
      DG.Column.fromList(DG.TYPE.FLOAT, 'y', [0, 0, 10, 10, 20, 20]),
    ]);
    await withAttachedViewer<DG.ScatterPlotViewer>(df, DG.VIEWER.SCATTER_PLOT,
      {xColumnName: 'x', yColumnName: 'y', jitterSize: 30}, async (v) => {
        const lines = new ScatterPlotLinesRenderer(v, 'x', 'y',
          {from: new Uint32Array([0, 2, 4]), to: new Uint32Array([1, 3, 5])}, ScatterPlotCurrentLineStyle.bold);
        v.invalidateCanvas();
        await waitUntil(() => lines.linesStatus().values['lines drawn'] === 3, 'lines are not drawn');
        const areas = lines.linesStatus().hitAreas;
        expectArray([0, 1, 2].map((i) => areas[`line ${i}`])
          .map((a) => lines.checkCoordsOnLine(a.x + a.width / 2, a.y + a.height / 2)), [0, 1, 2]);
      });
  });
});
