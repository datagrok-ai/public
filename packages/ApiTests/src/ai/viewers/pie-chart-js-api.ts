import * as DG from 'datagrok-api/dg';
import {category, expect, settled, test} from '@datagrok-libraries/test/src/test';
import {
  demog, expectChoices, expectPropAndLook, expectRoundTripPropAndLook, findProp, subscribeAll, until,
  withAttachedViewer, withTableView,
} from '../helpers';

// PieChart JS API: factory, category alias, look round-trip, events, addViewer.
category('AI: Viewers: PieChart JS API', () => {
  test('factory typed', async () => {
    const v = DG.Viewer.pieChart(demog(100), {category: 'race'});
    expect(v instanceof DG.PieChartViewer, true);
    expectPropAndLook(v, {categoryColumnName: 'race'});
  });

  test('pie-specific look round-trip via setOptions', async () => {
    const v = DG.Viewer.pieChart(demog(), {category: 'race'});
    expectRoundTripPropAndLook(v, {
      pieSortType: 'by category', pieSortOrder: 'desc', includeNulls: false, labelPosition: 'Outside',
      mode: 'Donut', showCenterLabel: false, centerLabel: 'Total', centerLabelFont: 'bold normal 24px "Roboto"',
    });
  });

  test('segment angle and length columns', async () => {
    const v = DG.Viewer.pieChart(demog(), {category: 'race'});
    expectRoundTripPropAndLook(v, {
      segmentAngleColumnName: 'age', segmentAngleAggrType: 'avg',
      segmentLengthColumnName: 'weight', segmentLengthAggrType: 'max',
    });
    v.setOptions({segmentAngleColumnName: '', segmentLengthColumnName: ''});
    expect(v.props['segmentAngleColumnName'], '');
    expect(v.props['segmentLengthColumnName'], '');
  });

  test('getProperties exposes pie-specific properties', async () => {
    const v = DG.Viewer.pieChart(demog(20), {category: 'race'});
    for (const name of ['categoryColumnName', 'pieSortType', 'pieSortOrder',
      'segmentAngleColumnName', 'segmentLengthColumnName', 'includeNulls'])
      expect(findProp(v, name) != null, true);
    expectChoices(v, 'pieSortType', ['by value', 'by category']);
    expectChoices(v, 'mode', ['Pie', 'Donut']);
  });

  test('onSegmentClicked is an rxjs Observable', async () => {
    const v = DG.Viewer.pieChart(demog(20), {category: 'race'}) as DG.PieChartViewer;
    subscribeAll([v.onSegmentClicked])();
  });

  test('view.addViewer attaches a typed PieChartViewer', async () => {
    await withAttachedViewer<DG.PieChartViewer>(demog(20), DG.VIEWER.PIE_CHART, {category: 'race'},
      (v) => expect(v instanceof DG.PieChartViewer, true));
  });

  test('a table switch to a table with the same columns keeps the category and the angle aggregation (core#982)', async () => {
    const other = demog(50);
    await withTableView(demog(100), async (tv) => {
      const v = DG.Viewer.pieChart(tv.dataFrame,
        {category: 'race', segmentAngleColumnName: 'weight', segmentAngleAggrType: 'avg'});
      tv.addViewer(v);
      await settled(v);
      v.dataFrame = other;
      await settled(v);
      expect(v.dataFrame === other, true);
      expectPropAndLook(v, {categoryColumnName: 'race', segmentAngleColumnName: 'weight', segmentAngleAggrType: 'avg'});
    });
  });

  test('a cleared Max Radius stays cleared after a layout round trip (core#2530)', async () => {
    await withTableView(demog(100), async (tv) => {
      const v = DG.Viewer.pieChart(tv.dataFrame, {category: 'race'});
      tv.addViewer(v);
      await settled(v);
      v.setOptions({maxRadius: null});
      expect(v.props['maxRadius'] == null, true);
      const saved = v.getOptions().look;
      expect('maxRadius' in saved && saved.maxRadius === null, true, JSON.stringify(saved));

      const layout = tv.saveLayout();
      v.close();
      tv.loadLayout(layout);
      let restored: DG.Viewer | undefined;
      await until(() => (restored = Array.from(tv.viewers).find((x) => x.type === DG.VIEWER.PIE_CHART)) != null);
      expect(restored!.props['maxRadius'] == null, true, `maxRadius is ${restored!.props['maxRadius']}`);
    });
  });
});
