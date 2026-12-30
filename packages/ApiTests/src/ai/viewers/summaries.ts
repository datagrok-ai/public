import * as DG from 'datagrok-api/dg';
import {category, test} from '@datagrok-libraries/test/src/test';
import {demog, expectLook, expectRoundTrip, reloadLayoutWithLook, withTableView} from '../helpers';

// The slots of numbers and small charts next to bars, labels and markers.
category('AI: Viewers: Summaries', () => {
  const slots: [string, string[]][] = [
    [DG.VIEWER.HISTOGRAM, ['afterBarSummary']],
    [DG.VIEWER.BAR_CHART, ['categoryLabelSummary', 'afterBarSummary']],
    [DG.VIEWER.LINE_CHART, ['xLabelSummary', 'markerSummary']],
    [DG.VIEWER.SCATTER_PLOT, ['xLabelSummary', 'yLabelSummary']],
    [DG.VIEWER.BOX_PLOT, ['xLabelSummary']],
    [DG.VIEWER.PIE_CHART, ['labelSummary']],
  ];

  for (const [type, names] of slots) {
    test(`${type} slots round-trip`, async () => {
      const contents = Object.fromEntries(names.map((name) => [name, ['pie(sex)', 'avg(age)']]));
      const viewer = DG.Viewer.fromType(type, demog(), contents);
      expectLook(viewer, contents);
      const empty = Object.fromEntries(names.map((name) => [name, []]));
      expectRoundTrip(viewer, empty);
    });
  }

  test('slots come back from a layout', async () => {
    await withTableView(demog(200), async (tv) => {
      tv.addViewer(DG.VIEWER.BAR_CHART, {splitColumnName: 'race'});
      const contents = {afterBarSummary: ['hist(age)', 'max(height)']};
      expectLook(reloadLayoutWithLook(tv, DG.VIEWER.BAR_CHART, contents), contents);
    });
  });
});
