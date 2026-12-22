import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {awaitCheck, category, expect, test} from '@datagrok-libraries/test/src/test';
import {RunComparisonView} from '@datagrok-libraries/compute-utils/function-views/src/run-comparison-view';
import {SensitivityAnalysisView} from '@datagrok-libraries/compute-utils/function-views/src/sensitivity-analysis-view';

category('Sensitivity analysis: View', () => {
  test('Shows the outputs of a clicked run with scalar outputs only', async () => {
    const func = DG.Script.create([
      '//name: SAScalarsOnly',
      '//language: javascript',
      '//input: double x = 1 {min: 0; max: 10}',
      '//output: double y',
      '',
      'y = 2 * x;',
    ].join('\n'));
    const view = await RunComparisonView.fromComparedRuns([], func);
    grok.shell.addView(view);
    try {
      const sa = new SensitivityAnalysisView(func, view) as any;
      await awaitCheck(() => sa.comparisonView != null, 'the analysis form should be built', 10000);
      sa.store.inputs['x'].isChanging.next(true);
      await sa.runAnalysis();
      expect(view.dataFrame.rowCount > 0, true);

      view.grid.currentCell = view.grid.cell(view.dataFrame.columns.byIndex(0).name, 0);
      await awaitCheck(() => {
        const o = grok.shell.o;
        return o instanceof HTMLElement && (o.textContent ?? '').includes('Output scalars');
      }, 'the outputs of the run should be shown in the context panel', 10000);
    } finally {
      view.close();
    }
  });
});
