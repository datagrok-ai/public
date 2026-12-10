import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {category, expect, expectExceptionAsync, test} from '@datagrok-libraries/test/src/test';
import {MCLEditor} from '@datagrok-libraries/ml/src/MCL/mcl-editor';
import {MCLViewer} from '@datagrok-libraries/ml/src/MCL/mcl-viewer';
import {createMCLWorker} from '@datagrok-libraries/ml/src/MCL';
import {DistanceAggregationMethods} from '@datagrok-libraries/ml/src/distance-matrix/types';

const IRIS_MEASUREMENTS = ['Sepal.Length', 'Sepal.Width', 'Petal.Length', 'Petal.Width'];

/** `Eda:MCLClustering` with the dialog's default settings (`grok.functions.call` passes a missing input as null);
 * the function declares no output, so its viewer is taken from the view */
async function mcl(df: DG.DataFrame, columnInputs: {[name: string]: any}): Promise<MCLViewer> {
  const tv = grok.shell.tableView(df.name) ?? grok.shell.addTableView(df);
  await grok.functions.call('Eda:MCLClustering', {df, ...columnInputs,
    threshold: 80, maxIterations: 5, useWebGPU: false, inflate: 2, minClusterSize: 5});
  return Array.from(tv.viewers).find((v) => v.type === 'MCL') as MCLViewer;
}

category('MCL', () => {
  test('Number columns only', async () => {
    const iris = await grok.dapi.files.readCsv('System:DemoFiles/iris.csv');
    grok.shell.addTableView(iris);
    const editor = new MCLEditor();
    editor.columnsInput.value = IRIS_MEASUREMENTS.map((name) => iris.col(name)!);
    editor.columnsInput.fireChanged();
    const p = editor.getParams();
    expect(p.distanceMetrics.length, 4);
    expect(p.weights.length, 4);
    expect(p.preprocessingFunctions.filter((f) => f != null).length, 4);

    const viewer = await mcl(iris, {cols: p.columns, metrics: p.distanceMetrics, weights: p.weights,
      aggregationMethod: p.aggreaggregationMethod, preprocessingFuncs: p.preprocessingFunctions,
      preprocessingFuncArgs: p.options.preprocessingFuncArgs});
    await viewer.initPromise;
    expect(iris.col('Cluster (MCL)')!.categories.length > 1, true);
  }, {timeout: 60000});

  test('No columns', async () => {
    const viewer = await mcl(grok.data.demo.demog(100), {cols: [], metrics: [], weights: [],
      aggregationMethod: DistanceAggregationMethods.EUCLIDEAN, preprocessingFuncs: [], preprocessingFuncArgs: []});
    await expectExceptionAsync(() => viewer.initPromise);
    expect(viewer.getWidgetStatus().error != null, true);
  }, {timeout: 30000});

  test('Worker failure', async () => {
    const worker = createMCLWorker([], 80, [], DistanceAggregationMethods.EUCLIDEAN, [], []);
    await expectExceptionAsync(async () => {
      await worker.promise;
    });
  }, {timeout: 30000});
});
