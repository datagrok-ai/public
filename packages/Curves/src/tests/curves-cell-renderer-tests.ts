/* eslint-disable max-len */
import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';

import wu from 'wu';
import {createSigmoidPoints, createDemoDataFrame} from '../fit/fit-demo';
import {category, test, settled, expect, expectFloat} from '@datagrok-libraries/test/src/test';
import {FitChartCellRenderer} from '../fit/fit-renderer';
import {IFitChartData} from '@datagrok-libraries/statistics/src/fit/fit-curve';
import {FitConstants} from '@datagrok-libraries/statistics/src/fit/const';
import {getChartBounds} from '@datagrok-libraries/statistics/src/fit/fit-data';
import {drawnViewportKey, drawnViewports} from '../fit/fit-chart-data';
import {handleClick} from '../fit/fit-interaction';
import {inflateScreenBounds} from '../fit/fit-layout';


export function createIFitChartData(seriesLength: number): IFitChartData {
  const step = 0.5;
  const chartData: IFitChartData = {
    series: [],
    chartOptions: {showStatistics: ['auc']},
  };

  const points = createSigmoidPoints(seriesLength, step);
  const color = DG.Color.toHtml(DG.Color.scatterPlotMarker);
chartData.series![0] = {
  fitLineColor: color,
  pointColor: color,
  markerType: DG.MARKER_TYPE.CIRCLE,
  showFitLine: true,
  showPoints: 'points',
  showCurveConfidenceInterval: true,
  fitFunction: 'sigmoid',
  points: wu.count().take(seriesLength)
    .map(function(i) { return {x: points.x[i], y: points.y[i]}; })
    .toArray()
};

return chartData;
}

export async function scrollTable(grid: DG.Grid, el: HTMLElement, delta: number, cycles: number) {
  for (let i = 0; i < cycles; i++) {
    el.dispatchEvent(new WheelEvent('wheel', {deltaY: delta}));
    await settled(grid);
  }
}

async function getTime(func: (chartData?: IFitChartData | null) => Promise<void>, funcChartData?: IFitChartData | null): Promise<number> {
  const start = Date.now();
  await func(funcChartData);
  const stop = Date.now();
  return stop.valueOf() - start.valueOf();
}


category('creation', () => {
  test('fit curve creation', async () => {
    const pointsAmount = DG.Test.isInBenchmark ? 1000 : 100;
    const func = async (chartData?: IFitChartData | null) => {
      const df = createDemoDataFrame(pointsAmount, 5, 2);
      grok.shell.addTableView(df);
    };
    const time = await getTime(func, null);
    console.log(`Creation took ${time} ms`);
    return `${pointsAmount} points, took ${time} ms`;
  }, {benchmark: true});
});

category('rendering', () => {
  test('rendering same fitChartData on canvas', async () => {
    const canvasWidth = 160;
    const canvasHeight = 120;
    const renderingTimesAmount = DG.Test.isInBenchmark ? 1000 : 100;

    const canvas = ui.canvas(canvasWidth, canvasHeight);
    grok.shell.newView('canvas', [canvas]);
    const g = canvas.getContext('2d')!;

    const fitChartCellRenderer = new FitChartCellRenderer();
    const fitChartData: IFitChartData = createIFitChartData(DG.Test.isInBenchmark ? 50 : 15);
    const times: number[] = [];
    const func = async (chartData?: IFitChartData | null) => {
      fitChartCellRenderer.renderCurves(g, FitChartCellRenderer.inflateScreenBounds(new DG.Rect(canvas.clientLeft, canvas.clientTop, canvasWidth, canvasHeight)), fitChartData);
      g.clearRect(0, 0, canvasWidth, canvasHeight);
    };
    for (let i = 1; i <= renderingTimesAmount; i++)
      times[times.length] = await getTime(func);
    return `rendering performed ${renderingTimesAmount} times, max time is ${Math.max(...times)} ms, min time is ${Math.min(...times)} ms, average time is ${times.reduce((a, b) => a + b, 0) / times.length} ms`;
  }, {benchmark: true});

  test('rendering different fitChartData on canvas', async () => {
    const canvasWidth = 160;
    const canvasHeight = 120;
    const renderingTimesAmount = DG.Test.isInBenchmark ? 1000 : 100;

    const canvas = ui.canvas(canvasWidth, canvasHeight);
    grok.shell.newView('canvas', [canvas]);
    const g = canvas.getContext('2d')!;

    const fitChartCellRenderer = new FitChartCellRenderer();
    const times: number[] = [];
    const func = async (chartData?: IFitChartData | null) => {
      fitChartCellRenderer.renderCurves(g, FitChartCellRenderer.inflateScreenBounds(new DG.Rect(canvas.clientLeft, canvas.clientTop, canvasWidth, canvasHeight)), chartData!);
      g.clearRect(0, 0, canvasWidth, canvasHeight);
    };
    for (let i = 1; i <= renderingTimesAmount; i++) {
      const fitChartData = createIFitChartData(DG.Test.isInBenchmark ? 50 : 15);
      times[times.length] = await getTime(func, fitChartData);
    }
    return `rendering performed ${renderingTimesAmount} times, max time is ${Math.max(...times)} ms, min time is ${Math.min(...times)} ms, average time is ${times.reduce((a, b) => a + b, 0) / times.length} ms`;
  }, {benchmark: true});

  test('rendering in grid', async () => {
    const df = createDemoDataFrame(50, 5, 5);
    const tv = grok.shell.addTableView(df);
    const scrollCycles = 10;
    const scrollDeltaPlus = 300;
    const scrollDeltaMinus = -300;
    await settled(tv.grid);
    const canvas = tv.grid.root.getElementsByTagName('canvas')[2];
    const func = async (chartData?: IFitChartData | null) => {
      await scrollTable(tv.grid, canvas, scrollDeltaPlus, scrollCycles);
      await scrollTable(tv.grid, canvas, scrollDeltaMinus, scrollCycles);
      await scrollTable(tv.grid, canvas, scrollDeltaPlus, scrollCycles);
    };
    const time = await getTime(func, null);
    console.log(`curves rendering took ${time} ms`);
    return time;
  }, {benchmark: true});
});

category('rendering: hit test', () => {
  test('a click toggles the point it lands on when the curve runs past the points', async () => {
    // the plot widens to keep this curve in view, so the points sit elsewhere than their own bounds put them
    const points = [1e-9, 1e-8, 1e-7, 1e-6].map((x) => ({x, y: 5 + 95 / (1 + Math.pow(10, Math.log10(x) + 6.5))}));
    const col = DG.Column.fromStrings('curve', [JSON.stringify({chartOptions: {logX: true}, series: [{fitFunction: 'sigmoid',
      clickToToggle: true, showPoints: 'points', points, parameters: [180, 1, Math.pow(10, -6.5), -60]}]})]);
    col.semType = FitConstants.FIT_SEM_TYPE;
    const df = DG.DataFrame.fromColumns([col]);
    // parsed charts are cached by table name and column, so a test table of its own
    df.name = 'hit test';
    const grid = DG.Viewer.grid(df);
    grid.root.style.cssText = 'width:600px;height:400px';
    document.body.append(grid.root);
    try {
      grid.props.rowHeight = 220;
      grid.col('curve')!.width = 320;
      const gridCell = grid.cell('curve', 0);
      const b = gridCell.bounds;
      const renderer = new FitChartCellRenderer();
      renderer.render(grid.canvas.getContext('2d')!, b.x, b.y, b.width, b.height, gridCell, null as any);
      const viewport = drawnViewports.get(drawnViewportKey(gridCell.cell))!.viewport;
      expect(inflateScreenBounds(b).toString(), drawnViewports.get(drawnViewportKey(gridCell.cell))!.screen.toString());
      handleClick(gridCell, {offsetX: viewport.xToScreen(points[1].x), offsetY: viewport.yToScreen(points[1].y)} as MouseEvent, renderer);
      const outliers = JSON.parse(col.get(0)).series[0].points.map((p: {outlier?: boolean}) => p.outlier ? 1 : 0).join('');
      expect(outliers, '0100');
    }
    finally {
      grid.root.remove();
    }
  });
});

/** The pixels [renderer] inks drawing [chartData] as a cell outside any grid, as a plugin draws a curve. */
function inkedOffGrid(renderer: DG.GridCellRenderer, chartData: IFitChartData): number {
  const canvas = ui.canvas(300, 200);
  const g = canvas.getContext('2d')!;
  renderer.render(g, 0, 0, 300, 200, DG.GridCell.fromValue(JSON.stringify(chartData)), null as any);
  const pixels = g.getImageData(0, 0, 300, 200).data;
  let inked = 0;
  for (let i = 3; i < pixels.length; i += 4) {
    if (pixels[i] > 0)
      inked++;
  }
  return inked;
}

category('rendering: outside a grid', () => {
  // chartOptions is optional in the cell's JSON, and off a grid no column options fill it in
  test('getChartBounds without chartOptions', async () => {
    const series = createIFitChartData(15).series!;
    const bounds = getChartBounds({series});
    expect(JSON.stringify(bounds), JSON.stringify(getChartBounds({chartOptions: {}, series})), 'the defaults');
    const xs = series[0].points.map((p) => p.x);
    const span = Math.max(...xs) - Math.min(...xs);
    expectFloat(bounds.left, Math.min(...xs) - span * 0.05, 1e-9, 'the points padded by 5%');
    expectFloat(bounds.right, Math.max(...xs) + span * 0.05, 1e-9, 'the points padded by 5%');
  });

  test('Curves:_FitChartCellRenderer draws a value without chartOptions', async () => {
    const withOptions = createIFitChartData(15);
    const withoutOptions: IFitChartData = {series: withOptions.series};
    const published: DG.GridCellRenderer = await grok.functions.call('Curves:_FitChartCellRenderer');
    for (const [name, renderer] of [['the published renderer', published], ['the bundle\'s', new FitChartCellRenderer()]] as
      [string, DG.GridCellRenderer][]) {
      expect(inkedOffGrid(renderer, withOptions) > 500, true, `${name}: a value with chartOptions`);
      expect(inkedOffGrid(renderer, withoutOptions) > 500, true, `${name}: a value without chartOptions`);
    }
  });
});
