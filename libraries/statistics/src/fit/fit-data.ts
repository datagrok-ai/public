/* eslint-disable valid-jsdoc */
import * as DG from 'datagrok-api/dg';

import {
  FitErrorModel,
  getFittedCurve,
  FitStatistics,
  FitConfidenceIntervals,
  IFitPoint,
  IFitChartData,
  IFitSeries,
  fitChartDataProperties,
  IFitChartOptions,
  FitErrorModelType,
  LogOptions,
} from './fit-curve';
import {Fit, FitFunction, fitSeries, fitSeriesProperties, getStatistic,
  getCurveConfidenceIntervals, getOrCreateFitFunction} from './fit-engine';
import {getDataPoints} from './fit-points';

/** Creates new object with the default values specified in {@link properties} */
function createFromProperties(properties: DG.Property[]): any {
  const o: any = {};
  for (const p of properties) {
    if (p.defaultValue !== null)
      o[p.name] = p.defaultValue;
  }
  return o;
}

// TODO: set column with fit readonly value (in detectors) - try to only show chart - remove editable or prevent it??
/** Creates default {@link IFitChartData} object */
export function createDefaultChartData(): IFitChartData {
  return {
    chartOptions: createFromProperties(fitChartDataProperties),
    seriesOptions: createFromProperties(fitSeriesProperties),
  };
}

/** Returns points arrays from {@link IFitPoint} array */
export function getPointsArrays(points: IFitPoint[]): {xs: number[], ys: number[]} {
  const xs: number[] = [];
  const ys: number[] = [];
  for (let i = 0; i < points.length; i++) {
    xs[i] = points[i].x;
    ys[i] = points[i].y;
  }
  return {xs: xs, ys: ys};
}

function changeBounds(bounds: DG.Rect, chartOptions: IFitChartOptions): DG.Rect {
  // an edge that is set is exact; the rest keep their padding, so setting one edge does not
  // pull the opposite one onto the outermost point and cut the curve that overshoots it
  const padded = padBounds(bounds, chartOptions);
  let x = padded.x;
  let y = padded.y;
  let width = padded.width;
  let height = padded.height;

  if (chartOptions.minX != null && chartOptions.minX <= bounds.maxX &&
    ((!chartOptions.logX) || (chartOptions.logX && chartOptions.minX > 0))) {
    width += x - chartOptions.minX;
    x = chartOptions.minX;
  }
  if (chartOptions.maxX != null && chartOptions.maxX >= bounds.minX &&
    ((!chartOptions.logX) || (chartOptions.logX && chartOptions.maxX > 0)))
    width += chartOptions.maxX - (x + width);
  if (chartOptions.minY != null && chartOptions.minY <= bounds.maxY &&
    ((!chartOptions.logY) || (chartOptions.logY && chartOptions.minY > 0))) {
    height += y - chartOptions.minY;
    y = chartOptions.minY;
  }
  if (chartOptions.maxY != null && chartOptions.maxY >= bounds.minY &&
    ((!chartOptions.logY) || (chartOptions.logY && chartOptions.maxY > 0)))
    height += chartOptions.maxY - (y + height);

  return new DG.Rect(x, y, width, height);
}

function padBounds(bounds: DG.Rect, chartOptions: IFitChartOptions, ratio = 0.05): DG.Rect {
  let left = bounds.left;
  let right = bounds.right;
  let top = bounds.top;
  let bottom = bounds.bottom;

  if (chartOptions.logX) {
    left = left > 0 ? left / (1 + ratio) : left;
    right = right * (1 + ratio);
  }
  else {
    const dx = bounds.width * ratio;
    left -= dx;
    right += dx;
  }
  if (chartOptions.logY) {
    top = top > 0 ? top / (1 + ratio) : top;
    bottom = bottom * (1 + ratio);
  }
  else {
    const dy = bounds.height * ratio;
    top -= dy;
    bottom += dy;
  }

  return new DG.Rect(left, top, right - left, bottom - top);
}

/** Returns the bounds of an {@link IFitChartData} object. Without `chartOptions` (optional in the cell's JSON, and
 * a value drawn outside a grid has no column options to fill them in), the defaults: the points padded by 5%. */
export function getChartBounds(chartData: IFitChartData): DG.Rect {
  const o = chartData.chartOptions ?? {};
  if (!chartData.series?.length || chartData.series.length === 0)
    return new DG.Rect(0, 0, 1, 1);
  else {
    const {xs, ys} = getPointsArrays(chartData.series[0].points);
    let bounds = DG.Rect.fromXYArrays(xs, ys);
    for (let i = 1; i < chartData.series!.length; i++) {
      const {xs, ys} = getPointsArrays(chartData.series[i].points);
      if (xs.some((x) => x === undefined) || ys.some((y) => y === undefined))
        continue;
      bounds = bounds.union(DG.Rect.fromXYArrays(xs, ys));
    }
    return changeBounds(bounds, o);
  }
}

/** Returns series fit function */
export function getSeriesFitFunction(series: IFitSeries): FitFunction {
  return getOrCreateFitFunction(series.fitFunction!);
}

/** Returns a curve function, either using the pre-computed parameters or by fitting on-the-fly */
export function getCurve(series: IFitSeries, fitFunc: FitFunction): (x: number) => number {
  const params = new Float32Array(series.parameters?.length!);
  params.set(series.parameters!);
  return getFittedCurve(fitFunc.y, params);
}

/** Returns series confidence interval functions */
export function getSeriesConfidenceInterval(series: IFitSeries, fitFunc: FitFunction, userParamsFlag: boolean,
  dataPoints?: {x: number[], y: number[]}, logOptions?: LogOptions): FitConfidenceIntervals {
  dataPoints ??= getDataPoints(series, logOptions, userParamsFlag);
  const source = series.parameters ?? fitSeries(series, fitFunc, dataPoints, logOptions).parameters;
  if (logOptions?.logX)
    fitFunc = fitFunc.onLogX();
  const params = new Float32Array(source.length);
  params.set(source);
  return getCurveConfidenceIntervals(dataPoints, params, fitFunc.y, 0.05,
    series.errorModel ?? FitErrorModel.CONSTANT as FitErrorModelType);
}

/** The typed fit of a series, fitting on the fly when parameters are not supplied. */
export function getSeriesFit<T extends Fit>(series: IFitSeries, fitFunc: FitFunction<T>,
  dataPoints?: {x: number[], y: number[]}, logOptions?: LogOptions): T {
  dataPoints ??= getDataPoints(series, logOptions, false);
  // never written back: they are in fit space, and the series contract is data space
  const source = series.parameters ?? fitSeries(series, fitFunc, dataPoints, logOptions).parameters;
  if (logOptions?.logX)
    fitFunc = fitFunc.onLogX();
  const params = new Float32Array(source.length);
  params.set(source);
  return fitFunc.fillParams({fittedCurve: getFittedCurve(fitFunc.y, params), parameters: params},
    series, dataPoints, logOptions);
}

/** Series statistics in the legacy {@link FitStatistics} shape. Prefer {@link getSeriesFit}. */
export function getSeriesStatistics(series: IFitSeries, fitFunc: FitFunction, dataPoints?: {x: number[], y: number[]},
  logOptions?: LogOptions): FitStatistics {
  return toFitStatistics(getSeriesFit(series, fitFunc, dataPoints, logOptions));
}

export const X_SPACE_STATISTICS = ['ic50', 'ec50'];
// The y asymptotes stay in the space they were fitted in: a stored bottom of 0 has no finite
// logarithm, so the forward and inverse maps could never be exact inverses.
export const Y_SPACE_STATISTICS: string[] = [];
/** Derived by {@link toDataSpace}, so unavailable to anything that skips the conversion. */
export const DATA_SPACE_DERIVED_STATISTICS = ['pIC50'];

/** A copy of the series with its parameters in fit space, the exact inverse of {@link toDataSpace}.
 * The copy matters: the parsed chart data is shared between the renderer and the statistics. */
export function seriesInFitSpace(series: IFitSeries, logOptions?: LogOptions): IFitSeries {
  if (!series.parameters || (!logOptions?.logX && !logOptions?.logY))
    return series;
  const fields = getSeriesFitFunction(series).statisticFields;
  const parameters = [...series.parameters];
  let converted = false;
  for (let i = 0; i < parameters.length && i < fields.length; i++) {
    const inFitSpace = (logOptions.logX && X_SPACE_STATISTICS.includes(fields[i])) ||
      (logOptions.logY && Y_SPACE_STATISTICS.includes(fields[i]));
    if (inFitSpace && parameters[i] > 0) {
      parameters[i] = Math.log10(parameters[i]);
      converted = true;
    }
  }
  return converted ? {...series, parameters} : series;
}

/** Converts a fit back to data space. Everything shown to a user passes through here exactly once,
 * and aggregation happens before it. */
export function toDataSpace<T extends Fit>(fit: T, logOptions?: LogOptions): T {
  const fields = fit as {[key: string]: any};
  const unlog = (names: string[]) => {
    for (const name of names) {
      if (typeof fields[name] === 'number')
        fields[name] = Math.pow(10, fields[name]);
    }
  };
  if (logOptions?.logX)
    unlog(X_SPACE_STATISTICS);
  if (logOptions?.logY)
    unlog(Y_SPACE_STATISTICS);
  // pIC50 is defined off the molar concentration, so it can only be derived once ic50 is in data space
  if (typeof fields.ic50 === 'number' && fields.ic50 > 0)
    fields.pIC50 = -Math.log10(fields.ic50);
  return fit;
}

/** Maps a typed fit onto the legacy {@link FitStatistics} shape. */
export function toFitStatistics(fit: Fit): FitStatistics {
  return {
    rSquared: getStatistic(fit, 'rSquared'),
    auc: getStatistic(fit, 'auc'),
    interceptX: getStatistic(fit, 'interceptX'),
    interceptY: getStatistic(fit, 'interceptY'),
    slope: getStatistic(fit, 'slope'),
    top: getStatistic(fit, 'top'),
    bottom: getStatistic(fit, 'bottom'),
  };
}
