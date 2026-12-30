import * as DG from 'datagrok-api/dg';
import type {IFitChartData, IFitPoint, IFitSeries} from '@datagrok-libraries/statistics/src/fit/fit-curve';

import {KineticsResult} from './kinetics-result';

/** Points per drawn line: a grid cell is a few hundred pixels wide at most. */
const MAX_CELL_POINTS = 120;

interface Trace {analyte: string; cycle: number; time: number[]; signal: (number | null)[]; fitted: (number | null)[]}

function tracesOf(r: KineticsResult): Trace[] {
  const t = r.curves;
  const col = (n: string) => t.columns[t.names.indexOf(n)] ?? [];
  const [sample, trace, time, signal, fitted] = ['sample', 'trace', 'time', 'signal', 'fitted'].map(col);
  const byKey = new Map<string, Trace>();
  for (let i = 0; i < trace.length; i++) {
    const key = `${sample[i]}\u0000${trace[i]}`;
    let tr = byKey.get(key);
    if (!tr) {
      const cycle = parseInt(String(trace[i]).replace(/^Cycle /, ''), 10);
      byKey.set(key, tr = {analyte: String(sample[i]), cycle, time: [], signal: [], fitted: []});
    }
    tr.time.push(time[i] as number);
    tr.signal.push(signal[i] as number | null);
    tr.fitted.push(fitted[i] as number | null);
  }
  return [...byKey.values()].sort((a, b) => a.cycle - b.cycle);
}

function points(time: number[], y: (number | null)[]): IFitPoint[] {
  const step = Math.max(1, Math.ceil(time.length / MAX_CELL_POINTS));
  const out: IFitPoint[] = [];
  for (let i = 0; i < time.length; i += step) {
    if (y[i] !== null && Number.isFinite(y[i]))
      out.push({x: time[i], y: y[i]!});
  }
  return out;
}

/** Measured and fitted response of each trace as lines Curves draws as given: `connectDots` without a
 * fit line turns Curves' own fitting off, so the cell shows the curve Crux fitted, whatever the model. */
function chart(traces: Trace[]): string {
  // a failed fit returns its traces without fitted values: Curves draws an empty series as an error
  const series: IFitSeries[] = traces.flatMap((tr, k): IFitSeries[] => {
    const color = DG.Color.toHtml(DG.Color.getCategoricalColor(k));
    return [
      {name: `Cycle ${tr.cycle}`, points: points(tr.time, tr.signal), pointColor: color},
      {name: `Cycle ${tr.cycle} fitted`, points: points(tr.time, tr.fitted),
        pointColor: DG.Color.toHtml(DG.Color.black)},
    ];
  }).filter((s) => s.points.length > 1);
  if (series.length === 0)
    return '';
  const data: IFitChartData = {
    chartOptions: {xAxisName: 'Time (s)', yAxisName: 'Response (RU)', logX: false, logY: false, showStatistics: [],
      showLegend: false},
    seriesOptions: {connectDots: true, showFitLine: false, showPoints: '', clickToToggle: false},
    series,
  };
  return JSON.stringify(data);
}

/** A column of Curves cells (semantic type `fit`). */
export function sensorgramColumn(cells: string[]): DG.Column {
  const col = DG.Column.fromStrings('Sensorgram', cells);
  col.semType = 'fit';
  col.meta.cellRenderer = 'fit';
  return col;
}

/** Per analyte of `r`, in `r.analytes` order: its fitted cycles, measured and fitted, in one cell. */
export function analyteSensorgrams(r: KineticsResult): string[] {
  const traces = tracesOf(r);
  return r.analytes.map((a) => {
    const own = traces.filter((t) => t.analyte === a.analyte);
    return chart(own);
  });
}

/** Per cycle, keyed by cycle number: that cycle measured and fitted; cycles left out of the fit have none. */
export function cycleSensorgrams(r: KineticsResult): Map<number, string> {
  return new Map(tracesOf(r).map((t) => [t.cycle, chart([t])]));
}
