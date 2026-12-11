import * as DG from 'datagrok-api/dg';

/** The summary statistics compared between the actual and the predicted values, in the built-in tool's order. */
export const STATISTIC_IDS =
  ['min', 'max', 'med', 'avg', 'stdev', 'variance', 'skew', 'kurt', 'q1', 'q2', 'q3'] as const;
type StatisticId = typeof STATISTIC_IDS[number];

interface StatisticRow { id: StatisticId; actual: number; predicted: number }

/** Each statistic of [actual] and of [predicted]; `q2` is the median, listed again as the built-in tool did. */
export function statisticsOf(actual: DG.Column, predicted: DG.Column): StatisticRow[] {
  const actualStats = DG.Stats.fromColumn(actual);
  const predictedStats = DG.Stats.fromColumn(predicted);
  return STATISTIC_IDS.map((id) => ({id, actual: actualStats[id], predicted: predictedStats[id]}));
}

/** A float column `residuals`: [prediction] minus [target] per row, empty where either value is. */
export function residualsOf(target: DG.Column, prediction: DG.Column): DG.Column {
  const values = Float32Array.from({length: target.length}, (_, i) =>
    target.isNone(i) || prediction.isNone(i) ? DG.FLOAT_NULL : prediction.getNumber(i) - target.getNumber(i));
  return DG.Column.fromFloat32Array('residuals', values);
}
