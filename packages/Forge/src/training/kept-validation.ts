import * as DG from 'datagrok-api/dg';
import {ModelTask} from '../generated/db';
import {ClassProbabilities, maskedProbabilities, metricsOf, MetricValues} from '../metrics/metrics';
import {replayPostprocessing} from '../preparation/pipeline';
import {PreparationOptions} from '../preparation/preparation-options';
import {validationFolds, ValidationScheme} from './k-fold';
import {TrainingRequest, TrainingResult} from './train-model';

/** What a training keeps of its validation for a comparison: the out-of-fold predictions of the request rows, their
 * probabilities and folds, the options of its cut and the table rows the request rows are. References, no copies. */
export interface KeptValidation {
  task: ModelTask;
  /** The prepared target of the request rows. */
  actual: DG.Column;
  prediction: DG.Column;
  probabilities?: ClassProbabilities;
  /** Each request row's fold; -1 for a row of no fold (the fit rows of a hold out). */
  fold: Int32Array;
  options: PreparationOptions;
  /** The table row of each request row; null when every table row is a request row. */
  tableRows: Int32Array | null;
  positiveClass?: string;
  scheme: ValidationScheme;
  /** The folds of k-fold cross-validation; 1 for a hold out. */
  folds: number;
  skippedRows: number;
}

/** The rows a model was measured on, in table order: their table rows, folds and request rows. */
export interface EvaluatedRows { tableRows: Int32Array; folds: Int32Array; requestRows: Int32Array }

const labelsCache = new WeakMap<KeptValidation, DG.Column>();
const evaluatedCache = new WeakMap<KeptValidation, EvaluatedRows>();
const foldMetricsCache = new WeakMap<KeptValidation, MetricValues[]>();

/** The validation [result] of [request] keeps; undefined without the folds of its rows. */
export function keptValidationOf(result: TrainingResult, request: TrainingRequest): KeptValidation | undefined {
  const {fold, prediction, probabilities} = result.outOfFold;
  if (fold === undefined)
    return undefined;
  const {positiveClass} = result.metrics;
  return {task: result.task, actual: result.actual, prediction, ...(probabilities === undefined ? {} : {probabilities}),
    fold, options: result.options, tableRows: request.keptRows === null ? null : request.keptRows.getSelectedIndexes(),
    ...(positiveClass === undefined ? {} : {positiveClass}), scheme: request.validation.scheme,
    folds: validationFolds(request.validation), skippedRows: result.options.missingValues?.skippedRows ?? 0};
}

/** The out-of-fold labels at the kept cut. */
export function validationLabelsOf(v: KeptValidation): DG.Column {
  let labels = labelsCache.get(v);
  if (labels === undefined) {
    labels = replayPostprocessing(v.prediction, v.options, v.probabilities);
    labelsCache.set(v, labels);
  }
  return labels;
}

/** The rows of a fold where both the target and the label have a value. */
export function evaluatedRowsOf(v: KeptValidation): EvaluatedRows {
  const cached = evaluatedCache.get(v);
  if (cached !== undefined)
    return cached;
  const labels = validationLabelsOf(v);
  const requestRows: number[] = [];
  for (let r = 0; r < v.fold.length; r++) {
    if (v.fold[r] >= 0 && !v.actual.isNone(r) && !labels.isNone(r))
      requestRows.push(r);
  }
  const rows = Int32Array.from(requestRows);
  const tableRows = v.tableRows;
  const evaluated = {requestRows: rows, folds: rows.map((r) => v.fold[r]),
    tableRows: tableRows === null ? rows.slice() : rows.map((r) => tableRows[r])};
  evaluatedCache.set(v, evaluated);
  return evaluated;
}

/** The metrics of each fold's rows (one for a hold out), with the score metrics when there are probabilities. */
export function foldMetricsOf(v: KeptValidation): MetricValues[] {
  const cached = foldMetricsCache.get(v);
  if (cached !== undefined)
    return cached;
  const labels = validationLabelsOf(v);
  const {fold, probabilities} = v;
  const folds = fold.reduce((max, f) => Math.max(max, f), -1) + 1;
  const metrics = Array.from({length: folds}, (_, i) => {
    const mask = DG.BitSet.create(fold.length, (r) => fold[r] === i);
    return metricsOf(v.task, v.actual.clone(mask), labels.clone(mask), v.positiveClass, probabilities === undefined ?
      undefined : maskedProbabilities(probabilities, mask));
  });
  foldMetricsCache.set(v, metrics);
  return metrics;
}

/** The table row of every request row. */
export function requestRowsOf(v: KeptValidation): Int32Array {
  return v.tableRows ?? Int32Array.from({length: v.fold.length}, (_, r) => r);
}
