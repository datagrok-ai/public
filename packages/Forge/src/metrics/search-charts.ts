import * as DG from 'datagrok-api/dg';
import {dummyOutOfFold} from './dummy';
import {aucOf, classIndexesOf, classLabelMetrics, ClassMetrics, ClassProbabilities, columnsWithGaps, METRIC_LABELS,
  MetricId, MISSING_CLASS, numbersOf, probabilityOf, rowBrier, rowLogLoss} from './metrics';

/** The tolerances of a REC curve: shared by every model of a chart. */
export const REC_POINTS = 300;
/** The share of a model's errors the REC axis keeps at least, unless the mean model's largest error is smaller. */
const REC_QUANTILE = 0.95;

/** The absolute errors of [prediction] against [actual] on the rows where both have a value, ascending. */
export function sortedAbsoluteErrors(actual: DG.Column, prediction: DG.Column): Float64Array {
  const errors = new Float64Array(actual.length);
  let n = 0;
  for (let i = 0; i < actual.length; i++) {
    if (!actual.isNone(i) && !prediction.isNone(i))
      errors[n++] = Math.abs(actual.getNumber(i) - prediction.getNumber(i));
  }
  return errors.subarray(0, n).sort();
}

/** The {@link sortedAbsoluteErrors} of the out-of-fold mean model of [actual] by [fold] ({@link dummyOutOfFold}), on
 * the [mask]ed rows when given. */
export function meanModelErrors(actual: DG.Column, fold: Int32Array, isKFold: boolean, mask?: DG.BitSet):
  Float64Array {
  const prediction = dummyOutOfFold('regression', actual, fold, isKFold).prediction;
  return mask === undefined ? sortedAbsoluteErrors(actual, prediction) :
    sortedAbsoluteErrors(actual.clone(mask), prediction.clone(mask));
}

/** A reader of [col]'s values as text: a text column's by its category indexes. */
function labelReader(col: DG.Column): (i: number) => string {
  if (col.type !== DG.COLUMN_TYPE.STRING)
    return (i) => String(col.get(i));
  const [categories, indexes] = [col.categories, col.getRawData()];
  return (i) => categories[indexes[i]];
}

/** The share of [sorted] errors at most [tolerance]. */
export function shareWithin(sorted: Float64Array, tolerance: number): number {
  let [low, high] = [0, sorted.length];
  while (low < high) {
    const middle = (low + high) >> 1;
    if (sorted[middle] <= tolerance)
      low = middle + 1;
    else
      high = middle;
  }
  return sorted.length === 0 ? 0 : low / sorted.length;
}

/** The [q] quantile of [sorted] errors: the error at least a [q] share of them do not exceed. */
function quantileOf(sorted: Float64Array, q: number): number {
  return sorted.length === 0 ? 0 : sorted[Math.max(0, Math.ceil(q * sorted.length) - 1)];
}

/** The end of a REC chart's tolerance axis: the largest 95th percentile of the models' errors, but at most the mean
 * model's largest error. */
export function recAxis(models: Float64Array[], mean: Float64Array): number {
  const largest = models.reduce((max, e) => Math.max(max, quantileOf(e, REC_QUANTILE)), 0);
  return mean.length === 0 ? largest : Math.min(largest, mean[mean.length - 1]);
}

/** The REC curves of [models] and the [mean] model: {@link REC_POINTS} tolerances from 0 to {@link recAxis}, each
 * model's share of rows within each. */
export interface RecCurves { tolerances: Float64Array; shares: Float64Array[]; mean: Float64Array }

export function recCurves(models: Float64Array[], mean: Float64Array): RecCurves {
  const max = recAxis(models, mean);
  const tolerances = Float64Array.from({length: REC_POINTS}, (_, j) => max * j / (REC_POINTS - 1));
  const sharesOf = (errors: Float64Array) => tolerances.map((t) => shareWithin(errors, t));
  return {tolerances, shares: models.map(sharesOf), mean: sharesOf(mean)};
}

/** A ROC curve: one vertex per distinct score, highest first, from (0, 0) at threshold +Infinity; a row is positive
 * when its score is at least the threshold. */
export interface RocCurve { fpr: Float64Array; tpr: Float64Array; threshold: Float64Array }

/** The ROC curve of [score] for [positiveClass] of [actual] on [rows] where both have a value; the rates are 0 for a
 * class without rows. */
export function rocCurve(actual: DG.Column, score: DG.Column, positiveClass: string, rows: Int32Array): RocCurve {
  const [actualOf, values] = [labelReader(actual), numbersOf(score)];
  const paired = Array.from(rows).filter((i) => !actual.isNone(i) && !score.isNone(i))
    .sort((a, b) => values[b] - values[a]);
  const isPositive = paired.map((i) => actualOf(i) === positiveClass);
  const positives = isPositive.filter((p) => p).length;
  const negatives = paired.length - positives;
  const [fpr, tpr, threshold] = [[0], [0], [Infinity]];
  let [tp, fp] = [0, 0];
  for (let k = 0; k < paired.length;) {
    const t = values[paired[k]];
    for (; k < paired.length && values[paired[k]] === t; k++) {
      if (isPositive[k])
        tp++;
      else
        fp++;
    }
    fpr.push(negatives === 0 ? 0 : fp / negatives);
    tpr.push(positives === 0 ? 0 : tp / positives);
    threshold.push(t);
  }
  return {fpr: Float64Array.from(fpr), tpr: Float64Array.from(tpr), threshold: Float64Array.from(threshold)};
}

/** A model's working point: the rates of its [labels] against [actual] for [positiveClass] on [rows] where both have
 * a value. */
export interface WorkingPoint { fpr: number; tpr: number; sensitivity: number; specificity: number }

export function workingPoint(actual: DG.Column, labels: DG.Column, positiveClass: string, rows: Int32Array):
  WorkingPoint {
  const [actualOf, labelOf] = [labelReader(actual), labelReader(labels)];
  let [tp, fp, fn, tn] = [0, 0, 0, 0];
  for (const i of rows) {
    if (actual.isNone(i) || labels.isNone(i))
      continue;
    const [isActual, isPredicted] = [actualOf(i) === positiveClass, labelOf(i) === positiveClass];
    if (isActual && isPredicted)
      tp++;
    else if (isActual)
      fn++;
    else if (isPredicted)
      fp++;
    else
      tn++;
  }
  const sensitivity = tp + fn === 0 ? 0 : tp / (tp + fn);
  const specificity = tn + fp === 0 ? 0 : tn / (tn + fp);
  return {fpr: 1 - specificity, tpr: sensitivity, sensitivity, specificity};
}

/** One class of a model's validation rows: its rows, the correct ones, the class it is most often confused with, and
 * its value of the metric the cells show (undefined when it has none). */
export interface ClassCell { label: string; rows: number; correct: number; value?: number;
  confusedWith?: {label: string; rows: number} }

/** A model's split of its metric by class: the [cells] (the actual classes by rows, most first, then the labels it
 * predicted that no row has), the metric each cell shows ([cellMetric]), whether the main value is their average
 * ([isSplit]: false shows recall) and that average ([main]). */
export interface ClassBreakdown { cells: ClassCell[]; cellMetric: MetricId; isSplit: boolean; main?: number }

/** The metric a heat map cell shows for [metric]: recall for the accuracies and any metric without a class split. */
export function cellMetricOf(metric: MetricId): MetricId {
  return metric === 'f1' || metric === 'auc' || metric === 'logLoss' || metric === 'brier' ? metric : 'sensitivity';
}

/** Whether [metric]'s value is an average of the cells ({@link classBreakdown}). */
function isClassSplit(metric: MetricId): boolean {
  return ['balancedAccuracy', 'accuracy', 'f1', 'auc', 'logLoss', 'brier'].includes(metric);
}

/** The name of [cellMetric] in the heat map: `Recall` for sensitivity, else its label. */
export function cellLabelOf(cellMetric: MetricId): string {
  return cellMetric === 'sensitivity' ? 'Recall' : METRIC_LABELS[cellMetric];
}

/** [metric] of a model's validation rows ([actual], [labels], [probabilities]) split by class, so that the main value
 * is the cells' average: recall (Balanced accuracy: the mean over the classes with rows; Accuracy: weighted by the
 * rows), F1 (the mean over the actual and the predicted labels), AUC (the report's per class, [reportClasses], else
 * {@link aucOf}; the mean of the defined ones), log loss and Brier (the mean of the row terms on the class's rows;
 * the weighted mean); any other metric shows recall and has no main. */
export function classBreakdown(metric: MetricId, actual: DG.Column, labels: DG.Column,
  probabilities: ClassProbabilities | undefined, reportClasses: ClassMetrics[] | undefined): ClassBreakdown {
  const cellMetric = cellMetricOf(metric);
  const counts = new Map<string, {rows: number; correct: number; confused: Map<string, number>}>();
  const countsOf = (label: string) => {
    let c = counts.get(label);
    if (c === undefined) {
      c = {rows: 0, correct: 0, confused: new Map()};
      counts.set(label, c);
    }
    return c;
  };
  const [actualOf, labelOf] = [labelReader(actual), labelReader(labels)];
  for (let i = 0; i < actual.length; i++) {
    if (actual.isNone(i) || labels.isNone(i))
      continue;
    const [a, p] = [actualOf(i), labelOf(i)];
    const c = countsOf(a);
    countsOf(p);
    c.rows++;
    if (a === p)
      c.correct++;
    else
      c.confused.set(p, (c.confused.get(p) ?? 0) + 1);
  }
  const perLabel = classLabelMetrics(actual, labels);
  const rowTerms = cellMetric === 'logLoss' || cellMetric === 'brier' ?
    rowTermMeans(cellMetric, actual, probabilities) : undefined;
  const valueOf = (label: string): number | undefined => {
    if (cellMetric === 'sensitivity' || cellMetric === 'f1')
      return perLabel.get(label)?.[cellMetric];
    if (rowTerms !== undefined) {
      const t = rowTerms.get(label);
      return t === undefined ? undefined : t.sum / t.rows;
    }
    const reported = reportClasses?.find((c) => c.label === label)?.validation.auc;
    if (reported !== undefined || reportClasses !== undefined)
      return reported;
    const column = probabilities === undefined ? undefined : probabilityOf(probabilities, label);
    return column === undefined ? undefined : aucOf(actual, column, label);
  };
  const ordered = [...counts].sort(([, x], [, y]) => y.rows - x.rows);
  const cells = ordered.map(([label, {rows, correct, confused}]): ClassCell => {
    let most: {label: string; rows: number} | undefined;
    for (const [other, n] of confused) {
      if (most === undefined || n > most.rows)
        most = {label: other, rows: n};
    }
    const value = valueOf(label);
    return {label, rows, correct, ...(value === undefined ? {} : {value}),
      ...(most === undefined ? {} : {confusedWith: most})};
  });
  const isSplit = isClassSplit(metric);
  return {cells, cellMetric, isSplit, ...(isSplit ? {main: mainOf(metric, cells, rowTerms)} : {})};
}

/** The main value of [metric] from its [cells]: the weighted mean for Accuracy, log loss and Brier, else the mean of
 * the cells with a value (Balanced accuracy: the classes with rows). */
function mainOf(metric: MetricId, cells: ClassCell[], rowTerms?: Map<string, {sum: number; rows: number}>):
  number | undefined {
  if (rowTerms !== undefined) {
    let [sum, rows] = [0, 0];
    for (const t of rowTerms.values()) {
      sum += t.sum;
      rows += t.rows;
    }
    return rows === 0 ? undefined : sum / rows;
  }
  if (metric === 'accuracy') {
    const rows = cells.reduce((n, c) => n + c.rows, 0);
    return rows === 0 ? undefined : cells.reduce((n, c) => n + c.correct, 0) / rows;
  }
  const values = cells.filter((c) => metric !== 'balancedAccuracy' || c.rows > 0).map((c) => c.value)
    .filter((v): v is number => v !== undefined);
  return values.length === 0 ? undefined : values.reduce((s, v) => s + v, 0) / values.length;
}

/** Per actual class, the sum and count of the rows' log loss or Brier terms ({@link rowLogLoss}, {@link rowBrier},
 * summed over the classes) on the rows where every probability has a value. */
function rowTermMeans(metric: 'logLoss' | 'brier', actual: DG.Column, probabilities: ClassProbabilities | undefined):
  Map<string, {sum: number; rows: number}> {
  const terms = new Map<string, {sum: number; rows: number}>();
  if (probabilities === undefined || probabilities.columns.length === 0)
    return terms;
  const {classes, columns} = probabilities;
  const values = columns.map(numbersOf);
  const gapped = columnsWithGaps(columns);
  const classOf = classIndexesOf(actual, classes);
  for (let i = 0; i < classOf.length; i++) {
    const k = classOf[i];
    if (k === MISSING_CLASS || gapped.some((c) => c.isNone(i)))
      continue;
    const label = k >= 0 ? classes[k] : String(actual.get(i));
    const term = metric === 'logLoss' ? rowLogLoss(values, i, k) : rowBrier(values, i, k, -1);
    const t = terms.get(label) ?? {sum: 0, rows: 0};
    t.sum += term;
    t.rows++;
    terms.set(label, t);
  }
  return terms;
}
