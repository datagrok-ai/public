import * as DG from 'datagrok-api/dg';
import {ModelTask} from '../generated/db';
import {ClassProbabilities, classesOf} from './metrics';

export interface DummyPrediction { prediction: DG.Column; probabilities?: ClassProbabilities;
  /** A classifier's label, when one dummy predicts every row ({@link dummyOf}). */
  label?: string }

/** What a dummy learns from its fit rows: the rows per class, or the sum and the count of the values. */
interface Tally { counts: Float64Array; sum: number; n: number }

/** One dummy fitted on every row of [fitTarget], predicting [rowCount] rows. */
export function dummyOf(task: ModelTask, fitTarget: DG.Column, rowCount: number): DummyPrediction {
  return dummyFit(task, fitTarget)(rowCount);
}

/** One dummy fitted on every row of [fitTarget]: its prediction of any number of rows. */
export function dummyFit(task: ModelTask, fitTarget: DG.Column): (rowCount: number) => DummyPrediction {
  const classes = task === 'regression' ? [] : classesOf(fitTarget);
  const [tally] = tallyOf(fitTarget, classes, new Int32Array(fitTarget.length).fill(-1), 1);
  return (rowCount) => {
    const prediction = predictionOf(task, classes, [tally], new Int32Array(rowCount));
    return task === 'regression' ? prediction : {...prediction, label: classes[majorityOf(tally.counts)]};
  };
}

/** The out-of-fold dummy of [target]: a row of fold f >= 0 is predicted by a dummy fitted on the rows of the other
 * folds ([isKFold]) or on the rows of fold -1 (a hold out); a row of fold -1 is null. */
export function dummyOutOfFold(task: ModelTask, target: DG.Column, fold: Int32Array, isKFold: boolean):
  DummyPrediction {
  const classes = task === 'regression' ? [] : classesOf(target);
  const folds = fold.reduce((max, f) => Math.max(max, f), -1) + 1;
  const tallies = tallyOf(target, classes, fold, folds + 1);
  const total = sumOf(tallies, classes.length);
  const fits = Array.from({length: folds}, (_, f) => isKFold ? differenceOf(total, tallies[f + 1]) : tallies[0]);
  return predictionOf(task, classes, fits, fold);
}

/** The tallies of [target]'s non-empty rows by [fold] + 1 (index 0 is fold -1). */
function tallyOf(target: DG.Column, classes: string[], fold: Int32Array, size: number): Tally[] {
  const index = new Map(classes.map((c, k) => [c, k]));
  const tallies = Array.from({length: size}, () => ({counts: new Float64Array(classes.length), sum: 0, n: 0}));
  for (let i = 0; i < target.length; i++) {
    if (target.isNone(i))
      continue;
    const tally = tallies[fold[i] + 1];
    tally.n++;
    if (classes.length === 0)
      tally.sum += target.getNumber(i);
    else {
      const k = index.get(String(target.get(i)));
      if (k !== undefined)
        tally.counts[k]++;
    }
  }
  return tallies;
}

function sumOf(tallies: Tally[], classes: number): Tally {
  const total: Tally = {counts: new Float64Array(classes), sum: 0, n: 0};
  for (const t of tallies) {
    total.sum += t.sum;
    total.n += t.n;
    for (let k = 0; k < classes; k++)
      total.counts[k] += t.counts[k];
  }
  return total;
}

function differenceOf(total: Tally, part: Tally): Tally {
  return {counts: total.counts.map((c, k) => c - part.counts[k]), sum: total.sum - part.sum, n: total.n - part.n};
}

/** The most frequent class; a tie goes to the earlier class. */
function majorityOf(counts: Float64Array): number {
  let best = 0;
  for (let k = 1; k < counts.length; k++) {
    if (counts[k] > counts[best])
      best = k;
  }
  return best;
}

/** A row of fold f >= 0 ([fold]) predicted by the dummy of [fits][f], a row of fold -1 null. */
function predictionOf(task: ModelTask, classes: string[], fits: Tally[], fold: Int32Array): DummyPrediction {
  if (task === 'regression') {
    const means = fits.map((t) => t.n === 0 ? DG.FLOAT_NULL : t.sum / t.n);
    return {prediction: DG.Column.fromFloat32Array('dummy',
      Float32Array.from(fold, (f) => f < 0 ? DG.FLOAT_NULL : means[f]))};
  }
  const labels = fits.map((t) => t.n === 0 ? null : classes[majorityOf(t.counts)]);
  const prediction = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'dummy',
    Array.from(fold, (f) => f < 0 ? null : labels[f]));
  const columns = classes.map((c, k) => DG.Column.fromFloat32Array(c, Float32Array.from(fold, (f) =>
    f < 0 || fits[f].n === 0 ? DG.FLOAT_NULL : fits[f].counts[k] / fits[f].n)));
  return {prediction, probabilities: {classes, columns}};
}
