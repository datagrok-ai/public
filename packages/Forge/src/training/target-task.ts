import * as DG from 'datagrok-api/dg';
import {ModelTask} from '../generated/db';
import {taskOf} from '../metrics/metrics';
import {classColumnOf, classesOf, intClassesOf} from '../preparation/class-column';
import {measureOf} from './measure-column';

/** The tasks a model learns, in the order the API's messages list them. */
export const TASKS: readonly ModelTask[] = ['classification', 'regression'];

export function isModelTask(value: unknown): value is ModelTask {
  return TASKS.some((t) => t === value);
}

/** The most classes a text target may have. */
export const MAX_CLASSES = 100;
/** The most distinct values an integer target may have to be classified. */
export const MAX_INTEGER_CLASSES = 20;
/** The most classes a target may have for live retraining. */
export const MAX_LIVE_CLASSES = 50;
/** Above this share of different values among the non-empty rows a column is ID-like. */
export const UNIQUE_SHARE = 0.8;

/** The distinct non-empty values of [col]. */
export function distinctValues(col: DG.Column): number {
  return col.type === DG.COLUMN_TYPE.STRING ? classesOf(col).length : col.stats.uniqueCount;
}

/** The share of different values in [col]: its [n] distinct non-empty values over its non-empty rows; 0 for a column
 * without values. Above {@link UNIQUE_SHARE} the column is ID-like. */
export function uniqueShare(col: DG.Column, n: number = distinctValues(col)): number {
  const m = col.stats.valueCount;
  return m === 0 ? 0 : n / m;
}

/** The tasks a target allows: an integer target with 2 to {@link MAX_INTEGER_CLASSES} values, not ID-like and not
 * named like a measurement ({@link measureOf}), may be classified or a regression ([isChoosable], the default
 * classification for two values); any other target has one task, its type's, and an integer one the [reason] it cannot
 * be classified. [values] are an integer target's distinct values. */
export interface TargetTasks {
  isChoosable: boolean;
  task: ModelTask;
  values: number;
  reason?: string;
}

export function targetTasksOf(target: DG.Column): TargetTasks {
  const task = taskOf(target);
  if (target.type !== DG.COLUMN_TYPE.INT)
    return {isChoosable: false, task, values: 0};
  const n = distinctValues(target);
  const reason = classesReason(target, n);
  return reason !== undefined ? {isChoosable: false, task, values: n, reason} :
    {isChoosable: true, task: n === 2 ? 'classification' : 'regression', values: n};
}

/** The column a model of [task] learns: the class column of a classified integer [target], else [target] itself. */
export function taskTargetOf(target: DG.Column, task: ModelTask): DG.Column {
  return task === 'classification' && target.type === DG.COLUMN_TYPE.INT ? classColumnOf(target) : target;
}

/** The classes of the column a model of [task] learns ({@link taskTargetOf}) without building it: a classified
 * integer target's values ascending, a text or yes/no target's classes, none for any other. */
export function classesOfTask(target: DG.Column, task: ModelTask): string[] {
  if (task === 'classification' && target.type === DG.COLUMN_TYPE.INT)
    return intClassesOf(target).map(String);
  return target.isCategorical ? classesOf(target) : [];
}

/** The refusal of a classification of the target [name] with only one value. */
export function onlyOneValue(name: string): string {
  return `'${name}' has only one value; a classifier needs at least two.`;
}

/** Why an integer [target] with [n] distinct values cannot be split into classes; undefined when it can. */
function classesReason(target: DG.Column, n: number): string | undefined {
  const t = target.name;
  const share = uniqueShare(target, n);
  if (n < 2)
    return onlyOneValue(t);
  if (share === 1)
    return `Every value of '${t}' is different, so it cannot be split into classes.`;
  if (n > MAX_INTEGER_CLASSES) {
    return `'${t}' has ${n} different values: too many to be classes ` +
      `(at most ${MAX_INTEGER_CLASSES} for an integer target).`;
  }
  if (share > UNIQUE_SHARE)
    return `Almost every value of '${t}' is different, so it cannot be split into classes.`;
  const measure = n > 2 ? measureOf(target) : undefined;
  if (measure !== undefined)
    return `'${t}' is named like a measurement (${measure}). To classify it, change its type to string.`;
  return undefined;
}

/** Why a model of [task] cannot learn to predict [target]: the target does not allow the task, its values are almost
 * all different, or a text target has more than {@link MAX_CLASSES} classes; undefined when none holds. */
export function targetProblem(target: DG.Column, task: ModelTask): string | undefined {
  const refusal = taskRefusal(target, task);
  if (refusal !== undefined)
    return refusal;
  if (!target.isCategorical)
    return undefined;
  const n = distinctValues(target);
  if (uniqueShare(target, n) > UNIQUE_SHARE) {
    return `Almost every value of '${target.name}' is different, so a model cannot learn to predict it. ` +
      'Choose another target.';
  }
  if (target.type === DG.COLUMN_TYPE.STRING && n > MAX_CLASSES) {
    return `'${target.name}' has ${n} different values: too many to be classes (at most ${MAX_CLASSES}). ` +
      'Choose another target.';
  }
  return undefined;
}

/** Why [target] does not allow [task]: a text or yes/no target is only classified, a decimal one only a regression, an
 * integer one is classified only when {@link targetTasksOf} gives no reason against it. */
function taskRefusal(target: DG.Column, task: ModelTask): string | undefined {
  const t = target.name;
  const refused = `The task '${task}' does not fit '${t}'.`;
  if (target.isCategorical) {
    return task === 'classification' ? undefined :
      `${refused} '${t}' holds text or yes/no values, so it can only be classified.`;
  }
  if (task !== 'classification')
    return undefined;
  if (target.type === DG.COLUMN_TYPE.INT) {
    const {reason} = targetTasksOf(target);
    return reason === undefined ? undefined : `${refused} ${reason}`;
  }
  return target.type === DG.COLUMN_TYPE.FLOAT || target.type === DG.COLUMN_TYPE.QNUM ?
    `${refused} '${t}' holds decimal numbers, so it can only be a regression.` : undefined;
}
