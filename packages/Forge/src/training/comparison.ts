import {distributions} from '@datagrok-libraries/sci-comp/src/stats';
import {ModelTask} from '../generated/db';
import {METRIC_LABELS, MetricId, roundTo3} from '../metrics/metrics';
import {percentText, Quality, QUALITY_COLORS, QUALITY_LABELS, QualityColor, QualityState} from '../metrics/quality';
import {Insight, ModelOrigin, uncertainAction} from './insights';
import {evaluatedRowsOf, foldMetricsOf, KeptValidation} from './kept-validation';
import {compareRanked, directionOf} from './search';
import {MetricsRecord} from './train-model';

/** A model of a comparison, as the comparison's logic reads it. */
export interface ComparedModel { label: string; method: string; origin: ModelOrigin; metrics: MetricsRecord;
  quality?: Quality; validation?: KeptValidation; holdOutRows?: number }

/** The data the compared models learned from: the task, whether the target has two classes, and the target's name. */
export interface ComparisonFacts { task: ModelTask; isTwoClasses: boolean; targetName: string }

/** The verdict on the compared models from the best quality state among them: its colour, its text and, amber only,
 * `<Model>: <reason>` of the model it is about. */
export interface ComparisonVerdict { color: QualityColor; text: string; reason?: string }

/** A one-sided corrected resampled t-test of the first model against another over [folds] paired folds: [t] is
 * positive when the first is better. */
export interface PairedTest { t: number; df: number; p: number; folds: number; isNotClearlyWorse: boolean }

const MIN_TEST_FOLDS = 5;
const ALPHA = 0.05;
const MINORITY_SHARE = 0.1;
const LABEL_METRICS: readonly MetricId[] = ['accuracy', 'f1', 'balancedAccuracy', 'mcc'];
const MAE_PAIRED: readonly MetricId[] = ['rmse', 'mse', 'r2'];
const SHOWN_NAMES = 2;
const HOVER_QUALITY = 'Hover a model\'s Quality in Compared models for its reason.';
const BOTH_SIGNIFICANT = 'Both differences are larger than the error of the measurement.';
const ERROR_COST = 'Choose by what costs more: many small errors or a few large ones.';
/** The states of a model good enough to use. */
const USABLE_STATES: ReadonlySet<QualityState> = new Set(['overtrained', 'decent', 'reliable']);
const isRed = (state: QualityState) => QUALITY_COLORS[state] === 'bad';
/** The verdict's text by the best colour among the compared models. */
const VERDICT_TEXTS: Record<QualityColor, string> = {good: 'Good model found', warn: 'Good model not proven',
  bad: 'No good model'};
/** The amber states in the order the verdict's reason picks its model when the first-ranked one is not amber. */
const AMBER_ORDER: readonly QualityState[] = ['overtrained', 'uncertain', 'suspicious'];
/** The cause and the consequence of each amber rule, as the verdict's reason says them. */
const AMBER_REASONS: Partial<Record<Quality['rule'], {cause: string; consequence: string}>> = {
  moderateGap: {cause: 'Overfitting', consequence: 'noticeably worse on new rows than on training rows.'},
  fewRows: {cause: 'Too few rows', consequence: 'the score may be far off.'},
  notChecked: {cause: 'Not validated', consequence: 'no score on rows it did not see.'},
  rowsUnknown: {cause: 'Row count unknown', consequence: 'the score\'s precision is unknown.'},
  constantTarget: {cause: 'Constant target', consequence: 'the score cannot be judged.'},
  proxy: {cause: 'Possible leak', consequence: 'one feature alone predicts the target.'},
  tooGood: {cause: 'Too good to be true', consequence: 'near-perfect on new rows; check for leaks or duplicates.'},
};

/** P(T > [t]) for Student's t with [df] degrees of freedom. */
export function studentUpperTail(t: number, df: number): number {
  return 1 - distributions.studentTCdf(t, df);
}

/** The test of per-fold scores [first] against [other] of a metric in [direction] (1: higher is better), paired by
 * fold, a fold without either value dropped; [ratio] is the mean test-to-training rows ratio of the folds (Nadeau &
 * Bengio 2003). Undefined with fewer than five paired folds. */
export function foldTest(first: (number | undefined)[], other: (number | undefined)[], direction: 1 | -1,
  ratio: number): PairedTest | undefined {
  const d: number[] = [];
  for (let j = 0; j < Math.min(first.length, other.length); j++) {
    const [a, b] = [first[j], other[j]];
    if (a !== undefined && b !== undefined)
      d.push(direction * (a - b));
  }
  const k = d.length;
  if (k < MIN_TEST_FOLDS)
    return undefined;
  const mean = d.reduce((s, x) => s + x, 0) / k;
  const variance = d.reduce((s, x) => s + (x - mean) ** 2, 0) / (k - 1);
  const df = k - 1;
  const t = variance > 0 ? mean / Math.sqrt((1 / k + ratio) * variance) :
    mean > 0 ? Infinity : mean < 0 ? -Infinity : 0;
  const p = variance > 0 ? studentUpperTail(t, df) : mean > 0 ? 0 : 1;
  return {t, df, p, folds: k, isNotClearlyWorse: p >= ALPHA};
}

/** {@link foldTest} of [first] against [other] by [metric] on their kept folds, the ratio from [first]'s evaluated
 * rows. */
export function pairedTest(first: KeptValidation, other: KeptValidation, metric: MetricId): PairedTest | undefined {
  const scoresOf = (v: KeptValidation) => foldMetricsOf(v).map((m) => m[metric]);
  return foldTest(scoresOf(first), scoresOf(other), directionOf(metric), foldRatioOf(first));
}

/** The mean over the folds of a fold's evaluated rows to the others'. */
function foldRatioOf(v: KeptValidation): number {
  const {folds} = evaluatedRowsOf(v);
  const counts = new Map<number, number>();
  for (const f of folds)
    counts.set(f, (counts.get(f) ?? 0) + 1);
  const n = folds.length;
  const ratios = [...counts.values()].filter((c) => c < n).map((c) => c / (n - c));
  return ratios.length === 0 ? 0 : ratios.reduce((s, r) => s + r, 0) / ratios.length;
}

function sameArrays(a: Int32Array, b: Int32Array): boolean {
  return a.length === b.length && a.every((x, i) => x === b[i]);
}

/** Every model has a kept validation of k-fold with five folds or more, on the first model's rows and folds. */
export function canTest(models: ComparedModel[]): boolean {
  const first = models[0]?.validation;
  if (first === undefined)
    return false;
  const rows = evaluatedRowsOf(first);
  return models.every(({validation: v}) => v !== undefined && v.scheme === 'kfold' && v.folds >= MIN_TEST_FOLDS &&
    sameArrays(evaluatedRowsOf(v).tableRows, rows.tableRows) && sameArrays(evaluatedRowsOf(v).folds, rows.folds));
}

/** Whether the models with a kept validation were measured on different sets of table rows. */
export function rowSetsDiffer(models: ComparedModel[]): boolean {
  const sets = models.flatMap((m) => m.validation === undefined ? [] : [evaluatedRowsOf(m.validation).tableRows]);
  return sets.some((rows) => !sameArrays(rows, sets[0]));
}

/** [names] in a sentence: `A`, `A and B`, `A, B and C`, or `A, B and <n> more` (n of 2 or more). */
export function namesOf(names: string[]): string {
  if (names.length > SHOWN_NAMES + 1)
    return `${names.slice(0, SHOWN_NAMES).join(', ')} and ${names.length - SHOWN_NAMES} more`;
  return names.length === 1 ? names[0] : `${names.slice(0, -1).join(', ')} and ${names[names.length - 1]}`;
}

const valueOf = (m: ComparedModel, metric: MetricId) => m.metrics.validation[metric];

/** The insights of comparing [models] (ranked by [metric], the first the best): the states of the set, when every
 * model is red or Uncertain; the first model, with its state when it is red or Suspicious; under a paired test, the
 * ones that may be as good and the clearly worse ones, else that the differences were not tested; different rows and
 * models from Find or Tune; the leader by another metric when both paired tests are significant; a rare class under
 * 10% for two classes. */
export function comparisonInsights(models: ComparedModel[], metric: MetricId, facts: ComparisonFacts): Insight[] {
  const first = models[0];
  if (first === undefined)
    return [];
  const isTestable = canTest(models);
  return [...stateInsights(models, facts), ...firstInsights(models, metric, isTestable),
    ...comparabilityInsights(models, metric), ...otherLeaderInsight(models, metric, facts, isTestable),
    ...minorityInsight(first, metric, models, facts)];
}

/** The verdict on [models] (ranked, the first the best): green when any model is green, else amber when any is, else
 * red; an amber one names the first model when it is amber, else the one whose state comes first in
 * {@link AMBER_ORDER} (ties by rank), with its rule's cause and consequence. Undefined without models or when a model
 * has no quality. */
export function comparisonVerdict(models: ComparedModel[]): ComparisonVerdict | undefined {
  const judged = models.flatMap(({label, quality}) => quality === undefined ? [] : [{label, quality}]);
  if (judged.length === 0 || judged.length < models.length)
    return undefined;
  const colors = judged.map(({quality}) => QUALITY_COLORS[quality.state]);
  const color: QualityColor = colors.includes('good') ? 'good' : colors.includes('warn') ? 'warn' : 'bad';
  const text = VERDICT_TEXTS[color];
  if (color !== 'warn')
    return {color, text};
  const orderOf = ({quality}: {quality: Quality}) => {
    const i = AMBER_ORDER.indexOf(quality.state);
    return i < 0 ? AMBER_ORDER.length : i;
  };
  const model = colors[0] === 'warn' ? judged[0] : judged.reduce((best, m) => orderOf(m) < orderOf(best) ? m : best);
  const reason = AMBER_REASONS[model.quality.rule];
  return reason === undefined ? {color, text} :
    {color, text, reason: `${model.label}: ${reason.cause}: ${reason.consequence}`};
}

/** Item 1: the first model, or the ones tied with it at three decimals, with {@link leadNote}; under a test, then the
 * models that may be as good (with what to choose by while the first is usable) and the clearly worse ones, each with
 * the test's term; without one, for two models or more, that the differences were not tested. */
function firstInsights(models: ComparedModel[], metric: MetricId, isTestable: boolean): Insight[] {
  const first = models[0];
  const label = METRIC_LABELS[metric];
  const top = valueOf(first, metric);
  const tied = top === undefined ? [first] :
    models.filter((m) => valueOf(m, metric) !== undefined && roundTo3(valueOf(m, metric) ?? 0) === roundTo3(top));
  const isTied = tied.length > 1;
  const lead = `${isTied ? `${namesOf(tied.map((m) => m.label))} tie for first by ${label}` :
    `${first.label} ranks first by ${label}`}${leadNote(models, tied)}.`;
  const firstValidation = first.validation;
  if (!isTestable || firstValidation === undefined) {
    return [{text: lead}, ...(models.length < 2 ? [] : [{text: 'The differences between the models were not tested: ' +
      'that needs the same K-fold split, 5 or more folds, for every model.'}])];
  }
  const notWorse: string[] = [];
  const worse: string[] = [];
  for (const m of models.slice(1)) {
    const test = m.validation === undefined ? undefined : pairedTest(firstValidation, m.validation, metric);
    if (test !== undefined)
      (test.isNotClearlyWorse ? notWorse : worse).push(m.label);
  }
  const insights: Insight[] = [{text: lead}];
  if (notWorse.length > 0) {
    insights.push({text: `${namesOf(notWorse)} may be as good as ${first.label}: the ` +
      `difference${notWorse.length > 1 ? 's are' : ' is'} within the error of the measurement.`, term: 'pairedTest'});
    if (first.quality !== undefined && USABLE_STATES.has(first.quality.state))
      insights.push({text: 'Choose between them by speed or simplicity.'});
  }
  if (worse.length > 0) {
    insights.push({text: `${namesOf(worse)} ${worse.length === 1 ? 'is' : 'are'} clearly worse than ${first.label}: ` +
      'by more than the error of the measurement.', term: 'pairedTest'});
  }
  return insights;
}

/** The first model's state after the lead: `, but it is <State>` when it is red (then `; <B> is <State>` of the
 * first usable model, if any), `, but its score may come from a leak` when it is Suspicious; '' otherwise. Models
 * [tied] for first name it instead of `it`, or read `both are` / `all are` when every one has the same red state. */
function leadNote(models: ComparedModel[], tied: ComparedModel[]): string {
  const first = models[0];
  const isTied = tied.length > 1;
  const state = first.quality?.state;
  if (state === 'suspicious')
    return `, but ${isTied ? `${first.label}'s` : 'its'} score may come from a leak`;
  if (state === undefined || !isRed(state))
    return '';
  const usable = models.find((m) => m.quality !== undefined && USABLE_STATES.has(m.quality.state));
  const other = usable?.quality === undefined ? '' : `; ${usable.label} is ${QUALITY_LABELS[usable.quality.state]}`;
  const subject = !isTied ? 'it is' : tied.every((m) => m.quality?.state === state) ?
    `${tied.length === 2 ? 'both' : 'all'} are` : `${first.label} is`;
  return `, but ${subject} ${QUALITY_LABELS[state]}${other}`;
}

/** The items before the ranking when every model has a state: every one Uncertain (the cause when they share one,
 * then its action by the scheme they share), or every one red (the red items, then what to do: other methods, or
 * features when several methods failed); none otherwise. */
function stateInsights(models: ComparedModel[], facts: ComparisonFacts): Insight[] {
  const qualities = models.flatMap((m) => m.quality === undefined ? [] : [m.quality]);
  if (models[0].quality === undefined || qualities.length < models.length)
    return [];
  const t = facts.targetName;
  if (qualities.every((q) => q.state === 'uncertain')) {
    const rules = new Set(qualities.map((q) => q.rule));
    const [rule] = rules;
    if (rules.size > 1)
      return [{text: 'No model\'s quality can be rated.', detail: HOVER_QUALITY}];
    const causes: Partial<Record<Quality['rule'], string>> = {fewRows: 'every model was measured on too few rows',
      notChecked: 'no model was checked on new data',
      rowsUnknown: 'the saved models do not record how many rows of new data they were measured on',
      constantTarget: `${t} has one value in all rows`};
    const cause = causes[rule];
    const schemes = new Set(models.map((m) => m.validation?.scheme));
    return [{text: cause === undefined ? 'No model\'s quality can be rated.' :
      `No model's quality can be rated: ${cause}.`},
    ...uncertainAction(rule, schemes.size === 1 ? [...schemes][0] : undefined)];
  }
  if (!qualities.every((q) => isRed(q.state)))
    return [];
  return [...redInsights(models, qualities, facts), {text: new Set(models.map((m) => m.method)).size > 1 ?
    `No method did well on these features: add features that tell more about ${t}.` :
    `Add features that tell more about ${t}, or try another Method.`}];
}

/** Every model red: none clearly better than the constant answer, and none could use the features, when all are
 * Ineffective; else that every model is rated red. */
function redInsights(models: ComparedModel[], qualities: Quality[], facts: ComparisonFacts): Insight[] {
  if (qualities.every((q) => q.state === 'ineffective')) {
    return [noGainInsight(models, facts),
      {text: `None of these models could use these features to predict ${facts.targetName}.`}];
  }
  return [{text: 'Every model is rated Unreliable, Weak or Ineffective.', detail: HOVER_QUALITY}];
}

/** No model clearly better than always predicting the average, always answering the majority class, or always
 * answering the same class without one. */
function noGainInsight(models: ComparedModel[], facts: ComparisonFacts): Insight {
  if (facts.task === 'regression')
    return {text: 'No model is clearly better than always predicting the average.', term: 'meanModel'};
  const majority = models[0].quality?.majorityClass ?? models[0].metrics.majorityClass;
  return {text: `No model is clearly better than ${majority === undefined ? 'always answering the same class' :
    `always answering '${majority}'`}.`, term: 'meanModel'};
}

/** Item 3: the models checked on other rows than the first, with what to do and what makes the rows differ; then the
 * models from Find or Tune, whose score the ranking by [metric] takes as it is. */
function comparabilityInsights(models: ComparedModel[], metric: MetricId): Insight[] {
  const [first] = models;
  const base = first.validation;
  const others = base === undefined ? [] : models.filter((m) => m.validation !== undefined &&
    !sameArrays(evaluatedRowsOf(m.validation).tableRows, evaluatedRowsOf(base).tableRows));
  const selected = models.filter((m) => m.origin !== 'hand').map((m) => m.label);
  const insights: Insight[] = [];
  if (others.length > 0) {
    insights.push({text: `${namesOf(others.map((m) => m.label))} ${others.length === 1 ? 'was' : 'were'} checked on ` +
      `other rows than ${first.label}, so a higher score may come from easier rows.`,
    detail: 'The rows differ when one of these differs:', items: ['the table or its skipped rows',
      'the Scheme, the Hold-out fraction or the Split seed', 'the origin: Find and Tune set test rows aside']},
    {text: 'To compare them, train them again on the same table with the same Scheme and Split seed.'});
  }
  if (selected.length > 0) {
    insights.push({text: `${namesOf(selected)} came from Find or Tune and may score too high: ` +
      `${selected.length === 1 ? 'it is' : 'each is'} the best of several models tried on the same new data.`,
    detail: `Quality allows for this; the ranking by ${METRIC_LABELS[metric]} does not.`});
  }
  return insights;
}

/** The metric item 4 sets against [metric] and the items of its leader, by the task of [facts]; none for another
 * metric. */
function otherMetricOf(metric: MetricId, facts: ComparisonFacts):
  {other: MetricId; items: (leader: string) => Insight[]} | undefined {
  const label = METRIC_LABELS[metric];
  const {task} = facts;
  if (task === 'classification' && LABEL_METRICS.includes(metric)) {
    return {other: 'auc', items: (l) => [{text: `${l} is first by AUC-ROC but not by ${label}: its probabilities ` +
      'separate the classes better, its predicted classes score lower.', detail: BOTH_SIGNIFICANT},
    ...(facts.isTwoClasses ? [{text: `A better Classification threshold may put ${l} first.`}] : [])]};
  }
  if (task === 'regression' && MAE_PAIRED.includes(metric)) {
    return {other: 'mae', items: (l) => [{text: `${l} is first by MAE but not by ${label}: its typical error is ` +
      'smaller, its largest errors are worse.', detail: BOTH_SIGNIFICANT, note: ERROR_COST}]};
  }
  if (task === 'regression' && metric === 'mae') {
    return {other: 'rmse', items: (l) => [{text: `${l} is first by RMSE but not by MAE: its largest errors are ` +
      'smaller, its typical error is larger.', detail: BOTH_SIGNIFICANT, note: ERROR_COST}]};
  }
  return undefined;
}

/** Item 4: the leader by the other metric of {@link otherMetricOf}, when it is better by it and the first is better
 * by [metric], both significantly. */
function otherLeaderInsight(models: ComparedModel[], metric: MetricId, facts: ComparisonFacts, isTestable: boolean):
  Insight[] {
  const pair = otherMetricOf(metric, facts);
  const first = models[0];
  if (pair === undefined || !isTestable || first.validation === undefined)
    return [];
  const {other} = pair;
  const valued = models.filter((m) => valueOf(m, other) !== undefined);
  const leader = [...valued].sort(compareRanked(directionOf(other),
    (m) => ({value: valueOf(m, other) ?? 0, method: m.label})))[0];
  if (leader === undefined || leader === first || leader.validation === undefined)
    return [];
  const byOther = pairedTest(leader.validation, first.validation, other);
  const byMetric = pairedTest(first.validation, leader.validation, metric);
  if (byOther === undefined || byMetric === undefined || byOther.isNotClearlyWorse || byMetric.isNotClearlyWorse)
    return [];
  return pair.items(leader.label);
}

/** Item 5: the smaller of two classes under 10% of the first model's evaluated rows; then, when it is the positive
 * class, to rank by Average precision (unless [metric] is it or no model has it), else that the metrics of one class
 * describe the other class. */
function minorityInsight(first: ComparedModel, metric: MetricId, models: ComparedModel[], facts: ComparisonFacts):
  Insight[] {
  if (!facts.isTwoClasses)
    return [];
  const counts = classRowsOf(first);
  const total = [...counts.values()].reduce((s, n) => s + n, 0);
  if (counts.size !== 2 || total === 0)
    return [];
  const [[minority, rows]] = [...counts].sort(([, a], [, b]) => a - b);
  const share = rows / total;
  if (share >= MINORITY_SHARE)
    return [];
  const positive = first.validation?.positiveClass ?? first.metrics.positiveClass;
  const isRanked = positive === minority && metric !== 'averagePrecision' &&
    models.some((m) => valueOf(m, 'averagePrecision') !== undefined);
  const next: Insight[] = isRanked ? [{text: `AUC-ROC can stay high while most rows predicted as '${minority}' are ` +
    'wrong: set Rank by to Average precision.'}] : positive !== undefined && positive !== minority ?
    [{text: `The metrics of one class (Recall, Precision, Average precision) describe '${positive}', not the rare ` +
      'class.'}] : [];
  return [{text: `'${minority}' is rare: ${percentText(share)} of the new data.`}, ...next];
}

/** The evaluated rows of each class of [model]: from its kept validation, else its record's. */
function classRowsOf(model: ComparedModel): Map<string, number> {
  const v = model.validation;
  if (v === undefined)
    return new Map(Object.entries(model.metrics.classRows?.validation ?? {}));
  const counts = new Map<string, number>();
  for (const r of evaluatedRowsOf(v).requestRows) {
    const label = String(v.actual.get(r));
    counts.set(label, (counts.get(label) ?? 0) + 1);
  }
  return counts;
}
