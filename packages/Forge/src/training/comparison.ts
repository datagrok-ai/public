import {distributions} from '@datagrok-libraries/sci-comp/src/stats';
import {ModelTask} from '../generated/db';
import {METRIC_LABELS, MetricId, roundTo3} from '../metrics/metrics';
import {percentDown, Quality, QUALITY_COLORS, QUALITY_LABELS, QualityColor, QualityState} from '../metrics/quality';
import {Insight} from './insights';
import {evaluatedRowsOf, foldMetricsOf, KeptValidation} from './kept-validation';
import {compareRanked, directionOf} from './search';
import {MetricsRecord} from './train-model';

/** How a model's settings came: found by the best model search, tuned, or set by hand. */
export type ModelOrigin = 'found' | 'tuned' | 'hand';

/** A model of a comparison, as the comparison's logic reads it. */
export interface ComparedModel { label: string; method: string; origin: ModelOrigin; metrics: MetricsRecord;
  quality?: Quality; validation?: KeptValidation; holdOutRows?: number }

/** The data the compared models learned from: the task and whether the target has two classes. */
export interface ComparisonFacts { task: ModelTask; isTwoClasses: boolean }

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
const DIFFERENT_ROWS = 'Models used different rows: compare with care.';
const SELECTED_MODELS = 'Found and tuned models may look better than they are.';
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
 * ones not clearly worse, or else the clearly worse ones, as an item of their own with the test's term; different
 * rows; selected models; the leader by another metric when both paired tests are significant; a minority class under
 * 10% for two classes. */
export function comparisonInsights(models: ComparedModel[], metric: MetricId, facts: ComparisonFacts): Insight[] {
  const first = models[0];
  if (first === undefined)
    return [];
  const isTestable = canTest(models);
  return [...stateInsights(models, facts), ...firstInsights(models, metric, isTestable),
    ...comparabilityInsights(models), ...otherLeaderInsight(models, metric, facts, isTestable),
    ...minorityInsight(first, facts)];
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
 * models not clearly worse, or else the clearly worse ones, with the test's term. */
function firstInsights(models: ComparedModel[], metric: MetricId, isTestable: boolean): Insight[] {
  const first = models[0];
  const label = METRIC_LABELS[metric];
  const top = valueOf(first, metric);
  const tied = top === undefined ? [first] :
    models.filter((m) => valueOf(m, metric) !== undefined && roundTo3(valueOf(m, metric) ?? 0) === roundTo3(top));
  const isTied = tied.length > 1;
  const lead = `${isTied ? `${namesOf(tied.map((m) => m.label))} tie for first by ${label}` :
    `${first.label} ranks first by ${label}`}${leadNote(models, isTied)}.`;
  const firstValidation = first.validation;
  if (!isTestable || firstValidation === undefined)
    return [{text: lead}];
  const notWorse: string[] = [];
  const worse: string[] = [];
  for (const m of models.slice(1)) {
    const test = m.validation === undefined ? undefined : pairedTest(firstValidation, m.validation, metric);
    if (test !== undefined)
      (test.isNotClearlyWorse ? notWorse : worse).push(m.label);
  }
  if (notWorse.length === 0) {
    return [{text: lead}, ...(worse.length === 0 ? [] : [{text: `${namesOf(worse)} ${worse.length === 1 ? 'is' :
      'are'} clearly worse than ${first.label}.`, term: 'pairedTest' as const}])];
  }
  const verb = notWorse.length === 1 ? 'is' : 'are';
  return [{text: lead}, {text: `${namesOf(notWorse)} ${verb} not clearly worse than ${first.label}.`,
    term: 'pairedTest'}];
}

/** The first model's state after the lead: `, but it is <State>` when it is red (then `; <B> is <State>` of the
 * first usable model, if any), `, but its score may come from a leak` when it is Suspicious; '' otherwise. [isTied]
 * names it instead of `it`. */
function leadNote(models: ComparedModel[], isTied: boolean): string {
  const first = models[0];
  const state = first.quality?.state;
  if (state === 'suspicious')
    return `, but ${isTied ? `${first.label}'s` : 'its'} score may come from a leak`;
  if (state === undefined || !isRed(state))
    return '';
  const usable = models.find((m) => m.quality !== undefined && USABLE_STATES.has(m.quality.state));
  const other = usable?.quality === undefined ? '' : `; ${usable.label} is ${QUALITY_LABELS[usable.quality.state]}`;
  return `, but ${isTied ? first.label : 'it'} is ${QUALITY_LABELS[state]}${other}`;
}

/** The items before the ranking when every model has a state: every one Uncertain, named by the first model's cause,
 * or every one red (the red items, then what to do); none otherwise. */
function stateInsights(models: ComparedModel[], facts: ComparisonFacts): Insight[] {
  const qualities = models.flatMap((m) => m.quality === undefined ? [] : [m.quality]);
  const lead = models[0].quality;
  if (lead === undefined || qualities.length < models.length)
    return [];
  if (qualities.every((q) => q.state === 'uncertain')) {
    const cause = AMBER_REASONS[lead.rule]?.cause;
    return [{text: cause === undefined ? 'No model can be judged.' :
      `No model can be judged: ${cause.toLowerCase()}.`}];
  }
  if (!qualities.every((q) => isRed(q.state)))
    return [];
  const isSearch = models.some((m) => m.origin === 'found') && new Set(models.map((m) => m.method)).size > 1;
  return [...redInsights(models, qualities, facts), {text: isSearch ?
    'Different methods did not help: add more informative features.' :
    'Add informative features or try another method.'}];
}

/** Every model red: no better than a naive guess when all are Ineffective, else `No model is good enough to use.`. */
function redInsights(models: ComparedModel[], qualities: Quality[], facts: ComparisonFacts): Insight[] {
  if (qualities.every((q) => q.state === 'ineffective'))
    return [noGainInsight(models, facts), {text: 'No model found a usable signal in these features.'}];
  return [{text: 'No model is good enough to use.', term: 'quality'}];
}

/** No model clearly better than always predicting the average, always answering the majority class, or a naive
 * guess without one. */
function noGainInsight(models: ComparedModel[], facts: ComparisonFacts): Insight {
  if (facts.task === 'regression')
    return {text: 'No model is clearly better than always predicting the average.', term: 'meanModel'};
  const majority = models[0].quality?.majorityClass ?? models[0].metrics.majorityClass;
  return {text: `No model is clearly better than ${majority === undefined ? 'a naive guess' :
    `always answering '${majority}'`}.`};
}

/** Item 3: different row sets, then found or tuned models next to hand-trained ones, an item each. */
function comparabilityInsights(models: ComparedModel[]): Insight[] {
  const selected = models.filter((m) => m.origin !== 'hand').length;
  return [...(rowSetsDiffer(models) ? [{text: DIFFERENT_ROWS}] : []),
    ...(selected > 0 && selected < models.length ? [{text: SELECTED_MODELS}] : [])];
}

/** The metric item 4 sets against [metric] and the text of its leader, by [task]; none for another metric. */
function otherMetricOf(metric: MetricId, task: ModelTask): {other: MetricId; text: (leader: string) => string} |
  undefined {
  const label = METRIC_LABELS[metric];
  if (task === 'classification' && LABEL_METRICS.includes(metric)) {
    return {other: 'auc', text: (l) => `${l} ranks first by AUC-ROC: it ranks the rows better by class probability, ` +
      `but its predicted labels score lower by ${label}.`};
  }
  if (task === 'regression' && MAE_PAIRED.includes(metric)) {
    return {other: 'mae', text: (l) => `${l} ranks first by MAE: its typical error is smaller, but its large errors ` +
      `weigh more by ${label}.`};
  }
  if (task === 'regression' && metric === 'mae') {
    return {other: 'rmse', text: (l) => `${l} ranks first by RMSE: it makes fewer large errors, but its typical ` +
      'error is larger by MAE.'};
  }
  return undefined;
}

/** Item 4: the leader by the other metric of {@link otherMetricOf}, when it is better by it and the first is better
 * by [metric], both significantly. */
function otherLeaderInsight(models: ComparedModel[], metric: MetricId, facts: ComparisonFacts, isTestable: boolean):
  Insight[] {
  const pair = otherMetricOf(metric, facts.task);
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
  return [{text: pair.text(leader.label), term: 'pairedTest'}];
}

/** Item 5: the smaller of two classes under 10% of the first model's evaluated rows. */
function minorityInsight(first: ComparedModel, facts: ComparisonFacts): Insight[] {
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
  return [{text: `Minority class '${minority}': ${percentDown(share)}% of the rows. ROC hides the false alarms per ` +
    'hit here; compare by Average precision.',
  ...(positive === undefined || positive === minority ? {} :
    {detail: `Average precision is of the positive class '${positive}'.`})}];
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
