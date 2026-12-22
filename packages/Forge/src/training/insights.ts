import * as DG from 'datagrok-api/dg';
import {classCounts, fixed, METRIC_LABELS, MetricId, MetricValues, roundTo3} from '../metrics/metrics';
import {allowanceMargin, EvaluatedSplit, finiteHalfWidth, isFitCloser, isGapWide, limitMargin, metricMargin, MIN_GAIN,
  percentDown, percentText, PrimaryMetric, Quality, QUALITY_LABELS, QualityState, qualityText, TargetProxy}
  from '../metrics/quality';
import {residualsOf, statisticsOf} from '../metrics/statistics';
import {classesOf, positiveClassOf} from '../preparation/class-column';
import {oneHotName} from '../preparation/pipeline';
import {distinctValues, UNIQUE_SHARE, uniqueShare} from './target-task';

/** The panel of the results an insight is about. */
type InsightPanel = 'classBalance' | 'statistics' | 'correlation' | 'residuals' | 'confusions' | 'metrics';

/** The concepts an insight names, whose terms its tooltip explains. */
export const INSIGHT_TERMS = ['classImbalance', 'correlatedFeatures', 'uniqueValues', 'pairedTest',
  'meanModel'] as const;
type InsightTerm = typeof INSIGHT_TERMS[number];

/** One line of Insights & Tips: [term] the concept it names, whose lines the tooltip gives; an item without one may
 * give the numbers behind it, [detail] (one line per `\n`) and [items] (a list); [panel] is the panel of the results
 * that shows what it says, the tooltip's last grey line. An item without any of them has no tooltip. */
export interface Insight { text: string; detail?: string; items?: string[];
  /** A grey line after the numbers. */
  note?: string; panel?: InsightPanel; term?: InsightTerm }

/** How a model's settings came: found by the best model search, tuned, or set by hand. */
export type ModelOrigin = 'found' | 'tuned' | 'hand';

/** What the advice of the quality's items follows; an unknown fact gives the neutral form. */
export interface InsightContext { scheme?: 'none' | 'kfold' | 'holdout'; origin?: ModelOrigin;
  predictProbability?: boolean; thresholdMetric?: MetricId }

/** Whose rows the result insights describe: the final model's training rows or an evaluation's. */
export type PredictedRows = 'training' | 'evaluation';

/** The input of {@link resultInsights}: [values] the metrics a classifier's item reads, [rows] whose predictions
 * [prediction] holds, [targetName] the model's target. */
export interface ResultInput { values: MetricValues; target: DG.Column; prediction: DG.Column; positiveClass?: string;
  rows: PredictedRows; targetName: string }

const NUMERICAL = DG.COLUMN_TYPE_FILTER.NUMERICAL_NO_DATE_TIME;
const IMBALANCE = 0.2;
const CORRELATION = 0.9;
const MAX_CORRELATED_COLUMNS = 99;
const LOW_RATIO = 0.6;
const TAIL_FACTOR = 4;
const SHIFT = 0.2;
const RANKING_SKILL = 0.4;
const MAX_COUNTED = 5;

/** The built-in tool's data checks: classes of [target] that differ in size, highly correlated pairs of the
 * prepared [columns] (the one-hot columns of [oneHotCategories]' features not paired with their siblings, and named
 * `<column> = <category>`), text [features] whose values are almost all different (an ID-like target is a target
 * problem instead). */
export function dataInsights(input: {features: DG.Column[]; columns: DG.Column[]; target: DG.Column;
  oneHotCategories?: {[column: string]: string[]}}): Insight[] {
  const {features, columns, target, oneHotCategories} = input;
  return [...imbalanceInsights(target), ...correlationInsights(columns, oneHotCategories),
    ...uniqueInsights(features)];
}

/** The built-in tool's checks of a model's predictions of [target] on [rows]: one class recognized much better than
 * the other for a classifier ([values] are its metrics); long tails of the errors and a shifted average for a
 * regressor. */
export function resultInsights(input: ResultInput): Insight[] {
  const {values, target, prediction, rows, targetName} = input;
  const itsRows = rows === 'training' ? 'its training data' : 'the evaluated data';
  if (target.matches(NUMERICAL)) {
    return [...residualInsights(target, prediction, itsRows, targetName),
      ...statisticInsights(target, prediction, itsRows, targetName)];
  }
  const {sensitivity, specificity} = values;
  const classes = classesOf(target);
  const positive = input.positiveClass ?? positiveClassOf(target);
  const negative = classes.find((c) => c !== positive);
  if (sensitivity === undefined || specificity === undefined || sensitivity + specificity === 0 ||
    negative === undefined)
    return [];
  const onRows = rows === 'training' ? 'new data' : 'the evaluated data';
  const panel: InsightPanel = rows === 'training' ? 'metrics' : 'confusions';
  const item = (better: string, high: number, worse: string, low: number): Insight =>
    ({text: `Recognizes ${percentText(high)} of '${better}' but ${onlyOf(low)}${percentText(low)} of '${worse}' on ` +
      `${onRows}.`, detail: `Recall, the share of a class predicted correctly: '${better}' ${fixed(high)}, ` +
      `'${worse}' ${fixed(low)}.`, panel});
  if (sensitivity / specificity < LOW_RATIO)
    return [item(negative, specificity, positive, sensitivity)];
  if (specificity / sensitivity < LOW_RATIO)
    return [item(positive, sensitivity, negative, specificity)];
  return [];
}

/** The quality's items: one thought each, the numbers behind it as its detail, no panel; then the ranking tip (the
 * no-signal item and its advice are then left out); none without a quality. [targetName] is the model's target,
 * [context] what the advice follows. */
export function qualityInsights(quality: Quality | undefined, targetName: string, context: InsightContext = {}):
  Insight[] {
  if (quality === undefined)
    return [];
  const insights = ruleItems(quality, targetName, context);
  if (hasRankingTip(quality, context)) {
    const action = context.predictProbability === true ? 'set Best threshold by to Balanced accuracy' :
      'turn on Predict probability and set Best threshold by to Balanced accuracy';
    insights.push(itemOf('Its probabilities separate the two classes better than its predicted classes do: ' +
      `${action}.`, [`AUC-ROC ${fixed(quality.auc)} on ${judgedRowsOf(quality)}: 0.5 is a random order, 1.000 a ` +
      'perfect one.', 'A better Classification threshold can raise Balanced accuracy.']));
  }
  return insights;
}

function hasRankingTip({auc, state}: Quality, context: InsightContext): boolean {
  return (state === 'ineffective' || state === 'weak') && auc !== undefined &&
    roundTo3(2 * roundTo3(auc) - 1) >= RANKING_SKILL &&
    !(context.predictProbability === true && context.thresholdMetric === 'balancedAccuracy');
}

function itemOf(text: string, lines: string[] = []): Insight {
  return lines.length === 0 ? {text} : {text, detail: lines.join('\n')};
}

/** `the validation rows` or `the test rows`: the rows the state was judged on. */
function judgedRowsOf(q: Quality): string {
  return `the ${q.split} rows`;
}

/** `<label> <value> on <rows>.` */
function valueLine(label: string, value: number | undefined, rows: string): string {
  return `${label} ${fixed(value)} on ${rows}.`;
}

/** `<test rows> ` or '' when their count is unknown. */
function testRowsPrefix(q: Quality): string {
  return q.testRows === undefined ? '' : `${q.testRows} `;
}

/** `only ` before a share of 1% or more, '' before `under 1%`. */
function onlyOf(share: number): string {
  return share >= 0.01 ? 'only ' : '';
}

const capitalized = (text: string) => text.charAt(0).toUpperCase() + text.slice(1);

/** The model a useful one must beat, by the task. */
function baseOf(isRegression: boolean): string {
  return isRegression ? 'always predicting the average' : 'always answering the same class';
}

/** `gets on average <p> of each class right` or `explains <p> of the variation of <target>` for [value], with `only`
 * when [isOnly]; a regression's share under 0 is `predicts <target> worse than always predicting its average`. */
function levelPredicate(isRegression: boolean, value: number | undefined, isOnly: boolean, targetName: string): string {
  const v = value ?? 0;
  const only = isOnly ? onlyOf(v) : '';
  if (!isRegression)
    return `gets on average ${only}${percentText(v)} of each class right`;
  return v < 0 ? `predicts ${targetName} worse than always predicting its average` :
    `explains ${only}${percentText(v)} of the variation of ${targetName}`;
}

/** The value of the model a useful one must beat, [dummy], and a perfect model's; [answer] the quoted class it
 * always answers, when known. */
function naiveLine(isRegression: boolean, dummy: number | undefined, answer?: string): string {
  const base = isRegression ? 'Always predicting the average' :
    answer === undefined ? 'Always answering the same class' : `Always answering ${answer}`;
  return `${base} gets ${fixed(dummy)}, a perfect model 1.000.`;
}

/** What `new data` is for [q]. */
function newDataLine(q: Quality): string {
  return q.split === 'test' ? 'New data: the test rows, held out before Find or Tune ran.' :
    'New data: the validation rows, predicted by a model trained without them.';
}

/** Why the judged value is what it is: the test rows too few for a reliable measurement and, with [withAllowance],
 * the correction for Find or Tune; each when it applies. */
function searchLines(q: Quality, withAllowance: boolean): string[] {
  const lines: string[] = [];
  if (q.isTestTooSmall) {
    lines.push(`The ${testRowsPrefix(q)}test rows are too few for a reliable measurement, so the validation rows are ` +
      'used.');
  }
  const allowance = allowanceMargin(q);
  if (withAllowance && allowance !== undefined) {
    lines.push('Find or Tune chose it as the best of several models, so this value may be too high.',
      `Quality counts it as ${fixed(roundTo3((q.evaluated ?? 0) - allowance))} (${fixed(allowance)} less).`);
  }
  return lines;
}

/** `<metric>: train <t>, <split> <v>.` */
function trainLine(q: Quality): string {
  return `${METRIC_LABELS[q.metric]}: train ${fixed(q.train)}, ${q.split} ${fixed(q.evaluated)}.`;
}

/** The gap's numbers: the metric on each split, then on the scale from the base to a perfect model (on the evaluated
 * split after the correction for Find or Tune, as the gap is) with the share of the train value kept. */
function gapDetail(q: Quality): string[] {
  const corrected = q.allowance === undefined ? '' : ' after the correction for Find or Tune';
  return [trainLine(q), `On a scale from ${baseOf(q.metric === 'r2')} (0) to a perfect model (1): train ` +
    `${fixed(q.trainSkill)}, ${q.split} ${fixed(q.skill)}${corrected}, that is ${percentText(1 - (q.gap ?? 0))} of ` +
    'the train value.'];
}

/** The level on new data, its value, why it is judged so, the base's and what new data is. */
function levelItem(q: Quality, isOnly: boolean, targetName: string): Insight {
  const isRegression = q.metric === 'r2';
  return itemOf(`${capitalized(levelPredicate(isRegression, q.evaluated, isOnly, targetName))} on new data.`,
    [valueLine(METRIC_LABELS[q.metric], q.evaluated, judgedRowsOf(q)), ...searchLines(q, true),
      naiveLine(isRegression, q.dummy), newDataLine(q)]);
}

/** The advice for a weak model: more telling features and, unless Find chose it, other methods. */
function findAdvice(origin: ModelOrigin | undefined, targetName: string): Insight {
  return itemOf(origin === 'found' ? `Add features that tell more about ${targetName}.` :
    `Add features that tell more about ${targetName}, or click Find to try other methods.`);
}

/** The advice for an overtrained model: more rows after Find (it tried the methods), another method or more rows after
 * Tune, else Tune; [withRows] adds more rows. */
function tuneAdvice(origin: ModelOrigin | undefined, withRows: boolean): Insight {
  if (origin === 'found')
    return itemOf('Add rows to the table.');
  if (origin === 'tuned')
    return itemOf('Try another Method, or add rows to the table.');
  return itemOf(withRows ? 'Click Tune to search for better settings, or add rows to the table.' :
    'Click Tune to search for better settings.');
}

/** What to do for an Uncertain [rule], by the [scheme] it was validated with; none for another rule. */
export function uncertainAction(rule: Quality['rule'], scheme: InsightContext['scheme']): Insight[] {
  switch (rule) {
  case 'fewRows':
    return [itemOf(scheme === 'kfold' ? 'Add rows to the table.' : scheme === 'holdout' ?
      'Set Scheme to K-fold, so that every row is used for validation, or add rows to the table.' :
      'Add rows to the table; after Hold-out, set Scheme to K-fold.')];
  case 'notChecked': return [itemOf('Train it again with Scheme set to K-fold or Hold-out.')];
  case 'rowsUnknown': return [itemOf('Train it again to get a Quality.')];
  default: return [];
  }
}

/** The lines of a feature that alone predicts the target. */
function proxyLines(q: Quality, proxy: TargetProxy, targetName: string): string[] {
  return [`On the training rows it reaches ${fixed(proxy.skill)} on a scale from ${baseOf(q.metric === 'r2')} (0) to ` +
    'an exact prediction (1).', `Such a column is often a copy of ${targetName} or known only after it.`];
}

/** The items of the quality's rule: the state in plain units, the numbers behind it and what to do next. */
function ruleItems(q: Quality, t: string, context: InsightContext): Insight[] {
  const label = METRIC_LABELS[q.metric];
  const isRegression = q.metric === 'r2';
  const judged = valueLine(label, q.evaluated, judgedRowsOf(q));
  const {origin, scheme} = context;
  switch (q.rule) {
  case 'high': {
    const fit = !isFitCloser(q) ? itemOf('Does about as well on new data as on its training data.', [trainLine(q)]) :
      itemOf(isGapWide(q) ? 'Does worse on new data than on its training data, but still well.' :
        'Does slightly worse on new data than on its training data.', gapDetail(q));
    const error = !isRegression || q.mae === undefined ? [] : [itemOf(`Is off by ${fixed(q.mae.model)} on average ` +
      'on new data.', [`MAE ${fixed(q.mae.model)} on ${judgedRowsOf(q)}, in the units of ${t}.`,
      `Always predicting the average: ${fixed(q.mae.dummy)}.`])];
    return [levelItem(q, false, t), fit, ...error];
  }
  case 'level':
    return [levelItem(q, false, t), ...(!isFitCloser(q) ? [] : [itemOf(isGapWide(q) ? 'Does worse on new data than ' +
      'on its training data, but the difference is within the error of the measurement.' :
      'Does slightly worse on new data than on its training data.', gapDetail(q))]),
    itemOf(origin === 'found' ? `To improve it, add features that tell more about ${t}.` :
      `To improve it, click Find to try other methods, or add features that tell more about ${t}.`)];
  case 'moderateGap':
    return [levelItem(q, false, t), itemOf('Does clearly worse on new data than on its training data: it is ' +
      'overtrained.', gapDetail(q)), tuneAdvice(origin, false)];
  case 'largeGap':
    return [levelItem(q, true, t), itemOf('Does far worse on new data than on its training data: it is too ' +
      'overtrained to rely on.', gapDetail(q)), tuneAdvice(origin, true)];
  case 'lowTrain':
    return [itemOf(`Even on its training data ${levelPredicate(isRegression, q.train, true, t)}.`,
      [valueLine(label, q.train, 'the training rows'), naiveLine(isRegression, q.dummyTrain)]),
    findAdvice(origin, t)];
  case 'lowLevel':
    return [levelItem(q, true, t), findAdvice(origin, t)];
  case 'noGain':
    return noGainItems(q, t, context);
  case 'proxy':
    return q.proxy === undefined ? [] : [itemOf(`'${q.proxy.feature}' alone predicts ${t} almost exactly.`,
      proxyLines(q, q.proxy, t)), itemOf(`Check '${q.proxy.feature}' for a leak, a column that contains the answer, ` +
      'and remove it from Features if it is one.', [`A leak can be a copy of ${t}, a row number of a table sorted by ` +
      `${t}, or a value recorded after ${t} was known.`])];
  case 'tooGood':
    return [itemOf(isRegression ? `Predicts ${t} almost exactly on new data.` : 'Makes almost no errors on new data.',
      [judged, ...searchLines(q, false)]),
    itemOf(`Check that no feature is a copy of ${t} or known only after it, and that the table has no repeated rows.`)];
  case 'fewRows':
    return fewRowsItems(q, t, context);
  case 'notChecked':
    return [itemOf('Was not checked on new data: it was measured only on its training data.'),
      ...uncertainAction('notChecked', scheme)];
  case 'constantTarget':
    return [itemOf(`${t} has one value in all rows, so there is nothing to predict.`)];
  case 'rowsUnknown':
    return [itemOf('Its quality cannot be rated: the saved model does not record how many rows of new data it was ' +
      'measured on.'), ...uncertainAction('rowsUnknown', scheme)];
  }
}

/** An Ineffective model: its level against the base's, the numbers, and (unless the ranking tip shows) that the
 * features did not help, with the advice. */
function noGainItems(q: Quality, t: string, context: InsightContext): Insight[] {
  const isRegression = q.metric === 'r2';
  const v = q.evaluated ?? 0;
  const [p, pd] = [percentText(v), percentText(q.dummy)];
  const cls = q.majorityClass;
  const classAnswer = cls === undefined ? undefined : `'${cls}'`;
  const answer = classAnswer ?? 'the same class';
  const isUnclear = (q.skill ?? 0) >= MIN_GAIN;
  const classText = isUnclear ? `Gets on average ${p} of each class right on new data: this may be no more than ` +
    `always answering ${answer} (${pd}), within the error of the measurement.` :
    `Gets on average ${onlyOf(v)}${p} of each class right on new data: ${percentDown(v) <= percentDown(q.dummy) ?
      'no' : 'little'} more than always answering ${answer} (${pd}).`;
  const text = !isRegression ? classText :
    isUnclear ? `Explains ${p} of the variation of ${t} on new data: this may be no more than always ` +
      'predicting the average, within the error of the measurement.' : v < 0 ?
      `Predicts ${t} worse than always predicting its average on new data.` : v <= q.dummy ?
        `Predicts ${t} no better than always predicting its average on new data.` :
        `Explains ${onlyOf(v)}${p} of the variation of ${t} on new data: little more than always predicting the ` +
        'average.';
  const accuracy = isRegression || q.accuracy === undefined ? [] : [`Accuracy ${fixed(q.accuracy.model)}; always ` +
    `answering ${cls === undefined ? 'the largest class' : `'${cls}'`} gets ${fixed(q.accuracy.dummy)}.`];
  const margin = metricMargin(q);
  const lines = [valueLine(METRIC_LABELS[q.metric], q.evaluated, judgedRowsOf(q)), ...searchLines(q, true),
    naiveLine(isRegression, q.dummy, classAnswer), ...accuracy,
    ...(isUnclear && margin !== undefined ? [`The measurement may be off by up to ${fixed(margin)}.`] : [])];
  return [itemOf(text, lines), ...(hasRankingTip(q, context) ? [] :
    [itemOf(`Could not use these features to predict ${t}.`), findAdvice(context.origin, t)])];
}

/** Classes with their row counts: the smallest first, equal counts by name. */
const byCountThenName = (a: [string, number], b: [string, number]) => a[1] - b[1] || a[0].localeCompare(b[0]);

/** Too few rows to rate: the rows (and the smallest class's), how precise the value must be and is, the value's
 * margin, the action by the scheme and a feature that alone predicts the target. */
function fewRowsItems(q: Quality, t: string, context: InsightContext): Insight[] {
  const label = METRIC_LABELS[q.metric];
  const n = Math.round(q.rows ?? Object.values(q.classRows ?? {}).reduce((sum, k) => sum + k, 0));
  const classes = q.metric === 'r2' ? [] :
    Object.entries(q.classRows ?? {}).sort(byCountThenName);
  const margin = metricMargin(q);
  const listed = classes.slice(0, MAX_COUNTED).map(([c, k]) => `${Math.round(k)} '${c}'`).join(', ');
  const lines = [...(classes.length === 0 ? [] : [`${classes.length > MAX_COUNTED ? 'The five smallest classes' :
    `${capitalized(q.split)} rows of each class`}: ${listed}.`]),
  ...(margin === undefined ? [] : [`A Quality needs ${label} known within ± ${fixed(limitMargin(q))}; here it is ± ` +
    `${fixed(margin)}.`]),
  ...(q.isTestTooSmall ? [`The ${testRowsPrefix(q)}test rows are too few as well.`] : []),
  ...(q.isEstimated ? ['Saved by an older version of Forge: the row counts are estimated.'] : [])];
  const value = `${label} ${fixed(q.evaluated)}`;
  return [itemOf(classes.length === 0 ? `Measured on new data of only ${n} rows: too few to rate its quality.` :
    `Measured on new data of only ${n} rows, ${Math.round(classes[0][1])} in the smallest class: too few to rate its ` +
    'quality.', lines),
  itemOf(margin === undefined ? `${value} may be far off: a class has no ${q.split} rows.` :
    `${value} may be off by up to ${fixed(margin)}.`),
  ...uncertainAction('fewRows', context.scheme),
  ...(q.proxy === undefined ? [] : [itemOf(`'${q.proxy.feature}' alone predicts ${t} almost exactly: check it for a ` +
    'leak.', proxyLines(q, q.proxy, t))])];
}

/** `Gets on average <p> of each class right on the evaluated data.` (detail: Balanced accuracy, the training's value
 * when [quality] has the same metric, and always answering the same class 1/K, K the classes of [target] with rows) or
 * `Explains <p> of the variation of <target> on the evaluated data.` (R2, always predicting the average); undefined
 * without either metric. [targetName] is the model's target. */
export function evaluatedLine(values: MetricValues, target: DG.Column, quality?: Quality,
  targetName: string = target.name): Insight | undefined {
  const {balancedAccuracy, r2} = values;
  const line = (metric: PrimaryMetric, value: number, dummy: number | undefined) => {
    const isRegression = metric === 'r2';
    const atTraining = quality === undefined || quality.metric !== metric || quality.evaluated === undefined ? [] :
      [`At training: ${fixed(quality.evaluated)} on ${judgedRowsOf(quality)}.`];
    return itemOf(`${capitalized(levelPredicate(isRegression, value, false, targetName))} on the evaluated data.`,
      [valueLine(METRIC_LABELS[metric], value, 'the evaluated rows'), ...atTraining, naiveLine(isRegression, dummy)]);
  };
  if (balancedAccuracy !== undefined) {
    const k = classCounts(target).size;
    return line('balancedAccuracy', balancedAccuracy, k === 0 ? undefined : 1 / k);
  }
  return r2 === undefined ? undefined : line('r2', r2, 0);
}

/** An evaluation's insights: the stored quality's (of the model's [targetName], the advice by [context]), the
 * evaluated line, then resultInsights. */
export function evaluationInsights(result: ResultInput, quality: Quality | undefined, targetName: string,
  context: InsightContext = {}): Insight[] {
  const line = evaluatedLine(result.values, result.target, quality, targetName);
  return [...qualityInsights(quality, targetName, context), ...(line === undefined ? [] : [line]),
    ...resultInsights(result)];
}

/** An insight as text: what it says, the numbers behind it, a list of them and the grey line. */
export type InsightText = Omit<Insight, 'panel' | 'term'>;

/** [insight] without its panel and term. */
export const insightText = ({panel: _, term: __, ...text}: Insight): InsightText => text;

export interface QualityReport { state: QualityState; label: string; text: string; sentence: string;
  insights: InsightText[]; metric: PrimaryMetric; split: EvaluatedSplit; evaluated: number | null;
  validation: number | null; test: number | null; train: number; dummy: number; skill: number | null;
  gap: number | null; isGapShown: boolean; allowance: number | null; halfWidth: number | null; isEstimated: boolean }

/** The quality as the API returns it: [sentence] the texts of {@link qualityInsights} joined, [insights] the items
 * themselves; null without one (an infinite or unknown half-width is null). */
export function qualityReportOf(quality: Quality | undefined, targetName: string, context: InsightContext = {}):
  QualityReport | null {
  if (quality === undefined)
    return null;
  const {state, metric, split} = quality;
  const insights = qualityInsights(quality, targetName, context).map(insightText);
  return {state, label: QUALITY_LABELS[state], text: qualityText(quality),
    sentence: insights.map((i) => i.text).join(' '), insights, metric, split, evaluated: quality.evaluated ?? null,
    validation: quality.validation ?? null, test: quality.test ?? null, train: quality.train,
    dummy: quality.dummy, skill: quality.skill ?? null, gap: quality.gap ?? null,
    isGapShown: quality.isGapShown ?? false, allowance: quality.allowance ?? null,
    halfWidth: finiteHalfWidth(quality) ?? null, isEstimated: quality.isEstimated};
}

/** A class of [target] far from the average count: the largest and the smallest class with their shares (equal
 * counts by name); the classes are shown in **Class balance**. */
function imbalanceInsights(target: DG.Column): Insight[] {
  if (!target.isCategorical)
    return [];
  const counts = [...classCounts(target)];
  const total = counts.reduce((sum, [, n]) => sum + n, 0);
  const reference = total / counts.length;
  if (!counts.some(([, n]) => n / reference > 1 + IMBALANCE || n / reference < 1 - IMBALANCE))
    return [];
  const sorted = counts.sort(byCountThenName);
  const [smallest, nS] = sorted[0];
  const [largest, nL] = sorted.reduce((best, c) => c[1] > best[1] ? c : best);
  return [{text: `The classes of ${target.name} differ in size: '${largest}' has ${percentText(nL / total)} of the ` +
    `rows, '${smallest}' ${percentText(nS / total)}.`, panel: 'classBalance', term: 'classImbalance'}];
}

/** One insight for the pairs of numerical feature [columns] whose correlation is above 0.9 in absolute value, naming
 * the pair with the largest one at three decimals (the first such pair in scan order) with its signed value: `<a> and
 * <b> are highly correlated (<r>).` for one pair, `<n> pairs of features are highly correlated; the strongest is <a>
 * and <b> (<r>).` for more; the one-hot columns of one feature of [oneHotCategories] are not paired with each other
 * and are named `<column> = <category>`. */
function correlationInsights(columns: DG.Column[], oneHotCategories: {[column: string]: string[]} = {}): Insight[] {
  const numerical = columns.filter((c) => c.matches(NUMERICAL));
  if (numerical.length < 2 || numerical.length > MAX_CORRELATED_COLUMNS)
    return [];
  const sources = new Map<string, string>();
  const shown = new Map<string, string>();
  for (const [column, categories] of Object.entries(oneHotCategories)) {
    for (const category of categories) {
      sources.set(oneHotName(column, category), column);
      shown.set(oneHotName(column, category), `${column} = ${category}`);
    }
  }
  const shownName = (name: string) => shown.get(name) ?? name;
  let count = 0;
  let strongest = {a: '', b: '', r: 0};
  for (let a = 0; a < numerical.length - 1; a++) {
    const stats = DG.Stats.fromColumn(numerical[a]);
    const source = sources.get(numerical[a].name);
    for (let b = a + 1; b < numerical.length; b++) {
      if (source !== undefined && sources.get(numerical[b].name) === source)
        continue;
      const r = stats.corr(numerical[b]);
      if (!(Math.abs(r) > CORRELATION))
        continue;
      count++;
      if (Math.abs(roundTo3(r)) > Math.abs(strongest.r))
        strongest = {a: shownName(numerical[a].name), b: shownName(numerical[b].name), r: roundTo3(r)};
    }
  }
  const [pair, r] = [`${strongest.a} and ${strongest.b}`, fixed(strongest.r)];
  return count === 0 ? [] : [{text: count === 1 ? `${pair} are highly correlated (${r}).` :
    `${count} pairs of features are highly correlated; the strongest is ${pair} (${r}).`, panel: 'correlation',
  term: 'correlatedFeatures'}];
}

function uniqueInsights(columns: DG.Column[]): Insight[] {
  const insights: Insight[] = [];
  for (const col of columns.filter((c) => c.isCategorical && !c.semType)) {
    const n = distinctValues(col);
    if (uniqueShare(col, n) > UNIQUE_SHARE) {
      insights.push({text: `${col.name} has a different value in almost every row (${n} values in ` +
        `${col.stats.valueCount} rows), like an id.`, term: 'uniqueValues'});
    }
  }
  return insights;
}

/** The errors' tails, each on its own: the top quarter (Q4 - Q3) or the bottom one (Q1 - Q0) more than four times as
 * wide as the middle half (Q3 - Q1). */
function residualInsights(target: DG.Column, prediction: DG.Column, itsRows: string, targetName: string): Insight[] {
  const stats = DG.Stats.fromColumn(residualsOf(target, prediction));
  const [q0, q1, q3, q4] = [stats.min, stats.q1, stats.q3, stats.max];
  const detail = (largest: number) => `Half of the errors lie between ${fixed(q1)} and ${fixed(q3)}; the largest is ` +
    `${fixed(largest)}.\nAn error is the predicted minus the actual value.`;
  const insights: Insight[] = [];
  if (q4 - q3 > TAIL_FACTOR * (q3 - q1)) {
    insights.push({text: `Predicts far too high for some rows of ${itsRows}: up to ${fixed(q4)} above the actual ` +
      `${targetName}.`, detail: detail(q4), panel: 'residuals'});
  }
  if (q1 - q0 > TAIL_FACTOR * (q3 - q1)) {
    insights.push({text: `Predicts far too low for some rows of ${itsRows}: up to ${fixed(-q0)} below the actual ` +
      `${targetName}.`, detail: detail(q0), panel: 'residuals'});
  }
  return insights;
}

/** The average of the predictions shifted from the actual one by more than {@link SHIFT} of the actual standard
 * deviation. */
function statisticInsights(target: DG.Column, prediction: DG.Column, itsRows: string, targetName: string):
  Insight[] {
  const stats = new Map(statisticsOf(target, prediction).map((s) => [s.id, s]));
  const [avg, med, stdev] = [stats.get('avg'), stats.get('med'), stats.get('stdev')];
  if (avg === undefined || med === undefined || stdev === undefined)
    return [];
  const shift = avg.predicted - avg.actual;
  if (![avg.actual, avg.predicted, med.actual, med.predicted, stdev.actual].every(Number.isFinite) ||
    !(stdev.actual > 0) || Math.abs(shift) <= SHIFT * stdev.actual)
    return [];
  return [{text: `Its predictions for ${itsRows} are on average ${fixed(Math.abs(shift))} ${shift > 0 ? 'higher' :
    'lower'} than the actual ${targetName}.`, detail: `Mean: predicted ${fixed(avg.predicted)}, actual ` +
    `${fixed(avg.actual)}.\nMedian: predicted ${fixed(med.predicted)}, actual ${fixed(med.actual)}.`,
  panel: 'statistics'}];
}
