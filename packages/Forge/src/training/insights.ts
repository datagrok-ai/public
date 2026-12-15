import * as DG from 'datagrok-api/dg';
import {areValuesSimilar, classCounts, fixed, METRIC_LABELS, MetricValues, roundTo3} from '../metrics/metrics';
import {allowanceMargin, ESTIMATED_COUNTS, EvaluatedSplit, finiteHalfWidth, isFitCloser, keptPercent, metricMargin,
  MIN_GAIN, percentDown, PrimaryMetric, Quality, QUALITY_LABELS, QualityState, qualityText, TargetProxy}
  from '../metrics/quality';
import {residualsOf, statisticsOf} from '../metrics/statistics';
import {classesOf, positiveClassOf} from '../preparation/class-column';
import {oneHotName} from '../preparation/pipeline';
import {UNIQUE_SHARE, uniqueShare} from './target-task';

/** The panel of the results an insight is about. */
type InsightPanel = 'classBalance' | 'statistics' | 'correlation' | 'residuals' | 'confusions';

/** The concepts an insight names, whose terms its tooltip explains. */
export const INSIGHT_TERMS = ['classImbalance', 'featureImbalance', 'correlatedFeatures', 'uniqueValues',
  'oneSidedErrors'] as const;
type InsightTerm =typeof INSIGHT_TERMS[number];

/** One line of Insights & Tips: [detail] holds the numbers behind it (one line per `\n`), [items] a list of them;
 * [panel] is the panel of the results that shows what it says; [term] the concept it names. An item without [term],
 * [detail], [items] and [panel] has no tooltip. */
export interface Insight { text: string; detail?: string; items?: string[]; panel?: InsightPanel; term?: InsightTerm }

const NUMERICAL = DG.COLUMN_TYPE_FILTER.NUMERICAL_NO_DATE_TIME;
const IMBALANCE = 0.2;
const MAX_LISTED = 4;
/** The classes listed with their shares; past it, the largest ones and the rest in one line. */
const MAX_SHARES = 10;
const CORRELATION = 0.9;
const MAX_CORRELATED_COLUMNS = 99;
const LOW_RATIO = 0.6;
const TAIL_FACTOR = 4;
const RANKING_SKILL = 0.4;
const MAX_COUNTED = 5;

/** The built-in tool's data checks: unbalanced classes of [target] and unbalanced categories of the selected
 * [features] (before encoding, the ones Skip unique categories left out aside), highly correlated pairs of the
 * prepared [columns] (the one-hot columns of [oneHotCategories]' features not paired with their siblings), text
 * [features] whose values are almost all different (an ID-like target is a target problem instead). */
export function dataInsights(input: {features: DG.Column[]; columns: DG.Column[]; target: DG.Column;
  oneHotCategories?: {[column: string]: string[]}}): Insight[] {
  const {features, columns, target, oneHotCategories} = input;
  return [...imbalanceInsights([target, ...features], target), ...correlationInsights(columns, oneHotCategories),
    ...uniqueInsights(features)];
}

/** The built-in tool's checks of a trained model's predictions of [target]: one class found much better than the
 * other for a classifier ([values] are its metrics); one-sided large errors and predicted statistics far from the
 * actual ones for a regressor. */
export function resultInsights(input: {values: MetricValues; target: DG.Column; prediction: DG.Column;
  positiveClass?: string}): Insight[] {
  const {values, target, prediction} = input;
  if (target.matches(NUMERICAL))
    return [...residualInsights(target, prediction), ...statisticInsights(target, prediction)];
  const insights: Insight[] = [];
  const {sensitivity, specificity} = values;
  const classes = classesOf(target);
  const positive = input.positiveClass ?? positiveClassOf(target);
  const negative = classes.find((c) => c !== positive);
  if (sensitivity === undefined || specificity === undefined || sensitivity + specificity === 0 ||
    negative === undefined)
    return insights;
  const detail = `Recall (Sensitivity) ${sensitivity.toFixed(3)}, Specificity ${specificity.toFixed(3)}.`;
  if (sensitivity / specificity < LOW_RATIO)
    insights.push({text: `The model finds ${negative} much better than ${positive}.`, detail, panel: 'confusions'});
  else if (specificity / sensitivity < LOW_RATIO)
    insights.push({text: `The model finds ${positive} much better than ${negative}.`, detail, panel: 'confusions'});
  return insights;
}

/** The quality's items: one thought each, the numbers behind it as its detail, no panel; then the ranking tip (the
 * no-signal item is then left out); none without a quality. [targetName] is the model's target. */
export function qualityInsights(quality: Quality | undefined, targetName: string): Insight[] {
  if (quality === undefined)
    return [];
  const insights = ruleItems(quality, targetName);
  if (hasRankingTip(quality)) {
    insights.push(itemOf('The model ranks the classes well: turn on Predict probability and optimize the threshold.',
      [valueLine('AUC-ROC', quality.auc, judgedRowsOf(quality))]));
  }
  return insights;
}

function hasRankingTip({auc, state}: Quality): boolean {
  return (state === 'ineffective' || state === 'weak') && auc !== undefined &&
    roundTo3(2 * roundTo3(auc) - 1) >= RANKING_SKILL;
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

/** `gets <p>% of each class right` or `explains <p>% of the variation` for [value], with `only` when [isOnly]; a
 * regression's share of 0 or less is `none of the variation`. */
function levelPhrase(isRegression: boolean, value: number | undefined, isOnly: boolean): string {
  const percent = percentDown(value ?? 0);
  const only = isOnly ? 'only ' : '';
  if (!isRegression)
    return `gets ${only}${percent}% of each class right`;
  return percent <= 0 ? 'explains none of the variation' : `explains ${only}${percent}% of the variation`;
}

const capitalized = (text: string) => text.charAt(0).toUpperCase() + text.slice(1);

/** A naive model's value [dummy] and a perfect model's. */
function naiveLine(isRegression: boolean, dummy: number | undefined): string {
  return `${isRegression ? 'Always predicting the average' : 'A naive guess'} gets ${fixed(dummy)}, a perfect model ` +
    '1.000.';
}

/** Why the judged value is what it is: the test rows too few to judge and, with [withAllowance], the search
 * allowance; each when it applies. */
function searchLines(q: Quality, withAllowance: boolean): string[] {
  const lines: string[] = [];
  if (q.isTestTooSmall)
    lines.push(`The ${testRowsPrefix(q)}test rows are too few to judge, so the validation rows are used.`);
  const allowance = allowanceMargin(q);
  if (withAllowance && allowance !== undefined) {
    lines.push(`Less ${fixed(allowance)} for the search: the best of many trials looks better on the rows it was ` +
      'chosen by.');
  }
  return lines;
}

/** `<metric>: train <t>, <split> <v>.` */
function trainLine(q: Quality): string {
  return `${METRIC_LABELS[q.metric]}: train ${fixed(q.train)}, ${q.split} ${fixed(q.evaluated)}.`;
}

/** The gap's numbers: the metric on each split, then the skill on each (on the evaluated split less the search
 * allowance, as the gap is) and the kept share, which is their ratio. */
function gapDetail(q: Quality): string[] {
  return [trainLine(q), `Skill over a naive guess (0 is a naive guess, 1 a perfect model): train ` +
    `${fixed(q.trainSkill)}, ${q.split} ${fixed(q.skill)} (${keptPercent(q)}% kept).`];
}

/** `<Level> on <rows>.` for the [metric]'s [value], with [lines] and the naive model's [dummy] as the detail. */
function levelInsight(metric: PrimaryMetric, value: number | undefined, isOnly: boolean, rows: string, lines: string[],
  dummy: number | undefined): Insight {
  const isRegression = metric === 'r2';
  return itemOf(`${capitalized(levelPhrase(isRegression, value, isOnly))} on ${rows}.`,
    [...lines, naiveLine(isRegression, dummy)]);
}

/** The level on new rows, its value, why it is judged so and the naive model's. */
function levelItem(q: Quality, isOnly: boolean): Insight {
  return levelInsight(q.metric, q.evaluated, isOnly, 'new rows',
    [valueLine(METRIC_LABELS[q.metric], q.evaluated, judgedRowsOf(q)), ...searchLines(q, true)], q.dummy);
}

/** `<rows>` per class for the five smallest classes (equal ones by name), `, ...` past them; none without classes. */
function classCountsLine(classRows: Record<string, number> | undefined): string[] {
  const classes = Object.entries(classRows ?? {}).sort((a, b) => a[1] - b[1] || a[0].localeCompare(b[0]));
  const listed = classes.slice(0, MAX_COUNTED).map(([c, n]) => `${Math.round(n)} of '${c}'`).join(', ');
  return classes.length === 0 ? [] : [`${listed}${classes.length > MAX_COUNTED ? ', ...' : '.'}`];
}

/** `On the training rows '<feature>' alone predicts <target> with skill <skill>.` */
function proxyLineOf(proxy: TargetProxy, targetName: string): string {
  return `On the training rows '${proxy.feature}' alone predicts ${targetName} with skill ${fixed(proxy.skill)}.`;
}

/** The items of the quality's rule: the state in plain units, the numbers behind it and what to do next. */
function ruleItems(q: Quality, targetName: string): Insight[] {
  const label = METRIC_LABELS[q.metric];
  const isRegression = q.metric === 'r2';
  const judged = valueLine(label, q.evaluated, judgedRowsOf(q));
  const kept = keptPercent(q);
  const improve = itemOf('Add informative features or try another method.');
  switch (q.rule) {
  case 'high': {
    const fit = isFitCloser(q) ?
      itemOf(`Fits its training rows more closely: on new rows it keeps ${kept}% of its gain over a naive guess.`,
        gapDetail(q)) :
      itemOf('Does about as well as on its training rows.', [trainLine(q)]);
    const error = !isRegression || q.rmse === undefined ? [] : [itemOf(`Its typical error on new rows is ` +
      `${fixed(q.rmse.model)}.`, [`RMSE on ${judgedRowsOf(q)}, in the units of ${targetName}.`,
      `Always predicting the average: ${fixed(q.rmse.dummy)}.`])];
    return [levelItem(q, false), fit, ...error];
  }
  case 'level':
    return [levelItem(q, false), ...(isFitCloser(q) ?
      [itemOf(`On new rows it keeps ${kept}% of its gain over a naive guess.`, gapDetail(q))] : []),
    itemOf('To improve: try Find best model or more informative features.')];
  case 'moderateGap':
    return [levelItem(q, false), itemOf(`On new rows it keeps ${kept}% of its gain over a naive guess: it may be ` +
      'overfitting.', gapDetail(q)), itemOf('Try Tune or simpler settings.')];
  case 'largeGap':
    return [levelItem(q, true), itemOf(`On new rows it keeps only ${kept}% of its gain over a naive guess: it fits ` +
      'its training rows far better.', gapDetail(q)), itemOf('Try Tune, simpler settings or more rows.')];
  case 'lowTrain':
    return [itemOf(`Even on its training rows ${levelPhrase(isRegression, q.train, true)}.`,
      [valueLine(label, q.train, 'the training rows'), naiveLine(isRegression, q.dummyTrain)]), improve];
  case 'lowLevel':
    return [levelItem(q, true), improve];
  case 'noGain': {
    const isUnclear = (q.skill ?? 0) >= MIN_GAIN;
    const answer = q.majorityClass === undefined ? 'a naive guess' : `always answering '${q.majorityClass}'`;
    const guess = isRegression ? 'always predicting the average' : answer;
    const accuracy = isRegression || q.accuracy === undefined ? [] :
      [`Accuracy ${fixed(q.accuracy.model)}; ${answer} gets ${fixed(q.accuracy.dummy)}.`];
    const lines = [judged, ...searchLines(q, true), naiveLine(isRegression, q.dummy), ...accuracy,
      ...(isUnclear ? ['Its gain over the naive guess is within the uncertainty of the measurement.'] : [])];
    return [itemOf(`${isUnclear ? 'Not clearly' : 'No'} better than ${guess}.`, lines),
      ...(hasRankingTip(q) ? [] : [itemOf('This model found no usable signal in these features.')])];
  }
  case 'proxy':
    return q.proxy === undefined ? [] : [itemOf(`'${q.proxy.feature}' alone almost gives ${targetName} away.`,
      [proxyLineOf(q.proxy, targetName), 'Skill: 0 is a naive guess, 1 a perfect prediction.']), itemOf('Check the ' +
      'data for leaks: a copy of the target, an id ordered by it, or a value recorded afterwards.')];
  case 'tooGood':
    return [itemOf(isRegression ? 'Is almost perfect on new rows.' : 'Makes almost no errors on new rows.',
      [judged, ...searchLines(q, false)]),
    itemOf('Check that no feature gives the target away and that rows are not duplicated.')];
  case 'fewRows': {
    const rows = Math.round(q.rows ?? Object.values(q.classRows ?? {}).reduce((sum, n) => sum + n, 0));
    const margin = metricMargin(q);
    const value = `${label} ${fixed(q.evaluated)}`;
    return [itemOf(`Checked on only ${rows} rows, too few to judge.`, [...classCountsLine(q.classRows),
      ...(q.isTestTooSmall ? [`The ${testRowsPrefix(q)}test rows are too few as well.`] : []),
      ...(q.isEstimated ? [ESTIMATED_COUNTS] : [])]),
    itemOf(margin === undefined ? `${value} may be far off: a class has no ${q.split} rows.` :
      `${value} may be off by up to ${fixed(margin)}.`),
    itemOf('Use more rows or k-fold cross-validation.'),
    ...(q.proxy === undefined ? [] : [itemOf(`'${q.proxy.feature}' alone almost gives ${targetName} away: check it ` +
      'for leaks.', [proxyLineOf(q.proxy, targetName)])])];
  }
  case 'notChecked':
    return [itemOf('Not checked on rows it did not see.'),
      itemOf('Train it with k-fold cross-validation or a hold out.')];
  case 'constantTarget':
    return [itemOf(`${targetName} does not vary, so there is nothing to judge.`)];
  case 'rowsUnknown':
    return [itemOf('Its quality cannot be judged: the saved model does not record how many rows it was checked on.'),
      itemOf('Train it again to get a state.')];
  }
}

/** `Gets <p>% of each class right on the evaluated rows.` (detail: Balanced accuracy and a naive guess 1/K, K the
 * classes of [target] with rows) or `Explains <p>% of the variation on the evaluated rows.` (R2 and always predicting
 * the average); undefined without either metric. */
export function evaluatedLine(values: MetricValues, target: DG.Column): Insight | undefined {
  const {balancedAccuracy, r2} = values;
  const rows = 'the evaluated rows';
  const line = (metric: PrimaryMetric, value: number, dummy: number | undefined) =>
    levelInsight(metric, value, false, rows, [valueLine(METRIC_LABELS[metric], value, rows)], dummy);
  if (balancedAccuracy !== undefined) {
    const k = classCounts(target).size;
    return line('balancedAccuracy', balancedAccuracy, k === 0 ? undefined : 1 / k);
  }
  return r2 === undefined ? undefined : line('r2', r2, 0);
}

/** An evaluation's insights: the stored quality's (of the model's [targetName]), the evaluated line, then
 * resultInsights. */
export function evaluationInsights(result: Parameters<typeof resultInsights>[0], quality: Quality | undefined,
  targetName: string): Insight[] {
  const line = evaluatedLine(result.values, result.target);
  return [...qualityInsights(quality, targetName), ...(line === undefined ? [] : [line]), ...resultInsights(result)];
}

/** An insight as text: what it says, the numbers behind it and a list of them. */
export type InsightText = Omit<Insight, 'panel' | 'term'>;

/** [insight] without its panel and term. */
export const insightText = ({panel: _, term: __, ...text}: Insight): InsightText => text;

export interface QualityReport { state: QualityState; label: string; text: string; sentence: string;
  insights: InsightText[]; metric: PrimaryMetric; split: EvaluatedSplit; evaluated: number | null;
  validation: number | null; test: number | null; train: number; dummy: number; skill: number | null;
  gap: number | null; isGapShown: boolean; allowance: number | null; halfWidth: number | null; isEstimated: boolean }

/** The quality as the API returns it: [sentence] the texts of {@link qualityInsights} joined, [insights] the items
 * themselves; null without one (an infinite or unknown half-width is null). */
export function qualityReportOf(quality: Quality | undefined, targetName: string): QualityReport | null {
  if (quality === undefined)
    return null;
  const {state, metric, split} = quality;
  const insights = qualityInsights(quality, targetName).map(insightText);
  return {state, label: QUALITY_LABELS[state], text: qualityText(quality),
    sentence: insights.map((i) => i.text).join(' '), insights, metric, split, evaluated: quality.evaluated ?? null,
    validation: quality.validation ?? null, test: quality.test ?? null, train: quality.train,
    dummy: quality.dummy, skill: quality.skill ?? null, gap: quality.gap ?? null,
    isGapShown: quality.isGapShown ?? false, allowance: quality.allowance ?? null,
    halfWidth: finiteHalfWidth(quality) ?? null, isEstimated: quality.isEstimated};
}

/** A class far from the average count makes its column unbalanced (a feature with a semantic type is not checked);
 * [target]'s classes are shown in **Class balance**, a feature's imbalance has its own text and term. */
function imbalanceInsights(columns: DG.Column[], target: DG.Column): Insight[] {
  const insights: Insight[] = [];
  for (const col of columns.filter((c) => c.isCategorical && (c === target || !c.semType))) {
    const counts = classCounts(col);
    const total = [...counts.values()].reduce((sum, n) => sum + n, 0);
    const reference = total / counts.size;
    if (![...counts.values()].some((n) => n / reference > 1 + IMBALANCE || n / reference < 1 - IMBALANCE))
      continue;
    const detail = shareLines(counts, col === target ? 'classes' : 'categories').join('\n');
    insights.push(col === target ?
      {text: 'The classes are unbalanced.', detail, panel: 'classBalance', term: 'classImbalance'} :
      {text: `The categories of ${col.name} are unbalanced.`, detail, term: 'featureImbalance'});
    if (insights.length === MAX_LISTED)
      break;
  }
  return insights;
}

/** `<class>: <share>%` for each class of [counts], one decimal, rounded so the shares add up to exactly 100 (the
 * largest remainders take the tenths left over); past {@link MAX_SHARES} classes, the largest ones and the rest in
 * one line, `other <n> <noun>`. */
function shareLines(counts: Map<string, number>, noun: 'classes' | 'categories'): string[] {
  let entries = [...counts];
  if (entries.length > MAX_SHARES) {
    const largest = [...entries].sort((a, b) => b[1] - a[1]);
    const kept = new Set(largest.slice(0, MAX_SHARES - 1).map(([name]) => name));
    const rest = largest.slice(MAX_SHARES - 1);
    entries = [...entries.filter(([name]) => kept.has(name)),
      [`other ${rest.length} ${noun}`, rest.reduce((sum, [, n]) => sum + n, 0)]];
  }
  const total = entries.reduce((sum, [, n]) => sum + n, 0);
  const exact = entries.map(([, n]) => n * 1000 / total);
  const tenths = exact.map(Math.floor);
  const left = 1000 - tenths.reduce((sum, t) => sum + t, 0);
  const byRemainder = exact.map((_, i) => i).sort((a, b) => (exact[b] - tenths[b]) - (exact[a] - tenths[a]));
  for (const i of byRemainder.slice(0, left))
    tenths[i]++;
  return entries.map(([name], i) => `${name}: ${(tenths[i] / 10).toFixed(1)}%`);
}

/** One insight for the pairs of numerical feature [columns] whose correlation is above 0.9 in absolute value, each
 * listed with its signed correlation; the one-hot columns of one feature of [oneHotCategories] are not paired with
 * each other. */
function correlationInsights(columns: DG.Column[], oneHotCategories: {[column: string]: string[]} = {}): Insight[] {
  const numerical = columns.filter((c) => c.matches(NUMERICAL));
  if (numerical.length < 2 || numerical.length > MAX_CORRELATED_COLUMNS)
    return [];
  const sources = new Map<string, string>();
  for (const [column, categories] of Object.entries(oneHotCategories)) {
    for (const category of categories)
      sources.set(oneHotName(column, category), column);
  }
  const pairs: string[] = [];
  for (let a = 0; a < numerical.length - 1; a++) {
    const stats = DG.Stats.fromColumn(numerical[a]);
    const source = sources.get(numerical[a].name);
    for (let b = a + 1; b < numerical.length; b++) {
      if (source !== undefined && sources.get(numerical[b].name) === source)
        continue;
      const r = stats.corr(numerical[b]);
      if (Math.abs(r) > CORRELATION)
        pairs.push(`${numerical[a].name} and ${numerical[b].name}: ${r.toFixed(2)}`);
    }
  }
  return pairs.length === 0 ? [] :
    [{text: 'Features are highly correlated.', items: pairs, panel: 'correlation', term: 'correlatedFeatures'}];
}

function uniqueInsights(columns: DG.Column[]): Insight[] {
  const insights: Insight[] = [];
  for (const col of columns.filter((c) => c.isCategorical && !c.semType)) {
    const share = uniqueShare(col);
    if (share > UNIQUE_SHARE) {
      insights.push({text: `Almost every value of ${col.name} is different; it will not help the model.`,
        detail: `${Math.round(share * 100)}% of its values are unique (above ${UNIQUE_SHARE * 100}%).`,
        term: 'uniqueValues'});
    }
  }
  return insights;
}

/** [value] to 3 decimals, bracketed when it prints negative: the subtracted operand. */
function subtrahend(value: number): string {
  const text = value.toFixed(3);
  return text.startsWith('-') ? `(${text})` : text;
}

/** The residuals' tails: the top quarter (Q4 - Q3) or the bottom one (Q1 - Q0) more than four times as wide as the
 * middle half (Q3 - Q1). */
function residualInsights(target: DG.Column, prediction: DG.Column): Insight[] {
  const stats = DG.Stats.fromColumn(residualsOf(target, prediction));
  const [q0, q1, q3, q4] = [stats.min, stats.q1, stats.q3, stats.max];
  const middle = `Q3 - Q1 = ${q3.toFixed(3)} - ${subtrahend(q1)} = ${(q3 - q1).toFixed(3)}`;
  if (q4 - q3 > TAIL_FACTOR * (q3 - q1)) {
    return [{text: 'Large errors are mostly on one side: the model over-predicts.', panel: 'residuals',
      term: 'oneSidedErrors',
      detail: `Q4 - Q3 = ${q4.toFixed(3)} - ${subtrahend(q3)} = ${(q4 - q3).toFixed(3)}\n${middle}`}];
  }
  if (q1 - q0 > TAIL_FACTOR * (q3 - q1)) {
    return [{text: 'Large errors are mostly on one side: the model under-predicts.', panel: 'residuals',
      term: 'oneSidedErrors',
      detail: `Q1 - Q0 = ${q1.toFixed(3)} - ${subtrahend(q0)} = ${(q1 - q0).toFixed(3)}\n${middle}`}];
  }
  return [];
}

/** One insight for every statistic of the predictions far from the target's. */
function statisticInsights(target: DG.Column, prediction: DG.Column): Insight[] {
  const far = statisticsOf(target, prediction).filter(({actual, predicted}) => Number.isFinite(actual) &&
    Number.isFinite(predicted) && !areValuesSimilar(actual, predicted));
  if (far.length === 0)
    return [];
  return [{text: 'The predictions\' statistics deviate significantly from the actual ones.', panel: 'statistics',
    items: far.map(({id, actual, predicted}) =>
      `${id}: predicted ${predicted.toFixed(3)}, actual ${actual.toFixed(3)}`)}];
}
