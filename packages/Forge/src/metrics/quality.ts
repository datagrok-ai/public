import {fixed, MetricId, MetricValues, roundTo3} from './metrics';

export type MeasuredSplit = 'train' | 'validation' | 'test';
export interface SplitValues { train: MetricValues; validation: MetricValues; test?: MetricValues }
export interface SplitCounts { train: number; validation: number; test?: number }
export interface SplitClassRows { train: Record<string, number>; validation: Record<string, number>;
  test?: Record<string, number> }
/** A feature that alone predicts the target: its name and its single-feature skill, 3 decimals. */
export interface TargetProxy { feature: string; skill: number }
/** The single-feature skill from which a feature is a target proxy. */
export const PROXY_SKILL = 0.99;

export type QualityState = 'reliable' | 'decent' | 'overtrained' | 'unreliable' | 'weak' | 'ineffective' |
  'suspicious' | 'uncertain';
export type QualityColor = 'good' | 'warn' | 'bad';
export const QUALITY_LABELS: Record<QualityState, string> = {reliable: 'Reliable', decent: 'Decent',
  overtrained: 'Overtrained', unreliable: 'Unreliable', weak: 'Weak', ineffective: 'Ineffective',
  suspicious: 'Suspicious', uncertain: 'Uncertain'};
export const QUALITY_COLORS: Record<QualityState, QualityColor> = {reliable: 'good', decent: 'good',
  overtrained: 'warn', suspicious: 'warn', uncertain: 'warn', unreliable: 'bad', weak: 'bad', ineffective: 'bad'};
type QualityRule = 'notChecked' | 'constantTarget' | 'rowsUnknown' | 'fewRows' | 'proxy' | 'tooGood' |
  'noGain' | 'lowTrain' | 'largeGap' | 'moderateGap' | 'high' | 'level' | 'lowLevel';
export type PrimaryMetric = 'balancedAccuracy' | 'r2';
const PRIMARY_METRICS = ['balancedAccuracy', 'r2'] as const satisfies readonly PrimaryMetric[];
const HALF_WIDTH_LIMIT = 0.2;
const TOO_GOOD = 0.999;
export const MIN_GAIN = 0.1;
const LOW: Record<PrimaryMetric, number> = {balancedAccuracy: 0.4, r2: 0.3};
const HIGH = 0.6;
const GAP_MID = 0.2;
const GAP_HIGH = 0.4;
/** The gap from which a Reliable model fits its training data more closely and the kept share is shown. */
const FIT_GAP = 0.1;
const Z95 = 1.96;
/** The largest standard deviation of R2 times sqrt(n): 4 R2 (1 - R2)^2 is largest at R2 = 1/3 (Olkin and Finn). */
const R2_SD = Math.sqrt(16 / 27);

/** A regressor's standard error of R2 per evaluated split. */
export interface SplitErrors { validation: number; test?: number }
/** What the state is read from: a metrics record (a new one carries every fact). */
export interface QualityFacts { train: MetricValues; validation: MetricValues; test?: MetricValues;
  baseline?: MetricValues; dummy?: SplitValues; rows?: SplitCounts; classRows?: SplitClassRows;
  majorityClass?: string; proxy?: TargetProxy; r2Se?: SplitErrors; positiveClass?: string;
  classes?: {label: string; rows: number}[] }
/** What an old record lacks, worked out by the caller from the model row: the evaluated rows of each split, the
 * target's classes; and the completed trials of the search that chose the model. */
export interface QualityContext { rows?: {validation?: number; test?: number}; classes?: string[];
  searchTrials?: number }
export type EvaluatedSplit = 'validation' | 'test';
export interface Quality {
  state: QualityState; rule: QualityRule; metric: PrimaryMetric; split: EvaluatedSplit;
  /** The primary metric on the evaluated split; undefined for notChecked. */
  evaluated?: number; train: number; dummy: number; dummyTrain: number;
  /** The primary metric on each split, 3 decimals. */
  validation?: number; test?: number;
  /** The evaluated skill (less the search allowance when `allowance` is set), the training skill and the share of it
   * lost (none when the evaluated skill is not below the training skill). */
  skill?: number; trainSkill?: number; gap?: number;
  /** The gap's skill difference exceeds the half-width. */
  isGapShown?: boolean;
  /** The skill taken off for a search of two or more trials judged on Validation. */
  allowance?: number;
  /** On the skill scale; undefined when the row counts are unknown, Infinity when a class has no evaluated rows. */
  halfWidth?: number;
  rows?: number; classRows?: Record<string, number>;
  /** The test rows, and whether the record's Test values were rejected for a half-width over the limit. */
  testRows?: number; isTestTooSmall?: boolean;
  /** A dummy value or the counts were recovered from an old record. */
  isEstimated: boolean;
  majorityClass?: string; proxy?: TargetProxy;
  accuracy?: {model: number; dummy: number}; mae?: {model: number; dummy: number}; auc?: number;
}

/** The state of a model by its primary metric on the evaluated split (Test when its half-width is within the limit,
 * else Validation, less one standard error after a search of two or more trials) against a naive model's (1/K for
 * Balanced accuracy, the measured dummy for R2), every value rounded to 3 decimals first; the first rule of the
 * cascade that fires decides it: the level decides the band, the gap only chooses inside it and only when it exceeds
 * the half-width. Undefined without Balanced accuracy or R2 on the training rows, or for a classification of fewer
 * than two classes. */
export function qualityOf(facts: QualityFacts, context: QualityContext = {}): Quality | undefined {
  const metric = PRIMARY_METRICS.find((id) => facts.train[id] !== undefined);
  const trainValue = metric === undefined ? undefined : facts.train[metric];
  if (metric === undefined || trainValue === undefined)
    return undefined;
  const t = roundTo3(trainValue);
  const isClassification = metric === 'balancedAccuracy';
  const trainClassRows = facts.classRows?.train;
  const trainClasses = trainClassRows !== undefined ? Object.keys(trainClassRows) :
    facts.classes?.map((c) => c.label) ?? context.classes?.filter((c) => c !== '') ?? [];
  const k = trainClasses.length;
  if (isClassification && k < 2)
    return undefined;
  const dTrain = roundTo3(isClassification ? 1 / k : facts.dummy?.train.r2 ?? facts.baseline?.r2 ?? 0);
  const naiveOf = (split: EvaluatedSplit) => roundTo3(isClassification ? 1 / k : facts.dummy?.[split]?.r2 ?? 0);

  const splitStats = (split: EvaluatedSplit) => {
    const value = facts[split]?.[metric];
    const d = naiveOf(split);
    const rows = facts.rows?.[split] ?? context.rows?.[split];
    const equalRows = rows === undefined ? undefined : Object.fromEntries(trainClasses.map((c) => [c, rows / k]));
    const classRows = !isClassification ? undefined :
      facts.classRows?.[split] ?? scaledClassRows(facts.classes, rows) ?? equalRows;
    const width = isClassification ? classHalfWidthOf(trainClasses, classRows) :
      r2HalfWidthOf(rows, facts.r2Se?.[split], d);
    const halfWidth = width === undefined || !Number.isFinite(width) ? width : roundTo3(width);
    return {v: value === undefined ? undefined : roundTo3(value), d, rows, classRows, halfWidth};
  };
  const [validationStats, testStats] = [splitStats('validation'), splitStats('test')];
  const testHalfWidth = testStats.v === undefined ? undefined : testStats.halfWidth;
  const isTestJudged = testHalfWidth !== undefined && testHalfWidth <= HALF_WIDTH_LIMIT;
  const split: EvaluatedSplit = isTestJudged ? 'test' : 'validation';
  const {v, d, rows, classRows, halfWidth} = isTestJudged ? testStats : validationStats;
  const values = facts[split] ?? {};
  const evaluatedAccuracy = values.accuracy;
  const classShare = isClassification ? majorityShareOf(facts.classRows?.[split] ??
    scaledClassRows(facts.classes, rows), facts.majorityClass) : undefined;
  const dummyAccuracy = classShare ?? facts.dummy?.[split]?.accuracy ?? facts.baseline?.accuracy;
  const [modelMae, dummyMae] = [values.mae, facts.dummy?.[split]?.mae];
  const quality: Quality = {state: 'uncertain', rule: 'notChecked', metric, split, train: t, dummy: d,
    dummyTrain: dTrain, isEstimated: facts.dummy?.[split] === undefined || facts.rows?.[split] === undefined,
    ...(v === undefined ? {} : {evaluated: v}), ...(halfWidth === undefined ? {} : {halfWidth}),
    ...(validationStats.v === undefined ? {} : {validation: validationStats.v}),
    ...(testStats.v === undefined ? {} : {test: testStats.v}),
    ...(testHalfWidth !== undefined && testHalfWidth > HALF_WIDTH_LIMIT ? {isTestTooSmall: true} : {}),
    ...(testStats.rows === undefined ? {} : {testRows: testStats.rows}),
    ...(rows === undefined ? {} : {rows}), ...(classRows === undefined ? {} : {classRows}),
    ...(facts.majorityClass === undefined ? {} : {majorityClass: facts.majorityClass}),
    ...(facts.proxy === undefined ? {} : {proxy: facts.proxy}),
    ...(evaluatedAccuracy === undefined || dummyAccuracy === undefined ? {} :
      {accuracy: {model: evaluatedAccuracy, dummy: dummyAccuracy}}),
    ...(modelMae === undefined || dummyMae === undefined ? {} : {mae: {model: modelMae, dummy: dummyMae}}),
    ...(facts.positiveClass === undefined || values.auc === undefined ? {} : {auc: values.auc})};
  const judged = (state: QualityState, rule: QualityRule): Quality => ({...quality, state, rule});
  if (v === undefined)
    return judged('uncertain', 'notChecked');
  if (metric === 'r2' && (d >= 1 || dTrain >= 1))
    return judged('uncertain', 'constantTarget');
  const raw = roundTo3((v - d) / (1 - d));
  const trainSkill = roundTo3((t - dTrain) / (1 - dTrain));
  Object.assign(quality, {skill: raw, trainSkill});
  if (halfWidth === undefined)
    return judged('uncertain', 'rowsUnknown');
  if (halfWidth > HALF_WIDTH_LIMIT)
    return judged('uncertain', 'fewRows');
  const allowance = split === 'validation' && (context.searchTrials ?? 0) >= 2 ? roundTo3(halfWidth / Z95) : 0;
  const skill = allowance > 0 ? roundTo3(raw - allowance) : raw;
  if (allowance > 0)
    Object.assign(quality, {allowance, skill});
  if (facts.proxy !== undefined && facts.proxy.skill >= PROXY_SKILL)
    return judged('suspicious', 'proxy');
  if (raw >= TOO_GOOD)
    return judged('suspicious', 'tooGood');
  if (skill < Math.max(MIN_GAIN, halfWidth))
    return judged('ineffective', 'noGain');
  const gap = trainSkill > 0 && skill < trainSkill ? roundTo3(1 - skill / trainSkill) : undefined;
  const isGapShown = gap !== undefined && roundTo3(trainSkill - skill) > halfWidth;
  Object.assign(quality, gap === undefined ? {} : {gap}, {isGapShown});
  const low = LOW[metric];
  if (skill < low) {
    return trainSkill < low ? judged('weak', 'lowTrain') :
      gap !== undefined && gap >= GAP_HIGH && isGapShown ? judged('unreliable', 'largeGap') :
        judged('weak', 'lowLevel');
  }
  if (skill < HIGH) {
    return gap !== undefined && gap >= GAP_MID && isGapShown ? judged('overtrained', 'moderateGap') :
      judged('decent', 'level');
  }
  return judged('reliable', 'high');
}

/** The training rows per class of an old record scaled to [rows] evaluated rows (a stratified split keeps the
 * shares). */
function scaledClassRows(classes: QualityFacts['classes'], rows: number | undefined):
  Record<string, number> | undefined {
  if (classes === undefined || rows === undefined)
    return undefined;
  const total = classes.reduce((sum, c) => sum + c.rows, 0);
  return total === 0 ? undefined : Object.fromEntries(classes.map((c) => [c.label, Math.round(c.rows * rows / total)]));
}

/** The share of the rows in [majority]'s class (the largest class when it is not given or not listed), 3 decimals:
 * the Accuracy of always answering that class; undefined without the counts. */
function majorityShareOf(classRows: Record<string, number> | undefined, majority: string | undefined):
  number | undefined {
  if (classRows === undefined)
    return undefined;
  const counts = Object.values(classRows);
  const total = counts.reduce((sum, n) => sum + n, 0);
  if (total === 0)
    return undefined;
  const count = majority !== undefined && majority in classRows ? classRows[majority] : Math.max(...counts);
  return roundTo3(count / total);
}

/** A classifier's half-width on the skill scale from the evaluated rows of each of [classes]; Infinity when a class
 * has none, undefined without the counts. */
function classHalfWidthOf(classes: string[], classRows: Record<string, number> | undefined): number | undefined {
  return classRows === undefined ? undefined :
    Z95 / (2 * (classes.length - 1)) * Math.sqrt(classes.reduce((sum, c) => sum + 1 / (classRows[c] ?? 0), 0));
}

/** A regressor's half-width on the skill scale: the larger of the one from its standard error of R2 [se] and the
 * widest one for [rows]; undefined without the rows. */
function r2HalfWidthOf(rows: number | undefined, se: number | undefined, dummy: number): number | undefined {
  return rows === undefined ? undefined :
    Math.max(se === undefined ? 0 : Z95 * se / (1 - dummy), Z95 * R2_SD / Math.sqrt(rows));
}

/** The state's short text (the quality tooltip, the evidence finding, the API's `text`). */
export function qualityText(q: Quality): string {
  const isRegression = q.metric === 'r2';
  switch (q.state) {
  case 'reliable':
    return isFitCloser(q) ? 'Performs well on new data; it fits its training data more closely.' :
      'Performs well on new data, about as well as on its training data.';
  case 'decent': return 'Works on new data, with room to improve.';
  case 'overtrained': return 'Works on new data, but noticeably worse than on its training data.';
  case 'unreliable': return 'Performs much worse on new data than on its training data.';
  case 'weak':
    if (q.rule === 'lowLevel')
      return isRegression ? 'Explains little of the variation on new data.' : 'Makes many errors on new data.';
    return isRegression ? 'Explains little of the variation even on its training data.' :
      'Makes many errors even on its training data: it misses the patterns.';
  case 'ineffective':
    return isRegression ? 'No better than always predicting the average.' : q.majorityClass === undefined ?
      'No better than a naive guess.' : `No better than always answering '${q.majorityClass}'.`;
  case 'suspicious':
    return q.rule === 'proxy' ? 'One feature alone almost gives the target away: check the data for leaks.' :
      'Almost no errors: check the data for leaks or duplicates.';
  case 'uncertain':
    return q.rule === 'notChecked' ? 'Not checked on rows it did not see.' : q.rule === 'constantTarget' ?
      'The target does not vary: there is nothing to judge.' : q.rule === 'rowsUnknown' ?
        'Not known how many rows it was checked on.' : 'Too few rows to judge its quality reliably.';
  }
}

/** The gap is {@link FIT_GAP} or more: the model fits its training data more closely than new data. */
export function isFitCloser(q: Quality): boolean {
  return q.gap !== undefined && q.gap >= FIT_GAP;
}

/** The gap is {@link GAP_MID} or more: the model loses a fifth or more of its training skill on new data. */
export function isGapWide(q: Quality): boolean {
  return q.gap !== undefined && q.gap >= GAP_MID;
}

/** The largest margin a Quality allows, on the metric's own scale: the half-width limit times (1 - dummy). */
export function limitMargin(q: Quality): number {
  return roundTo3(HALF_WIDTH_LIMIT * (1 - q.dummy));
}

/** The half-width when it is known and finite. */
export function finiteHalfWidth({halfWidth}: Quality): number | undefined {
  return halfWidth !== undefined && Number.isFinite(halfWidth) ? halfWidth : undefined;
}

/** The margin of the evaluated value on the metric's own scale: halfWidth * (1 - dummy), 3 decimals; undefined
 * when halfWidth is undefined or not finite. */
export function metricMargin(q: Quality): number | undefined {
  const halfWidth = finiteHalfWidth(q);
  return halfWidth === undefined ? undefined : roundTo3(halfWidth * (1 - q.dummy));
}

/** A share in whole percent, rounded down so that a text never crosses a threshold the value is below. */
export function percentDown(share: number): number {
  return Math.floor(100 * share + 1e-9);
}

/** A share as text: `<p>%` rounded down, `under 1%` below 0.01. */
export function percentText(share: number): string {
  return share < 0.01 ? 'under 1%' : `${percentDown(share)}%`;
}

/** The share of its gain over a naive guess a model keeps on new data, in percent. */
export function keptPercent(q: Quality): number | undefined {
  return q.gap === undefined ? undefined : percentDown(1 - q.gap);
}

/** The search allowance on the metric's own scale: allowance * (1 - dummy), 3 decimals; undefined without one. */
export function allowanceMargin(q: Quality): number | undefined {
  return q.allowance === undefined ? undefined : roundTo3(q.allowance * (1 - q.dummy));
}

/** One row of the quality's numbers; [isJudged] marks the split the state was judged on. */
interface QualityRow { caption: string; value: string; isJudged?: boolean;
  /** The line the quality tooltip shows under the table instead of the row. */
  note?: string }

/** The note under the quality's numbers when the counts were recovered from an old record. */
export const ESTIMATED_COUNTS = 'Row counts estimated from the saved model.';

/** The quality's numbers: `Validation`, `Test` (when the record has them), `Train`, `Naive guess`, the judged split's
 * row marked; then, each with its note, `Search allowance − <a>` (`Less <a> for the search.`), `Gain kept on new data
 * <k>%` (a gap of {@link FIT_GAP} or more, `Keeps <k>% of its gain over a naive guess on new rows.`),
 * `Uncertainty ± <margin>` (uncertain / fewRows with a finite margin, `May be off by up to <margin>.`),
 * `Gives it away <feature>` (suspicious / proxy, `'<feature>' alone gives it away.`). */
export function qualityRows(q: Quality): QualityRow[] {
  const rows: QualityRow[] = [];
  const splitRow = (split: EvaluatedSplit, caption: string) =>
    rows.push({caption, value: fixed(q[split]), isJudged: q.split === split});
  if (q.validation !== undefined || q.split === 'validation')
    splitRow('validation', 'Validation');
  if (q.test !== undefined || q.split === 'test')
    splitRow('test', 'Test');
  rows.push({caption: 'Train', value: fixed(q.train)}, {caption: 'Naive guess', value: fixed(q.dummy)});
  const allowance = allowanceMargin(q);
  if (allowance !== undefined) {
    rows.push({caption: 'Search allowance', value: `− ${fixed(allowance)}`,
      note: `Less ${fixed(allowance)} for the search.`});
  }
  const kept = keptPercent(q);
  if (isFitCloser(q) && kept !== undefined) {
    rows.push({caption: 'Gain kept on new data', value: `${kept}%`,
      note: `Keeps ${kept}% of its gain over a naive guess on new rows.`});
  }
  const margin = metricMargin(q);
  if (q.rule === 'fewRows' && margin !== undefined)
    rows.push({caption: 'Uncertainty', value: `± ${fixed(margin)}`, note: `May be off by up to ${fixed(margin)}.`});
  if (q.rule === 'proxy' && q.proxy !== undefined)
    rows.push({caption: 'Gives it away', value: q.proxy.feature, note: `'${q.proxy.feature}' alone gives it away.`});
  return rows;
}

/** The rows as text, one `<caption> <value>` each; the judged split's caption reads `<caption> (judged)` when both
 * Validation and Test are listed. */
export function qualityRowTexts(q: Quality): string[] {
  const rows = qualityRows(q);
  const isBoth = rows.some((r) => r.caption === 'Validation') && rows.some((r) => r.caption === 'Test');
  return rows.map((r) => `${r.caption}${isBoth && r.isJudged ? ' (judged)' : ''} ${r.value}`);
}

/** The evidence of an orange or red state: the primary metric's value it marks and why. */
export interface MetricFinding { id: MetricId; kind: QualityState; color: QualityColor; splits: MeasuredSplit[];
  text: string; detail: string }

/** The one finding of an orange or red state: the primary metric's evaluated value (its Train value for weak /
 * lowTrain), the state's text, its numbers as `<caption> <value>, ...`; none for a green state or no quality. */
export function qualityFindings(q: Quality | undefined): MetricFinding[] {
  if (q === undefined || QUALITY_COLORS[q.state] === 'good')
    return [];
  const splits: MeasuredSplit[] = [q.rule === 'lowTrain' ? 'train' : q.split];
  return [{id: q.metric, kind: q.state, color: QUALITY_COLORS[q.state], splits, text: qualityText(q),
    detail: qualityRowTexts(q).join(', ')}];
}
