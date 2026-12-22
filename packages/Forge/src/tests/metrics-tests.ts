import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {category, expect, expectArray, expectExceptionAsync, expectFloat, test}
  from '@datagrok-libraries/test/src/test';
import {ForgeError} from '../forge-error';
import {dummyOf, dummyOutOfFold} from '../metrics/dummy';
import {aucOf, aucOfProbabilities, BEST_THRESHOLD_METRICS, bestThreshold, CLASS_METRIC_IDS,
  ClassProbabilities, classificationMetrics, defaultMetricOf, measuredRows, METRIC_IDS,
  METRIC_LABELS, MetricId, MetricValues, metricsOf, probabilityMetrics, probabilityOf, r2StandardError,
  regressionMetrics} from '../metrics/metrics';
import {targetProxyOf} from '../metrics/proxy';
import {allowanceMargin, metricMargin, percentDown, percentText, PrimaryMetric, Quality, QualityContext,
  qualityFindings, QualityFacts, qualityOf, qualityRows, qualityRowTexts, qualityText, TargetProxy}
  from '../metrics/quality';
import {ClassificationReport, classificationReport, curvesOf} from '../metrics/report';
import {defaultMetric, directionOf, SEARCH_METRICS} from '../training/search';
import {metricsRecordOf} from '../training/train-model';
import {residualsOf, STATISTIC_IDS, statisticsOf} from '../metrics/statistics';

const numbers = (values: (number | null)[]) => DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'n', values);
const labels = (values: string[]) => DG.Column.fromList(DG.COLUMN_TYPE.STRING, 's', values);

function expectMetric(metrics: MetricValues, id: MetricId, expected: number): void {
  expectFloat(metrics[id] ?? NaN, expected, 1e-3, id);
}

function expectNoMetric(metrics: MetricValues, id: MetricId): void {
  expect(metrics[id] === undefined, true, `Unexpected ${id} ${metrics[id]}`);
}

interface FactsOptions { dummy?: number; dummyTrain?: number; rows?: number; classRows?: number[]; proxy?: TargetProxy }

/** A new record of the primary [metric]: its train and evaluated values, the dummy's R2 (0 by default, so a
 * regressor's skill is the value; a classifier's naive value is 1/K whatever is stored) and the rows, split equally
 * over two classes for a classifier unless [classRows] are given. */
function factsOf(metric: PrimaryMetric, train: number, evaluated: number | undefined,
  options: FactsOptions = {}): QualityFacts {
  const {dummy = 0, dummyTrain = 0, rows = 1000, classRows = [rows / 2, rows / 2], proxy} = options;
  const value = (v: number | undefined): MetricValues => {
    const values: MetricValues = {};
    if (v !== undefined)
      values[metric] = v;
    return values;
  };
  const perClass = Object.fromEntries(classRows.map((n, k) => [`c${k}`, n]));
  return {train: value(train), validation: value(evaluated),
    dummy: {train: value(dummyTrain), validation: value(dummy)}, rows: {train: rows, validation: rows},
    ...(metric === 'balancedAccuracy' ? {classRows: {train: perClass, validation: perClass}} : {}),
    ...(proxy === undefined ? {} : {proxy})};
}

function stateOf(facts: QualityFacts, context: QualityContext = {}): string {
  const quality = qualityOf(facts, context);
  return `${quality?.state} ${quality?.rule}`;
}

function judged(facts: QualityFacts, context: QualityContext = {}): Quality {
  const quality = qualityOf(facts, context);
  if (quality === undefined)
    throw new Error('No quality');
  return quality;
}

const named = (name: string, values: number[]) => DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, name, values);
const repeated = (counts: [string, number][]) => counts.flatMap(([label, n]) => Array<string>(n).fill(label));

// eslint-disable-next-line max-lines-per-function
category('Metrics', () => {
  test('regression metrics match hand-computed values', async () => {
    const metrics = regressionMetrics(numbers([1, 2, 3, 4]), numbers([1.5, 2, 2.5, 5]));
    expectMetric(metrics, 'mse', 0.375);
    expectMetric(metrics, 'rmse', 0.6124);
    expectMetric(metrics, 'mae', 0.5);
    expectMetric(metrics, 'r2', 0.7);
  });

  test('r2 on a constant target follows the scikit-learn convention', async () => {
    expect(regressionMetrics(numbers([2, 2, 2]), numbers([2, 2, 2])).r2, 1);
    expect(regressionMetrics(numbers([2, 2, 2]), numbers([1, 2, 3])).r2, 0);
  });

  test('missing pairs are left out', async () => {
    const metrics = regressionMetrics(numbers([1, null, 3, 4]), numbers([1.5, 2, 2.5, 5]));
    expectMetric(metrics, 'mse', (0.25 + 0.25 + 1) / 3);
  });

  test('binary metrics match the confusion-matrix definitions', async () => {
    const metrics = classificationMetrics(labels(['a', 'a', 'b', 'b']), labels(['a', 'b', 'b', 'b']), 'a');
    expectMetric(metrics, 'accuracy', 0.75);
    expectMetric(metrics, 'sensitivity', 0.5);
    expectMetric(metrics, 'specificity', 1);
    expectMetric(metrics, 'precision', 1);
    expectMetric(metrics, 'npv', 0.6667);
    expectMetric(metrics, 'f1', 0.6667);
  });

  test('a share with a zero denominator is omitted', async () => {
    const metrics = classificationMetrics(labels(['a', 'a']), labels(['a', 'a']), 'a');
    expectMetric(metrics, 'sensitivity', 1);
    expectMetric(metrics, 'precision', 1);
    expectMetric(metrics, 'accuracy', 1);
    expectMetric(metrics, 'f1', 1);
    expectNoMetric(metrics, 'specificity');
    expectNoMetric(metrics, 'npv');
  });

  test('multiclass metrics match hand-computed values', async () => {
    const metrics = classificationMetrics(labels(['a', 'a', 'b', 'b', 'c']), labels(['a', 'b', 'b', 'b', 'c']), 'a');
    expectMetric(metrics, 'accuracy', 0.8);
    expectMetric(metrics, 'f1', (2 / 3 + 0.8 + 1) / 3);
    for (const id of ['sensitivity', 'specificity', 'precision', 'npv'] as const)
      expectNoMetric(metrics, id);
  });

  test('balanced accuracy and MCC match the hand-computed values and the Crux report', async () => {
    const metrics = classificationMetrics(labels(['a', 'a', 'b', 'b', 'c']), labels(['a', 'b', 'b', 'b', 'c']), 'a');
    expectMetric(metrics, 'balancedAccuracy', 2.5 / 3);
    expectMetric(metrics, 'mcc', 11 / Math.sqrt(16 * 14));
    const cases: [string[], string[]][] = [[['a', 'a', 'b', 'b', 'a', 'b'], ['a', 'b', 'b', 'a', 'a', 'b']],
      [['a', 'a', 'b', 'b', 'c', 'c', 'a'], ['a', 'b', 'b', 'c', 'c', 'a', 'a']],
      [['a', 'a', 'b', 'b'], ['a', 'c', 'b', 'b']], [['a', 'a', 'b'], ['a', 'a', 'a']]];
    for (const [actual, predicted] of cases) {
      const ts = classificationMetrics(labels(actual), labels(predicted), 'a');
      const report = (await classificationReport(labels(actual), labels(predicted)))!;
      expectFloat(ts.balancedAccuracy ?? NaN, report.balancedAccuracy, 1e-9, `balanced accuracy ${predicted}`);
      expectFloat(ts.mcc ?? NaN, report.mcc, 1e-9, `mcc ${predicted}`);
    }
  });

  test('bool and string labels compare as text', async () => {
    const actual = DG.Column.fromList(DG.COLUMN_TYPE.BOOL, 'b', [true, false, true]);
    const metrics = classificationMetrics(actual, labels(['true', 'true', 'true']), 'true');
    expectMetric(metrics, 'accuracy', 0.6667);
    expectMetric(metrics, 'sensitivity', 1);
    expectMetric(metrics, 'specificity', 0);
  });

  test('empty overlap throws ForgeError', async () => {
    const isForgeError = (e: unknown) => e instanceof ForgeError;
    await expectExceptionAsync(async () => {
      regressionMetrics(numbers([null, null]), numbers([1, 2]));
    }, isForgeError);
    await expectExceptionAsync(async () => {
      classificationMetrics(labels(['a', 'b']), DG.Column.fromList(DG.COLUMN_TYPE.STRING, 's', [null, null]), 'a');
    }, isForgeError);
  });

  test('dummyOf and dummyOutOfFold: the most frequent class with the shares, the mean, fitted per fold', async () => {
    const target = labels(repeated([['a', 6], ['b', 3], ['c', 1]]));
    const dummy = dummyOf('classification', target, target.length);
    expect(dummy.label, 'a');
    const probabilities = dummy.probabilities;
    const shares = probabilities?.classes.map((c, k) => `${c} ${probabilities.columns[k].get(0).toFixed(3)}`);
    expectArray(shares ?? [], ['a 0.600', 'b 0.300', 'c 0.100']);
    const values = metricsOf('classification', target, dummy.prediction, undefined, dummy.probabilities);
    expectFloat(values.balancedAccuracy ?? NaN, 1 / 3, 1e-9, 'balancedAccuracy');
    expectFloat(values.accuracy ?? NaN, 0.6, 1e-9, 'accuracy');
    expect(values.mcc, 0);
    expect(dummyOf('classification', labels(['a', 'b']), 2).label, 'a', 'A tie goes to the earlier class');
    expect(dummyOf('regression', numbers([1, 2, 3, 6]), 4).prediction.get(0), 3);

    const series = numbers([1, 3, 5, 7]);
    const kFold = dummyOutOfFold('regression', series, Int32Array.from([0, 0, 1, 1]), true).prediction;
    expectArray(Array.from({length: 4}, (_, i) => kFold.get(i)), [6, 6, 2, 2]);
    const holdOut = dummyOutOfFold('regression', series, Int32Array.from([-1, -1, 0, 0]), false).prediction;
    expectArray([holdOut.isNone(0), holdOut.isNone(1), holdOut.get(2), holdOut.get(3)], [true, true, 2, 2]);

    const ten = numbers(Array.from({length: 10}, (_, i) => i + 1));
    const last = dummyOutOfFold('regression', ten, Int32Array.from({length: 10}, (_, i) => i < 8 ? -1 : 0), false);
    const r2 = metricsOf('regression', ten, last.prediction).r2 ?? NaN;
    expect(r2 < 0, true, `The dummy's hold-out R2 ${r2}`);
  });

  test('measuredRows: the paired rows and the rows per class', async () => {
    const rows = measuredRows('classification', labels(['a', 'b', 'a', '', 'a']), labels(['a', 'a', '', 'b', 'b']));
    expect(rows.rows, 3);
    expect(JSON.stringify(rows.classRows), JSON.stringify({a: 2, b: 1}));
    const numeric = measuredRows('regression', numbers([1, null, 3, 4]), numbers([1, 2, null, 4]));
    expect(`${numeric.rows} ${numeric.classRows}`, '2 undefined');
  });

  test('targetProxyOf: a copy of the target, a separating feature, a one-to-one category, none on iris', async () => {
    const y = Array.from({length: 40}, (_, i) => (i * 7) % 13 + i / 10);
    const noise = Array.from({length: 40}, (_, i) => (i * 5) % 11);
    const copy = targetProxyOf([named('noise', noise), named('x2', y.map((v) => 2 * v))], named('y', y), undefined, []);
    expect(`${copy?.feature} ${copy?.skill}`, 'x2 1');

    const twoClasses = labels(repeated([['a', 20], ['b', 20]]));
    const separating = targetProxyOf([named('x', Array.from({length: 40}, (_, i) => i))], twoClasses, 'a', []);
    expect(`${separating?.feature} ${separating?.skill}`, 'x 1');

    const classes = repeated([['a', 20], ['b', 20], ['c', 20]]);
    const category = DG.Column.fromStrings('code', classes.map((c) => `code ${c}`));
    expect(targetProxyOf([category], labels(classes), undefined, [])?.feature, 'code', 'The one-to-one category');
    const unique = DG.Column.fromStrings('id', classes.map((_, i) => `id ${i}`));
    expect(targetProxyOf([unique], labels(classes), undefined, []) === undefined, true, 'A mostly unique category');

    const iris = await grok.data.files.openTable('System:DemoFiles/iris.csv');
    const measurements = ['Sepal.Length', 'Sepal.Width', 'Petal.Length', 'Petal.Width'].map((c) => iris.getCol(c));
    expect(targetProxyOf(measurements, iris.getCol('Species'), undefined, []) === undefined, true, 'A proxy on iris');
  });

  test('targetProxyOf finds none for the default targets of demog and winequality', async () => {
    const demog = await grok.data.files.openTable('System:DemoFiles/demog.csv');
    const race = targetProxyOf(['AGE', 'HEIGHT', 'WEIGHT', 'SEX'].map((c) => demog.getCol(c)), demog.getCol('RACE'),
      undefined, []);
    expect(race === undefined, true, `demog RACE: ${JSON.stringify(race)}`);
    const wine = await grok.data.files.openTable('System:DemoFiles/winequality.csv');
    const type = wine.getCol('type');
    const features = wine.columns.toList().filter((c) => c !== type);
    const proxy = targetProxyOf(features, type, type.categories[0], []);
    expect(proxy === undefined, true, `winequality type: ${JSON.stringify(proxy)}`);
  });

  test('r2StandardError: the delta method on the rows\' residuals', async () => {
    const y = Array.from({length: 10}, (_, i) => i + 1);
    const errors = [0.5, -0.5, 0.5, -0.5, 0, 0, 1, -1, 0, 0];
    // var(a) 0.15, cov(a, b) -2/3, var(b) 528/9, R = 0.3 / 8.25 = 2/55, n mean(b)^2 = 680.625.
    expectFloat(r2StandardError(numbers(y), numbers(y.map((v, i) => v + errors[i]))) ?? NaN,
      Math.sqrt((0.15 + 8 / 165 + 64 / 825) / 680.625), 1e-9);
    expect(r2StandardError(numbers(y), numbers(y)), 0, 'A perfect prediction');
    expect(r2StandardError(numbers([1, 2]), numbers([1, 2])) === undefined, true, 'Two rows');
    const x = Array.from({length: 100}, (_, i) => i);
    const outlier = r2StandardError(numbers(x), numbers(x.map((v, i) => i === 50 ? v + 100 : v))) ?? NaN;
    expect(outlier > 0.770 / Math.sqrt(100), true, `One large outlier: ${outlier}`);
  });

  test('qualityOf: every rule of the cascade', async () => {
    const cases: [QualityFacts, string][] = [
      [factsOf('r2', 0.8, undefined), 'uncertain notChecked'],
      [factsOf('r2', 1, 1, {dummy: 1, dummyTrain: 1}), 'uncertain constantTarget'],
      [{train: {r2: 0.8}, validation: {r2: 0.7}}, 'uncertain rowsUnknown'],
      [factsOf('r2', 0.8, 0.8, {rows: 30}), 'uncertain fewRows'],
      [factsOf('r2', 0.7, 0.6, {proxy: {feature: 'x', skill: 1}}), 'suspicious proxy'],
      [factsOf('r2', 1, 0.999), 'suspicious tooGood'],
      [factsOf('r2', 0.5, 0.05), 'ineffective noGain'],
      [factsOf('r2', 0.25, 0.24), 'weak lowTrain'],
      [factsOf('r2', 1, 0.25), 'unreliable largeGap'],
      [factsOf('balancedAccuracy', 0.75, 0.65), 'unreliable largeGap'],
      [factsOf('r2', 0.4, 0.25), 'weak lowLevel'],
      [factsOf('r2', 1, 0.5), 'overtrained moderateGap'],
      [factsOf('r2', 0.5, 0.45), 'decent level'],
      [factsOf('r2', 0.8, 0.78), 'reliable high'],
      [factsOf('balancedAccuracy', 0.95, 0.9), 'reliable high'],
    ];
    for (const [facts, expected] of cases)
      expect(stateOf(facts), expected, JSON.stringify(facts));
  });

  test('qualityOf: the boundaries as shown', async () => {
    expect(stateOf(factsOf('r2', 0.62, 0.6)), 'reliable high', 'skill 0.600');
    expect(stateOf(factsOf('r2', 0.62, 0.599)), 'decent level', 'skill 0.599');
    const three = (train: number, validation: number) => factsOf('balancedAccuracy', train, validation,
      {classRows: [334, 333, 333]});
    expect(`${stateOf(three(0.63, 0.6))} ${judged(three(0.63, 0.6)).skill}`, 'decent level 0.4', 'skill 0.400');
    expect(`${stateOf(three(0.63, 0.599))} ${judged(three(0.63, 0.599)).skill}`, 'weak lowLevel 0.399',
      'skill 0.399');
    expect(stateOf(factsOf('r2', 0.5, 0.4)), 'overtrained moderateGap', 'gap 0.200, shown');
    expect(stateOf(factsOf('r2', 0.502, 0.402)), 'decent level', 'gap 0.199');
    const notShown = judged(factsOf('r2', 0.5, 0.35, {rows: 101}));
    expect(`${notShown.state} ${notShown.gap} ${notShown.halfWidth} ${notShown.isGapShown}`, 'decent 0.3 0.15 false',
      'gap 0.3, the skill difference equal to the half-width');
    expect(stateOf(factsOf('r2', 0.45, 0.27)), 'unreliable largeGap', 'gap 0.400, shown');
    expect(stateOf(factsOf('r2', 0.451, 0.271)), 'weak lowLevel', 'gap 0.399');
    const lowNotShown = judged(factsOf('r2', 0.4, 0.2, {rows: 57}));
    expect(`${lowNotShown.state} ${lowNotShown.rule} ${lowNotShown.gap} ${lowNotShown.halfWidth}`,
      'weak lowLevel 0.5 0.2', 'gap 0.5, not shown');
    expect(stateOf(factsOf('r2', 1, 0.6)), 'reliable high', 'A high skill with gap 0.4');
    expect(qualityText(judged(factsOf('r2', 1, 0.901))),
      'Performs well on new data, about as well as on its training data.', 'gap 0.099');
    expect(qualityText(judged(factsOf('r2', 1, 0.9))),
      'Performs well on new data; it fits its training data more closely.', 'gap 0.100');
    const better = judged(factsOf('r2', 0.28, 0.32));
    expect(`${better.state} ${better.rule} ${better.gap} ${better.isGapShown}`, 'decent level undefined false',
      'Validation better than train');
    const balanced = (a: number, b: number) => factsOf('balancedAccuracy', 0.9, 0.88, {rows: a + b, classRows: [a, b]});
    expect(judged(balanced(48, 48)).halfWidth, 0.2);
    expect(stateOf(balanced(48, 48)), 'reliable high', 'half-width 0.200');
    expect(judged(balanced(48, 47)).halfWidth, 0.201);
    expect(stateOf(balanced(48, 47)), 'uncertain fewRows', 'half-width 0.201');
    expect(stateOf(factsOf('r2', 0.999, 0.999)), 'suspicious tooGood');
    expect(stateOf(factsOf('r2', 0.999, 0.998)), 'reliable high', 'skill 0.998');
    expect(judged(factsOf('r2', 0.11, 0.1, {rows: 911})).halfWidth, 0.05);
    expect(stateOf(factsOf('r2', 0.11, 0.1, {rows: 911})), 'weak lowTrain', 'skill 0.100 with half-width 0.05');
    expect(stateOf(factsOf('r2', 0.11, 0.099, {rows: 911})), 'ineffective noGain');
    expect(judged(factsOf('r2', 0.5, 0.15, {rows: 63})).halfWidth, 0.19);
    expect(stateOf(factsOf('r2', 0.5, 0.15, {rows: 63})), 'ineffective noGain', 'skill 0.15 with half-width 0.19');
    expect(stateOf(factsOf('r2', 0.3, 0.3)), 'decent level', 'R2 0.3');
    expect(stateOf(factsOf('r2', 0.299, 0.299)), 'weak lowTrain', 'R2 0.299');
  });

  test('qualityOf: the spec\'s worked examples', async () => {
    const ba = (train: number, validation: number, classRows: number[], extra: Partial<QualityFacts> = {}) => {
      const rows = classRows.reduce((sum, n) => sum + n, 0);
      return {...factsOf('balancedAccuracy', train, validation, {rows, classRows}), ...extra};
    };
    const summary = (facts: QualityFacts, context: QualityContext = {}) => {
      const q = judged(facts, context);
      return `${q.state} ${q.rule} ${q.skill} ${q.trainSkill} ${q.gap} ${q.halfWidth}`;
    };
    const perClass = (a: number, b: number) => ({c0: a, c1: b});
    const cases: [QualityFacts, string, QualityContext?][] = [
      [ba(0.26, 0.252, [5267, 354, 157, 72], {majorityClass: 'Caucasian'}),
        'ineffective noGain 0.003 0.013 undefined 0.05'],
      [ba(1, 0.927, [50, 50, 50]), 'reliable high 0.891 1 0.109 0.12'],
      [ba(0.98, 0.98, [50, 50, 50]), 'reliable high 0.97 0.97 undefined 0.12'],
      [ba(0.873, 0.81, [2900, 2900]), 'reliable high 0.62 0.746 0.169 0.026'],
      [ba(0.633, 0.633, [2900, 2900]), 'weak lowTrain 0.266 0.266 undefined 0.026'],
      [ba(0.926, 0.582, [2900, 2900]), 'unreliable largeGap 0.164 0.852 0.808 0.026'],
      [factsOf('r2', 0.53, 0.527, {rows: 5850}), 'decent level 0.527 0.53 0.006 0.02'],
      [factsOf('r2', 0.297, 0.293, {rows: 6497}), 'weak lowTrain 0.293 0.297 0.013 0.019'],
      [factsOf('r2', 0.209, 0.207, {rows: 5850}), 'weak lowTrain 0.207 0.209 0.01 0.02'],
      [factsOf('r2', 0.944, 0.444, {rows: 30, dummy: -0.034}), 'uncertain fewRows 0.462 0.944 undefined 0.275'],
      [ba(0.9, 0.8, [6, 6]), 'uncertain fewRows 0.6 0.8 undefined 0.566'],
      [ba(1, 0.9, [10, 10, 10]), 'uncertain fewRows 0.85 1 undefined 0.268'],
      [{train: {balancedAccuracy: 0.8}, validation: {balancedAccuracy: 0.8}, test: {balancedAccuracy: 0.78},
        rows: {train: 400, validation: 400, test: 100}, classRows: {train: perClass(360, 40),
          validation: perClass(360, 40), test: perClass(90, 10)}}, 'decent level 0.517 0.6 0.138 0.163',
      {searchTrials: 20}],
      [ba(1, 0.973, [50, 50, 50]), 'reliable high 0.899 1 0.101 0.12', {searchTrials: 20}],
      [ba(0.78, 0.75, [500, 500]), 'decent level 0.5 0.56 0.107 0.062'],
      [factsOf('r2', 0.93, 0.5, {rows: 1600}), 'overtrained moderateGap 0.5 0.93 0.462 0.038'],
      [factsOf('r2', 0.36, 0.35, {rows: 1600, dummy: -0.002}), 'decent level 0.351 0.36 0.025 0.038'],
      [ba(0.74, 0.69, [500, 500]), 'weak lowLevel 0.38 0.48 0.208 0.062'],
      [ba(0.8, 0.66, [500, 500]), 'unreliable largeGap 0.32 0.6 0.467 0.062'],
      [ba(0.8, 0.735, [60, 60]), 'decent level 0.47 0.6 0.217 0.179'],
    ];
    for (const [i, [facts, expected, context]] of cases.entries())
      expect(summary(facts, context), expected, `Example ${i + 1}`);
    expect(stateOf(factsOf('r2', 1, 1, {proxy: {feature: 'price_with_tax', skill: 1}})), 'suspicious proxy',
      'Example 21');
    expect(qualityText(judged(cases[1][0])), 'Performs well on new data; it fits its training data more closely.');
    expect(metricMargin(judged(cases[9][0])), 0.284, 'Example 10: the margin on the R2 scale');
    expect(metricMargin(judged(cases[11][0])), 0.179, 'Example 12');
    const searched = judged(cases[12][0], {searchTrials: 20});
    expect(`${searched.split} ${searched.isTestTooSmall} ${searched.testRows} ${allowanceMargin(searched)}`,
      'validation true 100 0.042', 'Example 13');
    expect(allowanceMargin(judged(cases[13][0], {searchTrials: 20})), 0.041, 'Example 14');
  });

  test('qualityOf: the test split after a search, the fallback to Validation, the search allowance', async () => {
    const perClass = (a: number, b: number) => ({c0: a, c1: b});
    const searched = (a: number, b: number): QualityFacts => ({train: {balancedAccuracy: 0.95},
      validation: {balancedAccuracy: 0.9}, test: {balancedAccuracy: 0.85},
      rows: {train: 1000, validation: 1000, test: a + b},
      classRows: {train: perClass(500, 500), validation: perClass(500, 500), test: perClass(a, b)}});
    const tested = judged(searched(85, 85), {searchTrials: 20});
    expect(`${tested.split} ${tested.evaluated} ${tested.halfWidth} ${tested.rows} ${tested.allowance}`,
      'test 0.85 0.15 170 undefined');
    const small = judged(searched(90, 10), {searchTrials: 20});
    expect(`${small.split} ${small.isTestTooSmall} ${small.testRows} ${small.halfWidth} ${small.allowance} ` +
      `${small.skill}`, 'validation true 100 0.062 0.032 0.768');
    const plain = factsOf('balancedAccuracy', 0.95, 0.9);
    expect(judged(plain, {searchTrials: 2}).allowance, 0.032, 'Two trials');
    expect(judged(plain, {searchTrials: 1}).allowance === undefined, true, 'One trial');
    const perfect = judged(factsOf('balancedAccuracy', 1, 1), {searchTrials: 20});
    expect(`${perfect.state} ${perfect.rule} ${perfect.skill}`, 'suspicious tooGood 0.968');
    const unknownTest = judged({...factsOf('r2', 0.95, 0.9), test: {r2: 0.8}}, {searchTrials: 20});
    expect(`${unknownTest.split} ${unknownTest.isTestTooSmall} ${unknownTest.testRows}`,
      'validation undefined undefined', 'Test values with unknown test rows are not too few');
    const fewSearched = judged(factsOf('r2', 0.8, 0.8, {rows: 30}), {searchTrials: 20});
    expect(`${fewSearched.rule} ${fewSearched.allowance}`, 'fewRows undefined', 'An allowance on an uncertain state');
    expect(fewSearched.skill, judged(factsOf('r2', 0.8, 0.8, {rows: 30})).skill,
      'The skill of an uncertain state less an allowance');
    expect(qualityRows(fewSearched).some((r) => r.caption === 'Search allowance'), false,
      'A Search allowance row on an uncertain state');

    const regression = {...factsOf('r2', 0.95, 0.9), test: {r2: 0.5}};
    const quality = judged({...regression, dummy: {train: {r2: 0}, validation: {r2: 0}, test: {r2: -0.01}},
      rows: {train: 1000, validation: 1000, test: 200}});
    expect(`${quality.split} ${quality.evaluated} ${quality.rows} ${quality.state}`, 'test 0.5 200 overtrained');
    expect(judged(factsOf('balancedAccuracy', 0.9, undefined)).state, 'uncertain', 'No validation value');
    expect(stateOf(factsOf('r2', 1, 1, {dummy: 1, dummyTrain: 1})), 'uncertain constantTarget');
  });

  test('qualityOf: the naive Balanced accuracy is 1/K on every split', async () => {
    const stored = {...factsOf('balancedAccuracy', 0.9, 0.8),
      dummy: {train: {balancedAccuracy: 0.44}, validation: {balancedAccuracy: 0.44}}};
    const quality = judged(stored);
    expect(`${quality.dummy} ${quality.dummyTrain} ${quality.skill}`, '0.5 0.5 0.6');
  });

  test('qualityOf: the regression half-width uses the stored standard error', async () => {
    const facts = factsOf('r2', 0.8, 0.7, {rows: 200, dummy: -0.01});
    const measured = judged({...facts, r2Se: {validation: 0.2}});
    expect(`${measured.halfWidth} ${measured.state} ${measured.rule}`, '0.388 uncertain fewRows');
    expect(judged(facts).halfWidth, 0.107, 'The formula alone');
    expect(judged({...facts, r2Se: {validation: 0.01}}).halfWidth, 0.107, 'The formula as the floor');
  });

  test('qualityOf: a constant float32 or float64 target, measured as a training measures it', async () => {
    const fold = Int32Array.from({length: 10}, (_, i) => i % 5);
    const targets: [string, DG.Column][] = [['float32', numbers(Array(10).fill(0.1))],
      ['float64', DG.Column.fromFloat64Array('y', new Float64Array(10).fill(0.1))]];
    for (const [storage, target] of targets) {
      const train = metricsOf('regression', target, dummyOf('regression', target, 10).prediction);
      const validation = metricsOf('regression', target, dummyOutOfFold('regression', target, fold, true).prediction);
      expect(`${train.r2} ${validation.r2}`, '1 1', `The dummy's R2 on a ${storage} target`);
      expect(stateOf({train, validation, dummy: {train, validation}, rows: {train: 10, validation: 10}}),
        'uncertain constantTarget', storage);
    }
  });

  test('qualityOf: old records', async () => {
    const classes = [{label: 'a', rows: 100}, {label: 'b', rows: 50}];
    const old = qualityOf({train: {balancedAccuracy: 0.95, accuracy: 0.95}, validation: {balancedAccuracy: 0.93,
      accuracy: 0.94}, baseline: {balancedAccuracy: 0.5, accuracy: 0.667}, classes}, {rows: {validation: 30}});
    expect(`${old?.isEstimated} ${JSON.stringify(old?.classRows)} ${old?.dummyTrain} ${old?.dummy}`,
      `true ${JSON.stringify({a: 20, b: 10})} 0.5 0.5`);
    expect(`${old?.accuracy?.model} ${old?.accuracy?.dummy}`, '0.94 0.667', 'The baseline\'s accuracy');
    const equal = qualityOf({train: {balancedAccuracy: 0.95}, validation: {balancedAccuracy: 0.93}},
      {rows: {validation: 150}, classes: ['a', 'b', 'c', '']});
    expect(`${JSON.stringify(equal?.classRows)} ${equal?.dummyTrain} ${equal?.halfWidth}`,
      `${JSON.stringify({a: 50, b: 50, c: 50})} 0.333 0.12`);
    const tested = qualityOf({train: {r2: 0.8}, validation: {r2: 0.75}, test: {r2: 0.7}},
      {rows: {validation: 1000, test: 120}});
    expect(`${tested?.split} ${tested?.rows} ${tested?.testRows}`, 'test 120 120', 'The test rows of the context');
    const unknown = qualityOf({train: {r2: 0.8}, validation: {r2: 0.7}});
    expect(`${unknown?.dummyTrain} ${unknown?.halfWidth} ${unknown?.state} ${unknown?.rule}`,
      '0 undefined uncertain rowsUnknown', 'A 0.1.24 regressor without rows');
    expect(qualityOf({train: {accuracy: 0.9}, validation: {accuracy: 0.9}}) === undefined, true,
      'No Balanced accuracy or R2');
    expect(qualityOf({train: {balancedAccuracy: 0.9}, validation: {balancedAccuracy: 0.9}}) === undefined, true,
      'A classifier without classes');
  });

  test('qualityOf: the Accuracy of always answering a class is its share of the evaluated rows', async () => {
    const facts: QualityFacts = {...factsOf('balancedAccuracy', 0.9, 0.8, {classRows: [700, 300]}),
      majorityClass: 'c0'};
    facts.train.accuracy = 0.9;
    facts.validation.accuracy = 0.85;
    facts.dummy = {train: {balancedAccuracy: 0.5, accuracy: 0.7}, validation: {balancedAccuracy: 0.5, accuracy: 0.64}};
    expect(judged(facts).accuracy?.dummy, 0.7, 'The class share, not the measured dummy');
    const unnamed = judged({...facts, majorityClass: undefined, classRows: {train: {a: 1, b: 3}, validation: {a: 1,
      b: 3}}});
    expect(unnamed.accuracy?.dummy, 0.75, 'The largest class without a stored one');
    expect(percentText(0.009), 'under 1%');
    expect(percentText(0), 'under 1%');
    expect(percentText(0.927), '92%');
  });

  test('qualityText, qualityRows and qualityFindings', async () => {
    const texts: [QualityFacts, string][] = [
      [factsOf('r2', 0.8, 0.78), 'Performs well on new data, about as well as on its training data.'],
      [factsOf('r2', 1, 0.8), 'Performs well on new data; it fits its training data more closely.'],
      [factsOf('r2', 0.5, 0.45), 'Works on new data, with room to improve.'],
      [factsOf('r2', 1, 0.5), 'Works on new data, but noticeably worse than on its training data.'],
      [factsOf('r2', 1, 0.25), 'Performs much worse on new data than on its training data.'],
      [factsOf('balancedAccuracy', 0.6, 0.6), 'Makes many errors even on its training data: it misses the patterns.'],
      [factsOf('r2', 0.25, 0.24), 'Explains little of the variation even on its training data.'],
      [factsOf('balancedAccuracy', 0.75, 0.68), 'Makes many errors on new data.'],
      [factsOf('r2', 0.4, 0.25), 'Explains little of the variation on new data.'],
      [factsOf('r2', 0.5, 0.05), 'No better than always predicting the average.'],
      [{...factsOf('balancedAccuracy', 0.6, 0.52), majorityClass: 'x'}, 'No better than always answering \'x\'.'],
      [factsOf('balancedAccuracy', 0.6, 0.52), 'No better than a naive guess.'],
      [factsOf('r2', 0.7, 0.6, {proxy: {feature: 'x', skill: 1}}),
        'One feature alone almost gives the target away: check the data for leaks.'],
      [factsOf('r2', 1, 0.999), 'Almost no errors: check the data for leaks or duplicates.'],
      [factsOf('r2', 0.8, 0.8, {rows: 30}), 'Too few rows to judge its quality reliably.'],
      [factsOf('r2', 0.8, undefined), 'Not checked on rows it did not see.'],
      [factsOf('r2', 1, 1, {dummy: 1, dummyTrain: 1}), 'The target does not vary: there is nothing to judge.'],
      [{train: {r2: 0.8}, validation: {r2: 0.7}}, 'Not known how many rows it was checked on.'],
    ];
    for (const [facts, text] of texts)
      expect(qualityText(judged(facts)), text, JSON.stringify(facts));

    const rowsOf = (q: Quality) =>
      qualityRows(q).map((r) => `${r.caption} ${r.value}${r.isJudged ? ' *' : ''}`).join('; ');
    const overtrained = judged(factsOf('r2', 1, 0.5));
    expect(rowsOf(overtrained), 'Validation 0.500 *; Train 1.000; Naive guess 0.000; Gain kept on new data 50%');
    const searched = judged({...factsOf('r2', 0.95, 0.9), test: {r2: 0.88},
      rows: {train: 1000, validation: 1000, test: 200}});
    expect(rowsOf(searched), 'Validation 0.900; Test 0.880 *; Train 0.950; Naive guess 0.000', 'Test judged');
    expect(qualityRowTexts(searched).join('; '), 'Validation 0.900; Test (judged) 0.880; Train 0.950; Naive guess ' +
      '0.000');
    const findBest = judged(factsOf('balancedAccuracy', 1, 0.973, {rows: 150, classRows: [50, 50, 50]}),
      {searchTrials: 20});
    expect(rowsOf(findBest), 'Validation 0.973 *; Train 1.000; Naive guess 0.333; Search allowance − 0.041; Gain ' +
      'kept on new data 89%', 'Example 14');
    const notesOf = (q: Quality) => qualityRows(q).flatMap((r) => r.note === undefined ? [] : [r.note]).join(' ');
    expect(notesOf(findBest), 'Less 0.041 for the search. Keeps 89% of its gain over a naive guess on new rows.',
      'Example 14: the notes');
    const iris = judged(factsOf('balancedAccuracy', 1, 0.927, {rows: 150, classRows: [50, 50, 50]}));
    expect(rowsOf(iris), 'Validation 0.927 *; Train 1.000; Naive guess 0.333; Gain kept on new data 89%', 'Example 2');
    const decent = judged(factsOf('r2', 0.5, 0.425));
    expect(`${decent.state} ${rowsOf(decent)}`, 'decent Validation 0.425 *; Train 0.500; Naive guess 0.000; Gain ' +
      'kept on new data 85%', 'Kept on a Decent with gap 0.15');
    expect([0.297, 0.927, 0.7, 0.29, 1].map(percentDown).join(' '), '29 92 70 29 100', 'percentages round down');
    const irisHoldOut = judged(factsOf('balancedAccuracy', 1, 0.9, {rows: 30, classRows: [10, 10, 10]}));
    expect(irisHoldOut.halfWidth, 0.268);
    expect(qualityRowTexts(irisHoldOut).pop(), 'Uncertainty ± 0.179');
    expect(notesOf(irisHoldOut), 'May be off by up to 0.179.');
    const proxy = judged(factsOf('r2', 1, 1, {proxy: {feature: 'PL2', skill: 1}}));
    expect(qualityRowTexts(proxy).pop(), 'Gives it away PL2');
    expect(notesOf(proxy), '\'PL2\' alone gives it away.');

    expect(qualityFindings(judged(factsOf('r2', 0.8, 0.78))).length, 0, 'A green state has a finding');
    expect(qualityFindings(undefined).length, 0);
    const [weak] = qualityFindings(judged(factsOf('r2', 0.25, 0.24)));
    expect(`${weak.id} ${weak.kind} ${weak.color} ${weak.splits.join()}`, 'r2 weak bad train');
    expect(weak.detail, 'Validation 0.240, Train 0.250, Naive guess 0.000');
    const [warn] = qualityFindings(overtrained);
    expect(`${warn.color} ${warn.splits.join()} ${warn.text}`, `warn validation ${qualityText(overtrained)}`);
  });

  test('METRIC_IDS ends with the Crux and the probability ids; every id has a label', async () => {
    expectArray(METRIC_IDS.slice(-5), ['balancedAccuracy', 'mcc', 'averagePrecision', 'logLoss', 'brier']);
    expectArray(CLASS_METRIC_IDS, ['precision', 'sensitivity', 'f1', 'auc', 'averagePrecision']);
    for (const id of METRIC_IDS)
      expect(METRIC_LABELS[id].length > 0, true, `${id} has no label`);
  });

  test('metricsRecordOf keeps the classes and drops a malformed one', async () => {
    const record = metricsRecordOf({train: {accuracy: 1}, validation: {accuracy: 0.5},
      classes: [{label: 'a', rows: 2, train: {precision: 1}, validation: {precision: 0.5}}, {label: 3}]});
    expect(record?.classes?.length, 1);
    const [a] = record!.classes!;
    expect(a.label, 'a');
    expect(a.rows, 2);
    expect(a.train.precision, 1);
    expect(a.validation.precision, 0.5);
    expect(metricsRecordOf({train: {}, validation: {}})?.classes === undefined, true, 'classes without any');
  });

  test('metricsRecordOf keeps test, baseline, dummy, rows, classRows, majorityClass and proxy', async () => {
    const record = metricsRecordOf({train: {r2: 0.9}, validation: {r2: 0.7}, test: {r2: 0.5}, baseline: {r2: 0},
      dummy: {train: {r2: 0}, validation: {r2: -0.01}, test: {r2: -0.02}},
      rows: {train: 100, validation: 100, test: 20},
      classRows: {train: {a: 60, b: 40}, validation: {a: 60, b: 40}}, majorityClass: 'a',
      proxy: {feature: 'x', skill: 0.995}, r2Se: {validation: 0.05, test: 0.07}});
    expect(record?.test?.r2, 0.5);
    expect(record?.baseline?.r2, 0);
    expect(`${record?.dummy?.validation.r2} ${record?.dummy?.test?.r2}`, '-0.01 -0.02');
    expect(`${record?.rows?.train} ${record?.rows?.validation} ${record?.rows?.test}`, '100 100 20');
    expect(JSON.stringify(record?.classRows), JSON.stringify({train: {a: 60, b: 40}, validation: {a: 60, b: 40}}));
    expect(`${record?.majorityClass} ${record?.proxy?.feature} ${record?.proxy?.skill}`, 'a x 0.995');
    expect(`${record?.r2Se?.validation} ${record?.r2Se?.test}`, '0.05 0.07');
    expect(metricsRecordOf({train: {}, validation: {}, r2Se: {test: 0.1}})?.r2Se === undefined, true,
      'r2Se without validation');
    const empty = metricsRecordOf({train: {}, validation: {}});
    expect(empty?.test === undefined, true, 'test without one');
    expect(empty?.baseline === undefined, true, 'baseline without one');
    expect(empty?.dummy === undefined && empty?.rows === undefined && empty?.proxy === undefined, true,
      'facts without any');
    expect(metricsRecordOf({train: {}, validation: {}, dummy: {train: {r2: 0}}})?.dummy === undefined, true,
      'A dummy without validation');
  });

  test('SEARCH_METRICS and the directions', async () => {
    const ids: readonly string[] = METRIC_IDS;
    const all = [...SEARCH_METRICS.regression, ...SEARCH_METRICS.classification];
    expectArray(all.filter((id) => !ids.includes(id)), []);
    expect(directionOf('rmse'), -1);
    expect(directionOf('mae'), -1);
    expect(directionOf('r2'), 1);
    expect(directionOf('logLoss'), -1);
    expect(directionOf('brier'), -1);
    expectArray(SEARCH_METRICS.classification.slice(-2), ['logLoss', 'brier']);
    expect(defaultMetric('classification'), 'balancedAccuracy');
    expect(defaultMetric('regression'), 'r2');
    expect(defaultMetricOf(SEARCH_METRICS.classification), defaultMetric('classification'));
    expect(defaultMetricOf(SEARCH_METRICS.regression), defaultMetric('regression'));
    expect(defaultMetricOf(METRIC_IDS, 'f1'), 'f1');
  });

  test('curvesOf turns the PR curve\'s null threshold into Infinity and gives none without curves', async () => {
    const report: ClassificationReport = {n: 4, labels: ['a', 'b'], accuracy: 0.75, balancedAccuracy: 0.75, mcc: 0.5,
      f1: 0.5, classes: [], confusion: [[1, 1], [0, 2]],
      roc: {fpr: [0, 0, 1], tpr: [0, 1, 1], threshold: [Infinity, 0.9, 0.1]},
      pr: {precision: [0.5, 1, 1], recall: [1, 0.5, 0], threshold: [0.1, 0.9, null]}};
    const curves = curvesOf(report)!;
    expect(curves.roc.threshold[0], Infinity);
    expectArray(Array.from(curves.roc.tpr), [0, 1, 1]);
    expect(curves.pr.threshold[2], Infinity);
    expectFloat(curves.pr.threshold[1], 0.9, 1e-6);
    expect(curvesOf({...report, roc: undefined, pr: undefined}) === undefined, true, 'curves without any');
    expect(curvesOf(undefined) === undefined, true, 'curves without a report');
  });

  test('classificationReport gives no report when EDA\'s function fails', async () => {
    const actual = labels(['a', 'b', 'a', 'b']);
    const predicted = labels(['a', 'b', 'b', 'b']);
    expect((await classificationReport(actual, predicted, 'a'))?.accuracy, 0.75);
    const broken = {classes: ['a', 'b'], columns: [numbers([0.9, 0.1, 0.4, 0.2])]};
    expect(await classificationReport(actual, predicted, 'a', broken) === undefined, true,
      'A failed call gave a report');
  });

  test('aucOfProbabilities: the positive class for two classes, the macro one-vs-rest average for more', async () => {
    const two = labels(['a', 'a', 'b', 'b']);
    // a's positives score 0.9 and 0.3, its negatives 0.8 and 0.1: 3 of 4 pairs ordered.
    const probaA = numbers([0.9, 0.3, 0.8, 0.1]);
    const flat = numbers([0.5, 0.5, 0.5, 0.5]);
    const binary: ClassProbabilities = {classes: ['a', 'b'], columns: [probaA, flat]};
    expectFloat(aucOfProbabilities(two, binary, 'a')!, 0.75, 1e-9);
    expectFloat(aucOfProbabilities(two, binary, 'b')!, 0.5, 1e-9);
    expectFloat(aucOfProbabilities(two, binary)!, (0.75 + 0.5) / 2, 1e-9);
    expect(probabilityOf(binary, 'z') === undefined, true, 'an unknown class has a column');
    expect(aucOfProbabilities(two, binary, 'z') === undefined, true, 'an unknown positive class has an AUC');

    const three = labels(['a', 'a', 'b', 'c']);
    const columns = [numbers([0.7, 0.2, 0.4, 0.1]), numbers([0.2, 0.5, 0.5, 0.3]), numbers([0.1, 0.3, 0.1, 0.6])];
    const macro = aucOfProbabilities(three, {classes: ['a', 'b', 'c'], columns})!;
    const each = ['a', 'b', 'c'].map((cls, k) => aucOf(three, columns[k], cls)!);
    expectFloat(macro, (each[0] + each[1] + each[2]) / 3, 1e-9);

    const absent: ClassProbabilities = {classes: ['a', 'b', 'c'], columns: [probaA, flat, numbers([0, 0, 0, 0])]};
    expectFloat(aucOfProbabilities(two, absent)!, (0.75 + 0.5) / 2, 1e-9);
  });

  test('probabilityMetrics: log loss and Brier score match hand-computed values', async () => {
    const doubles = (values: number[]) => DG.Column.fromFloat64Array('p', Float64Array.from(values));
    const two: ClassProbabilities = {classes: ['a', 'b'],
      columns: [doubles([0.8, 0.3, 0.6]), doubles([0.2, 0.7, 0.4])]};
    const binary = probabilityMetrics(labels(['a', 'b', 'a']), two, 'a');
    expectFloat(binary.logLoss ?? NaN, -(Math.log(0.8) + Math.log(0.7) + Math.log(0.6)) / 3, 1e-12, 'logLoss');
    expectFloat(binary.brier ?? NaN, (0.2 ** 2 + 0.3 ** 2 + 0.4 ** 2) / 3, 1e-12, 'brier');

    const classes = ['a', 'b', 'c'];
    const oneHot: ClassProbabilities = {classes,
      columns: [doubles([1, 0, 0]), doubles([0, 1, 0]), doubles([0, 0, 1])]};
    const perfect = probabilityMetrics(labels(['a', 'b', 'c']), oneHot);
    expectFloat(perfect.logLoss ?? NaN, 0, 1e-12, 'one-hot logLoss');
    expectFloat(perfect.brier ?? NaN, 0, 1e-12, 'one-hot brier');
    const spread: ClassProbabilities = {classes,
      columns: [doubles([0.5, 0.2]), doubles([0.3, 0.6]), doubles([0.2, 0.2])]};
    const summed = probabilityMetrics(labels(['a', 'b']), spread);
    expectFloat(summed.logLoss ?? NaN, -(Math.log(0.5) + Math.log(0.6)) / 2, 1e-12, 'three-class logLoss');
    expectFloat(summed.brier ?? NaN, (0.5 ** 2 + 0.3 ** 2 + 0.2 ** 2 + 0.2 ** 2 + 0.4 ** 2 + 0.2 ** 2) / 2, 1e-12,
      'three-class brier');

    const wrong = probabilityMetrics(labels(['a']), {classes: ['a', 'b'], columns: [doubles([0]), doubles([1])]}, 'a');
    expectFloat(wrong.logLoss ?? NaN, -Math.log(1e-15), 1e-9, 'clipped logLoss');
    expect(Number.isFinite(wrong.logLoss), true, `logLoss ${wrong.logLoss}`);
    const unseen = probabilityMetrics(labels(['c', 'a']), {classes: ['a', 'b'],
      columns: [doubles([0.3, 0.8]), doubles([0.7, 0.2])]});
    expectFloat(unseen.logLoss ?? NaN, (-Math.log(1e-15) - Math.log(0.8)) / 2, 1e-9, 'logLoss of an unseen class');
    expectFloat(unseen.brier ?? NaN, (0.3 ** 2 + 0.7 ** 2 + 0.2 ** 2 + 0.2 ** 2) / 2, 1e-12, 'unseen class brier');

    const gapped = probabilityMetrics(labels(['a', 'b', 'a']), {classes: ['a', 'b'],
      columns: [numbers([0.8, null, 0.6]), numbers([0.2, null, 0.4])]}, 'a');
    expectFloat(gapped.logLoss ?? NaN, -(Math.log(0.8) + Math.log(0.6)) / 2, 1e-6, 'logLoss without the gap');
    expectFloat(gapped.brier ?? NaN, (0.2 ** 2 + 0.4 ** 2) / 2, 1e-6, 'brier without the gap');
  });

  test('probability metrics of several classes with an empty actual and a class without a column', async () => {
    const actual = labels(['a', 'b', '', 'c', 'd', 'a', 'b', 'c']);
    const classes = ['a', 'b', 'c'];
    const columns = [numbers([0.6, 0.1, 0.3, 0.2, 0.5, 0.4, 0.3, 0.1]),
      numbers([0.3, 0.7, 0.3, 0.2, 0.2, 0.4, 0.5, null]), numbers([0.1, 0.2, 0.4, 0.6, 0.3, 0.2, 0.2, 0.9])];
    const rows = [0, 1, 3, 4, 5, 6];
    let [logLoss, brier] = [0, 0];
    for (const i of rows) {
      const k = classes.indexOf(actual.get(i));
      logLoss -= Math.log(Math.min(Math.max(k < 0 ? 0 : columns[k].getNumber(i), 1e-15), 1 - 1e-15));
      brier += columns.reduce((sum, c, j) => sum + (c.getNumber(i) - (j === k ? 1 : 0)) ** 2, 0);
    }
    const values = probabilityMetrics(actual, {classes, columns});
    expectFloat(values.logLoss ?? NaN, logLoss / rows.length, 1e-12, 'logLoss');
    expectFloat(values.brier ?? NaN, brier / rows.length, 1e-12, 'brier');

    const aucs = classes.map((cls, k) => {
      const paired = Array.from({length: actual.length}, (_, i) => i)
        .filter((i) => !actual.isNone(i) && !columns[k].isNone(i));
      let [ordered, pairs] = [0, 0];
      for (const p of paired.filter((i) => actual.get(i) === cls)) {
        for (const n of paired.filter((i) => actual.get(i) !== cls)) {
          const [sp, sn] = [columns[k].getNumber(p), columns[k].getNumber(n)];
          ordered += sp > sn ? 1 : sp === sn ? 0.5 : 0;
          pairs++;
        }
      }
      return ordered / pairs;
    });
    expectFloat(aucOfProbabilities(actual, {classes, columns}) ?? NaN, (aucs[0] + aucs[1] + aucs[2]) / 3, 1e-9,
      'macro AUC');
    expectFloat(aucOf(actual, columns[1], 'b') ?? NaN, aucs[1], 1e-9, 'AUC of b');
  });

  test('bestThreshold: the midpoint below the best candidate, ties to the one nearest 0.5', async () => {
    const separated = numbers([0.9, 0.6, 0.4, 0.1]);
    const overlapping = numbers([0.9, 0.8, 0.3, 0.1]);
    for (const metric of BEST_THRESHOLD_METRICS) {
      expect(bestThreshold(labels(['a', 'a', 'b', 'b']), separated, 'a', metric), 0.5, `${metric} separated`);
      expect(bestThreshold(labels(['a', 'b', 'a', 'b']), overlapping, 'a', metric), 0.2, `${metric} overlapping`);
    }
    expect(bestThreshold(labels(['a', 'a', 'a', 'a']), separated, 'a', 'f1') === undefined, true,
      'A threshold of one class');
    // 0.7 is stored as 0.699999988: the rounded value is checked in single precision, as the step cuts.
    expect(bestThreshold(labels(['a', 'b']), numbers([0.7, 0.6995]), 'a', 'f1'), 0.7, 'A single-precision candidate');
    expectArray([...BEST_THRESHOLD_METRICS], ['f1', 'balancedAccuracy', 'mcc', 'accuracy']);
  });

  test('statisticsOf lists the eleven statistics, q2 being the median', async () => {
    const rows = statisticsOf(numbers([1, 2, 3, 4, 10]), numbers([1, 1, 2, 2, 3]));
    expectArray(rows.map((r) => r.id), [...STATISTIC_IDS]);
    const valueOf = (id: string, side: 'actual' | 'predicted') => rows.find((r) => r.id === id)?.[side] ?? NaN;
    for (const side of ['actual', 'predicted'] as const)
      expect(valueOf('q2', side), valueOf('med', side));
    expect(valueOf('min', 'actual'), 1);
    expect(valueOf('max', 'actual'), 10);
    expectFloat(valueOf('avg', 'predicted'), 1.8, 1e-6);
  });

  test('residualsOf: the prediction minus the target, empty where either is', async () => {
    const residuals = residualsOf(numbers([1, 2, null, 4]), numbers([1.5, 1, 3, null]));
    expect(residuals.name, 'residuals');
    expect(residuals.type, DG.COLUMN_TYPE.FLOAT);
    expectFloat(residuals.get(0), 0.5, 1e-6);
    expectFloat(residuals.get(1), -1, 1e-6);
    expect(residuals.isNone(2) && residuals.isNone(3), true, 'A residual without both values');
  });
});
