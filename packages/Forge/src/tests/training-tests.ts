import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {category, expect, expectArray, expectExceptionAsync, expectFloat, test}
  from '@datagrok-libraries/test/src/test';
import {defaultHyperparameters, Engine, hyperparametersOf} from '../engines/engine';
import {applicableEngines} from '../engines/applicable-engines';
import {runGetModel} from '../catalog/get-model';
import {apply, EnginePrediction, LoopProgress, NoAnswerError, yieldToEventLoop} from '../engines/engine-calls';
import {EngineRegistry} from '../engines/engine-registry';
import {ForgeError} from '../forge-error';
import {defaultFeatures} from '../training/default-features';
import {DEFAULT_VALIDATION, heldOutCount, holdOutFold, kFold, minimumRows} from '../training/k-fold';
import {aucOf, aucOfProbabilities, classesOf, fixed, metricsOf, MetricValues, probabilityMetrics, probabilityOf,
  roundTo3} from '../metrics/metrics';
import {Quality, qualityOf} from '../metrics/quality';
import {classificationReport} from '../metrics/report';
import {MissingValuesSettings, prepareMissingValues} from '../preparation/missing-values';
import {prepareFeatures, replayPostprocessing, replayPreprocessing} from '../preparation/pipeline';
import {isRecord, PreparationOptions, preparationOptionsOf, stringsOf} from '../preparation/preparation-options';
import {forgeDb, ModelTask} from '../generated/db';
import {deleteModel} from '../storage/model-store';
import {datasetFingerprint} from '../storage/dataset-fingerprint';
import {dataInsights, evaluatedLine, evaluationInsights, Insight, InsightContext, PredictedRows, qualityInsights,
  resultInsights} from '../training/insights';
import {isMemoryError, KeptLimits, keptLimits, KeptModels, KeptOwner, trainingBytes} from '../training/kept-models';
import {holdOutSplit, quickEngines, searchableEngines, SearchRecord, searchRecordOf} from '../training/search';
import {insightContextOf, storedQualityOf} from '../training/stored-quality';
import {autoEngines, runListMethods, runTrainModel, TrainModelInput} from '../training/train-api';
import {targetTasksOf} from '../training/target-task';
import {measureOf} from '../training/measure-column';
import {isClassColumn} from '../preparation/class-column';
import {bestThresholdOf, checkSelection, failedCheck, foldMasks, foldPrediction, needsRowsWithoutGaps,
  outOfFoldProbabilities, prepareTraining, problemMessages, recutResult, TrainingProblems, TrainingRequest,
  TrainingResult, TrainingSelection, trainingEngines, trainModel, trainPredictionOf, validationSplit, withLateEngines,
  metricsRecordOf} from '../training/train-model';
import {QueuedTraining, QueueIndicator, TrainingQueue} from '../training/training-queue';
import {cancelAtGate, cancelOnceShown, CLASSIFIERS, columnNamed, columnsOf, deleteModelsNamed, deleteRunsOf, demoDemog,
  EDA_METHODS, EngineGate, engineByName, expectMetrics, expectNoFrames, expectReleased, failingEngine, failsWith,
  framesSharing, GAP_ROWS, IMPUTE, inDiscoveryOrder, instantEngine, intColumn, IRIS, MEASUREMENTS, moleculeEngine,
  moleculeFrame, names, NO_OPTIONS, NO_PREPARATION_STEPS, ONE_HOT_STEPS, openDemoTable, openIris, PREDICT_PROBABILITY,
  REGRESSORS, requestOf, runsOf, selectionOf, SKIP_UNIQUE_STEPS, slowEngine, smilesColumn, stuckEngine, twoClassTable,
  twoSpeciesIris, valuesOf, withEngine, withGaps, xgboost}
  from './test-data';

const TIMEOUT = 60000;
const ENGINE_TIMEOUT = 120000;
const SKIP: MissingValuesSettings = {mode: 'skip'};
/** The targets each EDA method without `mlnativenans` learns on iris: Species (classification), Petal.Length
 * (regression). */
const SKIP_IMPUTE_TARGETS: [string, string[]][] = [['SVM', ['Species', 'Petal.Length']], ['Softmax', ['Species']],
  ['Linear Regression', ['Petal.Length']], ['PLS Regression', ['Petal.Length']],
  ['k-Nearest Neighbors', ['Species', 'Petal.Length']], ['Naive Bayes', ['Species']], ['LDA', ['Species']],
  ['Neural Network', ['Species', 'Petal.Length']], ['RealMLP', ['Species']]];
/** The EDA methods with `mlnativenans` and the iris targets they are checked on. */
const KEEP_TARGETS: [string, string[]][] = [['XGBoost', ['Species', 'Petal.Length']], ['Random Forest', ['Species']],
  ['Extra Trees', ['Species']], ['Hist Gradient Boosting', ['Species']], ['CatBoost', ['Species']],
  ['Decision Tree', ['Species']], ['TabM', ['Species']]];
const NOT_SOFTMAX = 'Softmax cannot learn from this selection. ' +
  'It needs numerical features and a numerical, text or boolean target.';
const NO_METHOD = 'No method can learn from this selection. Check the features and the target.';
const STUCK = 'forge-test-stuck';
const needsRows = (name: string) => needsRowsWithoutGaps(engineByName(EngineRegistry.discover(), name));

/** A quality of [state] and [rule]: a classifier's validation 0.850, train 0.900 and naive guess 0.500 unless
 * [fields] say otherwise. */
function qualityWith(fields: Partial<Quality> & Pick<Quality, 'state' | 'rule'>): Quality {
  const base: Quality = {metric: 'balancedAccuracy', split: 'validation', evaluated: 0.85, train: 0.9, dummy: 0.5,
    dummyTrain: 0.5, isEstimated: false, ...fields};
  if (base.gap === undefined || base.evaluated === undefined)
    return base;
  const skillOf = (m: number, d: number) => roundTo3((m - d) / (1 - d));
  return {trainSkill: skillOf(base.train, base.dummyTrain),
    skill: roundTo3(skillOf(base.evaluated, base.dummy) - (base.allowance ?? 0)), ...base};
}

const itemsOf = (quality: Quality, target = 'RACE', context: InsightContext = {}) =>
  qualityInsights(quality, target, context).map((i) => `${i.text}|${i.detail ?? ''}`);

/** A selection of [engine] with its default hyperparameters. */
function engineSelection(engine: Engine, features: DG.Column[], target: DG.Column,
  missingValues: MissingValuesSettings = SKIP): TrainingSelection {
  return {...selectionOf(features, target, missingValues), engine, hyperparameters: defaultHyperparameters(engine)};
}

/** [engine] whose train and apply calls are listed in [calls] and record, in [gaps], every table or column passed
 * with a missing value. */
function gapChecked(engine: Engine, calls: string[], gaps: string[]): Engine {
  const functions = {...engine.functions};
  for (const role of ['train', 'apply'] as const) {
    const func = engine.functions[role];
    if (func === undefined)
      continue;
    const spy: DG.Func = Object.create(func);
    spy.apply = async (parameters: {[name: string]: unknown} = {}) => {
      calls.push(role);
      for (const value of Object.values(parameters)) {
        const columns = value instanceof DG.DataFrame ? value.columns.toList() : value instanceof DG.Column ?
          [value] : [];
        for (const col of columns.filter((c) => c.stats.missingValueCount > 0))
          gaps.push(`${role}: ${col.name}`);
      }
      return func.apply(parameters);
    };
    functions[role] = spy;
  }
  return {...engine, functions};
}

/** A stub training of [fits] steps that checks the progress before each one, as `trainModel` does. */
function stubTraining(fits: number, done: number[]): (progress: LoopProgress) => Promise<number> {
  return async (progress) => {
    for (let i = 0; i < fits; i++) {
      await yieldToEventLoop();
      if (progress.canceled)
        throw new ForgeError('Training was cancelled.');
      done.push(i);
    }
    return fits;
  };
}

/** The problems [checkSelection] finds in [selection], with only the selection's method to ask. */
async function problemsOf(selection: TrainingSelection): Promise<TrainingProblems> {
  return (await checkSelection(selection, [selection.engine])).problems;
}

/** A task-bar indicator stand-in whose cancel is clicked [ms] after it is created. */
function cancelledAfter(ms: number): () => QueueIndicator {
  return () => {
    const indicator = {canceled: false, update: () => {}, close: () => {}};
    setTimeout(() => indicator.canceled = true, ms);
    return indicator;
  };
}

/** [value] as JSON with every object's keys sorted: a stored json value comes back with its keys reordered. */
function sortedJson(value: unknown): string {
  return JSON.stringify(value, (_, v) => isRecord(v) ?
    Object.fromEntries(Object.keys(v).sort().map((k) => [k, v[k]])) : v);
}

const errorOf = (queued: QueuedTraining<unknown>) =>
  queued.outcome === 'failed' || queued.outcome === 'cancelled' ? queued.error : undefined;

async function irisRequest(features: string[], target: string): Promise<TrainingRequest> {
  const iris = await grok.data.files.openTable(IRIS);
  return requestOf(iris.clone(null, features), iris.getCol(target));
}

/** `forge-test-api-<time>` from the demo file [path] (no creation script). */
const apiTable = (path: string = IRIS) => openDemoTable(path, 'api');

const measureCase = (name: string) => `${name}: ${measureOf(DG.Column.fromList(DG.COLUMN_TYPE.INT, name, [0, 1, 2]))}`;

function expectMeasures(cases: [string, string | undefined][]): void {
  expectArray(cases.map(([n]) => measureCase(n)), cases.map(([n, e]) => `${n}: ${e}`));
}

/** 12 rows: `smiles` (Molecule) and `x` as the features, a numerical `y`. */
function moleculeData(): {features: DG.Column[]; y: DG.Column} {
  const {smiles, x, y} = moleculeFrame(12);
  return {features: [smiles, x], y};
}

const MOLECULE_PROBLEM = 'XGBoost cannot learn from Molecule features. Uncheck: smiles.';

interface KeptKey { name: string }

const keptOwner = (protectedKeys: Set<KeptKey> = new Set()): KeptOwner<KeptKey> =>
  ({isProtected: (key) => protectedKeys.has(key)});

/** A store of 100 bytes and 3 values that keeps a value of 60 bytes at most. */
const keptStore = (limits: Partial<KeptLimits> = {}) => new KeptModels<KeptKey, object>({budgetBytes: 100,
  maxEntryBytes: 60, maxCount: 3, ...limits});

const keptKeys = (...names: string[]): KeptKey[] => names.map((name) => ({name}));

// eslint-disable-next-line max-lines-per-function
category('Training', () => {
  test('kFold is deterministic and balanced', async () => {
    const folds = kFold(103, 5, 42);
    expectArray(kFold(103, 5, 42), folds);
    const sizes = [0, 0, 0, 0, 0];
    for (const f of folds)
      sizes[f]++;
    expectArray(sizes, [21, 21, 21, 20, 20]);
    expect(kFold(103, 5, 43).some((f, i) => f !== folds[i]), true, 'Another seed gives the same folds');
  });

  test('kFold stratifies by the target', async () => {
    const classes = DG.Column.fromStrings('class',
      Array.from({length: 103}, (_, i) => i < 50 ? 'a' : i < 83 ? 'b' : 'c'));
    const folds = kFold(103, 5, 42, classes);
    expectArray(kFold(103, 5, 42, classes), folds);
    const spreads = ['a', 'b', 'c'].map((cls) => {
      const counts = [0, 0, 0, 0, 0];
      for (let r = 0; r < 103; r++) {
        if (classes.get(r) === cls)
          counts[folds[r]]++;
      }
      return Math.max(...counts) - Math.min(...counts);
    });
    expectArray(spreads, [0, 1, 0]);
    const sizes = [0, 0, 0, 0, 0];
    for (const f of folds)
      sizes[f]++;
    expect(Math.max(...sizes) - Math.min(...sizes) <= 1, true, `Fold sizes ${sizes}`);
  });

  test('kFold without shuffle: contiguous folds, classes dealt in row order, the seed unused', async () => {
    const plain = Array.from(kFold(10, 5, 42, undefined, false));
    expectArray(plain, [0, 0, 1, 1, 2, 2, 3, 3, 4, 4]);
    expectArray(Array.from(kFold(10, 5, 7, undefined, false)), plain);
    const classes = DG.Column.fromStrings('class', ['a', 'b', 'a', 'b', 'a', 'a']);
    expectArray(Array.from(kFold(6, 2, 42, classes, false)), [0, 0, 1, 1, 0, 1]);
  });

  test('holdOutFold holds out each class\'s share; without shuffle the last rows', async () => {
    const classes = DG.Column.fromStrings('class', Array.from({length: 100}, (_, i) => i < 60 ? 'a' : 'b'));
    const fold = holdOutFold(100, 0.2, 42, classes);
    expectArray(Array.from(holdOutFold(100, 0.2, 42, classes)), Array.from(fold));
    const held = (cls: string) => Array.from(fold).filter((f, r) => f === 0 && classes.get(r) === cls).length;
    expectArray([held('a'), held('b')], [12, 8]);
    expect(Array.from(fold).filter((f) => f === -1).length, 80);
    const last = Array.from(holdOutFold(10, 0.3, 42, undefined, false));
    expectArray(last, [-1, -1, -1, -1, -1, -1, -1, 0, 0, 0]);
    const perClass = Array.from(holdOutFold(100, 0.2, 1, classes, false));
    expectArray(perClass.flatMap((f, r) => f === 0 ? [r] : []),
      [...Array.from({length: 12}, (_, i) => 48 + i), ...Array.from({length: 8}, (_, i) => 92 + i)]);
    expectArray([minimumRows({...DEFAULT_VALIDATION, scheme: 'holdout', testFraction: 0.2}),
      minimumRows(DEFAULT_VALIDATION), heldOutCount(150, 0.2)], [10, 10, 30]);
  });

  test('trainModel with a hold out measures Validation on the held out rows, then fits all rows', async () => {
    const request = {...await irisRequest(MEASUREMENTS, 'Species'),
      validation: {...DEFAULT_VALIDATION, scheme: 'holdout' as const}};
    const result = await trainModel(request);
    expect(sortedJson(result.splitting), sortedJson({scheme: 'holdout', trainFraction: 0.8, isStratified: true,
      isShuffled: true}));
    expect(result.rowCount, 150);
    const fold = validationSplit(request);
    expect(Array.from(fold).filter((f) => f === 0).length, 30);
    const {columns, target} = request.prepared;
    const held = DG.BitSet.create(150, (r) => fold[r] === 0);
    const fit = await foldPrediction(request.engine, columns, target, request.hyperparameters, foldMasks(fold, 0));
    expectFloat(result.metrics.validation.accuracy ?? NaN,
      metricsOf('classification', target.clone(held), fit.prediction).accuracy ?? NaN, 1e-9);
    expect(result.prediction.length, 150);
    expect(typeof result.metrics.validation.auc, 'number');
    expect(result.metrics.rows?.validation, 30);
    const classRows = Object.values(result.metrics.classRows?.validation ?? {});
    expect(classRows.reduce((sum, n) => sum + n, 0), 30, JSON.stringify(result.metrics.classRows));
  }, {timeout: TIMEOUT});

  test('trainModel with a hold out before a search measures the dummy on the test rows', async () => {
    const table = twoClassTable(600);
    const request = await requestOf(columnsOf(table, ['a', 'b']), table.getCol('label'));
    const {search, holdOut} = holdOutSplit(request, 1);
    if (holdOut === undefined)
      throw new Error('No hold out on 600 rows');
    const {metrics} = await trainModel({...search, holdOut});
    expectFloat(metrics.dummy?.test?.balancedAccuracy ?? NaN, 0.5, 1e-9, 'The test dummy');
    expect(metrics.rows?.test, holdOut.rows);
    expect(qualityOf(metrics)?.split, 'test');
  }, {timeout: TIMEOUT});

  test('the validation choice: K-fold unstratified, unshuffled, and Predict probability on a hold out', async () => {
    const request = await irisRequest(MEASUREMENTS, 'Species');
    const plain = await trainModel({...request, validation: {...DEFAULT_VALIDATION, stratified: false}});
    expect(sortedJson(plain.splitting), sortedJson({scheme: 'kfold', folds: 5, isStratified: false,
      isShuffled: true}));
    expectArray(Array.from(validationSplit({...request, validation: {...DEFAULT_VALIDATION, stratified: false}})),
      Array.from(kFold(150, 5, request.seed)));
    const ordered = await trainModel({...request, validation: {...DEFAULT_VALIDATION, shuffle: false}});
    expect(ordered.splitting.isShuffled, false);
    const otherSeed = await trainModel({...request, seed: 7, validation: {...DEFAULT_VALIDATION, shuffle: false}});
    expectMetrics(otherSeed.metrics.validation, ordered.metrics.validation, 1e-9);

    const iris = await twoSpeciesIris();
    const probability = await trainModel({...await requestOf(columnsOf(iris, MEASUREMENTS), iris.getCol('Species'),
      PREDICT_PROBABILITY), validation: {...DEFAULT_VALIDATION, scheme: 'holdout'}});
    expect(probability.splitting.isStratified, true);
    expect(probability.outOfFold.probabilities?.columns[0].stats.missingValueCount, 80);
    const recut = recutResult(probability, {predictProbability: true, threshold: 0.3});
    expect(typeof recut.metrics.validation.accuracy, 'number');
    expect(typeof recut.metrics.validation.auc, 'number');
  }, {timeout: TIMEOUT});

  test('defaultFeatures skips the target, all-unique integer, date and very large integer columns', async () => {
    const table = DG.DataFrame.fromColumns([
      DG.Column.fromList(DG.COLUMN_TYPE.INT, 'row', [1, 2, 3, 4, 5, 6]),
      DG.Column.fromList(DG.COLUMN_TYPE.INT, 'id', [101, 205, 303, 404, 550, 606]),
      DG.Column.fromList(DG.COLUMN_TYPE.INT, 'count', [1, 1, 2, 3, 3, 4]),
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x', [0.5, 1.5, 2.5, 3.5, 4.5, 5.5]),
      DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'label', ['a', 'b', 'a', 'b', 'a', 'b']),
      DG.Column.dateTime('date', 6),
      DG.Column.fromBigInt64Array('big', new BigInt64Array([1n, 1n, 2n, 3n, 3n, 4n])),
    ]);
    expectArray(defaultFeatures(table, table.getCol('label')).map((c) => c.name), ['count', 'x']);
    expectArray(defaultFeatures(table, table.getCol('x')).map((c) => c.name), ['count']);
  });

  test('checkSelection reports the rules per input', async () => {
    const values = Array.from({length: 12}, (_, i) => i + 1);
    const n = DG.Column.fromList(DG.COLUMN_TYPE.INT, 'n', values);
    const cls = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'cls', values.map((v) => v % 2 === 0 ? 'a' : 'b'));
    const y = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', values.map((v) => v * 1.5 + (v % 3)));
    const yWithGap = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', values.map((v) => v === 5 ? null : v * 1.5));
    const constant = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'c', values.map(() => 'a'));
    const date = DG.Column.fromList(DG.COLUMN_TYPE.DATE_TIME, 'date', values.map((v) => new Date(2020, 0, v)));
    const big = DG.Column.fromBigInt64Array('big', new BigInt64Array(values.map((v) => BigInt(v))));
    const firstSix = DG.BitSet.create(12, (i) => i < 6);

    let problems = await problemsOf(selectionOf([cls], y));
    expect(problems.features.length, 1);
    expect(problems.features[0].includes('cls') && problems.features[0].includes('numerical'), true,
      problems.features[0]);
    expect(problems.target.length, 0);

    problems = await problemsOf(selectionOf([y], y));
    expect(problems.features.some((m) => m.includes('also a feature')), true, problems.features.join(' '));

    problems = await problemsOf(selectionOf([n.clone(firstSix)], y.clone(firstSix)));
    expect(problems.target.some((m) => m.includes('at least 10 rows')), true, problems.target.join(' '));

    problems = await problemsOf(selectionOf([n], yWithGap));
    expect(problems.target.length, 0, problems.target.join(' '));
    const request = await prepareTraining(selectionOf([n], yWithGap));
    expect(request.prepared.options.missingValues?.skippedRows, 1);
    expect(request.target.length, 11);

    problems = await problemsOf(selectionOf([n], constant));
    expect(problems.target.some((m) => m.includes('only one value')), true, problems.target.join(' '));

    problems = await problemsOf(selectionOf([n, date], y));
    expect(problems.features.includes('Features must be numerical. Uncheck: date.'), true,
      problems.features.join(' '));

    problems = await problemsOf(selectionOf([n, big], y));
    expect(problems.features.includes('\'big\' holds very large whole numbers, which no method can read. ' +
      'Convert the column to a decimal type or uncheck it.'), true, problems.features.join(' '));

    problems = await problemsOf(selectionOf([n], big));
    expect(problems.target.includes('\'big\' holds very large whole numbers, which no method can read. ' +
      'Convert the column to a decimal type or choose another target.'), true, problems.target.join(' '));

    const nWithGap = DG.Column.fromList(DG.COLUMN_TYPE.INT, 'n', values.map((v) => v === 3 ? null : v));
    problems = await problemsOf(selectionOf([nWithGap], y, IMPUTE));
    expectArray(problems.missingValues,
      ['Impute needs at least two features. Choose Skip rows or check more features.']);
    expect((await problemsOf(selectionOf([nWithGap], y))).missingValues.length, 0);

    const valid = selectionOf([n], y);
    const [validProblems, frames] = await framesSharing([n], () => problemsOf(valid));
    let messages = [...validProblems.target, ...validProblems.features, ...validProblems.missingValues,
      ...validProblems.method];
    expect(messages.length, 0, messages.join(' '));
    expectReleased(frames);

    problems = await problemsOf(selectionOf([cls], constant));
    messages = [...problems.target, ...problems.features];
    expect(messages.length, 2, messages.join(' '));
  });

  test('an ID-like target or a text target with more than 100 classes is refused', async () => {
    const rows = 1000;
    const x = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x', valuesOf(rows, (i) => i % 13));
    const text = (classes: number) =>
      DG.Column.fromStrings('t', Array.from({length: rows}, (_, i) => `c${i % classes}`));
    const idLike = 'Almost every value of \'t\' is different, so a model cannot learn to predict it. ' +
      'Choose another target.';
    expectArray((await problemsOf(selectionOf([x], text(rows)))).target, [idLike]);
    expectArray((await problemsOf(selectionOf([x], text(101)))).target,
      ['\'t\' has 101 different values: too many to be classes (at most 100). Choose another target.']);
    expectArray((await problemsOf(selectionOf([x], text(100)))).target, []);
    const yesNo = DG.Column.fromList(DG.COLUMN_TYPE.BOOL, 't', [true, false, true, false, true, false, true, false,
      true, false, true, false]);
    expectArray((await problemsOf(selectionOf([x.clone(DG.BitSet.create(rows, (i) => i < 12))], yesNo))).target, []);

    const table = DG.DataFrame.fromColumns([x, text(rows)]);
    table.name = `forge-test-id-like-${Date.now()}`;
    try {
      await expectExceptionAsync(async () => {
        await runTrainModel({table, target: 't', features: ['x'], showProgress: false});
      }, (e) => e instanceof ForgeError && e.message.includes(idLike));
      expect((await runsOf([table])).length, 0, 'A refused target recorded a run');
    } finally {
      await deleteRunsOf([table]);
    }
  }, {timeout: TIMEOUT});

  test('Forge:trainModel refuses demog\'s USUBJID', async () => {
    const demog = await apiTable('System:DemoFiles/demog.csv');
    try {
      await expectExceptionAsync(async () => {
        await runTrainModel({table: demog, target: 'USUBJID', showProgress: false});
      }, (e) => e instanceof ForgeError &&
          e.message.includes('Almost every value of \'USUBJID\' is different, so a model cannot learn to predict it.'));
      expect((await runsOf([demog])).length, 0, 'A refused target recorded a run');
    } finally {
      await deleteRunsOf([demog]);
    }
  }, {timeout: TIMEOUT});

  test('targetTasksOf: a choice only for an integer target with 2 to 20 values, not ID-like, not a measure name',
    async () => {
      const tasksOf = (target: DG.Column) => {
        const {isChoosable, task, reason} = targetTasksOf(target);
        return `${isChoosable} ${task}${reason === undefined ? '' : ` ${reason}`}`;
      };
      const cases: [DG.Column, string][] = [
        [intColumn(200, (i) => i % 2), 'true classification'],
        [intColumn(200, (i) => i % 20), 'true regression'],
        [intColumn(200, () => 1), 'false regression \'t\' has only one value; a classifier needs at least two.'],
        [intColumn(200, (i) => i), 'false regression Every value of \'t\' is different, so it cannot be split into ' +
          'classes.'],
        [intColumn(200, (i) => i % 21), 'false regression \'t\' has 21 different values: too many to be classes ' +
          '(at most 20 for an integer target).'],
        [intColumn(22, (i) => i % 20), 'false regression Almost every value of \'t\' is different, so it cannot be ' +
          'split into classes.'],
        [DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 't', [0, 1, 0, 1]), 'false regression'],
        [DG.Column.fromList(DG.COLUMN_TYPE.STRING, 't', ['0', '1', '0', '1']), 'false classification'],
        [DG.Column.fromList(DG.COLUMN_TYPE.BOOL, 't', [true, false, true]), 'false classification'],
        [intColumn(77, (i) => i % 11, 'Calories'), 'false regression \'Calories\' is named like a measurement ' +
          '(calories). To classify it, change its type to string.'],
        [intColumn(77, (i) => i % 11, 'quality'), 'true regression'],
        [intColumn(200, (i) => i % 2, 'AGE65'), 'true classification'],
        [intColumn(200, (i) => i % 3, 'weight_class'), 'true regression'],
        [intColumn(200, (i) => i % 3, 'EXDOSE'), 'true regression'],
        [intColumn(200, (i) => i % 3, 'Dose (mg)'), 'false regression \'Dose (mg)\' is named like a measurement ' +
          '(mg). To classify it, change its type to string.'],
      ];
      expectArray(cases.map(([target]) => tasksOf(target)), cases.map(([, expected]) => expected));

      const rows = 200;
      const x = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x', valuesOf(rows, (i) => i % 13));
      const targetProblems = async (target: DG.Column, task: ModelTask) =>
        (await problemsOf({...selectionOf([x], target), task})).target;
      expectArray(await targetProblems(intColumn(rows, (i) => i), 'classification'), ['The task \'classification\' ' +
        'does not fit \'t\'. Every value of \'t\' is different, so it cannot be split into classes.']);
      expectArray(await targetProblems(intColumn(rows, (i) => i), 'regression'), []);
      expectArray(await targetProblems(DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 't', valuesOf(rows, (i) => i % 2)),
        'classification'), ['The task \'classification\' does not fit \'t\'. \'t\' holds decimal numbers, so it ' +
        'can only be a regression.']);
      expectArray(await targetProblems(DG.Column.fromStrings('t', Array.from({length: rows}, (_, i) => `c${i % 2}`)),
        'regression'), ['The task \'regression\' does not fit \'t\'. \'t\' holds text or yes/no values, so it can ' +
        'only be classified.']);
      expectArray(await targetProblems(intColumn(rows, (i) => i % 11, 'Calories'), 'classification'), ['The task ' +
        '\'classification\' does not fit \'Calories\'. \'Calories\' is named like a measurement (calories). To ' +
        'classify it, change its type to string.']);
      expectArray(await targetProblems(intColumn(rows, (i) => i % 11, 'Calories'), 'regression'), []);
    }, {timeout: TIMEOUT});

  test('measureOf: body measurements, glued units, letter case', async () => {
    expectMeasures([['AGE', 'age'], ['Age', 'age'], ['age', 'age'], ['HeightCm', 'height'], ['BODY_WEIGHT', 'weight'],
      ['bodyWeightKg', 'bodyweight'], ['WT_KG', 'wt'], ['wt_kg', 'wt'], ['HT', 'ht'], ['BMIValue', 'bmi'],
      ['HEIGHTBL', 'heightbl'], ['HEIGHTCM', 'height'], ['WEIGHTKG', 'weight'], ['Weight (kg)', 'weight'],
      ['curb.weight', 'weight'], ['stature', 'stature']]);
  });

  test('measureOf: vital signs, codes only in capitals', async () => {
    expectMeasures([['SysBP', 'sysbp'], ['SYSBP', 'sysbp'], ['DIABP', 'diabp'], ['PULSE', 'pulse'], ['MaxHR', 'HR'],
      ['TIME_HR', 'HR'], ['HR', 'HR'], ['hr', undefined], ['Hr', undefined], ['start_hr', undefined], ['MAP', 'MAP'],
      ['MeanMAP', 'MAP'], ['map', undefined], ['Map', undefined], ['RR', 'RR'], ['TEMP', 'temp'], ['temp', 'temp'],
      ['TEMPFL', undefined], ['QTcF', 'qtcf'], ['SpO2', 'spo2'], ['Heart Rate', 'heart rate'],
      ['heartRate', 'heartrate'], ['heart_rate', 'heart rate'], ['resp_rate', 'resp rate'], ['RESP', undefined]]);
  });

  test('measureOf: laboratory', async () => {
    expectMeasures([['GLUCOSE', 'glucose'], ['HbA1c', 'hba1c'], ['ALT', 'ALT'], ['ALT_U_L', 'ALT'], ['alt', undefined],
      ['Alt', undefined], ['AST', 'AST'], ['BUN', 'BUN'], ['bun', undefined], ['HB', 'HB'], ['Hb', undefined],
      ['CREAT', 'creat'], ['viral_load', 'viral load'], ['EGFR', undefined], ['K', undefined], ['NA', undefined]]);
  });

  test('measureOf: pharmacology, molecular counts, exact units', async () => {
    expectMeasures([['IC50', 'ic50'], ['hERG_IC50_uM', 'ic50'], ['IC50uM', 'ic50'], ['conc_uM', 'conc'],
      ['potency_pM', 'pM'], ['potency_PM', undefined], ['PM', undefined], ['time_pm', undefined], ['IU/mL', 'IU'],
      ['mIU/mL', 'mIU'], ['kDa', 'kda'], ['x (mmHg)', 'mmhg'], ['Dose (µg)', 'µg'], ['MW', 'mw'], ['HBD', 'hbd'],
      ['Num Heavy Atoms', 'heavy atoms'], ['NumRotatableBonds', 'rotatable bonds'], ['half_life', 'half life'],
      ['Half-Life', 'half life']]);
  });

  test('measureOf: physical quantities, nutrition, money, time spans and other names', async () => {
    expectMeasures([['peak.rpm', 'rpm'], ['city.mpg', 'mpg'], ['horsepower', 'horsepower'], ['hp', 'hp'], ['HP', 'hp'],
      ['Calories', 'calories'], ['Fat %', 'fat'], ['Protein', 'protein'], ['Price $', 'price'], ['x ($)', '$'],
      ['x (%)', '%'], ['x [€]', '€'], ['gdpPercap', 'gdp'], ['days', 'days'], ['LOS', 'los'], ['TRTDURD', 'trtdurd'],
      ['survival_time', 'survival time'], ['Vitamins/Minerals', undefined], ['year', undefined], ['month', undefined],
      ['VISIT', undefined], ['quality', undefined], ['symbol', undefined], ['pclass', undefined], ['cyl', undefined],
      ['body', undefined], ['count', undefined], ['score', undefined], ['Größe', undefined]]);
  });

  test('measureOf: grouping words cancel a match, doses do not', async () => {
    expectMeasures([['age_group', undefined], ['AgeGroup', undefined], ['AGE_GROUP', undefined],
      ['AGE_GRP', undefined], ['AGE_GR', undefined], ['AGEGR1', undefined], ['AGEGR1N', undefined],
      ['BMI_CAT', undefined], ['BMICAT', undefined], ['bmiCategory', undefined], ['Weight Class', undefined],
      ['WeightClass', undefined], ['price_tier', undefined], ['height_band', undefined], ['age_decade', undefined],
      ['age_range', undefined], ['Area Code', undefined], ['Mass_Spec_Run', undefined], ['height_id', undefined],
      ['weight_ids', undefined], ['CD4_count', undefined], ['Weight (gr)', undefined], ['dose_level', undefined],
      ['EXDOSE', undefined], ['DOSE', undefined], ['dosage', undefined], ['page', undefined], ['Stage', undefined],
      ['USAGE', undefined], ['Dose (mg)', 'mg'], ['DOSE_MG', 'mg']]);
  });

  test('Forge:trainModel and listMethods refuse to classify cereal\'s Calories, a regression by default', async () => {
    const cereal = await apiTable('System:DemoFiles/cereal.csv');
    const refusal = '\'Calories\' is named like a measurement (calories).';
    const input = {table: cereal, target: 'Calories', features: ['Fat', 'Protein'], showProgress: false};
    try {
      await expectExceptionAsync(async () => {
        await runTrainModel({...input, options: {task: 'classification'}});
      }, (e) => e instanceof ForgeError && e.message.includes(refusal));
      expect((await runsOf([cereal])).length, 0, 'A refused task recorded a run');
      await expectExceptionAsync(async () => {
        await runListMethods(cereal, 'Calories', 'classification');
      }, (e) => e instanceof ForgeError && e.message.includes(refusal));
      expect((await runTrainModel(input)).task, 'regression');
    } finally {
      await deleteRunsOf([cereal]);
    }
  }, {timeout: TIMEOUT});

  test('an integer 0/1 target is classified by default and is a regression when chosen', async () => {
    const engines = EngineRegistry.discover();
    const edaNames = (list: Engine[]) => list.map((e) => e.name).filter((name) => EDA_METHODS.includes(name));
    const rows = 200;
    const features = columnsOf(twoClassTable(rows), ['a', 'b']);
    const y = DG.Column.fromList(DG.COLUMN_TYPE.INT, 'y', valuesOf(rows, (i) => i % 2));
    expectArray(edaNames((await checkSelection(selectionOf(features, y), engines)).engines),
      inDiscoveryOrder(engines, CLASSIFIERS));
    const request = await requestOf(features, y);
    expect(request.target.type, DG.COLUMN_TYPE.INT);
    expect(isClassColumn(request.prepared.target), true, 'The method does not get the class column');
    const classified = await trainModel(request);
    expect(classified.task, 'classification');
    expect(classified.actual === request.prepared.target, true, 'actual is not the class column');
    expect(classified.metrics.positiveClass, '1');
    expect(typeof classified.metrics.validation.balancedAccuracy, 'number');
    expect(classified.target.type, DG.COLUMN_TYPE.INT);
    expectArray(classified.target.categories ?? [], ['0', '1']);

    const regression = await trainModel(await prepareTraining({...selectionOf(features, y), task: 'regression'}));
    expect(regression.task, 'regression');
    expect(typeof regression.metrics.validation.r2, 'number');
    expect(regression.actual.type, DG.COLUMN_TYPE.INT);

    const three = DG.Column.fromList(DG.COLUMN_TYPE.INT, 'y', valuesOf(rows, (i) => i % 3));
    expectArray(edaNames((await checkSelection(selectionOf(features, three), engines)).engines),
      inDiscoveryOrder(engines, REGRESSORS));
  }, {timeout: ENGINE_TIMEOUT});

  test('Forge:trainModel and Forge:listMethods take the task of an integer target', async () => {
    const rows = 200;
    const table = twoClassTable(rows);
    table.columns.add(DG.Column.fromList(DG.COLUMN_TYPE.INT, 'y', valuesOf(rows, (i) => i % 2)));
    const input = {table, target: 'y', features: ['a', 'b'], showProgress: false};
    try {
      const classified = await runTrainModel(input);
      expect(classified.task, 'classification');
      expect(classified.metrics.positiveClass, '1');
      const regression = await runTrainModel({...input, options: {task: 'regression'}});
      expect(regression.task, 'regression');
      const probability = await runTrainModel({...input, options: {predictProbability: true}});
      expect(typeof probability.metrics.validation.logLoss, 'number');
      await expectExceptionAsync(async () => {
        await runTrainModel({...input, options: {task: 'regression', predictProbability: true}});
      }, (e) => e instanceof ForgeError && e.message === 'Predict probability needs a classification: a text or ' +
        'boolean target, or an integer target with task classification.');
      const applicable = async (task: string | null) => {
        const frame = await runListMethods(table, 'y', task);
        const names = frame.getCol('Method').toList();
        const isApplicable = frame.getCol('Applicable').toList();
        return names.filter((name, i) => isApplicable[i] && EDA_METHODS.includes(name));
      };
      const engines = EngineRegistry.discover();
      expectArray(await applicable(null), inDiscoveryOrder(engines, CLASSIFIERS));
      expectArray(await applicable('regression'), inDiscoveryOrder(engines, REGRESSORS));
      await expectExceptionAsync(async () => {
        await runListMethods(table, 'y', 'cluster');
      }, (e) => e instanceof ForgeError && e.message === 'The option \'task\' needs classification or regression.');
    } finally {
      await deleteRunsOf([table]);
    }
  }, {timeout: ENGINE_TIMEOUT});

  test('datetime target is refused', async () => {
    const values = Array.from({length: 12}, (_, i) => i + 1);
    const n = DG.Column.fromList(DG.COLUMN_TYPE.INT, 'n', values);
    const date = DG.Column.fromList(DG.COLUMN_TYPE.DATE_TIME, 'date', values.map((v) => new Date(2020, 0, v)));
    const problems = await problemsOf(selectionOf([n], date));
    expect(problems.target.includes('\'date\' (type datetime) cannot be a target. ' +
      'Choose a numerical, text or boolean column.'), true, problems.target.join(' '));
  });

  test('prepareTraining skips rows with a missing target in both modes', async () => {
    const rows = 12;
    const a = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'a', valuesOf(rows, (i) => i, [2]));
    const b = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'b', valuesOf(rows, (i) => 2 * i));
    const y = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', valuesOf(rows, (i) => 3 * i, [9]));
    const features = [a, b];

    const [[skipped, imputed], frames] = await framesSharing(features, async () =>
      [await prepareTraining(selectionOf(features, y)), await prepareTraining(selectionOf(features, y, IMPUTE))]);
    expect(skipped.prepared.options.missingValues?.skippedRows, 2);
    expect(skipped.target.length, 10);
    expect(JSON.stringify(skipped.prepared.options), JSON.stringify({preprocessingInfo: ['ignore-missing'],
      postprocessingInfo: [], missingValues: {mode: 'skip', skippedRows: 2}}));

    expect(imputed.prepared.options.missingValues?.skippedRows, 1);
    expect(imputed.target.length, 11);
    expect(columnNamed(imputed.features, 'a').isNone(2), false, 'The gap in a is not imputed');
    expect(JSON.stringify(imputed.prepared.options), JSON.stringify({preprocessingInfo: ['impute-missing'],
      postprocessingInfo: [], missingValues: {mode: 'impute', neighbors: 4, distance: 'Euclidean', skippedRows: 1}}));

    expect(a.isNone(2) && y.isNone(9), true, 'The input columns changed');
    expect(a.length, rows);
    // A skipped row makes every column a copy, so the imputer's frame holds no column of the user's.
    expectNoFrames(frames);
  }, {timeout: TIMEOUT});

  test('Skip rows leaves a text target only the classes its rows have', async () => {
    const rows = 20;
    const x = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x', valuesOf(rows, (i) => i));
    const z = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'z', valuesOf(rows, (i) => (i * 7) % 5));
    const y = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'y',
      Array.from({length: rows}, (_, i) => i === 4 ? null : i < 10 ? 'a' : 'b'));
    const request = await prepareTraining(selectionOf([x, z], y));
    expectArray(request.target.categories, ['a', 'b']);
    const result = await trainModel(request);
    expect(result.metrics.positiveClass, 'a');
    for (const id of ['sensitivity', 'specificity', 'precision', 'npv'] as const)
      expect(result.metrics.validation[id] !== undefined, true, `${id} is missing`);
    expect(y.categories.includes(''), true, 'The user\'s column lost its empty category');

    const iris = await openIris();
    iris.getCol('Species').set(20, null);
    const irisRequest = await prepareTraining(selectionOf(columnsOf(iris, MEASUREMENTS), iris.getCol('Species')));
    expect(irisRequest.target.categories.length, 3, irisRequest.target.categories.join(', '));
    const fingerprint = datasetFingerprint(irisRequest.features, irisRequest.target);
    const irisResult = await trainModel(irisRequest);
    expect(irisResult.target.categories?.length, 3);
    expect(irisResult.target.categories?.includes(''), false, 'The stored target lists an empty class');
    expect(fingerprint.columns[4].categories?.includes(''), false, 'The data summary lists an empty class');
  }, {timeout: TIMEOUT});

  test('trains a classifier on iris', async () => {
    const result = await trainModel(await irisRequest(MEASUREMENTS, 'Species'));
    const {train, validation} = result.metrics;
    expect(result.task, 'classification');
    expect((validation.accuracy ?? 0) > 0.85, true, `Validation accuracy ${validation.accuracy}`);
    expect((train.accuracy ?? 0) >= (validation.accuracy ?? 0) - 0.05, true,
      `Train accuracy ${train.accuracy}, validation ${validation.accuracy}`);
    expect(validation.f1 !== undefined, true, 'F1 is missing');
    expect(validation.sensitivity === undefined, true, 'Sensitivity on three classes');
    expect(result.blob.length > 0, true, 'Empty blob');
    expect(JSON.stringify(result.splitting), JSON.stringify({scheme: 'kfold', folds: 5, isStratified: true,
      isShuffled: true}));
    expect(JSON.stringify(result.options), JSON.stringify({preprocessingInfo: [], postprocessingInfo: [],
      missingValues: {mode: 'skip', skippedRows: 0}}));
    expect(result.target.categories?.length, 3);
    expectArray(result.features.columns.map((c) => c.name), MEASUREMENTS);
  }, {timeout: TIMEOUT});

  test('trains a regressor on iris', async () => {
    const features = MEASUREMENTS.filter((name) => name !== 'Petal.Length');
    const result = await trainModel(await irisRequest(features, 'Petal.Length'));
    const {validation} = result.metrics;
    expect(result.task, 'regression');
    expect((validation.r2 ?? 0) > 0.8, true, `Validation r2 ${validation.r2}`);
    for (const id of ['mse', 'rmse', 'mae'] as const)
      expect(validation[id] !== undefined, true, `${id} is missing`);
    expect(validation.accuracy === undefined, true, 'Accuracy on a regression');
  }, {timeout: TIMEOUT});

  test('the same seed gives the same validation metrics', async () => {
    const first = (await trainModel(await irisRequest(MEASUREMENTS, 'Species'))).metrics.validation;
    const second = (await trainModel(await irisRequest(MEASUREMENTS, 'Species'))).metrics.validation;
    expectMetrics(second, first, 1e-9);
  }, {timeout: TIMEOUT});

  test('checkSelection on iris: defaultFeatures takes the measurements and a text feature is reported',
    async () => {
      const iris = await grok.data.files.openTable(IRIS);
      expectArray(defaultFeatures(iris, iris.getCol('Species')).map((c) => c.name), MEASUREMENTS);
      const features = ['Sepal.Length', 'Sepal.Width', 'Petal.Width', 'Species'];
      const problems = await problemsOf(selectionOf(iris.clone(null, features), iris.getCol('Petal.Length')));
      expect(problems.features.some((m) => m.includes('Species')), true, problems.features.join(' '));
    }, {timeout: TIMEOUT});

  test('binary classification records the positive class', async () => {
    const iris = await grok.data.files.openTable(IRIS);
    const species = iris.getCol('Species');
    const excluded = species.categories[2];
    const twoSpecies = iris.clone(DG.BitSet.create(iris.rowCount, (i) => species.get(i) !== excluded));
    const result = await trainModel(await requestOf(twoSpecies.clone(null, MEASUREMENTS),
      twoSpecies.getCol('Species')));
    expect(result.target.categories?.length, 2);
    expect(result.metrics.positiveClass, result.target.categories?.[0]);
    for (const id of ['sensitivity', 'specificity', 'precision', 'npv'] as const)
      expect(result.metrics.validation[id] !== undefined, true, `${id} is missing`);
  }, {timeout: TIMEOUT});

  test('cancellation stops training', async () => {
    const request = await irisRequest(MEASUREMENTS, 'Species');
    await expectExceptionAsync(async () => {
      await trainModel(request, {canceled: true, update: () => {}});
    }, (e) => e instanceof ForgeError && e.message.includes('cancelled'));
  }, {timeout: TIMEOUT});

  test('a cancel while the reports are measured stops the training', async () => {
    const table = twoClassTable(100);
    const request = await requestOf(columnsOf(table, ['a', 'b']), table.getCol('label'), NO_PREPARATION_STEPS,
      instantEngine());
    const stages: string[] = [];
    const progress = {canceled: false, update: (_: number, text: string) => {
      stages.push(text);
      if (text === 'Measuring')
        progress.canceled = true;
    }};
    await expectExceptionAsync(async () => {
      await trainModel(request, progress);
    }, failsWith('Training was cancelled.'));
    expectArray(stages.slice(-2), ['Final model', 'Measuring']);
  }, {timeout: TIMEOUT});

  test('TrainingQueue: a superseded training\'s indicator closes at once', async () => {
    const queue = new TrainingQueue();
    const gate = new EngineGate();
    const indicator = {canceled: false, isClosed: false, updates: [] as string[],
      update(_: number, text: string) {
        this.updates.push(text);
      },
      close() {
        this.isClosed = true;
      }};
    const first = queue.run(async (progress) => {
      await gate.pass();
      progress.update(50, 'Fold 1 of 5');
      return 1;
    }, () => indicator);
    await gate.started;
    const second = queue.run(stubTraining(1, []));
    expect(indicator.isClosed, true, 'The superseded indicator stays open while its training runs');
    gate.open();
    const [older, newer] = await Promise.all([first, second]);
    expectArray([older.outcome, newer.outcome], ['superseded', 'completed']);
    expectArray(indicator.updates, []);
  });

  test('TrainingQueue: a newer training supersedes the running one before its next fit', async () => {
    const queue = new TrainingQueue();
    const first: number[] = [];
    const second: number[] = [];
    const firstRun = queue.run(stubTraining(5, first));
    while (first.length === 0)
      await yieldToEventLoop();
    // A fit follows its check in the same task, so no fit can start after this point.
    const fitsBefore = first.length;
    const secondRun = queue.run(stubTraining(3, second));
    const [older, newer] = await Promise.all([firstRun, secondRun]);
    expect(older.outcome, 'superseded');
    expect(first.length, fitsBefore, 'The superseded training made another fit');
    expect(fitsBefore < 5, true, 'The first training ended before it was superseded');
    expect(newer.outcome === 'completed' ? newer.result : undefined, 3);
    expectArray(second, [0, 1, 2]);
  });

  test('TrainingQueue: supersede() stops the running training without a newer one', async () => {
    const queue = new TrainingQueue();
    const fits: number[] = [];
    const run = queue.run(stubTraining(5, fits));
    while (fits.length === 0)
      await yieldToEventLoop();
    queue.supersede();
    expect((await run).outcome, 'superseded');
    expect(fits.length < 5, true, 'The superseded training made every fit');
  });

  test('TrainingQueue: a waiting training superseded in turn never starts and shows no indicator', async () => {
    const queue = new TrainingQueue();
    const fits: number[][] = [[], [], []];
    const indicators: number[] = [];
    const outcomes = await Promise.all(fits.map((done, i) => queue.run(stubTraining(3, done), () => {
      indicators.push(i);
      return {canceled: false, update: () => {}, close: () => {}};
    })));
    expectArray(outcomes.map((o) => o.outcome), ['superseded', 'superseded', 'completed']);
    expect(fits[1].length, 0, 'The waiting training started');
    expect(indicators.includes(1), false, 'The waiting training created its indicator');
  });

  test('TrainingQueue: the indicator\'s cancel and update, and a failure', async () => {
    const queue = new TrainingQueue();
    const done: number[] = [];
    const long = async (progress: LoopProgress) => {
      const start = Date.now();
      while (Date.now() - start < 10000) {
        await yieldToEventLoop();
        if (progress.canceled)
          throw new ForgeError('Training was cancelled.');
        done.push(0);
      }
      return 0;
    };
    const cancelled = await queue.run(long, cancelledAfter(100));
    expect(cancelled.outcome, 'cancelled');
    expect(errorOf(cancelled) instanceof ForgeError, true, String(errorOf(cancelled)));
    expect(done.length > 0, true, 'The training was cancelled before it started');

    const updates: string[] = [];
    const reported = await queue.run(async (progress) => {
      progress.update(50, 'Fold 1 of 5');
      return 1;
    }, () => ({canceled: false, update: (_: number, description: string) => updates.push(description),
      close: () => {}}));
    expect(reported.outcome, 'completed');
    expectArray(updates, ['Fold 1 of 5']);

    const failed = await queue.run(async () => {
      throw new Error('forge-test: the method failed');
    });
    expect(failed.outcome, 'failed');
    expect(String(errorOf(failed)).includes('the method failed'), true, String(errorOf(failed)));
  });

  test('checkSelection lists the methods, suggests one and says whether it retrains live', async () => {
    const engines = EngineRegistry.discover();
    const edaNames = (list: Engine[]) => list.map((e) => e.name).filter((name) => EDA_METHODS.includes(name));
    const iris = await openIris();
    const features = columnsOf(iris, MEASUREMENTS);
    const [classifier, frames] = await framesSharing(features,
      () => checkSelection(selectionOf(features, iris.getCol('Species')), engines));
    expectArray(edaNames(classifier.engines), inDiscoveryOrder(engines, CLASSIFIERS));
    expect(classifier.best?.name, 'XGBoost');
    expect(classifier.isInteractive, true);
    const {target, features: featureProblems, missingValues, method} = classifier.problems;
    expect([...target, ...featureProblems, ...missingValues, ...method].length, 0);
    expect(classifier.failed.length, 0);
    expectReleased(frames);

    const twoSpecies = await twoSpeciesIris();
    const base = selectionOf(columnsOf(twoSpecies, MEASUREMENTS), twoSpecies.getCol('Species'));
    const probability = await checkSelection({...base, steps: {...base.steps, predictProbability: true}}, engines);
    expect(probability.best?.name, 'XGBoost', 'Predict probability suggests another method');
    expectArray(edaNames(probability.engines), inDiscoveryOrder(engines, CLASSIFIERS));

    const petalLength = iris.getCol('Petal.Length');
    const three = columnsOf(iris, MEASUREMENTS.filter((name) => name !== 'Petal.Length'));
    const regressor = await checkSelection(selectionOf(three, petalLength), engines);
    expectArray(edaNames(regressor.engines), inDiscoveryOrder(engines, REGRESSORS));
    expect(regressor.best?.name, 'Linear Regression');
    expect(regressor.problems.method.length, 0);

    const demog = grok.data.demo.demog(100);
    const encoded = selectionOf(columnsOf(demog, ['HEIGHT', 'SEX', 'RACE']), demog.getCol('AGE'));
    const oneHot = await checkSelection({...encoded, steps: {...encoded.steps, oneHot: true}}, engines);
    expect(oneHot.best?.name, 'PLS Regression', 'The one-hot columns are not counted as numerical features');

    const softmax = engineByName(engines, 'Softmax');
    const notListed = await checkSelection(engineSelection(softmax, three, petalLength), engines);
    expectArray(notListed.problems.method, [NOT_SOFTMAX]);
    expect(notListed.isInteractive, false);
    const none = await checkSelection(engineSelection(softmax, three, petalLength), [softmax]);
    expectArray(none.problems.method, [NO_METHOD]);
    expect(none.engines.length, 0);
    expect(none.best === undefined, true, 'A method is suggested from an empty list');

    const ruled = await checkSelection(selectionOf([...three, petalLength], petalLength), engines);
    expect(ruled.problems.features.length > 0, true, 'The target as a feature is not reported');
    expect(ruled.engines.length, 0);
    expect(ruled.problems.method.length, 0);
  }, {timeout: TIMEOUT});

  test('checkSelection: SVM does not retrain live on more than 50 features', async () => {
    const engines = EngineRegistry.discover();
    const svm = engineByName(engines, 'SVM');
    const rows = 100;
    const features = Array.from({length: 51}, (_, k) =>
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, `f${k}`, valuesOf(rows, (i) => (i * (k + 3)) % 17)));
    const target = DG.Column.fromStrings('label', Array.from({length: rows}, (_, i) => i % 2 === 0 ? 'a' : 'b'));
    const check = await checkSelection(engineSelection(svm, features, target), engines);
    expect(check.engines.some((e) => e.name === 'SVM'), true, 'SVM is not listed');
    expect(check.problems.method.length, 0, check.problems.method.join(' '));
    expect(check.isInteractive, false);
  }, {timeout: TIMEOUT});

  test('checkSelection does not wait for a server check', async () => {
    const iris = await openIris();
    const calls = {count: 0};
    const stuck = stuckEngine(STUCK, new Promise(() => {}), calls);
    const xgboost = engineByName(EngineRegistry.discover(), 'XGBoost');
    const check = await checkSelection(selectionOf(columnsOf(iris, MEASUREMENTS), iris.getCol('Species')),
      [stuck, xgboost], {waitsForServer: false});
    expect(calls.count, 0, 'The server check was asked');
    expectArray(check.pending.map((e) => e.name), [STUCK]);
    expect(check.engines.some((e) => e.name === 'XGBoost'), true, 'XGBoost is not listed');
    expectArray(check.problems.method, []);
  }, {timeout: TIMEOUT});

  test('the selection\'s pending method is no problem', async () => {
    const iris = await openIris();
    const stuck = stuckEngine(STUCK, new Promise(() => {}));
    const xgboost = engineByName(EngineRegistry.discover(), 'XGBoost');
    const check = await checkSelection(engineSelection(stuck, columnsOf(iris, MEASUREMENTS), iris.getCol('Species')),
      [stuck, xgboost], {waitsForServer: false});
    expectArray(check.problems.method, []);
    expect(check.isInteractive, false);
  }, {timeout: TIMEOUT});

  test('withLateEngines', async () => {
    const stuck = stuckEngine(STUCK, new Promise(() => {}));
    const xgboost = engineByName(EngineRegistry.discover(), 'XGBoost');
    const discovery = [stuck, xgboost];
    const waiting = {...failedCheck({method: [NO_METHOD]}), pending: [stuck]};
    const joined = withLateEngines(waiting, {applicable: [stuck], failed: []}, stuck, discovery);
    expectArray(joined.engines.map((e) => e.name), [STUCK]);
    expectArray(joined.problems.method, []);
    expect(joined.best?.name, STUCK);
    expectArray(joined.pending, []);
    expectArray(withLateEngines(waiting, {applicable: [], failed: []}, stuck, discovery).problems.method, [NO_METHOD]);
    const silent = withLateEngines(waiting, {applicable: [], failed: [{engine: stuck, error: new NoAnswerError(stuck,
      200)}]}, stuck, discovery);
    expectArray(silent.problems.method, [`The method '${STUCK}' did not answer in 0.2 s.`]);
    const listed = {...failedCheck({}), engines: [xgboost], best: xgboost, pending: [stuck]};
    const merged = withLateEngines(listed, {applicable: [stuck], failed: []}, xgboost, discovery);
    expectArray(merged.engines.map((e) => e.name), [STUCK, 'XGBoost']);
    expect(merged.best?.name, 'XGBoost');
    expectArray(merged.problems.method, []);
  });

  test('checkSelection waits for a server check up to the timeout', async () => {
    const iris = await openIris();
    const stuck = stuckEngine(STUCK, new Promise(() => {}));
    const xgboost = engineByName(EngineRegistry.discover(), 'XGBoost');
    const check = await checkSelection(selectionOf(columnsOf(iris, MEASUREMENTS), iris.getCol('Species')),
      [stuck, xgboost], {timeoutMs: 200});
    expectArray(check.failed.map((f) => f.engine.name), [STUCK]);
    expect(check.failed[0].error instanceof NoAnswerError, true, String(check.failed[0].error));
    expect(check.engines.some((e) => e.name === 'XGBoost'), true, 'XGBoost is not listed');
    expectArray(check.pending, []);
  }, {timeout: TIMEOUT});

  // The preparation steps and Predict probability, and every method end to end.
  test('checkSelection: text and yes/no features need One-hot encoding, dates are refused', async () => {
    const values = Array.from({length: 12}, (_, i) => i + 1);
    const n = DG.Column.fromList(DG.COLUMN_TYPE.INT, 'n', values);
    const cls = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'cls', values.map((v) => v % 2 === 0 ? 'a' : 'b'));
    const flag = DG.Column.fromList(DG.COLUMN_TYPE.BOOL, 'flag', values.map((v) => v % 3 === 0));
    const date = DG.Column.fromList(DG.COLUMN_TYPE.DATE_TIME, 'date', values.map((v) => new Date(2020, 0, v)));
    const y = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', values.map((v) => v * 1.5 + (v % 3)));
    let problems = await problemsOf(selectionOf([n, cls, flag], y));
    expectArray(problems.features, ['Features must be numerical. Check One-hot encoding in Preparation, ' +
      'or uncheck: cls, flag.']);
    problems = await problemsOf({...selectionOf([n, cls, flag], y), steps: ONE_HOT_STEPS});
    expectArray([...problems.features, ...problems.method], []);
    problems = await problemsOf({...selectionOf([n, cls, date], y), steps: ONE_HOT_STEPS});
    expectArray(problems.features, ['Features must be numerical. Uncheck: date.']);
    const pls = engineByName(EngineRegistry.discover(), 'PLS Regression');
    problems = await problemsOf({...selectionOf([n, cls, date], y, SKIP, pls), steps: ONE_HOT_STEPS});
    expectArray(problems.features, ['Features must be numerical. Uncheck: date.']);
  }, {timeout: TIMEOUT});

  test('prepareFeatures: one-hot records the categories and builds their columns in that order', async () => {
    const x = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x', [0.5, 1.5, 2.5, 3.5]);
    const color = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'color', ['red', 'blue', 'green', 'blue']);
    const flag = DG.Column.fromList(DG.COLUMN_TYPE.BOOL, 'flag', [true, false, false, true]);
    const y = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', [1, 2, 3, 4]);
    const prepared = prepareFeatures([color, x, flag], y, ONE_HOT_STEPS, NO_OPTIONS);
    expectArray(prepared.options.preprocessingInfo, ['one-hot']);
    expect(JSON.stringify(prepared.options.oneHotCategories),
      JSON.stringify({color: ['blue', 'green', 'red'], flag: ['false', 'true']}));
    expectArray(names(prepared.columns),
      ['x', 'color=blue', 'color=green', 'color=red', 'flag=false', 'flag=true']);
    expectArray(columnNamed(prepared.columns, 'color=blue').toList(), [0, 1, 0, 1]);
    expectArray(columnNamed(prepared.columns, 'flag=true').toList(), [1, 0, 0, 1]);
    expect(prepared.columns[0] === x && prepared.target === y, true, 'A numerical column or the target was copied');
    expect(color.type === DG.COLUMN_TYPE.STRING && color.length === 4, true, 'The text column changed');
  });

  test('applicableEngines lists the methods for a one-hot encoded demog-like frame, in discovery order', async () => {
    const rows = 40;
    const age = DG.Column.fromList(DG.COLUMN_TYPE.INT, 'age', valuesOf(rows, (i) => 20 + i));
    const height = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'height', valuesOf(rows, (i) => 150 + (i * 7) % 40));
    const weight = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'weight', valuesOf(rows, (i) => 50 + (i * 5) % 45));
    const sex = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'sex', Array.from({length: rows}, (_, i) =>
      i % 3 === 0 ? 'M' : 'F'));
    const race = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'race', Array.from({length: rows}, (_, i) =>
      ['Asian', 'Black', 'Caucasian', 'Other'][i % 4]));
    const engines = EngineRegistry.discover();
    const listed = async (features: DG.Column[], target: DG.Column) => {
      const {columns, target: prepared} = prepareFeatures(features, target, ONE_HOT_STEPS, NO_OPTIONS);
      const {applicable, failed} = await applicableEngines(engines, columns, prepared);
      const edaFailed = failed.map((f) => f.engine.name).filter((name) => EDA_METHODS.includes(name));
      expect(edaFailed.length, 0, edaFailed.join(', '));
      return applicable.map((e) => e.name).filter((name) => EDA_METHODS.includes(name));
    };
    expectArray(await listed([height, weight, sex, race], age), inDiscoveryOrder(engines, REGRESSORS));
    expectArray(await listed([age, height, weight, race], sex), inDiscoveryOrder(engines, CLASSIFIERS));
  }, {timeout: TIMEOUT});

  test('replayPreprocessing builds the recorded one-hot columns for a table with a missing and an extra category',
    async () => {
      const x = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x', [1, 2, 3]);
      const color = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'color', ['red', 'purple', 'red']);
      const options: PreparationOptions = {...NO_OPTIONS, preprocessingInfo: ['one-hot'],
        oneHotCategories: {color: ['blue', 'green', 'red']}};
      const replayed = replayPreprocessing([x, color], options);
      expectArray(names(replayed), ['x', 'color=blue', 'color=green', 'color=red']);
      expectArray(columnNamed(replayed, 'color=blue').toList(), [0, 0, 0]);
      expectArray(columnNamed(replayed, 'color=green').toList(), [0, 0, 0]);
      expectArray(columnNamed(replayed, 'color=red').toList(), [1, 0, 1]);
      // A model without the record (the built-in tool's) uses the applied data's categories.
      expectArray(names(replayPreprocessing([x, color], {...options, oneHotCategories: undefined})),
        ['x', 'color=purple', 'color=red']);
    });

  test('prepareFeatures: skip unique categories drops the id column before one-hot', async () => {
    const id = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'id', ['s1', 's2', 's3', 's4']);
    const group = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'group', ['a', 'b', 'a', 'b']);
    const x = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x', [1, 2, 3, 4]);
    const y = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', [2, 4, 6, 8]);
    const skipped = prepareFeatures([id, group, x], y, SKIP_UNIQUE_STEPS, NO_OPTIONS);
    expectArray(names(skipped.columns), ['group', 'x']);
    expectArray(skipped.options.preprocessingInfo, ['skip-unique-categories']);
    expectArray(skipped.options.skippedColumns ?? [], ['id']);
    const nothingSkipped = prepareFeatures([group, x], y, SKIP_UNIQUE_STEPS, NO_OPTIONS).options;
    expectArray(nothingSkipped.preprocessingInfo, []);
    expect(nothingSkipped.skippedColumns === undefined, true, 'skippedColumns is recorded without a skipped column');

    const both = prepareFeatures([id, group, x], y, {...SKIP_UNIQUE_STEPS, oneHot: true},
      {...NO_OPTIONS, preprocessingInfo: ['ignore-missing']});
    expectArray(both.options.preprocessingInfo, ['ignore-missing', 'skip-unique-categories', 'one-hot']);
    expectArray(names(both.columns), ['x', 'group=a', 'group=b']);
    expect(JSON.stringify(both.options.oneHotCategories), JSON.stringify({group: ['a', 'b']}));
    // The replay leaves the id out even where its values repeat.
    const repeated = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'id', ['s1', 's1', 's2']);
    const appliedGroup = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'group', ['b', 'a', 'b']);
    const appliedX = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x', [1, 2, 3]);
    expectArray(names(replayPreprocessing([repeated, appliedGroup, appliedX], both.options)),
      ['x', 'group=a', 'group=b']);
  });

  test('checkSelection: Skip unique categories that leaves no feature is a Features problem', async () => {
    const id = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'id', Array.from({length: 12}, (_, i) => `s${i}`));
    const y = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', valuesOf(12, (i) => i * 1.5));
    const problems = await problemsOf({...selectionOf([id], y),
      steps: {...SKIP_UNIQUE_STEPS, oneHot: true}});
    expectArray(problems.features, ['Skip unique categories leaves no feature. Check more features.']);
    expectArray(problems.method, []);
  }, {timeout: TIMEOUT});

  test('aucOf: the trapezoid over the rows sorted by score', async () => {
    const labels = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'y', ['a', 'b', 'a', 'b']);
    const scores = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 's', [0.9, 0.8, 0.3, 0.1]);
    expectFloat(aucOf(labels, scores, 'a') ?? NaN, 0.75, 1e-9);
    expectFloat(aucOf(labels, scores, 'b') ?? NaN, 0.25, 1e-9);
    const oneClass = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'y', ['a', 'a', 'a', 'a']);
    expect(aucOf(oneClass, scores, 'a') === undefined, true, 'AUC of one class');
  });

  test('aucOf: tied scores form one diagonal segment', async () => {
    const tiedLabels = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'y', ['a', 'b']);
    const tied = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 's', [0.5, 0.5]);
    expectFloat(aucOf(tiedLabels, tied, 'a') ?? NaN, 0.5, 1e-9);
    expectFloat(aucOf(tiedLabels, tied, 'b') ?? NaN, 0.5, 1e-9);
    // Of the 9 positive-negative pairs, 0.9 beats 3, the tied 0.7 beats 1 and ties 2, 0.2 beats 1: (3 + 2 + 1) / 9.
    const labels = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'y', ['a', 'b', 'a', 'b', 'a', 'b']);
    const mixed = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 's', [0.9, 0.7, 0.7, 0.7, 0.2, 0.1]);
    expectFloat(aucOf(labels, mixed, 'a') ?? NaN, 2 / 3, 1e-9);
  });

  test('recutResult re-cuts the kept class probabilities without retraining', async () => {
    const actual = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'y', ['a', 'b', 'a', 'b']);
    const prediction = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'Prediction', ['a', 'b', 'b', 'b']);
    const probabilities = {classes: ['a', 'b'], columns: [
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'proba_a', [0.9, 0.8, 0.3, 0.1]),
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'proba_b', [0.1, 0.2, 0.7, 0.9])]};
    const scoreValues = {auc: 0.75, logLoss: 0.6};
    const result: TrainingResult = {task: 'classification',
      target: {name: 'y', type: 'string', categories: ['a', 'b']}, features: {columns: []}, options: NO_OPTIONS,
      splitting: {scheme: 'kfold', folds: 5}, blob: new Uint8Array(), prediction, probabilities,
      metrics: {train: scoreValues, validation: scoreValues, positiveClass: 'a'}, seed: 1, hyperparameters: {},
      rowCount: 4, actual, outOfFold: {prediction, probabilities}};
    const allPositive = recutResult(result, {predictProbability: true, threshold: 0});
    expect(JSON.stringify(allPositive.options), JSON.stringify({preprocessingInfo: [],
      postprocessingInfo: ['class-probabilities'], positiveClass: 'a', negativeClass: 'b',
      binaryClassificationThreshold: 0}));
    expectArray(trainPredictionOf(allPositive).toList(), ['a', 'a', 'a', 'a']);
    for (const values of [allPositive.metrics.train, allPositive.metrics.validation]) {
      expect(values.sensitivity, 1);
      expect(values.specificity, 0);
      expectFloat(values.auc ?? NaN, 0.75, 1e-9);
      expectFloat(values.logLoss ?? NaN, 0.6, 1e-9);
    }
    const allNegative = recutResult(result, {predictProbability: true, threshold: 1});
    expectArray(trainPredictionOf(allNegative).toList(), ['b', 'b', 'b', 'b']);
    expect(allNegative.metrics.validation.sensitivity, 0);
    expect(allNegative.metrics.validation.specificity, 1);
    expectFloat(allNegative.metrics.validation.auc ?? NaN, 0.75, 1e-9);
    expect(allNegative.metrics.positiveClass, 'a');
    const off = recutResult(allNegative, {predictProbability: false, threshold: 1});
    expect(JSON.stringify(off.options), JSON.stringify(NO_OPTIONS));
    expectFloat(off.metrics.validation.accuracy ?? NaN, 0.75, 1e-9);

    const optimized = recutResult(result, {predictProbability: true, threshold: 0, thresholdMetric: 'f1'});
    expect(optimized.options.binaryClassificationThreshold, 0.2);
    expect(optimized.options.thresholdMetric, 'f1');
    expectArray(trainPredictionOf(optimized).toList(), ['a', 'a', 'a', 'b']);
    const noBest = recutResult({...result, outOfFold: {prediction}},
      {predictProbability: true, threshold: 0.4, thresholdMetric: 'f1'});
    expect(noBest.options.binaryClassificationThreshold, 0.4, 'No best keeps the threshold');
    expect(noBest.options.thresholdMetric === undefined, true, 'No best records the metric');
    expect(recutResult(optimized, {predictProbability: true, threshold: 0.3}).options.thresholdMetric === undefined,
      true, 'A threshold without a metric keeps the metric');

    const plain: TrainingResult = {...result, probabilities: undefined};
    expect(recutResult(plain, {predictProbability: true, threshold: 0}) === plain, true, 'Cut without probabilities');
    const stale: TrainingResult = {...plain, options: allPositive.options};
    expect(JSON.stringify(recutResult(stale, {predictProbability: true, threshold: 0}).options),
      JSON.stringify(NO_OPTIONS));
  }, {timeout: TIMEOUT});

  test('Predict probability on a boolean target: the first category positive, boolean labels', async () => {
    const iris = await twoSpeciesIris();
    const species = iris.getCol('Species');
    const target = DG.Column.fromList(DG.COLUMN_TYPE.BOOL, 'isVersicolor',
      Array.from({length: iris.rowCount}, (_, i) => species.get(i) === 'versicolor'));
    const result = await trainModel(await requestOf(columnsOf(iris, MEASUREMENTS), target,
      {...PREDICT_PROBABILITY, threshold: 0.7}));
    const [positive, negative] = classesOf(target);
    expect(target.categories[0], positive);
    expect(result.metrics.positiveClass, positive);
    const {options} = result;
    expect(JSON.stringify([options.postprocessingInfo, options.positiveClass, options.negativeClass,
      options.binaryClassificationThreshold]), JSON.stringify([['class-probabilities'], positive, negative, 0.7]));
    const probability = probabilityOf(result.probabilities!, positive);
    expect(probability?.name, `proba_${positive}`);
    const labels = trainPredictionOf(result);
    expect(labels.type, DG.COLUMN_TYPE.BOOL);
    const expected = Array.from({length: labels.length}, (_, i) =>
      String(probability!.getNumber(i) >= Math.fround(0.7) ? positive : negative) === 'true');
    expectArray(labels.toList(), expected);
    expect(expected.includes(true) && expected.includes(false), true, 'One class at 0.7');
    const recut = trainPredictionOf(recutResult(result, {predictProbability: true, threshold: 0}));
    expect(recut.toList().every((v) => String(v) === positive), true, 'A threshold of 0 leaves a negative label');
  }, {timeout: TIMEOUT});

  test('Predict probability keeps the classifier and cuts the positive class\'s probability', async () => {
    const iris = await twoSpeciesIris();
    const features = columnsOf(iris, MEASUREMENTS);
    const species = iris.getCol('Species');
    const request = await requestOf(features, species, {...PREDICT_PROBABILITY, threshold: 0.9});
    expect(request.prepared.target === species, true, 'The prepared target is not the selection\'s');
    const result = await trainModel(request);
    expect(result.task, 'classification');
    const {options, metrics} = result;
    expectArray(options.postprocessingInfo, ['class-probabilities']);
    expect(JSON.stringify([options.positiveClass, options.negativeClass, options.binaryClassificationThreshold]),
      JSON.stringify(['versicolor', 'virginica', 0.9]));
    expect(metrics.positiveClass, 'versicolor');
    const labels = trainPredictionOf(result);
    expectArray(labels.toList(), replayPostprocessing(result.prediction, options, result.probabilities).toList());
    expect(labels.toList().some((v, i) => v !== result.prediction.get(i)), true,
      'The threshold 0.9 gives the method\'s own labels');
    for (const values of [metrics.train, metrics.validation]) {
      for (const id of ['accuracy', 'sensitivity', 'auc', 'logLoss', 'brier'] as const)
        expect(typeof values[id], 'number', id);
    }
    expect(result.actual === species, true, 'The predictions are measured against another target');

    const full = await openIris();
    const three = await trainModel(await requestOf(columnsOf(full, MEASUREMENTS), full.getCol('Species'),
      PREDICT_PROBABILITY));
    expectArray(three.options.postprocessingInfo, ['class-probabilities']);
    expect([three.options.positiveClass, three.options.negativeClass, three.options.binaryClassificationThreshold]
      .every((v) => v === undefined), true, JSON.stringify(three.options));
    expectArray(trainPredictionOf(three).toList(), three.prediction.toList());
  }, {timeout: TIMEOUT});

  test('dataInsights: unbalanced classes, correlated columns, almost unique values', async () => {
    const rows = 10;
    const float = (name: string, value: (i: number) => number) =>
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, name, valuesOf(rows, value));
    const text = (name: string, value: (i: number) => string) =>
      DG.Column.fromList(DG.COLUMN_TYPE.STRING, name, Array.from({length: rows}, (_, i) => value(i)));
    const int = (name: string, value: (i: number) => number) =>
      DG.Column.fromList(DG.COLUMN_TYPE.INT, name, valuesOf(rows, value));
    const insightsOf = (columns: DG.Column[], target: DG.Column, oneHotCategories?: {[column: string]: string[]}) =>
      dataInsights({features: columns, columns, target, oneHotCategories});
    const isCorrelated = (i: Insight) => i.term === 'correlatedFeatures';
    const x = float('x', (i) => i);
    const z = float('z', (i) => (i * 7) % 5);
    const balanced = text('t', (i) => i % 2 === 0 ? 'a' : 'b');

    const unbalanced = insightsOf([text('f', (i) => i < 1 ? 'c' : 'd')], text('t', (i) => i < 8 ? 'a' : 'b'));
    expect(JSON.stringify(unbalanced), JSON.stringify([{text: 'The classes of t differ in size: \'a\' has 80% of the ' +
      'rows, \'b\' 20%.', panel: 'classBalance', term: 'classImbalance'}]));
    const tiny = insightsOf([x], DG.Column.fromStrings('t', [...Array<string>(200).fill('a'), 'b']));
    expect(tiny[0]?.text, 'The classes of t differ in size: \'a\' has 99% of the rows, \'b\' under 1%.');
    const molecules = smilesColumn('m', Array.from({length: rows}, (_, i) => i < 1 ? 'CO' : 'CCO'));
    expectArray(insightsOf([molecules], balanced).map((i) => i.text), []);
    const correlated = insightsOf([x, float('y', (i) => 2 * i), float('w', (i) => -i), float('v', (i) => 3 * i)],
      balanced);
    expectArray(correlated.map((i) => i.text),
      ['6 pairs of features are highly correlated; the strongest is x and y (1.000).']);
    expect(correlated[0].items === undefined && correlated[0].detail === undefined, true);
    expect(correlated[0].panel, 'correlation');
    expectArray(insightsOf([x, float('y', (i) => 2 * i), float('w', (i) => -i)], balanced).map((i) => i.text),
      ['3 pairs of features are highly correlated; the strongest is x and y (1.000).']);
    expectArray(insightsOf([x, float('w', (i) => -i)], balanced).map((i) => i.text),
      ['x and w are highly correlated (-1.000).']);
    expectArray(insightsOf([x], float('y', (i) => 2 * i)).filter(isCorrelated), []);
    expectArray(insightsOf([x], float('y', (i) => -i)).filter(isCorrelated), []);
    const siblings = [int('s=a', (i) => i % 2), int('s=b', (i) => 1 - i % 2)];
    expectArray(insightsOf(siblings, balanced, {s: ['a', 'b']}).filter(isCorrelated), []);
    expect(insightsOf(siblings, balanced).find(isCorrelated)?.text, 's=a and s=b are highly correlated (-1.000).');
    expect(insightsOf([...siblings, float('u', (i) => 2 * (i % 2))], balanced, {s: ['a', 'b']}).find(isCorrelated)
      ?.text, '2 pairs of features are highly correlated; the strongest is s = a and u (1.000).');
    const unique = insightsOf([z, text('f', (i) => `v${Math.min(i, 8)}`)], balanced);
    const uniqueInsight = unique.find((i) =>
      i.text === 'f has a different value in almost every row (9 values in 10 rows), like an id.');
    expect(`${uniqueInsight?.term} ${uniqueInsight?.detail}`, 'uniqueValues undefined');
    expectArray(insightsOf([z], text('t', (i) => `v${Math.min(i, 8)}`)).filter((i) => i.term === 'uniqueValues'),
      []);
    expectArray(insightsOf([x, z], balanced), []);
  });

  test('dataInsights: a constant column is never paired', async () => {
    const rows = 10;
    const float = (name: string, value: (i: number) => number) =>
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, name, valuesOf(rows, value));
    const constant = float('c', () => 1);
    const target = DG.Column.fromList(DG.COLUMN_TYPE.STRING, 't',
      Array.from({length: rows}, (_, i) => i % 2 === 0 ? 'a' : 'b'));
    const correlated = (columns: DG.Column[]) => dataInsights({features: columns, columns, target})
      .filter((i) => i.term === 'correlatedFeatures').map((i) => i.text);
    expectArray(correlated([constant, float('x', (i) => i)]), []);
    expectArray(correlated([constant, float('x', (i) => i), float('y', (i) => 2 * i)]),
      ['x and y are highly correlated (1.000).']);
  });

  test('checkSelection gives the data insights of iris', async () => {
    const iris = await openIris();
    const check = await checkSelection(selectionOf(columnsOf(iris, MEASUREMENTS), iris.getCol('Species')),
      [xgboost()]);
    const r = fixed(roundTo3(DG.Stats.fromColumn(iris.getCol('Petal.Length')).corr(iris.getCol('Petal.Width'))));
    expect(check.insights.find((i) => i.term === 'correlatedFeatures')?.text,
      `Petal.Length and Petal.Width are highly correlated (${r}).`, JSON.stringify(check.insights));
    const failed = await checkSelection(selectionOf([], iris.getCol('Species')), [xgboost()]);
    expectArray(failed.insights, []);
  }, {timeout: TIMEOUT});

  test('checkSelection checks the features before one-hot encoding and skips the one-hot siblings', async () => {
    const rows = 20;
    const text = (name: string, value: (i: number) => string) =>
      DG.Column.fromList(DG.COLUMN_TYPE.STRING, name, Array.from({length: rows}, (_, i) => value(i)));
    const features = [text('g', (i) => i % 2 === 0 ? 'a' : 'b'), text('f', (i) => i < 2 ? 'c' : 'd'),
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x', valuesOf(rows, (i) => i))];
    const check = await checkSelection({...selectionOf(features, text('t', (i) => i < 10 ? 'p' : 'q')),
      steps: ONE_HOT_STEPS}, [xgboost()]);
    expect(check.insights.some((i) => i.text.includes('categories of')), false,
      JSON.stringify(check.insights));
    expect(check.insights.some((i) => i.term === 'correlatedFeatures'), false, JSON.stringify(check.insights));
  }, {timeout: TIMEOUT});

  test('resultInsights: a classifier\'s class balance, a regressor\'s residuals and statistics',
    async () => {
      const rows = 20;
      const labels = (value: (i: number) => string) =>
        DG.Column.fromList(DG.COLUMN_TYPE.STRING, 'c', Array.from({length: rows}, (_, i) => value(i)));
      const classes = labels((i) => i % 2 === 0 ? 'a' : 'b');
      const insightsOfClasses = (values: MetricValues, positiveClass?: string, rows: PredictedRows = 'training') =>
        resultInsights({values, target: classes, prediction: classes, positiveClass, rows, targetName: 'c'});
      const texts = (values: MetricValues, positiveClass?: string, rows: PredictedRows = 'training') =>
        insightsOfClasses(values, positiveClass, rows).map((i) => i.text);
      expectArray(texts({accuracy: 0.1}), []);
      expectArray(texts({sensitivity: 0.9, specificity: 0.3}, 'a'),
        ['Recognizes 90% of \'a\' but only 30% of \'b\' on new data.']);
      expectArray(texts({sensitivity: 0.3, specificity: 0.9}, 'a'),
        ['Recognizes 90% of \'b\' but only 30% of \'a\' on new data.']);
      expectArray(texts({sensitivity: 0.3, specificity: 0.9}, 'a', 'evaluation'),
        ['Recognizes 90% of \'b\' but only 30% of \'a\' on the evaluated data.']);
      const [train] = insightsOfClasses({sensitivity: 0.9, specificity: 0.3}, 'a');
      expect(`${train.detail}|${train.panel}`, 'Recall, the share of a class predicted correctly: \'a\' 0.900, \'b\' ' +
        '0.300.|metrics');
      expect(insightsOfClasses({sensitivity: 0.9, specificity: 0.3}, 'a', 'evaluation')[0].panel, 'confusions');
      expectArray(texts({sensitivity: 0.005, specificity: 0.9}, 'a'),
        ['Recognizes 90% of \'b\' but under 1% of \'a\' on new data.']);
      expectArray(texts({accuracy: 1, sensitivity: 1, specificity: 1}, 'a'), []);

      const target = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', valuesOf(rows, (i) => i));
      const predicted = (value: (i: number) => number) =>
        DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'p', valuesOf(rows, value));
      const near = (i: number) => i + (i % 2 === 0 ? 0.1 : -0.1);
      const insightsOf = (prediction: DG.Column, rows: PredictedRows = 'training') =>
        resultInsights({values: {}, target, prediction, rows, targetName: 'y'});
      const regression = (prediction: DG.Column, rows: PredictedRows = 'training') =>
        insightsOf(prediction, rows).map((i) => i.text);
      const tails = (prediction: DG.Column, rows: PredictedRows = 'training') =>
        insightsOf(prediction, rows).filter((i) => i.panel === 'residuals').map((i) => i.text);
      const high = 'Predicts far too high for some rows of its training data: up to 95.000 above the actual y.';
      const low = 'Predicts far too low for some rows of its training data: up to 105.000 below the actual y.';
      expectArray(tails(predicted((i) => i === 5 ? 100 : near(i))), [high]);
      expectArray(tails(predicted((i) => i === 5 ? -100 : near(i))), [low]);
      expectArray(regression(predicted((i) => i === 5 ? 100 : i === 7 ? -98 : near(i))), [high, low]);
      expectArray(tails(predicted((i) => i === 5 ? 100 : near(i)), 'evaluation'),
        ['Predicts far too high for some rows of the evaluated data: up to 95.000 above the actual y.']);
      const [tail] = insightsOf(predicted((i) => i === 5 ? 100 : near(i)));
      expect(`${tail.term} ${tail.panel} ${tail.detail?.endsWith('; the largest is 95.000.\nAn error is the ' +
        'predicted minus the actual value.')}`, 'undefined residuals true', tail.detail);
      const shifted = insightsOf(predicted((i) => i + 2));
      expectArray(shifted.map((i) => i.text),
        ['Its predictions for its training data are on average 2.000 higher than the actual y.']);
      expect(`${shifted[0].panel} ${shifted[0].detail?.startsWith('Mean: predicted 11.500, actual 9.500.\nMedian: ' +
        'predicted ')}`, 'statistics true', shifted[0].detail);
      expectArray(regression(predicted((i) => i - 2), 'evaluation'),
        ['Its predictions for the evaluated data are on average 2.000 lower than the actual y.']);
      expectArray(regression(predicted((i) => i + 1)), []);
      expectArray(regression(target), []);
    });

  test('qualityInsights: the items of every state and rule', async () => {
    const regression = {metric: 'r2' as const, dummy: 0, dummyTrain: 0};
    const naive = 'Always answering the same class gets 0.500, a perfect model 1.000.';
    const naive333 = 'Always answering the same class gets 0.333, a perfect model 1.000.';
    const average = 'Always predicting the average gets 0.000, a perfect model 1.000.';
    const newData = 'New data: the validation rows, predicted by a model trained without them.';
    const scale = (train: string, evaluated: string, kept: number, split = 'validation', isRegression = false,
      corrected = '') => `On a scale from ${isRegression ? 'always predicting the average' : 'always answering the ' +
      'same class'} (0) to a perfect model (1): train ${train}, ${split} ${evaluated}${corrected}, that is ${kept}% ` +
      'of the train value.';
    const allowance = 'Find or Tune chose it as the best of several models, so this value may be too high.\nQuality ' +
      'counts it as 0.809 (0.041 less).';
    const level85 = 'Gets on average 85% of each class right on new data.|Balanced accuracy 0.850 on the validation ' +
      `rows.\n${naive}\n${newData}`;
    const sameFit = 'Does about as well on new data as on its training data.|Balanced accuracy: train 0.900, ' +
      'validation 0.850.';
    const slightly = 'Does slightly worse on new data than on its training data.|';
    const improve = 'Add features that tell more about RACE, or click Find to try other methods.|';
    const toImprove = 'To improve it, click Find to try other methods, or add features that tell more about RACE.|';
    const noSignal = 'Could not use these features to predict RACE.|';
    const typicalError = 'Is off by 4.100 on average on new data.|MAE 4.100 on the validation rows, in the units of ' +
      'RACE.\nAlways predicting the average: 9.800.';
    const duplicates = 'Check that no feature is a copy of RACE or known only after it, and that the table has no ' +
      'repeated rows.|';
    const moreRows = 'Add rows to the table; after Hold-out, set Scheme to K-fold.|';
    const iris = 'Measured on new data of only 30 rows, 10 in the smallest class: too few to rate its ' +
      'quality.|Validation rows of each class: 10 \'setosa\', 10 \'versicolor\', 10 \'virginica\'.\nA Quality needs ' +
      'Balanced accuracy known within ± 0.133; here it is ± 0.179.';
    const tune = 'Click Tune to search for better settings.|';
    const tuneRows = 'Click Tune to search for better settings, or add rows to the table.|';
    const proxyLines = (skill: string) => `On the training rows it reaches ${skill} on a scale from always ` +
      'predicting the average (0) to an exact prediction (1).\nSuch a column is often a copy of RACE or known only ' +
      'after it.';
    const r2Few = 'Measured on new data of only 30 rows: too few to rate its quality.|A Quality needs R2 known ' +
      'within ± ' +
      '0.200; here it is ± 0.275.';
    const cases: [Quality, string[]][] = [
      [qualityWith({state: 'reliable', rule: 'high'}), [level85, sameFit]],
      [qualityWith({state: 'reliable', rule: 'high', gap: 0.099}), [level85, sameFit]],
      [qualityWith({state: 'reliable', rule: 'high', gap: 0.109}), [level85, `${slightly}Balanced accuracy: train ` +
        `0.900, validation 0.850.\n${scale('0.800', '0.700', 89)}`]],
      [qualityWith({state: 'reliable', rule: 'high', ...regression, evaluated: 0.72, train: 0.75,
        mae: {model: 4.1, dummy: 9.8}}), ['Explains 72% of the variation of RACE on new data.|R2 0.720 on the ' +
        `validation rows.\n${average}\n${newData}`, 'Does about as well on new data as on its training data.|R2: ' +
        'train 0.750, validation 0.720.', typicalError]],
      [qualityWith({state: 'reliable', rule: 'high', ...regression, evaluated: 0.72, train: 0.9, gap: 0.2,
        mae: {model: 4.1, dummy: 9.8}}), ['Explains 72% of the variation of RACE on new data.|R2 0.720 on the ' +
        `validation rows.\n${average}\n${newData}`, 'Does worse on new data than on its training data, but still ' +
        `well.|R2: train 0.900, validation 0.720.\n${scale('0.900', '0.720', 80, 'validation', true)}`,
      typicalError]],
      [qualityWith({state: 'decent', rule: 'level', dummy: 0.333, allowance: 0.061}), ['Gets on average 85% of each ' +
        `class right on new data.|Balanced accuracy 0.850 on the validation rows.\n${allowance}\n${naive333}\n` +
        newData, toImprove]],
      [qualityWith({state: 'decent', rule: 'level', dummy: 0.333, allowance: 0.061, isTestTooSmall: true,
        testRows: 100}), ['Gets on average 85% of each class right on new data.|Balanced accuracy 0.850 on the ' +
        'validation rows.\nThe 100 test rows are too few for a reliable measurement, so the validation rows are ' +
        `used.\n${allowance}\n${naive333}\n${newData}`, toImprove]],
      [qualityWith({state: 'decent', rule: 'level', isTestTooSmall: true, testRows: 100}), ['Gets on average 85% of ' +
        'each class right on new data.|Balanced accuracy 0.850 on the validation rows.\nThe 100 test rows are too ' +
        `few for a reliable measurement, so the validation rows are used.\n${naive}\n${newData}`, toImprove]],
      [qualityWith({state: 'decent', rule: 'level', isTestTooSmall: true}), ['Gets on average 85% of each class ' +
        'right on new data.|Balanced accuracy 0.850 on the validation rows.\nThe test rows are too few for a ' +
        `reliable measurement, so the validation rows are used.\n${naive}\n${newData}`, toImprove]],
      [qualityWith({state: 'decent', rule: 'level'}), [level85, toImprove]],
      [qualityWith({state: 'decent', rule: 'level', gap: 0.15}), [level85, `${slightly}Balanced accuracy: train ` +
        `0.900, validation 0.850.\n${scale('0.800', '0.700', 85)}`, toImprove]],
      [qualityWith({state: 'decent', rule: 'level', ...regression, evaluated: 0.45, train: 0.5}), ['Explains 45% of ' +
        `the variation of RACE on new data.|R2 0.450 on the validation rows.\n${average}\n${newData}`, toImprove]],
      [qualityWith({state: 'overtrained', rule: 'moderateGap', gap: 0.3}), [level85, 'Does clearly worse on new data ' +
        'than on its training data: it is overtrained.|Balanced accuracy: train 0.900, validation ' +
        `0.850.\n${scale('0.800', '0.700', 70)}`, tune]],
      [qualityWith({state: 'overtrained', rule: 'moderateGap', gap: 0.3, ...regression}), ['Explains 85% of the ' +
        `variation of RACE on new data.|R2 0.850 on the validation rows.\n${average}\n${newData}`, 'Does clearly ' +
        'worse on new data than on its training data: it is overtrained.|R2: train 0.900, validation 0.850.\n' +
        scale('0.900', '0.850', 70, 'validation', true), tune]],
      [qualityWith({state: 'overtrained', rule: 'moderateGap', gap: 0.3, dummy: 0.333, dummyTrain: 0.333,
        allowance: 0.061}), ['Gets on average 85% of each class right on new data.|Balanced accuracy 0.850 on the ' +
        `validation rows.\n${allowance}\n${naive333}\n${newData}`, 'Does clearly worse on new data than on its ' +
        'training data: it is overtrained.|Balanced accuracy: train 0.900, validation 0.850.\n' +
        scale('0.850', '0.714', 70, 'validation', false, ' after the correction for Find or Tune'), tune]],
      [qualityWith({state: 'unreliable', rule: 'largeGap', gap: 0.5, split: 'test'}), ['Gets on average only 85% of ' +
        `each class right on new data.|Balanced accuracy 0.850 on the test rows.\n${naive}\nNew data: the test ` +
        'rows, held out before Find or Tune ran.', 'Does far worse on new data than on its training data: it is too ' +
        'overtrained to rely on.|Balanced accuracy: train 0.900, test 0.850.\n' +
        scale('0.800', '0.700', 50, 'test'), tuneRows]],
      [qualityWith({state: 'unreliable', rule: 'largeGap', gap: 0.6, ...regression}), ['Explains only 85% of the ' +
        `variation of RACE on new data.|R2 0.850 on the validation rows.\n${average}\n${newData}`, 'Does far worse ' +
        'on new data than on its training data: it is too overtrained to rely on.|R2: train 0.900, validation ' +
        `0.850.\n${scale('0.900', '0.850', 40, 'validation', true)}`, tuneRows]],
      [qualityWith({state: 'weak', rule: 'lowTrain', train: 0.6}), ['Even on its training data gets on average only ' +
        `60% of each class right.|Balanced accuracy 0.600 on the training rows.\n${naive}`, improve]],
      [qualityWith({state: 'weak', rule: 'lowTrain', ...regression, train: 0.25}), ['Even on its training data ' +
        `explains only 25% of the variation of RACE.|R2 0.250 on the training rows.\n${average}`, improve]],
      [qualityWith({state: 'weak', rule: 'lowTrain', ...regression, train: -0.05}), ['Even on its training data ' +
        `predicts RACE worse than always predicting its average.|R2 -0.050 on the training rows.\n${average}`,
      improve]],
      [qualityWith({state: 'weak', rule: 'lowLevel', evaluated: 0.6}), ['Gets on average only 60% of each class ' +
        `right on new data.|Balanced accuracy 0.600 on the validation rows.\n${naive}\n${newData}`, improve]],
      [qualityWith({state: 'weak', rule: 'lowLevel', ...regression, evaluated: 0.2}), ['Explains only 20% of the ' +
        `variation of RACE on new data.|R2 0.200 on the validation rows.\n${average}\n${newData}`, improve]],
      [qualityWith({state: 'weak', rule: 'lowLevel', ...regression, evaluated: 0.005}), ['Explains under 1% of the ' +
        `variation of RACE on new data.|R2 0.005 on the validation rows.\n${average}\n${newData}`, improve]],
      [qualityWith({state: 'weak', rule: 'lowLevel', ...regression, evaluated: -0.2}), ['Predicts RACE worse than ' +
        `always predicting its average on new data.|R2 -0.200 on the validation rows.\n${average}\n${newData}`,
      improve]],
      [qualityWith({state: 'ineffective', rule: 'noGain', evaluated: 0.252, dummy: 0.25, majorityClass: 'Caucasian',
        accuracy: {model: 0.9, dummy: 0.9}}), ['Gets on average only 25% of each class right on new data: no more ' +
        'than always answering \'Caucasian\' (25%).|Balanced accuracy 0.252 on the validation rows.\nAlways ' +
        'answering \'Caucasian\' gets 0.250, a perfect model 1.000.\nAccuracy 0.900; always answering \'Caucasian\' ' +
        'gets 0.900.', noSignal, improve]],
      [qualityWith({state: 'ineffective', rule: 'noGain', evaluated: 0.252, dummy: 0.25, skill: 0.003}),
        ['Gets on average only 25% of each class right on new data: no more than always answering the same class ' +
        '(25%).|Balanced accuracy 0.252 on the validation rows.\nAlways answering the same class gets 0.250, a ' +
        'perfect model 1.000.', noSignal, improve]],
      [qualityWith({state: 'ineffective', rule: 'noGain', evaluated: 0.252, dummy: 0.25, skill: 0.003,
        accuracy: {model: 0.9, dummy: 0.9}}), ['Gets on average only 25% of each class right on new data: no more ' +
        'than always answering the same class (25%).|Balanced accuracy 0.252 on the validation rows.\nAlways ' +
        'answering the same class gets 0.250, a perfect model 1.000.\nAccuracy 0.900; always answering the largest ' +
        'class gets 0.900.', noSignal, improve]],
      [qualityWith({state: 'ineffective', rule: 'noGain', evaluated: 0.6, skill: 0.2, halfWidth: 0.25}), ['Gets on ' +
        'average 60% of each class right on new data: this may be no more than always answering the same class ' +
        '(50%), within the error of the measurement.|Balanced accuracy 0.600 on the validation rows.\n' +
        `${naive}\nThe measurement may be off by up to 0.125.`, noSignal, improve]],
      [qualityWith({state: 'ineffective', rule: 'noGain', dummy: 0.333, allowance: 0.061}), ['Gets on average only ' +
        '85% of each class right on new data: little more than always answering the same class (33%).|Balanced ' +
        `accuracy 0.850 on the validation rows.\n${allowance}\n${naive333}`, noSignal, improve]],
      [qualityWith({state: 'ineffective', rule: 'noGain', ...regression, evaluated: 0.05}),
        ['Explains only 5% of the ' +
        'variation of RACE on new data: little more than always predicting the average.|R2 0.050 on the validation ' +
        `rows.\n${average}`, noSignal, improve]],
      [qualityWith({state: 'ineffective', rule: 'noGain', ...regression, evaluated: 0}), ['Predicts RACE no better ' +
        `than always predicting its average on new data.|R2 0.000 on the validation rows.\n${average}`, noSignal,
      improve]],
      [qualityWith({state: 'ineffective', rule: 'noGain', ...regression, evaluated: -0.1}), ['Predicts RACE worse ' +
        `than always predicting its average on new data.|R2 -0.100 on the validation rows.\n${average}`, noSignal,
      improve]],
      [qualityWith({state: 'ineffective', rule: 'noGain', ...regression, evaluated: 0.15, skill: 0.15}), ['Explains ' +
        '15% of the variation of RACE on new data: this may be no more than always predicting the average, within ' +
        `the error of the measurement.|R2 0.150 on the validation rows.\n${average}`, noSignal, improve]],
      [qualityWith({state: 'suspicious', rule: 'tooGood', evaluated: 1}), ['Makes almost no errors on new ' +
        'data.|Balanced accuracy 1.000 on the validation rows.', duplicates]],
      [qualityWith({state: 'suspicious', rule: 'tooGood', dummy: 0.333, allowance: 0.061, isTestTooSmall: true,
        testRows: 20, evaluated: 1}), ['Makes almost no errors on new data.|Balanced accuracy 1.000 on the ' +
        'validation rows.\nThe 20 test rows are too few for a reliable measurement, so the validation rows are used.',
      duplicates]],
      [qualityWith({state: 'suspicious', rule: 'tooGood', ...regression, evaluated: 1}), ['Predicts RACE almost ' +
        'exactly on new data.|R2 1.000 on the validation rows.', duplicates]],
      [qualityWith({state: 'suspicious', rule: 'proxy', ...regression, evaluated: 0.6, proxy: {feature: 'PL2',
        skill: 1}}), [`'PL2' alone predicts RACE almost exactly.|${proxyLines('1.000')}`, 'Check \'PL2\' for a leak, ' +
        'a column that contains the answer, and remove it from Features if it is one.|A leak can be a copy of RACE, ' +
        'a row number of a table sorted by RACE, or a value recorded after RACE was known.']],
      [qualityWith({state: 'uncertain', rule: 'fewRows', dummy: 0.333, halfWidth: 0.268, rows: 30,
        classRows: {setosa: 10, versicolor: 10, virginica: 10}}), [iris, 'Balanced accuracy 0.850 may be off by up ' +
        'to 0.179.|', moreRows]],
      [qualityWith({state: 'uncertain', rule: 'fewRows', dummy: 0.333, halfWidth: 0.268, rows: 30,
        classRows: {virginica: 10, setosa: 10, versicolor: 10}}), [iris, 'Balanced accuracy 0.850 may be off by up ' +
        'to 0.179.|', moreRows]],
      [qualityWith({state: 'uncertain', rule: 'fewRows', halfWidth: 0.4, rows: 30, isEstimated: true,
        classRows: {a: 9, b: 3, c: 5, d: 7, e: 4, f: 2}}), ['Measured on new data of only 30 rows, 2 in the smallest ' +
        'class: too few to rate its quality.|The five smallest classes: 2 \'f\', 3 \'b\', 4 \'e\', 5 \'c\', 7 ' +
        '\'d\'.\nA Quality needs Balanced accuracy known within ± 0.100; here it is ± 0.200.\nSaved by an older ' +
        'version of Forge: the row counts are estimated.', 'Balanced accuracy 0.850 may be off by up to 0.200.|',
      moreRows]],
      [qualityWith({state: 'uncertain', rule: 'fewRows', halfWidth: Infinity, classRows: {a: 10, b: 10}}),
        ['Measured on new data of only 20 rows, 10 in the smallest class: too few to rate its quality.|Validation ' +
        'rows of each class: 10 \'a\', 10 \'b\'.', 'Balanced accuracy 0.850 may be far off: a class has no ' +
        'validation rows.|', moreRows]],
      [qualityWith({state: 'uncertain', rule: 'fewRows', ...regression, evaluated: 0.8, halfWidth: 0.275, rows: 30}),
        [r2Few, 'R2 0.800 may be off by up to 0.275.|', moreRows]],
      [qualityWith({state: 'uncertain', rule: 'fewRows', ...regression, evaluated: 0.8, halfWidth: 0.275, rows: 30,
        isTestTooSmall: true, testRows: 20}), [`${r2Few}\nThe 20 test rows are too few as well.`,
        'R2 0.800 may be off by up to 0.275.|', moreRows]],
      [qualityWith({state: 'uncertain', rule: 'fewRows', ...regression, evaluated: 0.8, halfWidth: 0.275, rows: 30,
        isTestTooSmall: true}), [`${r2Few}\nThe test rows are too few as well.`,
        'R2 0.800 may be off by up to 0.275.|', moreRows]],
      [qualityWith({state: 'uncertain', rule: 'fewRows', ...regression, evaluated: 0.8, halfWidth: 0.275, rows: 30,
        proxy: {feature: 'id', skill: 0.995}}), [r2Few, 'R2 0.800 may be off by up to 0.275.|', moreRows,
        `'id' alone predicts RACE almost exactly: check it for a leak.|${proxyLines('0.995')}`]],
      [qualityWith({state: 'uncertain', rule: 'rowsUnknown'}), ['Its quality cannot be rated: the saved model does ' +
        'not record how many rows of new data it was measured on.|', 'Train it again to get a Quality.|']],
      [qualityWith({state: 'uncertain', rule: 'notChecked', evaluated: undefined}),
        ['Was not checked on new data: it ' +
        'was measured only on its training data.|', 'Train it again with Scheme set to K-fold or Hold-out.|']],
      [qualityWith({state: 'uncertain', rule: 'constantTarget', ...regression}),
        ['RACE has one value in all rows, so there is nothing to predict.|']],
    ];
    for (const [quality, items] of cases)
      expectArray(itemsOf(quality), items);
    const [reliable] = qualityInsights(qualityWith({state: 'reliable', rule: 'high'}), 'RACE');
    expect(`${reliable.panel} ${reliable.detail}`,
      `undefined Balanced accuracy 0.850 on the validation rows.\n${naive}\n${newData}`);
    expect(qualityInsights(undefined, 'RACE').length, 0);
  });

  test('qualityInsights: the gap item by the 20% border, Reliable and Decent', async () => {
    const gapItem = (fields: Partial<Quality> & Pick<Quality, 'state' | 'rule'>) =>
      qualityInsights(qualityWith(fields), 'y')[1]?.text;
    expect(gapItem({state: 'reliable', rule: 'high', gap: 0.15}),
      'Does slightly worse on new data than on its training data.');
    expect(gapItem({state: 'reliable', rule: 'high', gap: 0.25}),
      'Does worse on new data than on its training data, but still well.');
    expect(gapItem({state: 'decent', rule: 'level', gap: 0.15}),
      'Does slightly worse on new data than on its training data.');
    expect(gapItem({state: 'decent', rule: 'level', gap: 0.25}), 'Does worse on new data than on its training data, ' +
      'but the difference is within the error of the measurement.');
  });

  test('qualityInsights: the advice follows the origin and the scheme', async () => {
    const lastOf = (fields: Partial<Quality> & Pick<Quality, 'state' | 'rule'>, context: InsightContext) =>
      itemsOf(qualityWith(fields), 'y', context).pop();
    const origins: (InsightContext['origin'])[] = ['hand', 'found', 'tuned', undefined];
    const advice = (fields: Partial<Quality> & Pick<Quality, 'state' | 'rule'>) =>
      origins.map((origin) => lastOf(fields, origin === undefined ? {} : {origin}));
    expectArray(advice({state: 'decent', rule: 'level'}), ['To improve it, click Find to try other methods, or add ' +
      'features that tell more about y.|', 'To improve it, add features that tell more about y.|', 'To improve it, ' +
      'click Find to try other methods, or add features that tell more about y.|', 'To improve it, click Find to try ' +
      'other methods, or add features that tell more about y.|']);
    const another = 'Try another Method, or add rows to the table.|';
    const rows = 'Add rows to the table.|';
    expectArray(advice({state: 'overtrained', rule: 'moderateGap', gap: 0.3}),
      ['Click Tune to search for better settings.|', rows, another, 'Click Tune to search for better settings.|']);
    expectArray(advice({state: 'unreliable', rule: 'largeGap', gap: 0.5}), ['Click Tune to search for better ' +
      'settings, or add rows to the table.|', rows, another, 'Click Tune to search for better settings, or add ' +
      'rows to the table.|']);
    const find = 'Add features that tell more about y, or click Find to try other methods.|';
    const found = 'Add features that tell more about y.|';
    expectArray(advice({state: 'weak', rule: 'lowLevel', evaluated: 0.6}), [find, found, find, find]);
    expectArray(advice({state: 'weak', rule: 'lowTrain', train: 0.6}), [find, found, find, find]);
    expectArray(advice({state: 'ineffective', rule: 'noGain', evaluated: 0.52}), [find, found, find, find]);
    const few = {state: 'uncertain', rule: 'fewRows', halfWidth: 0.4, rows: 30} as const;
    expectArray([lastOf(few, {scheme: 'kfold'}), lastOf(few, {scheme: 'holdout'}), lastOf(few, {})],
      ['Add rows to the table.|', 'Set Scheme to K-fold, so that every row is used for validation, or add rows to ' +
      'the table.|', 'Add rows to the table; after Hold-out, set Scheme to K-fold.|']);
  });

  test('qualityInsights: the ranking tip only for Ineffective or Weak with an AUC-ROC skill of 0.4 or more',
    async () => {
      const tip = 'Its probabilities separate the two classes better than its predicted classes do: ';
      const tipOf = (quality: Quality, context: InsightContext = {}) =>
        itemsOf(quality, 'y', context).filter((i) => i.startsWith(tip));
      const noSignal = (quality: Quality, context: InsightContext = {}) =>
        itemsOf(quality, 'y', context).includes('Could not use these features to predict y.|');
      const advice = (quality: Quality, context: InsightContext = {}) => itemsOf(quality, 'y', context)
        .includes('Add features that tell more about y, or click Find to try other methods.|');
      const lines = (auc: string, split = 'validation') => `AUC-ROC ${auc} on the ${split} rows: 0.5 is a random ` +
        'order, 1.000 a perfect one.\nA better Classification threshold can raise Balanced accuracy.';
      const turnOn = 'turn on Predict probability and set Best threshold by to Balanced accuracy.';
      expectArray(tipOf(qualityWith({state: 'weak', rule: 'lowLevel', auc: 0.75})),
        [`${tip}${turnOn}|${lines('0.750')}`]);
      expectArray(tipOf(qualityWith({state: 'ineffective', rule: 'noGain', auc: 0.7, split: 'test'})),
        [`${tip}${turnOn}|${lines('0.700', 'test')}`]);
      expectArray(tipOf(qualityWith({state: 'ineffective', rule: 'noGain', auc: 0.69})), []);
      const ranking = qualityWith({state: 'ineffective', rule: 'noGain', auc: 0.75});
      expectArray(tipOf(ranking, {predictProbability: true}),
        [`${tip}set Best threshold by to Balanced accuracy.|${lines('0.750')}`]);
      expectArray(tipOf(ranking, {predictProbability: true, thresholdMetric: 'f1'}),
        [`${tip}set Best threshold by to Balanced accuracy.|${lines('0.750')}`]);
      const done: InsightContext = {predictProbability: true, thresholdMetric: 'balancedAccuracy'};
      expectArray(tipOf(ranking, done), []);
      expect(`${noSignal(ranking)} ${advice(ranking)}`, 'false false', 'The no-signal item and N2 with the tip');
      expect(`${noSignal(ranking, done)} ${advice(ranking, done)}`, 'true true', 'Both back without the tip');
      expect(noSignal(qualityWith({state: 'ineffective', rule: 'noGain', auc: 0.69})), true,
        'The no-signal item without the tip');
      expect(itemsOf(ranking, 'y').pop()?.startsWith(tip), true, 'The tip last');
      expect(tipOf(qualityWith({state: 'weak', rule: 'lowTrain'})).length, 0, 'A tip without an AUC-ROC');
      expect(tipOf(qualityWith({state: 'reliable', rule: 'high', auc: 0.95})).length, 0, 'A tip for a reliable model');
    });

  test('insightContextOf: the origin from the search, the scheme and the threshold', async () => {
    const search = (mode: 'best' | 'tune'): SearchRecord => ({mode, metric: 'balancedAccuracy', maxTrials: 3, seed: 1,
      trials: 3, completed: 3, pruned: 0, failed: 0, elapsedMs: 1, stopped: 'trials', leaders: []});
    expect(insightContextOf({}).origin, 'hand');
    expect(insightContextOf({search: search('best')}).origin, 'found');
    expect(insightContextOf({search: search('tune')}).origin, 'tuned');
    const context = insightContextOf({splitting: {scheme: 'holdout', trainFraction: 0.8}, predictProbability: true,
      thresholdMetric: 'balancedAccuracy'});
    expect(`${context.scheme} ${context.predictProbability} ${context.thresholdMetric}`,
      'holdout true balancedAccuracy');
  });

  test('evaluatedLine: Balanced accuracy with 1/K, R2, the value at training', async () => {
    const target = DG.Column.fromStrings('t', ['a', 'b', 'c', 'a']);
    const lineOf = (values: MetricValues, column: DG.Column) => {
      const line = evaluatedLine(values, column);
      return `${line?.text}|${line?.detail}|${line?.panel}`;
    };
    expect(lineOf({balancedAccuracy: 0.9, accuracy: 0.8}, target), 'Gets on average 90% of each class right on the ' +
      'evaluated data.|Balanced accuracy 0.900 on the evaluated rows.\nAlways answering the same class gets 0.333, a ' +
      'perfect model 1.000.|undefined');
    const y = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', [1, 2]);
    expect(lineOf({r2: 0.5}, y), 'Explains 50% of the variation of y on the evaluated data.|R2 0.500 on the ' +
      'evaluated rows.\nAlways predicting the average gets 0.000, a perfect model 1.000.|undefined');
    expect(evaluatedLine({r2: -0.2}, y)?.text,
      'Predicts y worse than always predicting its average on the evaluated data.');
    const trained = qualityWith({state: 'reliable', rule: 'high', metric: 'r2', evaluated: 0.72, dummy: 0,
      dummyTrain: 0});
    expect(evaluatedLine({r2: 0.5}, y, trained, 'WEIGHT')?.detail, 'R2 0.500 on the evaluated rows.\nAt training: ' +
      '0.720 on the validation rows.\nAlways predicting the average gets 0.000, a perfect model 1.000.');
    expect(evaluatedLine({r2: 0.5}, y, trained, 'WEIGHT')?.text,
      'Explains 50% of the variation of WEIGHT on the evaluated data.');
    expect(evaluatedLine({balancedAccuracy: 0.9}, target, trained)?.detail?.includes('At training'), false,
      'No value at training for another metric');
    expect(evaluatedLine({accuracy: 0.8}, target) === undefined, true, 'A line without either metric');
  });

  test('evaluationInsights: the stored quality first, named by the model\'s target, then the evaluated line',
    async () => {
      const renamed = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'renamed', [1, 2, 3, 4]);
      const quality = qualityWith({state: 'uncertain', rule: 'constantTarget', metric: 'r2', dummy: 1, dummyTrain: 1});
      const texts = evaluationInsights({values: {r2: 0.5}, target: renamed, prediction: renamed, rows: 'evaluation',
        targetName: 'y'}, quality, 'y').map((i) => i.text);
      expectArray(texts.slice(0, 2), ['y has one value in all rows, so there is nothing to predict.',
        'Explains 50% of the variation of y on the evaluated data.']);
    });

  test('storedQualityOf recovers the evaluated rows of a stored row', async () => {
    const metrics = {train: {r2: 0.8}, validation: {r2: 0.75}};
    const kFold = storedQualityOf({metrics, row_count: 1000, splitting: {scheme: 'kfold', folds: 5}});
    expect(`${kFold?.rows} ${kFold?.isEstimated} ${kFold?.state}`, '1000 true reliable');
    const holdOut = storedQualityOf({metrics, row_count: 150, splitting: {scheme: 'holdout', trainFraction: 0.8}});
    expect(holdOut?.rows, 30);
    const search = {mode: 'tune', metric: 'r2', maxTrials: 10, seed: 1, trials: 1, completed: 1, pruned: 0, failed: 0,
      elapsedMs: 1, stopped: 'trials', holdOut: {rows: 120, fraction: 0.2}, leaders: []};
    const tested = storedQualityOf({metrics: {...metrics, test: {r2: 0.7}}, row_count: 600, search,
      splitting: {scheme: 'kfold', folds: 5}});
    expect(`${tested?.split} ${tested?.rows} ${tested?.allowance}`, 'test 120 undefined');
    const searched = {...search, completed: 5, holdOut: {rows: 30, fraction: 0.1}};
    const fewTest = storedQualityOf({metrics: {...metrics, test: {r2: 0.7}}, row_count: 300, search: searched,
      splitting: {scheme: 'kfold', folds: 5}});
    expect(`${fewTest?.split} ${fewTest?.rows} ${fewTest?.testRows} ${fewTest?.isTestTooSmall} ${fewTest?.allowance}`,
      'validation 300 30 true 0.044', 'Too few test rows, the search allowance from search.completed');
    expect(storedQualityOf({metrics: {train: {r2: 0.8}, validation: {r2: 0.75}}, splitting: {scheme: 'none'}})?.rows ===
      undefined, true, 'Rows of a split without a scheme');
    expect(storedQualityOf({}) === undefined, true, 'A quality without metrics');
  });

  test('trainModel keeps the prediction of the training rows; prepareTraining the kept rows', async () => {
    const iris = await openIris();
    const result = await trainModel(await requestOf(columnsOf(iris, MEASUREMENTS), iris.getCol('Species')));
    expect(result.prediction.length, 150);
    const labels = trainPredictionOf(result);
    expect(labels === result.prediction && labels.type === DG.COLUMN_TYPE.STRING, true, labels.type);
    const {metrics} = result;
    expectFloat(metrics.dummy?.train.balancedAccuracy ?? NaN, 1 / 3, 1e-9, 'the train dummy');
    expectFloat(metrics.dummy?.validation.balancedAccuracy ?? NaN, 1 / 3, 1e-9, 'the validation dummy');
    expect(metrics.rows?.validation, 150);
    expectArray(Object.values(metrics.classRows?.validation ?? {}), [50, 50, 50]);
    expect(classesOf(iris.getCol('Species')).includes(metrics.majorityClass ?? ''), true, metrics.majorityClass);
    expect(metrics.baseline === undefined, true, 'A baseline was written');
    const read = metricsRecordOf(JSON.parse(JSON.stringify(metrics)));
    expect(`${read?.dummy?.validation.balancedAccuracy} ${read?.rows?.validation} ${read?.majorityClass}`,
      `${metrics.dummy?.validation.balancedAccuracy} 150 ${metrics.majorityClass}`, 'The facts read back');
    expect(metrics.r2Se === undefined, true, 'A classifier stored the standard error of R2');
    const regressor = await trainModel(await requestOf(columnsOf(iris, ['Sepal.Length', 'Sepal.Width', 'Petal.Width']),
      iris.getCol('Petal.Length')));
    const se = regressor.metrics.r2Se?.validation ?? NaN;
    expect(se > 0 && regressor.metrics.r2Se?.test === undefined, true, JSON.stringify(regressor.metrics.r2Se));

    const twoSpecies = await twoSpeciesIris();
    const probability = await trainModel(await requestOf(columnsOf(twoSpecies, MEASUREMENTS),
      twoSpecies.getCol('Species'), PREDICT_PROBABILITY));
    expectFloat(probability.metrics.dummy?.validation.balancedAccuracy ?? NaN, 0.5, 1e-9, 'a re-cut keeps the dummy');
    expect(probability.metrics.rows?.validation, 100, 'a re-cut keeps the rows');
    expect(probability.probabilities !== undefined, true, 'The probability model kept no probabilities');
    expect(trainPredictionOf(probability).toList().every((v) => v === 'versicolor' || v === 'virginica'), true,
      trainPredictionOf(probability).categories.join());
    expectArray(trainPredictionOf(probability).categories, ['versicolor', 'virginica']);

    expect((await requestOf(columnsOf(iris, MEASUREMENTS), iris.getCol('Species'))).keptRows === null, true,
      'Rows were skipped without a missing value');
    iris.getCol('Sepal.Width').set(3, null);
    const skipped = await requestOf(columnsOf(iris, MEASUREMENTS), iris.getCol('Species'));
    expect(skipped.keptRows?.trueCount, 149);
    expect(skipped.keptRows?.get(3), false);
  }, {timeout: TIMEOUT});

  test('trainModel measures AUC-ROC from the class probabilities: three classes macro, two classes the positive class',
    async () => {
      const iris = await openIris();
      const species = iris.getCol('Species');
      const result = await trainModel(await requestOf(columnsOf(iris, MEASUREMENTS), species));
      const probabilities = result.probabilities;
      expectArray(probabilities?.classes ?? [], ['setosa', 'versicolor', 'virginica']);
      for (const col of probabilities?.columns ?? [])
        expect(`${col.type} ${col.length}`, `${DG.COLUMN_TYPE.FLOAT} 150`, col.name);
      for (const split of ['train', 'validation'] as const) {
        const auc = result.metrics[split].auc ?? NaN;
        expect(auc > 0.5 && auc <= 1, true, `${split} AUC-ROC ${auc}`);
      }
      expectFloat(result.metrics.train.auc ?? NaN, aucOfProbabilities(species, probabilities!) ?? NaN, 1e-9);
      expect(result.task, 'classification');
      expect(result.outOfFold.probabilities !== undefined, true, 'No out-of-fold probabilities');
      const {logLoss, brier} = probabilityMetrics(species, probabilities!);
      expectFloat(result.metrics.train.logLoss ?? NaN, logLoss ?? NaN, 1e-9);
      expectFloat(result.metrics.train.brier ?? NaN, brier ?? NaN, 1e-9);
      expect(typeof result.metrics.train.mcc, 'number');
      for (const id of ['balancedAccuracy', 'averagePrecision'] as const) {
        const value = result.metrics.validation[id] ?? NaN;
        expect(value > 0 && value <= 1, true, `validation ${id} ${value}`);
      }
      expectArray(result.metrics.classes?.map((c) => c.label) ?? [], ['setosa', 'versicolor', 'virginica']);
      for (const c of result.metrics.classes ?? [])
        expect(`${c.rows} ${typeof c.train.auc} ${typeof c.validation.sensitivity}`, '50 number number', c.label);
      expect(result.curves === undefined, true, 'Three classes have curves');

      const twoSpecies = await twoSpeciesIris();
      const two = twoSpecies.getCol('Species');
      const binary = await trainModel(await requestOf(columnsOf(twoSpecies, MEASUREMENTS), two));
      expect(binary.metrics.positiveClass, 'versicolor');
      const positive = probabilityOf(binary.probabilities!, 'versicolor')!;
      expectFloat(binary.metrics.train.auc ?? NaN, aucOf(two, positive, 'versicolor') ?? NaN, 1e-9);
      const {roc, pr} = binary.curves!;
      expectArray([roc.threshold[0], roc.fpr.length, pr.threshold[pr.threshold.length - 1],
        pr.recall[pr.recall.length - 1]], [Infinity, roc.tpr.length, Infinity, 0]);
    }, {timeout: ENGINE_TIMEOUT});

  test('a regression gets no probability metrics', async () => {
    const iris = await openIris();
    const regression = await trainModel(await requestOf(columnsOf(iris, ['Sepal.Length', 'Sepal.Width']),
      iris.getCol('Petal.Length')));
    expect(regression.probabilities === undefined && regression.outOfFold.probabilities === undefined, true,
      'A regression has class probabilities');
    for (const values of [regression.metrics.train, regression.metrics.validation]) {
      for (const id of ['auc', 'logLoss', 'brier', 'mcc'] as const)
        expect(values[id] === undefined, true, `A regression has ${id}`);
    }
    expect(regression.curves === undefined, true, 'A regression has curves');

    const twoSpecies = await twoSpeciesIris();
    const probability = await trainModel(await requestOf(columnsOf(twoSpecies, MEASUREMENTS),
      twoSpecies.getCol('Species'), PREDICT_PROBABILITY));
    expect(probability.probabilities !== undefined && probability.outOfFold.probabilities !== undefined, true,
      'Predict probability has no class probabilities');
    expect(typeof probability.metrics.validation.logLoss, 'number');
    expect(probability.curves !== undefined, true, 'Predict probability has no curves');
  }, {timeout: ENGINE_TIMEOUT});

  test('outOfFoldProbabilities gathers by class name and gives 0 to a class a fold never saw', async () => {
    const floats = (name: string, values: number[]) => DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, name, values);
    const prediction = DG.Column.fromStrings('Prediction', ['a', 'b']);
    const fold0: EnginePrediction = {prediction, probabilities: {classes: ['a', 'b'],
      columns: [floats('proba_a', [0.9, 0.2]), floats('proba_b', [0.1, 0.8])]}};
    const fold1: EnginePrediction = {prediction, probabilities: {classes: ['a', 'b', 'c'],
      columns: [floats('proba_a', [0.5, 0.1]), floats('proba_b', [0.3, 0.2]), floats('proba_c', [0.2, 0.7])]}};
    const fold = [0, 1, 0, 1];
    const position = [0, 0, 1, 1];
    const gathered = outOfFoldProbabilities([fold0, fold1], fold1.probabilities!, fold, position)!;
    expectArray(gathered.columns.map((c) => c.name), ['proba_a', 'proba_b', 'proba_c']);
    const rounded = (col: DG.Column) => col.toList().map((v: number) => Math.round(v * 100) / 100);
    expectArray(rounded(gathered.columns[0]), [0.9, 0.5, 0.2, 0.1]);
    expectArray(rounded(gathered.columns[1]), [0.1, 0.3, 0.8, 0.2]);
    expectArray(rounded(gathered.columns[2]), [0, 0.2, 0, 0.7]);
    expect(outOfFoldProbabilities([fold0, {prediction}], fold0.probabilities!, fold, position) === undefined, true,
      'A fold without probabilities gave probabilities');
  });

  test('a boolean target gets AUC-ROC of its positive class', async () => {
    const demog = await openDemoTable('System:DemoFiles/demog.csv', 'demog');
    const control = demog.getCol('CONTROL');
    const result = await trainModel(await requestOf(columnsOf(demog, ['AGE', 'HEIGHT', 'WEIGHT']), control,
      NO_PREPARATION_STEPS, undefined, {mode: 'keep'}));
    expectArray(result.probabilities?.classes ?? [], ['false', 'true']);
    expect(result.metrics.positiveClass, control.categories[0]);
    expect(probabilityOf(result.probabilities!, result.metrics.positiveClass!) !== undefined, true,
      `No probability column of ${result.metrics.positiveClass}`);
    expect(typeof result.metrics.validation.auc, 'number');
    expectArray(result.metrics.classes?.map((c) => c.label) ?? [], ['false', 'true']);
  }, {timeout: ENGINE_TIMEOUT});

  for (const [name, targets] of SKIP_IMPUTE_TARGETS) {
    test(`${name} trains and applies with missing values under Skip rows and Impute`, async () => {
      const calls: string[] = [];
      const gaps: string[] = [];
      const engine = gapChecked(engineByName(EngineRegistry.discover(), name), calls, gaps);
      for (const targetName of targets) {
        for (const missingValues of [SKIP, IMPUTE]) {
          const iris = await openIris();
          const featureNames = MEASUREMENTS.filter((n) => n !== targetName);
          const features = withGaps(columnsOf(iris, featureNames));
          const expectedRows = missingValues.mode === 'skip' ? 148 : 150;
          const what = `${name}, ${targetName}, ${missingValues.mode}`;

          const request = await prepareTraining(engineSelection(engine, features, iris.getCol(targetName),
            missingValues));
          const result = await trainModel(request);
          expect(result.rowCount, expectedRows, what);
          expect(result.task, targetName === 'Species' ? 'classification' : 'regression', what);
          if (targetName === 'Species') {
            expect(name === 'SVM' ? result.metrics.validation.auc === undefined :
              typeof result.metrics.validation.auc === 'number', true, `${what}: AUC-ROC`);
            if (name === 'SVM') {
              expect(result.metrics.validation.averagePrecision === undefined &&
                typeof result.metrics.validation.mcc === 'number', true, `${what}: average precision or MCC`);
            }
          }

          const prepared = await prepareMissingValues(features, undefined, missingValues);
          const prediction = (await apply(engine, prepared.features, result.blob)).prediction;
          expect(prediction.length, expectedRows, what);
          expect(prediction.stats.missingValueCount, 0, `${what}: empty predictions`);
          expect(features[0].isNone(GAP_ROWS[0]) && features[1].isNone(GAP_ROWS[1]), true,
            `${what}: the gaps were filled in place`);
        }
      }
      // Per target and mode: a train and an apply per fold and for the final model, then the application.
      const runs = 2 * targets.length;
      expect(calls.filter((role) => role === 'train').length, 6 * runs, 'The method was called around the spy');
      expect(calls.filter((role) => role === 'apply').length, 7 * runs, 'The method was called around the spy');
      expectArray(gaps, []);
    }, {timeout: ENGINE_TIMEOUT});
  }

  for (const [name, targets] of KEEP_TARGETS) {
    test(`${name} trains and applies on the rows with missing values under keep`, async () => {
      const calls: string[] = [];
      const gaps: string[] = [];
      const engine = gapChecked(engineByName(EngineRegistry.discover(), name), calls, gaps);
      for (const targetName of targets) {
        const iris = await openIris();
        const features = withGaps(columnsOf(iris, MEASUREMENTS.filter((n) => n !== targetName)));
        const what = `${name}, ${targetName}`;

        const request = await prepareTraining(engineSelection(engine, features, iris.getCol(targetName),
          {mode: 'keep'}));
        expect(request.keptRows === null, true, `${what}: rows were skipped`);
        const result = await trainModel(request);
        expect(result.rowCount, 150, what);
        expect(JSON.stringify(result.options.missingValues), JSON.stringify({mode: 'keep', skippedRows: 0}), what);
        expectArray(result.options.preprocessingInfo, []);
        if (targetName === 'Species') {
          expect(typeof result.metrics.validation.auc, 'number', `${what}: no AUC-ROC`);
          expect(typeof result.metrics.validation.balancedAccuracy, 'number', `${what}: no balanced accuracy`);
          expect(Array.isArray(result.metrics.classes), true, `${what}: no classes`);
        }

        const prediction = (await apply(engine, features, result.blob)).prediction;
        expect(prediction.length, 150, what);
        expect(prediction.stats.missingValueCount, 0, `${what}: empty predictions`);
      }
      expect(gaps.some((g) => g === 'train: Sepal.Length' || g === 'train: Sepal.Width'), true,
        `The gaps did not reach the method: ${gaps.join(', ')}`);
    }, {timeout: ENGINE_TIMEOUT});
  }

  test('an explicit skip or impute is honoured for a method that handles missing values', async () => {
    const calls: string[] = [];
    const gaps: string[] = [];
    const engines = EngineRegistry.discover();
    const xgboost = gapChecked(engineByName(engines, 'XGBoost'), calls, gaps);
    for (const [missingValues, rows] of [[SKIP, 148], [IMPUTE, 150]] as const) {
      const iris = await openIris();
      const features = withGaps(columnsOf(iris, MEASUREMENTS.filter((n) => n !== 'Species')));
      const request = await prepareTraining(engineSelection(xgboost, features, iris.getCol('Species'), missingValues));
      expect((await trainModel(request)).rowCount, rows, missingValues.mode);
    }
    expectArray(gaps, []);

    const iris = await openIris();
    const features = withGaps(columnsOf(iris, MEASUREMENTS.filter((n) => n !== 'Species')));
    const check = await checkSelection(engineSelection(engineByName(engines, 'SVM'), features, iris.getCol('Species'),
      {mode: 'keep'}), engines);
    expect(check.problems.missingValues[0], needsRows('SVM'));
  }, {timeout: ENGINE_TIMEOUT});

  // The Crux metrics (EDA's classificationReport) next to the TS ones.
  test('Crux report parity: the TS metrics equal the report\'s', async () => {
    const twoSpecies = await twoSpeciesIris();
    const binaryRequest = await requestOf(columnsOf(twoSpecies, MEASUREMENTS), twoSpecies.getCol('Species'));
    const binary = await trainModel(binaryRequest);
    const report = (await classificationReport(binaryRequest.target, binary.prediction, binary.metrics.positiveClass,
      binary.probabilities, true))!;
    const train = binary.metrics.train;
    const pairs: [string, number | undefined, number | undefined][] = [['accuracy', report.accuracy, train.accuracy],
      ['precision', report.precision, train.precision], ['recall', report.recall, train.sensitivity],
      ['f1', report.f1, train.f1], ['auc', report.auc, train.auc],
      ['balancedAccuracy', report.balancedAccuracy, train.balancedAccuracy], ['mcc', report.mcc, train.mcc]];
    for (const [id, crux, ts] of pairs)
      expectFloat(crux ?? NaN, ts ?? NaN, 1e-9, id);
    const diagonal = report.confusion.reduce((sum, row, i) => sum + row[i], 0);
    expectFloat(diagonal / report.n, report.accuracy, 1e-9, 'confusion diagonal');

    const iris = await openIris();
    const request = await requestOf(columnsOf(iris, MEASUREMENTS), iris.getCol('Species'));
    const multi = await trainModel(request);
    const multiReport = (await classificationReport(request.target, multi.prediction, undefined, multi.probabilities))!;
    expectFloat(multiReport.f1, multi.metrics.train.f1 ?? NaN, 1e-9, 'macro f1');
    expectFloat(multiReport.auc ?? NaN, multi.metrics.train.auc ?? NaN, 1e-9, 'macro auc');
    expectFloat(multiReport.balancedAccuracy, multi.metrics.train.balancedAccuracy ?? NaN, 1e-9, 'balanced accuracy');
    expectFloat(multiReport.mcc, multi.metrics.train.mcc ?? NaN, 1e-9, 'multiclass mcc');
    const aucs = multiReport.classes.map((c) => c.auc ?? NaN);
    expectFloat(aucs.reduce((s, a) => s + a, 0) / aucs.length, multiReport.auc ?? NaN, 1e-9, 'mean of the class AUCs');
  }, {timeout: ENGINE_TIMEOUT});

  test('a two-class text target with empty values is binary: the positive class\'s AUC-ROC and curves', async () => {
    const twoSpecies = await twoSpeciesIris();
    const species = twoSpecies.getCol('Species');
    species.set(0, null);
    species.set(60, null);
    const request = await requestOf(columnsOf(twoSpecies, MEASUREMENTS), species);
    const result = await trainModel(request);
    expect(result.metrics.positiveClass, 'versicolor');
    expect(result.curves !== undefined, true, 'No curves');
    const positive = probabilityOf(result.probabilities!, 'versicolor')!;
    expectFloat(result.metrics.train.auc ?? NaN, aucOf(request.target, positive, 'versicolor') ?? NaN, 1e-9);
  }, {timeout: ENGINE_TIMEOUT});

  test('recutResult re-cuts the label metrics, keeps AUC-ROC, AP, log loss, Brier and the curves', async () => {
    const twoSpecies = await twoSpeciesIris();
    const probability = await trainModel(await requestOf(columnsOf(twoSpecies, MEASUREMENTS),
      twoSpecies.getCol('Species'), PREDICT_PROBABILITY));
    const recut = recutResult(probability, {predictProbability: true, threshold: 0.9});
    const [before, after] = [probability.metrics.train, recut.metrics.train];
    const isRecut = (['train', 'validation'] as const).some((split) =>
      recut.metrics[split].sensitivity !== probability.metrics[split].sensitivity ||
      recut.metrics[split].specificity !== probability.metrics[split].specificity);
    expect(isRecut, true, 'The threshold changed no label metric');
    expect(after.auc, before.auc);
    expect(after.averagePrecision, before.averagePrecision);
    expect(recut.metrics.validation.auc, probability.metrics.validation.auc);
    expect(recut.metrics.validation.averagePrecision, probability.metrics.validation.averagePrecision);
    for (const split of ['train', 'validation'] as const) {
      for (const id of ['logLoss', 'brier'] as const) {
        const value = probability.metrics[split][id];
        expect(typeof value === 'number' && recut.metrics[split][id] === value, true, `${split} ${id} ${value}`);
      }
    }
    const classes = probability.metrics.classes ?? [];
    expect(classes.some((c) => c.train.auc !== undefined), true, 'No class has AUC-ROC');
    for (const c of classes) {
      const recutClass = recut.metrics.classes?.find((r) => r.label === c.label);
      for (const split of ['train', 'validation'] as const) {
        // expect() would read an undefined expected value as its default, true.
        expect(recutClass?.[split].auc === c[split].auc, true, `${c.label} ${split} AUC-ROC`);
        expect(recutClass?.[split].averagePrecision === c[split].averagePrecision, true,
          `${c.label} ${split} average precision`);
      }
    }
    expect(recut.curves === probability.curves, true, 'The curves were recomputed');
    const {actual, metrics: {positiveClass}} = probability;
    const report = (await classificationReport(actual, trainPredictionOf(recut), positiveClass))!;
    expectFloat(report.balancedAccuracy, after.balancedAccuracy ?? NaN, 1e-9, 'recut balanced accuracy');
    expectFloat(report.mcc, after.mcc ?? NaN, 1e-9, 'recut mcc');
    for (const c of report.classes) {
      const values = recut.metrics.classes?.find((r) => r.label === c.label)?.train;
      const pairs: [string, number | undefined, number | undefined][] = [['precision', c.precision, values?.precision],
        ['recall', c.recall, values?.sensitivity], ['f1', c.f1, values?.f1]];
      for (const [id, crux, ts] of pairs)
        expectFloat(crux ?? NaN, ts ?? NaN, 1e-9, `recut ${c.label} ${id}`);
    }
    const iris = await openIris();
    const regression = await trainModel(await requestOf(columnsOf(iris, ['Sepal.Length', 'Sepal.Width']),
      iris.getCol('Petal.Length')));
    expect(recutResult(regression, {predictProbability: true, threshold: 0.5}) === regression, true,
      'A regression was cut');
  }, {timeout: ENGINE_TIMEOUT});

  // Forge:trainModel: the API training, its checks, its run records and its registration.
  test('runTrainModel with a target only trains as the view would and records an api run', async () => {
    const iris = await apiTable();
    try {
      const result = await runTrainModel({table: iris, target: 'Species', showProgress: false});
      expect(result.method, 'XGBoost');
      expect(result.task, 'classification');
      expectArray(result.features, MEASUREMENTS);
      expect(result.rowCount, 150);
      expect(result.skippedRows, 0);
      expect(typeof result.metrics.validation.accuracy, 'number');
      expect(typeof result.metrics.validation.auc, 'number');
      expect(typeof result.metrics.validation.balancedAccuracy, 'number');
      expect(Array.isArray(result.metrics.classes), true, 'No classes');
      expect(result.modelId === null && result.name === null, true, JSON.stringify(result));
      const runs = await runsOf([iris]);
      expectArray(runs.map((r) => `${r.id} ${r.status} ${r.source} ${r.model_id ?? ''}`),
        [`${result.runId} completed api `]);
      expect(runs[0].seed, result.seed);
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: TIMEOUT});

  test('trainModel returns the quality', async () => {
    const iris = await apiTable();
    try {
      const result = await runTrainModel({table: iris, target: 'Species', showProgress: false});
      expect(result.quality?.state, 'reliable', JSON.stringify(result.quality));
      expect(result.quality?.state, qualityOf(result.metrics)?.state);
      expect(result.quality?.sentence, result.quality?.insights.map((i) => i.text).join(' '));
      expect(result.quality?.sentence.startsWith('Gets '), true, result.quality?.sentence);
      expect(typeof result.quality?.validation === 'number' && result.quality.allowance === null, true,
        JSON.stringify(result.quality));
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: TIMEOUT});

  test('runTrainModel: the validation options and the split seed 42 by default', async () => {
    const iris = await apiTable();
    try {
      const plain = await runTrainModel({table: iris, target: 'Species', showProgress: false});
      expect(plain.seed, 42);
      const held = await runTrainModel({table: iris, target: 'Species', options: {scheme: 'holdout',
        testFraction: 0.3, shuffle: false}, showProgress: false});
      const regression = await runTrainModel({table: iris, target: 'Petal.Length', features: ['Sepal.Length',
        'Sepal.Width'], method: 'Linear Regression', options: {folds: 3, stratified: true}, showProgress: false});
      const runs = await runsOf([iris]);
      const splittingOf = (runId: string) => sortedJson(runs.find((r) => r.id === runId)?.splitting);
      expect(splittingOf(plain.runId), sortedJson({scheme: 'kfold', folds: 5, isStratified: true, isShuffled: true}));
      expect(splittingOf(held.runId), sortedJson({scheme: 'holdout', trainFraction: 0.7, isStratified: true,
        isShuffled: false}));
      expect(splittingOf(regression.runId), sortedJson({scheme: 'kfold', folds: 3, isStratified: false,
        isShuffled: true}));
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: TIMEOUT});

  test('runTrainModel: a regression with the given features, method and settings', async () => {
    const iris = await apiTable();
    try {
      const result = await runTrainModel({table: iris, target: 'Petal.Length', features: ['Sepal.Length',
        'Sepal.Width'], method: 'Linear Regression', hyperparameters: {iterations: 50}, showProgress: false});
      expect(result.task, 'regression');
      expect(result.method, 'Linear Regression');
      expect(typeof result.metrics.validation.r2, 'number');
      const [run] = await runsOf([iris]);
      expect(run.hyperparameters?.iterations, 50);
      expectArray(run.features?.columns?.map((c: {name: string}) => c.name) ?? [], ['Sepal.Length', 'Sepal.Width']);
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: TIMEOUT});

  test('runTrainModel: Predict probability on two classes records the step and the threshold', async () => {
    const iris = await twoSpeciesIris();
    try {
      for (const name of ['threshold', 'cutoff']) {
        const result = await runTrainModel({table: iris, target: 'Species', options: {predictProbability: true,
          [name]: 0.4, seed: 7}, showProgress: false});
        expect(typeof result.metrics.validation.auc, 'number');
        expect(typeof result.metrics.validation.logLoss, 'number');
        expect(result.seed, 7);
        const run = (await runsOf([iris])).find((r) => r.id === result.runId);
        expectArray(run?.options?.postprocessingInfo ?? [], ['class-probabilities']);
        expect(run?.options?.binaryClassificationThreshold, 0.4, name);
        expect(run?.options?.thresholdMetric === undefined, true, `${name} stored a metric`);
      }
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: TIMEOUT});

  test('runTrainModel: without a threshold, Predict probability optimizes it for thresholdMetric', async () => {
    const iris = await twoSpeciesIris();
    const name = `forge-test-api-threshold-${Date.now()}`;
    let modelId: string | null = null;
    try {
      for (const [given, metric] of [[undefined, 'f1'], ['mcc', 'mcc']] as const) {
        const options = {predictProbability: true, seed: 7, ...(given === undefined ? {} : {thresholdMetric: given})};
        const result = await runTrainModel({table: iris, target: 'Species', options, showProgress: false,
          ...(given === undefined ? {name} : {})});
        modelId ??= result.modelId;
        const engine = engineByName(trainingEngines().engines, result.method);
        const request = await prepareTraining({...selectionOf(columnsOf(iris, MEASUREMENTS), iris.getCol('Species'),
          SKIP, engine), seed: 7, steps: {...PREDICT_PROBABILITY, thresholdMetric: metric}});
        const expected = bestThresholdOf(await trainModel(request), metric);
        expect(expected !== undefined, true, `No best ${metric} threshold`);
        const run = (await runsOf([iris])).find((r) => r.id === result.runId);
        expect(run?.options?.binaryClassificationThreshold, expected, metric);
        expect(run?.options?.thresholdMetric, metric);
      }
      const saved = preparationOptionsOf((await forgeDb.models.get(modelId!)).options);
      expect(saved.thresholdMetric, 'f1');
    } finally {
      if (modelId !== null)
        await deleteModel(modelId);
      await deleteRunsOf([iris]);
    }
  }, {timeout: TIMEOUT});

  test('runTrainModel SVM always fits probabilities', async () => {
    const iris = await apiTable();
    try {
      const probability = await runTrainModel({table: iris, target: 'Species', method: 'SVM',
        options: {predictProbability: true}, showProgress: false});
      const plain = await runTrainModel({table: iris, target: 'Species', method: 'SVM', showProgress: false});
      for (const result of [probability, plain]) {
        expect(typeof result.metrics.validation.auc, 'number');
        expect(typeof result.metrics.validation.logLoss, 'number');
      }
      const runs = await runsOf([iris]);
      const settingsOf = (runId: string) => runs.find((r) => r.id === runId)?.hyperparameters;
      expect(settingsOf(probability.runId)?.probability, true);
      expect(settingsOf(plain.runId)?.probability, true);
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: ENGINE_TIMEOUT});

  test('runTrainModel: Impute skips only the rows without a target', async () => {
    const demog = await apiTable('System:DemoFiles/demog.csv');
    const weightGaps = demog.getCol('WEIGHT').stats.missingValueCount;
    try {
      expect(weightGaps > 0 && demog.getCol('HEIGHT').stats.missingValueCount > 0, true, 'demog has no gaps');
      const result = await runTrainModel({table: demog, target: 'WEIGHT', features: ['AGE', 'HEIGHT'],
        options: {missingValues: 'impute', neighbors: 3}, showProgress: false});
      expect(result.skippedRows, weightGaps);
      const [run] = await runsOf([demog]);
      const {mode, neighbors, distance, skippedRows} = run.options?.missingValues ?? {};
      expect(`${mode} ${neighbors} ${distance} ${skippedRows}`, `impute 3 Euclidean ${weightGaps}`);
    } finally {
      await deleteRunsOf([demog]);
    }
  }, {timeout: ENGINE_TIMEOUT});

  test('runTrainModel: missing values are kept by default only for a method that handles them', async () => {
    const iris = await apiTable();
    withGaps(columnsOf(iris, ['Sepal.Length', 'Sepal.Width']));
    try {
      const suggested = await runTrainModel({table: iris, target: 'Species', showProgress: false});
      expect(`${suggested.method} ${suggested.rowCount} ${suggested.skippedRows}`, 'XGBoost 150 0');
      const svm = await runTrainModel({table: iris, target: 'Species', method: 'SVM', showProgress: false});
      expect(`${svm.rowCount} ${svm.skippedRows}`, '148 2');
      await expectExceptionAsync(() => runTrainModel({table: iris, target: 'Species', method: 'SVM',
        options: {missingValues: 'keep'}, showProgress: false}).then(() => {}), failsWith(needsRows('SVM')));
      await expectExceptionAsync(() => runTrainModel({table: iris, target: 'Petal.Length', features: ['Sepal.Length',
        'Sepal.Width'], options: {missingValues: 'keep'}, showProgress: false}).then(() => {}),
      failsWith(needsRows('Linear Regression')));
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: ENGINE_TIMEOUT});

  test('runTrainModel refuses a wrong input in one sentence and records nothing', async () => {
    const iris = await apiTable();
    const {engines} = trainingEngines();
    const xgboostSettings = hyperparametersOf(engineByName(engines, 'XGBoost')).map((p) => p.name).join(', ');
    const refusals: [Partial<TrainModelInput>, string][] = [
      [{target: 'Specie'}, 'The table has no column \'Specie\'.'],
      [{features: ['Sepal.Length', 'a', 'b']}, 'The table has no columns \'a\', \'b\'.'],
      [{method: 'Boost'}, `No method 'Boost' is installed. The methods are: ${engines.map((e) => e.name).join(', ')}.`],
      [{method: 'XGBoost', hyperparameters: {speed: 1}},
        `The method XGBoost has no setting 'speed'. Its settings are: ${xgboostSettings}.`],
      [{method: 'Softmax', hyperparameters: {penalty: 'fast'}}, 'The setting \'penalty\' of Softmax needs a number.'],
      [{hyperparameters: {iterations: 500}}, 'The setting \'iterations\' of XGBoost must be at most 100.'],
      [{options: {cutof: 0.5}}, 'Unknown option \'cutof\'. The options are: missingValues, neighbors, distance, ' +
        'oneHot, skipUniqueCategories, predictProbability, threshold, thresholdMetric, seed, scheme, folds, ' +
        'testFraction, stratified, shuffle, search, task.'],
      [{options: {task: 'classify'}}, 'The option \'task\' needs classification or regression.'],
      [{options: {task: 'regression'}}, 'The task \'regression\' does not fit \'Species\'. \'Species\' holds text ' +
        'or yes/no values, so it can only be classified.'],
      [{target: 'Petal.Length', options: {task: 'classification'}}, 'The task \'classification\' does not fit ' +
        '\'Petal.Length\'. \'Petal.Length\' holds decimal numbers, so it can only be a regression.'],
      [{options: {predictProbability: true, thresholdMetric: 'auc'}}, 'The option \'thresholdMetric\' needs one of: ' +
        'f1, balancedAccuracy, mcc, accuracy.'],
      [{options: {scheme: 'loo'}}, 'The option \'scheme\' needs kfold or holdout.'],
      [{options: {scheme: 'holdout', testFraction: 0.6}}, 'The option \'testFraction\' needs a number from 0.05 to ' +
        '0.5.'],
      [{options: {shuffle: 'no'}}, 'The option \'shuffle\' needs true or false.'],
      [{target: 'Petal.Length', options: {predictProbability: true}}, 'Predict probability needs a classification: ' +
        'a text or boolean target, or an integer target with task classification.'],
      [{method: 'SVM', hyperparameters: {probability: true}}, 'The method SVM has no setting \'probability\'. Its ' +
        'settings are: kernel, cost, gamma, degree, coef0, epsilon, maxIterations.'],
      [{options: {missingValues: 'fill'}}, 'The option \'missingValues\' needs skip, impute, keep ' +
        '(keep: only for a method that handles missing values).'],
      [{name: 'forge-test-api-ref', storage: 'reference'}, 'The table has no known source, so the model cannot ' +
        'keep a reference to it. Use storage none or copy.'],
      [{name: '  '}, 'Enter a name for the model.'],
      [{features: []}, 'Choose at least one feature.'],
    ];
    try {
      const wrong: string[] = [];
      for (const [input, message] of refusals) {
        const error = await runTrainModel({table: iris, target: 'Species', showProgress: false, ...input})
          .then(() => null, (e: unknown) => e);
        if (!(error instanceof ForgeError) || error.message !== message)
          wrong.push(`${JSON.stringify(input)}: ${String(error)}`);
      }
      expectArray(wrong, []);
      expect((await runsOf([iris])).length, 0, 'A refused training was recorded');
    } finally {
      await deleteModelsNamed('forge-test-api-ref');
      await deleteRunsOf([iris]);
    }
  }, {timeout: TIMEOUT});

  test('runTrainModel: a cancel in the task bar records a cancelled run', async () => {
    const demog = demoDemog(100);
    const gate = new EngineGate();
    try {
      const training = runTrainModel({table: demog, target: 'sex', features: ['age', 'height', 'weight'],
        method: 'XGBoost'}, withEngine(slowEngine(xgboost(), gate)));
      const error = await cancelAtGate(gate, training, () => cancelOnceShown('Training XGBoost model', 20000))
        .then(() => null, (e: unknown) => e);
      expect(error instanceof ForgeError && error.message === 'Training was cancelled.', true, String(error));
      const runs = await runsOf([demog]);
      expectArray(runs.map((r) => `${r.status} ${r.source}`), ['cancelled api']);
    } finally {
      await deleteRunsOf([demog]);
    }
  }, {timeout: ENGINE_TIMEOUT});

  test('Forge:trainModel through grok.functions.call', async () => {
    const iris = await apiTable();
    try {
      const plain: unknown = await grok.functions.call('Forge:trainModel', {table: iris, target: 'Species'});
      expect(isRecord(plain), true, `The result is ${String(plain)}`);
      const result = isRecord(plain) ? plain : {};
      expect(result.method, 'XGBoost');
      expect(result.modelId === null, true, JSON.stringify(result));
      expectArray(stringsOf(result.features), MEASUREMENTS);
      const metrics = isRecord(result.metrics) && isRecord(result.metrics.validation) ? result.metrics.validation : {};
      expect(typeof metrics.accuracy, 'number');
      expect(isRecord(result.metrics) && Array.isArray(result.metrics.classes), true, 'No metrics.classes');

      const given: unknown = await grok.functions.call('Forge:trainModel', {table: iris, target: 'Petal.Length',
        features: ['Sepal.Length', 'Sepal.Width'], method: 'Linear Regression', hyperparameters: {iterations: 50},
        options: {seed: 11}, showProgress: false});
      expect(isRecord(given) && given.seed === 11 && given.task === 'regression', true, JSON.stringify(given));
      expectArray(stringsOf(isRecord(given) ? given.features : null), ['Sepal.Length', 'Sepal.Width']);
      const runs = await runsOf([iris]);
      expect(runs.find((r) => r.seed === 11)?.hyperparameters?.iterations, 50);
      expect(runs.every((r) => r.source === 'api'), true);
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: TIMEOUT});

  test('Forge:trainModel with a method and search tunes it', async () => {
    const iris = await apiTable();
    try {
      const value: unknown = await grok.functions.call('Forge:trainModel', {table: iris, target: 'Species',
        method: 'XGBoost', options: {seed: 11, search: {metric: 'accuracy', maxTrials: 10}},
        showProgress: false});
      const result = isRecord(value) ? value : {};
      const search = searchRecordOf(result.search);
      if (search === undefined)
        throw new Error(`No search in ${JSON.stringify(result)}`);
      expect(`${search.mode} ${search.metric} ${search.maxTrials} ${search.budgetSeconds} ${search.strategy} ` +
        `${search.seed}`, 'tune accuracy 10 undefined undefined 11');
      expect(search.completed >= 1 && search.trials <= 10, true, `${search.completed} of ${search.trials} completed`);
      expectArray(search.leaders.map((l) => `${l.method} ${l.chosen}`), ['XGBoost true']);
      expect(search.holdOut === undefined, true, 'A hold out on 150 rows');
      const metrics = isRecord(result.metrics) ? result.metrics : {};
      expect(metrics.test === undefined, true, 'A test without a hold out');
      expectFloat(isRecord(metrics.validation) ? Number(metrics.validation.accuracy) : NaN, search.leaders[0].score,
        1e-9);
      const [run] = await runsOf([iris]);
      expect(sortedJson(searchRecordOf(run.search)), sortedJson(search));
      expect(run.hyperparameters?.iterations, search.leaders[0].hyperparameters.iterations);
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: ENGINE_TIMEOUT});

  test('Forge:trainModel keeps Predict probability during a search', async () => {
    const iris = await twoSpeciesIris();
    try {
      const result = await runTrainModel({table: iris, target: 'Species', method: 'XGBoost',
        options: {predictProbability: true, threshold: 0.4, seed: 3, search: {maxTrials: 2}}, showProgress: false});
      expect(result.task, 'classification');
      expect(result.search?.metric, 'balancedAccuracy');
      const run = (await runsOf([iris])).find((r) => r.id === result.runId);
      expectArray(run?.options?.postprocessingInfo ?? [], ['class-probabilities']);
      expect(run?.options?.binaryClassificationThreshold, 0.4);
      expect(run?.options?.thresholdMetric === undefined, true, 'An explicit threshold stored a metric');

      const optimized = await runTrainModel({table: iris, target: 'Species', method: 'XGBoost',
        options: {predictProbability: true, thresholdMetric: 'mcc', seed: 3, search: {maxTrials: 2}},
        showProgress: false});
      const optimizedRun = (await runsOf([iris])).find((r) => r.id === optimized.runId);
      const threshold = optimizedRun?.options?.binaryClassificationThreshold;
      expect(optimizedRun?.options?.thresholdMetric, 'mcc');
      expect(typeof threshold === 'number' && threshold > 0 && threshold < 1, true, `Threshold ${threshold}`);
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: ENGINE_TIMEOUT});

  test('Forge:trainModel refuses a bad search option', async () => {
    const iris = await apiTable();
    const refusals: [{[name: string]: unknown}, string][] = [
      [{budget: 1}, 'The option \'search\' needs an object with metric, budgetSeconds, maxTrials, strategy, methods, ' +
        'topK.'],
      [{metric: 'speed'}, 'The search metric \'speed\' is not one of: r2, rmse, mae, balancedAccuracy, accuracy, f1, ' +
        'mcc, auc, logLoss, brier.'],
      [{maxTrials: 0}, 'The option \'maxTrials\' needs a whole number of at least 1.'],
      [{budgetSeconds: 60, maxTrials: 10}, 'The search options \'budgetSeconds\' and \'maxTrials\' cannot be ' +
        'combined: choose one limit.'],
      [{metric: 'r2'}, 'The search metric \'r2\' does not apply to a classification. Choose one of: ' +
        'balancedAccuracy, accuracy, f1, mcc, auc, logLoss, brier.'],
    ];
    try {
      const wrong: string[] = [];
      for (const [search, message] of refusals) {
        const error = await runTrainModel({table: iris, target: 'Species', options: {search}, showProgress: false})
          .then(() => null, (e: unknown) => e);
        if (!(error instanceof ForgeError) || error.message !== message)
          wrong.push(`${JSON.stringify(search)}: ${String(error)}`);
      }
      expectArray(wrong, []);
      expect((await runsOf([iris])).length, 0, 'A refused search was recorded');
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: TIMEOUT});

  test('Forge:trainModel with method auto returns the leaderboard and trains the chosen method', async () => {
    const iris = await apiTable();
    try {
      const value: unknown = await grok.functions.call('Forge:trainModel', {table: iris, target: 'Species',
        method: 'auto', options: {seed: 11, search: {maxTrials: 8, strategy: 'halving',
          methods: ['XGBoost', 'Decision Tree', 'Naive Bayes']}}, showProgress: false});
      const result = isRecord(value) ? value : {};
      const search = searchRecordOf(result.search);
      if (search === undefined)
        throw new Error(`No search in ${JSON.stringify(result)}`);
      expect(`${search.mode} ${search.strategy} ${search.maxTrials}`, 'best halving 8');
      expectArray(search.methods?.map((m) => m.method) ?? [], ['Naive Bayes', 'Decision Tree', 'XGBoost']);
      // Three methods, not above the top three: none is eliminated; every trial counts against the cap.
      expectArray(search.methods?.map((m) => m.eliminatedRound) ?? [], [undefined, undefined, undefined]);
      expect(search.methods?.reduce((sum, m) => sum + m.trials, 0), search.trials);
      expect(search.trials <= 8, true, `${search.trials} trials`);
      expect(search.leaders.length, 3);
      const chosen = search.leaders.filter((l) => l.chosen);
      expect(chosen.length, 1);
      expect(result.method, chosen[0].method);
      const metrics = isRecord(result.metrics) ? result.metrics : {};
      expect(metrics.test === undefined, true, 'A test without a hold out');
      const runs = await runsOf([iris]);
      expectArray(runs.map((r) => `${r.engine_name} ${searchRecordOf(r.search)?.mode}`), [`${result.method} best`]);
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: ENGINE_TIMEOUT});

  test('Forge:trainModel refuses bad auto options', async () => {
    const iris = await apiTable();
    const installed = trainingEngines().engines.map((e) => e.name).join(', ');
    const auto = (input: Partial<TrainModelInput>): Partial<TrainModelInput> => ({method: 'auto', ...input});
    const refusals: [Partial<TrainModelInput>, string][] = [
      [auto({options: {search: {methods: ['Nope']}}}), `No method 'Nope' is installed. The methods are: ${installed}.`],
      [auto({options: {search: {methods: 'XGBoost'}}}), 'The search option \'methods\' needs a list of method names.'],
      [auto({options: {search: {topK: 0}}}), 'The option \'topK\' needs a whole number of at least 1.'],
      [auto({options: {missingValues: 'keep'}}),
        'The option \'missingValues\' keep cannot be used with method auto. Use skip or impute.'],
      [auto({hyperparameters: {iterations: 5}}),
        'The hyperparameters cannot be given with method auto: every method starts from its defaults.'],
      [auto({options: {search: {methods: ['Linear Regression']}}}),
        'Linear Regression cannot take part in the search: it cannot learn from this selection.'],
      [{method: 'XGBoost', options: {search: {methods: ['XGBoost']}}},
        'The search options \'strategy\', \'methods\' and \'topK\' need method auto.'],
      [{method: 'XGBoost', options: {search: {strategy: 'equal'}}},
        'The search options \'strategy\', \'methods\' and \'topK\' need method auto.'],
      [auto({options: {search: {strategy: 'fast'}}}), 'The search option \'strategy\' needs equal or halving.'],
      [auto({options: {search: {maxTrials: 2, methods: ['XGBoost', 'Decision Tree', 'Naive Bayes']}}}),
        'At least one trial per method: 3.'],
    ];
    try {
      const wrong: string[] = [];
      for (const [input, message] of refusals) {
        const error = await runTrainModel({table: iris, target: 'Species', showProgress: false, ...input})
          .then(() => null, (e: unknown) => e);
        if (!(error instanceof ForgeError) || error.message !== message)
          wrong.push(`${JSON.stringify(input)}: ${String(error)}`);
      }
      expectArray(wrong, []);
      expect((await runsOf([iris])).length, 0, 'A refused search was recorded');
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: TIMEOUT});

  test('quickEngines on demog leaves out the slow methods and SVM on a classifier, not on a regression', async () => {
    const demog = await apiTable('System:DemoFiles/demog.csv');
    const {engines} = trainingEngines();
    const quickOf = async (features: string[], targetName: string) => {
      const check = await checkSelection(selectionOf(columnsOf(demog, features), demog.getCol(targetName)), engines);
      if (check.prepared === undefined)
        throw new Error('The check prepared nothing');
      const {columns, target} = check.prepared;
      return (await quickEngines(searchableEngines(check.engines, engines), columns, target)).map((e) => e.name);
    };
    const quick = await quickOf(['AGE', 'HEIGHT', 'WEIGHT'], 'SEX');
    const shown = quick.join(', ');
    expect(['RealMLP', 'TabM', 'Neural Network'].some((name) => quick.includes(name)), false, shown);
    expect(['XGBoost', 'LDA'].every((name) => quick.includes(name)), true, shown);
    expect(quick.includes('SVM'), false, shown);
    const regression = await quickOf(['AGE', 'HEIGHT'], 'WEIGHT');
    expect(regression.includes('SVM'), true, regression.join(', '));
  }, {timeout: ENGINE_TIMEOUT});

  test('Forge:trainModel names the first failure of a search where every trial fails', async () => {
    const iris = await apiTable();
    const failing = failingEngine('forge-test-failing', 'forge-test: every fit fails');
    try {
      const error = await runTrainModel({table: iris, target: 'Species', method: failing.name,
        options: {seed: 3, search: {maxTrials: 3}}, showProgress: false}, [...EngineRegistry.discover(), failing])
        .then(() => null, (e: unknown) => e);
      const message = error instanceof ForgeError ? error.message : String(error);
      expect(message.startsWith('No trial completed: ') && message.includes('every fit fails'), true, message);
      expect((await runsOf([iris])).length, 0, 'A failed search was recorded');
    } finally {
      await deleteRunsOf([iris]);
    }
  }, {timeout: ENGINE_TIMEOUT});

  test('autoEngines leaves SVM out by default above 1000 rows, keeps it when named', async () => {
    const {engines} = trainingEngines();
    const table = twoClassTable(1001);
    const check = await checkSelection(selectionOf(columnsOf(table, ['a', 'b']), table.getCol('label')), engines);
    for (const rows of [1000, 1001]) {
      const methods = (await autoEngines(check, engines, {budgetSeconds: 300}, false, rows)).map((e) => e.name);
      expect(methods.includes('SVM'), rows <= 1000, `${rows} rows: ${methods.join(', ')}`);
    }
    const named = await autoEngines(check, engines, {budgetSeconds: 300, methods: ['SVM']}, false, 1001);
    expectArray(named.map((e) => e.name), ['SVM']);
  }, {timeout: ENGINE_TIMEOUT});

  test('A saved search model carries search and test', async () => {
    const demog = await apiTable('System:DemoFiles/demog.csv');
    const name = `forge-test-search-${Date.now()}`;
    try {
      const result = await runTrainModel({table: demog, target: 'SEX', features: ['AGE', 'HEIGHT', 'WEIGHT'],
        method: 'XGBoost', options: {seed: 5, search: {maxTrials: 3}}, name, showProgress: false});
      expect(typeof result.metrics.test?.accuracy, 'number');
      const rows = result.search?.holdOut?.rows ?? 0;
      expect(rows >= 1100 && rows <= 1200, true, `${rows} rows held out`);
      expect(result.rowCount, demog.rowCount - result.skippedRows - rows);
      const details = await runGetModel(result.modelId ?? '', []);
      expect(sortedJson(details.search), sortedJson(result.search));
      expect(sortedJson(details.metrics?.test), sortedJson(result.metrics.test));
    } finally {
      await deleteModelsNamed(name);
      await deleteRunsOf([demog]);
    }
  }, {timeout: ENGINE_TIMEOUT});

  test('Forge:trainModel is registered with its inputs and output', async () => {
    const func = DG.Func.find({package: 'Forge', name: 'trainModel'})[0];
    expectArray(func.inputs.map((p) => `${p.name}: ${p.propertyType}`), ['table: dataframe', 'target: string',
      'features: list', 'method: string', 'hyperparameters: map', 'options: map', 'name: string',
      'description: string', 'tags: string', 'storage: string', 'showProgress: bool']);
    expectArray(func.inputs.find((p) => p.name === 'storage')?.choices ?? [], ['none', 'reference', 'copy']);
    expectArray(func.outputs.map((p) => `${p.name}: ${p.propertyType}`), ['result: object']);
  });

  // Molecule features: a method that declares them (meta.mlsemtypes) gets them as they are, the others are not asked.
  test('a method that does not take molecules is not asked and names the feature', async () => {
    const {features, y} = moleculeData();
    const xgboostCalls = {count: 0};
    const calls = {count: 0};
    const counted = moleculeEngine('XGBoost', {calls: xgboostCalls, semTypes: ''});
    const check = await checkSelection(selectionOf(features, y, SKIP, counted),
      [counted, moleculeEngine('forge-test-mol', {calls})]);
    expectArray(check.problems.features, []);
    expectArray(check.problems.method, [MOLECULE_PROBLEM]);
    expectArray(check.engines.map((e) => e.name), ['forge-test-mol']);
    expect(xgboostCalls.count, 0, 'XGBoost was asked');
    expect(calls.count, 1);
    expect(check.semTypeFeatures.length, 1);
    const [smiles] = check.semTypeFeatures;
    expect(smiles.name, 'smiles');
    expect(smiles.type, 'string');
    expect(smiles.semType, 'Molecule');
  });

  test('withLateEngines keeps the semType problem', async () => {
    const {features, y} = moleculeData();
    const counted = moleculeEngine('XGBoost', {semTypes: ''});
    const engines = [counted, moleculeEngine('forge-test-mol')];
    const check = await checkSelection(selectionOf(features, y, SKIP, counted), engines);
    expectArray(withLateEngines(check, {applicable: [], failed: []}, counted, engines).problems.method,
      [MOLECULE_PROBLEM]);
  });

  test('nothing declared: a molecule feature is text as before', async () => {
    const {features, y} = moleculeData();
    const check = await checkSelection(selectionOf(features, y), [xgboost()]);
    expectArray(check.problems.features, ['Features must be numerical. Check One-hot encoding in Preparation, ' +
      'or uncheck: smiles.']);
    expectArray(check.semTypeFeatures, []);
  });

  test('a SMILES column without a semantic type is text while a molecule method is installed', async () => {
    const {features: [molecules, x], y} = moleculeData();
    const smiles = DG.Column.fromStrings('smiles', molecules.toList().map(String));
    const xgboostCalls = {count: 0};
    const calls = {count: 0};
    const counted = moleculeEngine('XGBoost', {calls: xgboostCalls, semTypes: ''});
    const engines = [counted, moleculeEngine('forge-test-mol', {calls})];
    const text = await checkSelection(selectionOf([smiles, x], y, SKIP, counted), engines);
    expectArray(text.problems.features, ['Features must be numerical. Check One-hot encoding in Preparation, ' +
      'or uncheck: smiles.']);
    expectArray(text.semTypeFeatures, []);
    const selection = selectionOf([smiles, x], y, SKIP, counted);
    const encoded = await checkSelection({...selection, steps: ONE_HOT_STEPS}, engines);
    expect(problemMessages(encoded.problems).length, 0, problemMessages(encoded.problems).join(' '));
    expectArray(encoded.semTypeFeatures, []);
    expectArray(encoded.engines.map((e) => e.name), ['XGBoost', 'forge-test-mol']);
    expect(xgboostCalls.count, 1, 'XGBoost was not asked once');
    expect(calls.count, 1, 'The molecule method was not asked once');
  });

  test('the molecule method\'s own selection has no problem', async () => {
    const {features, y} = moleculeData();
    const stub = moleculeEngine('forge-test-mol');
    const check = await checkSelection(selectionOf(features, y, SKIP, stub), [xgboost(), stub]);
    expect(problemMessages(check.problems).length, 0, problemMessages(check.problems).join(' '));
    expectArray(check.engines.map((e) => e.name), ['forge-test-mol']);
  });

  test('KeptModels: a large value is not kept, the others are, however fast', async () => {
    const store = keptStore();
    const owner = keptOwner();
    const [fast, large, kept, other] = keptKeys('fast', 'large', 'kept', 'other');
    expectArray([store.keep(fast, {}, {bytes: 1, costMs: 9}, owner),
      store.keep(large, {}, {bytes: 61, costMs: 50}, owner),
      store.keep(kept, {}, {bytes: 60, costMs: 10}, owner)], ['kept', 'large', 'kept']);
    expect(store.totalBytes, 61);
    expect(store.get(fast) !== undefined && store.get(large) === undefined && store.get(kept) !== undefined, true,
      'the values kept');
    expect(store.status(other) === undefined, true, 'a key never offered has a status');
  });

  test('KeptModels: past the budget the cheapest value goes, a recent hit counting; of equal ones the oldest',
    async () => {
      const owner = keptOwner();
      const aged = keptStore();
      const [a, b, c, d] = keptKeys('a', 'b', 'c', 'd');
      const keep = (key: KeptKey, costMs: number) => aged.keep(key, {}, {bytes: 40, costMs}, owner);
      keep(a, 30);
      keep(b, 20);
      expect(keep(c, 25), 'kept');
      expectArray([a, b, c].map((k) => aged.status(k)), ['kept', 'released', 'kept']);
      aged.get(c);
      keep(d, 15);
      expectArray([a, c, d].map((k) => aged.status(k)), ['released', 'kept', 'kept']);
      expect(aged.totalBytes, 80);

      const tied = keptStore();
      const [e, f, g] = keptKeys('e', 'f', 'g');
      for (const [key, costMs] of [[e, 10], [f, 10], [g, 50]] as const)
        tied.keep(key, {}, {bytes: 40, costMs}, owner);
      expectArray([e, f, g].map((k) => tied.status(k)), ['released', 'kept', 'kept']);
    });

  test('KeptModels: a protected value stays over the budget; at most maxCount values', async () => {
    const [p1, p2] = keptKeys('p1', 'p2');
    const guarded = keptStore();
    const owner = keptOwner(new Set([p1, p2]));
    guarded.keep(p1, {}, {bytes: 60, costMs: 10}, owner);
    guarded.keep(p2, {}, {bytes: 60, costMs: 10}, owner);
    expectArray([guarded.status(p1), guarded.status(p2)], ['kept', 'kept']);
    expect(guarded.totalBytes, 120);

    const counted = keptStore();
    const keys = keptKeys('k1', 'k2', 'k3', 'k4');
    for (const [i, key] of keys.entries())
      counted.keep(key, {}, {bytes: 1, costMs: 10 * (i + 1)}, keptOwner());
    expectArray(keys.map((k) => counted.status(k)), ['released', 'kept', 'kept', 'kept']);
  });

  test('KeptModels: release, releaseOwner and releaseUnprotected', async () => {
    const store = keptStore({budgetBytes: 1000, maxCount: 10});
    const protectedKeys = new Set<KeptKey>();
    const mine = keptOwner(protectedKeys);
    const other = keptOwner();
    const [a, b, c] = keptKeys('a', 'b', 'c');
    store.keep(a, {}, {bytes: 10, costMs: 10}, mine);
    store.keep(b, {}, {bytes: 10, costMs: 10}, mine);
    store.keep(c, {}, {bytes: 10, costMs: 10}, other);
    protectedKeys.add(a);
    expect(store.releaseUnprotected(), 2);
    expectArray([a, b, c].map((k) => `${store.status(k)}`), ['kept', 'released', 'released']);
    store.releaseOwner(mine);
    expectArray([a, b, c].map((k) => `${store.status(k)}`), ['undefined', 'undefined', 'released']);
    expect(store.totalBytes, 0);
    store.release(c);
    expect(store.status(c) === undefined, true, 'release left the status');
  });

  test('keptLimits: 32 MiB per GiB within 128-512 MiB, 256 MiB when unknown', async () => {
    const mib = 2 ** 20;
    expectArray([keptLimits(), keptLimits(2), keptLimits(8), keptLimits(32)].map((l) => l.budgetBytes / mib),
      [256, 128, 256, 512]);
    const {maxEntryBytes, maxCount} = keptLimits();
    expect(`${maxEntryBytes / mib} ${maxCount}`, '128 20');
  });

  test('trainingBytes: the model file, each column once but the table\'s own, the kept rows', async () => {
    const x = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x', [1, 2, 3, 4]);
    const y = DG.Column.fromStrings('y', ['a', 'b', 'a', 'b']);
    const table = DG.DataFrame.fromColumns([x, y]);
    const prediction = DG.Column.fromStrings('Prediction', ['a', 'b', 'b', 'b']);
    const result: TrainingResult = {task: 'classification',
      target: {name: 'y', type: 'string', categories: ['a', 'b']}, features: {columns: []}, options: NO_OPTIONS,
      splitting: {scheme: 'kfold', folds: 5}, blob: new Uint8Array(7), prediction,
      metrics: {train: {}, validation: {}}, seed: 1, hyperparameters: {}, rowCount: 4, actual: y,
      outOfFold: {prediction}};
    const request: TrainingRequest = {engine: xgboost(), features: [x], target: y, keptRows: DG.BitSet.create(16),
      prepared: {columns: [x], target: y, options: NO_OPTIONS}, hyperparameters: {}, seed: 1,
      validation: DEFAULT_VALIDATION};
    expect(trainingBytes(result, request, table), 7 + prediction.getRawData().byteLength + 2 * 2 + 2);
  });

  test('isMemoryError: allocation failures and out of memory, not a stack overflow', async () => {
    expectArray([new RangeError('Array buffer allocation failed'), new RangeError('Invalid typed array length: 9'),
      new Error('Out of memory'), 'wasm: out of memory', new Error('allocation size overflow'),
      new RangeError('Maximum call stack size exceeded'), new ForgeError('Training was cancelled.')].map(isMemoryError),
    [true, true, true, true, true, false, false]);
  });
});
