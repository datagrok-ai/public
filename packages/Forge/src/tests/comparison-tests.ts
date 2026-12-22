import * as DG from 'datagrok-api/dg';
import {category, expect, expectArray, expectFloat, test, waitUntil} from '@datagrok-libraries/test/src/test';
import {aucOf, METRIC_IDS, METRIC_LABELS, MetricId, roundTo3} from '../metrics/metrics';
import {PrimaryMetric, Quality, QualityState} from '../metrics/quality';
import {rocCurve, workingPoint} from '../metrics/search-charts';
import {replayPostprocessing} from '../preparation/pipeline';
import {canTest, ComparedModel, comparisonInsights, comparisonVerdict, foldTest, pairedTest, studentUpperTail}
  from '../training/comparison';
import {Insight} from '../training/insights';
import {DEFAULT_VALIDATION} from '../training/k-fold';
import {evaluatedRowsOf, foldMetricsOf, KeptValidation, keptValidationOf, requestRowsOf, validationLabelsOf}
  from '../training/kept-validation';
import {defaultFeatures} from '../training/default-features';
import {prepareTraining, TrainingRequest, trainModel} from '../training/train-model';
import {ComparisonModel, ComparisonPane} from '../ui/comparison-pane';
import {CurvesChart, MODEL, ORDER} from '../ui/model-charts';
import {SessionRun} from '../ui/runs-panel';
import {COMPARING, SHOWN_RUN, TrainView} from '../ui/train-view';
import {awaitTrained, closeTrainView, columnsOf, demoDemog, edaEngine, findBest, MEASUREMENTS, openDemoTable,
  openIris, openTrainView, selectionOf, sessionRun, Training, WAIT_MS, withKeptModels} from './test-data';

const TIMEOUT = 120000;

/** The validation [request] keeps once trained; fails the test without one. */
async function keptOf(request: TrainingRequest): Promise<KeptValidation> {
  const result = await trainModel(request);
  const kept = keptValidationOf(result, request);
  if (kept === undefined)
    throw new Error('The training kept no validation');
  return kept;
}

const strings = (col: DG.Column) => Array.from({length: col.length}, (_, i) => String(col.get(i)));

/** A curve's [color] against its colour at rest: `full`, `faded` ({@link CurvesChart.faded}) or `other`. */
const toneOf = (color: number, atRest: number) => color >>> 0 === atRest >>> 0 ? 'full' :
  color >>> 0 === CurvesChart.faded(atRest) ? 'faded' : 'other';

category('Model comparison', () => {
  test('keptValidationOf: iris LDA 5-fold keeps every row\'s out-of-fold label, five fold metrics, no table rows',
    async () => {
      const iris = await openIris();
      const request = await prepareTraining(selectionOf(columnsOf(iris, MEASUREMENTS), iris.getCol('Species'),
        {mode: 'skip'}, edaEngine('LDA')));
      const result = await trainModel(request);
      const kept = keptValidationOf(result, request);
      if (kept === undefined)
        throw new Error('The training kept no validation');
      const evaluated = evaluatedRowsOf(kept);
      expect(evaluated.tableRows.length, 150);
      expect(kept.tableRows === null, true, 'table rows without a skipped row');
      expect(requestRowsOf(kept).length, 150);
      expect(foldMetricsOf(kept).length, 5);
      expect(`${kept.scheme} ${kept.folds} ${kept.skippedRows}`, 'kfold 5 0');
      const {prediction, probabilities} = result.outOfFold;
      expectArray(strings(validationLabelsOf(kept)), strings(replayPostprocessing(prediction, result.options,
        probabilities)));
    }, {timeout: TIMEOUT});

  test('keptValidationOf: under Skip rows a gapped feature maps each request row to its table row', async () => {
    const demog = demoDemog(400);
    const gaps = [5, 17, 200];
    const height = demog.getCol('height');
    for (const row of gaps)
      height.set(row, null);
    const request = await prepareTraining(selectionOf(columnsOf(demog, ['age', 'height', 'weight']),
      demog.getCol('sex'), {mode: 'skip'}, edaEngine('LDA')));
    const kept = await keptOf(request);
    const keptRows = request.keptRows;
    if (keptRows === null)
      throw new Error('No row was skipped');
    expectArray(Array.from(kept.tableRows ?? []), Array.from(keptRows.getSelectedIndexes()));
    expectArray(Array.from(requestRowsOf(kept)), Array.from(keptRows.getSelectedIndexes()));
    expect(kept.skippedRows > 0, true, 'no skipped rows recorded');
    const evaluated = Array.from(evaluatedRowsOf(kept).tableRows);
    expect(gaps.some((row) => evaluated.includes(row)), false, 'a skipped row was evaluated');
    expect(evaluated.every((row, i) => i === 0 || row > evaluated[i - 1]), true, 'the table rows are not sorted');
  }, {timeout: TIMEOUT});

  test('keptValidationOf: under a hold out only the held-out rows are evaluated, in one fold', async () => {
    const iris = await openIris();
    const request = await prepareTraining({...selectionOf(columnsOf(iris, MEASUREMENTS), iris.getCol('Species'),
      {mode: 'skip'}, edaEngine('LDA')), validation: {...DEFAULT_VALIDATION, scheme: 'holdout', testFraction: 0.2}});
    const kept = await keptOf(request);
    const heldOut = kept.fold.filter((f) => f === 0).length;
    expect(heldOut > 0 && heldOut < 150, true, `${heldOut} held out`);
    expect(evaluatedRowsOf(kept).tableRows.length, heldOut);
    expect(Array.from(evaluatedRowsOf(kept).folds).every((f) => f === 0), true, 'a fit row was evaluated');
    expect(foldMetricsOf(kept).length, 1);
    expect(`${kept.scheme} ${kept.folds}`, 'holdout 1');
  }, {timeout: TIMEOUT});

  test('foldTest: the corrected resampled t of the paired fold differences, its one-sided p and the verdict',
    async () => {
      const zeros = [0, 0, 0, 0, 0];
      const test = foldTest([0.02, 0.01, 0.03, 0, 0.02], zeros, 1, 0.25);
      if (test === undefined)
        throw new Error('No test of five folds');
      expectFloat(test.t, 2.0919, 1e-3);
      expect(test.p > 0.05 && test.p < 0.06, true, `p = ${test.p}`);
      expect(`${test.df} ${test.folds} ${test.isNotClearlyWorse}`, '4 5 true');
      expect(foldTest(zeros, [0.01, 0.01, 0.01, 0.01, 0.01], -1, 0.25)?.isNotClearlyWorse, false,
        'a constant lower error is significant');
      const flat = foldTest(zeros, zeros, 1, 0.25);
      expect(`${flat?.p} ${flat?.isNotClearlyWorse}`, '1 true', 'no difference');
      expect(foldTest([0.9, 0.8, undefined, 0.7, 0.8, 0.9], [0.8, 0.8, 0.8, 0.7, 0.7, 0.8], 1, 0.2)?.folds, 5);
      expect(foldTest([0.9, 0.8, undefined, 0.7, 0.8], [0.8, 0.8, 0.8, 0.7, 0.7], 1, 0.25) === undefined, true,
        'a test of four paired folds');
      expectFloat(studentUpperTail(2.131847, 4), 0.05, 1e-4);
      expectFloat(studentUpperTail(1.833113, 9), 0.05, 1e-4);
    });

  test('rocCurve: its trapezoid area is aucOf on the same rows; workingPoint gives the labels\' rates', async () => {
    const actual = DG.Column.fromStrings('y', ['p', 'n', 'p', 'p', 'n', 'n', 'p', 'n', 'p', 'n']);
    const score = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 's', [0.9, 0.8, 0.8, 0.7, 0.5, 0.5, 0.4, 0.3, 0.3, 0.1]);
    const rows = Int32Array.from({length: actual.length}, (_, i) => i);
    const {fpr, tpr, threshold} = rocCurve(actual, score, 'p', rows);
    let area = 0;
    for (let i = 1; i < fpr.length; i++)
      area += (fpr[i] - fpr[i - 1]) * (tpr[i] + tpr[i - 1]) / 2;
    expectFloat(area, aucOf(actual, score, 'p') ?? NaN, 1e-9);
    expect(`${threshold[0]} ${fpr[0]} ${tpr[0]} ${fpr[fpr.length - 1]} ${tpr[tpr.length - 1]}`, 'Infinity 0 0 1 1');
    expect(fpr.length, 8, 'one vertex per distinct score');
    const labels = DG.Column.fromStrings('l', ['p', 'p', 'p', 'n', 'n', 'n', 'p', 'n', 'n', 'n']);
    const point = workingPoint(actual, labels, 'p', rows);
    expect(`${point.sensitivity} ${point.specificity} ${point.tpr} ${point.fpr}`, '0.6 0.8 0.6 0.19999999999999996');
  });

  test('comparisonInsights: first model and ties; models as good, N4 after a usable first; the clearly worse ones',
    async () => {
      const insights = (models: ComparedModel[]) => comparisonInsights(models, 'mae', REGRESSION);
      const texts = (models: ComparedModel[]) => insights(models).map((i) => i.text);
      const usable = (label: string, errors: number[][], state: QualityState = 'decent'): ComparedModel =>
        ({...regressionModel(label, errors), quality: stateQuality(state, 'r2')});
      const [a, b, c, d] = ['A', 'B', 'C', 'D'].map((label) => usable(label, constantErrors(1)));
      expectArray(texts([a, b]), ['A and B tie for first by MAE.',
        `B may be as good as A: the difference is ${AS_GOOD}`, CHOOSE]);
      expectArray(texts([a, b, c, d]), ['A, B and 2 more tie for first by MAE.',
        `B, C and D may be as good as A: the differences are ${AS_GOOD}`, CHOOSE]);
      expectArray(texts([a, b, c]), ['A, B and C tie for first by MAE.',
        `B and C may be as good as A: the differences are ${AS_GOOD}`, CHOOSE]);
      const close = usable('E', foldErrors([1.1, 1, 0.9, 1.1, 1]));
      const far = usable('F', constantErrors(3));
      const first = usable('G', constantErrors(0.5));
      const alone = insights([first, close, {...close, label: 'H'}, far]);
      expectArray(alone.map((i) => `${i.text} ${i.term}`), ['G ranks first by MAE. undefined',
        'E, H and F are clearly worse than G: by more than the error of the measurement. pairedTest']);
      const leader = usable('I', foldErrors([1, 1.1, 0.9, 1, 1]));
      const [lead, rivals, choose] = insights([leader, close]);
      expect(`${lead.text} ${lead.term} ${lead.items === undefined}`, 'I ranks first by MAE. undefined true');
      expect(`${rivals?.text} ${rivals?.term}`, `E may be as good as I: the difference is ${AS_GOOD} pairedTest`);
      expect(`${choose?.text} ${choose?.term}`, `${CHOOSE} undefined`);
      expect(rivals?.items === undefined, true, 'no p values on the second item');
      expectArray(insights([leader, close, far]).map((i) => `${i.text} ${i.term}`), ['I ranks first by MAE. undefined',
        `E may be as good as I: the difference is ${AS_GOOD} pairedTest`, `${CHOOSE} undefined`,
        'F is clearly worse than I: by more than the error of the measurement. pairedTest']);
      for (const state of ['reliable', 'overtrained'] as const)
        expect(texts([usable('I', foldErrors([1, 1.1, 0.9, 1, 1]), state), close]).includes(CHOOSE), true, state);
      const asGood = (leaderOf: ComparedModel) => texts([leaderOf, close]);
      for (const state of ['weak', 'ineffective', 'unreliable', 'uncertain', 'suspicious'] as const) {
        const items = asGood(usable('I', foldErrors([1, 1.1, 0.9, 1, 1]), state));
        expect(items.includes(CHOOSE), false, `N4 after a first model ${state}: ${items.join(' | ')}`);
      }
      const unrated = asGood(regressionModel('I', foldErrors([1, 1.1, 0.9, 1, 1])));
      expectArray(unrated, ['I ranks first by MAE.', `E may be as good as I: the difference is ${AS_GOOD}`]);
    });

  test('comparisonInsights: not tested under a hold out, under k = 3 and on different rows', async () => {
    const two = (v: (m: ComparedModel) => ComparedModel) =>
      comparisonInsights([v(regressionModel('A', constantErrors(0.5))), v(regressionModel('B', constantErrors(1)))],
        'mae', REGRESSION);
    const holdOut = two((m) => ({...m, validation: {...validationOf(m), scheme: 'holdout', folds: 1}}));
    expectArray(holdOut.map((i) => `${i.text} ${i.term}`), ['A ranks first by MAE. undefined',
      `${NOT_TESTED} undefined`]);
    const k3 = two((m) => ({...m, validation: {...validationOf(m), folds: 3}}));
    expectArray(k3.map((i) => i.text), ['A ranks first by MAE.', NOT_TESTED]);
    expectArray(comparisonInsights([regressionModel('A', constantErrors(0.5))], 'mae', REGRESSION).map((i) => i.text),
      ['A ranks first by MAE.']);
    let shift = 0;
    const shifted = two((m) => {
      const v = validationOf(m);
      const offset = shift++;
      return {...m, validation: {...v, tableRows: Int32Array.from(v.fold, (_, i) => i + offset)}};
    });
    expect(shifted.some((i) => i.term === 'pairedTest'), false, 'a test on different rows');
    expectArray(shifted.map((i) => i.text), ['A ranks first by MAE.', NOT_TESTED, 'B was checked on other rows than ' +
      'A, so a higher score may come from easier rows.', 'To compare them, train them again on the same table with ' +
      'the same Scheme and Split seed.']);
    const differ = shifted[2];
    expect(`${differ.detail}|${(differ.items ?? []).join('|')}`, 'The rows differ when one of these differs:|the ' +
      'table or its skipped rows|the Scheme, the Hold-out fraction or the Split seed|the origin: Find and Tune set ' +
      'test rows aside');
    shift = 0;
    const three = comparisonInsights(['A', 'B', 'C'].map((label) => {
      const v = validationOf(regressionModel(label, constantErrors(1)));
      const offset = shift++;
      return {...regressionModel(label, constantErrors(1)), validation: {...v,
        tableRows: Int32Array.from(v.fold, (_, i) => i + offset)}};
    }), 'mae', REGRESSION);
    expect(three.some((i) => i.text === 'B and C were checked on other rows than A, so a higher score may come from ' +
      'easier rows.'), true, three.map((i) => i.text).join(' | '));
  });

  test('comparisonInsights: an Ineffective set and the models from Find or Tune', async () => {
    const ineffective = (m: ComparedModel): ComparedModel => ({...m, quality: ineffectiveQuality('x')});
    const regression = comparisonInsights([ineffective(regressionModel('A', constantErrors(1))),
      ineffective(regressionModel('B', constantErrors(1)))], 'mae', REGRESSION);
    expectArray(regression.map((i) => `${i.text} ${i.term}`),
      ['No model is clearly better than always predicting the average. meanModel',
        'None of these models could use these features to predict y. undefined',
        'No method did well on these features: add features that tell more about y. undefined',
        'A and B tie for first by MAE, but both are Ineffective. undefined',
        `B may be as good as A: the difference is ${AS_GOOD} pairedTest`]);
    const classes = comparisonInsights([ineffective(recordOnly('A')), ineffective(recordOnly('B'))], 'accuracy',
      CLASSES);
    expect(`${classes[0].text} ${classes[0].term}`,
      'No model is clearly better than always answering \'x\'. meanModel');
    const noClass = comparisonInsights([{...recordOnly('A'), quality: {...ineffectiveQuality('x'),
      majorityClass: undefined}}], 'accuracy', CLASSES);
    expect(noClass[0].text, 'No model is clearly better than always answering the same class.');
    const notAll = comparisonInsights([ineffective(recordOnly('A')), recordOnly('B')], 'accuracy', CLASSES);
    expectArray(notAll.map((i) => i.text), ['A and B tie for first by Accuracy, but A is Ineffective.', NOT_TESTED]);
    const threeTied = comparisonInsights(['A', 'B', 'C'].map((label) => ineffective(recordOnly(label))), 'accuracy',
      CLASSES);
    expect(threeTied.some((i) => i.text === 'A, B and C tie for first by Accuracy, but all are Ineffective.'), true,
      threeTied.map((i) => i.text).join(' | '));
    const otherRed = comparisonInsights([ineffective(recordOnly('A')), {...recordOnly('B'),
      quality: {...ineffectiveQuality('x'), state: 'weak'}}], 'accuracy', CLASSES);
    expect(otherRed.some((i) => i.text === 'A and B tie for first by Accuracy, but A is Ineffective.'), true,
      otherRed.map((i) => i.text).join(' | '));

    const found = {...regressionModel('A', constantErrors(0.5)), origin: 'found' as const};
    const hand = regressionModel('B', constantErrors(1));
    const selectedOf = (insights: Insight[]) => insights.find((i) => i.text.includes('came from Find or Tune'));
    const mixed = selectedOf(comparisonInsights([found, hand], 'mae', REGRESSION));
    expect(`${mixed?.text}|${mixed?.detail}|${mixed?.term}`, 'A came from Find or Tune and may score too high: it is ' +
      'the best of several models tried on the same new data.|Quality allows for this; the ranking by MAE does not.|' +
      'undefined');
    expect(selectedOf(comparisonInsights([found, {...hand, origin: 'tuned'}], 'mae', REGRESSION))?.text,
      'A and B came from Find or Tune and may score too high: each is the best of several models tried on the same ' +
      'new data.');
    expect(selectedOf(comparisonInsights([found], 'mae', REGRESSION)) !== undefined, true, 'a found model alone');
    expect(selectedOf(comparisonInsights([hand], 'mae', REGRESSION)) === undefined, true, 'hand models only');
  });

  test('comparisonInsights: every model red, or Uncertain; a red or Suspicious leader; a usable one', async () => {
    const [a, b, c] = [0.5, 1, 1.5].map((e, i) => regressionModel('ABC'[i], constantErrors(e)));
    const rated = (models: ComparedModel[], states: QualityState[], metric: PrimaryMetric = 'r2') =>
      models.map((m, i) => ({...m, quality: stateQuality(states[i], metric)}));
    const texts = (insights: Insight[]) => insights.map((i) => i.text);
    const everyRed = 'Every model is rated Unreliable, Weak or Ineffective.';
    const red = comparisonInsights(rated([a, b, c], ['weak', 'ineffective', 'ineffective']), 'mae', REGRESSION);
    expect(`${red[0].term} ${red[0].detail}`, `undefined ${HOVER}`);
    expectArray(texts(red).slice(0, 3), [everyRed,
      'No method did well on these features: add features that tell more about y.',
      'A ranks first by MAE, but it is Weak.']);
    const oneMethod = rated([a, {...b, method: a.method}], ['weak', 'weak']);
    expect(texts(comparisonInsights(oneMethod, 'mae', REGRESSION))[1],
      'Add features that tell more about y, or try another Method.');
    const classified = rated([recordOnly('A'), recordOnly('B')], ['weak', 'unreliable'], 'balancedAccuracy');
    expect(texts(comparisonInsights(classified, 'accuracy', CLASSES))[0], everyRed);
    const unreliable = comparisonInsights(rated([a, b], ['unreliable', 'unreliable']), 'mae', REGRESSION);
    expectArray(texts(unreliable).slice(0, 2), [everyRed,
      'No method did well on these features: add features that tell more about y.']);
    expect(texts(comparisonInsights(rated([a, b, c], ['weak', 'decent', 'reliable']), 'mae', REGRESSION))[0],
      'A ranks first by MAE, but it is Weak; B is Decent.');
    expect(texts(comparisonInsights(rated([a, b], ['suspicious', 'weak']), 'mae', REGRESSION))[0],
      'A ranks first by MAE, but its score may come from a leak.');
    const causes: [Quality['rule'], string, string, string[]][] = [
      ['fewRows', 'Too few rows', 'every model was measured on too few rows', ['Add rows to the table.']],
      ['notChecked', 'Not validated', 'no model was checked on new data',
        ['Train it again with Scheme set to K-fold or Hold-out.']],
      ['rowsUnknown', 'Row count unknown', 'the saved models do not record how many rows of new data they were ' +
        'measured on', ['Train it again to get a Quality.']],
      ['constantTarget', 'Constant target', 'y has one value in all rows', []]];
    for (const [rule, cause, text, action] of causes) {
      const uncertain = [a, b].map((m) => ({...m, quality: stateQuality('uncertain', 'r2', rule)}));
      expectArray(texts(comparisonInsights(uncertain, 'mae', REGRESSION)).slice(0, action.length + 2),
        [`No model's quality can be rated: ${text}.`, ...action, 'A ranks first by MAE.']);
      expect(comparisonVerdict(uncertain)?.reason?.startsWith(`A: ${cause}:`), true, rule);
    }
    const holdOut = [a, b].map((m) => ({...m, quality: stateQuality('uncertain', 'r2', 'fewRows'),
      validation: {...validationOf(m), scheme: 'holdout' as const, folds: 1}}));
    expect(texts(comparisonInsights(holdOut, 'mae', REGRESSION))[1], 'Set Scheme to K-fold, so that every row is ' +
      'used for validation, or add rows to the table.');
    const mixedRules = comparisonInsights([{...a, quality: stateQuality('uncertain', 'r2', 'fewRows')},
      {...b, quality: stateQuality('uncertain', 'r2', 'notChecked')}], 'mae', REGRESSION);
    expect(`${mixedRules[0].text}|${mixedRules[0].detail}|${mixedRules[1].text}`,
      `No model's quality can be rated.|${HOVER}|A ranks first by MAE.`);
    const usable = comparisonInsights(rated([a, b], ['reliable', 'weak']), 'mae', REGRESSION);
    expect(texts(usable)[0], 'A ranks first by MAE.');
    expect(texts(usable).includes(everyRed), false);
  });

  test('comparisonVerdict: the best state decides; amber names its model\'s reason', async () => {
    type Rated = [QualityState, Quality['rule']?];
    const modelsOf = (qualities: Rated[]): ComparedModel[] =>
      qualities.map(([state, rule], i) => ({...recordOnly('ABC'[i]), quality: stateQuality(state, 'r2', rule)}));
    const verdictOf = (qualities: Rated[]) => comparisonVerdict(modelsOf(qualities));
    const line = (qualities: Rated[]) => {
      const v = verdictOf(qualities);
      return `${v?.color}|${v?.text}|${v?.reason}`;
    };
    expect(line([['weak'], ['decent'], ['suspicious', 'proxy']]), 'good|Good model found|undefined');
    expect(line([['weak'], ['suspicious', 'proxy'], ['overtrained', 'moderateGap']]),
      'warn|Good model not proven|C: Overfitting: noticeably worse on new rows than on training rows.');
    expect(verdictOf([['weak'], ['suspicious', 'proxy'], ['uncertain', 'fewRows']])?.reason,
      'C: Too few rows: the score may be far off.');
    expect(verdictOf([['suspicious', 'proxy'], ['overtrained', 'moderateGap']])?.reason,
      'A: Possible leak: one feature alone predicts the target.');
    expect(verdictOf([['weak'], ['uncertain', 'notChecked'], ['uncertain', 'fewRows']])?.reason,
      'B: Not validated: no score on rows it did not see.');
    const reasons: [QualityState, Quality['rule'], string][] = [
      ['overtrained', 'moderateGap', 'Overfitting: noticeably worse on new rows than on training rows.'],
      ['uncertain', 'fewRows', 'Too few rows: the score may be far off.'],
      ['uncertain', 'notChecked', 'Not validated: no score on rows it did not see.'],
      ['uncertain', 'rowsUnknown', 'Row count unknown: the score\'s precision is unknown.'],
      ['uncertain', 'constantTarget', 'Constant target: the score cannot be judged.'],
      ['suspicious', 'proxy', 'Possible leak: one feature alone predicts the target.'],
      ['suspicious', 'tooGood', 'Too good to be true: near-perfect on new rows; check for leaks or duplicates.']];
    for (const [state, rule, reason] of reasons)
      expect(verdictOf([[state, rule]])?.reason, `A: ${reason}`, rule);
    const red: Rated[] =[['weak'], ['ineffective', 'noGain'], ['unreliable', 'largeGap']];
    expect(line(red), 'bad|No good model|undefined');
    expect(comparisonInsights(modelsOf(red), 'accuracy', CLASSES)[0]?.text,
      'Every model is rated Unreliable, Weak or Ineffective.');
    expect(comparisonVerdict([...modelsOf([['decent']]), recordOnly('B')]) === undefined, true, 'a model without a ' +
      'quality');
    expect(comparisonVerdict([]) === undefined, true, 'no models');
  });

  test('comparisonInsights: the leader by another metric only when both tests are significant', async () => {
    const steady = regressionModel('Steady', constantErrors(1));
    const spiky = regressionModel('Spiky', Array.from({length: 5}, () => [0, 0, 0, 0, 0, 0, 0, 0, 0, 5]));
    const both = 'Both differences are larger than the error of the measurement.';
    const cost = 'Choose by what costs more: many small errors or a few large ones.';
    const byRmse = comparisonInsights([steady, spiky], 'rmse', REGRESSION);
    const spikyLeads = byRmse.find((i) => i.text.startsWith('Spiky is first by MAE'));
    expect(`${spikyLeads?.text}|${spikyLeads?.detail}|${spikyLeads?.note}|${spikyLeads?.term}`, 'Spiky is first by ' +
      `MAE but not by RMSE: its typical error is smaller, its largest errors are worse.|${both}|${cost}|undefined`);
    const byMae = comparisonInsights([spiky, steady], 'mae', REGRESSION);
    const steadyLeads = byMae.find((i) => i.text.startsWith('Steady is first by RMSE'));
    expect(`${steadyLeads?.text}|${steadyLeads?.note}`, 'Steady is first by RMSE but not by MAE: its largest errors ' +
      `are smaller, its typical error is larger.|${cost}`);
    const mixed = regressionModel('Mixed', [...Array.from({length: 4}, () => [0, 0, 0, 0, 0, 0, 0, 0, 0, 5]),
      Array.from({length: 10}, () => 2)]);
    expect(comparisonInsights([steady, mixed], 'rmse', REGRESSION).some((i) => i.text.includes('is first by MAE but')),
      false, 'item 4 with one significant test');

    for (const classes of [['a', 'b'], ['a', 'b', 'c']]) {
      const isTwo = classes.length === 2;
      const facts = {...CLASSES, isTwoClasses: isTwo};
      const labelled = classifierModel('Labels', classes, false);
      const ranking = classifierModel('Ranking', classes, true);
      const texts = comparisonInsights([labelled, ranking], 'accuracy', facts).map((i) => i.text);
      const at = texts.indexOf('Ranking is first by AUC-ROC but not by Accuracy: its probabilities separate the ' +
        'classes better, its predicted classes score lower.');
      expect(at >= 0, true, `${classes.join()}: ${texts.join(' | ')}`);
      expect(texts[at + 1] === 'A better Classification threshold may put Ranking first.', isTwo, classes.join());
    }
  });

  test('comparisonInsights: a minority class under 10%, named against the positive class', async () => {
    const facts = {...CLASSES, isTwoClasses: true};
    const withRows = (positive: string, a = 4, averagePrecision?: number): ComparedModel => {
      const m = recordOnly('A');
      return {...m, metrics: {...m.metrics, positiveClass: positive, validation: {...m.metrics.validation,
        ...(averagePrecision === undefined ? {} : {averagePrecision})},
      classRows: {train: {a, b: 100 - a}, validation: {a, b: 100 - a}}}};
    };
    const texts = (model: ComparedModel, metric: MetricId = 'accuracy') =>
      comparisonInsights([model], metric, facts).slice(1).map((i) => i.text);
    const rare = '\'a\' is rare: 4% of the new data.';
    expectArray(texts(withRows('b')), [rare, 'The metrics of one class (Recall, Precision, Average precision) ' +
      'describe \'b\', not the rare class.']);
    expectArray(texts(withRows('a', 4, 0.3)), [rare, 'AUC-ROC can stay high while most rows predicted as \'a\' are ' +
      'wrong: set Rank by to Average precision.']);
    expectArray(texts(withRows('a', 4, 0.3), 'averagePrecision'), [rare]);
    expectArray(texts(withRows('a')), [rare]);
    expectArray(texts(withRows('a', 0.5)), ['\'a\' is rare: under 1% of the new data.']);
    expectArray(texts(withRows('a', 10)), []);
  });

  test('canTest and pairedTest: two methods on iris 5-fold share their rows and give five paired folds', async () => {
    const iris = await openIris();
    const keptBy = async (method: string) => keptOf(await prepareTraining(selectionOf(columnsOf(iris, MEASUREMENTS),
      iris.getCol('Species'), {mode: 'skip'}, edaEngine(method))));
    const [lda, bayes] = [await keptBy('LDA'), await keptBy('Naive Bayes')];
    const model = (label: string, validation: KeptValidation): ComparedModel =>
      ({label, method: label, origin: 'hand', metrics: {train: {}, validation: {}}, validation});
    expect(canTest([model('LDA', lda), model('Naive Bayes', bayes)]), true);
    expect(pairedTest(lda, bayes, 'balancedAccuracy')?.folds, 5);
  }, {timeout: TIMEOUT});
});

/** The number of models [view]'s results compare; null while they show one model or a hint. */
const comparingOf = (view: TrainView) => view.root.querySelector('.forge-train-results')?.getAttribute(COMPARING) ??
  null;
const shownRunOf = (view: TrainView) => view.root.querySelector('.forge-train-results')?.getAttribute(SHOWN_RUN) ??
  null;

/** Trains [change] in [view] and adds the trained model to **Compared models**; its run. */
async function trainPinned(view: TrainView, change: () => void, isWanted: (t: Training) => boolean):
  Promise<SessionRun> {
  if (view.lastTraining === undefined || !isWanted(view.lastTraining)) {
    const before = view.lastTraining;
    change();
    await awaitTrained(view, before, isWanted);
  }
  const run = view.modelCards.current;
  if (run === undefined)
    throw new Error('No current model');
  view.modelCards.pin(run);
  return run;
}

/** Trains each of [methods] in [view] and adds it to **Compared models**. */
async function pinMethods(view: TrainView, methods: string[]): Promise<SessionRun[]> {
  const runs: SessionRun[] = [];
  for (const method of methods)
    runs.push(await trainPinned(view, () => view.methodInput.value = method, (t) => t.engine.name === method));
  return runs;
}

/** A user's click on the Compare cell of [run]'s row of **Compared models**, and the view's answer after it (a
 * microtask). */
async function toggle(view: TrainView, run: SessionRun): Promise<void> {
  const row = view.modelCards.rows.findIndex((r) => r.run === run);
  if (row < 0)
    throw new Error(`${run.engine.name} #${run.number} is not listed`);
  view.modelCards.click(row, 'Compare');
  await Promise.resolve();
}

/** The comparison [view] shows; fails the test without one. */
function comparisonOf(view: TrainView): ComparisonPane {
  const pane = view.comparison;
  if (pane === undefined)
    throw new Error('No comparison is shown');
  return pane;
}

/** The heading's verdict is the comparison's verdict; none without one. */
function expectVerdict(view: TrainView): void {
  const chip = view.modelCards.heading.querySelector<HTMLElement>('.forge-verdict');
  expect(`${chip?.dataset.forgeVerdict}`, `${comparisonOf(view).verdict()?.color}`, 'the verdict');
}

category('UI: Model comparison', () => {
  test('Checks enter the comparison, a third rebuilds it, two unchecked leave it for the current model', async () => {
    const iris = await openIris();
    await withKeptModels({}, async () => {
      const view = await openTrainView(iris);
      try {
        const [lda, bayes, tree] = await pinMethods(view, ['LDA', 'Naive Bayes', 'Decision Tree']);
        await toggle(view, lda);
        expect(comparingOf(view), null, 'one checked row compares');
        await toggle(view, bayes);
        expect(comparingOf(view), '2');
        expectVerdict(view);
        expect(comparisonOf(view).chartKind(), 'heat');
        expect(view.modelCards.grid.dataFrame.currentRowIdx, -1, 'a current row while comparing');
        expect(shownRunOf(view), null, 'a shown run while comparing');
        await toggle(view, tree);
        expect(comparingOf(view), '3');
        expectVerdict(view);
        await toggle(view, lda);
        expectVerdict(view);
        await toggle(view, bayes);
        expect(comparingOf(view), null, 'one checked row still compares');
        await waitUntil(() => shownRunOf(view) !== null, 'The current model is not shown again', WAIT_MS);
      } finally {
        await closeTrainView(view, [iris]);
      }
    });
  }, {timeout: TIMEOUT});

  test('A metric header ranks by it; a restore keeps the checks, offers the breadcrumb; unpin opens no comparison',
    async () => {
      const iris = await openIris();
      await withKeptModels({}, async () => {
        const view = await openTrainView(iris);
        try {
          const runs = await pinMethods(view, ['LDA', 'Naive Bayes', 'Decision Tree']);
          for (const run of runs)
            await toggle(view, run);
          comparisonOf(view).rankBy('accuracy');
          expect(view.modelCards.rankMetric, 'accuracy');
          const accuracy = METRIC_LABELS.accuracy;
          await waitUntil(() => comparisonOf(view).metricsColumns()[1] === accuracy,
            () => `Not ranked by accuracy first: ${comparisonOf(view).metricsColumns().join()}`, WAIT_MS);
          const columns = comparisonOf(view).metricsColumns();
          expect(columns[0], 'Model');
          const others = METRIC_IDS.map((id) => METRIC_LABELS[id])
            .filter((l) => l !== accuracy && columns.includes(l));
          expectArray(columns.slice(2), others);
          expect(view.modelCards.heading.querySelector('h2')?.textContent, 'Comparing 3 models');
          expectVerdict(view);
          const accuracies = view.modelCards.checked.map((run) => run.metrics?.validation.accuracy ?? NaN);
          expect(accuracies.every((a, i) => i === 0 || roundTo3(a) <= roundTo3(accuracies[i - 1])), true,
            `not by accuracy: ${accuracies}`);
          expect(comparingOf(view), '3', 'the comparison left on a rank');
          view.restoreRun(runs[1]);
          await waitUntil(() => comparingOf(view) === null && shownRunOf(view) !== null,
            'The restored model is not shown', WAIT_MS);
          expect(view.modelCards.checked.length, 3, 'a restore dropped the checks');
          const crumb = view.modelCards.heading
            .querySelector<HTMLElement>('.forge-heading-crumb > .forge-compare-link');
          expect(`${crumb?.textContent}|${view.modelCards.heading.querySelector(':scope > h2')?.textContent}`,
            `Comparing 3 models|${runs[1].engine.name}`, 'no breadcrumb before the method');
          view.modelCards.unpin(runs[2]);
          expect(`${comparingOf(view)} ${view.modelCards.checked.length}`, 'null 2',
            'removing a checked row opened the comparison');
          view.modelCards.heading.querySelector<HTMLElement>('.forge-heading-crumb > .forge-compare-link')?.click();
          expect(comparingOf(view), '2', 'the breadcrumb did not bring the comparison back');
          view.modelCards.unpin(runs[0]);
          expect(comparingOf(view), null, 'removing a checked row left the open comparison');
        } finally {
          await closeTrainView(view, [iris]);
        }
      });
    }, {timeout: TIMEOUT});

  test('Two classes: ROC curves, one per model, no Mark column; a grid hover shows only its curve', async () => {
    const demog = demoDemog(5850);
    await withKeptModels({}, async () => {
      const view = await openTrainView(demog);
      try {
        const sex = demog.getCol('sex');
        const sets = [['age'], ['height']];
        const runs: SessionRun[] = [];
        for (const names of sets) {
          runs.push(await trainPinned(view, () => {
            view.targetInput.value = sex;
            view.featuresInput.value = names.map((n) => demog.getCol(n));
          }, (t) => t.run?.targetName === sex.name && t.run.featureNames.join() === names.join()));
        }
        await toggle(view, runs[0]);
        await toggle(view, runs[1]);
        const pane = comparisonOf(view);
        expect(pane.chartKind(), 'roc');
        expect(pane.chartColumns().includes('Mark'), false, 'the chart has the Mark column');
        expect(`${pane.shownCurves().length} ${pane.shownCurves().includes(runs[0])} ` +
          `${pane.shownCurves().includes(runs[1])}`, '2 true true', 'not every curve is shown');
        pane.highlight(runs[1]);
        expect(`${pane.shownCurves().length} ${pane.shownCurves()[0] === runs[1]}`, '1 true',
          'a grid hover did not show only its curve');
      } finally {
        await closeTrainView(view, [demog]);
      }
    });
  }, {timeout: TIMEOUT});

  test('ROC chart: a curve per scored model and one point per labels-only model, without training', async () => {
    const metrics = {train: {}, validation: {accuracy: 0.95, auc: 1}};
    const scored = validationOf(classifierModel('A', ['F', 'M'], true));
    const {probabilities, ...labelsOnly} = validationOf(classifierModel('B', ['F', 'M'], true));
    expect(probabilities !== undefined, true, 'the fixture has no probabilities to drop');
    const [a, b] = [sessionRun(1, {metrics}), sessionRun(2, {metrics})];
    const pane = new ComparisonPane([{run: a, name: 'A', validation: scored},
      {run: b, name: 'B', validation: labelsOnly}], 'accuracy', () => {}, () => {});
    try {
      expect(pane.chartKind(), 'roc');
      expect(`${pane.shownCurves().length} ${pane.shownCurves().includes(b)}`, '2 true', 'the point is not charted');
      expect(`${pane.chartColumns().includes('Mark')} ${pane.chartColumns().includes('Size')}`, 'false true');
      pane.highlight(b);
      expect(`${pane.shownCurves().length} ${pane.shownCurves()[0] === b}`, '1 true',
        'a hover did not show the point alone');
    } finally {
      pane.detach();
    }
  });

  test('The heat map is the content\'s chart grid, which its row fits; curves give none', async () => {
    const metrics = {train: {}, validation: {accuracy: 0.9, auc: 1}};
    const paneOf = (classes: string[]) => new ComparisonPane(['A', 'B'].map((name, i) => ({
      run: sessionRun(i + 1, {metrics, twoClasses: classes.length === 2}), name,
      validation: validationOf(classifierModel(name, classes, true))})), 'accuracy', () => {}, () => {});
    const heat = paneOf(['x', 'y', 'z']);
    const roc = paneOf(['F', 'M']);
    try {
      const grid = heat.content.chartGrid ?? null;
      expect(`${heat.chartKind()} ${heat.content.chart.contains(grid)} ${grid === heat.content.metricsGrid}`,
        'heat true false');
      expect(`${roc.chartKind()} ${roc.content.chartGrid === undefined}`, 'roc true');
    } finally {
      heat.detach();
      roc.detach();
    }
  });

  test('CurvesChart: the leader over thin curves in their colours; a hover moves the emphasis; none keeps the look',
    async () => {
      const chartOf = (leader?: string) => {
        const frame = DG.DataFrame.fromColumns([DG.Column.fromStrings(MODEL, ['A', 'A', 'B', 'B', 'C']),
          DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x', [0, 1, 0, 1, 0.5]),
          DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', [0, 1, 0, 0.8, 0.5]),
          DG.Column.fromList(DG.COLUMN_TYPE.INT, ORDER, [0, 1, 2, 3, 4])]);
        const rows: [number, number][] = [[0, 2], [2, 4], [4, 5]];
        return new CurvesChart(frame, 'x', 'y', ['A', 'B', 'C'].map((label, i) =>
          ({key: label, label, color: DG.Color.getCategoricalColor(i), rows: rows[i]})), () => {}, leader);
      };
      const state = (chart: CurvesChart<string>) => {
        const colors = JSON.parse(chart.frame.getCol(MODEL).getTag(DG.TAGS.COLOR_CODING_CATEGORICAL) ?? '{}');
        return `${chart.emphasizedKey()} ${['A', 'B', 'C'].map((l, i) =>
          toneOf(colors[l], DG.Color.getCategoricalColor(i))).join()} ${chart.viewer.props.linesWidth}`;
      };
      const led = chartOf('A');
      const plain = chartOf();
      try {
        expect(state(led), 'A full,full,full 1.5', 'the leader is not emphasized over thin curves in their colours');
        led.fade('B');
        expect(state(led), 'B faded,full,faded 1.5', 'a chart hover did not bring its curve forward');
        led.fade(undefined);
        led.showOnly('C');
        expect(state(led), 'C full,full,full 1.5', 'a grid hover did not bring its point forward');
        led.showOnly(undefined);
        expect(state(led), 'A full,full,full 1.5', 'leaving did not give the emphasis back to the leader');
        expect(state(plain), 'undefined full,full,full 3', 'a chart without a leader changed its look');
        plain.fade('B');
        expect(state(plain), 'undefined faded,full,faded 3', 'a chart without a leader no longer fades as before');
      } finally {
        led.detach();
        plain.detach();
      }
    });

  test('The ROC and REC charts emphasize the Rank by leader, a point too; none without its value or its curve',
    async () => {
      const metrics = {train: {}, validation: {accuracy: 0.95, auc: 1}};
      const scored = validationOf(classifierModel('A', ['F', 'M'], true));
      const {probabilities, ...labelsOnly} = validationOf(classifierModel('B', ['F', 'M'], true));
      expect(probabilities !== undefined, true, 'the fixture has no probabilities to drop');
      const [a, b, c] = [sessionRun(1, {metrics}), sessionRun(2, {metrics}), sessionRun(3, {metrics})];
      const paneOf = (models: ComparisonModel[], metric: MetricId = 'accuracy') =>
        new ComparisonPane(models, metric, () => {}, () => {});
      const regression = {train: {}, validation: {mae: 1, rmse: 1}};
      const recRuns = [1, 2].map((n) => sessionRun(n, {metrics: regression, task: 'regression'}));
      const panes = [
        paneOf([{run: a, name: 'A', validation: scored}, {run: b, name: 'B', validation: labelsOnly}]),
        paneOf([{run: b, name: 'B', validation: labelsOnly}, {run: a, name: 'A', validation: scored}]),
        paneOf([{run: a, name: 'A', validation: scored}, {run: b, name: 'B', validation: labelsOnly}], 'f1'),
        paneOf([{run: c, name: 'C'}, {run: a, name: 'A', validation: scored}]),
        paneOf(recRuns.map((run, i) => ({run, name: `R${i}`,
          validation: validationOf(regressionModel(`R${i}`, [[1, 2], [3, 4]]))})), 'mae'),
      ];
      try {
        const [first, point, unvalued, uncharted, rec] = panes;
        expect(`${first.emphasizedCurve() === a} ${point.emphasizedCurve() === b} ${unvalued.emphasizedCurve()} ` +
          `${uncharted.emphasizedCurve()} ${rec.chartKind()} ${rec.emphasizedCurve() === recRuns[0]}`,
        'true true undefined undefined rec true');
        first.highlight(b, true);
        expect(first.emphasizedCurve() === b, true, 'a chart hover did not bring the point forward');
        first.highlight(undefined);
        expect(first.emphasizedCurve() === a, true, 'leaving did not give the emphasis back to the leader');
      } finally {
        for (const pane of panes)
          pane.detach();
      }
    });

  test('A chart hover fades every other curve of the ROC and REC charts, the leader too, in an opaque colour',
    async () => {
      const metrics = {train: {}, validation: {accuracy: 0.95, auc: 1}};
      const runs = [1, 2, 3].map((n) => sessionRun(n, {metrics}));
      const regression = {train: {}, validation: {mae: 1, rmse: 1}};
      const recRuns = [1, 2, 3].map((n) => sessionRun(n, {metrics: regression, task: 'regression'}));
      const roc = new ComparisonPane(runs.map((run, i) => ({run, name: `C${i}`,
        validation: validationOf(classifierModel(`C${i}`, ['F', 'M'], i !== 1))})), 'accuracy', () => {}, () => {});
      const rec = new ComparisonPane(recRuns.map((run, i) => ({run, name: `R${i}`,
        validation: validationOf(regressionModel(`R${i}`, [[1, 2 + i], [3, 4 + i]]))})), 'mae', () => {}, () => {});
      const colorsOf = (pane: ComparisonPane): {[category: string]: number} =>
        JSON.parse(pane.chartViewer()?.dataFrame.getCol(MODEL).getTag(DG.TAGS.COLOR_CODING_CATEGORICAL) ?? '{}');
      try {
        for (const [pane, last] of [[roc, runs[2]], [rec, recRuns[2]]] as const) {
          const atRest = colorsOf(pane);
          pane.highlight(last, true);
          expect(pane.emphasizedCurve() === last, true, `${pane.chartKind()}: the hovered curve is not emphasized`);
          const colors = colorsOf(pane);
          // The plot draws dots opaque and translucent points add up: a fade by alpha left dense curves in full colour.
          expect(`${pane.chartKind()} ${Object.keys(atRest).map((c) => toneOf(colors[c], atRest[c])).join()}`,
            `${pane.chartKind()} faded,faded,full`, 'a chart hover left a curve in full or translucent colour');
        }
      } finally {
        roc.detach();
        rec.detach();
      }
    });

  test('Regression: REC curves; a grid hover shows one curve, a chart hover fades the others', async () => {
    const cars = await openDemoTable('System:DemoFiles/cars.csv', 'comparison');
    await withKeptModels({}, async () => {
      const view = await openTrainView(cars);
      try {
        const price = cars.getCol('price');
        const features = defaultFeatures(cars, price);
        const all = await trainPinned(view, () => {
          view.targetInput.value = price;
          view.featuresInput.value = features;
        }, (t) => t.run?.targetName === 'price' && t.run.featureNames.length === features.length);
        const fewer = features.slice(0, Math.max(1, features.length - 1));
        const other = await trainPinned(view, () => view.featuresInput.value = fewer,
          (t) => t.run?.targetName === 'price' && t.run.featureNames.length === fewer.length);
        await toggle(view, all);
        await toggle(view, other);
        const pane = comparisonOf(view);
        expect(pane.chartKind(), 'rec');
        const both = (runs: SessionRun[]) => runs.length === 2 && runs.includes(all) && runs.includes(other);
        expect(both(pane.shownCurves()), true, 'not every curve is shown');
        pane.highlight(other);
        const shown = pane.shownCurves();
        expect(shown.length === 1 && shown[0] === other, true, 'a grid hover did not show only its curve');
        expect(`${pane.unfadedCurve()}`, 'undefined', 'a grid hover faded the curves');
        pane.highlight(other, true);
        expect(`${both(pane.shownCurves())} ${pane.unfadedCurve() === other}`, 'true true',
          'a chart hover did not keep every curve and fade the others');
        pane.highlight(undefined);
        expect(`${both(pane.shownCurves())} ${pane.unfadedCurve()}`, 'true undefined', 'leaving did not clear it');
        expect(pane.emphasizedCurve() === view.modelCards.checked[0], true, 'the first row\'s curve is not emphasized');
        pane.rankBy('rmse');
        const ranked = comparisonOf(view);
        expect(`${ranked !== pane} ${ranked.emphasizedCurve() === view.modelCards.checked[0]}`, 'true true',
          'a Rank by change did not rebuild the chart with the new first row emphasized');
      } finally {
        await closeTrainView(view, [cars]);
      }
    });
  }, {timeout: TIMEOUT});

  test('A found and a hand model: the optimism insight; same-method names by order; a new Find leaves',
    async () => {
      const iris = await openIris();
      await withKeptModels({}, async () => {
        const view = await openTrainView(iris);
        try {
          await findBest(view, ['LDA', 'Naive Bayes']);
          const [found] = view.modelCards.found;
          if (found === undefined)
            throw new Error('Find listed no found model');
          const [hand] = await pinMethods(view, ['Decision Tree']);
          await toggle(view, found);
          await toggle(view, hand);
          expect(comparisonOf(view).insights().some((i) =>
            i.text.startsWith(`${view.modelCards.nameOf(found)} came from Find or Tune`)), true,
          comparisonOf(view).insights().map((i) => i.text).join(' | '));
          const twin: SessionRun = {...found, number: view.runs.length + 100, search: undefined,
            settingsStatus: 'Default'};
          view.modelCards.pin(twin);
          expect(`${view.modelCards.nameOf(found)}|${view.modelCards.nameOf(twin)}`,
            `${found.engine.name}|${found.engine.name} (1)`);
          view.modelCards.unpin(twin);

          await toggle(view, hand);
          const [, other] = view.modelCards.found;
          if (other === undefined)
            throw new Error('Find listed one found model');
          await toggle(view, other);
          expect(comparingOf(view), '2', 'two found rows are not compared');
          await findBest(view, ['LDA', 'Naive Bayes']);
          expect(`${comparingOf(view)} ${view.comparison === undefined}`, 'null true');
        } finally {
          await closeTrainView(view, [iris]);
        }
      });
    }, {timeout: TIMEOUT * 2});
});

const REGRESSION = {task: 'regression' as const, isTwoClasses: false, targetName: 'y'};
const CLASSES = {task: 'classification' as const, isTwoClasses: false, targetName: 'c'};
const AS_GOOD = 'within the error of the measurement.';
const CHOOSE = 'Choose between them by speed or simplicity.';
const NOT_TESTED = 'The differences between the models were not tested: that needs the same K-fold split, 5 or more ' +
  'folds, for every model.';
const HOVER = 'Hover a model\'s Quality in Compared models for its reason.';
const NO_OPTIONS = {preprocessingInfo: [], postprocessingInfo: []};

/** Five folds of ten rows, each error [error]. */
function constantErrors(error: number): number[][] {
  return foldErrors([error, error, error, error, error]);
}

/** A fold of ten rows per value of [errors], each row that error. */
function foldErrors(errors: number[]): number[][] {
  return errors.map((e) => Array.from({length: 10}, () => e));
}

function validationOf(m: ComparedModel): KeptValidation {
  if (m.validation === undefined)
    throw new Error(`${m.label} has no validation`);
  return m.validation;
}

/** A regression model whose fold j predicts [errors][j] above a target of 0, with its validation MAE and RMSE. */
function regressionModel(label: string, errors: number[][]): ComparedModel {
  const all = errors.flat();
  const fold = Int32Array.from(errors.flatMap((e, j) => e.map(() => j)));
  const validation: KeptValidation = {task: 'regression', actual: DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y',
    all.map(() => 0)), prediction: DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'p', all), fold, options: NO_OPTIONS,
  tableRows: null, scheme: 'kfold', folds: errors.length, skippedRows: 0};
  const mae = all.reduce((s, e) => s + Math.abs(e), 0) / all.length;
  const rmse = Math.sqrt(all.reduce((s, e) => s + e * e, 0) / all.length);
  return {label, method: label, origin: 'hand', metrics: {train: {}, validation: {mae, rmse}}, validation};
}

/** A classifier over five folds of four rows per class of [classes]: either right labels with flat probabilities,
 * or one wrong label per fold with each row's own class at probability 1. */
function classifierModel(label: string, classes: string[], isRanking: boolean): ComparedModel {
  const actual = Array.from({length: 5}, () => classes.flatMap((c) => [c, c, c, c])).flat();
  const fold = Int32Array.from(actual, (_, i) => Math.floor(i / (4 * classes.length)));
  const labels = actual.map((c, i) => isRanking && i % (4 * classes.length) === 0 ? classes[1] : c);
  const probabilities = {classes, columns: classes.map((c) => DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, `proba_${c}`,
    actual.map((a) => isRanking ? (a === c ? 1 : 0) : 1 / classes.length)))};
  const positiveClass = classes.length === 2 ? {positiveClass: classes[0]} : {};
  const validation: KeptValidation = {task: 'classification', actual: DG.Column.fromStrings('y', actual),
    prediction: DG.Column.fromStrings('p', labels), probabilities, fold, options: NO_OPTIONS, tableRows: null,
    scheme: 'kfold', folds: 5, skippedRows: 0, ...positiveClass};
  const accuracy = labels.filter((l, i) => l === actual[i]).length / labels.length;
  return {label, method: label, origin: 'hand', validation,
    metrics: {train: {}, validation: {accuracy, auc: isRanking ? 1 : 0.5}}};
}

/** A classifier known by its record only: no kept validation. */
function recordOnly(label: string): ComparedModel {
  return {label, method: label, origin: 'hand', metrics: {train: {}, validation: {accuracy: 0.5}}};
}

/** A quality of [state] by [rule] and [metric] at 0.297 on the validation rows, a naive model at 0. */
function stateQuality(state: QualityState, metric: PrimaryMetric, rule: Quality['rule'] = 'lowLevel'): Quality {
  return {state, rule, metric, split: 'validation', evaluated: 0.297, train: 0.297, dummy: 0,
    dummyTrain: 0, isEstimated: false};
}

function ineffectiveQuality(majorityClass: string): Quality {
  return {state: 'ineffective', rule: 'noGain', metric: 'balancedAccuracy', split: 'validation', train: 0.5,
    dummy: 0.5, dummyTrain: 0.5, isEstimated: false, majorityClass};
}
