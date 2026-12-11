import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import dayjs from 'dayjs';
import {after, before, category, expect, expectArray, expectFloat, test, waitUntil, waitUntilAsync}
  from '@datagrok-libraries/test/src/test';
import {loadModel} from '../apply/apply-model';
import {exactMapping} from '../apply/column-matching';
import {PANEL_TABLE_MODELS} from '../constants';
import {CHECK_METHOD} from '../engines/check-method';
import {defaultHyperparameters, enabledRules, Engine, hyperparametersOf, isEnabled, isServerEngine,
  visibleHyperparametersOf} from '../engines/engine';
import {errorMessage, ForgeError} from '../forge-error';
import {forgeDb} from '../generated/db';
import {Curves, METRIC_LABELS, MetricValues} from '../metrics/metrics';
import {deleteModel} from '../storage/model-store';
import {evaluationInsights, qualityInsights} from '../training/insights';
import {storedQualityOf} from '../training/stored-quality';
import {DEFAULT_VALIDATION} from '../training/k-fold';
import {KeptLimits, keptLimits, KeptModels} from '../training/kept-models';
import {CandidateRecord, directionOf, SearchRecord, searchSpaceOf} from '../training/search';
import {metricsRecordOf, trainingEngines} from '../training/train-model';
import {modelLabels} from '../ui/apply-model-dialog';
import {ButtonGate} from '../ui/button-gate';
import {EvaluationView} from '../ui/evaluation-view';
import {FIND_KEY, FindSettings, MethodEntry} from '../ui/find-settings';
import {ForgeApp} from '../ui/forge-app';
import {TIME, TRIALS} from '../ui/limit-inputs';
import {MetricsSummary, MetricsTable, tinyValueText} from '../ui/metrics-table';
import {ModelCards} from '../ui/model-cards';
import {RunInfo} from '../ui/run-info';
import {ModelGrid} from '../ui/model-grid';
import {isSameInputs, isSameModel, RunInputs, RunsPanel, SessionRun} from '../ui/runs-panel';
import {ForgeModelHandler} from '../ui/model-handler';
import {PreparationInputs} from '../ui/preparation-inputs';
import {PanelKey, ResultKind, resultsLayout} from '../ui/results-layout';
import {ResultsPane} from '../ui/results-pane';
import {buildShown, markCurves, PanelSource, refillShown, releaseShown, ResultsData, sourceLineOf,
  WrongPredictionsState} from '../ui/results-viewers';
import {FoundSearch, SearchResults} from '../ui/search-results';
import {SEARCH_TEXTS, TrainPanes} from '../ui/train-panes';
import {AUTO, SHOWN_RUN, TrainView} from '../ui/train-view';
import {AUTO_TUNE, MANUAL, SearchStore, TuneSettings} from '../ui/tune-settings';
import {ValidationInputs} from '../ui/validation-inputs';
import {balloonWith, cancelAtGate, cancelOnceShown, clearTestGalleryStorage, columnsOf, comparedRows, deferred,
  deleteRunsOf, demoDemog, edaEngine, emptyEngine, EngineGate, expectHeader, expectReleased,
  expectSettings, failingFits, framesSharing, gatedFits, legendLayout, insertModelRow, instantEngine, MEASUREMENTS,
  NO_PREPARATION_STEPS, openIris, openSolubility, runsOf, saveIrisModel, sessionRun, slowEngine, stuckEngine, svm,
  taskBarEntry,
  twoClassTable, unbalancedIris, useTestGalleryStorage, valuesOf, modelTipLine, unsteadySizes, withEngine, xgboost}
  from './test-data';

const WAIT_MS = 20000;
const TIMEOUT = 60000;
const STUCK = 'forge-test-stuck';

/** The installed methods and {@link stuckEngine} [STUCK] answering [answer]. */
const withStuck = (answer: Promise<unknown>, calls?: {count: number}): Engine[] =>
  withEngine(stuckEngine(STUCK, answer, calls), trainingEngines().engines.filter((e) => !isServerEngine(e)));

/** The installed methods with XGBoost still retraining live, its train calls waiting for [gate]. */
const withGatedXgboost = (gate: EngineGate): Engine[] =>
  withEngine({...slowEngine(xgboost(), gate), isLiveUpdate: true});

const expectJson = (actual: unknown, expected: unknown) => expect(JSON.stringify(actual), JSON.stringify(expected));

/** The readiness attributes of the results of [view]: `<aria-busy>/<aria-invalid>`. */
const resultsState = (view: DG.ViewBase, results = view.root.querySelector('.forge-train-results')) =>
  `${results?.getAttribute('aria-busy')}/${results?.getAttribute('aria-invalid')}`;
/** The run whose result the results of [view] show (`SHOWN_RUN`), or null. */
const shownRun = (view: DG.ViewBase) =>
  view.root.querySelector('.forge-train-results')?.getAttribute(SHOWN_RUN) ?? null;
const resultsText = (view: TrainView) => view.root.querySelector('.forge-train-results')?.textContent ?? '';
/** What [view] is doing, for the message of a wait that failed. */
const trainState = (view: TrainView) => `training ${view.isTraining}, results ${resultsState(view)}, method ` +
  `${view.methodInput.value}, last training ${view.lastTraining?.engine.name ?? 'none'}`;
/** [view] is checked, trains nothing and shows what it has. */
const isSettled = (view: TrainView) => !view.isTraining && resultsState(view).startsWith('false/');

/** Opens the Train view on [table] (with the [discovered] methods instead of the installed ones when given) and waits
 * for the training it starts by itself. */
async function openTrainView(table: DG.DataFrame, discovered?: Engine[]): Promise<TrainView> {
  const view = await TrainView.create(table, null, discovered);
  grok.shell.addView(view);
  await awaitTrained(view);
  return view;
}

type Training = NonNullable<TrainView['lastTraining']>;

/** Waits for a training of [view] other than [before] that [isWanted] accepts. */
async function awaitTrained(view: TrainView, before?: Training, isWanted: (t: Training) => boolean = () => true):
  Promise<void> {
  await waitUntil(() => view.lastTraining !== undefined && view.lastTraining !== before &&
    isWanted(view.lastTraining) && isSettled(view), () => `No new training: ${trainState(view)}`, TIMEOUT);
}

/** Applies [change] to [view] and waits for the training it starts: a change drops `lastTraining` at once, and the
 * training comes after the check's debounce. */
async function retrain(view: TrainView, change: () => void, isWanted?: (t: Training) => boolean): Promise<void> {
  const before = view.lastTraining;
  change();
  await awaitTrained(view, before, isWanted);
}

/** Closes [view], waits until no training of it is left, then deletes the runs of [tables]. */
async function closeTrainView(view: TrainView, tables: DG.DataFrame[]): Promise<void> {
  view.close();
  await waitUntil(() => !view.isTraining, 'A training outlives the view', TIMEOUT);
  await deleteRunsOf(tables);
}

/** What **Wrong predictions** of [view]'s classifier shows; a regression fails the test. */
function wrongPaneState(view: TrainView): Parameters<typeof TrainPanes.wrongLineOf>[0] {
  const state = view.resultsPane.wrongPredictions;
  if (state.kind === 'regression')
    throw new Error('A regression has no Wrong predictions');
  return state;
}

const isDisabled = (button: HTMLElement) => button.classList.contains('d4-disabled');
const isShown = (element: HTMLElement) => element.style.display !== 'none';
/** Every input of [view]'s form: the data, the method, the preparation, the output, the validation and the method's
 * settings. */
const formInputsOf = (view: TrainView) => [view.tableInput, view.targetInput, view.featuresInput, view.methodInput,
  ...view.preparationInputs.inputs, ...view.outputInputs.inputs, ...view.validationInputs.inputs,
  ...view.hyperparameterInputs.values()];
const formStates = (view: TrainView) => formInputsOf(view).map((input) => `${input.caption} ${input.enabled}`);
/** The enabled inputs of [view]'s form and Settings, then the enabled controls of Search options. */
const enabledInputs = (view: TrainView) => [...[...formInputsOf(view), ...view.tuneSettings.inputs]
  .filter((input) => input.enabled).map((input) => input.caption),
...view.tuneSettings.controls.filter((c) => !c.disabled).map((c) => c.getAttribute('aria-label') ?? c.className)];
/** **Train** is laid out: its row under the inputs is shown. */
const isTrainShown = (view: TrainView) => view.trainButton.offsetParent !== null;

/** Opens the Train view on [table] with SVM as a gated {@link slowEngine} and [target], trains it ([train]) once Train
 * is offered, cancels the training from the task bar at the gate, runs [check] and closes the view. */
async function cancelledSvmTraining(table: DG.DataFrame, target: string, check: (view: TrainView) => Promise<void>,
  train = (view: TrainView) => view.train()): Promise<void> {
  const gate = new EngineGate();
  const view = await TrainView.create(table, 'SVM', withEngine(slowEngine(svm(), gate)));
  view.targetInput.value = table.getCol(target);
  grok.shell.addView(view);
  try {
    await waitUntil(() => isTrainShown(view) && !isDisabled(view.trainButton),
      () => `Train is not offered for SVM: ${trainState(view)}`, WAIT_MS);
    await cancelAtGate(gate, train(view), () => cancelOnceShown('Training SVM model', WAIT_MS));
    await check(view);
  } finally {
    gate.open();
    await closeTrainView(view, [table]);
  }
}

/** The tooltip overlays the platform keeps over the disabled [button]. */
function overlaysOf(button: HTMLElement): HTMLElement[] {
  const rect = button.getBoundingClientRect();
  return Array.from(document.querySelectorAll<HTMLElement>('.d4-tooltip-overlays > span')).filter((o) => {
    const r = o.getBoundingClientRect();
    return Math.abs(r.left - rect.left) < 1 && Math.abs(r.top - rect.top) < 1;
  });
}

/** The value of the hyperparameter input [name] of [view] becomes [value]. */
function setHyperparameter(view: TrainView, name: string, value: number): void {
  const input = view.hyperparameterInputs.get(name);
  if (input === undefined)
    throw new Error(`No ${name} input`);
  input.value = value;
}

/** The platform grid inside [root] whose table has the column [column]. */
function gridWith(root: HTMLElement, column: string): DG.Grid {
  for (const element of Array.from(root.querySelectorAll('.d4-grid'))) {
    const grid: unknown = DG.toJs(DG.Widget.find(element));
    if (grid instanceof DG.Grid && grid.dataFrame.col(column) !== null)
      return grid;
  }
  throw new Error(`No grid with the column ${column}`);
}

/** The texts of the bullet lines of the [lists] under [root]. */
const bulletsOf = (root: HTMLElement, lists = 'ul') =>
  Array.from(root.querySelectorAll(`${lists} > li`), (li) => li.textContent ?? '');

/** The texts of the Insights & Tips items under [root], in order. */
const insightTexts = (root: HTMLElement) =>
  Array.from(root.querySelectorAll('.forge-insights .forge-insight'), (item) => item.textContent ?? '');

/** Picks [value] in [select], as the user does. */
function pick(select: HTMLSelectElement, value: string): void {
  select.value = value;
  select.dispatchEvent(new Event('change', {bubbles: true}));
}

/** The hooks of a category whose tests open a Models view or read or write the settings it keeps: the tests' own
 * gallery storage, emptied after the category. */
function testStorageHooks(): void {
  before(async () => {
    useTestGalleryStorage();
  });
  after(async () => {
    clearTestGalleryStorage();
  });
}

category('UI', () => {
  testStorageHooks();

  test('the core\'s entry points exist; Forge has no menu, app or view function of its own', async () => {
    for (const name of ['forgeTrain', 'forgeApply', 'forgeModels']) {
      const func = DG.Func.find({package: 'Forge', name})[0];
      if (func === undefined)
        throw new Error(`${name} is not registered`);
      expect(!func.topMenu, true, `Unexpected top menu of ${name}: ${func.topMenu}`);
    }
    const app = DG.Func.find({package: 'Forge', name: 'forgeApp'});
    expect(app.length, 1);
    expectArray(app[0].outputs.map((p) => p.propertyType), [DG.TYPE.VIEW]);
    const inputs = DG.Func.find({package: 'Forge', name: 'applyModel'})[0]?.inputs.map((p) => p.name) ?? [];
    expectArray(inputs, ['model', 'table', 'columnNamesMap', 'showProgress']);
    expect(DG.Func.find({package: 'Forge', tags: [DG.FUNC_TYPES.APP]}).length, 0);
    expect(DG.Func.find({package: 'Forge', tags: ['view']}).length, 0);
  });

  test('a change during a training supersedes it without a run row', async () => {
    const iris = await openIris();
    const gate = new EngineGate();
    const view = await TrainView.create(iris, null, withGatedXgboost(gate));
    grok.shell.addView(view);
    try {
      await waitUntil(() => view.isTraining, () => `The view does not train by itself: ${trainState(view)}`, WAIT_MS);
      await retrain(view, () => {
        view.targetInput.value = iris.getCol('Petal.Length');
        view.featuresInput.value = columnsOf(iris, ['Sepal.Length', 'Sepal.Width', 'Petal.Width']);
        gate.open();
      }, (t) => t.result.task === 'regression');
      const recorded = await runsOf([iris]);
      expectArray(recorded.map((r) => `${r.status} ${r.target_name}`), ['completed Petal.Length']);
    } finally {
      gate.open();
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('a cancelled training is recorded as cancelled and leaves nothing to save', async () => {
    const table = twoClassTable(100);
    await cancelledSvmTraining(table, 'label', async (view) => {
      await waitUntil(() => !view.isTraining, 'The cancelled training does not end', WAIT_MS);
      expect(resultsState(view), 'false/true');
      expectArray((await runsOf([table])).map((r) => `${r.status} ${r.engine_name}`), ['cancelled SVM']);
      expect(view.lastTraining === undefined && isDisabled(view.saveButton), true, 'A cancelled training is saveable');
    });
  }, {timeout: TIMEOUT});

  test('Train view drops the old form\'s subscriptions on a Table change', async () => {
    const tables = [grok.shell.addTable(await openIris()), grok.shell.addTable(await openIris())];
    const view = await openTrainView(tables[0]);
    try {
      const oldData = view.groups[0];
      const oldFeatures = view.featuresInput;
      const subCount = view.subs.length;
      for (const table of [tables[1], tables[0]]) {
        const features = view.featuresInput;
        view.tableInput.value = table;
        await waitUntil(() => view.featuresInput !== features, 'The form was not rebuilt', WAIT_MS);
      }
      expect(view.subs.length, subCount);

      const failing = () => 'forge-test-problem';
      for (const [group, input] of [[oldData, oldFeatures], [view.groups[0], view.featuresInput]] as const) {
        group.setExpanded(false);
        input.addValidator(failing);
        input.validate();
      }
      await waitUntil(() => view.groups[0].isExpanded, 'The current Data group does not open on an error', WAIT_MS);
      expect(oldData.isExpanded, false, 'A replaced form still opens its group on an error');
    } finally {
      await closeTrainView(view, tables);
      for (const table of tables)
        grok.shell.closeTable(table);
    }
  }, {timeout: TIMEOUT});

  test('a disabled ButtonGate keeps one overlay', async () => {
    let reason = 'forge-test-reason-0';
    const button = ui.button('forge-test-gate', () => {});
    const gate = new ButtonGate(button, () => reason);
    document.body.append(button);
    try {
      for (let i = 1; i <= 5; i++) {
        gate.update();
        reason = `forge-test-reason-${i}`;
      }
      gate.update();
      // The overlay takes the button's place on the platform's next 100 ms tick; reads 150 ms apart span a later tick.
      let last = -1;
      await waitUntil(() => {
        const count = overlaysOf(button).length;
        const held = count > 0 && count === last;
        last = count;
        return held;
      }, () => `The overlays over the disabled button do not settle: ${last}`, WAIT_MS, 150);
      expect(overlaysOf(button).length, 1);
    } finally {
      button.remove();
    }
  });
});

category('UI: Train', () => {
  testStorageHooks();

  test('openFor leaves a hidden context panel hidden', async () => {
    const table = grok.shell.addTable(twoClassTable(100));
    const wasShown = grok.shell.windows.showContextPanel;
    grok.shell.windows.showContextPanel = false;
    let view: TrainView | undefined;
    try {
      view = await TrainView.openFor(table, null, [instantEngine()]);
      if (view === undefined)
        throw new Error('The Train view did not open');
      await awaitTrained(view);
      expect(grok.shell.windows.showContextPanel, false, 'The Train view opened the context panel');
    } finally {
      if (view !== undefined)
        await closeTrainView(view, [table]);
      grok.shell.closeTable(table);
      grok.shell.windows.showContextPanel = wasShown;
    }
  }, {timeout: TIMEOUT});

  test('Forge Check: checking a molecule feature switches Method to the method that takes it', async () => {
    const table = await openSolubility();
    const view = await openTrainView(table);
    try {
      view.featuresInput.value = [table.getCol('smiles')];
      view.targetInput.value = table.getCol('SOL');
      await waitUntil(() => view.methodInput.value === CHECK_METHOD, `Method is ${view.methodInput.value}`, WAIT_MS);
      await waitUntilAsync(async () => (await runsOf([table])).some((r) => r.engine_name === CHECK_METHOD &&
        r.status === 'completed'), `No completed run of ${CHECK_METHOD}`, TIMEOUT / 2);
      expect(view.methodInput.items.includes('XGBoost'), false, view.methodInput.items.join(', '));
      expect(isShown(view.preparationInputs.group.root), false, 'Preparation is shown');
      expect(isShown(view.outputInputs.group.root), false, 'Output is shown');
      expect(balloonWith('cannot learn') === null, true, 'A balloon named a refused method');
    } finally {
      await closeTrainView(view, [table]);
    }
  }, {timeout: TIMEOUT});

  test('Forge Check: a chosen method that does not take a molecule feature says so', async () => {
    const table = await openSolubility();
    const view = await TrainView.create(table, 'XGBoost');
    grok.shell.addView(view);
    const refusal = `XGBoost cannot learn from Molecule features. Uncheck: smiles. ${CHECK_METHOD} is chosen for now.`;
    try {
      await awaitTrained(view);
      view.featuresInput.value = [table.getCol('smiles'), table.getCol('MolLogP')];
      await waitUntil(() => balloonWith(refusal) !== null, 'No balloon for the refused method', WAIT_MS);
      await waitUntil(() => view.methodInput.value === CHECK_METHOD, `Method is ${view.methodInput.value}`, WAIT_MS);
    } finally {
      await closeTrainView(view, [table]);
    }
  }, {timeout: TIMEOUT});

  test('a training superseded while its task-bar progress is shown writes no run', async () => {
    const iris = await openIris();
    const gate = new EngineGate();
    const view = await TrainView.create(iris, null, withGatedXgboost(gate));
    grok.shell.addView(view);
    const progressShown = () => taskBarEntry('Training XGBoost model') !== undefined;
    try {
      await waitUntil(() => view.isTraining && progressShown(),
        () => `XGBoost does not train with a progress: ${trainState(view)}`, WAIT_MS);
      expect(resultsText(view).includes('Training XGBoost'), false, 'Results names the training');
      await retrain(view, () => {
        setHyperparameter(view, 'maxDepth', 2);
        gate.open();
      });
      const recorded = await runsOf([iris]);
      expectArray(recorded.map((r) => `${r.status} ${r.engine_name} ${r.hyperparameters?.maxDepth}`),
        ['completed XGBoost 2']);
      expect(shownRun(view), recorded[0].id, 'The results show another run than the one recorded');
    } finally {
      gate.open();
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('a cancel unlocks the form; a training completed after a cancelled one clears the invalid mark', async () => {
    const demog = demoDemog(200);
    let before: string[] = [];
    await cancelledSvmTraining(demog, 'sex', async (view) => {
      expect(`${view.runs[0]?.status} ${resultsState(view)}`, 'cancelled false/true',
        'The cancel came after the training ended');
      expectArray(formStates(view), before);
      await view.train();
      await waitUntil(() => resultsState(view).startsWith('false/'), () => `The results stay busy: ${trainState(view)}`,
        WAIT_MS);
      expect(`${view.runs[0]?.status} ${resultsState(view)}`, 'completed false/false');
      expect(shownRun(view), view.lastTraining?.runId ?? null, 'The results show another run than the last training');
    }, (view) => {
      before = formStates(view);
      const training = view.train();
      expectArray(enabledInputs(view), []);
      return training;
    });
  }, {timeout: TIMEOUT});

  test('ValidationInputs: the schemes of the target\'s task, Folds or Test fraction, Split seed with Shuffle',
    async () => {
      const v = new ValidationInputs(() => {});
      expect(v.group.isExpanded, false, 'Validation starts expanded');
      expectArray(v.scheme.items, ['K-fold, stratified', 'K-fold', 'Hold-out']);
      expectArray([v.scheme.value, v.folds.value, v.testFraction.value, v.shuffle.value, v.seed.value],
        ['K-fold, stratified', 5, 0.2, true, 42]);
      expect(isShown(v.folds.root) && !isShown(v.testFraction.root), true, 'Folds is hidden or Test fraction shown');

      v.shuffle.value = false;
      expect(`${v.seed.enabled} ${v.settings().shuffle}`, 'false false', 'Split seed is enabled without Shuffle');
      v.shuffle.value = true;
      expect(v.seed.enabled, true, 'Split seed stays disabled with Shuffle');

      v.scheme.value = 'Hold-out';
      expect(!isShown(v.folds.root) && isShown(v.testFraction.root), true, 'Folds is shown for Hold-out');
      expect(v.settings().scheme, 'holdout');
      v.scheme.value = 'K-fold, stratified';
      v.update(DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', [1, 2, 3, 4]));
      expectArray(v.scheme.items, ['K-fold', 'Hold-out']);
      expect(`${v.scheme.value} ${v.settings().stratified}`, 'K-fold false');
      v.update(DG.Column.fromStrings('label', ['a', 'b', 'a', 'b']));
      expectArray(v.scheme.items, ['K-fold, stratified', 'K-fold', 'Hold-out']);
      expect(v.scheme.value, 'K-fold, stratified');
      const regression = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', [1, 2, 3, 4]);
      const classification = DG.Column.fromStrings('label', ['a', 'b', 'a', 'b']);
      v.scheme.value = 'K-fold';
      v.update(regression);
      v.update(classification);
      expect(v.scheme.value, 'K-fold', 'the classification\'s K-fold is not given back');
      v.update(regression);
      v.scheme.value = 'Hold-out';
      v.update(classification);
      expect(v.scheme.value, 'Hold-out', 'the scheme picked for the regression is not kept');

      v.restore({...v.settings(), scheme: 'holdout'}, 7);
      expectArray([v.scheme.value, v.seed.value], ['Hold-out', 7]);
    });

  test('enabledRules of EDA\'s SVM: the settings each kernel and task use', async () => {
    const engine = svm();
    const rules = enabledRules(engine) ?? {};
    const defaults = defaultHyperparameters(engine);
    const states = (kernel: string, task: 'classification' | 'regression', names: string[]) =>
      names.map((name) => `${name} ${isEnabled(rules, name, {...defaults, kernel}, task)}`);
    expect(visibleHyperparametersOf(engine).some((p) => p.name === 'seed'), false, 'SVM has a seed');
    expectArray(states('RBF', 'classification', ['gamma', 'degree', 'coef0', 'epsilon']),
      ['gamma true', 'degree false', 'coef0 false', 'epsilon false']);
    expectArray(states('Polynomial', 'classification', ['degree', 'coef0']), ['degree true', 'coef0 true']);
    expectArray(states('Linear', 'classification', ['gamma', 'degree', 'coef0']),
      ['gamma false', 'degree false', 'coef0 false']);
    expectArray(states('RBF', 'regression', ['epsilon']), ['epsilon true']);
  });

  test('a server method that does not answer does not hold back the training', async () => {
    const iris = await openIris();
    const view = await TrainView.create(iris, null, withStuck(new Promise(() => {})));
    view.checkTimeoutMs = 3000;
    grok.shell.addView(view);
    try {
      await awaitTrained(view);
      expect(view.methodInput.items.includes(STUCK), false, 'Method lists the method still checking');
      expectArray((await runsOf([iris])).map((r) => r.status), ['completed']);
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('a server method\'s late answer joins Method without retraining', async () => {
    const iris = await openIris();
    const answer = deferred<boolean>();
    const view = await TrainView.create(iris, null, withStuck(answer.promise));
    grok.shell.addView(view);
    try {
      await awaitTrained(view);
      const shown = shownRun(view);
      answer.resolve(true);
      await waitUntil(() => view.methodInput.items.includes(STUCK), 'The late method does not join Method', WAIT_MS);
      expect(view.isTraining, false, 'The late answer trains');
      expect(shownRun(view), shown, 'The results show another run');
      expect((await runsOf([iris])).length, 1, 'The late answer recorded a run');
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('a method that does not answer is not asked again', async () => {
    const iris = await openIris();
    const calls = {count: 0};
    const view = await TrainView.create(iris, null, withStuck(new Promise(() => {}), calls));
    view.checkTimeoutMs = 2000;
    grok.shell.addView(view);
    try {
      await awaitTrained(view);
      await waitUntil(() => view.silentMethods.has(STUCK), `${STUCK} is not marked silent`, WAIT_MS);
      await retrain(view,
        () => view.featuresInput.value = columnsOf(iris, ['Sepal.Length', 'Petal.Length', 'Petal.Width']));
      expect(calls.count, 1, 'The silent method was asked again');
      expect(balloonWith('did not answer') === null, true, 'A balloon names the silent method');
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('a chosen server method waits for its answer', async () => {
    const iris = await openIris();
    const answer = deferred<boolean>();
    const view = await TrainView.create(iris, STUCK, withStuck(answer.promise));
    grok.shell.addView(view);
    try {
      await waitUntil(() => resultsState(view) === 'true/false' &&
        resultsText(view).includes(`Waiting for ${STUCK} to check the data...`),
      () => `Results: ${resultsState(view)} ${resultsText(view)}`, WAIT_MS);
      expect(view.methodInput.value, STUCK);
      expect(view.lastTraining === undefined, true, 'The view trained before the method answered');
      expect((await runsOf([iris])).length, 0, 'A run was recorded before the method answered');
      answer.resolve(false);
      await waitUntil(() => balloonWith(`${STUCK} cannot learn from this selection; XGBoost is chosen for now.`) !==
        null, 'No balloon for the refusing method', WAIT_MS);
      await awaitTrained(view);
      expect(view.methodInput.value, 'XGBoost');
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('one action button after Validation: Train for a method that does not retrain live, none for a live one',
    async () => {
      const table = twoClassTable(100);
      const view = await TrainView.create(table, null, [{...instantEngine(), isLiveUpdate: false}]);
      grok.shell.addView(view);
      try {
        await waitUntil(() => isTrainShown(view) && !isDisabled(view.trainButton),
          () => `Train is not offered: ${trainState(view)}`, WAIT_MS);
        expect(view.trainButton.parentElement === view.tuneButton.parentElement &&
          view.tuneButton.parentElement === view.findButton.parentElement, true, 'the actions are not in one row');
        expect((view.groups[4].root.compareDocumentPosition(view.actionRow) & Node.DOCUMENT_POSITION_FOLLOWING) !== 0,
          true, 'the action row is not after Validation');
        expect(`${isShown(view.tuneButton)} ${isShown(view.findButton)}`, 'false false');
        const cards = view.modelCards;
        expect(cards.notTrained, 'forge-test-instant');
        expect(isDisabled(view.saveButton) && isDisabled(cards.addButton), true, 'Save or "+" is enabled untrained');
        expect(shownRun(view), null);

        await view.train();
        await waitUntil(() => isSettled(view), () => `The results stay busy: ${trainState(view)}`, WAIT_MS);
        expect(cards.notTrained === null, true, `the heading reads ${cards.notTrained} Not trained`);
        expect(isDisabled(view.saveButton) || isDisabled(cards.addButton), false, 'Save or "+" is disabled trained');

        view.featuresInput.value = [table.getCol('a')];
        expect(isDisabled(view.saveButton) && isDisabled(cards.addButton), true, 'Save or "+" stays after a change');
        await waitUntil(() => isSettled(view) && cards.notTrained !== null,
          () => `The heading does not read Not trained: ${trainState(view)}`, WAIT_MS);
        expect(cards.notTrained, 'forge-test-instant');
      } finally {
        await closeTrainView(view, [table]);
      }

      const live = twoClassTable(100);
      const liveView = await openTrainView(live, [instantEngine()]);
      try {
        expectArray([liveView.trainButton, liveView.tuneButton, liveView.findButton].map((b) => b.offsetParent),
          [null, null, null]);
      } finally {
        await closeTrainView(liveView, [live]);
      }
    }, {timeout: TIMEOUT * 2});
});

/** A text column of [rows] values made by [value]. */
const textOf = (rows: number, name: string, value: (i: number) => string) =>
  DG.Column.fromStrings(name, Array.from({length: rows}, (_, i) => value(i)));

/** A `forge-test-gaps-…` table of 300 rows: `x1` and `x2` with gaps (every 7th and every 11th row), `sex` when
 * [withText], and the class `cls`, which follows `x1`. */
function gappedTable(withText: boolean): DG.DataFrame {
  const rows = 300;
  const gapsEvery = (n: number) => Array.from({length: rows}, (_, i) => i).filter((i) => i % n === 0);
  const table = DG.DataFrame.fromColumns([
    DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x1', valuesOf(rows, (i) => i / 10, gapsEvery(7))),
    DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x2', valuesOf(rows, (i) => (i * 37) % 100 / 10, gapsEvery(11))),
    ...(withText ? [textOf(rows, 'sex', (i) => i % 2 === 0 ? 'M' : 'F')] : []),
    textOf(rows, 'cls', (i) => ['a', 'b', 'c'][Math.floor(i / 100)]),
  ]);
  table.name = `forge-test-gaps-${Date.now()}`;
  return table;
}

/** Sets Method to Auto in [view] and waits until Find is offered. */
async function chooseAuto(view: TrainView): Promise<void> {
  view.methodInput.value = AUTO;
  await waitUntil(() => isSettled(view) && !isDisabled(view.findButton),
    () => `Find is not offered: ${trainState(view)}`, WAIT_MS);
}

/** Finds the best of [methods] in two trials and waits until the view is settled. */
async function searchBest(view: TrainView, methods: string[]): Promise<void> {
  await view.startSearch('best', {metric: 'balancedAccuracy', strategy: 'equal', maxTrials: 2, methods});
  await waitUntil(() => isSettled(view), () => `The results stay busy: ${trainState(view)}`, TIMEOUT);
}

/** Sets Method to Auto in [view], finds the best of [methods] in two trials and waits until the view is settled. */
async function findBest(view: TrainView, methods: string[]): Promise<void> {
  await chooseAuto(view);
  await searchBest(view, methods);
}

category('UI: Preparation', () => {
  test('PreparationInputs: Missing values for gaps, One-hot encoding for text, Skip unique categories for ids',
    async () => {
      const rows = 40;
      const float = (name: string, value: (i: number) => number, nullRows: number[] = []) =>
        DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, name, valuesOf(rows, value, nullRows));
      const height = float('height', (i) => 150 + i, [3]);
      const weight = float('weight', (i) => 60 + i % 9);
      const sex = textOf(rows, 'sex', (i) => i % 2 === 0 ? 'M' : 'F');
      const race = textOf(rows, 'race', (i) => ['A', 'B', 'C'][i % 3]);
      const id = textOf(rows, 'id', (i) => `s${i}`);
      const preparation = new PreparationInputs(() => {}, () => null, []);
      const {oneHot, skipUniqueCategories} = preparation;
      /** The group, Missing values, One-hot encoding and Skip unique categories: shown or not. */
      const shown = () => [isShown(preparation.group.root), isShown(preparation.missingValues.choice.root),
        oneHot.visible, skipUniqueCategories.visible].join(' ');

      preparation.update([height, weight]);
      expect(shown(), 'true true false false', 'Numerical features with a gap');
      preparation.update([weight]);
      expect(shown(), 'false false false false', 'A numerical feature without gaps');
      preparation.update([height, weight, sex, race]);
      expect(shown(), 'true true true false', 'Text features of few categories');
      expect(oneHot.value, true, 'One-hot encoding is not checked for SEX and RACE');
      preparation.update([height, weight, sex, race, id]);
      expect(shown(), 'true true true true', 'An id among the features');
      expectJson(preparation.steps(), {oneHot: true, skipUniqueCategories: true});
      preparation.setKeepsMissingValues(true);
      expect(isShown(preparation.missingValues.choice.root), false, 'Missing values is shown for a method that keeps ' +
        'the gaps');
      preparation.setKeepsMissingValues(false);

      preparation.update([height, weight, sex, race]);
      expect(skipUniqueCategories.visible, false, 'Skip unique categories stays without an id');
      preparation.update([height, weight]);
      expect(`${oneHot.visible} ${oneHot.value}`, 'false false', 'A hidden One-hot encoding is not unchecked');
    });

  test('PreparationInputs: One-hot encoding is checked by default only for few categories and keeps the user\'s ' +
    'choice', async () => {
    const rows = 60;
    const table = DG.DataFrame.fromColumns([
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'x', valuesOf(rows, (i) => i)),
      textOf(rows, 'few', (i) => i % 2 === 0 ? 'a' : 'b'), textOf(rows, 'many', (i) => `k${i % 30}`),
      textOf(rows, 'id', (i) => `id${i}`),
    ]);
    const preparation = new PreparationInputs(() => {}, () => null, []);
    const {oneHot, skipUniqueCategories} = preparation;
    const use = (names: string[], isChecked: boolean) => {
      preparation.update(columnsOf(table, names));
      expect(`${oneHot.visible} ${oneHot.value}`, `true ${isChecked}`, `One-hot encoding for ${names.join(', ')}`);
    };
    use(['x', 'few'], true);
    use(['x', 'few', 'many'], false);
    use(['x', 'few', 'id'], true);
    skipUniqueCategories.value = false;
    expect(oneHot.value, false, 'An unskipped id leaves One-hot encoding checked');
    skipUniqueCategories.value = true;
    expect(oneHot.value, true, 'Skipping the id does not check One-hot encoding');

    use(['x', 'many'], false);
    oneHot.value = true;
    use(['x', 'few', 'many'], true);
    preparation.update(columnsOf(table, ['x']));
    expect(`${oneHot.visible} ${oneHot.value}`, 'false false', 'A hidden One-hot encoding is not unchecked');
    use(['x', 'few', 'many'], false);
  });

  test('Missing values and One-hot fire no change when set to what they hold; a restore shows the group', async () => {
    const table = gappedTable(true);
    let count = 0;
    const preparation = new PreparationInputs(() => {
      count++;
    }, () => null, []);
    preparation.update(columnsOf(table, ['x1', 'x2', 'sex']));
    const calls = (change: () => void) => {
      const before = count;
      change();
      return count - before;
    };
    const steps = {...NO_PREPARATION_STEPS, ...preparation.steps()};
    expectArray([calls(() => preparation.setKeepsMissingValues(true)),
      calls(() => preparation.setKeepsMissingValues(false)), calls(() => preparation.restore(steps, {mode: 'skip'})),
      calls(() => preparation.restoreMissingValues({mode: 'skip'})),
      calls(() => preparation.restore({...steps, oneHot: !steps.oneHot}, {mode: 'skip'}))], [0, 0, 0, 0, 1]);

    const numeric = new PreparationInputs(() => {}, () => null, []);
    numeric.update(columnsOf(table, ['x1', 'x2']));
    numeric.setKeepsMissingValues(true);
    expect(isShown(numeric.group.root), false, 'Preparation is shown for a method that keeps the gaps');
    numeric.restoreMissingValues({mode: 'skip'});
    expect(isShown(numeric.group.root), true, 'Preparation stays hidden after Skip rows is restored');
    expect(numeric.missingValues.settings().mode, 'skip');
  });
});

/** The Results rows of [view], in order. */
const rowsOf = (view: {resultsPane: ResultsPane}) =>
  Array.from(view.resultsPane.root.querySelectorAll<HTMLElement>('.forge-results-row'));

const titleOf = (panel: Element) => (panel.firstElementChild?.textContent ?? '').trim();

/** The panel titles of each Results row of [view], in order. */
const rowTitles = (view: {resultsPane: ResultsPane}) =>
  rowsOf(view).map((row) => Array.from(row.querySelectorAll('.forge-results-panel'), titleOf));

/** The viewer of the Results panel titled [title] of [pane]. */
function panelViewer(pane: ResultsPane, title: string): DG.Viewer {
  const panel = Array.from(pane.root.querySelectorAll<HTMLElement>('.forge-results-panel'))
    .find((p) => titleOf(p) === title);
  const element = panel?.querySelector('.d4-viewer');
  const viewer: unknown = element instanceof HTMLElement ? DG.toJs(DG.Widget.find(element)) : null;
  if (!(viewer instanceof DG.Viewer))
    throw new Error(`No viewer in the panel ${title}`);
  return viewer;
}

/** The row of the metric [label] in a metrics grid. */
const metricRow = (grid: DG.Grid, label: string) => grid.dataFrame.getCol('Metric').toList().indexOf(label);

/** ROC and PR curves over the thresholds 0.75, 0.5, 0.25 and 0.125 (exact in float32); [shift] moves a point of
 * each. */
function curvesOf(shift: number): Curves {
  const values = (list: number[]) => new Float32Array(list);
  return {
    roc: {threshold: values([Infinity, 0.75, 0.5, 0.25, 0.125]), fpr: values([0, 0, 0.25, 0.5, 1]),
      tpr: values([0, 0.5 - shift, 0.75, 1, 1])},
    pr: {threshold: values([0.125, 0.25, 0.5, 0.75, Infinity]), recall: values([1, 1, 0.75, 0.5 - shift, 0]),
      precision: values([0.5, 0.6, 0.75, 1, 1])},
  };
}

/** The results of a model that predicts [target] of [table] (features `a` and `b`) as it is. */
function resultsDataOf(table: DG.DataFrame, target: DG.Column, summary: MetricsSummary, curves?: Curves,
  threshold?: number): ResultsData {
  return {engine: xgboost(), table, columns: columnsOf(table, ['a', 'b']), target,
    prediction: DG.Column.fromStrings('prediction', target.toList().map(String)), curves, keptRows: null, threshold,
    blob: new Uint8Array(0), summary, rows: 'training'};
}

/** A method's result over [columns] of [table] (30 rows, target `label` of x, y, z) that gets [wrongRows] wrong: a new
 * prediction column, as each training gives; no views of the method's own. */
function shownDataOf(table: DG.DataFrame, columns: string[], wrongRows: number[]): ResultsData {
  const target = table.getCol('label');
  const labels = target.toList().map(String);
  const predicted = labels.map((label, i) => wrongRows.includes(i) ? (label === 'x' ? 'y' : 'x') : label);
  const accuracy = 1 - wrongRows.length / labels.length;
  const engine = emptyEngine('forge-test-results');
  const summary: MetricsSummary = {metrics: {train: {accuracy, f1: accuracy}, validation: {accuracy: 0.9, f1: 0.9}},
    rowCount: labels.length, skippedRows: 0};
  return {engine, table, columns: columnsOf(table, columns), target,
    prediction: DG.Column.fromStrings('prediction', predicted), keptRows: null, blob: new Uint8Array(0), summary,
    rows: 'training'};
}

/** 30 rows of the floats `a` to `d` and the target `label` of x, y, z, for {@link shownDataOf}. */
function labelTable(): DG.DataFrame {
  const rows = 30;
  const table = DG.DataFrame.fromColumns([
    ...['a', 'b', 'c', 'd'].map((name, k) =>
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, name, valuesOf(rows, (i) => (i * (k + 3)) % 7))),
    DG.Column.fromStrings('label', Array.from({length: rows}, (_, i) => ['x', 'y', 'z'][i % 3]))]);
  table.name = `forge-test-results-${Date.now()}`;
  return table;
}

/** A new {@link ResultsPane} with [options] in a view of its own, given to [action]; cleared and closed after it. */
async function withHostedPane(action: (pane: ResultsPane) => Promise<void>,
  options?: ConstructorParameters<typeof ResultsPane>[1]): Promise<void> {
  const pane = new ResultsPane(undefined, options);
  const host = DG.View.create();
  host.append(pane.root);
  grok.shell.addView(host);
  try {
    await action(pane);
  } finally {
    pane.clear();
    host.close();
  }
}

/** A viewer of the Train view that throws while it is built, then the Wrong predictions grid of a bare
 * {@link ResultsPane}: each time the frames go back and no result is shown. */
async function expectFailedBuildReleased(): Promise<void> {
  // One iteration of depth 1 gets rows wrong.
  const unbalanced = await unbalancedIris();
  const viewerFailure = 'forge-test-viewer-failure';
  const gridFailure = 'forge-test-grid-failure';
  const {confusionMatrix, grid} = DG.Viewer;
  let view: TrainView | undefined;
  try {
    DG.Viewer.confusionMatrix = () => {
      throw new ForgeError(viewerFailure);
    };
    const [opened, built] = await framesSharing(unbalanced.columns.toList(), async () => {
      const trainView = await TrainView.create(unbalanced);
      grok.shell.addView(trainView);
      await waitUntil(() => balloonWith(viewerFailure) !== null && !trainView.isTraining,
        () => `The failing viewer was not reported: ${trainState(trainView)}`, TIMEOUT);
      return trainView;
    });
    view = opened;
    expect(view.resultsPane.frames.length, 0, 'A result was shown without its viewers');
    expectReleased(built);

    DG.Viewer.confusionMatrix = confusionMatrix;
    // A classifier's only grid over a frame with the prediction is the one of Wrong predictions.
    DG.Viewer.grid = (df, options) => {
      if (df.col('Predicted label') !== null)
        throw new ForgeError(gridFailure);
      return grid(df, options);
    };
    const table = labelTable();
    await withHostedPane(async (pane) => {
      const data = shownDataOf(table, ['a', 'b', 'c', 'd'], [1, 4]);
      const [error, rebuilt] = await framesSharing(table.columns.toList(),
        () => pane.show(data).then(() => null, (e: unknown) => e));
      expect(errorMessage(error), gridFailure);
      expect(pane.frames.length, 0, 'A result was shown without Wrong predictions');
      expectReleased(rebuilt);
    });
  } finally {
    DG.Viewer.confusionMatrix = confusionMatrix;
    DG.Viewer.grid = grid;
    if (view !== undefined)
      await closeTrainView(view, [unbalanced]);
  }
}

category('UI: Results', () => {
  testStorageHooks();

  test('resultsLayout: the template rows, the absent panels dropped, the method\'s rows', async () => {
    const all = new Set<PanelKey>(['predictedVsActual', 'rocCurve', 'prCurve', 'perClass', 'metrics', 'confusions',
      'insights', 'wrongPredictions', 'features', 'correlation', 'classBalance']);
    const binary = resultsLayout('binary', all, 0);
    expectJson(binary.map((r) => r.panels), [['predictedVsActual', 'rocCurve', 'prCurve'],
      ['insights', 'confusions', 'metrics'], ['features', 'correlation', 'classBalance'], ['wrongPredictions']]);
    expectArray(binary.map((r) => r.height), [350, 350, 450, 300]);
    expectJson(binary.map((r) => r.weights), [[1, 1, 1], [1, 1.5, 1.5], [1, 1, 1], [1]]);
    const multiclass = resultsLayout('multiclass', new Set<PanelKey>(['predictedVsActual', 'features', 'correlation',
      'classBalance']), 0);
    expectJson(multiclass.map((r) => r.panels), [['predictedVsActual'], ['insights', 'metrics', 'classBalance'],
      ['features', 'correlation']]);
    expectJson(multiclass.map((r) => r.weights), [[1], [1, 1.5, 1.5], [1, 1]]);
    const regression = resultsLayout('regression', new Set<PanelKey>(['predictedVsActual', 'residuals',
      'distributions', 'statistics']), 4);
    expectJson(regression.map((r) => r.panels), [['predictedVsActual', 'residuals', 'distributions'],
      ['insights', 'metrics', 'statistics'], ['visualize:0', 'visualize:1', 'visualize:2'], ['visualize:3']]);
    expectArray(regression.map((r) => r.height), [350, 350, 350, 350]);
    expectJson(regression.map((r) => r.weights), [[1, 1, 1], [1, 1.5, 1.5], [1, 1, 1], [1]]);
    expectJson(resultsLayout('binary', new Set<PanelKey>(['metrics']), 0).map((r) => r.panels),
      [['insights', 'metrics']]);
  });

  test('ResultsPane: a lone insight without a bullet, two or more as bullets', async () => {
    const pane = new ResultsPane();
    const body = () => pane.root.querySelector('.forge-insights-body');
    pane.setDataInsights([{text: 'a'}]);
    expectArray(insightTexts(pane.root), ['a']);
    expect(body()?.querySelector('ul') === null, true, 'A bullet list for one insight');
    pane.setDataInsights([{text: 'a'}, {text: 'b', detail: 'c'}]);
    expectArray(insightTexts(pane.root), ['a', 'b']);
    expect(body()?.querySelectorAll(':scope > ul').length, 1);
    expect(body()?.querySelectorAll(':scope > ul > li').length, 2);
  });

  test('resultsLayout: Insights & Tips is always in row 2, Class balance in its template row', async () => {
    const withoutWrong = new Set<PanelKey>(['predictedVsActual', 'confusions', 'insights', 'features', 'correlation',
      'classBalance']);
    expectJson(resultsLayout('multiclass', withoutWrong, 0).map((r) => r.panels), [['predictedVsActual', 'confusions'],
      ['insights', 'metrics', 'classBalance'], ['features', 'correlation']]);
    expectJson(resultsLayout('binary', withoutWrong, 0).map((r) => r.panels), [['predictedVsActual'],
      ['insights', 'confusions', 'metrics'], ['features', 'correlation', 'classBalance']]);
    const full = new Set<PanelKey>([...withoutWrong, 'wrongPredictions', 'perClass']);
    expectJson(resultsLayout('multiclass', full, 0).map((r) => r.panels), [['predictedVsActual', 'confusions',
      'perClass'], ['insights', 'metrics', 'classBalance'], ['features', 'correlation'], ['wrongPredictions']]);
  });

  test('a hovered row is linked through the kept rows', async () => {
    const iris = await openIris();
    iris.getCol('Sepal.Width').set(3, null);
    const view = await openTrainView(iris);
    try {
      await retrain(view, () => view.methodInput.value = 'SVM', (t) => t.engine.name === 'SVM');
      await waitUntil(() => view.resultsPane.frames[0]?.rowCount === 149, 'The results show every row', WAIT_MS);
      const frame = view.resultsPane.frames[0];
      frame.mouseOverRowIdx = 5;
      // The kept rows are 0, 1, 2, 4, 5, 6, ...: the 6th is row 6.
      await waitUntil(() => iris.mouseOverRowIdx === 6, () => `The table hovers row ${iris.mouseOverRowIdx}`, WAIT_MS);
      iris.mouseOverRowIdx = 3;
      await waitUntil(() => frame.mouseOverRowIdx === -1, () => `The frame hovers row ${frame.mouseOverRowIdx}`,
        WAIT_MS);
      expect(iris.mouseOverRowIdx, 3, 'The skipped row came back as none');
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('ResultsPane: a result of the same data keeps the grid, the rows and the viewers, and gives Wrong ' +
    'predictions\' frame back when it goes; other columns rebuild the viewers; a hint releases the frames and keeps ' +
    'the grid', async () => {
    const table = labelTable();
    const all = ['a', 'b', 'c', 'd'];
    const pane = new ResultsPane();
    const results = {resultsPane: pane};
    const host = DG.View.create();
    host.append(pane.root);
    grok.shell.addView(host);
    try {
      const metricsGrid = () => gridWith(pane.root, 'Metric').root;
      const frameSet = () => [...pane.frames];
      const viewerRoots = () => ['Predicted label vs Actual', 'Features'].map((t) => panelViewer(pane, t).root);
      await pane.show(shownDataOf(table, all, []));
      const grid = metricsGrid();
      const before = rowsOf(results);
      const titles = rowTitles(results);
      const roots = viewerRoots();
      expect(pane.frames.length, 1, 'A result without wrong rows has Wrong predictions');
      const [frame] = pane.frames;

      const wrongRows = [1, 4];
      const wrong = shownDataOf(table, all, wrongRows);
      await pane.show(wrong);
      expect(metricsGrid() === grid, true, 'A result of the same metrics built a new metrics grid');
      const after = rowsOf(results);
      const shownTitles = rowTitles(results);
      for (let i = 0; i < before.length; i++) {
        const isSame = JSON.stringify(titles[i]) === JSON.stringify(shownTitles[i]);
        expect(after[i] === before[i], isSame, `Row ${i + 1}: ${JSON.stringify(titles[i])}`);
      }
      expect(after[0] === before[0], true, 'Row 1 was rebuilt');
      expect(viewerRoots().every((root, i) => root === roots[i]), true, 'The same data rebuilt the viewers');
      expect(pane.frames.length, 2, 'Wrong predictions has no frame of its own');
      expect(pane.frames[0] === frame && frame.columns.length > 0, true, 'The same data replaced the frame');
      expectArray(frame.getCol('Predicted label').toList().map(String), wrong.prediction.toList().map(String));
      const mismatches = pane.frames[1];

      await pane.show(shownDataOf(table, all, []));
      expect(pane.frames.length, 1, 'Wrong predictions stays');
      expect(pane.frames[0] === frame && frame.columns.length > 0, true, 'The result replaced the viewers\' frame');
      expectReleased([mismatches]);

      const shown = frameSet();
      const fewer = ['a', 'b', 'c'];
      await pane.show(shownDataOf(table, fewer, []));
      expect(pane.frames[0] !== frame, true, 'Other columns kept the frame');
      expect(viewerRoots().every((root, i) => root !== roots[i]), true, 'Other columns kept the viewers');
      expectArray(shown.map((f) => f.columns.length), shown.map(() => 0));

      const current = frameSet();
      pane.showHint('');
      expect(rowsOf(results).length, 0, 'The rows stay with a hint');
      expect(pane.frames.length, 0, 'Frames stay with a hint');
      expectArray(current.map((f) => f.columns.length), current.map(() => 0));
      const isRendered = (selector: string) => (pane.root.querySelector(selector)?.getClientRects().length ?? 0) > 0;
      expect(isRendered('.forge-results-header'), false, 'The Performance title with a hint');
      expect(isRendered('.forge-insights'), false, 'Insights & Tips with a hint');
      await pane.show(shownDataOf(table, fewer, []));
      expect(metricsGrid() === grid, true, 'The hint dropped the metrics grid');
    } finally {
      pane.clear();
      host.close();
    }
  });

  test('a viewer or the Wrong predictions grid that fails to build gives its frame back', expectFailedBuildReleased,
    {timeout: TIMEOUT});

  test('ResultsPane with Wrong predictions aside: no Wrong predictions panel; its state follows the shows and hints',
    async () => withHostedPane(async (pane) => {
      const table = labelTable();
      const all = ['a', 'b', 'c', 'd'];
      let changes = 0;
      const sub = pane.wrongChanged.subscribe(() => changes++);
      const hasWrongPanel = () => rowTitles({resultsPane: pane}).flat().includes('Wrong predictions');
      try {
        expect(await pane.show(shownDataOf(table, all, [])), true, 'A show outdated by nothing reads outdated');
        expect(pane.wrongPredictions.kind, 'allRight');
        expect(hasWrongPanel(), false, 'A result without wrong rows has a Wrong predictions panel');
        await pane.show(shownDataOf(table, all, [1, 4]));
        const wrong = pane.wrongPredictions;
        if (wrong.kind !== 'rows')
          throw new Error(`Wrong rows read ${wrong.kind}`);
        expect(wrong.mismatches.frame.filter.trueCount, 2);
        expect(hasWrongPanel(), false, 'Wrong predictions has a panel');
        await pane.show(shownDataOf(table, all, [1, 4, 7]));
        const more = pane.wrongPredictions;
        expect(more.kind === 'rows' && more.mismatches.frame === wrong.mismatches.frame, true,
          'A result of the same data built another frame');
        expect(wrong.mismatches.frame.filter.trueCount, 3);
        pane.showHint('');
        expect(pane.wrongPredictions.kind, 'none');
        const target = table.getCol('d');
        const regression: ResultsData = {...resultsDataOf(table, target, {metrics: {train: {rmse: 0.1},
          validation: {rmse: 0.2}}, rowCount: table.rowCount, skippedRows: 0}),
        prediction: DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'prediction', target.toList())};
        await pane.show(regression);
        expect(pane.wrongPredictions.kind, 'regression');
        expect(changes, 1, 'Not one change per hint, none per show');
        const outdated = pane.show(shownDataOf(table, all, []));
        pane.showHint('');
        expect(await outdated, false, 'A show outdated by a hint reads shown');
      } finally {
        sub.unsubscribe();
      }
    }, {wrongPredictionsAside: true}));

  test('buildShown: ROC Curve and PR Curve over frames of their own; markCurves moves only their circles; a refill ' +
    'gives them new frames', async () => {
    const table = twoClassTable(20);
    const target = table.getCol('label');
    const summary: MetricsSummary = {metrics: {train: {auc: 0.8, averagePrecision: 0.7}, validation: {}},
      rowCount: 20, skippedRows: 0};
    const curves = curvesOf(0);
    const data = resultsDataOf(table, target, summary, curves, 0.4);
    const shown = buildShown(data, 'binary');
    const cutoffs = (frame: DG.DataFrame) =>
      frame.getCol('Mark').toList().flatMap((mark, i) => mark === 'cutoff' ? [i] : []);
    try {
      const [roc, pr] = shown.curvePanels;
      expectArray(roc.frame.columns.names(), ['Threshold', 'FPR (1 − Specificity)', 'Recall (Sensitivity)', 'Mark']);
      expectArray(pr.frame.columns.names(), ['Threshold', 'Recall (Sensitivity)', 'Precision', 'Mark']);
      expect(roc.frame.rowCount, 5);
      expect(roc.frame.dart !== shown.frame.dart && roc.viewer.dataFrame.dart === roc.frame.dart, true,
        'ROC Curve is not over a frame of its own');
      expect(roc.frame.meta.formulaLines.items.some((line) => line.title === 'Non-informative baseline'), true,
        'ROC Curve has no baseline');
      expect(pr.frame.meta.formulaLines.items.find((line) => line.title === 'Non-informative baseline')?.formula,
        `\${Precision} = ${curves.pr.precision[0].toFixed(4)}`);
      // The ROC's thresholds decrease (the last at or above 0.4 is circled), the PR's increase (the first).
      expectArray([...cutoffs(roc.frame), ...cutoffs(pr.frame)], [2, 2]);

      markCurves(shown, data);
      expectArray([roc.title.textContent, pr.title.textContent, roc.frame.currentRowIdx, pr.frame.currentRowIdx],
        ['ROC Curve (AUC = 0.800)', 'PR Curve (AP = 0.700)', 2, 2]);
      const [rocFrame, prFrame] = [roc.frame, pr.frame];
      markCurves(shown, {...data, threshold: 0.7});
      expect(roc.frame === rocFrame && pr.frame === prFrame, true, 'A threshold change replaced a curve\'s frame');
      expectArray([...cutoffs(roc.frame), ...cutoffs(pr.frame), roc.frame.currentRowIdx, pr.frame.currentRowIdx],
        [1, 3, 1, 3]);
      markCurves(shown, {...data, threshold: undefined});
      expectArray([...cutoffs(roc.frame), ...cutoffs(pr.frame), roc.frame.currentRowIdx, pr.frame.currentRowIdx],
        [-1, -1]);

      expect(refillShown(shown, resultsDataOf(table, target, summary, curvesOf(0.25)), 'binary'), true,
        'A result of the same data was not refilled');
      expect(roc.frame !== rocFrame && roc.viewer.dataFrame.dart === roc.frame.dart, true,
        'A retrain kept the curve\'s frame');
      expectFloat(roc.frame.get('Recall (Sensitivity)', 1), 0.25, 1e-6);
    } finally {
      releaseShown(shown);
    }
  });

  test('buildShown: Per-class over a frame of its own for three classes, without curves; an axis without values ' +
    'is left out', async () => {
    const rows = 30;
    const table = DG.DataFrame.fromColumns([
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'a', valuesOf(rows, (i) => i)),
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'b', valuesOf(rows, (i) => (i * 7) % 5)),
      DG.Column.fromStrings('label', Array.from({length: rows}, (_, i) => ['x', 'y', 'z'][i % 3]))]);
    const target = table.getCol('label');
    const summaryOf = (hasAuc: boolean): MetricsSummary => ({metrics: {train: {}, validation: {},
      classes: ['x', 'y', 'z'].map((label, k) => ({label, rows: 10, train: {},
        validation: {precision: 0.9 - k / 10, sensitivity: 0.8, f1: 0.85, ...(hasAuc ? {auc: 0.95} : {})}}))},
    rowCount: rows, skippedRows: 0});
    const perClassOf = (hasAuc: boolean): string[] => {
      const shown = buildShown(resultsDataOf(table, target, summaryOf(hasAuc)), 'multiclass');
      try {
        expect(shown.curvePanels.length, 0, 'Three classes have curves');
        const frame = shown.perClass?.frame;
        if (frame === undefined)
          throw new Error('No Per-class');
        expect(frame.dart !== shown.frame.dart, true, 'Per-class is on the preview frame');
        expectArray(frame.getCol('Class').toList(), ['x', 'y', 'z']);
        expectFloat(frame.get('Precision', 2), 0.7, 1e-6);
        return frame.columns.names();
      } finally {
        releaseShown(shown);
      }
    };
    expectArray(perClassOf(true), ['Class', 'Precision', 'Recall', 'F1 score', 'AUC-ROC']);
    expectArray(perClassOf(false), ['Class', 'Precision', 'Recall', 'F1 score']);
  });

  test('MetricsTable: the Evaluation column and its bullet; a metric only the evaluation has', async () => {
    const evaluated = new MetricsTable({metrics: {train: {accuracy: 0.9, f1: 0.9}, validation: {accuracy: 0.85,
      f1: 0.8}}, rowCount: 150, skippedRows: 0, evaluation: {values: {accuracy: 0.9, f1: 0.9}, tableName: 't',
      rowCount: 150, skippedRows: 0}});
    expectArray(gridWith(evaluated.root, 'Metric').dataFrame.columns.names(),
      ['Metric', 'Train', 'Validation', 'Evaluation']);
    expect(bulletsOf(evaluated.root).includes('Evaluation: t (150 rows)'), true, bulletsOf(evaluated.root).join(' | '));

    const evaluationOnly = gridWith(new MetricsTable({metrics: {train: {accuracy: 0.9}, validation: {accuracy: 0.85}},
      rowCount: 150, skippedRows: 0, evaluation: {values: {accuracy: 0.9, auc: 0.8}, tableName: 't', rowCount: 150,
        skippedRows: 0}}).root, 'Metric');
    const metrics = evaluationOnly.dataFrame;
    expectArray(metrics.getCol('Metric').toList(), ['Accuracy', 'AUC-ROC']);
    const aucRow = metricRow(evaluationOnly, 'AUC-ROC');
    expect(metrics.getCol('Train').isNone(aucRow) && metrics.getCol('Validation').isNone(aucRow), true,
      'AUC-ROC has Train or Validation values');
    expectFloat(metrics.get('Evaluation', aucRow), 0.8, 1e-6);
  });

  test('tinyValueText: a value shown as 0.000 in exponent form', async () => {
    expectArray([0.000032, -0.00004, 0, 0.0004, 0.0012].map(tinyValueText), ['3.2e-05', '-4.0e-05', null, '4.0e-04',
      null]);
  });

  test('sourceLineOf: whose predictions each panel shows; descriptionOf joins the insights and the line', async () => {
    const training = 'The final model on its training rows';
    const evaluated = 'On the evaluated rows';
    const predicting: PanelKey[] = ['predictedVsActual', 'confusions', 'rocCurve', 'prCurve', 'residuals',
      'distributions', 'statistics', 'wrongPredictions'];
    const sourceOf = (key: PanelKey, kind: ResultKind): PanelSource | undefined => key === 'perClass' ? 'validation' :
      predicting.includes(key) || (key === 'features' && kind === 'regression') ? 'prediction' : undefined;
    const lines: [PanelSource | undefined, string | undefined, string | undefined][] = [
      ['prediction', training, evaluated], ['validation', 'On the validation rows', evaluated],
      [undefined, undefined, undefined]];
    for (const [source, onTraining, onEvaluation] of lines) {
      expect(String(sourceLineOf(source, 'training')), String(onTraining), `${source} training`);
      expect(String(sourceLineOf(source, 'evaluation')), String(onEvaluation), `${source} evaluation`);
    }

    const rows = 30;
    const threeClasses = DG.DataFrame.fromColumns([
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'a', valuesOf(rows, (i) => i)),
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'b', valuesOf(rows, (i) => (i * 7) % 5)),
      DG.Column.fromStrings('label', Array.from({length: rows}, (_, i) => ['x', 'y', 'z'][i % 3]))]);
    const perClassSummary: MetricsSummary = {metrics: {train: {}, validation: {}, classes: ['x', 'y', 'z']
      .map((label) => ({label, rows: 10, train: {}, validation: {precision: 0.9}}))}, rowCount: rows, skippedRows: 0};
    const binary = twoClassTable(20);
    const binarySummary: MetricsSummary = {metrics: {train: {auc: 0.8}, validation: {}}, rowCount: 20, skippedRows: 0};
    const built: [ResultKind, ResultsData][] = [
      ['binary', resultsDataOf(binary, binary.getCol('label'), binarySummary, curvesOf(0), 0.4)],
      ['multiclass', resultsDataOf(threeClasses, threeClasses.getCol('label'), perClassSummary)]];
    for (const [kind, data] of built) {
      const shown = buildShown(data, kind);
      try {
        for (const key of shown.viewers.keys())
          expect(String(shown.sources.get(key)), String(sourceOf(key, kind)), `${key} ${kind}`);
        expect(shown.viewers.has('perClass'), kind === 'multiclass', `Per-class ${kind}`);
      } finally {
        releaseShown(shown);
      }
    }

    expect(ResultsPane.descriptionOf(['The classes are unbalanced.', 'a_b'], undefined),
      'The classes are unbalanced. a\\_b');
    expect(ResultsPane.descriptionOf([], training), training);
    expect(ResultsPane.descriptionOf(['Large errors.'], training), `Large errors.\n\n${training}`);
    expect(ResultsPane.descriptionOf([], undefined), '');
  });

  test('EvaluationView: the Evaluation column equals Train on the training data; no column, no application',
    async () => {
      const iris = await openIris();
      const {id} = await saveIrisModel(iris);
      let view: EvaluationView | undefined;
      try {
        const model = await forgeDb.models.get(id);
        const loaded = await loadModel(id);
        const columnCount = iris.columns.length;
        const [opened, frames] = await framesSharing(iris.columns.toList(), () => EvaluationView.open(model, loaded,
          iris, iris.getCol('Species'), exactMapping(loaded.features, iris)));
        view = opened;
        expect(view.name, `Evaluation: ${model.name}`);
        expect(resultsState(view), 'false/null');
        const metrics = gridWith(view.resultsPane.root, 'Metric').dataFrame;
        expectArray(metrics.columns.names(), ['Metric', 'Train', 'Validation', 'Evaluation']);
        for (let i = 0; i < metrics.rowCount; i++)
          expectFloat(metrics.get('Evaluation', i), metrics.get('Train', i), 1e-6);
        const text = view.resultsPane.root.textContent ?? '';
        expect(text.includes(`Evaluation: ${iris.name} (150 rows)`), true, text);
        const titles = rowTitles(view);
        expectJson(titles[0], ['Predicted Species vs Actual', 'Confusions', 'Per-class']);
        expect(titles[1]?.includes('Performance'), true, JSON.stringify(titles));
        expect(titles[1][0], 'Insights & Tips', 'The evaluation hides Insights & Tips');
        const stored = metricsRecordOf(model.metrics);
        if (stored === null)
          throw new Error('The saved model has no metrics');
        const species = iris.getCol('Species');
        const expected = evaluationInsights({values: stored.train, target: species, prediction: species},
          storedQualityOf(model), model.target_name).map((i) => i.text);
        expectArray(insightTexts(view.resultsPane.root), expected);
        const descriptions = () => Array.from(opened.resultsPane.root.querySelectorAll('.d4-viewer-description'),
          (d) => d.textContent?.trim() ?? '');
        await waitUntil(() => descriptions().some((d) => d.includes('On the evaluated rows')),
          () => `No panel says it shows the evaluated rows: ${descriptions().join(' | ')}`, WAIT_MS);
        expect(descriptions().some((d) => d.includes('The final model on its training rows')), false,
          descriptions().join(' | '));
        expect(iris.columns.length, columnCount, 'A column was added');
        expect(await forgeDb.applications.query().where('model_id', '=', id).count(), 0);
        view.close();
        view = undefined;
        expectReleased(frames);
      } finally {
        view?.close();
        await deleteModel(id);
      }
    }, {timeout: TIMEOUT});
});

category('UI: Apply dialog', () => {
  test('modelLabels tells apart models with the same name', async () => {
    const t0 = dayjs('2026-01-02T10:00:05');
    const rows = [
      {id: 'a', name: 'N', created_on: t0},
      {id: 'b', name: 'N', created_on: t0.add(1, 'minute')},
      {id: 'c', name: 'N', created_on: t0.add(25, 'second')},
      {id: 'd', name: 'N', created_on: t0.add(25, 'second')},
      {id: 'e', name: 'M', created_on: t0},
    ];
    const labels = [...modelLabels(rows)];
    const labelOf = (id: string) => labels.find(([, row]) => row.id === id)?.[0];
    expect(labels.length, rows.length);
    expect(labelOf('e'), 'M');
    expect(labelOf('b'), 'N (2026-01-02 10:01)');
    expect(labelOf('a'), 'N (2026-01-02 10:00:05)');
    expect(labelOf('c'), 'N (2026-01-02 10:00:30)');
    expect(labelOf('d'), 'N (2026-01-02 10:00:30) #2');
  });
});

category('UI: Catalog', () => {
  test('the autostart registered the model handler', async () => {
    expect(DG.ObjectHandler.list().some((h) => h.name === 'Forge model handler'), true);
    const id = await insertModelRow({name: `forge-test-model-${Date.now()}-handler`});
    try {
      const row = ForgeModelHandler.rowOf(await forgeDb.models.get(id));
      expect(DG.ObjectHandler.forEntity(row)?.name, 'Forge model handler');
    } finally {
      await forgeDb.models.delete(id);
    }
  }, {timeout: TIMEOUT});

  test('Forge:shareModel refuses a missing model without a dialog', async () => {
    const dialogCount = DG.Dialog.getOpenDialogs().length;
    const error = await grok.functions.call('Forge:shareModel', {model: 'forge-test-none'})
      .then(() => null, (e: unknown) => e);
    expect(errorMessage(error).includes('No Forge model \'forge-test-none\' is available to you.'), true,
      String(error));
    expect(DG.Dialog.getOpenDialogs().length, dialogCount, 'A dialog opened');
  }, {timeout: TIMEOUT});
});

category('UI: Table panel', () => {
  testStorageHooks();

  test('tableModelsPanel is a panel of a table', async () => {
    const panel = DG.Func.find({package: 'Forge', name: 'tableModelsPanel'})[0];
    expect(panel?.friendlyName, PANEL_TABLE_MODELS);
    expect(panel?.options['role'], 'panel');
    expect(panel?.options['condition'] === undefined, true, `A condition: ${panel?.options['condition']}`);
    expectArray(panel?.inputs.map((p) => p.propertyType) ?? [], [DG.TYPE.DATA_FRAME]);
  });

  test('the catalog has a description for the AI assistant', async () => {
    const view = await ForgeApp.create();
    try {
      expect(view.aiDescription?.includes('Forge'), true, `aiDescription: ${view.aiDescription}`);
    } finally {
      view.close();
    }
  }, {timeout: TIMEOUT});
});

/** The frame of the **Training runs** of [view]; fails without one. */
function runsFrame(view: TrainView): DG.DataFrame {
  const frame = view.runsPanel.frame;
  if (frame === null)
    throw new Error('No runs frame');
  return frame;
}

const runsColumn = (view: TrainView, name: string) => runsFrame(view).getCol(name).toList();

category('UI: Runs', () => {
  testStorageHooks();

  test('isSameInputs: every input but Predict probability, the threshold and its metric trains another model',
    async () => {
      const engine = emptyEngine('forge-test-a');
      const run: RunInputs = {engine, targetName: 'label', featureNames: ['a', 'b'], hyperparameters: {iterations: 20},
        missingValues: {mode: 'skip'}, steps: NO_PREPARATION_STEPS, twoClasses: true, validation: DEFAULT_VALIDATION,
        seed: 42};
      const changes: [string, Partial<RunInputs>][] = [
        ['method', {engine: {...engine, name: 'forge-test-b'}}],
        ['target', {targetName: 'b'}],
        ['features', {featureNames: ['a']}],
        ['settings', {hyperparameters: {iterations: 30}}],
        ['missing values', {missingValues: {mode: 'keep'}}],
        ['one-hot', {steps: {...NO_PREPARATION_STEPS, oneHot: true}}],
        ['skip unique categories', {steps: {...NO_PREPARATION_STEPS, skipUniqueCategories: true}}],
        ['validation', {validation: {...DEFAULT_VALIDATION, scheme: 'holdout'}}],
        ['seed', {seed: 7}],
      ];
      for (const [name, change] of changes)
        expect(isSameInputs(run, {...run, ...change}), false, name);
      const recuts: [string, Partial<RunInputs>][] = [
        ['same', {}],
        ['predict probability', {steps: {...NO_PREPARATION_STEPS, predictProbability: true}}],
        ['threshold', {steps: {...NO_PREPARATION_STEPS, threshold: 0.7}}],
        ['threshold metric', {steps: {...NO_PREPARATION_STEPS, thresholdMetric: 'f1'}}],
      ];
      for (const [name, change] of recuts)
        expect(isSameInputs(run, {...run, ...change}), true, name);

      const session = (search?: SearchRecord): SessionRun => ({...run, number: 1, status: 'completed',
        featureGaps: false, rowCount: 100, settingsStatus: 'Default', search});
      const all = session();
      const heldOut = session(searchRecord({rows: 120, fraction: 0.2}));
      expectArray([isSameModel(all, all), isSameModel(heldOut, {...heldOut}), isSameModel(all, heldOut),
        isSameModel(heldOut, session(searchRecord()))], [true, true, false, false]);
    });

  test('RunsPanel.grid: a new grid over the runs frame each call, the frame\'s current row, no current-object change ' +
    'from a header', async () => {
    const inputs: RunInputs = {engine: emptyEngine('forge-test-a'), targetName: 'label', featureNames: ['a', 'b'],
      hyperparameters: {iterations: 20}, missingValues: {mode: 'skip'}, steps: NO_PREPARATION_STEPS, twoClasses: true,
      validation: DEFAULT_VALIDATION, seed: 42};
    const runOf = (number: number): SessionRun => ({...inputs, number, status: 'completed', rowCount: 100,
      featureGaps: false, settingsStatus: 'Default'});
    const [newest, older] = [runOf(2), runOf(1)];
    const panel = new RunsPanel(() => {});
    panel.update([newest, older]);
    const frame = panel.frame;
    if (frame === null)
      throw new Error('No runs frame');
    const grids = [panel.grid(), panel.grid()].filter((grid): grid is DG.Grid => grid !== null);
    try {
      expect(grids.length, 2, 'No grid over the runs');
      expect(grids[0] !== grids[1], true, 'The same grid twice');
      for (const grid of grids) {
        expect(grid.dataFrame.dart === frame.dart, true, 'A grid over another frame');
        expect(grid.props.allowChangeCurrentObject, false);
        expect(grid.props.showCurrentRowIndicator, true);
      }
      expect(frame.currentRowIdx, 0);
      panel.setCurrent(older);
      expect(frame.currentRowIdx, 1);
      panel.update([]);
      expect(panel.frame === null, true, 'A frame without runs');
      expect(panel.grid() === null, true, 'A grid without runs');
    } finally {
      for (const grid of grids)
        grid.detach();
    }
  });

  test('restoreRun of a run whose inputs differ sets them and trains once; of the form\'s own inputs sets nothing',
    async () => withKeptModels({maxEntryBytes: 0}, async () => {
      const table = twoClassTable(100);
      const view = await openTrainView(table, [instantEngine()]);
      try {
        await retrain(view, () => setHyperparameter(view, 'iterations', 30));
        await retrain(view, () => {
          view.restoreRun(view.runs[1]);
          expect(view.hyperparameterInputs.get('iterations')?.value, 20, 'The run\'s inputs are not set');
        });
        expectArray(runsColumn(view, '#'), [3, 2, 1]);
        expect(runsFrame(view).currentRowIdx, 0);

        // A run of other inputs drops the result at once: it stays only when nothing is set.
        const third = view.lastTraining;
        view.restoreRun(view.runs[0]);
        expect(view.lastTraining === third && !view.isTraining, true, 'The form\'s own inputs were set again');
        expect(view.runs.length, 3, 'The form\'s own inputs trained');

        view.featuresInput.value = [];
        await waitUntil(() => resultsState(view) === 'false/true',
          () => `No problem without features: ${trainState(view)}`, WAIT_MS);
        expect(view.runs.length, 3, 'An empty Features trained');
        view.restoreRun(view.runs[0]);
        expectArray(view.featuresInput.value.map((c) => c.name), ['a', 'b']);
        await awaitTrained(view);
        await waitUntil(() => view.runs.length >= 4, 'A run of other inputs does not train', WAIT_MS);
        expectArray(runsColumn(view, '#'), [4, 3, 2, 1]);
      } finally {
        await closeTrainView(view, [table]);
      }
    }), {timeout: TIMEOUT});

  test('restoreRun of the current run after a threshold move restores the threshold without training', async () => {
    const table = twoClassTable(100);
    const view = await openTrainView(table, [instantEngine()]);
    const {predictProbability, threshold} = view.outputInputs;
    const hasProbabilityStep = () =>
      view.lastTraining?.result.options.postprocessingInfo.includes('class-probabilities');
    try {
      const [count, shown] = [view.runs.length, shownRun(view)];
      predictProbability.value = true;
      await waitUntil(() => hasProbabilityStep() === true && isSettled(view),
        () => `Predict probability does not re-cut: ${trainState(view)}`, WAIT_MS);
      threshold.value = 0.7;
      await waitUntil(() => view.lastTraining?.result.options.binaryClassificationThreshold === 0.7 &&
        isSettled(view), () => `The threshold does not re-cut: ${trainState(view)}`, WAIT_MS);
      expect(shown !== null && shownRun(view) === shown, true, `A re-cut shows ${shownRun(view)}, not ${shown}`);
      expect(view.runs.length, count, 'A re-cut trained');
      view.restoreRun(view.runs[0]);
      await waitUntil(() => hasProbabilityStep() === false && isSettled(view),
        () => `The run's Predict probability does not re-cut: ${trainState(view)}`, WAIT_MS);
      expect(predictProbability.value, view.runs[0].steps.predictProbability);
      expect(`${view.runs[0].steps.predictProbability} ${threshold.value}`, 'false 0.7',
        'Unchecking by a run without Predict probability did not keep the hidden threshold');
      expect(!view.isTraining && view.runs.length === count && shownRun(view) === shown, true, 'The restore trained');
    } finally {
      await closeTrainView(view, [table]);
    }
  }, {timeout: TIMEOUT});

  test('restoreRun of a run whose columns the table lost sets nothing', async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    try {
      const first = view.runs[0];
      await retrain(view, () => iris.columns.remove('Petal.Width'));
      const [count, training] = [view.runs.length, view.lastTraining];
      const features = view.featuresInput.value.map((c) => c.name);
      view.restoreRun(first);
      expect(view.lastTraining === training && !view.isTraining, true, 'A run with a missing column set the form');
      await waitUntil(() => balloonWith('The table no longer has the columns of this run') !== null,
        () => `No balloon for the missing columns: ${trainState(view)}`, WAIT_MS);
      const balloon = balloonWith('The table no longer has the columns of this run');
      expect(balloon?.textContent?.includes('The table no longer has the columns of this run: Petal.Width.'), true,
        balloon?.textContent ?? '');
      expect(view.runs.length, count);
      expectArray(view.featuresInput.value.map((c) => c.name), features);
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('TrainPanes: Method settings, Wrong predictions and Training runs; a training, a restore and a Table change ' +
    'refill them in place; the handler renders them', async () => {
    const tables = [grok.shell.addTable(twoClassTable(100)), grok.shell.addTable(twoClassTable(100))];
    const view = await openTrainView(tables[0], [instantEngine()]);
    const {panes} = view;
    const host = DG.View.create();
    try {
      expect(DG.ObjectHandler.forEntity(panes)?.name, 'Forge Train view handler');
      const root = panes.render();
      host.append(root);
      grok.shell.addView(host);
      // The user may have folded a pane: the accordion keeps its panes' state.
      const accordion: unknown = DG.toJs(DG.Widget.find(root));
      if (!(accordion instanceof DG.Accordion))
        throw new Error('The panes are not an accordion');
      for (const pane of accordion.panes)
        pane.expanded = true;
      expectArray(accordion.panes.filter((p) => isShown(p.root)).map((p) => p.name),
        ['Method settings', 'Wrong predictions', 'Training runs']);
      expect(panes.hasSearchPane, false, 'Best model search without a Find');
      expect(panes.runsGrid?.dataFrame.rowCount, view.runs.length);
      expect(panes.wrongGrid !== null, view.resultsPane.wrongPredictions.kind === 'rows');
      expectHeader(panes, view.runs[0], tables[0]);
      expectSettings(panes, view.modelCards.current);
      expect(panes.hasWrongPane, true, 'A classifier has no Wrong predictions');
      expect(panes.wrongText, TrainPanes.wrongLineOf(wrongPaneState(view)));

      const first = view.runs[0];
      const count = view.runs.length;
      await retrain(view, () => setHyperparameter(view, 'iterations', 30));
      await waitUntil(() => panes.runsGrid?.dataFrame.rowCount === count + 1,
        () => `Training runs holds ${panes.runsGrid?.dataFrame.rowCount} rows`, WAIT_MS);
      expect(root.isConnected, true, 'A training replaced the panes');
      expect(panes.wrongGrid !== null, view.resultsPane.wrongPredictions.kind === 'rows');
      expect(panes.wrongText, TrainPanes.wrongLineOf(wrongPaneState(view)));
      expectHeader(panes, view.runs[0], tables[0]);
      expectSettings(panes, view.modelCards.current);
      expect(view.modelCards.current?.settingsStatus, 'Customized');

      const shownBefore = shownRun(view);
      view.restoreRun(first);
      await waitUntil(() => shownRun(view) !== shownBefore && isSettled(view),
        () => `The restored run is not shown: ${trainState(view)}`, WAIT_MS);
      expectSettings(panes, first);

      view.tableInput.value = tables[1];
      expect(panes.runsGrid === null, true, 'A Table change kept the runs');
      await awaitTrained(view);
      await waitUntil(() => panes.runsGrid?.dataFrame.rowCount === 1,
        () => `Training runs holds ${panes.runsGrid?.dataFrame.rowCount} rows on the new table`, WAIT_MS);
      expectHeader(panes, view.runs[0], tables[1]);
    } finally {
      host.close();
      await closeTrainView(view, tables);
      for (const table of tables)
        grok.shell.closeTable(table);
    }
    expect(panes.isClosed, true);
    expect(panes.render().textContent, 'The Train view is closed.');
  }, {timeout: TIMEOUT});

  test('TrainPanes: without a shown model the title is the table, with no quality under it', async () => {
    const panes = new TrainPanes({title: () => 'iris', runsPanel: new RunsPanel(() => {}),
      wrongPredictions: () => ({kind: 'none'}), shownRun: () => undefined});
    panes.render();
    expectArray([panes.titleText, panes.statusState, panes.statusText], ['iris', null, null]);
    expect(panes.hasWrongPane, true, 'No Wrong predictions without a model');
  });

  test('TrainPanes: a regression has no Wrong predictions pane; it comes back in place for a classifier', async () => {
    let state: WrongPredictionsState = {kind: 'regression'};
    const panes = new TrainPanes({title: () => 'iris', runsPanel: new RunsPanel(() => {}),
      wrongPredictions: () => state, shownRun: () => undefined});
    panes.render();
    expect(panes.hasWrongPane, false, 'A regression has Wrong predictions');
    state = {kind: 'allRight'};
    panes.refresh();
    expect(panes.hasWrongPane, true, 'A classifier has no Wrong predictions');
    state = {kind: 'regression'};
    panes.refresh();
    expect(panes.hasWrongPane, false, 'A regression after a classifier has Wrong predictions');
  });

  test('TrainPanes: Method settings is folded at first, hidden without settings or a model, back in place',
    async () => {
      const engine = xgboost();
      const withSettings = sessionRun(1, {engine, hyperparameters: defaultHyperparameters(engine),
        settingsStatus: 'Customized'});
      const withoutSettings = sessionRun(1, {hyperparameters: {}, settingsStatus: 'Customized'});
      let run: SessionRun | undefined;
      const panes = new TrainPanes({title: () => 'iris', runsPanel: new RunsPanel(() => {}),
        wrongPredictions: () => ({kind: 'none'}), shownRun: () => run});
      const key = 'Accordion:forge.train.panes';
      const stored = localStorage.getItem(key);
      localStorage.removeItem(key);
      const host = DG.View.create();
      try {
        const root = panes.render();
        host.append(root);
        grok.shell.addView(host);
        const accordion: unknown = DG.toJs(DG.Widget.find(root));
        if (!(accordion instanceof DG.Accordion))
          throw new Error('The panes are not an accordion');
        expectArray(accordion.panes.map((p) => `${p.name} ${p.expanded} ${isShown(p.root)}`),
          ['Method settings false false', 'Wrong predictions true true', 'Best model search true false',
            'Training runs true true']);
        expect(panes.hasSettingsPane, false, 'Method settings without a shown model');
        expect(panes.hasSearchPane, false, 'Best model search without a search');

        run = withSettings;
        panes.refresh();
        accordion.getPane('Method settings').expanded = true;
        expectSettings(panes, withSettings);

        run = withoutSettings;
        panes.refresh();
        expect(panes.hasSettingsPane, false, 'Method settings for a method without settings');

        run = withSettings;
        panes.refresh();
        expectSettings(panes, withSettings);
        expect(accordion.getPane('Method settings').expanded, true, 'Method settings came back folded');
        expect((root.querySelector('.d4-accordion-pane-header')?.textContent ?? '').trim(), 'Method settings');
      } finally {
        host.close();
        if (stored === null)
          localStorage.removeItem(key);
        else
          localStorage.setItem(key, stored);
      }
    });

  test('TrainPanes: the Wrong predictions line counts the wrong rows', async () => {
    const frame = DG.DataFrame.fromColumns([DG.Column.fromList(DG.COLUMN_TYPE.INT, 'x',
      Array.from({length: 30}, (_, i) => i))]);
    const rows: WrongPredictionsState = {kind: 'rows', mismatches: {frame, predicted: frame.getCol('x'), subs: []}};
    expectArray([TrainPanes.wrongLineOf({kind: 'none'}), TrainPanes.wrongLineOf({kind: 'allRight'})],
      ['No model is shown.', 'No wrong predictions on the training rows.']);
    frame.filter.init((i) => i < 7);
    expect(TrainPanes.wrongLineOf(rows), '7 wrong predictions on the training rows.');
    frame.filter.init((i) => i === 4);
    expect(TrainPanes.wrongLineOf(rows), '1 wrong prediction on the training rows.');
  });
});

const searchRecord = (holdOut?: {rows: number; fraction: number}): SearchRecord => ({mode: 'tune',
  metric: 'accuracy', budgetSeconds: 60, seed: 1, trials: 12, completed: 10, pruned: 1, failed: 1, elapsedMs: 1000,
  stopped: 'budget', ...(holdOut === undefined ? {} : {holdOut}), leaders: [{method: 'XGBoost',
    hyperparameters: {iterations: 20}, score: 0.8, se: 0.01, foldScores: [0.8, 0.8, 0.8, 0.8, 0.8], trials: 12,
    chosen: true}]});

category('UI: Search', () => {
  testStorageHooks();

  test('TuneSettings lists the metrics of the task, Log loss and Brier score last', async () => {
    const select: HTMLSelectElement = ui.element('select');
    const labels = () => Array.from(select.options, (o) => o.textContent ?? '');
    expect(TuneSettings.listMetrics(select, undefined, 'classification', undefined), 'classification');
    expectArray(labels().slice(-2), ['Log loss', 'Brier score']);
    expect(select.value, 'balancedAccuracy');
    TuneSettings.listMetrics(select, 'classification', 'regression', 'mae');
    expectArray(labels(), ['R2', 'RMSE', 'MAE']);
    expect(select.value, 'mae');
  });

  test('TuneSettings.load: a stale or malformed item falls back to its default; old seconds become whole minutes',
    async () => {
      const engine = xgboost();
      const space = searchSpaceOf(engine);
      const properties = hyperparametersOf(engine);
      const loaded = (value: object) =>
        TuneSettings.load(engine, space, properties, new Map<string, object>([['XGBoost', value]]));
      const kept = loaded({mode: AUTO_TUNE, pinned: ['maxDepth'], ranges: {iterations: {low: 15, high: 100}},
        metric: 'f1', limit: TRIALS, minutes: 5, trials: 20});
      expectJson([kept.mode, kept.pinned, kept.ranges, kept.metric, kept.limit, kept.minutes, kept.trials],
        [AUTO_TUNE, ['maxDepth'], {iterations: {low: 15, high: 100}}, 'f1', TRIALS, 5, 20]);
      const stale = loaded({mode: AUTO_TUNE, pinned: ['speed', 'eta'], ranges: {iterations: {low: 5, high: 500},
        eta: {low: 0.1, high: 0.2}}, metric: 'r2', trials: 0, seconds: 90});
      expectJson([stale.mode, stale.pinned, stale.ranges, stale.limit, stale.minutes, stale.trials],
        [AUTO_TUNE, ['eta'], {eta: {low: 0.1, high: 0.2}}, TIME, 2, 50]);
      const limits = (value: object) => {
        const {limit, minutes, trials} = loaded(value);
        return `${limit} ${minutes} ${trials}`;
      };
      expectArray([limits({seconds: 30}), limits({seconds: 900, trials: 70}), limits({seconds: 7200}),
        limits({limit: TRIALS, minutes: 61, trials: 10001}), limits({limit: TRIALS, minutes: 3, trials: 9}),
        limits({limit: TIME, minutes: 4}), limits({mode: AUTO_TUNE}), limits({limit: 'Steps'})],
      [`${TIME} 1 50`, `${TIME} 15 70`, `${TIME} 60 50`, `${TRIALS} 1 50`, `${TRIALS} 3 9`, `${TIME} 4 50`,
        `${TRIALS} 1 50`, `${TRIALS} 1 50`]);
      expectJson(loaded({mode: 1, pinned: 'x', ranges: 3}), {mode: MANUAL, pinned: [], ranges: {}, limit: TRIALS,
        minutes: 1, trials: 50});
      expectJson(TuneSettings.load(engine, space, properties, new Map()), {mode: MANUAL, pinned: [], ranges: {},
        limit: TRIALS, minutes: 1, trials: 50});
    });

  test('TuneSettings: the gear shows the search options and hides them, closed at every Auto-tune chosen; ' +
    'customizedItems follow the metric, the limit, a pin and a range; a new block on the same store gets them back',
  async () => {
    const engine = xgboost();
    const ownInputs = () => new Map<string, DG.InputBase>(visibleHyperparametersOf(engine)
      .map((p): [string, DG.InputBase] => [p.name, ui.input.forProperty(p)]));
    const store: SearchStore = new Map();
    const counts = {changed: 0, chosen: 0};
    const host = {values: () => ({}), context: () => undefined, lastTuned: () => undefined,
      onChanged: () => counts.changed++, onModeChosen: () => counts.chosen++};
    const tune = new TuneSettings(engine, ownInputs(), store, host);
    let again: TuneSettings | undefined;
    try {
      tune.setTask('classification');
      expect(tune.isExpanded, false, 'Search options starts shown');
      tune.gear.click();
      expect(tune.isExpanded, true, 'the gear does not show Search options');
      tune.gear.click();
      expect(tune.isExpanded, false, 'the gear does not hide Search options');
      expectArray(tune.customizedItems(), []);

      pick(tune.metric, 'f1');
      tune.limit.trials.value = 20;
      const dims = tune.space ?? [];
      const pinned = dims[0]?.name;
      const ranged = dims.find((d) => d.type !== 'categorical' && d.name !== pinned);
      if (pinned === undefined || ranged === undefined)
        throw new Error('XGBoost has no two settings to pin and to range');
      tune.togglePin(pinned);
      const from = tune.row(ranged.name)?.from;
      const {low, high} = ranged;
      if (from === undefined || low === undefined || high === undefined)
        throw new Error(`${ranged.name} has no range`);
      const middle = `${ranged.type === 'int' ? Math.round((low + high) / 2) : (low + high) / 2}`;
      from.value = middle;
      from.dispatchEvent(new Event('input'));
      expect(tune.customizedItems().length, 4, tune.customizedItems().join('; '));

      tune.gear.click();
      tune.setMode(AUTO_TUNE);
      expect(`${counts.chosen} ${tune.isExpanded}`, '1 false', 'choosing Auto-tune is not told or keeps the options');
      tune.setManual();
      expect(`${counts.chosen} ${tune.mode.value}`, `1 ${MANUAL}`, 'setManual tells the view a mode was chosen');

      again = new TuneSettings(engine, ownInputs(), store, host);
      again.setTask('classification');
      expect(`${again.metric.value} ${again.limit.trials.value} ${again.row(pinned)?.isPinned}`, 'f1 20 true');
      expect(again.row(ranged.name)?.from?.value, middle);
      expect(again.customizedItems().length, 4, again.customizedItems().join('; '));
    } finally {
      for (const sub of [...tune.subs, ...(again?.subs ?? [])])
        sub.unsubscribe();
    }
  });

  test('Auto-tune drops the shown model: Not trained, Save and "+" disabled, nothing trains on a change; Manual ' +
    'trains again', async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    try {
      view.tuneSettings.setMode(AUTO_TUNE);
      await waitUntil(() => isSettled(view) && view.modelCards.notTrained !== null,
        () => `Auto-tune keeps the model: ${trainState(view)}`, WAIT_MS);
      expect(view.lastTraining === undefined, true, 'Auto-tune keeps the last training');
      expect(view.modelCards.notTrained, view.methodInput.value);
      expect(isDisabled(view.saveButton) && isDisabled(view.modelCards.addButton), true, 'Save or "+" is enabled');
      expect(`${isShown(view.tuneButton)} ${isShown(view.trainButton)} ${isShown(view.findButton)}`,
        'true false false');
      const runs = view.runs.length;
      view.validationInputs.seed.value = 7;
      await waitUntil(() => isSettled(view), () => `The results stay busy: ${trainState(view)}`, WAIT_MS);
      expect(view.runs.length, runs, 'a change in Auto-tune trained');
      expect(view.lastTraining === undefined, true, 'a change in Auto-tune trained');

      view.tuneSettings.setMode(MANUAL);
      await awaitTrained(view);
      expect(view.modelCards.notTrained === null, true, 'Manual stays Not trained');
      expect(isDisabled(view.saveButton), false, 'Save stays disabled in Manual');
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('the hint follows the method as the heading does: another method in Manual after Auto-tune drops ' +
    'Click Tune', async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    try {
      const hint = () => view.resultsPane.root.querySelector('.forge-results-hint')?.textContent ?? '';
      view.tuneSettings.setMode(AUTO_TUNE);
      await waitUntil(() => isSettled(view) && hint().includes('Click Tune'),
        () => `Auto-tune shows no Click Tune: ${hint()} ${trainState(view)}`, WAIT_MS);
      const other = view.methodInput.items.find((name) => name !== AUTO && name !== view.methodInput.value);
      if (other === undefined || other === null)
        throw new Error(`No other method: ${view.methodInput.items.join(', ')}`);
      view.methodInput.value = other;
      expect(view.tuneSettings.isAuto, false, `${other} opens in Auto-tune`);
      expect(`${view.modelCards.notTrained} ${hint().includes('Click Tune')}`, `${other} false`, hint());
      await waitUntil(() => isSettled(view), () => `The results stay busy: ${trainState(view)}`, WAIT_MS);
      expect(hint().includes('Click Tune'), false, hint());
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('MetricsTable after a search: the Test column and the search\'s bullets', async () => {
    const summary: MetricsSummary = {metrics: {train: {accuracy: 0.9}, validation: {accuracy: 0.8},
      test: {accuracy: 0.85}}, rowCount: 150, skippedRows: 0, search: searchRecord({rows: 1170, fraction: 0.2})};
    const table = new MetricsTable(summary);
    expectArray(gridWith(table.root, 'Metric').dataFrame.columns.names(), ['Metric', 'Train', 'Validation', 'Test']);
    const lines = bulletsOf(table.root);
    expect(lines.includes('Search: Tune by Accuracy, limit 1 min: 12 trials of 1 method, chosen by the ' +
      'one-standard-error rule'), true, lines.join(' | '));
    expect(lines.includes('Test: 1170 rows held out before the search'), true, lines.join(' | '));
    const textOf = (search: SearchRecord) => new MetricsTable({...summary, search}).root.textContent ?? '';
    const halving = textOf({...searchRecord(), mode: 'best', budgetSeconds: undefined, maxTrials: 100,
      strategy: 'halving'});
    expect(halving.includes('Search: Find best model by Accuracy, limit 100 trials, Focus on leaders: 1 method, ' +
      'chosen by the highest Accuracy − SE'), true, halving);
    const continued = textOf({...searchRecord(), maxTrials: 50});
    expect(continued.includes('Search: Tune by Accuracy, limit 1 min + 50 trials: 12 trials of 1 method'), true,
      continued);
    const optimistic = textOf(searchRecord());
    expect(optimistic.includes('Validation after a search is optimistic'), true, optimistic);
  });

  test('Tune on a table with a text feature trains only its winner', async () => {
    const table = gappedTable(true);
    const view = await openTrainView(table);
    try {
      view.methodInput.value = 'Decision Tree';
      await waitUntil(() => view.lastTraining?.engine.name === 'Decision Tree' && isSettled(view),
        () => `Decision Tree did not train: ${trainState(view)}`, TIMEOUT);
      view.tuneSettings.setMode(AUTO_TUNE);
      await waitUntil(() => isSettled(view) && !isDisabled(view.tuneButton),
        () => `Tune is not offered: ${trainState(view)}`, WAIT_MS);
      const {metric, space} = view.tuneSettings.choice();
      const before = view.runs.length;
      await view.startSearch('tune', {metric, space, maxTrials: 2});
      await waitUntil(() => isSettled(view), () => `The results stay busy: ${trainState(view)}`, TIMEOUT);
      expect(view.runs.length, before + 1, `runs ${JSON.stringify(view.runs.map((r) => [r.engine.name,
        r.search?.mode]))}`);
      expect(view.runs[0].search?.mode, 'tune');
      expect(view.lastTraining?.result.search !== undefined, true, 'the tuned model is not the last training');
    } finally {
      await closeTrainView(view, [table]);
    }
  }, {timeout: TIMEOUT * 2});

  test('Auto-tune or Auto chosen over a live model drops its verdict at once: the heading and the hint follow the mode',
    async () => {
      const iris = await openIris();
      const view = await openTrainView(iris);
      const heading = () => view.modelCards.heading.textContent ?? '';
      const expectShown = () => expect(view.modelCards.notTrained === null && shownRun(view) !== null, true,
        `no model is shown: ${heading()}`);
      try {
        if (view.lastTraining?.engine.name !== 'XGBoost')
          await retrain(view, () => view.methodInput.value = 'XGBoost', (t) => t.engine.name === 'XGBoost');
        expectShown();
        view.tuneSettings.setMode(AUTO_TUNE);
        expect(heading().includes('XGBoost') && heading().includes('Not tuned yet'), true, heading());
        expect(shownRun(view) === null && resultsText(view).includes('Click Tune'), true, resultsText(view));

        await retrain(view, () => view.tuneSettings.setMode(MANUAL), (t) => t.engine.name === 'XGBoost');
        expectShown();
        view.methodInput.value = AUTO;
        expect(heading().includes('Best method') && heading().includes('Not searched yet'), true, heading());
        expect(shownRun(view) === null && resultsText(view).includes('Click Find'), true, resultsText(view));
      } finally {
        await closeTrainView(view, [iris]);
      }
    }, {timeout: TIMEOUT * 2});
});

/** Each row of [table] as its cells' texts. */
const tableRows = (table: HTMLElement) =>
  Array.from(table.querySelectorAll('tr'), (row) => Array.from(row.cells, (cell) => cell.textContent ?? ''));

/** Runs [body] with a store of kept models of the default limits but [limits] in place of the tab's, put back after. */
async function withKeptModels(limits: Partial<KeptLimits>, body: () => Promise<void>): Promise<void> {
  const previous = TrainView.keptModels;
  TrainView.keptModels = new KeptModels<SessionRun, Training>({...keptLimits(), ...limits});
  try {
    await body();
  } finally {
    TrainView.keptModels = previous;
  }
}

const keptStatus = (run: SessionRun) => `${TrainView.keptModels.status(run)}`;

/** The grid row of [run] in [view]. */
const pinnedRow = (view: TrainView, run: SessionRun) => view.modelCards.rows.find((r) => r.run === run);

/** [engine] whose fits throw a memory error while [failing] is on. */
function memoryFailing(engine: Engine, failing: {isOn: boolean}): Engine {
  const train = engine.functions.train;
  if (train === undefined)
    throw new Error(`${engine.name} has no train`);
  const stub: DG.Func = Object.create(train);
  stub.apply = (params) => failing.isOn ? Promise.reject(new RangeError('Array buffer allocation failed')) :
    train.apply(params);
  return {...engine, functions: {...engine.functions, train: stub}};
}

category('UI: Compared models', () => {
  testStorageHooks();

  test('kindLine, headKind, settingsOf, settingsTable', async () => {
    const engine = xgboost();
    const defaults = defaultHyperparameters(engine);
    const candidate = (method: string): CandidateRecord => ({method, trials: 4, outcome: 'complete'});
    const find = (methods: string[]): SearchRecord =>
      ({...searchRecord(), mode: 'best', methods: methods.map(candidate)});
    expectArray([RunInfo.kindLine({settingsStatus: 'Default'}), RunInfo.kindLine({settingsStatus: 'Customized'}),
      RunInfo.kindLine({settingsStatus: 'Auto-tuned', search: searchRecord()}),
      RunInfo.kindLine({settingsStatus: 'Auto-tuned', search: find(['XGBoost'])}),
      RunInfo.kindLine({settingsStatus: 'Auto-tuned', search: find(['XGBoost', 'SVM'])})],
    ['Default settings', 'Customized settings', 'Auto-tuned settings', 'Auto-tuned settings', 'Auto-tuned model']);

    const properties = visibleHyperparametersOf(engine);
    const entries = (values: Record<string, unknown>) => properties
      .map((p) => `${DG.StringUtils.camelCaseToSentence(p.caption || p.name)} ${String(values[p.name])}`);
    expect(properties.some((p) => p.name === 'iterations'), true, 'XGBoost has no iterations');
    const shown = (values: typeof defaults) => RunInfo.settingsOf({engine, hyperparameters: values})
      .map((s) => `${s.caption} ${s.value}`);
    expectArray(shown(defaults), entries(defaults));
    expectArray(shown({...defaults, iterations: 30}), entries({...defaults, iterations: 30}));
    expectArray(RunInfo.settingsOf({engine, hyperparameters: defaults}).map((s) => s.description),
      properties.map((p) => p.description ?? ''));

    expect(RunInfo.headKind({engine, settingsStatus: 'Customized'}),
      RunInfo.kindLine({settingsStatus: 'Customized'}));
    const noSettings = RunInfo.headKind({engine: emptyEngine('forge-test-a'), settingsStatus: 'Default'});
    expect(noSettings === undefined, true, 'A method without settings has a kind on its card');

    const settings = (n: number) => Array.from({length: n}, (_, i) =>
      ({caption: `Setting ${i}`, value: `${i}`, description: i === 0 ? '' : `What ${i} does`}));
    for (const n of [1, 3, 5]) {
      expectJson(tableRows(RunInfo.settingsTable(settings(n))),
        Array.from({length: n}, (_, i) => [`Setting ${i}`, `${i}`]));
    }
  });

  test('ModelCards: a run loses its kept model when it is neither current nor compared; the current and Best are ' +
    'protected', async () => {
    const run = (number: number, accuracy: number) =>
      sessionRun(number, {metrics: {train: {accuracy}, validation: {accuracy}}});
    const dropped: number[] = [];
    const cards = new ModelCards(() => {}, (...runs) => dropped.push(...runs.map((r) => r.number)), () => {});
    cards.update(ModelCards.keyOf('label', DEFAULT_VALIDATION, 42), true);
    const [r1, r2, r3] = [run(1, 0.9), run(2, 0.8), run(3, 0.7)];
    cards.setCurrent(r1);
    cards.pin(r1);
    cards.setCurrent(r2);
    cards.setCurrent(r3);
    expectArray(dropped, [2]);
    // One row has no Best: only the current model is protected.
    expectArray([r1, r2, r3].map((r) => cards.isProtected(r)), [false, false, true]);

    expectArray(cards.rows.map((r) => r.run.number), [1]);

    cards.pin(r3);
    cards.unpin(r3);
    cards.unpin(r1);
    expectArray(dropped, [2, 1]);
    cards.pin(r3);
    cards.clear();
    expectArray(dropped, [2, 1, 3]);
  });

  test('ModelCards: the grid ranks the compared models, marks the current model\'s row and Best over the rows, ' +
    'follows the key, shows all its rows each time it shows; the ribbon\'s "+" and the group', async () => {
    const run = (number: number, metrics: MetricValues) =>
      sessionRun(number, {metrics: {train: metrics, validation: metrics}});
    const key = ModelCards.keyOf('label', DEFAULT_VALIDATION, 42);
    const restored: SessionRun[] = [];
    const newCards = () => {
      const cards = new ModelCards((r) => restored.push(r), () => {}, () => {});
      cards.update(key, true);
      document.body.append(cards.group.root);
      return cards;
    };
    const showsRows = async (c: ModelCards, what: string) => {
      const grid = c.grid;
      const height = () => grid.colHeaderHeight + c.rows.length * grid.props.rowHeight;
      await waitUntil(() => grid.colHeaderHeight > 0 && grid.root.offsetHeight >= height(),
        () => `${what}: the grid is ${grid.root.offsetHeight} px for ${height()} px of header and rows`, WAIT_MS);
    };
    const cards = newCards();
    const lower = newCards();
    try {
      const numbers = () => cards.rows.map((r) => r.run.number);
      const [r1, r2, r3, r4] = [run(1, {accuracy: 0.9}), run(2, {accuracy: 0.8}), run(3, {accuracy: 0.7}),
        run(4, {accuracy: 0.9})];
      expect(isDisabled(cards.addButton), true, '"+" is enabled without a current model');
      cards.setCurrent(r3);
      expect(cards.rows.length, 0);
      expect(`${isShown(cards.group.root)} ${cards.group.isExpanded}`, 'false false');
      expect(isDisabled(cards.addButton), false, '"+" is disabled with a current model');

      cards.pin(r1);
      expect(isShown(cards.group.root) && cards.group.isExpanded, true, 'the first added model did not show the group');
      await showsRows(cards, 'The first added model');
      cards.pin(r2);
      expectArray(numbers(), [1, 2]);
      expectArray(cards.rows.map((r) => r.isCurrentModel), [false, false]);
      expectArray(cards.rows.map((r) => r.isBest), [true, false]);
      expectArray([r3, r1, r2].map((r) => cards.isProtected(r)), [true, true, false]);
      expect(cards.grid.dataFrame.currentRowIdx, -1);

      cards.group.setExpanded(false);
      cards.addButton.click();
      expect(cards.group.isExpanded, false, 'an added model expanded the group the user collapsed');
      expect(isDisabled(cards.addButton), true, '"+" is enabled while the grid has the current model');
      expectArray(numbers(), [1, 2, 3]);
      expectArray(cards.rows.map((r) => r.isCurrentModel), [false, false, true]);
      expect(cards.grid.dataFrame.currentRowIdx, 2);
      expectArray(cards.rows.map((r) => r.isBest), [true, false, false]);
      cards.group.setExpanded(true);
      await showsRows(cards, 'A model added while the group was collapsed');
      cards.pin({...r3, number: 5});
      expect(cards.rows.length, 3);

      cards.setCurrent(r4);
      expect(cards.isProtected(r4) && !isDisabled(cards.addButton), true, 'the current model out of the grid');
      expect(cards.grid.dataFrame.currentRowIdx, -1);
      expectArray(Array.from(cards.grid.getRowOrder()), [0, 1, 2]);

      cards.update(ModelCards.keyOf('other', DEFAULT_VALIDATION, 42), true);
      expect(cards.rows.length, 0);
      expect(isDisabled(cards.addButton), true, '"+" is enabled for a model of other data');
      expect(isShown(cards.group.root), false, 'the group shows without a row');
      cards.update(key, true);
      expectArray(numbers(), [1, 2, 3]);
      await showsRows(cards, 'The rows of the data shown again');

      cards.setNotTrained('forge-test-a');
      expect(`${cards.notTrained} ${isDisabled(cards.addButton)}`, 'forge-test-a true', '"+" is enabled');
      expect(`${isShown(cards.heading)} ${cards.heading.querySelector('h2')?.textContent}`, 'true forge-test-a');
      expect(cards.heading.querySelector<HTMLElement>('.forge-card-status')?.dataset.forgeQuality, 'not-trained');
      cards.setNotTrained(null);
      expect(`${cards.notTrained} ${isDisabled(cards.addButton)}`, 'null false', '"+" after the model is shown');
      cards.update(key, false);
      expect(isDisabled(cards.addButton), true, '"+" is enabled while the model cannot be added');
      cards.update(key, true);

      cards.clickRow(1);
      expect(restored.length === 1 && restored[0] === r2, true, 'a row click did not restore its run');
      expect(cards.grid.dataFrame.currentRowIdx, -1);
      cards.removeRow(0);
      expect(cards.pinned.includes(r1), false);
      expectArray(numbers(), [2, 3]);

      const [r6, r7] = [run(6, {accuracy: 0.9, logLoss: 0.3}), run(7, {accuracy: 0.8, logLoss: 0.2})];
      lower.setCurrent(r6);
      lower.pin(r6);
      lower.pin(r7);
      expectArray(lower.rows.map((r) => r.run.number), [6, 7]);
      expect(lower.rows[0].isCurrentModel, true);
      expectArray(lower.rows.map((r) => r.isBest), [true, false]);
      lower.rankBy.value = METRIC_LABELS.logLoss;
      expectArray(lower.rows.map((r) => r.run.number), [7, 6]);
      expectArray(lower.rows.map((r) => r.isBest), [true, false]);
      expectArray(Array.from(lower.grid.getRowOrder()), [0, 1]);
      expectArray(lower.grid.dataFrame.columns.names(), ['Model', 'Quality', 'Score']);
      lower.removeRow(1);
      expectArray(lower.rows.map((r) => r.run.number), [7]);
      expectArray([lower.rows[0].isBest, lower.isProtected(r6), isDisabled(lower.addButton)], [false, true, false]);
      lower.removeRow(0);
      expect(isShown(lower.group.root), false, 'the group shows after its last row is removed');
      lower.pin(r7);
      lower.pin(r6);
      await showsRows(lower, 'Models added after the last row was removed');
    } finally {
      cards.group.root.remove();
      lower.group.root.remove();
    }
  });

  test('qualityOfRun gives the state of the run\'s record', async () => {
    const metricsOf = (train: number, validation: number, rows: number) => ({
      train: {balancedAccuracy: train}, validation: {balancedAccuracy: validation},
      dummy: {train: {balancedAccuracy: 0.5}, validation: {balancedAccuracy: 0.5}},
      rows: {train: rows, validation: rows},
      classRows: {train: {a: rows / 2, b: rows / 2}, validation: {a: rows / 2, b: rows / 2}}});
    const stateOf = (train: number, validation: number, rows = 1000) =>
      RunInfo.qualityOfRun({metrics: metricsOf(train, validation, rows)})?.state;
    expectArray([stateOf(0.97, 0.95), stateOf(1, 0.75, 2000), stateOf(0.6, 0.51)],
      ['reliable', 'overtrained', 'ineffective']);
    expect(RunInfo.qualityOfRun({}) === undefined, true, 'a state without metrics');
    const search: SearchRecord = {mode: 'best', metric: 'balancedAccuracy', seed: 1, trials: 20, completed: 20,
      pruned: 0, failed: 0, elapsedMs: 1, stopped: 'trials', leaders: []};
    const searched = RunInfo.qualityOfRun({metrics: metricsOf(0.97, 0.95, 1000), search});
    expect(`${searched?.split} ${searched?.allowance}`, 'validation 0.032', 'The search allowance of a run');
  });

  test('the heading\'s verdict and Insights & Tips give one state, whatever Rank by', async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    try {
      const status = () => view.modelCards.heading.querySelector<HTMLElement>('.forge-card-status');
      const expectAgreement = (label: string) => {
        const run = view.modelCards.current;
        const quality = run === undefined ? undefined : RunInfo.qualityOfRun(run);
        if (quality === undefined)
          throw new Error('The current run has no quality');
        expect(status()?.dataset.forgeQuality, quality.state, `the heading's state by ${label}`);
        const items = qualityInsights(quality, 'Species').map((i) => i.text);
        const shown = insightTexts(view.resultsPane.root);
        expectArray(shown.slice(0, items.length), items);
        return `${quality.state} ${items.join(' ')}`;
      };
      const first = expectAgreement('Balanced accuracy');
      view.modelCards.rankBy.value = METRIC_LABELS.logLoss;
      expect(expectAgreement('Log loss'), first, 'Rank by changed the state');
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('a compared model\'s row whose model is kept shows it at once as the current model and Runs row; nothing trains',
    async () => withKeptModels({}, async () => {
      const table = twoClassTable(100);
      const view = await openTrainView(table, [instantEngine()]);
      try {
        const first = view.runs[0];
        const training = view.lastTraining;
        view.modelCards.pin(first);
        expect(`${pinnedRow(view, first) !== undefined} ${keptStatus(first)}`, 'true kept');
        await retrain(view, () => setHyperparameter(view, 'iterations', 30));
        const count = view.runs.length;
        view.restoreRun(first);
        expect(view.lastTraining === training, true, 'the kept training is not the last one');
        expect(view.hyperparameterInputs.get('iterations')?.value, 20, 'The run\'s inputs are not set');
        await waitUntil(() => isSettled(view) && shownRun(view) === training?.runId,
          () => `The kept model is not shown: ${trainState(view)}`, WAIT_MS);
        expect(view.lastTraining === training && view.runs.length === count, true, 'the restore trained');
        expect(view.modelCards.current === first, true, 'the restored run is not the current model');
        expect(runsFrame(view).currentRowIdx, view.runs.indexOf(first));
        expect(isDisabled(view.saveButton), false, 'Save is disabled');
      } finally {
        await closeTrainView(view, [table]);
      }
    }), {timeout: TIMEOUT});

  test('a compared model\'s row whose model was released to stay within the budget trains again', async () =>
    withKeptModels({budgetBytes: 1}, async () => {
      const table = twoClassTable(100);
      const view = await openTrainView(table, [instantEngine()]);
      try {
        await retrain(view, () => view.featuresInput.value = [table.getCol('b')]);
        const weak = view.runs[0];
        view.modelCards.pin(weak);
        await retrain(view, () => view.featuresInput.value = columnsOf(table, ['a', 'b']));
        expectArray([keptStatus(weak), keptStatus(view.runs[0])], ['released', 'kept']);
        expect(pinnedRow(view, weak) !== undefined, true, 'the released model has no row');
        const count = view.runs.length;
        await retrain(view, () => view.restoreRun(weak));
        expect(view.runs.length, count + 1);
      } finally {
        await closeTrainView(view, [table]);
      }
    }), {timeout: TIMEOUT});

  test('a kept model of a table changed since trains again', async () => withKeptModels({}, async () => {
    const table = twoClassTable(100);
    const view = await openTrainView(table, [instantEngine()]);
    try {
      const first = view.runs[0];
      view.modelCards.pin(first);
      await retrain(view, () => setHyperparameter(view, 'iterations', 30));
      table.getCol('a').set(0, 5.5);
      await waitUntil(() => isSettled(view), () => `The view stays busy: ${trainState(view)}`, WAIT_MS);
      const count = view.runs.length;
      await retrain(view, () => view.restoreRun(first));
      expect(view.runs.length, count + 1);
    } finally {
      await closeTrainView(view, [table]);
    }
  }), {timeout: TIMEOUT});

  test('the compared model\'s row of the shown model on a table changed since trains again and then shows the new run',
    async () => withKeptModels({}, async () => {
      const table = twoClassTable(100);
      const view = await openTrainView(table, [instantEngine()]);
      try {
        const first = view.runs[0];
        view.modelCards.pin(first);
        table.getCol('a').set(0, 5.5);
        await waitUntil(() => isSettled(view), () => `The view stays busy: ${trainState(view)}`, WAIT_MS);
        const [count, shown] = [view.runs.length, shownRun(view)];
        await retrain(view, () => view.restoreRun(first));
        expect(view.runs.length, count + 1);
        expect(shownRun(view) !== shown, true, 'the shown run did not change');
        const again = view.runs[0];
        const {pinned} = view.modelCards;
        expect(pinned.length === 1 && pinned[0] === again, true, 'the row does not show the new run');
        expect(pinnedRow(view, first) === undefined, true, 'the old run\'s row stays');
        expect(`${keptStatus(again)} ${view.modelCards.current === again}`, 'kept true');
        expect(view.modelCards.isProtected(again), true, 'the new run is not protected');

        table.getCol('a').set(1, 6.5);
        await retrain(view, () => view.restoreRun(again));
        expect(view.runs.length, count + 2);
        expect(view.modelCards.pinned.length === 1 && view.modelCards.pinned[0] === view.runs[0], true,
          'the row does not show the newest run');
      } finally {
        await closeTrainView(view, [table]);
      }
    }), {timeout: TIMEOUT});

  test('the compared model\'s row of a model that is not kept shows the run of its model that trained last', async () =>
    withKeptModels({maxEntryBytes: 0}, async () => {
      const table = twoClassTable(100);
      const view = await openTrainView(table, [instantEngine()]);
      try {
        const first = view.runs[0];
        view.modelCards.pin(first);
        table.getCol('a').set(0, 5.5);
        await waitUntil(() => isSettled(view), () => `The view stays busy: ${trainState(view)}`, WAIT_MS);
        const count = view.runs.length;
        await retrain(view, () => view.restoreRun(first));
        expect(view.runs.length, count + 1);
        const again = view.runs[0];
        const {pinned} = view.modelCards;
        expect(pinned.length === 1 && pinned[0] === again, true, 'the row does not show the new run');
        expect(pinnedRow(view, first) === undefined, true, 'the old run\'s row stays');
        expect(`${keptStatus(again) === 'kept'} ${view.modelCards.current === again}`, 'false true');
      } finally {
        await closeTrainView(view, [table]);
      }
    }), {timeout: TIMEOUT});

  test('an unpinned model, the models of a Table change and of a closed view are released', async () =>
    withKeptModels({}, async () => {
      const store = TrainView.keptModels;
      const tables = [grok.shell.addTable(twoClassTable(100)), grok.shell.addTable(twoClassTable(100))];
      const view = await openTrainView(tables[0], [instantEngine()]);
      try {
        const first = view.runs[0];
        view.modelCards.pin(first);
        await retrain(view, () => setHyperparameter(view, 'iterations', 30));
        const second = view.runs[0];
        view.modelCards.unpin(first);
        expect(store.status(first) === undefined, true, 'an unpinned model is kept');
        const [before, features] = [view.lastTraining, view.featuresInput];
        view.tableInput.value = tables[1];
        await waitUntil(() => view.featuresInput !== features, 'The form was not rebuilt', WAIT_MS);
        expect(store.status(second) === undefined, true, 'a Table change kept the models of the table before');
        await awaitTrained(view, before);
      } finally {
        await closeTrainView(view, tables);
        for (const table of tables)
          grok.shell.closeTable(table);
      }
      expect(store.totalBytes, 0);
    }), {timeout: TIMEOUT});

  test('a memory error releases the kept models but the current and the Best', async () =>
    withKeptModels({}, async () => {
      const table = twoClassTable(100);
      const failing = {isOn: false};
      const view = await openTrainView(table, [memoryFailing(instantEngine(), failing)]);
      try {
        await retrain(view, () => view.featuresInput.value = [table.getCol('b')]);
        const weak = view.runs[0];
        view.modelCards.pin(weak);
        await retrain(view, () => view.featuresInput.value = columnsOf(table, ['a', 'b']));
        const current = view.runs[0];
        expectArray([keptStatus(weak), keptStatus(current)], ['kept', 'kept']);
        failing.isOn = true;
        setHyperparameter(view, 'iterations', 30);
        await waitUntil(() => view.runs[0].status === 'failed' && isSettled(view),
          () => `The training does not fail: ${trainState(view)}`, WAIT_MS);
        expectArray([keptStatus(weak), keptStatus(current)], ['released', 'kept']);
      } finally {
        await closeTrainView(view, [table]);
      }
    }), {timeout: TIMEOUT});

  test('a memory error in a search trial releases the kept models but the current and the Best', async () =>
    withKeptModels({}, async () => {
      const table = twoClassTable(100);
      const failing = {isOn: false};
      const engine = memoryFailing(instantEngine(), failing);
      const view = await openTrainView(table, [engine]);
      try {
        await retrain(view, () => view.featuresInput.value = [table.getCol('b')]);
        const weak = view.runs[0];
        view.modelCards.pin(weak);
        await retrain(view, () => view.featuresInput.value = columnsOf(table, ['a', 'b']));
        const current = view.runs[0];
        expectArray([keptStatus(weak), keptStatus(current)], ['kept', 'kept']);
        failing.isOn = true;
        view.tuneSettings.setMode(AUTO_TUNE);
        await waitUntil(() => isSettled(view) && !isDisabled(view.tuneButton),
          () => `Tune is not offered: ${trainState(view)}`, WAIT_MS);
        const {metric, space} = view.tuneSettings.choice();
        await view.startSearch('tune', {metric, space, maxTrials: 2});
        await waitUntil(() => isSettled(view), () => `The results stay busy: ${trainState(view)}`, WAIT_MS);
        expectArray([keptStatus(weak), keptStatus(current)], ['released', 'kept']);
      } finally {
        await closeTrainView(view, [table]);
      }
    }), {timeout: TIMEOUT});
});

/** A Find best model block outside a view, on [store]. */
const newFind = (store: SearchStore = new Map()) =>
  new FindSettings(ui.input.choice('Method', {items: ['Auto'], value: 'Auto'}), store, {onChanged: () => {}});

/** XGBoost (quick), SVM (probabilities as an input) and RealMLP (slow). */
const findEntries = (): MethodEntry[] => [{name: 'XGBoost', isLive: true, isServer: false, probabilities: 'always'},
  {name: 'SVM', isLive: true, isServer: false, probabilities: 'input'},
  {name: 'RealMLP', isLive: false, isServer: false, probabilities: 'always'}];

/** Drops [find]'s subscriptions. */
function closeFind(find: FindSettings): void {
  for (const sub of find.subs)
    sub.unsubscribe();
}

category('UI: Find best', () => {
  testStorageHooks();

  test('FindSettings.load: the limit and only the yes/no method toggles; an old stored time becomes whole minutes',
    async () => {
      const loaded = (value: object) => FindSettings.load(new Map<string, object>([[FIND_KEY, value]]));
      const limits = (value: object) => {
        const {limit, minutes, trials} = loaded(value);
        return `${limit} ${minutes} ${trials}`;
      };
      expectArray([limits({seconds: 30, trials: 70}), limits({strategy: 'halving', limit: TRIALS, minutes: 7,
        trials: 40}), limits({expanded: true, seconds: 3600.5})],
      [`${TIME} 1 70`, `${TRIALS} 7 40`, `${TIME} 60 100`]);
      expectJson(loaded({overrides: {XGBoost: false, SVM: 'yes', RealMLP: true}}).overrides,
        {XGBoost: false, RealMLP: true});
      expectJson(loaded({overrides: 3}).overrides, {});
    }, {timeout: TIMEOUT});

  test('FindSettings: the defaults until changed; the metric, the limit and the method toggles show in ' +
    'customizedItems and come back in a new block on the same store; the limit is checked; equal split', async () => {
    const store: SearchStore = new Map();
    const newShown = () => {
      const block = newFind(store);
      block.setTask('classification');
      block.setMethods(findEntries());
      return block;
    };
    let find = newShown();
    try {
      expectJson(find.choice(), {metric: 'balancedAccuracy', strategy: 'equal', maxTrials: 100, methods: ['XGBoost']});
      expectArray(find.customizedItems(), []);

      pick(find.metric, 'f1');
      find.limit.kind.value = TIME;
      find.limit.minutes.value = 5;
      find.candidates.value = ['XGBoost', 'SVM'];
      const changed = {metric: 'f1', strategy: 'equal', budgetSeconds: 300, methods: ['XGBoost', 'SVM']};
      expectJson(find.choice(), changed);
      expect(find.customizedItems().length, 3, find.customizedItems().join('; '));

      closeFind(find);
      find = newShown();
      expectJson(find.choice(), changed);
      expect(find.customizedItems().length, 3, find.customizedItems().join('; '));

      find.limit.kind.value = TRIALS;
      find.limit.trials.value = 1;
      find.candidates.value = find.candidates.items;
      expect(find.problem() !== null, true, 'fewer trials than checked methods are accepted');
      expect(find.isExpanded, true, 'the limit error does not show Search options');
    } finally {
      closeFind(find);
    }
  }, {timeout: TIMEOUT});

  test('FindSettings: Candidates checks the quick methods at a quick limit, every one above it, and lists only the ' +
    'methods the server and probability rules allow', async () => {
    const entry = (name: string, isLive: boolean, probabilities: MethodEntry['probabilities'], isServer = false) =>
      ({name, isLive, isServer, probabilities});
    const noProbabilities = 'forge-test-no-probabilities';
    const find = newFind();
    try {
      find.setTask('classification');
      find.setMethods([entry('XGBoost', true, 'always'), entry('SVM', true, 'input'),
        entry('RealMLP', false, 'always'), entry(noProbabilities, true, 'none'),
        entry('forge-test-server', true, 'always', true)]);
      expectArray(find.candidates.items, ['XGBoost', 'SVM', 'RealMLP', noProbabilities]);
      expectArray(find.checkedMethods, ['XGBoost', noProbabilities]);
      find.limit.kind.value = TIME;
      find.limit.minutes.value = 5;
      expectArray(find.checkedMethods, ['XGBoost', 'SVM', 'RealMLP', noProbabilities]);
      find.limit.minutes.value = 1;
      expectArray(find.checkedMethods, ['XGBoost', noProbabilities]);

      find.setPredictProbability(true);
      expectArray(find.candidates.items, ['XGBoost', 'SVM', 'RealMLP']);
      find.setPredictProbability(false);
      pick(find.metric, 'auc');
      expectArray(find.candidates.items, ['XGBoost', 'SVM', 'RealMLP']);

      find.candidates.value = [];
      expect(find.problem(), 'Check at least one method');
    } finally {
      closeFind(find);
    }
  }, {timeout: TIMEOUT});

  test('Find best model\'s winner is the current model and the search\'s row; "+" keeps it once; Auto shows no ' +
    'model until the search; a change after the winner disables Save', async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    try {
      const cards = view.modelCards;
      await chooseAuto(view);
      expect(cards.notTrained !== null, true, 'Auto shows a model before the search');
      expect(isDisabled(view.saveButton) && isDisabled(cards.addButton), true, 'Save or "+" is enabled in Auto');
      expect(isShown(view.findButton), true, 'Find is hidden in Auto');
      const runs = view.runs.length;
      await searchBest(view, ['XGBoost']);
      expect(view.runs.length, runs + 1, 'the search did not add its winner');
      expect(cards.notTrained === null, true, 'the winner shows as Not trained');
      expect(isDisabled(view.saveButton), false, 'Save is disabled for the winner');
      expect(cards.current?.search?.mode, 'best', `the winner is not current: runs ${JSON.stringify(view.runs.map((r) =>
        [r.status, r.search?.mode]))}`);
      expect(`${cards.pinned.length} ${cards.found.length} ${cards.isFound(cards.current)}`, '0 1 true',
        'the winner is not the search\'s row');
      expect(isShown(cards.group.root) && cards.group.isExpanded && !isDisabled(cards.addButton), true,
        'the group is hidden or "+" is disabled');
      cards.addButton.click();
      expect(`${cards.pinned.length === 1 && cards.pinned[0] === cards.current} ${cards.found.length}`, 'true 0',
        '"+" did not keep the winner');
      await findBest(view, ['XGBoost']);
      expect(cards.pinned.length, 1, 'the continued Find removed the "+" row');
      cards.addButton.click();
      const current = cards.current;
      expect(current !== undefined && cards.pinned.filter((run) => isSameInputs(run, current)).length, 1,
        'the continued winner is added twice or not at all');
      view.featuresInput.value = columnsOf(iris, ['Sepal.Length', 'Sepal.Width']);
      expect(isDisabled(view.saveButton), true, 'Save stays enabled after a change');
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('a disabled Find has a gate overlay for its tooltip', async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    try {
      view.methodInput.value = AUTO;
      await waitUntil(() => isSettled(view) && !isDisabled(view.findButton),
        () => `Find is not offered: ${trainState(view)}`, WAIT_MS);
      view.findSettings.candidates.value = [];
      await waitUntil(() => isDisabled(view.findButton) &&
        overlaysOf(view.findButton).some((o) => o.classList.contains('forge-gate-overlay')),
      () => `The disabled Find has no forge-gate-overlay: ${trainState(view)}`, WAIT_MS);
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT});

  test('the heading keeps Not searched yet / Not tuned yet while the winner trains, never Not trained', async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    const headings: string[] = [];
    const observer = new MutationObserver(() => headings.push(view.modelCards.heading.textContent ?? ''));
    try {
      await chooseAuto(view);
      observer.observe(view.modelCards.heading, {childList: true, subtree: true, characterData: true});
      await searchBest(view, ['XGBoost']);
      expect(headings.some((h) => h.includes('Not trained')), false, `Find: ${headings.join(' | ')}`);
      expect(view.modelCards.notTrained === null, true, 'the winner is not shown');

      view.tuneSettings.setMode(AUTO_TUNE);
      await waitUntil(() => isSettled(view) && !isDisabled(view.tuneButton),
        () => `Tune is not offered: ${trainState(view)}`, WAIT_MS);
      headings.length = 0;
      const {metric, space} = view.tuneSettings.choice();
      await view.startSearch('tune', {metric, space, maxTrials: 2});
      await waitUntil(() => isSettled(view), () => `The results stay busy: ${trainState(view)}`, TIMEOUT);
      expect(headings.some((h) => h.includes('Not trained')), false, `Tune: ${headings.join(' | ')}`);
      expect(view.modelCards.notTrained === null, true, 'the tuned model is not shown');
    } finally {
      observer.disconnect();
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT * 2});

  test('Find best model on data with gaps and a text feature trains only its winner, and the form shows its missing ' +
    'values', async () => {
    const table = gappedTable(true);
    const view = await openTrainView(table);
    try {
      const before = view.runs.length;
      await findBest(view, ['Decision Tree']);
      const runs = () => JSON.stringify(view.runs.map((r) => [r.engine.name, r.search?.mode, r.missingValues.mode]));
      expect(view.runs.length, before + 1, `runs ${runs()}`);
      const winner = view.runs[0];
      expect(`${winner.search?.mode} ${winner.missingValues.mode}`, 'best skip');
      expect(view.modelCards.current === winner, true, 'the winner is not the current model');
      expect(view.modelCards.pinned.length, 0, 'the winner is added to the comparison by itself');
      expect(view.lastTraining?.result.search !== undefined, true, 'the winner is not the last training');
      expect(view.missingValuesInputs.settings().mode, 'skip');
      expect(isShown(view.missingValuesInputs.choice.root), true, 'Missing values is hidden');

      view.restoreRun(winner);
      expect(resultsState(view).startsWith('false/'), true, `the winner retrains: ${trainState(view)}`);
      expect(view.runs.length, before + 1, `runs ${runs()}`);
    } finally {
      await closeTrainView(view, [table]);
    }
  }, {timeout: TIMEOUT * 2});

  test('a winner\'s row whose model is not kept trains again on its search rows to the same values, then is kept',
    async () => withKeptModels({}, async () => {
      const table = twoClassTable(600);
      const view = await openTrainView(table);
      try {
        await findBest(view, ['Decision Tree']);
        const winner = view.runs[0];
        expect(winner.search?.holdOut !== undefined && winner.metrics?.test !== undefined, true,
          'the winner has no hold out');
        view.modelCards.addButton.click();
        expect(view.modelCards.pinned[0] === winner, true, '"+" did not add the winner');
        TrainView.keptModels.release(winner);
        await retrain(view, () => {
          view.featuresInput.value = [table.getCol('a')];
        });
        const count = view.runs.length;
        await retrain(view, () => view.restoreRun(winner));
        expect(view.runs.length, count + 1);
        const again = view.runs[0];
        expectJson([again.search, again.rowCount, again.metrics?.validation, again.metrics?.test],
          [winner.search, winner.rowCount, winner.metrics?.validation, winner.metrics?.test]);
        expect(view.modelCards.pinned.length === 1 && view.modelCards.pinned[0] === again, true,
          'the row does not show the new training');
        expect(keptStatus(again), 'kept');

        await retrain(view, () => {
          view.featuresInput.value = [table.getCol('a')];
        });
        const [trained, shown] = [view.runs.length, view.lastTraining];
        view.restoreRun(again);
        await waitUntil(() => isSettled(view) && view.lastTraining !== shown,
          () => `The kept winner is not shown: ${trainState(view)}`, WAIT_MS);
        expect(view.runs.length, trained, 'the kept winner trained');
      } finally {
        await closeTrainView(view, [table]);
      }
    }), {timeout: TIMEOUT * 2});

  test('Find best model with Impute of other neighbors trains only its winner, which keeps them', async () => {
    const table = gappedTable(true);
    const view = await openTrainView(table);
    try {
      const missingValues = view.missingValuesInputs;
      view.methodInput.value = AUTO;
      missingValues.choice.value = 'Impute';
      const neighbors = missingValues.inputs.find((input) => input.caption === 'Neighbors');
      if (neighbors === undefined)
        throw new Error('Impute has no Neighbors');
      neighbors.value = Number(neighbors.value) + 2;
      const impute = missingValues.settings();
      await waitUntil(() => isSettled(view), () => `The results stay busy: ${trainState(view)}`, TIMEOUT);
      const before = view.runs.length;
      await findBest(view, ['Decision Tree']);
      const runs = () => JSON.stringify(view.runs.map((r) => [r.engine.name, r.search?.mode, r.missingValues]));
      expect(view.runs.length, before + 1, `runs ${runs()}`);
      const winner = view.runs[0];
      expect(winner.search?.mode, 'best');
      expectJson(winner.missingValues, impute);
      expect(view.modelCards.current === winner, true, 'the winner is not the current model');
      expect(view.lastTraining?.result.search !== undefined, true, 'the winner is not the last training');
      expectJson(missingValues.settings(), impute);
    } finally {
      await closeTrainView(view, [table]);
    }
  }, {timeout: TIMEOUT * 2});

  test('After a Find of two methods, a found model\'s row shows it with the search\'s missing values, no new run',
    async () => {
      const table = gappedTable(true);
      const view = await openTrainView(table);
      try {
        const before = view.runs.length;
        await findBest(view, ['Decision Tree', 'LDA']);
        expect(view.runs.length, before + 2, 'not one run per found model');
        const other = view.foundSearch?.models[1]?.run;
        if (other === undefined)
          throw new Error('The search has no second model');
        view.restoreRun(other);
        await waitUntil(() => isSettled(view) && view.lastTraining?.run === other,
          () => `The found model is not shown: ${trainState(view)}`, TIMEOUT);
        expect(view.runs.length, before + 2, 'a found model\'s row recorded a run');
        expect(`${view.lastTraining?.engine.name} ${view.missingValuesInputs.settings().mode}`,
          `${other.engine.name} skip`);
      } finally {
        await closeTrainView(view, [table]);
      }
    }, {timeout: TIMEOUT * 2});
});

const FOUND_METHODS = ['Decision Tree', 'LDA'];

/** The best model search [view] lists in **Compared models**; a test without one fails. */
function foundSearchOf(view: TrainView): FoundSearch {
  const search = view.foundSearch;
  if (search === undefined)
    throw new Error(`No search: runs ${view.runs.map((r) => r.engine.name).join(', ')}`);
  return search;
}

/** Shows [run] in [view] through its row and waits until it is shown. */
async function showFound(view: TrainView, run: SessionRun): Promise<void> {
  view.restoreRun(run);
  await waitUntil(() => isSettled(view) && view.lastTraining?.run === run,
    () => `${run.engine.name} is not shown: ${trainState(view)}`, TIMEOUT);
}

category('UI: Best model search', () => {
  test('A Find of two methods records a run per found model, the winner current; Compared models, the Leaderboard ' +
    'and the heat map show the runs\' values; clicks show the same numbers every time and record nothing', async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    try {
      const before = view.runs.length;
      await findBest(view, FOUND_METHODS);
      expect(view.runs.length, before + 2, 'not one run per found model');
      const search = foundSearchOf(view);
      const {metric} = search.plan;
      const runs = search.models.map((m) => m.run);
      const [winner] = runs;
      expect(view.runs[0] === winner && view.modelCards.current === winner, true, 'the winner is not current');
      const cards = view.modelCards;
      expect(isShown(cards.group.root) && cards.group.isExpanded, true, 'Compared models hidden');
      expect(cards.rows.find((r) => r.isCurrentModel)?.run === winner, true, 'the winner\'s row is not current');
      expect(runs.every((r) => r.settingsStatus === 'Auto-tuned' && r.search !== undefined), true,
        'a found model is not Auto-tuned');
      const scores = runs.map((r) => ModelGrid.scoreOf(r, metric) ?? NaN);
      expectArray(cards.rows.map((r) => r.score ?? NaN), runs.map((r) => r.metrics?.validation[metric] ?? NaN));
      expect(cards.rows.every((r, i) => r.run === runs[i] && r.isFound), true, 'the rows are not the found models');
      expect(scores.every((s, i) => i === 0 || directionOf(metric) * (scores[i - 1] - s) >= -1e-6), true,
        `not ordered by the cautious score: ${scores.join(', ')}`);

      view.panes.render();
      expect(view.panes.hasSearchPane, true, 'no Best model search');
      const results = new SearchResults(search, winner, () => {});
      const board = results.leaderboard.dataFrame;
      expect(board.columns.names().includes('#'), false, 'the Leaderboard has a # column');
      for (const [i, run] of runs.entries()) {
        expectFloat(board.columns.byIndex(1).get(i), run.metrics?.validation[metric] ?? NaN, 1e-6, 'Leaderboard');
        expectFloat(board.columns.byIndex(3).get(i), scores[i], 1e-6, 'Leaderboard cautious');
      }
      expect(`${metric} ${results.chartTitle}`, 'balancedAccuracy Recall by class');
      expectArray([SEARCH_TEXTS[1], SearchResults.chartTooltipOf(search), SearchResults.leaderboardTooltipOf(metric)],
        ['The models the best model search found: the best of each method, compared on the same validation rows.',
          'Each found model\'s recall on every class of the validation rows; red is better. Balanced accuracy is the ' +
          'mean of the class recalls.', 'Each method the search tried, with its best settings, ranked by Balanced ' +
          'accuracy minus its standard error: a cautious estimate. Click a row to show the model.']);
      expect(results.chartRoot?.childElementCount, 1, 'the heat map has notes');
      const heat = results.chart;
      if (!(heat instanceof DG.Grid))
        throw new Error('The chart of a multiclass search is not a heat map');
      expect(heat.dataFrame.columns.names().includes('#'), false, 'the heat map has a # column');
      const blueWhiteRed = JSON.stringify([DG.Color.blue, DG.Color.white, DG.Color.red]);
      const classCols = heat.dataFrame.columns.toList().slice(2);
      const cellValues = classCols.flatMap((c) => c.toList()).filter((v): v is number => typeof v === 'number');
      for (const col of classCols) {
        expect(`${col.name} ${col.meta.colors.getType()} ${col.getTag(DG.TAGS.COLOR_CODING_LINEAR)}`,
          `${col.name} ${DG.COLOR_CODING_TYPE.LINEAR} ${blueWhiteRed}`, 'not blue-white-red, the best red');
      }
      for (const col of classCols) {
        expectFloat(Number(col.getTag(DG.TAGS.COLOR_CODING_SCHEME_MAX)), Math.max(...cellValues), 1e-6,
          `${col.name}: not one shared scale`);
      }
      const mainName = heat.dataFrame.columns.byIndex(1).name;
      expect(`${heat.dataFrame.col(mainName)?.meta.colors.getType()} ${heat.col(mainName)?.isTextColorCoded}`,
        `${DG.COLOR_CODING_TYPE.OFF} false`, 'the main column is colour-coded');
      const marked = classCols.flatMap((c) => runs.map((_, i) => heat.cell(c.name, i).customText ?? ''))
        .filter((t) => t.includes('▼'));
      expect(marked.length, 0, `cells marked ▼: ${marked.join(', ')}`);
      const widthOf = (name: string) => heat.columns.byName(name)?.width ?? NaN;
      const classWidth = Math.max(...classCols.map((c) => widthOf(c.name)));
      expect(widthOf(mainName) <= classWidth + 12, true,
        `${mainName} is ${widthOf(mainName)} px, the class columns up to ${classWidth} px`);
      expect(mainName.includes(' ') && heat.props.colHeaderHeight >= 36, true,
        `the header row is ${heat.props.colHeaderHeight} px for ${mainName}`);
      for (const [i, run] of runs.entries())
        expectFloat(heat.dataFrame.columns.byIndex(1).get(i), cards.rows[i].score ?? NaN, 1e-6, run.engine.name);
      expectArray(heat.dataFrame.columns.toList().slice(2).map((c) => c.name).sort(),
        iris.getCol('Species').categories);

      for (let k = 0; k < 3; k++) {
        for (const run of [runs[1], winner]) {
          cards.clickRow(cards.rows.findIndex((r) => r.run === run));
          await waitUntil(() => isSettled(view) && view.lastTraining?.run === run,
            () => `${run.engine.name} is not shown: ${trainState(view)}`, TIMEOUT);
          expectFloat(view.lastTraining?.result.metrics.validation[metric] ?? NaN,
            cards.rows.find((r) => r.run === run)?.score ?? NaN, 1e-12, `${run.engine.name}, click ${k + 1}`);
          expect(cards.heading.textContent?.includes(run.engine.name), true, 'the heading');
          expect(cards.rows.find((r) => r.isCurrentModel)?.run === run, true, 'the found model\'s row is not current');
          expect(cards.grid.dataFrame.currentRowIdx, cards.rows.findIndex((r) => r.run === run), 'the current row');
        }
      }
      expect(view.runs.length, before + 2, 'a click recorded a run');
    } finally {
      await closeTrainView(view, [iris]);
    }
  }, {timeout: TIMEOUT * 3});

  test('A found model whose kept model went trains again to the same predictions, records nothing and is kept again',
    async () => withKeptModels({}, async () => {
      const iris = await openIris();
      const view = await openTrainView(iris);
      try {
        await findBest(view, FOUND_METHODS);
        const [winner, other] = foundSearchOf(view).models.map((m) => m.run);
        const count = view.runs.length;
        await showFound(view, other);
        const found = view.lastTraining?.result.outOfFold.prediction.toList() ?? [];
        await showFound(view, winner);
        TrainView.keptModels.release(other);
        await showFound(view, other);
        expect(view.runs.length, count, 'the retrain recorded a run');
        expectArray(view.lastTraining?.result.outOfFold.prediction.toList() ?? [], found);
        expect(found.length > 0, true, 'no predictions');
        expect(keptStatus(other), 'kept');
      } finally {
        await closeTrainView(view, [iris]);
      }
    }), {timeout: TIMEOUT * 2});

  test('"+" keeps a found row without the search\'s line; a second Find replaces the search\'s rows of Compared ' +
    'models, keeps the "+" one and releases the replaced ones', async () =>
    withKeptModels({}, async () => {
      const iris = await openIris();
      const view = await openTrainView(iris);
      try {
        await findBest(view, FOUND_METHODS);
        const cards = view.modelCards;
        const [winner, other] = foundSearchOf(view).models.map((m) => m.run);
        expectArray(comparedRows(view), [`${winner.engine.name} (found)`, `${other.engine.name} (found)`]);
        const foundLine = 'Found by the best model search';
        expectArray([modelTipLine(view, winner), modelTipLine(view, other)], [foundLine, foundLine]);
        expect(isDisabled(cards.addButton), false, '"+" is disabled on a found row');
        cards.addButton.click();
        expect(`${cards.pinned[0] === winner} ${cards.isFound(winner)} ${modelTipLine(view, winner)}`,
          `true false ${RunInfo.headKind(winner) ?? RunInfo.NO_SETTINGS}`,
          '"+" did not keep the winner with its kind line');
        expect(isDisabled(cards.addButton), true, '"+" stays enabled on a kept row');
        expect(modelTipLine(view, other), foundLine, '"+" took the other row\'s line');
        await showFound(view, other);
        const count = view.runs.length;
        await findBest(view, FOUND_METHODS);
        expect(view.runs.length, count + 2);
        const found = foundSearchOf(view).models.map((m) => m.run);
        const rows = cards.rows.map((r) => r.run);
        expect(`${rows.includes(winner)} ${cards.isFound(winner)} ${rows.includes(other)}`, 'true false false',
          'the second Find did not replace the search\'s rows');
        expect(rows.filter((r) => r !== winner).every((r) => found.includes(r) && cards.isFound(r)), true,
          'a row is neither kept nor the second search\'s');
        expect(`${keptStatus(winner)} ${keptStatus(other)}`, 'kept undefined', 'kept models');
      } finally {
        await closeTrainView(view, [iris]);
      }
    }), {timeout: TIMEOUT * 3});

  test('Every found model of a Find over more methods than the count cap is kept, outside the cap', async () =>
    withKeptModels({maxCount: 2}, async () => {
      const iris = await openIris();
      const view = await openTrainView(iris);
      try {
        await chooseAuto(view);
        await view.startSearch('best',
          {metric: 'balancedAccuracy', strategy: 'equal', maxTrials: 3, methods: [...FOUND_METHODS, 'Naive Bayes']});
        await waitUntil(() => isSettled(view), () => `The results stay busy: ${trainState(view)}`, TIMEOUT);
        const runs = foundSearchOf(view).models.map((m) => m.run);
        expect(runs.length, 3, 'not three found models');
        expectArray(runs.map(keptStatus), ['kept', 'kept', 'kept']);
        expect(view.modelCards.found.length, 3, 'not three search\'s rows in Compared models');
      } finally {
        await closeTrainView(view, [iris]);
      }
    }), {timeout: TIMEOUT * 3});

  test('A Features or Target change drops the search\'s rows of Compared models, Best model search and their kept ' +
    'models, but the rows added with "+"', async () => withKeptModels({}, async () => {
    const iris = await openIris();
    const view = await openTrainView(iris);
    try {
      for (const change of ['Features', 'Target']) {
        await findBest(view, FOUND_METHODS);
        const [winner, other] = foundSearchOf(view).models.map((m) => m.run);
        view.modelCards.addButton.click();
        expect(view.modelCards.pinned.includes(winner), true, `${change}: "+" did not add the winner`);
        if (change === 'Features')
          view.featuresInput.value = columnsOf(iris, ['Sepal.Length', 'Sepal.Width', 'Petal.Width']);
        else
          view.targetInput.value = iris.getCol('Petal.Length');
        await waitUntil(() => view.foundSearch === undefined, `${change}: the search stays`, WAIT_MS);
        expect(`${view.modelCards.found.length} ${view.modelCards.pinned.includes(winner)}`, '0 true',
          `${change}: the search's rows stay or the "+" one went`);
        view.panes.render();
        expect(view.panes.hasSearchPane, false, `${change}: Best model search shown`);
        expect(`${keptStatus(winner)} ${keptStatus(other)}`, 'kept undefined', `${change}: kept models`);
        view.modelCards.unpin(winner);
        if (change === 'Features')
          view.featuresInput.value = columnsOf(iris, MEASUREMENTS);
      }
    } finally {
      await closeTrainView(view, [iris]);
    }
  }), {timeout: TIMEOUT * 4});

  test('A Leaderboard hover shows only its model\'s curve; a hover over the chart fades the other curves and moves ' +
    'the Leaderboard; leaving restores them; Compared models are not linked to the chart', async () => {
    const table = grok.shell.addTable(twoClassTable(600));
    const view = await openTrainView(table);
    const host = DG.View.create();
    try {
      await findBest(view, FOUND_METHODS);
      const runs = foundSearchOf(view).models.map((m) => m.run);
      const panel = ui.div([view.panes.render()], 'grok-prop-panel');
      panel.style.width = '450px';
      host.append(panel);
      grok.shell.addView(host);
      await waitUntil(() => view.panes.searchResults?.chart instanceof DG.ScatterPlotViewer,
        'No ROC curves in Best model search', WAIT_MS);
      const results = view.panes.searchResults;
      const chart = results?.chart;
      if (results === null || results === undefined || !(chart instanceof DG.ScatterPlotViewer))
        throw new Error('No ROC curves in Best model search');
      expect(SearchResults.chartTooltipOf(foundSearchOf(view)), 'How well each found model separates the two classes ' +
        'on the validation rows. Higher and further left is better; the dashed diagonal is a random guess.');
      const leaderboardPane = view.panes.leaderboardPane;
      if (leaderboardPane === null)
        throw new Error('No Leaderboard pane');
      expect(`${leaderboardPane.expanded} ${results.leaderboard.root.isConnected}`, 'false false', 'Leaderboard open');
      const model = chart.dataFrame.getCol('Model');
      const alphas = () => {
        const colors: unknown = JSON.parse(model.getTag(DG.TAGS.COLOR_CODING_CATEGORICAL) ?? '{}');
        return colors !== null && typeof colors === 'object' ?
          Object.values(colors).map((c) => typeof c === 'number' ? c >>> 24 : -1) : [];
      };
      const curve = chart.dataFrame;
      const rowsOf = (run: SessionRun) => Array.from({length: curve.rowCount}, (_, i) => i)
        .filter((i) => `${model.get(i)}`.startsWith(`${run.engine.name} (AUC `));
      /** The chart frame's filter shows exactly [run]'s rows, or every row without one. */
      const showsOnly = (run: SessionRun | undefined) => {
        const shown = run === undefined ? curve.rowCount : rowsOf(run).length;
        return curve.filter.trueCount === shown && (run === undefined || rowsOf(run).every((i) => curve.filter.get(i)));
      };
      const axes = () => [chart.viewport.x, chart.viewport.y, chart.viewport.width, chart.viewport.height]
        .map((v) => v.toFixed(6)).join(' ');
      const unfiltered = axes();
      expect(['xMin', 'xMax', 'yMin', 'yMax', 'markerType', 'linesWidth'].map((p) => chart.props.get(p) ?? '')
        .join(' '), `    ${DG.MARKER_TYPE.DOT} 3`, 'the ROC look, or a custom axis range (range sliders shown)');
      const layout = () => legendLayout(chart, 300);
      await waitUntil(() => layout() === 'true true', () => `plot 300, legend at the bottom: ${layout()}`, WAIT_MS);
      const height = chart.root.offsetHeight;
      expect(await unsteadySizes([chart.root, view.modelCards.grid.root]), '', 'the chart or Compared models tremble');
      const board = results.leaderboard.dataFrame;
      const compared = view.modelCards.grid.dataFrame;
      const comparedRow = view.modelCards.rows.findIndex((r) => r.run === runs[1]);
      compared.mouseOverRowIdx = comparedRow;
      board.mouseOverRowIdx = 0;
      await waitUntil(() => showsOnly(runs[0]),
        () => `a Leaderboard hover: ${curve.filter.trueCount} rows shown`, WAIT_MS);
      expect(alphas().every((a) => a === 255), true, 'a grid hover faded the curves');
      expect(`${axes()} ${chart.root.offsetHeight}`, `${unfiltered} ${height}`, 'a hover moved the axes or the height');
      board.mouseOverRowIdx = -1;
      await waitUntil(() => showsOnly(undefined),
        () => `the hover stays: ${curve.filter.trueCount} rows shown`, WAIT_MS);
      expect(`${compared.mouseOverRowIdx} ${board.mouseOverRowIdx} ${alphas().every((a) => a === 255)}`,
        `${comparedRow} -1 true`, 'Compared models and the chart are linked');
      compared.mouseOverRowIdx = -1;

      curve.mouseOverRowIdx = rowsOf(runs[1])[0];
      await waitUntil(() => board.mouseOverRowIdx === 1, 'a chart hover did not reach the Leaderboard', WAIT_MS);
      expect(alphas().filter((a) => a < 255).length, runs.length - 1, 'a chart hover did not fade the other curves');
      expect(`${showsOnly(undefined)} ${compared.mouseOverRowIdx}`, 'true -1',
        'a chart hover filtered the chart or reached Compared models');
      curve.mouseOverRowIdx = -1;
      await waitUntil(() => board.mouseOverRowIdx === -1 && alphas().every((a) => a === 255) &&
        showsOnly(undefined), () => `the chart hover stays: alphas ${alphas().join(', ')}`, WAIT_MS);
      panel.style.width = '220px';
      await waitUntil(() => layout() === 'true true' && chart.root.offsetHeight > height,
        () => `a narrow pane's legend rows: ${layout()}, ${chart.root.offsetHeight} px`, WAIT_MS);
      panel.style.width = '450px';

      leaderboardPane.expanded = true;
      await waitUntil(() => results.leaderboard.root.getBoundingClientRect().width > 0, 'The Leaderboard does not open',
        WAIT_MS);
      const chartWidth = chart.root.getBoundingClientRect().width;
      expect(chartWidth > 300 && Math.abs(chartWidth - results.leaderboard.root.getBoundingClientRect().width) < 3,
        true, `the chart is ${chartWidth} px, the Leaderboard ${results.leaderboard.root.offsetWidth} px`);
      board.mouseOverRowIdx = 1;
      await waitUntil(() => showsOnly(runs[1]), 'an open Leaderboard\'s hover did not reach the chart', WAIT_MS);
      board.mouseOverRowIdx = -1;
      view.panes.refresh();
      expect(view.panes.leaderboardPane?.expanded, true, 'a refill folded the Leaderboard');
      view.panes.render();
      expect(`${results.isAttached} ${view.panes.searchResults === results}`, 'false false', 'the old results live on');
    } finally {
      host.close();
      await closeTrainView(view, [table]);
      grok.shell.closeTable(table);
    }
  }, {timeout: TIMEOUT * 3});

  test('REC curves: the Y axis runs 0-100 with every curve and during a grid hover, by hidden anchor rows; the ' +
    'legend lists only the models', async () => {
    const rows = 300;
    const a = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'a', valuesOf(rows, (i) => (i % 17) / 4));
    const b = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'b', valuesOf(rows, (i) => (i % 5) / 2));
    const y = DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'y', valuesOf(rows, (i) => 3 * (i % 17) / 4 + (i % 13) / 3));
    const table = DG.DataFrame.fromColumns([a, b, y]);
    table.name = `forge-test-rec-${Date.now()}`;
    grok.shell.addTable(table);
    const view = await openTrainView(table);
    const host = DG.View.create();
    try {
      view.targetInput.value = y;
      await chooseAuto(view);
      await view.startSearch('best', {metric: 'mae', strategy: 'equal', maxTrials: 2,
        methods: ['Linear Regression', 'XGBoost']});
      await waitUntil(() => isSettled(view), () => `The results stay busy: ${trainState(view)}`, TIMEOUT);
      const runs = foundSearchOf(view).models.map((m) => m.run);
      const panel = ui.div([view.panes.render()], 'grok-prop-panel');
      panel.style.width = '450px';
      host.append(panel);
      grok.shell.addView(host);
      await waitUntil(() => view.panes.searchResults?.chart instanceof DG.ScatterPlotViewer,
        'No REC curves in Best model search', WAIT_MS);
      const results = view.panes.searchResults;
      const chart = results?.chart;
      if (results === null || results === undefined || !(chart instanceof DG.ScatterPlotViewer))
        throw new Error('No Best model search');
      expect(results.chartTitle, 'REC curves');
      expect(`${SearchResults.chartTooltipOf(foundSearchOf(view)).startsWith('The share of the validation rows')} ` +
        `${SearchResults.leaderboardTooltipOf('mae').includes(' by MAE plus its standard error')}`, 'true true');
      const frame = chart.dataFrame;
      const within = frame.getCol('Rows within, %');
      const yRange = () => {
        const {y: top, height} = chart.viewport;
        return `${Math.min(top, top + height) <= 0} ${Math.max(top, top + height) >= 100}`;
      };
      expect(`${within.min} ${within.max}`, '0 100', 'the anchors do not span 0-100');
      expect(frame.filter.trueCount, frame.rowCount - 2, 'the anchor rows are not filtered out');
      expect(yRange(), 'true true', 'the REC Y axis is not 0-100');
      const viewport = `${chart.viewport.y} ${chart.viewport.height}`;
      const labels = runs.map((run) => frame.getCol('Model').categories.find((c) =>
        c.startsWith(`${run.engine.name} (MAE `)) ?? `${run.engine.name}: no label`);
      expectArray([...frame.getCol('Model').categories].sort(), [...labels].sort());
      await waitUntil(() => chart.root.querySelectorAll('.d4-legend-value').length > 0, 'No legend', WAIT_MS);
      const legend = Array.from(chart.root.querySelectorAll('.d4-legend-value'), (e) => e.textContent ?? '');
      expect(legend.every((text) => labels.includes(text) || text === 'Mean model'), true, legend.join(' | '));

      results.leaderboard.dataFrame.mouseOverRowIdx = 0;
      await waitUntil(() => frame.filter.trueCount > 0 && frame.filter.trueCount < frame.rowCount - 2,
        'a Leaderboard hover did not filter the REC curves', WAIT_MS);
      expect(frame.filter.get(frame.rowCount - 1) || frame.filter.get(frame.rowCount - 2), false,
        'a hover shows the anchor rows');
      expect(`${chart.viewport.y} ${chart.viewport.height}`, viewport, 'a hover moved the REC Y axis');
      results.leaderboard.dataFrame.mouseOverRowIdx = -1;
      await waitUntil(() => frame.filter.trueCount === frame.rowCount - 2, 'the hover filter stays', WAIT_MS);
    } finally {
      host.close();
      await closeTrainView(view, [table]);
      grok.shell.closeTable(table);
    }
  }, {timeout: TIMEOUT * 3});

  test('A cancel of Find in the search or while the found models train shows only Search cancelled.; nothing is ' +
    'recorded and the results stay', async () => {
    for (const phase of ['search', 'found models']) {
      const iris = await openIris();
      const gate = new EngineGate();
      // The search's fits, or the found models' once the view is in that phase.
      const armed = {isOn: false, phase: (): string | undefined => undefined};
      const view = await openTrainView(iris, withEngine(gatedFits(edaEngine('LDA'), gate,
        () => armed.isOn && (phase === 'search' || armed.phase() === 'finalists'))));
      armed.phase = () => view.findPhase;
      try {
        await chooseAuto(view);
        const before = view.runs.length;
        const rowsBefore = comparedRows(view);
        // The task bar entry and the balloon of the phase before are gone, so neither is taken for this one's.
        for (let b = balloonWith('Search cancelled.'); b !== null; b = balloonWith('Search cancelled.'))
          b.remove();
        await waitUntil(() => taskBarEntry('Finding best model') === undefined, 'An earlier Find stays in the task bar',
          WAIT_MS);
        armed.isOn = true;
        await cancelAtGate(gate, searchBest(view, FOUND_METHODS),
          () => cancelOnceShown('Finding best model', WAIT_MS));
        await waitUntil(() => balloonWith('Search cancelled.') !== null, `${phase}: no Search cancelled.`, WAIT_MS);
        expect(balloonWith('the best so far') === null, true, `${phase}: the best so far is trained`);
        expect(view.runs.length, before, `${phase}: a run was recorded`);
        expect(view.foundSearch === undefined && view.lastTraining === undefined, true, `${phase}: a model is shown`);
        expectArray(comparedRows(view), rowsBefore);
      } finally {
        gate.open();
        await closeTrainView(view, [iris]);
      }
    }
  }, {timeout: TIMEOUT * 3});

  test('A Find of one method adds a row to Compared models, no Best model search; a Find whose found models all fail ' +
    'keeps the last search\'s rows and shows the error; a Table change clears them', async () => {
    const iris = await openIris();
    const error = 'forge-test: the found model fails';
    const failing = {isOn: false};
    const view = await openTrainView(iris, withEngine(failingFits(edaEngine('LDA'), error,
      () => failing.isOn && view.findPhase === 'finalists')));
    const other = grok.shell.addTable(twoClassTable(200));
    try {
      await findBest(view, ['LDA']);
      expectArray(comparedRows(view), ['LDA (found)']);
      view.panes.render();
      expect(view.panes.hasSearchPane, false, 'one found model shows Best model search');
      await findBest(view, FOUND_METHODS);
      const found = foundSearchOf(view);
      const rows = comparedRows(view);
      expect(found.models.length, 2);
      failing.isOn = true;
      await searchBest(view, ['LDA']);
      await waitUntil(() => balloonWith(error) !== null, 'The failure is not shown', WAIT_MS);
      expect(`${view.foundSearch === found} ${comparedRows(view).join()}`, `true ${rows.join()}`,
        'a Find without a found model changed Compared models');
      const features = view.featuresInput;
      view.tableInput.value = other;
      await waitUntil(() => view.featuresInput !== features, 'The form was not rebuilt', WAIT_MS);
      expect(`${view.foundSearch === undefined} ${view.modelCards.rows.length} ${isShown(view.modelCards.group.root)}`,
        'true 0 false', 'a Table change keeps the search\'s rows');
    } finally {
      await closeTrainView(view, [iris, other]);
      grok.shell.closeTable(other);
    }
  }, {timeout: TIMEOUT * 3});
});
