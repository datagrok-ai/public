import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import * as rxjs from 'rxjs';
import {ModelInfo} from '../catalog/model-edit';
import {applicableEngines, ApplicableEngines, EngineFailure} from '../engines/applicable-engines';
import {CHECK_TIMEOUT_MS, NoAnswerError} from '../engines/engine-calls';
import {defaultHyperparameters, enabledRules, EnabledRules, Engine, featureSemTypes, givesProbabilities,
  handlesMissingValues, Hyperparameters, isEnabled, isServerEngine, visibleHyperparametersOf, withProbabilityInput}
  from '../engines/engine';
import {errorMessage, ForgeError} from '../forge-error';
import {ModelTask, TrainingRunStatus} from '../generated/db';
import {BestThresholdMetric, METRIC_LABELS} from '../metrics/metrics';
import {QUALITY_LABELS} from '../metrics/quality';
import {_package} from '../package';
import {missingColumnsOf, MissingValuesSettings} from '../preparation/missing-values';
import {PreparationSteps, PreparedFeatures} from '../preparation/pipeline';
import {predictsProbability} from '../preparation/preparation-options';
import {DatasetFingerprint, datasetFingerprint, featuresHadGaps} from '../storage/dataset-fingerprint';
import {datasetRefOf} from '../storage/dataset-ref';
import {StorageChoice, TrainingRunRecord, trainingRunOf} from '../storage/model-fields';
import {saveTrainedModel} from '../storage/model-store';
import {recordTrainingRun} from '../storage/training-run-store';
import {browserSearch} from '../training/browser-search';
import {defaultFeatures} from '../training/default-features';
import {FindProgress} from '../training/find-progress';
import {Finalist, Finalists, trainFinalists} from '../training/finalists';
import {isMemoryError, keptLimits, KeptModels, requestColumns, trainingBytes} from '../training/kept-models';
import {KeptValidation, keptValidationOf} from '../training/kept-validation';
import {bestCandidates, bestSearchPlan, canContinue, failedSearchMessage, holdOutSplit, leaderEngine,
  requestFingerprint, runPlanned, SearchChoice, SearchMode, searchableEngines, searchedRequest, SearchRecord,
  SearchResult, SearchState, searchTitle, tuneSearchPlan} from '../training/search';
import {runQualityOf} from '../training/stored-quality';
import {classesOfTask, distinctValues, MAX_LIVE_CLASSES} from '../training/target-task';
import {bestThresholdOf, checkSelection, failedCheck, hasDataProblems, MetricsRecord, prepareTraining,
  problemMessages, recutResult, retrainsLive, selectedMissingValues, selectedTask, SelectionCheck, semTypeProblem,
  trainingEngines, TrainingRequest, TrainingResult, TrainingSelection, trainModel, trainPredictionOf, trainsOnChange,
  withLateEngines} from '../training/train-model';
import {TrainingQueue} from '../training/training-queue';
import {openApplyDialog} from './apply-model-dialog';
import {ButtonGate} from './button-gate';
import {CollapsibleGroup} from './collapsible-group';
import {ComparisonPane} from './comparison-pane';
import {FindSettings} from './find-settings';
import {ForgeApp} from './forge-app';
import {MissingValuesInputs} from './missing-values-inputs';
import {ModelCards} from './model-cards';
import {OutputInputs} from './output-inputs';
import {PreparationInputs} from './preparation-inputs';
import {reportError} from './report-error';
import {ResultsPane} from './results-pane';
import {RunInfo} from './run-info';
import {isSameInputs, isSameModel, RunInputs, RunsPanel, SessionRun} from './runs-panel';
import {FoundModel, FoundSearch, SearchResults} from './search-results';
import {saveModelDialog} from './save-model-dialog';
import {describeSetting, INPUT_TEXTS, inputHtml, termHtml} from './term-tooltip';
import {TrainPanes} from './train-panes';
import {TaskInput} from './task-input';
import {SearchStore, TuneContext, TuneSettings, TuneStatus} from './tune-settings';
import {ValidationInputs} from './validation-inputs';

/** The built-in tool's delay after the last change before the preview is trained again. */
export const CHECK_DELAY_MS = 200;
const NAME_FEATURES_LENGTH = 30;
const RESULTS_HINT = 'Choose the target and the features; the model trains as you change them.';
const FIX_SETTINGS = 'Fix the settings.';
const FORM_WIDTH = 400;
const TRAIN_TOOLTIP = 'Train the model on the current selection.';
const TUNE_TOOLTIP = 'Find the best settings';
const FIND_TOOLTIP = 'Find the best model';
/** The first **Method** item: Find best model. A UI caption only: the API's method is `auto`. */
export const AUTO = 'Auto (find best)';
/** The heading under {@link AUTO} before the search: `Best method`, not searched yet or already searched on data whose
 * Find results are kept. */
const BEST_METHOD = 'Best method';
const NOT_SEARCHED = 'Not searched yet';
const SEARCHED = 'Already searched';
const NOT_TUNED = 'Not tuned yet';
const AUTO_HINT = 'Click Find to get the best model.';
const SEARCHED_FOUND = 'The best model is in the Compared models list.';
const SEARCH_AGAIN = 'Click Find to run the search again.';
const tuneHint = (name: string) => `Click Tune to search the settings of ${name} on this data and train the best.`;
const CONTINUE_TOOLTIP = 'Continue the search';
const CHECKING = 'Checking the selection...';
const waitingText = (name: string) => `Waiting for ${name} to check the data...`;
const TRAINING = 'Training is in progress.';
const TRAINED = 'The model is trained on this selection. Change an input to train again.';
const CANCELLED = 'Training was cancelled.';
const SEARCH_CANCELLED = 'Search cancelled.';
const NO_TARGET = 'Choose a target.';
const STALE = 'Retraining: the table changed since this model was trained.';
const MEMORY_RELEASED = 'The browser ran low on memory: the kept models were released. A model trains again when ' +
  'its row is clicked.';
/** The id of the `training_run` row whose result the results show; absent while they show a hint. */
export const SHOWN_RUN = 'data-forge-run-id';
/** The number of models the results compare; absent while they show one model or a hint. */
export const COMPARING = 'data-forge-comparing';

interface TrainForm {
  table: DG.DataFrame;
  tableInput: DG.InputBase<DG.DataFrame | null>;
  target: DG.InputBase<DG.Column | null>;
  /** Classification or Regression of an integer target with few values; hidden for any other target. */
  task: TaskInput;
  features: DG.InputBase<DG.Column[]>;
  preparation: PreparationInputs;
  output: OutputInputs;
  validation: ValidationInputs;
  method: DG.ChoiceInput<string | null>;
  hyperparameters: Map<string, DG.InputBase>;
  /** Settings (Manual / Auto-tune) and Search options of the method: rebuilt with the method. */
  tune: TuneSettings;
  /** The Find best model block: shown while Method is Auto. */
  find: FindSettings;
  /** The Model group's content: rebuilt with the method. */
  methodBody: HTMLDivElement;
  groups: CollapsibleGroup[];
}

export interface Training {
  result: TrainingResult;
  /** What the method got: the prepared columns, the selection's target and the rows kept. */
  request: TrainingRequest;
  runId: string;
  engine: Engine;
  table: DG.DataFrame;
  /** The user's feature and target columns the model was trained on: what a copy uploads. */
  columns: DG.Column[];
  datasetName: string;
  fingerprint: DatasetFingerprint;
  isSaved: boolean;
  /** The run the training was recorded as in **Training runs**. */
  run?: SessionRun;
  /** The `Column.version` of each of [columns] when the data was prepared: a restore of edited data trains again. */
  sourceVersions: number[];
}

/** A training a search chose: its selection, and its request with the fingerprint of all the selection's rows,
 * prepared when the training starts. */
interface TrainingOverride {
  selection: TrainingSelection;
  prepare: () => Promise<{request: TrainingRequest; fingerprint: DatasetFingerprint}>;
}

export class TrainView extends DG.ViewBase {
  /** The trained models the cards of every Train view of the browser tab keep; tests replace it. */
  static keptModels = new KeptModels<SessionRun, Training>(keptLimits(TrainView.deviceMemory()));
  /** **Train** in the action row: shown in Manual for a method that does not retrain live. */
  readonly trainButton: HTMLButtonElement;
  readonly saveButton: HTMLButtonElement;
  /** **Tune** in the action row while Settings is Auto-tune: searches the method's settings as they ask. */
  readonly tuneButton: HTMLButtonElement;
  /** **Find** in the action row while Method is Auto: searches the checked methods. */
  readonly findButton: HTMLButtonElement;
  /** The one action under the inputs, kept in view while the form scrolls: Train, Tune or Find, or none. */
  readonly actionRow: HTMLDivElement;
  private readonly resultsStatus = ui.div([], 'forge-results-status');
  /** The recorded trainings of this table in this view, for the **Training runs** pane. */
  readonly runsPanel = new RunsPanel((run) => this.restoreRun(run));
  /** The results: the **Performance** panel with the training loader in its header, the insights and the viewers, in
   * one vertical splitter. Wrong predictions are the **Wrong predictions** pane's. */
  readonly resultsPane = new ResultsPane(this.resultsStatus, {wrongPredictionsAside: true});
  /** The view's context panel: **Method settings**, **Wrong predictions**, **Best model search** and **Training
   * runs**. */
  readonly panes = new TrainPanes({
    title: () => this.shownModel === undefined ? this.form.table.name :
      `${this.shownModel.method}: ${this.form.table.name}`,
    runsPanel: this.runsPanel, wrongPredictions: () => this.resultsPane.wrongPredictions,
    shownRun: () => this.shownModel?.run, quality: (run) => this.modelCards.qualityOf(run),
    found: () => (this.foundSearch?.models.length ?? 0) > 1 ? this.foundSearch : undefined,
    foundCurrent: () => this.foundShown, restore: (run) => this.restoreRun(run)});
  /** The method and the **Training runs** row of the model whose result is shown, for the panes: set once its show
   * mounted (not outdated, not failed), so a failed show keeps the model before. */
  private shownModel: {method: string; run: SessionRun | undefined} | undefined;
  /** The **Compared models** group under the form, the grid of the models added to the comparison and of the found
   * models of the Find best model of the form's data, the ribbon's "+" and the current model's heading above the
   * results. */
  readonly modelCards = new ModelCards((run) => this.restoreRun(run),
    (...runs) => {
      TrainView.keptModels.release(...runs);
      for (const run of runs)
        this.validations.delete(run);
    },
    () => TrainView.keptModels.refit(),
    () => {
      this.refreshIdleHint();
      this.syncComparison();
    },
    {checksChanged: (isCheck) => this.syncComparison(isCheck), compare: () => this.showComparison(),
      rankChanged: () => this.refreshComparison(), namesChanged: () => this.refreshComparison()});
  /** The comparison the results show in place of the current model; undefined while they show it. */
  private comparing: ComparisonPane | undefined;
  /** The validation of the current model and of each **Compared models** row, kept apart from the kept models (which
   * the budget evicts): a comparison never trains. */
  private readonly validations = new Map<SessionRun, KeptValidation>();
  /** Each completed Find of this form by the data it searched ({@link searchDataKey}); its found rows show in Compared
   * models and its results in Best model search while the form is on that data. */
  private readonly foundSearches = new Map<string, FoundSearch>();
  /** The {@link searchDataKey} of the form's selection at the last {@link requestCheck}; tracked while a search is
   * kept. */
  private dataKey: string | undefined;
  /** The found model the results show at its recorded cut; undefined when they show none. */
  foundShown: SessionRun | undefined;
  lastTraining: Training | undefined;
  /** The recorded trainings of the current table, newest first; a Table change starts a new list. */
  runs: SessionRun[] = [];
  private readonly results: HTMLDivElement;
  private readonly trainGate: ButtonGate;
  private readonly tuneGate: ButtonGate;
  private readonly findGate: ButtonGate;
  /** The complete methods discovered when the view opened, in discovery order. */
  private readonly engines: Engine[];
  /** The semantic types [engines] take as they are: Preparation and the check both pass such features on. */
  private readonly semTypes: string[];
  private readonly formPane: HTMLDivElement;
  private readonly changes = new rxjs.Subject<void>();
  private readonly queue = new TrainingQueue();
  /** Hyperparameter values per method name, kept for the session of the view (a Table change keeps them). */
  private readonly hyperparameterValues = new Map<string, Hyperparameters>();
  /** The values the last tune of each method set, the data it ran on and whether Find best model set them, kept as
   * {@link hyperparameterValues}: they read Auto-tuned on that data. */
  private readonly lastTuned = new Map<string, {values: Hyperparameters; context: TuneContext; isFound: boolean}>();
  /** The last search of each mode on this table (Tune's per method, {@link searchKey}) with the inputs it ran on
   * ({@link searchInputs}): **Tune** or **Find** continues it while they stay. In memory only: its plan holds the
   * columns. */
  private readonly searches = new Map<string, {state: SearchState; inputs: string}>();
  /** The search options of Tune (per method, with the mode) and Find best model, kept while the view is open. */
  private readonly searchStore: SearchStore = new Map();
  /** The text of the shown hint when {@link idleHint} showed it; null for another hint or a result. */
  private idleHintText: string | null = null;
  /** The {@link formKey} of the shown results; undefined while a hint is shown. */
  private shownKey: string | undefined;
  /** The mode of the search running with its winner's training: the heading keeps its `Not searched yet` (or
   * `Already searched`) or `Not tuned yet` until the verdict. */
  private searchMode: SearchMode | null = null;
  /** The progress of the Find best model running; undefined otherwise. */
  private findProgress: FindProgress | undefined;
  /** Methods whose check failed, logged once per view. */
  private readonly loggedFailures = new Set<string>();
  /** Whether each method retrains on every change, as the last check of this table that could ask said. */
  private readonly interactivity = new Map<string, boolean>();
  /** Methods whose check did not answer in time: not asked again in this view. */
  readonly silentMethods = new Set<string>();
  /** The time a method's check may take; tests shorten it. */
  checkTimeoutMs = CHECK_TIMEOUT_MS;
  private engine: Engine;
  /** The method the user picked, or {@link AUTO}; null while the suggested one applies. */
  private userChoice: string | null = null;
  private form: TrainForm;
  // The current form's subscriptions: a Table change rebuilds the form and drops the old ones.
  private formSubs: rxjs.Subscription[] = [];
  // The hyperparameter inputs' subscriptions: a Method change rebuilds them.
  private methodSubs: rxjs.Subscription[] = [];
  /** The latest check's result; undefined while it is pending. */
  private check: SelectionCheck | undefined;
  private checkNumber = 0;
  /** An input other than the threshold changed since the timer last fired: the timer checks instead of re-cutting (as
   * it does when there is no result to re-cut and nothing trains). */
  private isCheckRequested = false;
  private activeTrainings = 0;
  /** A training of the current selection completed or failed; any change clears it. */
  private isTrained = false;
  private isFailed = false;
  /** Results being shown: `ResultsPane.show` calls not settled yet. */
  private showing = 0;
  private isSettingMethod = false;
  /** The current method's `meta.mlenabled` rules, read with the method. */
  private rules: EnabledRules = {};
  /** While a **Train** training or a search and its winner's training run: each form input's own enabled state, given
   * back at the end. */
  private locked: Map<DG.InputBase, boolean> | null = null;
  /** A restore is setting the form: its inputs request no check. */
  private isRestoring = false;
  /** The run a restore trains again once the check finds no problem; any change drops it. */
  private pendingRestore: SessionRun | undefined;

  private constructor(table: DG.DataFrame, engines: Engine[], engine: Engine, method: string | null) {
    super();
    this.name = 'Predictive model';
    this.box = true;
    this.engines = engines;
    this.semTypes = featureSemTypes(engines);
    this.engine = engine;
    this.userChoice = method;
    this.trainButton = ui.bigButton('Train', () => void this.train());
    this.trainGate = new ButtonGate(this.trainButton, () => this.blocker(), TRAIN_TOOLTIP);
    this.tuneButton = ui.bigButton('Tune', () => void this.startSearch('tune', this.form.tune.choice()));
    this.tuneGate = new ButtonGate(this.tuneButton, () => this.tuneBlocker(), () => this.searchTooltip('tune'));
    this.findButton = ui.bigButton('Find', () => void this.startSearch('best', this.form.find.choice()));
    this.actionRow = ui.buttonsInput([this.trainButton, this.tuneButton, this.findButton]);
    this.actionRow.classList.add('forge-train-row');
    this.findGate = new ButtonGate(this.findButton, () => this.findBlocker(), () => this.searchTooltip('best'));
    this.saveButton = ui.bigButton('Save', () => this.save());
    this.setRibbonPanels([[this.saveButton, this.modelCards.addButton]]);
    this.formPane = ui.panel([], 'forge-train-form');
    // The heading outside the results' splitter: its rows keep their heights.
    this.results = ui.panel([this.modelCards.heading, this.resultsPane.root], 'forge-train-results');
    this.subs.push(DG.debounce(this.changes, CHECK_DELAY_MS).subscribe(() => {
      if (this.isCheckRequested || (this.lastTraining === undefined && !this.isTraining && !this.isTrained)) {
        this.isCheckRequested = false;
        void this.revalidate();
      } else
        this.recut();
    }));
    this.subs.push(this.resultsPane.wrongChanged.subscribe(() => this.panes.refresh()),
      grok.events.onCurrentViewChanged.subscribe(() => {
        if (grok.shell.v?.dart === this.dart)
          this.showPanes();
      }));
    this.root.addEventListener('mousedown', () => this.showPanes());
    this.form = this.createForm(table);
    // ui.splitH sets flex-grow inline at the first layout and on a drag; forge.css keeps the form's width fixed.
    const left = ui.box(this.formPane, 'forge-train-form-box');
    left.style.width = `${FORM_WIDTH}px`;
    this.root.appendChild(ui.splitH([left, ui.box(this.results, 'forge-train-results-box')], {}, true));
  }

  getIcon(): HTMLElement {
    return ui.iconSvg('model');
  }

  /** Makes {@link panes} the current object, forced: a pane expanded within 2 s would drop a plain set. */
  showPanes(): void {
    if (grok.shell.o !== this.panes)
      grok.shell.setCurrentObject(this.panes, false, true);
  }

  detach(): void {
    this.panes.close();
    if (grok.shell.o === this.panes)
      grok.shell.setCurrentObject(null, false, true);
    // A late check answer must not train in a closed view.
    this.checkNumber++;
    this.queue.supersede();
    this.leaveComparison();
    this.unsubscribeForm();
    this.unsubscribeMethod();
    this.resultsPane.clear();
    this.runsPanel.update([]);
    this.modelCards.clear();
    this.forgetFound();
    TrainView.keptModels.releaseOwner(this.modelCards);
    this.validations.clear();
    super.detach();
  }

  /** The completed Find best model of the form's data; its found models are rows of **Compared models**. */
  get foundSearch(): FoundSearch | undefined {
    return this.dataKey === undefined ? undefined : this.foundSearches.get(this.dataKey);
  }

  get tableInput(): DG.InputBase<DG.DataFrame | null> {
    return this.form.tableInput;
  }

  get targetInput(): DG.InputBase<DG.Column | null> {
    return this.form.target;
  }

  get taskInput(): TaskInput {
    return this.form.task;
  }

  get featuresInput(): DG.InputBase<DG.Column[]> {
    return this.form.features;
  }

  get methodInput(): DG.ChoiceInput<string | null> {
    return this.form.method;
  }

  get hyperparameterInputs(): ReadonlyMap<string, DG.InputBase> {
    return this.form.hyperparameters;
  }

  get tuneSettings(): TuneSettings {
    return this.form.tune;
  }

  /** The Find best model block of the form. */
  get findSettings(): FindSettings {
    return this.form.find;
  }

  /** **Method** is Auto: the Find best model block replaces the method's settings, and Find is the action. */
  get isAutoMethod(): boolean {
    return this.userChoice === AUTO;
  }

  get missingValuesInputs(): MissingValuesInputs {
    return this.form.preparation.missingValues;
  }

  get preparationInputs(): PreparationInputs {
    return this.form.preparation;
  }

  get outputInputs(): OutputInputs {
    return this.form.output;
  }

  get validationInputs(): ValidationInputs {
    return this.form.validation;
  }

  /** **Data**, **Preparation**, **Model**, **Output** and **Validation**. */
  get groups(): readonly CollapsibleGroup[] {
    return this.form.groups;
  }

  /** A training is queued, running or being recorded. */
  get isTraining(): boolean {
    return this.activeTrainings > 0;
  }

  /** The view on [table] with [method] chosen, or the suggested method for null; [discovered] replaces the installed
   * methods: tests. */
  static async create(table: DG.DataFrame, method: string | null = null, discovered?: Engine[]): Promise<TrainView> {
    const {engines, engine} = trainingEngines(discovered);
    const chosen = method === null ? engine : engines.find((e) => e.name === method);
    if (chosen === undefined)
      throw new ForgeError(`The method ${method} is not available.`);
    return new TrainView(table, engines, chosen, method);
  }

  /** Opens the view on the current table, or "Open a table first." without one: the menu's boundary. */
  static async open(): Promise<void> {
    const table = grok.shell.currentTable;
    if (table === null)
      grok.shell.warning('Open a table first.');
    else
      await TrainView.openFor(table);
  }

  /** Opens the view on [table] with [method] chosen and returns it (undefined on a failure, reported): the boundary of
   * the menu, the table pane's **Train** and the empty catalog's **Train a model...**; [discovered] as in
   * {@link create}. */
  static async openFor(table: DG.DataFrame, method: string | null = null, discovered?: Engine[]):
    Promise<TrainView | undefined> {
    try {
      const view = await TrainView.create(table, method, discovered);
      // Adding makes the view current, which shows its panes (onCurrentViewChanged fires during addView).
      grok.shell.addView(view);
      return view;
    } catch (e) {
      reportError(e);
      return undefined;
    }
  }

  /** **Train**: trains the current selection, whether the method retrains live or not; the form is locked meanwhile. */
  async train(): Promise<void> {
    if (this.problem() !== null || this.isTraining)
      return;
    this.lockForm();
    try {
      await this.startTraining(false);
    } finally {
      this.unlockForm();
    }
  }

  save(): void {
    const training = this.lastTraining;
    if (training === undefined || training.isSaved || this.form.output.thresholdProblem !== null)
      return;
    saveModelDialog(this.saveName(), (info, choice) => this.saveModelAs(info, choice),
      {ref: datasetRefOf(training.table), rowCount: training.table.rowCount}).show();
  }

  /** The Save dialog's Name: the name the user gave the last training's row in **Compared models**, else
   * `Predict <target> by <features>`; '' without a training. */
  saveName(): string {
    const training = this.lastTraining;
    if (training === undefined)
      return '';
    const renamed = training.run === undefined ? undefined : this.modelCards.renamedNameOf(training.run);
    return renamed ?? TrainView.defaultModelName(training.result);
  }

  /** Saves the last training once; `copy` uploads the training columns first, `reference` links the table's origin. */
  async saveModelAs({name, description, tags}: ModelInfo, choice: StorageChoice = {mode: 'none'}): Promise<void> {
    const training = this.lastTraining;
    if (training === undefined || training.isSaved)
      return;
    training.isSaved = true;
    this.updateControls();
    const {result, runId, datasetName, fingerprint, engine, table, columns} = training;
    let id: string;
    try {
      id = await saveTrainedModel({name, description, tags, engine, datasetName, result, fingerprint, columns, runId,
        storage: choice});
    } catch (e) {
      training.isSaved = false;
      this.updateControls();
      throw e;
    }
    grok.shell.info(ui.divV([ui.divText(`Model "${name}" saved.`), ui.divH([
      ui.link('Apply...', () => void openApplyDialog(table, {modelId: id, preferredTable: table})),
      ui.link('Show in the catalog', () => void ForgeApp.open()),
    ], 'forge-links')]));
  }

  /** The form for [table]; the Validation inputs keep the values of [previous] (the form of the table before). */
  private createForm(table: DG.DataFrame, previous?: ValidationInputs): TrainForm {
    const target = table.columns.byIndex(table.columns.length - 1);
    const onChanged = () => this.requestCheck();
    const preparation = new PreparationInputs(onChanged, () => TrainView.messageOf(this.check?.problems.missingValues),
      this.semTypes);
    const output = new OutputInputs(() => this.onProbabilityToggled(), () => this.requestRecut(),
      (metric) => this.bestThreshold(metric));
    const validation = new ValidationInputs(onChanged);
    if (previous !== undefined)
      validation.restore(previous.settings(), previous.seedValue);
    const task = new TaskInput(() => {
      this.applyTask();
      onChanged();
    });
    task.update(target);
    const targetInput = ui.input.column('Target', {table, value: target, nullable: false,
      tooltipText: termHtml('target'), onValueChanged: (t) => {
        preparation.update(featuresInput.value);
        task.update(t);
        this.applyTask();
        onChanged();
      }});
    const checked = defaultFeatures(table, target).map((c) => c.name);
    const featuresInput = ui.input.columns('Features', {table, checked, nullable: false,
      tooltipText: termHtml('features'), onValueChanged: (columns) => {
        preparation.update(columns);
        onChanged();
      }});
    preparation.update(featuresInput.value);
    TrainView.updateTask(output, validation, target, task.task);
    targetInput.addValidator(() => TrainView.messageOf(this.check?.problems.target));
    featuresInput.addValidator(() => TrainView.messageOf(this.check?.problems.features));
    const tableInput = ui.input.table('Table', {items: grok.shell.tables, value: table,
      tooltipText: inputHtml(INPUT_TEXTS.trainTable), onValueChanged: (t) => {
        if (t !== null) {
          this.form = this.createForm(t, this.form.validation);
          // After the assignment: the panes' title reads the form's table.
          this.panes.refresh();
        }
      }});
    const methodInput = ui.input.choice<string | null>('Method', {items: [AUTO, this.engine.name],
      value: this.isAutoMethod ? AUTO : this.engine.name, nullable: false, tooltipText: termHtml('method'),
      onValueChanged: (name) => this.chooseMethod(name)});
    methodInput.addValidator(() => TrainView.messageOf(this.check?.problems.method));
    const find = new FindSettings(methodInput, this.searchStore, {onChanged: () => {
      if (this.isAutoMethod)
        output.setProbabilityReason(find.probabilityReason);
      this.updateControls();
    }});
    find.setRowCount(table.rowCount);

    const dataInputs = [tableInput, targetInput, task.input, featuresInput];
    const methodBody = ui.div([]);
    const groups = [new CollapsibleGroup('Data', dataInputs.map((input) => input.root)), preparation.group,
      new CollapsibleGroup('Model', [methodBody]), output.group, validation.group];
    this.unsubscribeForm();
    this.interactivity.clear();
    this.formSubs = [...groups[0].expandOnError(dataInputs), ...groups[1].expandOnError(preparation.inputs),
      ...groups[2].expandOnError([methodInput, ...find.inputs]), ...groups[3].expandOnError(output.inputs),
      ...groups[4].expandOnError(validation.inputs),
      ...find.subs,
      // The platform's column inputs keep a removed column until their dialog is opened again.
      table.onColumnsRemoved.subscribe(() => TrainView.dropRemovedColumns(table, targetInput, featuresInput))];
    this.modelCards.clear();
    this.forgetFound();
    // ui.empty kills the widgets under it: the Compared models grid, kept across forms, would never resize again.
    this.modelCards.group.root.remove();
    ui.empty(this.formPane);
    // One form, so the labels of every group line up.
    const formRoot = ui.form([]);
    formRoot.append(...groups.map((g) => g.root), this.actionRow, this.modelCards.group.root);
    this.formPane.append(formRoot);
    this.lastTraining = undefined;
    this.runs = [];
    this.searches.clear();
    this.runsPanel.update(this.runs);
    this.resultsPane.clear();
    this.resultsPane.layout();
    this.showHint(RESULTS_HINT);
    // fillMethod adds the tune settings.
    const form = {table, tableInput, target: targetInput, task, features: featuresInput, preparation, output,
      validation, method: methodInput, hyperparameters: new Map(), find, methodBody, groups} as TrainForm;
    this.fillMethod(form);
    this.requestCheck();
    return form;
  }

  /** The Method group of [form] for the current method: Method, its Settings (Manual / Auto-tune) and its
   * hyperparameters with the values kept for it. */
  private fillMethod(form: TrainForm): void {
    const engine = this.engine;
    const rules = enabledRules(engine);
    const key = `${engine.name} mlenabled`;
    if (rules === undefined && !this.loggedFailures.has(key)) {
      this.loggedFailures.add(key);
      _package.logger.warning(`The method ${engine.name} declares a malformed meta.mlenabled; ` +
        'every setting stays enabled.');
    }
    this.rules = rules ?? {};
    // Under Auto the search never keeps the rows with missing values, whatever the suggested method could.
    form.preparation.setKeepsMissingValues(!this.isAutoMethod && handlesMissingValues(engine));
    const {predictProbability} = form.output;
    form.find.setPredictProbability(predictProbability.value);
    form.output.setProbabilityReason(this.probabilityReason(form));
    form.method.setTooltip(termHtml(this.isAutoMethod ? 'autoFind' : 'method'));
    if (this.locked !== null) {
      this.locked.set(predictProbability, predictProbability.enabled);
      predictProbability.enabled = false;
    }
    const values = {...defaultHyperparameters(engine), ...this.hyperparameterValues.get(engine.name)};
    this.unsubscribeMethod();
    form.hyperparameters.clear();
    for (const p of visibleHyperparametersOf(engine)) {
      const input = ui.input.forProperty(p);
      describeSetting(input, p, engine.functions.train);
      const value = values[p.name];
      if (value !== undefined)
        input.value = value;
      form.hyperparameters.set(p.name, input);
      this.methodSubs.push(input.onChanged.subscribe(() => {
        this.hyperparameterValues.set(engine.name, TrainView.valuesOf(form.hyperparameters));
        this.applyRules(form);
        this.requestCheck();
      }));
    }
    form.tune = new TuneSettings(engine, form.hyperparameters, this.searchStore, {
      values: () => TrainView.valuesOf(form.hyperparameters),
      context: () => TrainView.contextOf(form),
      lastTuned: () => this.lastTuned.get(engine.name),
      onChanged: (affectsRules) => {
        if (affectsRules)
          this.applyRules(form);
        this.showActions();
        this.updateControls();
      },
      onModeChosen: () => this.requestCheck()});
    const inputs = [...form.hyperparameters.values()];
    this.methodSubs.push(...form.tune.subs, ...form.groups[2].expandOnError([...inputs, ...form.tune.inputs]));
    ui.empty(form.methodBody);
    form.methodBody.append(form.method.root, form.tune.root, form.find.root);
    ui.setDisplay(form.tune.root, !this.isAutoMethod);
    ui.setDisplay(form.find.root, this.isAutoMethod);
    ui.setDisplay(form.find.gear, this.isAutoMethod);
    if (this.locked !== null) {
      form.tune.setLocked(true);
      form.find.setLocked(true);
    }
    this.applyRules(form);
    this.showActions(form);
  }

  /** Why Predict probability cannot be used: under Auto no checked method gives class probabilities, else the method
   * gives none; null when it can. */
  private probabilityReason(form: TrainForm): string | null {
    return this.isAutoMethod ? form.find.probabilityReason : givesProbabilities(this.engine) ? null :
      `${this.engine.name} gives no class probabilities`;
  }

  /** The target or the task changed: Predict probability and the validation schemes follow the task's target, the
   * method's settings their rules. */
  private applyTask(): void {
    const {target, task, output, validation} = this.form;
    TrainView.updateTask(output, validation, target.value, task.task);
    this.applyRules(this.form);
  }

  /** Predict probability and the validation schemes follow [task] of [target]. */
  private static updateTask(output: OutputInputs, validation: ValidationInputs, target: DG.Column | null,
    task: ModelTask): void {
    output.update(target === null ? [] : classesOfTask(target, task));
    validation.update(target === null ? null : task);
  }

  /** Disables the settings of [form] the method ignores with its values and task (`meta.mlenabled`) and enables the
   * others; a disabled setting keeps its value. In Auto-tune a rule on a tuned setting may hold. The setting's row in
   * Search options follows it. While the form is locked, the states are kept for the unlock. */
  private applyRules(form: TrainForm): void {
    const {tune} = form;
    const task: ModelTask | undefined = form.target.value === null ? undefined : form.task.task;
    tune.setTask(task);
    form.find.setTask(task);
    const free = tune.isAuto ? tune.tunedNames : undefined;
    const values = TrainView.valuesOf(form.hyperparameters);
    const inactive = new Set<string>();
    for (const [name, input] of form.hyperparameters) {
      const isActive = isEnabled(this.rules, name, values, task, free);
      if (!isActive)
        inactive.add(name);
      this.locked?.set(input, isActive);
      const enabled = isActive && this.locked === null;
      if (input.enabled !== enabled)
        input.enabled = enabled;
    }
    tune.setInactive(inactive);
  }

  /** The user picked [name] in **Method**: a method, or Auto, which shows the Find best model block with its Search
   * options hidden and drops the shown model until Find trains one. */
  private chooseMethod(name: string | null): void {
    if (this.isSettingMethod)
      return;
    const wasAuto = this.isAutoMethod;
    if (name === AUTO) {
      this.userChoice = AUTO;
      if (!wasAuto) {
        this.fillMethod(this.form);
        this.form.find.setExpanded(false);
      }
      this.requestCheck();
      return;
    }
    const engine = this.engines.find((e) => e.name === name);
    if (engine === undefined)
      return;
    this.userChoice = engine.name;
    if (engine !== this.engine || wasAuto) {
      this.engine = engine;
      this.fillMethod(this.form);
    }
    this.requestCheck();
  }

  private unsubscribeForm(): void {
    for (const sub of this.formSubs)
      sub.unsubscribe();
    this.formSubs = [];
  }

  private unsubscribeMethod(): void {
    for (const sub of this.methodSubs)
      sub.unsubscribe();
    this.methodSubs = [];
  }

  private selection(): TrainingSelection | null {
    const target = this.form.target.value;
    if (target === null)
      return null;
    const {validation} = this.form;
    return {engine: this.engine, features: this.form.features.value, target,
      hyperparameters: withProbabilityInput(this.engine, TrainView.valuesOf(this.form.hyperparameters)),
      seed: validation.seedValue, validation: validation.settings(),
      missingValues: this.form.preparation.missingValues.settings(), steps: this.steps(), task: this.form.task.task};
  }

  private steps(): PreparationSteps {
    return {...this.form.preparation.steps(), ...this.form.output.steps()};
  }

  /** Predict probability changed: under Auto the Candidates list follows it and nothing trains; else the result is
   * re-cut. */
  private onProbabilityToggled(): void {
    if (this.isAutoMethod) {
      this.form.find.setPredictProbability(this.form.output.predictProbability.value);
      this.updateControls();
    } else
      this.requestRecut();
  }

  /** A change that keeps the result: the controls follow it, and the timer re-cuts the result. */
  private requestRecut(): void {
    this.updateControls();
    this.changes.next();
  }

  /** The threshold that maximizes [metric] on the validation rows of the last training ({@link bestThresholdOf});
   * undefined without a training, validation probabilities or two classes in the validation rows. */
  private bestThreshold(metric: BestThresholdMetric): number | undefined {
    const result = this.lastTraining?.result;
    return result === undefined ? undefined : bestThresholdOf(result, metric);
  }

  /** Every change: the found rows and Best model search follow the data searched ({@link followSearchedData}), the
   * training of the old selection stops, its result goes unless [keepsResult] (a restore that shows a kept model),
   * and the selection is checked again [CHECK_DELAY_MS] after the last change. */
  private requestCheck(keepsResult = false): void {
    if (this.isRestoring)
      return;
    this.followSearchedData();
    this.pendingRestore = undefined;
    this.checkNumber++;
    this.isCheckRequested = true;
    this.check = undefined;
    this.queue.supersede();
    if (!keepsResult) {
      this.lastTraining = undefined;
      this.isTrained = false;
      this.isFailed = false;
      // Auto and Auto-tune train nothing until a click: the dropped result goes now, not after the check.
      const action = this.action();
      if (this.modelCards.notTrained === null && this.searchMode === null && (action === 'best' || action === 'tune'))
        this.idleHint();
      else if (this.shownKey !== undefined && this.shownKey !== this.formKey())
        this.showHint(RESULTS_HINT);
    }
    this.updateControls();
    this.changes.next();
  }

  private async checkCurrent(): Promise<SelectionCheck> {
    const selection = this.selection();
    if (selection === null)
      return failedCheck({target: [NO_TARGET]});
    const check = await checkSelection(selection, this.engines.filter((e) => !this.silentMethods.has(e.name)),
      {waitsForServer: false, timeoutMs: this.checkTimeoutMs, semTypes: this.semTypes});
    this.noteFailures(check.failed);
    return check;
  }

  /** Logs each failed method once; one that did not answer is not asked again in this view. */
  private noteFailures(failed: EngineFailure[]): void {
    for (const {engine, error} of failed) {
      if (error instanceof NoAnswerError)
        this.silentMethods.add(engine.name);
      if (!this.loggedFailures.has(engine.name)) {
        this.loggedFailures.add(engine.name);
        _package.logger.error(`The method ${engine.name} could not check the data: ${errorMessage(error)}`);
      }
    }
  }

  /** Checks the selection, updates **Method** (the user's choice while it is listed, the suggested method otherwise)
   * and, when the method retrains live, trains; the methods whose check runs on the server join when they answer. */
  private async revalidate(): Promise<void> {
    const checkNumber = this.checkNumber;
    try {
      const check = await this.checkCurrent();
      if (checkNumber !== this.checkNumber)
        return;
      const {prepared} = check;
      const late = check.pending.length === 0 || prepared === undefined ? undefined :
        applicableEngines(check.pending, prepared.columns, prepared.target, this.checkTimeoutMs);
      await this.applyCheck(check, checkNumber, late);
    } catch (e) {
      this.failCheck(e, checkNumber);
    }
  }

  /** Shows [check]: updates **Method**, the validators and the controls, then joins the [late] answers of its pending
   * methods and, when the method retrains live, trains. */
  private async applyCheck(check: SelectionCheck, checkNumber: number,
    late?: Promise<ApplicableEngines>): Promise<void> {
    const engine = this.methodOf(check);
    if (engine !== this.engine && check.prepared !== undefined) {
      this.engine = engine;
      this.fillMethod(this.form);
      // The data and the list stand; only the new method, which is listed, is asked whether it retrains live.
      const {columns, target} = check.prepared;
      const isInteractive = await trainsOnChange(engine, columns, target, this.checkTimeoutMs);
      if (checkNumber !== this.checkNumber)
        return;
      check = {...check, problems: {...check.problems, method: []}, isInteractive};
    }
    // Under Auto the suggested method is not trained: its "cannot learn" is no problem while another method can.
    if (this.isAutoMethod && check.engines.length > 0)
      check = {...check, problems: {...check.problems, method: []}};
    if (this.isAutoMethod && check.prepared !== undefined) {
      const {columns, target} = check.prepared;
      const browser = searchableEngines(check.engines, this.engines);
      const live = await Promise.all(browser.map((e) => retrainsLive(e, columns, target)));
      if (checkNumber !== this.checkNumber)
        return;
      for (const [i, e] of browser.entries())
        this.interactivity.set(e.name, live[i]);
      this.setFindMethods(check.engines);
    }
    this.check = {...check, prepared: undefined};
    this.resultsPane.setDataInsights(check.insights);
    this.showMethods(check);
    const settings = this.form.preparation.missingValues.visibleInputs;
    for (const input of [this.form.target, this.form.features, this.form.method, this.form.output.threshold,
      ...settings, ...this.form.validation.usedInputs, ...this.activeHyperparameters(), ...this.form.find.inputs])
      input.validate();
    // Under Auto the methods' own interactivity was set above: the class cap must not hide them from Find.
    if (check.engines.length > 0 && !this.isAutoMethod)
      this.interactivity.set(this.engine.name, check.isInteractive);
    this.showActions();
    this.updateControls();
    // The late answers join only after this check is shown, and before a live training starts.
    if (late !== undefined && check.prepared !== undefined)
      void this.joinLate(late, check.prepared, checkNumber);
    if (this.problem() !== null)
      this.showHint(this.waitingFor() ?? TrainView.dataProblems(check)[0] ?? FIX_SETTINGS);
    else if (this.pendingRestore !== undefined) {
      const run = this.pendingRestore;
      this.pendingRestore = undefined;
      await this.trainRestored(run);
    } else if (this.isAutoMethod || this.form.tune.isAuto)
      this.idleHint();
    else if (this.lastTraining === undefined) {
      if (check.isInteractive) {
        if (this.shownKey === undefined)
          this.showHint(RESULTS_HINT);
        await this.startTraining(true);
      } else
        this.idleHint();
    }
  }

  private failCheck(e: unknown, checkNumber: number): void {
    if (checkNumber !== this.checkNumber)
      return;
    if (e instanceof NoAnswerError)
      this.silentMethods.add(this.engine.name);
    this.check = failedCheck({method: [errorMessage(e)]});
    this.resultsPane.setDataInsights([]);
    this.showActions();
    this.updateControls();
    reportError(e, true);
  }

  /** Find's Candidates for [engines] (the browser methods cheapest first, then the server ones) and the Predict
   * probability reason they give. */
  private setFindMethods(engines: Engine[]): void {
    this.form.find.setMethods([...searchableEngines(engines, this.engines).map((e) =>
      FindSettings.entryOf(e, this.interactivity.get(e.name) === true)),
    ...engines.filter(isServerEngine).map((e) => FindSettings.entryOf(e, false))]);
    this.form.output.setProbabilityReason(this.probabilityReason(this.form));
  }

  /** Merges the [late] answers of the pending methods into the check shown, unless a newer check started: a method in
   * force that was listed keeps training as it was (only **Method** and Find's Candidates change); one
   * that was pending, or none listed, is applied as a fresh check. */
  private async joinLate(late: Promise<ApplicableEngines>, prepared: PreparedFeatures,
    checkNumber: number): Promise<void> {
    const answer = await late;
    const shown = this.check;
    if (checkNumber !== this.checkNumber || shown === undefined)
      return;
    try {
      this.noteFailures(answer.failed);
      const named = (list: Engine[]) => list.some((e) => e.name === this.engine.name);
      const wasPending = named(shown.pending);
      const wasListed = named(shown.engines);
      let merged = withLateEngines(shown, answer, this.engine, this.engines);
      if (wasListed) {
        this.check = merged;
        this.showMethods(merged);
        if (this.isAutoMethod)
          this.setFindMethods(merged.engines);
        this.updateControls();
        return;
      }
      if (wasPending && !this.isAutoMethod && named(merged.engines)) {
        merged = {...merged,
          isInteractive: await trainsOnChange(this.engine, prepared.columns, prepared.target, this.checkTimeoutMs)};
        if (checkNumber !== this.checkNumber)
          return;
      }
      await this.applyCheck({...merged, prepared}, checkNumber);
    } catch (e) {
      this.failCheck(e, checkNumber);
    }
  }

  /** The text of a pending check of the method in force (a chosen server method); null otherwise. */
  private waitingFor(): string | null {
    return this.check !== undefined && this.waitsOn(this.check) ? waitingText(this.engine.name) : null;
  }

  /** The method in force is a chosen server method still checking [check]'s data. */
  private waitsOn(check: SelectionCheck): boolean {
    return !this.isAutoMethod && check.pending.some((e) => e.name === this.engine.name);
  }

  /** The one action of [form]: `best` (**Find**) under Auto, `tune` in Auto-tune, `train` in Manual for a method known
   * not to retrain on every change (never for an interactive or an unknown one: the data checks that fail leave the
   * method's last interactivity on this table), null otherwise. The first form's inputs ask before the view has a
   * form. */
  private action(form: TrainForm | undefined = this.form): SearchMode | 'train' | null {
    return this.isAutoMethod ? 'best' : form?.tune.isAuto === true ? 'tune' :
      this.interactivity.get(this.engine.name) === false ? 'train' : null;
  }

  /** The button of the {@link action} in the action row; the row hides without one. */
  private showActions(form: TrainForm = this.form): void {
    const action = this.action(form);
    const shown = action === null ? undefined :
      {best: this.findButton, tune: this.tuneButton, train: this.trainButton}[action];
    for (const button of [this.trainButton, this.tuneButton, this.findButton])
      ui.setDisplay(button, button === shown);
    ui.setDisplay(this.actionRow, shown !== undefined);
  }

  /** The method for [check]: the current one while a target or features rule fails or nothing can learn; the
   * suggested one under Auto; the user's choice while it is listed; the suggested one otherwise, with a balloon when it
   * replaces the user's choice. */
  private methodOf(check: SelectionCheck): Engine {
    const {problems, engines, best} = check;
    if (hasDataProblems(problems) || engines.length === 0)
      return this.engine;
    if (this.waitsOn(check))
      return this.engine;
    if (this.isAutoMethod)
      return best ?? engines[0];
    const chosen = engines.find((e) => e.name === this.userChoice);
    if (chosen !== undefined)
      return chosen;
    const suggested = best ?? engines[0];
    if (this.userChoice !== null) {
      grok.shell.info(this.mismatchText(this.userChoice, suggested, check));
      this.userChoice = null;
    }
    return suggested;
  }

  /** Why the method [name] cannot learn from the selection, and that [suggested] is chosen instead: the semantic-type
   * features it does not take (rule 7c), its check's error, or its check's refusal. */
  private mismatchText(name: string, suggested: Engine, check: SelectionCheck): string {
    const chosen = this.engines.find((e) => e.name === name);
    const refusal = chosen === undefined ? null : semTypeProblem(chosen, check.semTypeFeatures);
    if (refusal !== null)
      return `${refusal} ${suggested.name} is chosen for now.`;
    const failure = check.failed.find((f) => f.engine.name === name);
    if (failure !== undefined) {
      return `${name} cannot learn from this selection: ${errorMessage(failure.error).replace(/\.?$/, '.')} ` +
        `${suggested.name} is chosen for now.`;
    }
    return `${name} cannot learn from this selection; ${suggested.name} is chosen for now.`;
  }

  /** **Method** lists the methods that can learn from the selection, and the method in force while its check is
   * pending; it is empty when none can. A failing target or features rule leaves the list as it is. */
  private showMethods({problems, engines, pending}: SelectionCheck): void {
    if (hasDataProblems(problems))
      return;
    this.isSettingMethod = true;
    try {
      const listed = this.engines.filter((e) => engines.includes(e) || (e === this.engine && pending.includes(e)));
      this.form.method.items = [AUTO, ...listed.map((e) => e.name)];
      this.form.method.value = this.isAutoMethod ? AUTO : listed.includes(this.engine) ? this.engine.name : null;
    } finally {
      this.isSettingMethod = false;
    }
  }

  /** Why **Train** is unavailable: the check is pending, a problem, a training running or the selection already
   * trained; null when it is not. */
  private blocker(problem: string | null = this.problem()): string | null {
    return problem ?? (this.isTraining ? TRAINING : this.isTrained ? TRAINED : null);
  }

  /** Why **Tune** is unavailable: as **Train**, but a trained selection can be tuned; a method without a search
   * space cannot, nor Search options with a problem. */
  private tuneBlocker(problem: string | null = this.problem()): string | null {
    return problem ?? (this.isTraining ? TRAINING : this.form.tune.noSpaceReason ?? this.form.tune.problem());
  }

  /** Why **Find** is unavailable: as **Tune**, or the Find best model block's problem. */
  private findBlocker(problem: string | null = this.problem()): string | null {
    return problem ?? (this.isTraining ? TRAINING : this.form.find.problem());
  }

  /** The pending check or the selection's first problem, an invalid validation input or hyperparameter included (one
   * the method ignores is not checked; none under Auto); null when the selection can be trained. */
  private problem(): string | null {
    if (this.check === undefined)
      return CHECKING;
    const waiting = this.waitingFor();
    if (waiting !== null)
      return waiting;
    const captioned = (inputs: DG.InputBase[]) => inputs.filter((input) => input.validity !== null)
      .map((input) => `${input.caption}: ${input.validity}`);
    const settings = this.form.preparation.missingValues.visibleInputs.map((input) => input.validity)
      .filter((v): v is string => v !== null);
    const threshold = this.form.output.thresholdProblem;
    return [...TrainView.dataProblems(this.check), ...settings, ...captioned(this.form.validation.usedInputs),
      ...(this.isAutoMethod ? [] : captioned(this.activeHyperparameters())),
      ...(threshold === null ? [] : [`Classification threshold: ${threshold}`])][0] ?? null;
  }

  /** The hyperparameter inputs of the settings the method uses with the form's values. */
  private activeHyperparameters(): DG.InputBase[] {
    return [...this.form.hyperparameters].filter(([name]) => this.form.tune.isActive(name)).map(([, input]) => input);
  }

  /** **Train**, **Tune** (in Auto-tune only: a hidden one keeps no disabled state), **Find** (under Auto only),
   * **Save**, the ribbon's "+" and the heading follow the check, the training and the last result: "+" and Save only
   * while the last training is the form's result; without a shown model the heading follows the selection
   * ({@link showNotTrained}), and so does the hint of {@link idleHint}. */
  private updateControls(): void {
    const problem = this.problem();
    this.trainGate.update(this.blocker(problem));
    // The first form is still being built while its check is requested: there is no form yet, and no Auto.
    const isTune = !this.isAutoMethod && this.form?.tune.isAuto === true;
    if (this.isAutoMethod)
      this.findGate.update(this.findBlocker(problem));
    else
      this.findGate.release();
    if (isTune)
      this.tuneGate.update(this.tuneBlocker(problem));
    else
      this.tuneGate.release();
    this.modelCards.update(this.formKey(), this.lastTraining !== undefined && !this.isTraining);
    if (!this.refreshIdleHint() && this.modelCards.notTrained !== null)
      this.showNotTrained();
    const training = this.lastTraining;
    ui.setDisabled(this.saveButton, this.isTraining || training === undefined || training.isSaved ||
      this.form.output.thresholdProblem !== null);
    this.form?.output.updateSet();
    this.publishState(problem);
  }

  /** The form's target, task and validation ({@link ModelCards.keyOf}); undefined without a form or a target. */
  private formKey(): string | undefined {
    const target = this.form?.target.value;
    return target == null ? undefined : ModelCards.keyOf(target.name, this.form.task.task,
      this.form.validation.settings(), this.form.validation.seedValue);
  }

  /** The results' readiness for automation (ARCHITECTURE.md, "Automation surface"). */
  private publishState(problem: string | null): void {
    const waiting = this.waitingFor() !== null;
    TrainView.setAttribute(this.results, 'aria-busy', String(this.check === undefined || waiting ||
      this.isTraining || this.showing > 0));
    TrainView.setAttribute(this.results, 'aria-invalid', String(this.check !== undefined && !waiting &&
      (problem !== null || this.isFailed)));
  }

  private static setAttribute(element: Element, name: string, value: string): void {
    if (element.getAttribute(name) !== value)
      element.setAttribute(name, value);
  }

  /** Trains the current selection through the queue (a newer training supersedes it) with a task-bar progress; records
   * a completed, failed or cancelled run (a superseded one is not recorded), offers a completed one to the kept models
   * and shows the result. [override] is the winner of a search: its selection, and its request (the search rows, the
   * hold out and the search record) with the fingerprint of all the selection's rows, prepared in the queue. Resolves
   * to the run put first in **Training runs** when the training completed; undefined when it was superseded, cancelled
   * or failed, or the table changed. */
  private async startTraining(isLive: boolean, override?: TrainingOverride): Promise<SessionRun | undefined> {
    const selection = override?.selection ?? this.selection();
    if (selection === null)
      return undefined;
    const settingsStatus = this.form.tune.status;
    const checkNumber = this.checkNumber;
    // A Table change starts a new list: a training of the old table adds no row to it.
    const runs = this.runs;
    const {engine, features, target} = selection;
    const table = this.form.table;
    const datasetName = table.name;
    this.activeTrainings++;
    this.showTraining(isLive);
    // The task-bar progress, created when the training starts: a request superseded while waiting shows none; the run's
    // record, built once the data is prepared, before the shared frame is given back.
    const run: {progress?: DG.TaskBarProgressIndicator; request?: TrainingRequest; record?: TrainingRunRecord;
      fingerprint?: DatasetFingerprint; startedOn?: number} = {};
    try {
      this.updateControls();
      const queued = await this.queue.run(async (loop) => {
        run.startedOn = Date.now();
        const prepared = override === undefined ? undefined : await override.prepare();
        const request = prepared?.request ?? await prepareTraining(selection);
        run.request = request;
        run.fingerprint = prepared?.fingerprint ?? datasetFingerprint(request.features, request.target);
        const sourceVersions = [...features, target].map((c) => c.version);
        run.record = trainingRunOf({request, datasetName, fingerprint: run.fingerprint, status: 'completed',
          source: 'ui', startedOn: new Date(run.startedOn).toISOString(), durationMs: 0});
        return {result: await trainModel(request, loop), sourceVersions};
      }, () => {
        run.progress = DG.TaskBarProgressIndicator.create(`Training ${engine.name} model`, {cancelable: true});
        return run.progress;
      });
      if (queued.outcome === 'superseded') {
        // The queue closed the progress.
        run.progress = undefined;
        return undefined;
      }
      const durationMs = Date.now() - (run.startedOn ?? Date.now());
      const record = async (status: TrainingRunStatus, metrics?: MetricsRecord, message?: string) =>
        run.record === undefined ? '' : recordTrainingRun({...run.record, status, metrics, error: message,
          duration_ms: durationMs});
      const isCurrent = () => checkNumber === this.checkNumber;
      const addRun = (status: TrainingRunStatus, outcome: {error?: string}) => runs === this.runs ?
        this.addRun(selection, run.record, status, outcome, settingsStatus) : undefined;
      if (queued.outcome === 'completed') {
        const {result, sourceVersions} = queued.result;
        const {runId, run: added} = await this.completeRun(selection, run.record, result, durationMs, settingsStatus,
          runs, run.request);
        if (isCurrent() && run.fingerprint !== undefined && run.request !== undefined) {
          const training: Training = {result, request: run.request, runId, engine, table,
            columns: [...features, target], datasetName, fingerprint: run.fingerprint, isSaved: false, run: added,
            sourceVersions};
          this.lastTraining = training;
          this.isTrained = true;
          this.isFailed = false;
          if (added !== undefined)
            this.keepTraining(added, training, durationMs);
          // Predict probability or the threshold may have changed while the model trained.
          this.recut();
        }
        return added;
      } else if (queued.outcome === 'cancelled') {
        await record('cancelled');
        addRun('cancelled', {});
        grok.shell.warning(CANCELLED);
        if (isCurrent()) {
          this.isFailed = true;
          this.idleHint();
        }
      } else {
        TrainView.releaseOnMemoryError(isMemoryError(queued.error));
        const error = errorMessage(queued.error);
        await record('failed', undefined, error);
        addRun('failed', {error});
        if (isCurrent()) {
          this.isTrained = true;
          this.isFailed = true;
          this.showHint(RESULTS_HINT);
        }
        reportError(queued.error, isLive);
      }
    } catch (e) {
      reportError(e);
    } finally {
      run.progress?.close();
      this.activeTrainings--;
      if (!this.isTraining)
        ui.empty(this.resultsStatus);
      this.updateControls();
    }
    return undefined;
  }

  /** Records the completed training of [selection] that gave [result] in [durationMs] ([record] built before it
   * trained; nothing recorded without one) and adds it to **Training runs** while [runs] is still the list, at the
   * threshold the result was cut at; [makeCurrent] makes it the current model. The run keeps the validation of
   * [request] ({@link validationOf}). Returns the record's id ('' without a record) and the run added. */
  private async completeRun(selection: TrainingSelection, record: TrainingRunRecord | undefined,
    result: TrainingResult, durationMs: number, settingsStatus: TuneStatus, runs: SessionRun[],
    request: TrainingRequest | undefined, makeCurrent = true): Promise<{runId: string; run: SessionRun | undefined}> {
    const runId = record === undefined ? '' : await recordTrainingRun({...record, options: result.options,
      status: 'completed', metrics: result.metrics, duration_ms: durationMs});
    const {binaryClassificationThreshold, thresholdMetric} = result.options;
    const steps = {...selection.steps, threshold: binaryClassificationThreshold ?? selection.steps.threshold,
      thresholdMetric};
    const run = runs !== this.runs ? undefined : this.addRun({...selection, steps}, record, 'completed',
      {metrics: result.metrics}, settingsStatus, makeCurrent);
    if (run !== undefined && request !== undefined)
      this.keepValidation(run, result, request);
    return {runId, run};
  }

  /** The validation [run] keeps for a comparison while it is current or listed in **Compared models**; undefined for a
   * run without one. */
  validationOf(run: SessionRun): KeptValidation | undefined {
    return this.validations.get(run);
  }

  /** The runs whose validation is kept; for tests. */
  get validatedRuns(): SessionRun[] {
    return [...this.validations.keys()];
  }

  private keepValidation(run: SessionRun, result: TrainingResult, request: TrainingRequest): void {
    const validation = keptValidationOf(result, request);
    if (validation !== undefined)
      this.validations.set(run, validation);
  }

  /** Forgets the validations of runs neither current nor a row, hidden rows included: found models a row already had,
   * or a Find whose result came too late. */
  private pruneValidations(): void {
    const current = this.modelCards.current;
    const listed = new Set([...this.modelCards.rowRuns, ...(current === undefined ? [] : [current])]);
    for (const run of [...this.validations.keys()]) {
      if (!listed.has(run))
        this.validations.delete(run);
    }
  }

  /** Puts the training of [selection] whose outcome was recorded as [record] (undefined when nothing was) first in
   * **Training runs**, numbered after the runs before it, and returns it; a completed one becomes the current model
   * when [makeCurrent]. */
  private addRun(selection: TrainingSelection, record: TrainingRunRecord | undefined, status: TrainingRunStatus,
    outcome: Pick<SessionRun, 'metrics' | 'error'>, settingsStatus: TuneStatus,
    makeCurrent = true): SessionRun {
    const run: SessionRun = {number: this.runs.length + 1, status, ...TrainView.runInputsOf(selection),
      featureGaps: missingColumnsOf(selection.features).length > 0, rowCount: record?.row_count ?? 0,
      search: record?.search, settingsStatus, ...outcome};
    this.runs.unshift(run);
    this.runsPanel.update(this.runs);
    this.panes.refresh();
    if (status === 'completed' && makeCurrent)
      this.modelCards.setCurrent(run);
    return run;
  }

  /** Offers [training], which took [durationMs], to the kept models as [run]'s, owned by **Compared models** (a found
   * model's outside the count cap); with [evicts] false only when it fits beside the kept ones, [sharedColumns]
   * (another training's, kept with it) not counted. A row of **Compared models** of the same model whose own is not
   * kept shows [run] instead. */
  private keepTraining(run: SessionRun, training: Training, durationMs: number,
    {evicts = true, sharedColumns}: {evicts?: boolean; sharedColumns?: DG.Column[]} = {}): void {
    const store = TrainView.keptModels;
    const size = {bytes: trainingBytes(training.result, training.request, training.table, sharedColumns),
      costMs: durationMs};
    store.keep(run, training, size, this.modelCards, {evicts});
    for (const pinned of this.modelCards.pinned) {
      if (pinned !== run && store.status(pinned) !== 'kept' && isSameModel(pinned, run))
        this.modelCards.replacePinned(pinned, run);
    }
  }

  /** Sets the target, the features, the preparation, the validation, the method and its hyperparameters of [run]
   * again, without a check of each input. A run whose columns the table no longer has sets nothing with a warning; a
   * run whose model the form shows, on the data it was trained on, sets nothing, or only its Predict probability and
   * threshold, which re-cut that result. A run whose model is kept, on the data it was trained on, is shown at once as
   * the current model and Training runs row, nothing trained; any other trains again once checked, a search's winner on
   * its search rows. The settings switch to Manual. Nothing is set while the form is locked. */
  restoreRun(run: SessionRun): void {
    if (this.locked !== null)
      return;
    const table = this.form.table;
    const target = table.col(run.targetName);
    const missing = [run.targetName, ...run.featureNames].filter((name) => table.col(name) === null);
    if (target === null || missing.length > 0) {
      grok.shell.warning(`The table no longer has the columns of this run: ${missing.join(', ')}.`);
      return;
    }
    this.form.tune.setManual();
    // Any change but Predict probability and the threshold drops lastTraining: while it is there, it is the result of
    // the form's inputs.
    const current = this.selection();
    const shownRun = this.lastTraining?.run;
    const isShown = shownRun !== undefined && isSameModel(shownRun, run) && current !== null &&
      isSameInputs(run, TrainView.runInputsOf(current));
    const store = TrainView.keptModels;
    let kept = isShown ? this.lastTraining : store.get(run);
    if (kept !== undefined && TrainView.isSourceEdited(kept)) {
      store.release(run);
      kept = undefined;
      grok.shell.info(STALE, {oneTimeKey: 'forge-kept-stale'});
    }
    if (isShown && kept !== undefined) {
      const {output} = this.form;
      if (output.predictProbability.value !== run.steps.predictProbability)
        output.predictProbability.value = run.steps.predictProbability;
      output.restoreThreshold(run.steps);
      this.requestRecut();
      return;
    }
    this.setRunInputs(run, table, target);
    if (kept === undefined) {
      this.requestCheck();
      this.pendingRestore = run;
      return;
    }
    this.lastTraining = kept;
    this.isTrained = true;
    this.isFailed = false;
    if (!this.validations.has(run))
      this.keepValidation(run, kept.result, kept.request);
    this.requestCheck(true);
    this.modelCards.setCurrent(run);
    this.runsPanel.setCurrent(run);
    this.recut();
  }

  /** Sets the form to [run]'s inputs with the checks off: the caller requests the one check. */
  private setRunInputs(run: SessionRun, table: DG.DataFrame, target: DG.Column): void {
    this.isRestoring = true;
    try {
      this.setMethod(run.engine, run.hyperparameters);
      this.form.target.value = target;
      this.form.task.restore(run.task);
      this.applyTask();
      this.form.features.value = run.featureNames.map((name) => table.getCol(name));
      this.form.preparation.restore(run.steps, run.missingValues);
      this.form.output.restore(run.steps);
      this.form.validation.restore(run.validation, run.seed);
    } finally {
      this.isRestoring = false;
    }
  }

  /** Trains [run] again under the form lock, as **Train** does: a search's winner on its search rows with its hold out
   * ({@link reproducedSearch}); a found model without recording it ({@link retrainFound}). */
  private async trainRestored(run: SessionRun): Promise<void> {
    if (this.locked !== null)
      return;
    this.lockForm();
    try {
      if (this.foundModelOf(run) !== undefined)
        await this.retrainFound(run);
      else
        await this.startTraining(false, run.search === undefined ? undefined : this.reproducedSearch(run));
    } finally {
      this.unlockForm();
    }
  }

  /** Trains the found model [run], whose kept model went, again as Find trained it, through the queue with a task-bar
   * progress; records nothing and adds no **Training runs** row: the result shows as [run] and is kept as its. A
   * superseded retrain's progress closes at once. */
  private async retrainFound(run: SessionRun): Promise<void> {
    const override = this.reproducedSearch(run);
    const runId = this.foundModelOf(run)?.runId;
    if (override === undefined || runId === undefined)
      return;
    const checkNumber = this.checkNumber;
    const table = this.form.table;
    const {features, target} = override.selection;
    this.activeTrainings++;
    this.showTraining(false);
    let progress: DG.TaskBarProgressIndicator | undefined;
    try {
      this.updateControls();
      const queued = await this.queue.run(async (loop) => {
        const startedOn = Date.now();
        const sourceVersions = [...features, target].map((c) => c.version);
        const {request, fingerprint} = await override.prepare();
        const result = await trainModel(request, loop);
        return {request, fingerprint, result, sourceVersions, durationMs: Date.now() - startedOn};
      }, () => {
        progress = DG.TaskBarProgressIndicator.create(`Training ${run.engine.name} model`, {cancelable: true});
        return progress;
      });
      if (queued.outcome === 'superseded') {
        // The queue closed the progress.
        progress = undefined;
        return;
      }
      const isCurrent = checkNumber === this.checkNumber;
      if (queued.outcome !== 'completed') {
        TrainView.releaseOnMemoryError(queued.outcome === 'failed' && isMemoryError(queued.error));
        if (queued.outcome === 'cancelled')
          grok.shell.warning(CANCELLED);
        else
          reportError(queued.error);
        if (isCurrent) {
          this.isFailed = true;
          this.showHint(RESULTS_HINT);
        }
        return;
      }
      const {request, fingerprint, result, sourceVersions, durationMs} = queued.result;
      if (!isCurrent || this.foundModelOf(run) === undefined)
        return;
      const training: Training = {result, request, runId, engine: run.engine, table, columns: [...features, target],
        datasetName: table.name, fingerprint, isSaved: false, run, sourceVersions};
      this.keepTraining(run, training, durationMs);
      this.lastTraining = training;
      this.isTrained = true;
      this.isFailed = false;
      this.modelCards.setCurrent(run);
      this.runsPanel.setCurrent(run);
      this.recut();
    } catch (e) {
      reportError(e);
    } finally {
      progress?.close();
      this.activeTrainings--;
      if (!this.isTraining)
        ui.empty(this.resultsStatus);
      this.updateControls();
    }
  }

  /** The training of a search's winner [run] again, as the search trained it: the selection's rows prepared, the
   * search's hold out split off them by the run's seed, the fingerprint of all the rows; undefined without a target. */
  private reproducedSearch(run: SessionRun): TrainingOverride | undefined {
    const base = this.selection();
    if (base === null)
      return undefined;
    return TrainView.searchWinner({...base, missingValues: run.missingValues}, run.engine, run.hyperparameters,
      run.search, async (selection) => {
        const request = await prepareTraining(selection);
        const split = holdOutSplit(request, run.seed);
        return {request: split.search, holdOut: split.holdOut,
          fingerprint: datasetFingerprint(request.features, request.target)};
      });
  }

  /** The training of a search's winner: [selection] with [engine] and [hyperparameters]; its request the search rows
   * [split] gives for that selection, with its hold out, [engine], [hyperparameters] and [search]. */
  private static searchWinner(selection: TrainingSelection, engine: Engine, hyperparameters: Hyperparameters,
    search: SearchRecord | undefined, split: (selection: TrainingSelection) =>
      Promise<{request: TrainingRequest; holdOut: TrainingRequest['holdOut']; fingerprint: DatasetFingerprint}>):
    TrainingOverride {
    const chosen: TrainingSelection = {...selection, engine, hyperparameters: {...hyperparameters}};
    return {selection: chosen, prepare: async () => {
      const {request, holdOut, fingerprint} = await split(chosen);
      return {request: searchedRequest(request, engine, hyperparameters, holdOut, search), fingerprint};
    }};
  }

  /** Searches on the selection as [choice] asks, through the queue with a task-bar progress: [mode] `tune` the current
   * method's settings (**Tune**: as Search options set it), `best` the methods [choice] names (**Find**: as the
   * Find best model block sets it; the rows with missing values skipped unless imputed). The kept search of [mode] on
   * the same inputs ({@link keptSearch}) is continued when its plan allows ({@link canContinue}): the new budget on top
   * of its trials; otherwise the search starts afresh; either way it becomes the kept one, a cancelled one too.
   * Tune sets the form to the chosen settings, which read Auto-tuned in Manual, without requesting a check, and trains
   * them as a regular training on the search rows, with the hold out measured as Test. Find trains, in the same job,
   * the leader of each method ({@link trainFinalists}) and shows them ({@link showFinalists}); a cancel of Find shows
   * only `Search cancelled.`, the results as before; a Find without a found model shows its error, the results as
   * before. Meanwhile the form is locked: its inputs are disabled, and a click
   * on a **Training runs** row sets nothing. A superseded search (the view closed) closes its progress at once and
   * stops at its next trial check. */
  async startSearch(mode: SearchMode, choice: SearchChoice): Promise<void> {
    const selection = this.searchSelection(mode);
    if (selection === null || (mode === 'tune' ? this.tuneBlocker() : this.findBlocker()) !== null)
      return;
    const {engine} = this;
    const {space} = this.form.tune;
    const {seed} = selection;
    const key = this.searchKey(mode);
    const inputs = this.searchInputs(mode, selection, choice);
    const previous = this.keptSearch(mode, selection, choice);
    const title = searchTitle(mode, engine.name);
    const checkNumber = this.checkNumber;
    const runs = this.runs;
    const sourceVersions = [...selection.features, selection.target].map((c) => c.version);
    this.activeTrainings++;
    this.searchMode = mode;
    this.showTraining(false);
    this.lockForm();
    let indicator: DG.TaskBarProgressIndicator | undefined;
    // The search's state, kept even when the finalists' training is cancelled after it.
    let searched: SearchState | undefined;
    try {
      this.updateControls();
      let queued;
      try {
        queued = await this.queue.run(async (loop) => {
          const request = await prepareTraining(selection);
          const fingerprint = datasetFingerprint(request.features, request.target);
          const planned = mode === 'tune' ?
            tuneSearchPlan(request, engine, selection.hyperparameters, choice, seed, space) :
            bestSearchPlan(request, bestCandidates(this.candidateEngines(choice.methods ?? []), this.engines), choice,
              seed);
          const requestKey = requestFingerprint(planned.plan.request);
          const continued = previous !== undefined && canContinue(previous, planned.plan, requestKey) ? previous :
            undefined;
          if (continued !== undefined)
            loop.update(0, `Continuing: ${title}`);
          if (mode === 'tune') {
            const search = await runPlanned(planned, loop, browserSearch, continued, requestKey);
            searched = search.state;
            return {fingerprint, search};
          }
          const find = new FindProgress(loop, title);
          this.findProgress = find;
          try {
            const search = await runPlanned(planned, find.search, browserSearch, continued, requestKey);
            searched = search.state;
            if (loop.canceled)
              throw new ForgeError(SEARCH_CANCELLED);
            if (search.chosen === undefined)
              return {fingerprint, search};
            const finalists = await trainFinalists(search, find.finalists);
            if (loop.canceled)
              throw new ForgeError(SEARCH_CANCELLED);
            return {fingerprint, search, finalists};
          } finally {
            this.findProgress = undefined;
          }
        }, () => {
          indicator = DG.TaskBarProgressIndicator.create(title, {cancelable: true});
          return indicator;
        });
      } finally {
        // A superseded search's progress the queue closed.
        if (queued?.outcome !== 'superseded')
          indicator?.close();
      }
      if (queued.outcome === 'superseded')
        return;
      const isCurrent = checkNumber === this.checkNumber;
      if (searched !== undefined && isCurrent)
        this.searches.set(key, {state: searched, inputs});
      if (queued.outcome === 'cancelled' && mode === 'best') {
        grok.shell.warning(SEARCH_CANCELLED);
        if (isCurrent)
          this.showBefore();
        return;
      }
      if (queued.outcome !== 'completed') {
        TrainView.releaseOnMemoryError(isMemoryError(queued.error));
        if (isCurrent)
          this.idleHint();
        reportError(queued.error);
        return;
      }
      const {search, fingerprint, finalists} = queued.result;
      const {plan, holdOut, outcome, chosen, record} = search;
      TrainView.releaseOnMemoryError(outcome.trials.some((t) => t.isMemoryFailure));
      if (!isCurrent)
        return;
      if (chosen === undefined) {
        grok.shell.warning(failedSearchMessage(outcome) ?? 'No trial completed.');
        if (mode === 'best')
          this.showBefore();
        else
          this.idleHint();
        return;
      }
      if (finalists !== undefined) {
        await this.showFinalists(selection, search, finalists, {fingerprint, sourceVersions, runs, checkNumber});
        return;
      }
      const winner = leaderEngine(plan, chosen);
      this.setWinner(winner, chosen.hyperparameters);
      this.form.preparation.restoreMissingValues(selectedMissingValues(selection));
      this.lastTuned.set(winner.name, {values: TrainView.valuesOf(this.form.hyperparameters),
        context: TrainView.tuneContextOf(this.form.table, selection), isFound: false});
      if (outcome.stopped === 'cancelled')
        grok.shell.warning('Search cancelled; the best so far is trained.');
      else
        grok.shell.info(`Optimal settings for ${chosen.method} found.`);
      await this.startTraining(false, TrainView.searchWinner(selection, winner, chosen.hyperparameters,
        record, async () => ({request: plan.request, holdOut, fingerprint})));
    } catch (e) {
      reportError(e);
    } finally {
      this.searchMode = null;
      this.unlockForm();
      this.activeTrainings--;
      if (!this.isTraining)
        ui.empty(this.resultsStatus);
      this.updateControls();
    }
  }

  /** Records each found model of [finalists] as a completed run of [selection] (Auto-tuned), the winner last so it is
   * the newest **Training runs** row and the current model; sets the form to the winner's method, settings and the
   * missing values the search ran on, each found method's settings reading Auto-tuned; keeps the winner's model and
   * the others' that fit; lists them in **Compared models** in place of the rows of the last Find on the same data,
   * and with two found models or more in **Best model search**, and keeps the search for that data; then shows the
   * winner with a balloon of its value. No found model: the first failure is reported and the last search's rows and
   * results stay, as after a cancel. */
  private async showFinalists(selection: TrainingSelection, search: SearchResult, finalists: Finalists,
    {fingerprint, sourceVersions, runs, checkNumber}: {fingerprint: DatasetFingerprint; sourceVersions: number[];
      runs: SessionRun[]; checkNumber: number}): Promise<void> {
    const {plan, outcome, leaders} = search;
    const {trained, failed} = finalists;
    TrainView.releaseOnMemoryError(failed.some((f) => isMemoryError(f.error)));
    if (trained.length === 0) {
      this.showBefore();
      reportError(failed[0]?.error ?? new ForgeError('No model was trained.'));
      return;
    }
    const table = this.form.table;
    const datasetName = table.name;
    const recorded: {finalist: Finalist; run: SessionRun; runId: string}[] = [];
    for (const finalist of [...trained].reverse()) {
      const chosen: TrainingSelection = {...selection, engine: finalist.engine,
        hyperparameters: {...finalist.leader.hyperparameters}};
      const record = trainingRunOf({request: finalist.request, datasetName, fingerprint, status: 'completed',
        source: 'ui', startedOn: new Date(finalist.startedOn).toISOString(), durationMs: 0});
      const {runId, run} = await this.completeRun(chosen, record, finalist.result, finalist.durationMs, 'Auto-tuned',
        runs, finalist.request, false);
      if (run !== undefined)
        recorded.unshift({finalist, run, runId});
    }
    const [winner] = recorded;
    if (winner === undefined || checkNumber !== this.checkNumber) {
      this.pruneValidations();
      return;
    }
    this.modelCards.clearFound();
    this.setWinner(winner.finalist.engine, winner.finalist.leader.hyperparameters);
    this.form.preparation.restoreMissingValues(selectedMissingValues(selection));
    const context = TrainView.tuneContextOf(this.form.table, selection);
    for (const {finalist} of recorded) {
      this.lastTuned.set(finalist.engine.name, {values: TrainView.inputValuesOf(finalist.engine,
        finalist.leader.hyperparameters), context, isFound: true});
    }
    const trainingOf = ({finalist, run, runId}: typeof winner): Training => ({result: finalist.result,
      request: finalist.request, runId, engine: finalist.engine, table, columns: [...selection.features,
        selection.target], datasetName, fingerprint, isSaved: false, run, sourceVersions});
    const training = trainingOf(winner);
    const dataKey = TrainView.searchDataKey(selection);
    this.dataKey = dataKey;
    this.foundSearches.set(dataKey, {
      plan: {candidates: plan.candidates, metric: plan.metric, validation: plan.request.validation,
        ...(plan.strategy === undefined ? {} : {strategy: plan.strategy})},
      outcome, leaders,
      failed: failed.map((f) => ({method: f.leader.method, message: errorMessage(f.error)})),
      meanErrors: finalists.meanErrors,
      models: recorded.map(({finalist, run, runId}, i) => ({run, runId, leader: finalist.leader,
        color: DG.Color.getCategoricalColor(i), chart: finalist.chart,
        ...(finalist.se === undefined ? {} : {se: finalist.se})}))});
    this.foundShown = winner.run;
    this.modelCards.showFound(recorded.map((r) => r.run), dataKey);
    this.keepTraining(winner.run, training, winner.finalist.durationMs);
    const shared = requestColumns(winner.finalist.request);
    for (const other of recorded.slice(1)) {
      this.keepTraining(other.run, trainingOf(other), other.finalist.durationMs,
        {evicts: false, sharedColumns: shared});
    }
    this.modelCards.setCurrent(winner.run);
    this.pruneValidations();
    this.runsPanel.setCurrent(winner.run);
    this.lastTraining = training;
    this.isTrained = true;
    this.isFailed = false;
    this.recut();
    const value = winner.run.metrics?.validation[plan.metric];
    const quality = RunInfo.qualityOfRun(winner.run);
    grok.shell.info(`Best model: ${winner.finalist.engine.name}` +
      `${value === undefined ? '' : ` (${METRIC_LABELS[plan.metric]} ${value.toFixed(3)})`}` +
      `${quality === undefined ? '' : `: ${QUALITY_LABELS[quality.state]}`}.`);
  }

  /** The comparison follows the checks of **Compared models**: with two shown rows checked or more it is built again
   * while shown, or, after the user's own change ([isUserChange]), shown; with fewer it leaves for the current model
   * ({@link showBefore}). */
  private syncComparison(isUserChange = false): void {
    if (this.modelCards.checked.length < 2) {
      if (this.leaveComparison())
        this.showBefore();
    } else if (isUserChange || this.comparing !== undefined)
      this.showComparison();
  }

  /** Shows the comparison anew while comparing. */
  private refreshComparison(): void {
    if (this.comparing !== undefined)
      this.showComparison();
  }

  /** The checked rows of **Compared models** compared on the main area, in their order, by Rank by: the chart, the
   * metrics grid and the insights, from their runs and kept validations; nothing with fewer than two. */
  private showComparison(): void {
    const runs = this.modelCards.checked;
    const metric = this.modelCards.rankMetric;
    if (runs.length < 2 || metric === undefined)
      return;
    this.comparing?.detach();
    const pane = new ComparisonPane(runs.map((run) => ({run, name: this.modelCards.nameOf(run),
      validation: this.validations.get(run)})), metric,
    (run) => this.restoreRun(run), (m) => this.modelCards.setRankBy(m));
    this.comparing = pane;
    this.modelCards.setComparing({count: runs.length, verdict: pane.verdict()});
    this.shownModel = undefined;
    this.foundShown = undefined;
    this.resultsPane.showComparison(pane.content);
    this.results.removeAttribute(SHOWN_RUN);
    this.results.setAttribute(COMPARING, String(runs.length));
    this.panes.refresh();
  }

  /** The comparison shown, for tests; undefined while the results show one model. */
  get comparison(): ComparisonPane | undefined {
    return this.comparing;
  }

  /** Ends the comparison, when one is shown: its frames and subscriptions released, the heading back to the current
   * model; whether one was. The caller shows what comes next. */
  private leaveComparison(): boolean {
    const pane = this.comparing;
    if (pane === undefined)
      return false;
    this.comparing = undefined;
    pane.detach();
    this.modelCards.setComparing(null);
    this.results.removeAttribute(COMPARING);
    return true;
  }

  /** After a cancelled Find: the last training again, at the form's cut, or the hint. */
  private showBefore(): void {
    if (this.lastTraining === undefined)
      this.idleHint();
    else
      this.recut();
  }

  /** Forgets every Find of the form: a Table change or the view's close (their rows went with `modelCards.clear()`). */
  private forgetFound(): void {
    this.foundSearches.clear();
    this.dataKey = undefined;
    this.foundShown = undefined;
    this.modelCards.setSearchKey(undefined);
    this.panes.refresh();
  }

  /** On a change of the form's data the found rows and Best model search follow it; back on data with a kept search
   * under Auto, its winner is restored while it still has a row. */
  private followSearchedData(): void {
    if (this.foundSearches.size === 0)
      return;
    const selection = this.selection();
    const key = selection === null ? undefined : TrainView.searchDataKey(selection);
    if (key === this.dataKey)
      return;
    this.dataKey = key;
    this.foundShown = undefined;
    this.modelCards.setSearchKey(key);
    this.panes.refresh();
    const winner = this.foundSearch?.models[0]?.run;
    if (winner === undefined || !this.isAutoMethod || !this.modelCards.rowRuns.includes(winner))
      return;
    // After the input's change event: setting an input while it fires throws on the platform.
    queueMicrotask(() => {
      if (this.dataKey === key && this.isAutoMethod && this.locked === null)
        this.restoreRun(winner);
    });
  }

  /** The found model of [run] in the Find of the form's data; undefined for another run. */
  private foundModelOf(run: SessionRun): FoundModel | undefined {
    return this.foundSearch?.models.find((m) => m.run === run);
  }

  /** The phase of the Find best model running: its search, or the found models' training; undefined without one. */
  get findPhase(): FindProgress['phase'] | undefined {
    return this.findProgress?.phase;
  }

  /** The data a tune of [target] with [task] and [features] on [table] ran on, which its values read Auto-tuned on. */
  private static tuneContextOf(table: DG.DataFrame, selection: Pick<TrainingSelection, 'target' | 'task' | 'features'>):
    TuneContext {
    return {table, target: selection.target.name, task: selectedTask(selection),
      features: selection.features.map((c) => c.name)};
  }

  /** The data of [form]: its table, target, task and features; undefined without a target. */
  private static contextOf(form: TrainForm): TuneContext | undefined {
    const target = form.target.value;
    return target === null ? undefined :
      TrainView.tuneContextOf(form.table, {target, task: form.task.task, features: form.features.value});
  }

  /** The selection a search of [mode] runs on: Find best model's with its missing values ({@link searchMissingValues});
   * null without a target. */
  private searchSelection(mode: SearchMode): TrainingSelection | null {
    const base = this.selection();
    return base === null || mode === 'tune' ? base : {...base, missingValues: TrainView.searchMissingValues(base)};
  }

  /** The key of the kept search of [mode]: Tune's per method. */
  private searchKey(mode: SearchMode): string {
    return mode === 'tune' ? `tune ${this.engine.name}` : 'best';
  }

  /** What a search of [mode] on [selection] as [choice] asks continues only while it stays the same: the target, the
   * features, the preparation (the threshold too, which the trials score with: {@link requestFingerprint}), the missing
   * values, the validation and its seed, the metric, the strategy and the methods (Find best model), the space and the
   * values of the settings not tuned (Tune). The limit is not part of it: a continuation adds it. */
  private searchInputs(mode: SearchMode, selection: TrainingSelection, choice: SearchChoice): string {
    const {target, features, hyperparameters, steps, validation, seed} = selection;
    const tuned = this.form.tune.tunedNames;
    const fixed = mode === 'tune' ? Object.entries(hyperparameters).filter(([name]) => !tuned.has(name)) : [];
    return JSON.stringify([target.name, selectedTask(selection), features.map((c) => c.name), steps,
      selectedMissingValues(selection), validation, seed, choice.metric ?? null, choice.strategy ?? null,
      choice.methods ?? [], choice.space ?? null, fixed]);
  }

  /** The kept search of [mode] when [selection] and [choice] ask what it ran on ({@link searchInputs}). */
  private keptSearch(mode: SearchMode, selection: TrainingSelection, choice: SearchChoice): SearchState | undefined {
    const kept = this.searches.get(this.searchKey(mode));
    return kept !== undefined && kept.inputs === this.searchInputs(mode, selection, choice) ? kept.state : undefined;
  }

  /** The tooltip of **Tune** ([mode] `tune`) or **Find**: the trials so far of the search it would continue, else
   * what it does. */
  private searchTooltip(mode: SearchMode): string {
    const selection = this.searches.size === 0 ? null : this.searchSelection(mode);
    const kept = selection === null ? undefined :
      this.keptSearch(mode, selection, mode === 'tune' ? this.form.tune.choice() : this.form.find.choice());
    return kept !== undefined ? `${CONTINUE_TOOLTIP}: ${kept.outcome.trials.length} trials so far` :
      mode === 'tune' ? TUNE_TOOLTIP : FIND_TOOLTIP;
  }

  /** The browser methods of the last check named in [names], cheapest first. */
  private candidateEngines(names: string[]): Engine[] {
    return searchableEngines(this.check?.engines ?? [], this.engines).filter((e) => names.includes(e.name));
  }

  /** The data a Find best model of [selection] searches, which its found models stay relevant to: the target, the
   * set of features, the preparation but the cut (Predict probability and the threshold re-cut a model), the missing
   * values as Find takes them, the validation and its seed; not the method or its settings. */
  private static searchDataKey(selection: TrainingSelection): string {
    const {target, features, steps, validation, seed} = selection;
    return JSON.stringify([target.name, selectedTask(selection), features.map((c) => c.name).sort(),
      {...steps, predictProbability: undefined, threshold: undefined, thresholdMetric: undefined},
      TrainView.searchMissingValues(selection), validation, seed]);
  }

  /** Find best model's missing values: imputed when the form imputes, else skipped; never kept, as every method
   * gets the same folds. */
  private static searchMissingValues(selection: TrainingSelection): MissingValuesSettings {
    const chosen = selectedMissingValues(selection);
    return chosen.mode === 'impute' ? chosen : {mode: 'skip'};
  }

  /** Every input of the form: the data, the preparation, the validation, the method, its settings and the Find best
   * model block. */
  private formInputs(): DG.InputBase[] {
    const {tableInput, target, task, features, preparation, output, validation, method, hyperparameters, find} =
      this.form;
    return [tableInput, target, task.input, features, ...preparation.inputs, ...output.inputs, ...validation.inputs,
      method, ...hyperparameters.values(), ...find.inputs];
  }

  /** Disables every input of the form, Settings and the controls of Search options, keeping each input's own enabled
   * state for {@link unlockForm}. Locks never nest: both callers start only while nothing trains. */
  private lockForm(): void {
    const locked = new Map<DG.InputBase, boolean>();
    for (const input of this.formInputs()) {
      locked.set(input, input.enabled);
      input.enabled = false;
    }
    this.locked = locked;
    this.form.tune.setLocked(true);
    this.form.find.setLocked(true);
  }

  /** Gives each input of the form its enabled state back, the method's settings by their rules. */
  private unlockForm(): void {
    const locked = this.locked;
    this.locked = null;
    for (const [input, enabled] of locked ?? [])
      input.enabled = enabled;
    this.form.tune.setLocked(false);
    this.form.find.setLocked(false);
    this.applyRules(this.form);
  }

  /** Sets **Method** to [engine] with [hyperparameters], without a check: the search's winner is trained next. The
   * form's inputs it re-sets fire nothing, as an equal value is never set; {@link startSearch} then gives **Missing
   * values** the search's. */
  private setWinner(engine: Engine, hyperparameters: Hyperparameters): void {
    this.setMethod(engine, hyperparameters);
    this.isSettingMethod = true;
    try {
      if (!this.form.method.items.includes(engine.name))
        this.form.method.items = [...this.form.method.items, engine.name];
      this.form.method.value = engine.name;
    } finally {
      this.isSettingMethod = false;
    }
    this.showActions();
  }

  /** Sets **Method** to [engine] with [hyperparameters] in Manual. */
  private setMethod(engine: Engine, hyperparameters: Hyperparameters): void {
    this.hyperparameterValues.set(engine.name, {...hyperparameters});
    this.userChoice = engine.name;
    this.engine = engine;
    this.fillMethod(this.form);
    this.form.tune.setManual();
  }

  /** The Results hint while nothing is shown ({@link idleText}), not shown again while it is; it then follows the
   * method and its Settings as the heading does ({@link updateControls}). */
  private idleHint(): void {
    const text = this.idleText();
    if (text === this.idleHintText)
      return;
    this.showHint(text);
    this.idleHintText = text;
  }

  /** Shows the idle hint again when it is shown and its text changed; whether it did. */
  private refreshIdleHint(): boolean {
    if (this.idleHintText === null || this.idleHintText === this.idleText())
      return false;
    this.idleHint();
    return true;
  }

  /** Click Find under Auto, or, on data whose Find results are kept, `SEARCH_AGAIN`, after `SEARCHED_FOUND`
   * while Compared models lists found rows; Click Tune in Auto-tune, Click Train for a method known not to retrain
   * live (the {@link action}), else the choice of the target and the features. */
  private idleText(): string {
    const action = this.action();
    if (action === 'best' && this.isSearched())
      return this.modelCards.found.length > 0 ? `${SEARCHED_FOUND} ${SEARCH_AGAIN}` : SEARCH_AGAIN;
    return action === 'best' ? AUTO_HINT : action === 'tune' ? tuneHint(this.engine.name) :
      action === 'train' ? this.notInteractiveHint() : RESULTS_HINT;
  }

  /** A Find's results are kept for the form's data ({@link foundSearches}). */
  private isSearched(): boolean {
    return this.dataKey !== undefined && this.foundSearches.has(this.dataKey);
  }

  /** Shows in the heading what is not trained yet: under Auto `Best method` not searched, or searched on data whose
   * Find results are kept, in Auto-tune the method not tuned, else the method not trained; the same while a
   * training runs, and while a search and its winner's training run, whatever the winner set in the form. */
  private showNotTrained(): void {
    const mode = this.searchMode ?? this.action();
    if (mode === 'best')
      this.modelCards.setNotTrained(BEST_METHOD, this.isSearched() ? SEARCHED : NOT_SEARCHED);
    else if (mode === 'tune')
      this.modelCards.setNotTrained(this.engine.name, NOT_TUNED);
    else
      this.modelCards.setNotTrained(this.engine.name);
  }

  private notInteractiveHint(): string {
    const target = this.form.target.value;
    const classes = target?.isCategorical ? distinctValues(target) : 0;
    if (target !== null && classes > MAX_LIVE_CLASSES) {
      return `'${target.name}' has ${classes} classes, so the model does not retrain on every ` +
        'change. Click Train.';
    }
    const rows = target?.length ?? this.form.table.rowCount;
    return `${this.engine.name} takes a while on ${rows} rows, so it does not retrain on every change. Click Train.`;
  }

  private showHint(text: string): void {
    this.leaveComparison();
    this.idleHintText = null;
    this.shownKey = undefined;
    this.showNotTrained();
    this.shownModel = undefined;
    this.foundShown = undefined;
    this.resultsPane.showHint(text);
    this.results.removeAttribute(SHOWN_RUN);
  }

  /** The loader next to the Performance header, or alone under the heading; the previous results stay for a live
   * training. */
  private showTraining(isLive: boolean): void {
    const wasComparing = this.leaveComparison();
    ui.empty(this.resultsStatus);
    this.resultsStatus.append(ui.loader());
    if (!isLive || wasComparing)
      this.showHint('');
  }

  /** Shows the last training with the current **Predict probability** and **Classification threshold**, without
   * retraining; Save writes it so. A threshold not edited by hand becomes the chosen metric's best on this result. */
  private recut(): void {
    const training = this.lastTraining;
    if (training === undefined)
      return;
    const {output} = this.form;
    output.threshold.validate();
    if (output.thresholdProblem !== null) {
      this.showHint(FIX_SETTINGS);
      return;
    }
    const steps = this.steps();
    training.result = recutResult(training.result, steps);
    const {binaryClassificationThreshold, thresholdMetric} = training.result.options;
    if (binaryClassificationThreshold !== undefined && thresholdMetric !== undefined)
      output.setThreshold(binaryClassificationThreshold, thresholdMetric);
    const {run} = training;
    const found = run !== undefined && this.foundModelOf(run) !== undefined &&
      SearchResults.isRecordedCut(run, steps) ? run : undefined;
    // A found model trained again shows the numbers Find recorded, whatever the method gives the second time.
    if (found?.metrics !== undefined)
      training.result = {...training.result, metrics: found.metrics};
    this.foundShown = found;
    this.updateControls();
    this.showResults(training);
  }

  /** Shows [training] in **Results**: its metrics (in the grid it already holds while the metric rows stay), the
   * insights and the viewers over the rows it was trained on. */
  private showResults({result, request, engine, table, runId, fingerprint, run}: Training): void {
    this.leaveComparison();
    this.idleHintText = null;
    this.shownKey = this.formKey();
    this.modelCards.setNotTrained(null);
    const summary = {metrics: result.metrics, rowCount: result.rowCount, splitting: result.splitting, seed: result.seed,
      skippedRows: result.options.missingValues?.skippedRows ?? 0,
      keepsMissingValues: result.options.missingValues?.mode === 'keep' && featuresHadGaps(fingerprint),
      search: result.search, method: engine.name, threshold: result.options.binaryClassificationThreshold,
      thresholdMetric: result.options.thresholdMetric, predictProbability: predictsProbability(result.options),
      quality: runQualityOf(result.metrics, result.search)};
    if (run !== undefined)
      this.modelCards.setShownQuality(run, summary.quality);
    const positiveClass = result.metrics.positiveClass;
    this.results.setAttribute(SHOWN_RUN, runId);
    this.showing++;
    this.publishState(this.problem());
    this.resultsPane.show({engine, table, columns: request.prepared.columns, target: request.prepared.target,
      prediction: trainPredictionOf(result), curves: result.curves,
      keptRows: request.keptRows, positiveClass, threshold: result.options.binaryClassificationThreshold,
      blob: result.blob, summary, rows: 'training'}).then((isShown) => {
      if (!isShown)
        return;
      this.shownModel = {method: engine.name, run};
      this.panes.refresh();
    }).catch((e) => reportError(e)).finally(() => {
      this.showing--;
      this.publishState(this.problem());
    });
  }

  /** Empties **Target** and unchecks the **Features** that [table] no longer has; each change is checked as any. */
  private static dropRemovedColumns(table: DG.DataFrame, target: DG.InputBase<DG.Column | null>,
    features: DG.InputBase<DG.Column[]>): void {
    const isGone = (c: DG.Column) => table.col(c.name) === null;
    const chosen = target.value;
    if (chosen !== null && isGone(chosen))
      target.value = null;
    const kept = features.value.filter((c) => !isGone(c));
    if (kept.length < features.value.length)
      features.value = kept;
  }

  /** The inputs of [selection] that a **Training runs** row keeps and a restore sets again. */
  private static runInputsOf(selection: TrainingSelection): RunInputs {
    const {engine, target, features, hyperparameters, steps, validation, seed} = selection;
    const task = selectedTask(selection);
    return {engine, targetName: target.name, task, featureNames: features.map((c) => c.name), hyperparameters,
      missingValues: selectedMissingValues(selection), steps,
      twoClasses: classesOfTask(target, task).length === 2, validation, seed};
  }

  /** The device memory the browser reports, in GiB; undefined where it reports none. */
  private static deviceMemory(): number | undefined {
    const memory: unknown = Reflect.get(navigator, 'deviceMemory');
    return typeof memory === 'number' ? memory : undefined;
  }

  /** Whether a column [training] learned from changed since its data was prepared. */
  private static isSourceEdited({columns, sourceVersions}: Training): boolean {
    return columns.some((column, i) => column.version !== sourceVersions[i]);
  }

  /** After a failed training, or a search that failed or had a failed trial: when [isMemoryFailure] (the browser ran
   * out of memory), releases the kept models no card protects, with a one-time warning when there were any. */
  private static releaseOnMemoryError(isMemoryFailure: boolean): void {
    if (isMemoryFailure && TrainView.keptModels.releaseUnprotected() > 0)
      grok.shell.warning(MEMORY_RELEASED, {oneTimeKey: 'forge-kept-released'});
  }

  private static valuesOf(inputs: ReadonlyMap<string, DG.InputBase>): Hyperparameters {
    const values: Hyperparameters = {};
    for (const [name, input] of inputs) {
      const value: unknown = input.value;
      if (typeof value === 'number' || typeof value === 'string' || typeof value === 'boolean')
        values[name] = value;
    }
    return values;
  }

  /** The values [engine]'s visible settings take with [hyperparameters] over its defaults, as its inputs hold them. */
  private static inputValuesOf(engine: Engine, hyperparameters: Hyperparameters): Hyperparameters {
    const all = {...defaultHyperparameters(engine), ...hyperparameters};
    const values: Hyperparameters = {};
    for (const p of visibleHyperparametersOf(engine)) {
      const value = all[p.name];
      if (value !== undefined)
        values[p.name] = value;
    }
    return values;
  }

  private static defaultModelName(result: TrainingResult): string {
    const features = result.features.columns.map((c) => c.name).join(', ');
    const shortened = features.length > NAME_FEATURES_LENGTH ? `${features.substring(0, NAME_FEATURES_LENGTH)}...` :
      features;
    return `Predict ${result.target.name} by ${shortened}`;
  }

  /** The check's own problems: the data and the method, not the settings the user can fix in an input. */
  private static dataProblems({problems}: SelectionCheck): string[] {
    return problemMessages(problems);
  }

  private static messageOf(messages: string[] | undefined): string | null {
    return messages?.length ? messages.join(' ') : null;
  }
}
