import * as DG from 'datagrok-api/dg';
import {textColumn} from '../columns';
import {Engine, Hyperparameters, visibleValuesOf} from '../engines/engine';
import {ModelTask, TrainingRunStatus} from '../generated/db';
import {METRIC_IDS, METRIC_LABELS, MetricId, MetricValues} from '../metrics/metrics';
import {MissingValuesSettings} from '../preparation/missing-values';
import {PreparationSteps} from '../preparation/pipeline';
import {ValidationSettings} from '../training/k-fold';
import {SEARCH_CAPTIONS, SearchRecord} from '../training/search';
import {MetricsRecord} from '../training/train-model';
import {GridTooltips, numberColumn, pickableGrid} from './data-grid';
import {tinyValueText} from './metrics-table';
import {termTooltip} from './term-tooltip';
import {TuneStatus} from './tune-settings';

const CANCELLED_TOOLTIP = 'Stopped from the task bar.';
const MAX_RUN_ROWS = 10;

/** One recorded training of a Train view, with what it was trained on. */
export interface SessionRun {
  /** 1 for the first recorded training of the view's table. */
  number: number;
  status: TrainingRunStatus;
  engine: Engine;
  targetName: string;
  task: ModelTask;
  featureNames: string[];
  hyperparameters: Hyperparameters;
  missingValues: MissingValuesSettings;
  steps: PreparationSteps;
  /** The target has exactly two classes. */
  twoClasses: boolean;
  /** The features had missing values. */
  featureGaps: boolean;
  /** The record's training rows; 0 when nothing was recorded. */
  rowCount: number;
  validation: ValidationSettings;
  /** The split seed. */
  seed: number;
  metrics?: MetricsRecord;
  /** The validation metrics of each fold (one for a hold out): the standard error of the cautious Score. In memory
   * only. */
  foldMetrics?: MetricValues[];
  error?: string;
  /** The search that chose the method and settings. */
  search?: SearchRecord;
  /** Default, Customized or Auto-tuned, as the settings read when the training started. */
  settingsStatus: TuneStatus;
}

/** What a run trained on: the inputs a restore sets again. */
export type RunInputs = Pick<SessionRun, 'engine' | 'targetName' | 'task' | 'featureNames' | 'hyperparameters' |
  'missingValues' | 'steps' | 'twoClasses' | 'validation' | 'seed'>;

/** Whether [a] and [b] train the same model: every input but Predict probability, the threshold and its metric, which
 * only re-cut a result. */
export function isSameInputs(a: RunInputs, b: RunInputs): boolean {
  return inputsKey(a) === inputsKey(b);
}

function inputsKey(x: RunInputs): string {
  return JSON.stringify([x.engine.name, x.targetName, x.task, x.featureNames, x.hyperparameters, x.missingValues,
    {...x.steps, predictProbability: undefined, threshold: undefined, thresholdMetric: undefined}, x.validation,
    x.seed]);
}

/** The model key of each run compared so far: a run never changes after it is recorded. */
const modelKeys = new WeakMap<SessionRun, string>();

/** Whether [a] and [b] are the same model: the same inputs ({@link isSameInputs}) and the same search hold out, so a
 * search's winner and a training of its inputs on all rows are two models. */
export function isSameModel(a: SessionRun, b: SessionRun): boolean {
  return modelKeyOf(a) === modelKeyOf(b);
}

function modelKeyOf(run: SessionRun): string {
  let key = modelKeys.get(run);
  if (key === undefined) {
    key = JSON.stringify([inputsKey(run), run.search === undefined, run.search?.holdOut ?? null]);
    modelKeys.set(run, key);
  }
  return key;
}

/** The runs of a Train view as a frame for the **Training runs** pane, newest first, the newest current; a click on a
 * row of a {@link grid} hands its run to [onRestore]. */
export class RunsPanel {
  /** The runs' frame; null while there is no run. */
  frame: DG.DataFrame | null = null;
  private runs: SessionRun[] = [];
  private tooltips: GridTooltips = {};

  constructor(private readonly onRestore: (run: SessionRun) => void) {}

  /** Takes [list], newest first, the first one current. */
  update(list: SessionRun[]): void {
    const runs = [...list];
    this.runs = runs;
    this.frame = null;
    this.tooltips = {};
    if (runs.length === 0)
      return;
    const metricIds = METRIC_IDS.filter((id) => runs.some((run) => run.metrics?.validation[id] !== undefined));
    const frame = DG.DataFrame.fromColumns([
      DG.Column.fromList(DG.COLUMN_TYPE.INT, '#', runs.map((run) => run.number)),
      textColumn('Method', runs.map((run) => run.engine.name)),
      textColumn('Target', runs.map((run) => run.targetName)),
      DG.Column.fromList(DG.COLUMN_TYPE.INT, 'Features', runs.map((run) => run.featureNames.length)),
      textColumn('Preparation', runs.map((run) => RunsPanel.preparationItems(run).join(', '))),
      DG.Column.fromList(DG.COLUMN_TYPE.INT, 'Rows', runs.map((run) => run.rowCount)),
      textColumn('Status', runs.map((run) => run.status)),
      DG.Column.fromList(DG.COLUMN_TYPE.INT, 'Split seed',
        runs.map((run) => run.validation.shuffle ? run.seed : null)),
      ...metricIds.map((id) => numberColumn(RunsPanel.metricColumn(id),
        runs.map((run) => run.metrics?.validation[id] ?? null))),
    ]);
    const cells: {[column: string]: (row: number) => string} = {
      'Method': (row) => [...RunsPanel.searchLines(runs[row].search),
        ...Object.entries(visibleValuesOf(runs[row].engine, runs[row].hyperparameters))
          .map(([name, value]) => `${name}: ${value}`)].join('\n'),
      'Features': (row) => runs[row].featureNames.join('\n'),
      'Status': (row) => runs[row].status === 'failed' ? runs[row].error ?? '' :
        runs[row].status === 'cancelled' ? CANCELLED_TOOLTIP : '',
    };
    for (const id of metricIds)
      cells[RunsPanel.metricColumn(id)] = (row) => RunsPanel.metricTooltip(runs[row].metrics, id);
    frame.currentRowIdx = 0;
    this.frame = frame;
    this.tooltips = {headers: RunsPanel.headers(metricIds), cells};
  }

  private static headers(metricIds: MetricId[]): {[column: string]: string | (() => HTMLElement)} {
    const headers: {[column: string]: string | (() => HTMLElement)} = {
      '#': 'The order of the trainings of this view.',
      'Method': 'The method and, in the cell\'s tooltip, its settings.',
      'Target': 'The column the model learned to predict.',
      'Features': 'How many columns the model learned from; hover for their names.',
      'Preparation': 'The preparation steps of the training.',
      'Rows': 'Rows the model learned from.',
      'Status': 'completed, failed or cancelled.',
      'Split seed': () => termTooltip('splitSeed'),
    };
    for (const id of metricIds)
      headers[RunsPanel.metricColumn(id)] = () => termTooltip(id);
    return headers;
  }

  /** A new grid over {@link frame} with the tooltips, as tall as up to 10 rows; a click on a row, the current one too,
   * restores its run (keys and code that move the current row restore nothing); a header click changes no current
   * object; null while there is no run. */
  grid(): DG.Grid | null {
    const {frame, runs} = this;
    if (frame === null)
      return null;
    return pickableGrid(frame, this.tooltips, (row) => {
      if (row !== null && row >= 0)
        this.onRestore(runs[row]);
    }, {maxRows: MAX_RUN_ROWS});
  }

  /** Makes the row of [run] current, restoring nothing. */
  setCurrent(run: SessionRun): void {
    const row = this.runs.indexOf(run);
    if (row >= 0 && this.frame !== null)
      this.frame.currentRowIdx = row;
  }

  /** `keep missing values` (only when the features had gaps) or `impute (<neighbors> neighbors, <distance>)`,
   * `one-hot`, `skip unique categories`, `probability (threshold <t>, best <metric>)` (without the metric for a
   * threshold set by hand, `probability` for more than two classes): the steps the training used, as the Preparation
   * cell lists them; empty for none. */
  static preparationItems(run: SessionRun): string[] {
    const {steps} = run;
    const best = steps.thresholdMetric === undefined || run.status !== 'completed' ? '' :
      `, best ${METRIC_LABELS[steps.thresholdMetric]}`;
    return [
      ...RunsPanel.missingValuesText(run),
      ...(steps.oneHot ? ['one-hot'] : []),
      ...(steps.skipUniqueCategories ? ['skip unique categories'] : []),
      ...(steps.predictProbability ? [run.twoClasses ? `probability (threshold ${steps.threshold}${best})` :
        'probability'] : []),
    ];
  }

  private static missingValuesText({missingValues: {mode, impute}, featureGaps}: SessionRun): string[] {
    if (mode === 'keep')
      return featureGaps ? ['keep missing values'] : [];
    if (mode !== 'impute')
      return [];
    return [impute === undefined ? 'impute' : `impute (${impute.neighbors} neighbors, ${impute.distance})`];
  }

  /** `Found by <mode>: <n> trials` for a run a search chose; empty for another. */
  static searchLines(search: SearchRecord | undefined): string[] {
    return search === undefined ? [] : [`Found by ${SEARCH_CAPTIONS[search.mode]}: ${search.trials} trials`];
  }

  private static metricColumn(id: MetricId): string {
    return `${METRIC_LABELS[id]} (validation)`;
  }

  private static metricTooltip(metrics: MetricsRecord | undefined, id: MetricId): string {
    const value = metrics?.train[id];
    return `Train ${value === undefined ? '-' : tinyValueText(value) ?? value.toFixed(3)}`;
  }
}
