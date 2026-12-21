import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import * as rxjs from 'rxjs';
import {intColumn, textColumn} from '../columns';
import {METRIC_LABELS} from '../metrics/metrics';
import {cellLabelOf, recCurves} from '../metrics/search-charts';
import {PreparationSteps} from '../preparation/pipeline';
import {FinalistChart} from '../training/finalists';
import {ValidationSettings} from '../training/k-fold';
import {candidateOutcomes, CandidateRecord, Leader, SearchCandidate, SearchOutcome, SearchPlan}
  from '../training/search';
import {cssColor, GridTooltips, numberColumn, pickableGrid} from './data-grid';
import {AT_TOLERANCE, ChartCurve, CurvesChart, followHover, heatMapFrame, HoverLink, MEAN_MODEL, METHOD, RECALL,
  narrowHeader, TOLERANCE, WITHIN} from './model-charts';
import {FPR} from './results-viewers';
import {SessionRun} from './runs-panel';
import {TermKey, termTooltip} from './term-tooltip';

const TRIALS = 'Trials';
const NO_SETTINGS = 'No settings to tune';
/** The height of a curves plot in the pane. */
const PLOT_HEIGHT = 300;
export const LEADERBOARD = 'Leaderboard';

/** A found model: its recorded run and id, the search's leader of its method, its colour and its chart data, both fixed
 * at Find. */
export interface FoundModel { run: SessionRun; runId: string; leader: Leader; color: number; chart: FinalistChart;
  /** The standard error of the search metric over the found model's folds. */
  se?: number }

/** What Best model search reads of a Find's plan: its candidates, metric and strategy, and the validation. Not its
 * request: the kept searches of other data would hold its prepared columns. */
export type FoundPlan = Pick<SearchPlan, 'candidates' | 'metric' | 'strategy'> & {validation: ValidationSettings};

/** A Find best model: its plan without the request, its outcome, its leaders, the found models best first (the winner
 * first), the leaders whose training failed with their message, and the mean model's sorted validation errors of a
 * regression. */
export interface FoundSearch {
  plan: FoundPlan;
  outcome: SearchOutcome;
  leaders: Leader[];
  models: FoundModel[];
  failed: {method: string; message: string}[];
  meanErrors?: Float64Array;
}

/** A row of the Leaderboard: a found model, a leader whose training failed, or a method without a completed trial. */
interface BoardRow { method: string; model?: FoundModel; failure?: string; record?: CandidateRecord; trials: number }

/** The chart of a search: REC curves for a regression, the metric by class as a heat map for more than two classes,
 * else ROC curves. */
type ChartKind = 'rec' | 'heat' | 'roc';

/** **Best model search** of a Find best model of two found models or more, built anew at every render from the data
 * stored at Find: the chart (**ROC curves** for two classes, **REC curves** for a regression, else
 * **<Cell metric> by class**, a heat map of the metric split by class) and the **Leaderboard**. Every value is read
 * from the found models' runs; a click on a found model's row hands its run to [onRestore]. A hover over a model in the
 * chart or a grid of this pane highlights it in all of them ({@link highlight}). */
export class SearchResults {
  readonly leaderboard: DG.Grid;
  /** The chart's scatter plot or heat map; null when no found model has chart data. */
  readonly chart: DG.Viewer | null;
  readonly chartTitle: string;
  /** The chart's host; null without a chart. */
  readonly chartRoot: HTMLElement | null;
  readonly leaderboardRoot: HTMLElement;
  private readonly boardRows: BoardRow[];
  private readonly heatRows: FoundModel[] = [];
  private curves: CurvesChart<SessionRun> | null = null;
  private currentRun: SessionRun | undefined;
  private readonly hoverLink = new HoverLink<SessionRun>(() => this.curves, (run) => {
    const {board, heat} = this.rowsOf(run);
    const rows: [DG.DataFrame, number][] = [[this.leaderboard.dataFrame, board]];
    if (this.chart instanceof DG.Grid)
      rows.push([this.chart.dataFrame, heat]);
    return rows;
  });
  private readonly subs: rxjs.Subscription[] = [];

  constructor(private readonly search: FoundSearch, current: SessionRun | undefined,
    private readonly onRestore: (run: SessionRun) => void) {
    const records = candidateOutcomes(search.plan, search.outcome);
    this.boardRows = SearchResults.boardRowsOf(search, records);
    this.leaderboard = this.leaderboardGrid(records);
    this.leaderboardRoot = ui.divV([this.leaderboard.root], 'forge-search-results');
    this.chartTitle = SearchResults.chartTitleOf(search);
    this.chart = this.buildChart();
    this.chartRoot = this.chart === null ? null : ui.divV([this.chart.root], 'forge-search-results');
    this.followHover(this.leaderboard.dataFrame, (row) => this.boardRows[row]?.model?.run);
    if (this.chart instanceof DG.Grid)
      this.followHover(this.chart.dataFrame, (row) => this.heatRows[row]?.run);
    this.setCurrent(current);
  }

  /** The found model highlighted: the chart shows only [run]'s curve, or, [isInChart] (a hover over the chart
   * itself), keeps every curve and fades the others; its rows are the grids' mouse-over rows. Undefined, or a run
   * without a curve, shows every curve in its colour and clears the rows. */
  highlight(run: SessionRun | undefined, isInChart = false): void {
    this.hoverLink.highlight(run, isInChart);
  }

  /** Whether the subscriptions are live: false after {@link detach}. */
  get isAttached(): boolean {
    return this.subs.length > 0;
  }

  /** Ends the hover, filter and click subscriptions and closes the grids and the chart; called when the pane drops
   * these results. */
  detach(): void {
    for (const sub of this.subs.splice(0))
      sub.unsubscribe();
    this.leaderboard.detach();
    (this.curves ?? this.chart)?.detach();
  }

  /** Whether [steps] cut a found [run]'s result as it was recorded: the same Predict probability and, for two classes,
   * the same threshold metric, or the same threshold set by hand. */
  static isRecordedCut(run: SessionRun,
    steps: Pick<PreparationSteps, 'predictProbability' | 'threshold' | 'thresholdMetric'>): boolean {
    const recorded = run.steps;
    if (recorded.predictProbability !== steps.predictProbability)
      return false;
    if (!steps.predictProbability || !run.twoClasses)
      return true;
    return recorded.thresholdMetric === steps.thresholdMetric &&
      (steps.thresholdMetric !== undefined || recorded.threshold === steps.threshold);
  }

  /** [run]'s rows of the Leaderboard and the heat map; -1 for a row it has not, or without a run. */
  private rowsOf(run: SessionRun | undefined): {board: number; heat: number} {
    return run === undefined ? {board: -1, heat: -1} : {board: this.boardRows.findIndex((r) => r.model?.run === run),
      heat: this.heatRows.findIndex((m) => m.run === run)};
  }

  /** The hovered run of [frame] ([runOf] its mouse-over row, undefined off the models), debounced, is highlighted. */
  private followHover(frame: DG.DataFrame, runOf: (row: number) => SessionRun | undefined): void {
    this.subs.push(followHover(frame, (row) => this.hoverLink.hover(row < 0 ? undefined : runOf(row), false)));
  }

  /** The kind of [search]'s chart: by the found models' chart data. */
  private static chartKindOf({models}: FoundSearch): ChartKind {
    return models.some((m) => m.chart.errors !== undefined) ? 'rec' :
      models.some((m) => m.chart.breakdown !== undefined) ? 'heat' : 'roc';
  }

  /** The heat map's cell metric label of [search]; `Recall (Sensitivity)`'s without a breakdown. */
  private static cellLabelOf({models}: FoundSearch): string {
    return cellLabelOf(models.find((m) => m.chart.breakdown !== undefined)?.chart.breakdown?.cellMetric ??
      'sensitivity');
  }

  /** `ROC curves` for two classes, `REC curves` for a regression, else `<Cell metric> by class`, what the heat map's
   * cells hold. */
  static chartTitleOf(search: FoundSearch): string {
    const kind = SearchResults.chartKindOf(search);
    return kind === 'rec' ? 'REC curves' : kind === 'roc' ? 'ROC curves' :
      `${SearchResults.cellLabelOf(search)} by class`;
  }

  /** The term of the chart pane's header tooltip of {@link chartTitleOf}'s chart. */
  static chartTermOf(search: FoundSearch): TermKey {
    const kind = SearchResults.chartKindOf(search);
    return kind === 'rec' ? 'recCurve' : kind === 'roc' ? 'rocCurve' : 'classHeatMap';
  }

  /** The rows of [run] current in the Leaderboard and the heat map; none for another run. */
  setCurrent(run: SessionRun | undefined): void {
    this.currentRun = run;
    const {board, heat} = this.rowsOf(run);
    this.leaderboard.dataFrame.currentRowIdx = board;
    if (this.chart instanceof DG.Grid)
      this.chart.dataFrame.currentRowIdx = heat;
  }

  /** The found models best first, the leaders whose training failed, then the methods without a completed trial
   * ([records] of the search's candidates). */
  private static boardRowsOf({leaders, models, failed}: FoundSearch, records: CandidateRecord[]): BoardRow[] {
    const trained = models.map((model): BoardRow => ({method: model.leader.method, model,
      trials: model.leader.trials}));
    const failures = failed.map(({method, message}): BoardRow => ({method, failure: `Training failed: ${message}`,
      trials: leaders.find((l) => l.method === method)?.trials ?? 0}));
    const listed = new Set([...trained, ...failures].map((r) => r.method));
    const others = records.filter((r) => !listed.has(r.method))
      .map((record): BoardRow => ({method: record.method, record, trials: record.trials}));
    return [...trained, ...failures, ...others];
  }

  private leaderboardGrid(records: CandidateRecord[]): DG.Grid {
    const {plan} = this.search;
    const {metric, candidates} = plan;
    const rows = this.boardRows;
    const isHoldOut = plan.validation.scheme === 'holdout';
    const score = `${METRIC_LABELS[metric]} (${isHoldOut ? 'hold-out' : 'CV'})`;
    const seOf = (r: BoardRow) => r.model?.se ?? null;
    const frame = DG.DataFrame.fromColumns([
      textColumn(METHOD, rows.map((r) => r.method)),
      numberColumn(score, rows.map((r) => r.model?.run.metrics?.validation[metric] ?? null)),
      numberColumn('SE', rows.map(seOf)),
      intColumn(TRIALS, rows.map((r) => r.trials)),
    ]);
    const candidateOf = (method: string) => candidates.find((c) => c.engine.name === method);
    const eliminated = (method: string): string => {
      const round = records.find((r) => r.method === method)?.eliminatedRound;
      return round === undefined ? '' : `Eliminated in round ${round + 1}`;
    };
    const shareNote = (method: string): string => {
      const k = candidates.findIndex((c) => c.engine.name === method);
      const record = records.find((r) => r.method === method);
      return record === undefined || record.outcome === 'failed' ? '' :
        this.search.outcome.resume?.exhausted[k] ? 'Its space was exhausted' : 'Its share of the limit ran out';
    };
    const trialsNote = (method: string) => plan.strategy === 'equal' ? shareNote(method) :
      (candidateOf(method)?.space ?? []).length === 0 ? NO_SETTINGS : eliminated(method);
    const tooltips: GridTooltips = {
      headers: {
        [METHOD]: `The method, ranked by ${score}, and, in the cell's tooltip, its found settings and the space ` +
          'searched.',
        [score]: () => termTooltip(metric),
        'SE': () => termTooltip('standardError'),
        [TRIALS]: () => termTooltip('trial'),
      },
      cells: {
        [METHOD]: (row) => {
          const {method, model, failure, record} = rows[row];
          const round = eliminated(method);
          const head = failure !== undefined ? [failure] : record !== undefined ? [SearchResults.reasonOf(record)] :
            model === undefined ? [] : [...Object.entries(model.leader.hyperparameters).map(([n, v]) => `${n}: ${v}`),
              ...(model.leader.note === undefined ? [] : [model.leader.note])];
          return [...head, ...(round === '' ? [] : [round]), ...SearchResults.spaceLines(candidateOf(method))]
            .join('\n');
        },
        [TRIALS]: (row) => trialsNote(rows[row].method),
      },
    };
    return this.modelsGrid(frame, tooltips, (row) => rows[row]?.model, (row) => rows[row]?.model === undefined);
  }

  /** A grid of found models in a fixed order: a row [isGreyed] in grey, and a click on a model's row restoring its run
   * (the current row stays on the shown model's). */
  private modelsGrid(frame: DG.DataFrame, tooltips: GridTooltips, modelOf: (row: number) => FoundModel | undefined,
    isGreyed: (row: number) => boolean): DG.Grid {
    const grid = pickableGrid(frame, tooltips, (row) => {
      const model = row === null ? undefined : modelOf(row);
      if (model !== undefined)
        this.onRestore(model.run);
      this.setCurrent(this.currentRun);
    }, {isFixed: true});
    grid.onCellPrepare((cell) => {
      const row = cell.isTableCell ? cell.tableRowIndex : null;
      if (row !== null && isGreyed(row))
        cell.style.textColor = cssColor('--grey-3');
    });
    return grid;
  }

  /** The chart of the found models' data ({@link chartKindOf}); null when none has chart data. */
  private buildChart(): DG.Viewer | null {
    const kind = SearchResults.chartKindOf(this.search);
    return kind === 'rec' ? this.recChart() : kind === 'heat' ? this.heatMap() :
      this.search.models.some((m) => m.chart.roc !== undefined) ? this.rocChart() : null;
  }

  /** One ROC curve per found model with one, labelled `<Method> (AUC <x>)` (the run's) by AUC descending, each in its
   * colour, with the dashed diagonal, the legend in the plot's bottom-right corner. */
  private rocChart(): DG.Viewer {
    const curves = this.search.models.flatMap((m) => m.chart.roc === undefined ? [] : [{model: m, roc: m.chart.roc,
      auc: m.run.metrics?.validation.auc}]);
    curves.sort((a, b) => (b.auc ?? -Infinity) - (a.auc ?? -Infinity));
    const labels = curves.map((c) => CurvesChart.curveLabel(c.model.leader.method, 'AUC', c.auc));
    const [rowLabels, fpr, tpr, thresholds]: [string[], number[], number[], number[]] = [[], [], [], []];
    const shown: ChartCurve<SessionRun>[] = [];
    for (const [k, c] of curves.entries()) {
      const start = rowLabels.length;
      for (let i = 0; i < c.roc.fpr.length; i++) {
        rowLabels.push(labels[k]);
        fpr.push(c.roc.fpr[i]);
        tpr.push(c.roc.tpr[i]);
        thresholds.push(c.roc.threshold[i]);
      }
      shown.push({key: c.model.run, label: labels[k], color: c.model.color, rows: [start, rowLabels.length]});
    }
    return this.curvesPlot(CurvesChart.rocFrame(rowLabels, fpr, tpr, thresholds), FPR, RECALL, shown).viewer;
  }

  /** One REC curve per found model, labelled `<Method> (MAE <x>)` (the run's) by MAE ascending, each in its colour,
   * and the mean model's in dashed grey segments, the legend in the plot's bottom-right corner; a row's tooltip lists
   * every model's share at its tolerance, `<Method> (<x>%)`. */
  private recChart(): DG.Viewer {
    const found = this.search.models.flatMap((m) => m.chart.errors === undefined ? [] :
      [{model: m, errors: m.chart.errors, mae: m.run.metrics?.validation.mae}]);
    found.sort((a, b) => (a.mae ?? Infinity) - (b.mae ?? Infinity));
    const mean = this.search.meanErrors ?? new Float64Array(0);
    const {tolerances, shares, mean: meanShares} = recCurves(found.map((f) => f.errors), mean);
    const labels = found.map((f) => CurvesChart.curveLabel(f.model.leader.method, METRIC_LABELS.mae, f.mae));
    const percent = (share: number) => (100 * share).toFixed(1);
    const atTolerance = Array.from(tolerances, (t, j) => `Within ${t.toFixed(3)}: ` + [
      ...found.map((f, k) => `${f.model.leader.method} (${percent(shares[k][j])}%)`),
      ...(mean.length === 0 ? [] : [`${MEAN_MODEL} (${percent(meanShares[j])}%)`])].join(', '));
    const n = tolerances.length;
    const frame = CurvesChart.recFrame(labels, tolerances, shares, mean.length > 0 ? meanShares : undefined,
      atTolerance);
    const chart = this.curvesPlot(frame, TOLERANCE, WITHIN, found.map((f, k) =>
      ({key: f.model.run, label: labels[k], color: f.model.color, rows: [k * n, (k + 1) * n]})));
    chart.viewer.setOptions({showTooltip: 'show custom tooltip', rowTooltip: AT_TOLERANCE, dataValues: 'Do not add'});
    return chart.viewer;
  }

  /** The {@link CurvesChart} of [frame]'s [curves], [x] against [y], its hover followed ({@link highlight}); the
   * search's winner (the Leaderboard's first row) emphasized, as in a comparison. */
  private curvesPlot(frame: DG.DataFrame, x: string, y: string, curves: ChartCurve<SessionRun>[]):
    CurvesChart<SessionRun> {
    const chart = new CurvesChart(frame, x, y, curves, (run) => this.hoverLink.hover(run, true),
      this.search.models[0]?.run);
    chart.viewer.root.classList.add('forge-search-results-plot');
    chart.viewer.root.style.height = `${PLOT_HEIGHT}px`;
    this.curves = chart;
    return chart;
  }

  /** The heat map of the search metric split by class ({@link heatMapFrame}): a row per found model in the
   * Leaderboard's order (Method, the metric), a column per class. The header tooltips say the scale. */
  private heatMap(): DG.Viewer {
    const {metric} = this.search.plan;
    const split = this.search.models.flatMap((m) => m.chart.breakdown === undefined ? [] :
      [{model: m, breakdown: m.chart.breakdown}]);
    const models = split.map((s) => s.model);
    this.heatRows.push(...models);
    const main = METRIC_LABELS[metric];
    const {frame, tooltips} = heatMapFrame(split.map((s) => ({label: s.model.leader.method,
      breakdown: s.breakdown})), {name: main, values: models.map((m) => m.run.metrics?.validation[metric] ?? null)});
    const headers = {...tooltips.headers, [METHOD]: 'The found model\'s method.',
      [main]: () => termTooltip(metric)};
    const grid = this.modelsGrid(frame, {headers, cells: tooltips.cells}, (row) => models[row], () => false);
    grid.props.frozenColumns = 2;
    narrowHeader(grid, main);
    return grid;
  }

  /** Why a method has no leader: its first error, or the budget that abandoned or never started its trials. */
  private static reasonOf(record: CandidateRecord): string {
    return record.outcome === 'failed' ? `No completed trial: ${record.note}` : record.outcome === 'abandoned' ?
      'Abandoned: the budget ran out' : 'Not started: the budget ran out';
  }

  /** `Searched: <dimension>, ...` and, when some are, `Pinned: <setting>, ...` of [candidate]; nothing without a
   * space. */
  private static spaceLines(candidate: SearchCandidate | undefined): string[] {
    const space = candidate?.space;
    if (space === undefined)
      return [];
    const searched = space.map((d) => d.type === 'categorical' ? `${d.name} (${(d.choices ?? []).join(', ')})` :
      `${d.name} ${d.low}–${d.high}`);
    const pinned = candidate?.pinned ?? [];
    return [`Searched: ${searched.length > 0 ? searched.join(', ') : 'nothing'}`,
      ...(pinned.length > 0 ? [`Pinned: ${pinned.join(', ')}`] : [])];
  }
}
