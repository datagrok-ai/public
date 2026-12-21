import {Engine} from '../engines/engine';
import {LoopProgress} from '../engines/engine-calls';
import {Curves} from '../metrics/metrics';
import {ClassBreakdown, classBreakdown, meanModelErrors, sortedAbsoluteErrors} from '../metrics/search-charts';
import {twoClasses} from '../preparation/class-column';
import {replayPostprocessing} from '../preparation/pipeline';
import {FinalistsProgress} from './find-progress';
import {foldMetricsOf, keptValidationOf} from './kept-validation';
import {compareRanked, foldScores, Leader, leaderEngine, SearchRecord, SearchResult, searchedRequest, standardError}
  from './search';
import {TrainingRequest, TrainingResult, trainModel} from './train-model';

/** What a found model's chart shows, computed once at its training: the ROC curve of its validation rows (two
 * classes), the sorted absolute errors of its validation rows (a regression), or its metric split by class. */
export interface FinalistChart { roc?: Curves['roc']; errors?: Float64Array; breakdown?: ClassBreakdown }

/** A found model: the search's leader of its method trained as the winner is, on the search rows. */
export interface Finalist {
  leader: Leader;
  engine: Engine;
  request: TrainingRequest;
  result: TrainingResult;
  startedOn: number;
  durationMs: number;
  /** The standard error of the search metric over the folds; undefined without the folds. */
  se: number | undefined;
  chart: FinalistChart;
}

/** The found models in the leaderboard's order, best first; the leaders whose training failed with their error;
 * the search record with the winner (the first found model) chosen; the mean model's sorted validation errors for a
 * regression's REC chart. */
export interface Finalists { trained: Finalist[]; failed: {leader: Leader; error: unknown}[]; record: SearchRecord;
  meanErrors?: Float64Array }

/** Trains each leader of [search] in its order ({@link isRankedBefore}) as the search's winner is trained (its
 * method and settings on the search rows, the hold out measured as Test), reporting the order and each one's share
 * done to [progress]. A failed training is kept with its error and the others go on; a cancel stops them all
 * (rethrown). Then the found models are ordered by their own validation value of the search's metric at three
 * decimals (ties by the method's name), the first is the winner, the record chooses it, and each found model's chart
 * data is computed. */
export async function trainFinalists(search: SearchResult, progress: FinalistsProgress): Promise<Finalists> {
  const {plan, holdOut} = search;
  const {direction, metric} = plan;
  const leaders = [...search.leaders].sort(compareRanked(direction,
    (l: Leader) => ({value: l.score, method: l.method})));
  const trained: Finalist[] = [];
  const failed: {leader: Leader; error: unknown}[] = [];
  const isBinary = twoClasses(plan.request.prepared.target) !== null;
  progress.start(leaders);
  for (const [i, leader] of leaders.entries()) {
    const engine = leaderEngine(plan, leader);
    const request: TrainingRequest = {...searchedRequest(plan.request, engine, leader.hyperparameters, holdOut,
      search.record), keepsValidationCurves: isBinary};
    const step: LoopProgress = {get canceled() {
      return progress.canceled;
    }, update: (percent) => progress.step(i, Math.min(0.99, percent / 100))};
    const startedOn = Date.now();
    try {
      const result = await trainModel(request, step);
      const validation = keptValidationOf(result, request);
      trained.push({leader, engine, request, result, startedOn, durationMs: Date.now() - startedOn,
        se: validation === undefined ? undefined : standardError(foldScores(foldMetricsOf(validation), metric)),
        chart: {}});
    } catch (e) {
      if (progress.canceled)
        throw e;
      failed.push({leader, error: e});
    }
    progress.step(i, 1);
  }
  trained.sort(compareRanked(direction, (f: Finalist) =>
    ({value: f.result.metrics.validation[metric] ?? -direction * Infinity, method: f.leader.method})));
  const winner = trained[0]?.leader.method;
  const record: SearchRecord = {...search.record,
    leaders: search.record.leaders.map((l) => ({...l, chosen: l.method === winner}))};
  for (const finalist of trained) {
    finalist.request.search = record;
    finalist.result.search = record;
    finalist.chart = chartOf(finalist.result, metric, isBinary);
  }
  const first = trained[0]?.result;
  const fold = first?.outOfFold.fold;
  const meanErrors = first === undefined || fold === undefined || first.task !== 'regression' ? undefined :
    meanModelErrors(first.actual, fold, plan.request.validation.scheme === 'kfold');
  return {trained, failed, record, ...(meanErrors === undefined ? {} : {meanErrors})};
}

/** The chart data of [result]: the validation ROC for two classes, the validation errors of a regression, else the
 * search [metric] split by class over the validation labels. */
function chartOf(result: TrainingResult, metric: SearchRecord['metric'], isBinary: boolean): FinalistChart {
  const {outOfFold, actual} = result;
  if (result.task === 'regression')
    return {errors: sortedAbsoluteErrors(actual, outOfFold.prediction)};
  if (isBinary)
    return result.validationCurves === undefined ? {} : {roc: result.validationCurves.roc};
  const labels = replayPostprocessing(outOfFold.prediction, result.options, outOfFold.probabilities);
  return {breakdown: classBreakdown(metric, actual, labels, outOfFold.probabilities, result.metrics.classes)};
}
