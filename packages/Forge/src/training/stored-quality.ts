import {targetSchemaOf} from '../apply/apply-model';
import {ModelRow} from '../generated/db';
import {MetricId} from '../metrics/metrics';
import {Quality, qualityOf} from '../metrics/quality';
import {predictsProbability, preparationOptionsOf} from '../preparation/preparation-options';
import {InsightContext, ModelOrigin} from './insights';
import {heldOutCount} from './k-fold';
import {SearchRecord, searchRecordOf} from './search';
import {MetricsRecord, metricsRecordOf, Splitting, splittingOf} from './train-model';

/** The `model` columns {@link storedQualityOf} reads. */
export const STORED_QUALITY_COLUMNS = ['metrics', 'row_count', 'splitting', 'search', 'target'] as const;
export type StoredQualityRow = Pick<ModelRow, typeof STORED_QUALITY_COLUMNS[number]>;

/** The quality of a stored model or run: its record's facts, the missing ones recovered from the row. */
export function storedQualityOf(row: StoredQualityRow): Quality | undefined {
  const record = metricsRecordOf(row.metrics);
  if (record === null)
    return undefined;
  const splitting = splittingOf(row.splitting);
  const rowCount = typeof row.row_count === 'number' ? row.row_count : undefined;
  const validation = splitting?.scheme === 'holdout' && splitting.trainFraction !== undefined &&
    rowCount !== undefined ? heldOutCount(rowCount, 1 - splitting.trainFraction) :
    splitting?.scheme === 'kfold' ? rowCount : undefined;
  const search = searchRecordOf(row.search);
  return qualityOf(record, {rows: {validation, test: search?.holdOut?.rows}, searchTrials: search?.completed,
    classes: targetSchemaOf(row.target)?.categories});
}

/** What the insights' advice follows: the scheme, the origin (no search: by hand), Predict probability and the
 * metric of Best threshold by; a fact the source lacks stays undefined. */
export function insightContextOf(source: {splitting?: Splitting; search?: SearchRecord; predictProbability?: boolean;
  thresholdMetric?: MetricId}): InsightContext {
  const {splitting, search, predictProbability, thresholdMetric} = source;
  const origin: ModelOrigin = search === undefined ? 'hand' : search.mode === 'best' ? 'found' : 'tuned';
  return {scheme: splitting?.scheme, origin, predictProbability, thresholdMetric};
}

/** The insight context of a stored model, from its row. */
export function storedInsightContextOf(row: Pick<ModelRow, 'splitting' | 'search' | 'options'>): InsightContext {
  const options = preparationOptionsOf(row.options);
  return insightContextOf({splitting: splittingOf(row.splitting), search: searchRecordOf(row.search),
    predictProbability: predictsProbability(options), thresholdMetric: options.thresholdMetric});
}

/** The quality of a run trained in this session: its record and the trials of the search that chose it. */
export function runQualityOf(metrics: MetricsRecord | undefined, search: SearchRecord | undefined):
  Quality | undefined {
  return metrics === undefined ? undefined : qualityOf(metrics, {searchTrials: search?.completed});
}
