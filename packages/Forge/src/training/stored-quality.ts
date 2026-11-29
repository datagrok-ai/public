import {targetSchemaOf} from '../apply/apply-model';
import {ModelRow} from '../generated/db';
import {Quality, qualityOf} from '../metrics/quality';
import {heldOutCount} from './k-fold';
import {SearchRecord, searchRecordOf} from './search';
import {MetricsRecord, metricsRecordOf, splittingOf} from './train-model';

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

/** The quality of a run trained in this session: its record and the trials of the search that chose it. */
export function runQualityOf(metrics: MetricsRecord | undefined, search: SearchRecord | undefined):
  Quality | undefined {
  return metrics === undefined ? undefined : qualityOf(metrics, {searchTrials: search?.completed});
}
