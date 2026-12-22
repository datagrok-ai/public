import * as DG from 'datagrok-api/dg';
import {apiMapping, APPLY_COLUMNS, loadedModelOf} from '../apply/apply-model';
import {Engine} from '../engines/engine';
import {EngineRegistry} from '../engines/engine-registry';
import {ForgeError} from '../forge-error';
import {ClassValues, MetricValues} from '../metrics/metrics';
import {findModelRow} from '../storage/model-store';
import {evaluateModel, EvaluationResult, storedTrainingTable} from './evaluation';
import {evaluationInsights, InsightText, insightText, QualityReport, qualityReportOf} from './insights';
import {STORED_QUALITY_COLUMNS, storedInsightContextOf, storedQualityOf} from './stored-quality';
import {metricsRecordOf} from './train-model';

/** The `model` columns an evaluation reads (the system columns come with any query). */
const EVALUATE_COLUMNS = [...APPLY_COLUMNS, ...STORED_QUALITY_COLUMNS, 'dataset_ref', 'dataset_table_id'] as const;

/** The inputs of `Forge:evaluateModel`; a missing optional input is null or undefined. */
export interface EvaluateModelInput {
  model: string;
  table?: DG.DataFrame | null;
  target?: string | null;
  columnNamesMap?: {[feature: string]: string} | null;
  showProgress?: boolean | null;
}

export interface EvaluateModelResult {
  id: string;
  name: string;
  /** The evaluated table's name. */
  table: string;
  target: string;
  /** The rows measured. */
  rowCount: number;
  skippedRows: number;
  positiveClass?: string;
  /** The stored train and validation values (empty without them) and the evaluation's. */
  metrics: {train: MetricValues; validation: MetricValues; evaluation: MetricValues};
  /** The evaluation's per-class values (a classifier with EDA's report). */
  classes?: ClassValues[];
  insights: InsightText[];
  /** The stored model's quality; null without one. */
  quality: QualityReport | null;
}

/** The body of `Forge:evaluateModel`: Run Evaluation without the view. The model is measured on [table], by default
 * on the data it keeps a reference to or a copy of; the features are mapped as `Forge:applyModel` maps them. Nothing
 * is added to the table and nothing is recorded. [discovered] replaces the installed methods (a test's stub). */
export async function runEvaluateModel(input: EvaluateModelInput, discovered?: Engine[]):
  Promise<EvaluateModelResult> {
  const row = await findModelRow(input.model, EVALUATE_COLUMNS);
  const model = loadedModelOf(row, discovered ?? EngineRegistry.discover());
  const table = input.table ?? await storedTrainingTable(row);
  if (table === null)
    throw new ForgeError('The model keeps no training data. Pass a table with the actual values.');
  const targetName = input.target || row.target_name;
  const target = table.col(targetName);
  if (target === null) {
    throw new ForgeError(`The table has no column '${targetName}' with the actual values. ` +
      'Pass the column\'s name in target.');
  }
  const mapping = apiMapping(model, table, input.columnNamesMap);
  const stored = metricsRecordOf(row.metrics);
  const progress = input.showProgress === false ? undefined :
    DG.TaskBarProgressIndicator.create(`Evaluating ${row.name}`, {cancelable: true});
  let result: EvaluationResult;
  try {
    result = await evaluateModel({model, table, target, mapping, positiveClass: stored?.positiveClass}, progress);
  } catch (e) {
    throw progress?.canceled ? new ForgeError('Evaluation was cancelled.') : e;
  } finally {
    progress?.close();
  }
  const quality = storedQualityOf(row);
  const context = storedInsightContextOf(row);
  const {positiveClass} = result;
  return {id: row.id, name: row.name, table: table.name, target: target.name, rowCount: result.rowCount,
    skippedRows: result.skippedRows, ...(positiveClass === undefined ? {} : {positiveClass}),
    metrics: {train: stored?.train ?? {}, validation: stored?.validation ?? {}, evaluation: result.values},
    ...(result.classes === undefined ? {} : {classes: result.classes}),
    insights: evaluationInsights({...result, rows: 'evaluation', targetName: row.target_name}, quality,
      row.target_name, context).map(insightText),
    quality: qualityReportOf(quality, row.target_name, context)};
}
