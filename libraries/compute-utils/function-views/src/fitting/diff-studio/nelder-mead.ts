/* eslint-disable valid-jsdoc */
import * as DG from 'datagrok-api/dg';

import {IVP, IVP2WebWorker, PipelineCreator, getOutputNames, getInputVector} from 'diff-grok';
import {EarlyStoppingSettings, LOSS, METHOD, ReproSettings, STOP_AFTER_DEFAULT} from '../constants';
import {ARG_IDX, DEFAULT_SET_VAL, MIN_TARGET_COLS_COUNT, MIN_WORKERS_COUNT, NO_ERRORS,
  RESULT_CODE, WORKERS_COUNT_DOWNSHIFT} from './defs';
import {sampleParams, sampleParamsWithFormulaBounds} from '../optimizer-sampler';
import {getBatches} from './fitting-utils';
import {OptimizationResult, Extremum, OptimizerInputsConfig, OptimizerOutputsConfig, ValueBoundsData} from '../optimizer-misc';
import {seededRandom} from '../fitting-utils';
import {getRngSeed} from '../methods';
import {FittingWorkerData} from './workers/basic';
import {finalizeOptimizationResult, FinalizedFitting} from '../finalize';

/** Return dataframe summarizing fails of fitting */
export function getFailesDf(points: Float64Array[], warnings: string[]): DG.DataFrame | null {
  const failsCount = points.length;

  if (failsCount > 0) {
    const dim = points[0].length;
    const raw = new Array<Float64Array>(dim);

    for (let i = 0; i < dim; ++i)
      raw[i] = new Float64Array(failsCount);

    points.forEach((point, idx) => point.forEach((val, jdx) => raw[jdx][idx] = val));

    const failsDf = DG.DataFrame.fromColumns(raw.map((arr, idx) => DG.Column.fromFloat64Array(`arg${idx}`, arr)));
    failsDf.columns.add(DG.Column.fromStrings('Issue', warnings));

    return failsDf;
  }

  return null;
} // getFailesDf

/** Return input vector defined by fitting inputs */
function getInputVec(variedInputNames: string[],
  fixedInputs: Record<string, number>, ivp: IVP): Float64Array {
  const allInputs: Record<string, number> = {};

  Object.entries(fixedInputs).forEach(([name, value]) => allInputs[name] = value);

  variedInputNames.forEach((name) => allInputs[name] = 0);

  return getInputVector(allInputs, ivp);
}

/** Return fitted params of Diff Studio model, fitting in workers with the given method */
export async function getFittedParams(
  {loss,
    ivp,
    ivp2ww,
    pipelineCreator,
    method = METHOD.NELDER_MEAD,
    settings,
    bounds,
    variedInputNames,
    fixedInputs,
    argColName,
    funcCols,
    target,
    samplesCount,
    reproSettings,
    earlyStoppingSettings,
  }: {
    loss: LOSS;
    ivp: IVP;
    ivp2ww: IVP2WebWorker;
    pipelineCreator: PipelineCreator;
    /** Default: Nelder-Mead */
    method?: METHOD;
    settings: Map<string, number>;
    bounds: Record<string, ValueBoundsData>,
    variedInputNames: string[];
    fixedInputs: Record<string, number>;
    argColName: string;
    funcCols: DG.Column[];
    target: DG.DataFrame;
    samplesCount: number;
    reproSettings: ReproSettings;
    earlyStoppingSettings: EarlyStoppingSettings;
  },
): Promise<OptimizationResult> {
  // Extract settings names & values
  const settingNames: string[] = [...settings.keys()];
  const settingVals = settingNames.map((name) => settings.get(name) ?? DEFAULT_SET_VAL);

  // Extract fixed inputs names & vals
  const fixedInputsNames: string[] = Object.keys(fixedInputs);
  const fixedInputsVals: number[] = Object.values(fixedInputs);

  // Extract target data
  const cols = target.columns;
  const colsCount = funcCols.length + 1;//cols.length;
  const targetRowCount = target.rowCount;

  if (colsCount < MIN_TARGET_COLS_COUNT)
    throw new Error(`Not enough of target columns: ${colsCount}. Minimum: ${MIN_TARGET_COLS_COUNT}`);

  const targetNames = [argColName].concat(funcCols.map((col) => col.name));

  const scaleVals = new Float64Array(colsCount);
  const targetVals = targetNames.map((name, idx) => {
    const col = cols.byName(name);
    const absMax = Math.max(Math.abs(col.stats.max), Math.abs(col.stats.min));
    scaleVals[idx] = absMax > 0 ? absMax : 1;

    const res = new Float64Array(targetRowCount);
    const raw = col.getRawData();

    for (let i = 0; i < targetRowCount; ++i)
      res[i] = raw[i];

    return res;
  });

  // Extract non-parameters names
  const t0 = `_${ivp.arg.name}0`;
  const t1 = `_${ivp.arg.name}1`;
  const h = `_h`;
  const nonParamNames = [t0, t1, h].concat(ivp.deqs.solutionNames);

  // Generate starting points
  const rand = reproSettings.reproducible ? seededRandom(reproSettings.seed) : Math.random;
  const startingPoints = sampleParamsWithFormulaBounds(samplesCount, bounds, rand);

  // Create workers
  const nThreads = Math.min(
    Math.max(MIN_WORKERS_COUNT, navigator.hardwareConcurrency - WORKERS_COUNT_DOWNSHIFT),
    samplesCount,
  );
  const workers = new Array(nThreads).fill(null).map((_) => new Worker(new URL('./workers/basic', import.meta.url)));

  // Structs for optimization results
  let resultsArray: Extremum[] = [];
  const failedInitPoints: Float64Array[] = [];
  const warnings: string[] = [];
  const pointBatches = getBatches(startingPoints, nThreads);
  const batchStarts: number[] = [];
  let pointsBefore = 0;
  for (const batch of pointBatches) {
    batchStarts.push(pointsBefore);
    pointsBefore += batch.length;
  }

  const inputVector = getInputVec(variedInputNames, fixedInputs, ivp);
  const pipeline = pipelineCreator.getPipeline(inputVector);

  let doneWorkers = 0;
  let percentage = 0;
  const pi = DG.TaskBarProgressIndicator.create(`Fitting... (${percentage}%)`);

  // Run optimization
  const promises = workers.map((w, idx) => {
    return new Promise<void>((resolve, reject) => {
      const data: FittingWorkerData = {
        task: {
          method: method,
          rngSeed: getRngSeed(reproSettings),
          settingNames: settingNames,
          settingVals: settingVals,
          loss: loss,
          ivp2ww: ivp2ww,
          pipeline: pipeline,
          nonParamNames: nonParamNames,
          fixedInputsNames: fixedInputsNames,
          fixedInputsVals: fixedInputsVals,
          bounds: bounds,
          variedInputNames: variedInputNames,
          targetNames: targetNames,
          targetVals: targetVals,
          scaleVals: scaleVals,
          samplesCount: samplesCount,
          outputNames: getOutputNames(ivp),
          earlyStoppingSettings: earlyStoppingSettings,
        },
        startPoints: pointBatches[idx],
        startIndex: batchStarts[idx],
      };
      w.postMessage(data);

      w.onmessage = (e: any) => {
        w.terminate();

        ++doneWorkers;
        percentage = Math.floor(100 * (doneWorkers + 1) / nThreads);

        if (percentage < 99.9)
          pi.update(percentage, `Fitting... (${percentage}%)`);
        else
          pi.update(percentage, 'Fitting... (100%)');

        if (e.data.callResult === RESULT_CODE.SUCCEED) {
          e.data.extremums.forEach((extr: Extremum) => resultsArray.push(extr));
          e.data.fitRes.forEach((res: string, i: number) => {
            if (res !== NO_ERRORS) {
              failedInitPoints.push(pointBatches[idx][i]);
              warnings.push(res);
            }
          });
        } else {
          reject(e.data.msg ?? 'error in webworker fitting');
          return;
        }
        resolve();
      };

      w.onerror = (e) => {
        w.terminate();
        console.error(e);
        reject(e);
      };
    });
  }); // promises

  await Promise.all(promises);

  pi.close();

  if (earlyStoppingSettings.useEarlyStopping) {
    const count = earlyStoppingSettings.stopAfter ?? STOP_AFTER_DEFAULT;

    if (resultsArray.length > count) {
      resultsArray.sort((a: Extremum, b: Extremum) => a.cost - b.cost);
      resultsArray = resultsArray.slice(0, count);
    }
  }

  return {
    extremums: resultsArray,
    fails: getFailesDf(failedInitPoints, warnings),
  };
} // getFittedParams

/** DiffGrok counterpart of `runOptimizerFinalized`: runs the in-webworker
 *  fitting and applies shared post-processing (sort + similarity filter
 *  + materialize FuncCalls). Use this from new callers; legacy callers can
 *  keep using `getFittedParams` and post-process themselves. */
export async function getFittedParamsFinalized(
  args: Parameters<typeof getFittedParams>[0] & {
    func: DG.Func;
    inputBounds: OptimizerInputsConfig;
    outputTargets: OptimizerOutputsConfig;
    similarity: number;
  },
): Promise<FinalizedFitting> {
  const optResult = await getFittedParams(args);
  return finalizeOptimizationResult(optResult, {
    func: args.func,
    inputBounds: args.inputBounds,
    outputTargets: args.outputTargets,
    similarity: args.similarity,
  });
}
