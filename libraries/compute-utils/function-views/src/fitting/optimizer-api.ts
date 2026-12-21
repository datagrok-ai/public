import * as DG from 'datagrok-api/dg';
import {EarlyStoppingSettings, LOSS, METHOD, ReproSettings} from './constants';
import {makeConstFunction} from './cost-functions';
import {performOptimization} from './optimizer';
import {OptimizationResult, OptimizerInputsConfig, OptimizerOutputsConfig} from './optimizer-misc';
import {methodSettingsOpts, toMethod} from './methods';
import {defaultEarlyStoppingSettings, defaultRandomSeedSettings} from './fitting-utils';
import {finalizeOptimizationResult, FinalizedFitting} from './finalize';
import type {ExecutorChoice} from './worker/executor';


// Public API for Compute2 to expose as a platform function

export type OptimizerParams = {
  lossType: LOSS;
  func: DG.Func;
  inputBounds: OptimizerInputsConfig;
  outputTargets: OptimizerOutputsConfig;
  samplesCount?: number;
  similarity?: number;
  /** Default: Nelder-Mead */
  method?: METHOD;
  /** Method settings; missing ones come from the `fittingSettings` annotation, then defaults */
  settings?: Map<string, number>;
  reproSettings?: Partial<ReproSettings>;
  earlyStoppingSettings?: Partial<EarlyStoppingSettings>;
  /**
   * Default 'auto' — canHandle routes JS-language scripts annotated with
   * `//meta.workerSafe: true` to the worker arm; everything else falls back
   * to MainExecutor. Pass 'main' or 'worker' to force a specific arm.
   */
  executor?: ExecutorChoice;
};

type ResolvedParams = {
  lossType: LOSS;
  func: DG.Func;
  inputBounds: OptimizerInputsConfig;
  outputTargets: OptimizerOutputsConfig;
  samplesCount: number;
  similarity: number;
  method: METHOD;
  settings: Map<string, number>;
  reproSettings: ReproSettings;
  earlyStoppingSettings: EarlyStoppingSettings;
  executor: ExecutorChoice;
};

function resolveParams(params: OptimizerParams): ResolvedParams {
  const {func, inputBounds, outputTargets, executor = 'auto', reproSettings, earlyStoppingSettings} = params;
  const lossType = params.lossType ?? LOSS.RMSE;
  const defaultsOverrides = JSON.parse(func.options['fittingSettings'] || '{}');

  const method = toMethod(params.method ?? defaultsOverrides.method ?? METHOD.NELDER_MEAD);

  const settings = params.settings ?? new Map<string, number>();
  const methodOpts = methodSettingsOpts.get(method)!;
  for (const [key, value] of settings) {
    if (!methodOpts.has(key))
      throw new Error(`${method} has no setting "${key}". Available: ${[...methodOpts.keys()].join(', ')}`);
    const {min, max} = methodOpts.get(key)!;
    if (!Number.isFinite(value) || (value < min) || (value > max))
      throw new Error(`Fitting setting "${key}" must be a number from ${min} to ${max}, got ${value}`);
  }

  // A `fittingSettings` key applies to every method that has a setting with this name
  for (const [key, opts] of methodOpts) {
    if (settings.get(key) == null)
      settings.set(key, defaultsOverrides[key] ?? opts.default);
    // The optimizer would reject it on every start point
    if ((opts.inputType === 'Int') && !Number.isInteger(settings.get(key)))
      throw new Error(`Fitting setting "${key}" must be an integer, got ${settings.get(key)}`);
  }

  const samplesCount = params.samplesCount ?? defaultsOverrides.samplesCount ?? 1;
  const similarity = params.similarity ?? defaultsOverrides.similarity ?? 10;

  const reproSettingsFull: ReproSettings = {...defaultRandomSeedSettings, ...defaultsOverrides, ...(reproSettings ?? {})};
  const earlyStoppingSettingsFull: EarlyStoppingSettings = {...defaultEarlyStoppingSettings,
    ...defaultsOverrides, ...(earlyStoppingSettings ?? {})};

  return {
    lossType, func, inputBounds, outputTargets,
    samplesCount, similarity, method, settings,
    reproSettings: reproSettingsFull,
    earlyStoppingSettings: earlyStoppingSettingsFull,
    executor,
  };
}

async function runRawOptimizer(p: ResolvedParams): Promise<OptimizationResult> {
  const objectiveFunc = makeConstFunction(p.lossType, p.func, p.inputBounds, p.outputTargets);
  return performOptimization({
    objectiveFunc,
    inputsBounds: p.inputBounds,
    method: p.method,
    settings: p.settings,
    samplesCount: p.samplesCount,
    reproSettings: p.reproSettings,
    earlyStoppingSettings: p.earlyStoppingSettings,
    executor: p.executor,
    func: p.func,
    outputTargets: p.outputTargets,
    lossType: p.lossType,
  });
}

/**
 * New finalized API. Returns sorted-and-similarity-filtered extrema together
 * with the unfiltered list and the materialized FuncCalls. Single source of
 * truth for post-processing — callers should not re-sort or re-run getNonSimilar.
 */
export async function runOptimizerFinalized(params: OptimizerParams): Promise<FinalizedFitting> {
  const resolved = resolveParams(params);
  const optResult = await runRawOptimizer(resolved);
  return finalizeOptimizationResult(optResult, {
    func: resolved.func,
    inputBounds: resolved.inputBounds,
    outputTargets: resolved.outputTargets,
    similarity: resolved.similarity,
  });
}

/**
 * @deprecated Prefer {@link runOptimizerFinalized}. Kept for backward
 * compatibility with deep-import callers; reimplemented as a thin shim over
 * the finalized API. The tuple shape and `OptimizationResult` shape are unchanged.
 */
export async function runOptimizer(params: OptimizerParams): Promise<[OptimizationResult, DG.FuncCall[]]> {
  const fin = await runOptimizerFinalized(params);
  return [{extremums: fin.allExtremums, fails: fin.fails}, fin.calls];
}
