import {IVP2WebWorker, Pipeline} from 'diff-grok';
import {EarlyStoppingSettings, METHOD} from '../constants';
import {ValueBoundsData} from '../optimizer-misc';

export const ARG_IDX = 0;
export const NO_ERRORS = 'Success';

export const DEFAULT_SET_VAL = 0;
export const MIN_TARGET_COLS_COUNT = 2;
export const ARG_INP_COUNT = 3;
export const ARG_COL_IDX = 0;

export const MIN_WORKERS_COUNT = 1;
export const WORKERS_COUNT_DOWNSHIFT = 2;

export enum RESULT_CODE {
  SUCCEED = 0,
  FAILED = 1,
};

/** Fitting task for optimization in workers */
export type FittingInput = {
  method: METHOD,
  /** PRNG seed of stochastic methods; the start point `i` runs with `rngSeed + i` */
  rngSeed?: number,
  settingNames: string[],
  settingVals: number[],
  loss: string,
  ivp2ww: IVP2WebWorker,
  pipeline: Pipeline,
  nonParamNames: string[],
  fixedInputsNames: string[],
  fixedInputsVals: number[],
  variedInputNames: string[],
  bounds: Record<string, ValueBoundsData>,
  targetNames: string[],
  targetVals: Array<Float64Array>,
  scaleVals: Float64Array,
  samplesCount: number,
  outputNames: string[],
  earlyStoppingSettings: EarlyStoppingSettings,
};
