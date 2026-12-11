// Fitting methods: Nelder-Mead runs on the in-house implementation, the rest
// on sci-comp optimizers. DG-free: shared by the main arm and the fitting worker.

import {PSO, LBFGSB, LBFGS, GradientDescent, Adam, Optimizer}
  from '@datagrok-libraries/sci-comp/src/optimization/single-objective';
import type {CommonSettings, OptimizationResult as SciCompResult, PSOSettings, LBFGSBSettings, LBFGSSettings,
  GradientDescentSettings, AdamSettings} from '@datagrok-libraries/sci-comp/src/optimization/single-objective';
import {METHOD} from './constants';
import type {ReproSettings} from './constants';
import type {Extremum, Setting, ValueBoundsData} from './optimizer-misc';
import {nelderMeadSettingsOpts, optimizeNM} from './optimizer-nelder-mead';
import {optimizeNMSync} from './optimizer-nelder-mead-sync';

export type BoxBounds = {lower: Float64Array, upper: Float64Array};

export type MethodRunOptions = {
  /** Constant bounds of the varied inputs; a formula side is ±Infinity */
  box: BoxBounds;
  /** Early stopping: finish once a feasible point with cost ≤ threshold is found */
  threshold?: number;
  /** PRNG seed of stochastic methods */
  seed?: number;
};

const maxIterSetting = (defaultValue: number): Setting => ({
  default: defaultValue,
  min: 1,
  max: 10000,
  caption: 'max iterations',
  tooltipText: 'Maximum number of iterations. Higher = better fit',
  inputType: 'Int',
});

const learningRateSetting = (defaultValue: number): Setting => ({
  default: defaultValue,
  min: 1e-6,
  max: 10,
  caption: 'learning rate',
  tooltipText: 'Step size in the normalized parameter space, where each bounded parameter range is [0, 1]',
  inputType: 'Float',
});

// Default ≥ 1e-6: the float input shows a smaller value as "0.0", which then fails the min check
const TOLERANCE: Setting = {
  default: 1e-6,
  min: 1e-20,
  max: 1e-1,
  caption: 'tolerance',
  tooltipText: 'How precise the result should be. Lower value = more accurate result, but longer computation',
  inputType: 'Float',
};

const GRAD_TOLERANCE: Setting = {
  default: 1e-5,
  min: 1e-20,
  max: 1e-1,
  caption: 'gradient tolerance',
  tooltipText: 'Stop when the largest gradient component is below this value',
  inputType: 'Float',
};

const HISTORY_SIZE: Setting = {
  default: 10,
  min: 1,
  max: 50,
  caption: 'history size',
  tooltipText: 'Number of past steps used to approximate the curvature. Higher = better approximation, slower steps',
  inputType: 'Int',
};

const FINITE_DIFF_STEP: Setting = {
  default: 1e-6,
  min: 1e-12,
  max: 1e-1,
  caption: 'gradient step',
  tooltipText: 'Step of the finite-difference gradient in the normalized parameter space',
  inputType: 'Float',
};

/** Settings of each fitting method; keys are shared across methods where the meaning is the same */
export const methodSettingsOpts = new Map<METHOD, Map<string, Setting>>([
  [METHOD.NELDER_MEAD, nelderMeadSettingsOpts],
  [METHOD.PSO, new Map<string, Setting>([
    ['maxIter', maxIterSetting(100)],
    ['tolerance', TOLERANCE],
    ['swarmSize', {
      default: 20, min: 2, max: 1000, caption: 'swarm size', inputType: 'Int',
      tooltipText: 'Number of particles. Higher = wider search, more model runs per iteration',
    }],
    ['inertia', {
      default: 0.7298, min: 0, max: 1, caption: 'inertia', inputType: 'Float',
      tooltipText: 'How much a particle keeps its previous velocity',
    }],
    ['cognitive', {
      default: 1.4962, min: 0, max: 4, caption: 'cognitive', inputType: 'Float',
      tooltipText: 'Pull of a particle toward its own best position',
    }],
    ['social', {
      default: 1.4962, min: 0, max: 4, caption: 'social', inputType: 'Float',
      tooltipText: 'Pull of a particle toward the best position of the swarm',
    }],
    ['noImprovementLimit', {
      default: 50, min: 1, max: 10000, caption: 'stall iterations', inputType: 'Int',
      tooltipText: 'Stop after this many iterations without improvement',
    }],
  ])],
  [METHOD.LBFGSB, new Map<string, Setting>([
    ['maxIter', maxIterSetting(100)],
    ['tolerance', TOLERANCE],
    ['gradTolerance', GRAD_TOLERANCE],
    ['historySize', HISTORY_SIZE],
    ['finiteDiffStep', FINITE_DIFF_STEP],
  ])],
  [METHOD.LBFGS, new Map<string, Setting>([
    ['maxIter', maxIterSetting(100)],
    ['tolerance', TOLERANCE],
    ['gradTolerance', GRAD_TOLERANCE],
    ['historySize', HISTORY_SIZE],
    ['finiteDiffStep', FINITE_DIFF_STEP],
  ])],
  [METHOD.GRAD_DESC, new Map<string, Setting>([
    ['maxIter', maxIterSetting(200)],
    ['tolerance', TOLERANCE],
    ['learningRate', learningRateSetting(0.01)],
    ['momentum', {
      default: 0.9, min: 0, max: 0.999, caption: 'momentum', inputType: 'Float',
      tooltipText: 'Fraction of the previous step kept in the next one',
    }],
    ['finiteDiffStep', FINITE_DIFF_STEP],
  ])],
  [METHOD.ADAM, new Map<string, Setting>([
    ['maxIter', maxIterSetting(500)],
    ['tolerance', TOLERANCE],
    ['learningRate', learningRateSetting(0.01)],
    ['beta1', {
      default: 0.9, min: 0, max: 0.999, caption: 'beta 1', inputType: 'Float',
      tooltipText: 'Decay rate of the gradient average',
    }],
    ['beta2', {
      default: 0.999, min: 0, max: 0.99999, caption: 'beta 2', inputType: 'Float',
      tooltipText: 'Decay rate of the squared gradient average',
    }],
    ['finiteDiffStep', FINITE_DIFF_STEP],
  ])],
]);

/** The fitting method with the given name, e.g. from the `fittingSettings` annotation */
export function toMethod(name: unknown): METHOD {
  for (const method of Object.values(METHOD)) {
    if (method === name)
      return method;
  }
  throw new Error(`Unknown fitting method: ${name}. Available: ${Object.values(METHOD).join(', ')}`);
}

/** Settings of the method with the missing values set to defaults */
export function resolveMethodSettings(method: METHOD, settings: Map<string, number>): Map<string, number> {
  const resolved = new Map<string, number>();
  for (const [key, opts] of methodSettingsOpts.get(method)!)
    resolved.set(key, settings.get(key) ?? opts.default);
  return resolved;
}

/** PRNG seed of stochastic methods: start point `i` runs with `rngSeed + i` on every execution path */
export function getRngSeed(reproSettings: ReproSettings): number | undefined {
  return reproSettings.reproducible ? reproSettings.seed : undefined;
}

/** Constant bounds of the varied inputs, in the order of `variedInputNames` */
export function getBoxBounds(bounds: Record<string, ValueBoundsData>, variedInputNames: string[]): BoxBounds {
  const n = variedInputNames.length;
  const lower = new Float64Array(n).fill(-Infinity);
  const upper = new Float64Array(n).fill(Infinity);
  for (let i = 0; i < n; ++i) {
    const b = bounds[variedInputNames[i]];
    if (b?.type !== 'changing')
      continue;
    if (b.bottom.type === 'value')
      lower[i] = b.bottom.value;
    if (b.top.type === 'value')
      upper[i] = b.top.value;
  }
  return {lower, upper};
}

/** Penalty weight per unit of squared distance to the box, in the normalized space */
const PENALTY_WEIGHT = 100;

/**
 * A sci-comp run works in normalized coordinates u = (x - offset) / scale, where every
 * bounded range maps to [0, 1]: one learning rate, gradient step and penalty fit all
 * parameters. A point outside the box is evaluated at its projection plus a quadratic
 * penalty, which keeps finite-difference gradients smooth at the bounds.
 */
type Prepared = {
  optimizer: Optimizer<CommonSettings>;
  settings: CommonSettings;
  u0: Float64Array;
  offset: Float64Array;
  scale: Float64Array;
  uLower: Float64Array;
  uUpper: Float64Array;
  x: Float64Array;
  outsideCost: number;
  weight: number;
  bestPoint: Float64Array;
  bestCost: number;
  /** Best feasible cost after each iteration */
  iterCosts: number[];
  /** Loss at the start point, reused for the optimizer's first evaluation there */
  x0Cost: number | undefined;
};

function createOptimizer(method: METHOD): Optimizer<CommonSettings> {
  switch (method) {
  case METHOD.PSO: return new PSO();
  case METHOD.LBFGSB: return new LBFGSB();
  case METHOD.LBFGS: return new LBFGS();
  case METHOD.GRAD_DESC: return new GradientDescent();
  case METHOD.ADAM: return new Adam();
  default: throw new Error(`Unsupported fitting method: ${method}`);
  }
}

function createSettings(
  method: METHOD, s: Map<string, number>, p: Prepared, options: MethodRunOptions,
): CommonSettings {
  const threshold = options.threshold;
  const common: CommonSettings = {
    maxIterations: s.get('maxIter'),
    tolerance: s.get('tolerance'),
    onIteration: () => {
      p.iterCosts.push(p.bestCost);
      return threshold !== undefined && p.bestCost <= threshold;
    },
  };

  switch (method) {
  case METHOD.PSO: {
    const lower = p.uLower.map((v, i) => Number.isFinite(v) ? v : p.u0[i] - 1);
    const upper = p.uUpper.map((v, i) => Number.isFinite(v) ? v : p.u0[i] + 1);
    const pso: PSOSettings = {...common, swarmSize: s.get('swarmSize'), inertia: s.get('inertia'),
      cognitive: s.get('cognitive'), social: s.get('social'), noImprovementLimit: s.get('noImprovementLimit'),
      searchRange: {lower, upper}, seed: options.seed};
    return pso;
  }
  case METHOD.LBFGSB: {
    const lbfgsb: LBFGSBSettings = {...common, gradTolerance: s.get('gradTolerance'),
      historySize: s.get('historySize'), finiteDiffStep: s.get('finiteDiffStep'),
      bounds: {lower: p.uLower, upper: p.uUpper}};
    return lbfgsb;
  }
  case METHOD.LBFGS: {
    const lbfgs: LBFGSSettings = {...common, gradTolerance: s.get('gradTolerance'),
      historySize: s.get('historySize'), finiteDiffStep: s.get('finiteDiffStep')};
    return lbfgs;
  }
  case METHOD.GRAD_DESC: {
    const gd: GradientDescentSettings = {...common, learningRate: s.get('learningRate'),
      momentum: s.get('momentum'), finiteDiffStep: s.get('finiteDiffStep')};
    return gd;
  }
  case METHOD.ADAM: {
    const adam: AdamSettings = {...common, learningRate: s.get('learningRate'), beta1: s.get('beta1'),
      beta2: s.get('beta2'), finiteDiffStep: s.get('finiteDiffStep')};
    return adam;
  }
  default:
    throw new Error(`Unsupported fitting method: ${method}`);
  }
}

function prepare(
  method: METHOD, x0: Float64Array, settings: Map<string, number>, options: MethodRunOptions,
  costAtX0: number | undefined,
): Prepared {
  if (costAtX0 === undefined || !Number.isFinite(costAtX0))
    throw new Error('The loss is undefined at the starting point');

  const n = x0.length;
  const offset = new Float64Array(n);
  const scale = new Float64Array(n);
  const uLower = new Float64Array(n);
  const uUpper = new Float64Array(n);
  const u0 = new Float64Array(n);
  const {lower, upper} = options.box;

  for (let i = 0; i < n; ++i) {
    const bounded = Number.isFinite(lower[i]) && Number.isFinite(upper[i]) && upper[i] > lower[i];
    offset[i] = bounded ? lower[i] : x0[i];
    scale[i] = bounded ? upper[i] - lower[i] : Math.max(Math.abs(x0[i]), 1);
    uLower[i] = (lower[i] - offset[i]) / scale[i];
    uUpper[i] = (upper[i] - offset[i]) / scale[i];
    u0[i] = (x0[i] - offset[i]) / scale[i];
  }

  const costScale = Math.max(costAtX0, 1);
  const p: Prepared = {
    optimizer: createOptimizer(method),
    settings: {},
    u0, offset, scale, uLower, uUpper,
    x: new Float64Array(n),
    outsideCost: 2 * costScale,
    weight: PENALTY_WEIGHT * costScale,
    bestPoint: new Float64Array(x0),
    bestCost: costAtX0,
    iterCosts: [],
    x0Cost: costAtX0,
  };
  p.settings = createSettings(method, resolveMethodSettings(method, settings), p, options);
  return p;
}

/** Write the projection of `u` to `p.x` (original space); return the squared distance to the box */
function projectToX(p: Prepared, u: Float64Array): number {
  let dist2 = 0;
  for (let i = 0; i < u.length; ++i) {
    const clamped = Math.min(Math.max(u[i], p.uLower[i]), p.uUpper[i]);
    dist2 += (u[i] - clamped) ** 2;
    p.x[i] = p.offset[i] + p.scale[i] * clamped;
  }
  return dist2;
}

/** The start-point loss on the first evaluation at `u0`, undefined otherwise */
function takeX0Cost(p: Prepared, u: Float64Array, dist2: number): number | undefined {
  if (p.x0Cost === undefined || dist2 !== 0 || u.some((v, i) => v !== p.u0[i]))
    return undefined;
  const cost = p.x0Cost;
  p.x0Cost = undefined;
  return cost;
}

function score(p: Prepared, dist2: number, cost: number | undefined): number {
  if (cost === undefined || !Number.isFinite(cost))
    return p.outsideCost + p.weight * dist2;
  if (dist2 === 0 && cost < p.bestCost) {
    p.bestCost = cost;
    p.bestPoint.set(p.x);
  }
  return cost + p.weight * dist2;
}

function toExtremum(p: Prepared, res: SciCompResult): Extremum {
  // An optimizer may count an iteration it does not report to onIteration (L-BFGS-B's converging step)
  while (p.iterCosts.length < res.iterations)
    p.iterCosts.push(p.bestCost);
  // Evaluations after the last iteration (e.g. a final line search) may still improve the cost
  if (p.iterCosts.length === 0 || p.iterCosts[p.iterCosts.length - 1] > p.bestCost)
    p.iterCosts.push(p.bestCost);
  return {
    point: p.bestPoint,
    cost: p.bestCost,
    iterCosts: p.iterCosts,
    iterCount: p.iterCosts.length,
    iterationLimitReached: !res.converged && (res.iterations >= p.settings.maxIterations!),
  };
}

/** Minimize the loss with the given method, starting from `x0` */
export async function runFittingMethod(
  method: METHOD,
  objectiveFunc: (x: Float64Array) => Promise<number | undefined>,
  x0: Float64Array,
  settings: Map<string, number>,
  options: MethodRunOptions,
): Promise<Extremum> {
  if (method === METHOD.NELDER_MEAD)
    return optimizeNM(objectiveFunc, x0, resolveMethodSettings(method, settings), options.threshold);

  const p = prepare(method, x0, settings, options, await objectiveFunc(x0));
  const fn = async (u: Float64Array) => {
    const dist2 = projectToX(p, u);
    return score(p, dist2, takeX0Cost(p, u, dist2) ?? await objectiveFunc(p.x));
  };
  return toExtremum(p, await p.optimizer.minimizeAsync(fn, p.u0, p.settings));
}

/** Synchronous twin of {@link runFittingMethod} for the worker hot path */
export function runFittingMethodSync(
  method: METHOD,
  objectiveFunc: (x: Float64Array) => number | undefined,
  x0: Float64Array,
  settings: Map<string, number>,
  options: MethodRunOptions,
): Extremum {
  if (method === METHOD.NELDER_MEAD)
    return optimizeNMSync(objectiveFunc, x0, resolveMethodSettings(method, settings), options.threshold);

  const p = prepare(method, x0, settings, options, objectiveFunc(x0));
  const fn = (u: Float64Array) => {
    const dist2 = projectToX(p, u);
    return score(p, dist2, takeX0Cost(p, u, dist2) ?? objectiveFunc(p.x));
  };
  return toExtremum(p, p.optimizer.minimize(fn, p.u0, p.settings));
}
