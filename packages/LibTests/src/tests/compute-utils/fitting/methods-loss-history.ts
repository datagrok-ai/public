// The loss history of every sci-comp fitting method must match its iteration count,
// or the loss chart of the fitting view fails with "row counts differ".

import {category, test, expect} from '@datagrok-libraries/test/src/test';
import {METHOD, runFittingMethod, runFittingMethodSync, getLossFuncDf} from './imports';
import type {Extremum} from './imports';

type Problem = {name: string, f: (x: Float64Array) => number, x0: number[], lower: number[], upper: number[]};

const PROBLEMS: Problem[] = [
  {
    // An ODE-based loss is slightly noisy: here L-BFGS-B's converging step improves on no evaluation
    name: 'noisy quadratic',
    f: (x) => (x[0] - 3) ** 2 + (x[1] - 7) ** 2 + 1e-7 * Math.sin(1e5 * x[0]),
    x0: [1, 1], lower: [0, 0], upper: [10, 10],
  },
  {
    name: 'optimum on the bound',
    f: (x) => (x[0] - 2) ** 2 + (x[1] + 1) ** 2,
    x0: [0.5, 0.5], lower: [0, 0], upper: [1, 1],
  },
  {
    name: 'Rosenbrock',
    f: (x) => 100 * (x[1] - x[0] ** 2) ** 2 + (1 - x[0]) ** 2,
    x0: [-1.2, 1], lower: [-2, -2], upper: [2, 3],
  },
];

const METHODS = [METHOD.LBFGSB, METHOD.LBFGS, METHOD.GRAD_DESC, METHOD.ADAM, METHOD.PSO];

function expectConsistent(extr: Extremum, label: string) {
  expect(extr.iterCosts.length, extr.iterCount, `${label}: iterCosts length differs from iterCount`);
  expect(extr.iterCosts[extr.iterCount - 1], extr.cost, `${label}: last loss differs from the found cost`);
  const lossDf = getLossFuncDf(extr);
  expect(lossDf.rowCount, extr.iterCount, `${label}: loss dataframe row count`);
}

category('ComputeUtils: Fitting / Methods loss history', () => {
  for (const method of METHODS) {
    test(method, async () => {
      for (const p of PROBLEMS) {
        const settings = new Map<string, number>([['finiteDiffStep', 1e-6]]);
        const options = {
          box: {lower: Float64Array.from(p.lower), upper: Float64Array.from(p.upper)},
          seed: 1,
        };
        expectConsistent(runFittingMethodSync(method, p.f, Float64Array.from(p.x0), settings, options),
          `${p.name}, sync`);
        expectConsistent(await runFittingMethod(method, async (x) => p.f(x), Float64Array.from(p.x0), settings,
          options), `${p.name}, async`);
      }
    });
  }
});
