import {solveTwoGroupDE, DESolveInput} from '../stats/de-solve';
import {loadStats} from '../stats/wasm';

/** ComBat's input: log2 intensities (proteins × samples, row-major, NaN missing) and per-sample labels. */
export interface CombatInput {
  expr: Float64Array;
  nSamples: number;
  batch: string[];
  group: string[];
  parametric: boolean;
}

/** A DE solve, vsn on raw intensities (proteins × samples, row-major), or ComBat. */
export type WorkerRequest = {id: number; input: DESolveInput} | {id: number; vsn: Float64Array; nSamples: number} |
  {id: number; combat: CombatInput};

onmessage = async (event: MessageEvent<WorkerRequest>) => {
  const request = event.data;
  try {
    const stats = await loadStats();
    const t0 = performance.now();
    if ('vsn' in request) {
      const result = stats.vsn(request.vsn, request.nSamples);
      postMessage({id: request.id, result, solveMs: performance.now() - t0}, {transfer: [result.buffer]});
      return;
    }
    if ('combat' in request) {
      const {expr, nSamples, batch, group, parametric} = request.combat;
      const result = stats.combat(expr, nSamples, batch, group, parametric);
      postMessage({id: request.id, result, solveMs: performance.now() - t0}, {transfer: [result.buffer]});
      return;
    }
    const result = solveTwoGroupDE(request.input, stats);
    const solveMs = performance.now() - t0;
    postMessage({id: request.id, result, solveMs},
      {transfer: [result.logFC.buffer, result.pValue.buffer, result.adjPValue.buffer]});
  } catch (e) {
    postMessage({id: request.id, error: e instanceof Error ? e.message : String(e)});
  }
};
