import {solveTwoGroupDE, DESolveInput} from '../stats/de-solve';
import {loadStats} from '../stats/wasm';

/** A DE solve, or vsn on raw intensities (proteins × samples, row-major). */
export type WorkerRequest = {id: number; input: DESolveInput} | {id: number; vsn: Float64Array; nSamples: number};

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
    const result = solveTwoGroupDE(request.input, stats);
    const solveMs = performance.now() - t0;
    postMessage({id: request.id, result, solveMs},
      {transfer: [result.logFC.buffer, result.pValue.buffer, result.adjPValue.buffer]});
  } catch (e) {
    postMessage({id: request.id, error: e instanceof Error ? e.message : String(e)});
  }
};
