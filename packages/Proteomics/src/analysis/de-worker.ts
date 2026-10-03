import {solveTwoGroupDE, DESolveInput} from '../stats/de-solve';

onmessage = (event: MessageEvent<{id: number; input: DESolveInput}>) => {
  const {id, input} = event.data;
  try {
    const t0 = performance.now();
    const result = solveTwoGroupDE(input);
    const solveMs = performance.now() - t0;
    postMessage({id, result, solveMs},
      {transfer: [result.logFC.buffer, result.pValue.buffer, result.adjPValue.buffer]});
  } catch (e) {
    postMessage({id, error: e instanceof Error ? e.message : String(e)});
  }
};
