import * as DG from 'datagrok-api/dg';

/** A table as the Crux binding functions take and return it: column names and their values. */
export interface CruxTable {
  names: string[];
  columns: (number | string | null)[][];
}

/** The `binding.*` functions of Crux (crux-core area `binding`, a port of pyKinGenie 1.0.10). */
export type BindingFn = 'binding.fit_kinetics' | 'binding.fit_kinetics_curves' | 'binding.fit_steady_state' |
  'binding.simulate' | 'binding.process';

let pkg: DG.Package | null = null;
let worker: Worker | null = null;
let ready: Promise<void> | null = null;
/** Settles when the last call queued so far has ended. */
let queue: Promise<unknown> = Promise.resolve();

const cancelled = () => new Error('cancelled');

function post(w: Worker, op: string, args: unknown[], signal?: AbortSignal): Promise<string | undefined> {
  return new Promise((resolve, reject) => {
    const channel = new MessageChannel();
    const onAbort = () => {
      stopWorker(w);
      channel.port1.close();
      reject(cancelled());
    };
    channel.port1.onmessage = ({data}) => {
      signal?.removeEventListener('abort', onAbort);
      channel.port1.close();
      if (data.error !== undefined)
        reject(new Error(data.error));
      else
        resolve(data.retval);
    };
    signal?.addEventListener('abort', onAbort, {once: true});
    w.postMessage({op, args}, [channel.port2]);
  });
}

/** The package whose `dist/` serves `binding_wasm_bg.wasm`: the main bundle's, or the test bundle's. */
export function setBindingPackage(p: DG.Package): void {
  pkg = p;
}

/** The worker, started (and its module loaded) on first use, and again after a cancelled call. */
function getWorker(): {w: Worker, ready: Promise<void>} {
  if (!worker) {
    if (!pkg)
      throw new Error('SPR: the Crux binding module has no package to load from');
    const w = worker = new Worker(new URL('./binding.worker', import.meta.url));
    // absolute: a relative URL would resolve against the worker's own script
    const url = new URL(`${pkg.webRoot}dist/binding_wasm_bg.wasm`, document.baseURI).href;
    ready = post(w, 'init', [url]).then(() => {});
  }
  return {w: worker, ready: ready!};
}

function stopWorker(w: Worker): void {
  w.terminate();
  if (worker === w)
    worker = ready = null;
}

async function runCall(args: string[], signal?: AbortSignal): Promise<CruxTable> {
  if (signal?.aborted)
    throw cancelled();
  const {w, ready} = getWorker();
  try {
    await ready;
  } catch (e) {
    // the module did not load: the next call tries again
    stopWorker(w);
    throw e;
  }
  if (signal?.aborted)
    throw cancelled();
  const parsed = JSON.parse((await post(w, 'call', args, signal))!);
  return {names: parsed.names, columns: parsed.columns};
}

/**
 * Runs a Crux binding function on `input` with `params` in the worker, after the calls made before it.
 * Aborting `signal` fails this call at once; only one call is ever in the worker, so the others are
 * not affected.
 */
export function callBinding(name: BindingFn, input: CruxTable, params: object = {},
  signal?: AbortSignal): Promise<CruxTable> {
  const columns = JSON.stringify(input.names.map((n, i) => [n, input.columns[i]]));
  const run = queue.then(() => runCall([name, columns, JSON.stringify(params)], signal));
  queue = run.catch(() => {});
  if (!signal)
    return run;
  return new Promise((resolve, reject) => {
    const onAbort = () => reject(cancelled());
    if (signal.aborted)
      onAbort();
    signal.addEventListener('abort', onAbort, {once: true});
    run.then(resolve, reject).finally(() => signal.removeEventListener('abort', onAbort));
  });
}

/** Values of column `name` of a binding result. */
export function column<T = number | string | null>(t: CruxTable, name: string): T[] {
  const i = t.names.indexOf(name);
  if (i < 0)
    throw new Error(`Crux result has no "${name}" column (has ${t.names.join(', ')})`);
  return t.columns[i] as T[];
}
