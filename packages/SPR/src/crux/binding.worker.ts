//@ts-ignore
import initBinding, {callFnColumns} from './binding_wasm.js';

const ctx: Worker = self as any;

// Crux runs in this worker so that a fit never blocks the page. A message is {op: 'init' | 'call', args},
// answered as {retval} | {error} on the port it carries.
ctx.addEventListener('message', async (e: MessageEvent) => {
  const {op, args} = e.data;
  const port = e.ports[0];
  try {
    let retval: string | undefined;
    if (op === 'init')
      await initBinding({module_or_path: args[0]});
    else if (op === 'call')
      retval = callFnColumns(args[0], args[1], args[2], '');
    else
      throw new Error(`Unknown operation: ${op}`);
    port.postMessage({retval});
  } catch (err: any) {
    port.postMessage({error: err instanceof Error ? err.message : String(err)});
  }
});
