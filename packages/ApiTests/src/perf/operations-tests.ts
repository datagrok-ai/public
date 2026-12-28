// Every operation of the catalog as a test: once, as the user running the tests, with its checks, so `grok test`
// and CI see an operation break. `grok-core perf bench` measures the same operations; there is no second list.
import type * as _grok from 'datagrok-api/grok';
import type * as _DG from 'datagrok-api/dg';
declare let grok: typeof _grok, DG: typeof _DG;

import {category, test} from '@datagrok-libraries/test/src/test';
import {PerfContext, operations} from './operations';

let calls = 0;

function context(): PerfContext {
  let seed = Date.now() >>> 0;
  const random = (): number => {
    seed = (seed + 0x6D2B79F5) >>> 0;
    let t = Math.imul(seed ^ (seed >>> 15), seed | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  return {user: 0, random, uid: (prefix) => `${prefix}_test_${Date.now()}_${++calls}`,
    // The routes the JS API has no method for (startup_data), as the client calls them.
    api: async (method, path, body, auth) => {
      const bytes = body instanceof Uint8Array;
      const r = await fetch(`${grok.dapi.root}${path}`, {method,
        headers: {'Authorization': auth ?? grok.dapi.token, 'Content-Type': bytes ? 'application/octet-stream' : 'application/json'},
        body: body === undefined ? undefined : bytes ? body as any : JSON.stringify(body)});
      if (!r.ok)
        throw new Error(`${method} ${path}: HTTP ${r.status}`);
      // The server sends JSON as octet-stream too (startup_data): what parses is JSON, the rest of octet-stream bytes (d42).
      const buf = new Uint8Array(await r.arrayBuffer()), text = new TextDecoder().decode(buf);
      try {
        return text ? JSON.parse(text) : null;
      }
      catch (_) {
        return /octet-stream/.test(r.headers.get('content-type') ?? '') ? buf : text;
      }
    },
    // The browser sends the session's cookie itself. Under Node, operations with sockets skip (see the test below).
    socket: (path) => new WebSocket(`${grok.dapi.root.replace(/^http/, 'ws')}/${path}`)};
}

const installed = async (name: string): Promise<boolean> =>
  (await grok.dapi.packages.filter(`shortName = "${name}"`).list()).length > 0;

category('Perf: operations', () => {
  for (const op of operations) {
    test(op.name, async () => {
      for (const p of op.needs ?? [])
        if (!(await installed(p)))
          return `${op.name} needs ${p}, which is not installed`;
      const ctx = context();
      const state = op.setup ? await op.setup(ctx) : undefined;
      try {
        const leftover = await op.run(ctx, state, await op.before?.(ctx, state));
        await leftover?.();
      }
      finally {
        await op.cleanup?.(ctx, state);
      }
    }, {benchmark: true, timeout: op.heavy ? 600_000 : 120_000,
      // Read when the test runs, after the runner has set benchmark mode.
      get skipReason() {
        if (op.heavy && !DG.Test.isInBenchmark)
          return 'heavy: runs in benchmark mode only';
        if (op.socket && typeof process !== 'undefined' && process.versions?.node)
          return 'the Node runtime has no WebSocket that sends the session cookie: grok-core perf bench runs it';
        return undefined;
      }});
  }
});
