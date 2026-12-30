// Every operation of the catalog as a test: once, as the user running the tests, with its checks, so `grok test`
// and CI see an operation break. `grok-core perf bench` measures the same operations; there is no second list.
import type * as _grok from 'datagrok-api/grok';
declare let grok: typeof _grok;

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
    // A test checks the whole result.
    decode: () => true,
    // The routes the JS API has no method for (startup_data), as the client calls them.
    api: async (method, path, body, auth) => {
      const bytes = body instanceof Uint8Array;
      // credentials 'omit': a login or logout here must not set or clear the browser's own session cookie, which the
      // tab's sockets use.
      const r = await fetch(`${grok.dapi.root}${path}`, {method, credentials: 'omit',
        headers: {'Authorization': auth ?? grok.dapi.token, 'Content-Type': bytes ? 'application/octet-stream' : 'application/json'},
        body: body === undefined ? undefined : bytes ? body as any : JSON.stringify(body)});
      // The server's answer goes with the status: a test shows the message alone.
      if (!r.ok)
        throw new Error(`${method} ${path}: HTTP ${r.status}: ${(await r.text().catch(() => '')).slice(0, 1000)}`);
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
    // Not benchmark tests: the test's time includes its setup and cleanup. grok-core perf bench times the operations.
    }, {timeout: 120_000,
      get skipReason() {
        if (op.heavy)
          return 'heavy: grok-core perf bench runs it';
        if (op.perfStack)
          return 'logs in with the password grok-core perf gives its users: grok-core perf bench runs it';
        if (op.socket && typeof process !== 'undefined' && process.versions?.node)
          return 'the Node runtime has no WebSocket that sends the session cookie: grok-core perf bench runs it';
        return undefined;
      }});
  }
});
