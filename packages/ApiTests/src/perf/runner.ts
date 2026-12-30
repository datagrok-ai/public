// The runner behind `grok-core perf`: lists the catalog, times operations one at a time (bench), plays journeys
// as many users at once (load), and fills a database from a spec (generate). It writes one JSON line per event.
//   node --import tsx --import ./node-test-loader/register.mjs src/perf/runner.ts --mode=<mode> ...
import {readFileSync, readdirSync} from 'fs';
import {createInterface} from 'readline';
import {dirname, join} from 'path';
import {fileURLToPath, pathToFileURL} from 'url';
import {monitorEventLoopDelay} from 'perf_hooks';
import NodeSocket from 'ws';
import yargs from 'yargs';
import {hideBin} from 'yargs/helpers';

import {Leftover, Operation, PerfContext, operations} from './operations';
import {Journey, loadJourneys, pick, stepOp, stepOps, thinkMs} from './journeys';
import {closeEvents, emit, openEvents, seeded} from './events';

const here = dirname(fileURLToPath(import.meta.url));
export const PERF_DIR = join(here, '..', '..', 'perf');

const args = yargs(hideBin(process.argv))
  .option('mode', {choices: ['catalog', 'bench', 'load', 'generate'] as const, demandOption: true})
  .option('apiUrl', {type: 'string'})
  .option('token', {type: 'string', default: process.env.PERF_ADMIN_TOKEN,
    describe: 'The admin session token (default $PERF_ADMIN_TOKEN): the user of a bench without --tokensFile, and of the admin operations'})
  .option('tokensFile', {type: 'string', describe: 'One session token per line, one per virtual user'})
  .option('users', {type: 'string', describe: 'The users of the tokens file this process plays: <from>-<to>, from 0'})
  .option('ops', {type: 'string', describe: 'bench: comma-separated operations'})
  .option('iterations', {type: 'number', default: 20})
  .option('warmup', {type: 'number', default: 3})
  .option('journeys', {type: 'string', default: 'all', describe: 'load: comma-separated journeys, or all'})
  .option('think', {type: 'number',
    describe: 'load: seconds between steps for every journey, instead of theirs; 0: each step when the last ends'})
  .option('duration', {type: 'number', default: 60, describe: 'load: seconds'})
  .option('seed', {type: 'number', default: 1})
  .option('spec', {type: 'string', describe: 'generate: the spec file'})
  .option('out', {type: 'string', describe: 'The events file (JSON lines); stdout when not given'})
  .option('decode', {choices: ['all', 'sample'] as const, default: 'all',
    describe: 'all: every query result is decoded into a table; ' +
      'sample: the first of each function in the process and every 20th after, the rest only received'})
  .option('sync', {type: 'boolean', default: false, describe: 'bench: wait for a line on stdin at the start and end of every measured window'})
  .strict()
  .parseSync();

/** The control lines `grok-core` reads on stdout, whatever the events file. */
function control(event: object): void {
  process.stdout.write(`PERF ${JSON.stringify({time: Date.now(), ...event})}\n`);
}

const stdinLines = createInterface({input: process.stdin})[Symbol.asyncIterator]();

async function handshake(event: object): Promise<void> {
  emit(event);
  if (!args.sync)
    return;
  control(event);
  await stdinLines.next();
}

interface User { index: number; token: string; ctx: PerfContext; states: Map<string, unknown>;
  /** What ctx.decode answered during the step, if it was asked: a step that only received is marked. */
  decoded?: boolean; }

const DECODE_EVERY = 20;
const decodeCalls = new Map<string, number>();
function shouldDecode(what: string): boolean {
  const n = decodeCalls.get(what) ?? 0;
  decodeCalls.set(what, n + 1);
  return args.decode === 'all' || n % DECODE_EVERY === 0;
}

let als: {run<R>(store: unknown, f: () => R): R};
const runAs = <R>(u: User, f: () => Promise<R>): Promise<R> => als.run({token: u.token}, f);

let calls = 0;

async function makeUser(index: number, token: string): Promise<User> {
  const api = async (method: string, path: string, body?: unknown, auth?: string): Promise<any> => {
    // The JS API has no method for some of the routes the client calls (startup_data), so the request is made here.
    const bytes = body instanceof Uint8Array;
    const r = await fetch(`${args.apiUrl}${path}`, {method,
      headers: {'Authorization': auth ?? token, 'Content-Type': bytes ? 'application/octet-stream' : 'application/json'},
      body: body === undefined ? undefined : bytes ? body as any : JSON.stringify(body)});
    if (!r.ok) {
      const answer = await r.text().catch((e) => `(the answer could not be read: ${e})`);
      throw httpError(`${method} ${path}: HTTP ${r.status}`, answer);
    }
    // The server sends JSON as octet-stream too (startup_data): what parses is JSON, the rest of octet-stream bytes (d42).
    const buf = new Uint8Array(await r.arrayBuffer()), text = new TextDecoder().decode(buf);
    try {
      return text ? JSON.parse(text) : null;
    }
    catch (_) {
      return /octet-stream/.test(r.headers.get('content-type') ?? '') ? buf : text;
    }
  };
  // The server reads a socket's session from the auth cookie only. Node's own WebSocket fails here: the JS API's runtime
  // replaces the Event classes it dispatches.
  const socket = (path: string): WebSocket => new NodeSocket(`${args.apiUrl!.replace(/^http/, 'ws')}/${path}`,
    {headers: {'Cookie': `auth=${encodeURIComponent(token)}`}}) as unknown as WebSocket;
  const random = seeded(args.seed * 100_003 + index);
  const user: User = {index, token, states: new Map(), ctx: {user: index, random, api, socket,
    uid: (prefix) => `${prefix}_${index}_${process.pid}_${++calls}_${Math.floor(random() * 1e9).toString(36)}`,
    decode: (what) => user.decoded = shouldDecode(what)}};
  return user;
}

function tokens(): string[] {
  const all = args.tokensFile ? readFileSync(args.tokensFile, 'utf8').split('\n').map((t) => t.trim()).filter(Boolean) : [args.token!];
  if (!args.users)
    return all;
  const [from, to] = args.users.split('-').map(Number);
  return all.slice(from, to + 1);
}

/** What an event keeps of a failed call's answer. */
const BODY_MAX = 2048;
/** What an event keeps of a failure's detail, the answer included. */
const DETAIL_MAX = 8192;

/** An HTTP failure: the message is the request and its status, [detail] the server's answer. */
function httpError(message: string, body: string): Error {
  const detail = body.length > BODY_MAX ? `${body.slice(0, BODY_MAX)}... (${body.length} characters)` : body;
  return Object.assign(new Error(message), {detail});
}

/** A failure in one short line: the `error` of an event. */
const errorText = (e: unknown): string =>
  String((e as any)?.message ?? e).replace(/\s+/g, ' ').trim().slice(0, 300);

/** The rest of a failure, for the `detail` of an event: the server's answer to a failed request, and the error's own
 * text, stack and fields (the JS API's errors carry the server's message and the Dart stack in them). */
function errorDetail(e: unknown): string | undefined {
  const parts: string[] = [];
  const x = e as any;
  if (typeof x?.detail === 'string' && x.detail)
    parts.push(`the server answered: ${x.detail}`);
  const text = x instanceof Error ? x.stack ?? `${x.name}: ${x.message}` : typeof x === 'string' ? x : json(x);
  if (text)
    parts.push(text);
  if (x && typeof x === 'object') {
    const own = Object.fromEntries(Object.entries(x).filter(([k]) => !['detail', 'message', 'stack'].includes(k)));
    if (Object.keys(own).length)
      parts.push(json(own));
  }
  const detail = parts.join('\n').slice(0, DETAIL_MAX);
  return detail && detail !== errorText(e) ? detail : undefined;
}

function json(x: unknown): string {
  try {
    return JSON.stringify(x) ?? String(x);
  } catch {
    return String(x);
  }
}

/** The fields of an event for a failure: `error`, one short line, and `detail` when there is more. */
function failure(e: unknown, prefix = ''): {error: string; detail?: string} {
  const detail = errorDetail(e);
  return {error: prefix + errorText(e), ...(detail ? {detail} : {})};
}

let admin: User | undefined;

/** Who makes the calls of [op] for [u]: [u], or for an admin operation the admin with [u]'s names and state. */
const actor = (u: User, op: Operation): User => !op.admin ? u
  : admin ? {...u, token: admin.token, ctx: {...u.ctx, api: admin.ctx.api, socket: admin.ctx.socket}} : fail(`${op.name} runs as admin: the runner needs --token`);

async function state(u: User, op: Operation): Promise<unknown> {
  if (!u.states.has(op.name)) {
    const start = Date.now();
    const a = actor(u, op);
    u.states.set(op.name, op.setup ? await runAs(a, () => op.setup!(a.ctx)) : undefined);
    emit({type: 'setup', user: u.index, op: op.name, ms: Date.now() - start});
  }
  return u.states.get(op.name);
}

async function cleanup(u: User, name: string): Promise<void> {
  if (!u.states.has(name)) return;
  const s = u.states.get(name), op = operations.find((o) => o.name === name)!;
  u.states.delete(name);
  try {
    const a = actor(u, op);
    await runAs(a, async () => { await op.cleanup?.(a.ctx, s); });
  }
  catch (e) {
    emit({type: 'cleanup_failed', user: u.index, op: name, ...failure(e)});
  }
}

async function cleanupAll(u: User): Promise<void> {
  for (const name of [...u.states.keys()])
    await cleanup(u, name);
}

function findOps(names: string): Operation[] {
  return names.split(',').map((n) => operations.find((o) => o.name === n.trim()) ??
    fail(`no operation ${n}; grok-core perf catalog lists them`));
}

function fail(message: string): never {
  throw new Error(message);
}

// ---------- bench ----------

async function bench(u: User): Promise<void> {
  for (const op of findOps(args.ops ?? fail('--ops is required'))) {
    await runAs(actor(u, op), async () => {
      const s = await state(u, op);
      const ctx = actor(u, op).ctx;
      for (let i = 0; i < args.warmup; i++) {
        try {
          const leftover = await op.run(ctx, s, await op.before?.(ctx, s));
          await leftover?.();
        }
        catch (e) {
          emit({type: 'warmup_failed', op: op.name, i, ...failure(e)});
        }
      }
      // Nothing but the timed calls reaches the server between the two: the leftovers go after the window.
      const leftovers: Leftover[] = [], fresh: unknown[] = [];
      if (op.before)
        for (let i = 0; i < args.iterations; i++)
          fresh.push(await op.before(ctx, s));
      await handshake({type: 'window', phase: 'start', op: op.name});
      for (let i = 0; i < args.iterations; i++) {
        const start = performance.now(), at = Date.now();
        try {
          leftovers.push(await op.run(ctx, s, fresh[i]));
          emit({type: 'sample', op: op.name, i, at, end: Date.now(), ms: performance.now() - start, ok: true});
        }
        catch (e) {
          // The time before the failure's detail is made.
          const ms = performance.now() - start;
          emit({type: 'sample', op: op.name, i, at, end: Date.now(), ms, ok: false, ...failure(e)});
        }
      }
      await handshake({type: 'window', phase: 'end', op: op.name});
      for (const leftover of leftovers)
        await leftover?.();
    });
    // Its sockets and fixtures go before the next operation is timed.
    await cleanup(u, op.name);
  }
}

// ---------- load ----------

const sleep = (ms: number): Promise<void> => new Promise((r) => setTimeout(r, Math.max(0, ms)));

/** How long after the window a call may still run before the run gives up on it. */
const STUCK_MS = 120_000;
/** The call each user is in: what a run that gives up records as failed. */
const inflight = new Map<number, {journey: string; session: number; op: string; due: number; at: number; t0: number}>();
/** Set when the run gave up: a call that returns after it is not recorded again. */
let stopped = false;

/** One virtual user: sessions of journeys picked by weight, each step at its time after the one before. */
async function play(u: User, journeys: Journey[], until: number): Promise<void> {
  const random = seeded(args.seed * 7919 + u.index);
  // Users start at different moments of the first think time, not all at once.
  let due = Date.now() + random() * thinkMs(journeys[0].think, random);
  let session = 0;
  while (due < until) {
    const journey = pick(journeys, random);
    session++;
    let ran = false;
    for (const step of journey.steps) {
      if (step.chance < 1 && random() >= step.chance)
        continue;
      ran = true;
      const name = stepOp(step, random);
      const op = operations.find((o) => o.name === name)!;
      for (let r = 0; r < step.repeat; r++) {
        const think = thinkMs(step.think ?? journey.think, random);
        due += think;
        // Closed loop (no think time): the step would start now, which may be past the window.
        if ((think ? due : Math.max(due, Date.now())) >= until)
          return;
        const s = u.states.get(op.name);
        let fresh: unknown, failed: {error: string; detail?: string} | undefined;
        try {
          fresh = await runAs(actor(u, op), async () => await op.before?.(actor(u, op).ctx, s));
        }
        catch (e) {
          failed = failure(e, 'before the call: ');
        }
        // No think time: the step starts when it is ready, after the one before and its own preparation.
        if (!think)
          due = Math.max(due, Date.now());
        await sleep(due - Date.now());
        const started = Date.now(), t0 = performance.now();
        let leftover: Leftover = undefined, ms = 0;
        inflight.set(u.index, {journey: journey.name, session, op: op.name, due, at: started, t0});
        if (!failed)
          try {
            leftover = await runAs(actor(u, op), () => op.run(actor(u, op).ctx, s, fresh));
          }
          catch (e) {
            failed = failure(e);
          }
        inflight.delete(u.index);
        if (stopped)
          return;
        ms = performance.now() - t0;
        // at and end: the wall clock when the call started and ended, to match the server's log to the step.
        const decoded = actor(u, op).decoded;
        actor(u, op).decoded = undefined;
        emit({type: 'step', user: u.index, journey: journey.name, session, op: op.name, due, late: started - due,
          at: started, end: Date.now(), ms, ok: !failed, ...(decoded === false ? {decoded} : {}), ...failed});
        // Removing what the step made is not part of it, but it keeps the user's next step waiting, as a real user's would.
        try {
          await runAs(actor(u, op), async () => { await leftover?.(); });
        }
        catch (e) {
          emit({type: 'cleanup_failed', user: u.index, op: op.name, ...failure(e)});
        }
      }
    }
    // A session whose every step was left out by chance still takes the user's time: the loop moves on.
    if (!ran) {
      due += thinkMs(journey.think, random);
      await sleep(Math.max(1, due - Date.now()));
    }
  }
}

async function load(users: User[]): Promise<void> {
  const journeys = loadJourneys(join(PERF_DIR, 'journeys'), args.journeys, operations, args.think);
  // What a step needs exists before the window: a setup inside it would make the step late and its requests count.
  const needed = [...new Set(journeys.flatMap((j) => j.steps.flatMap(stepOps)))].map((n) => operations.find((o) => o.name === n)!);
  const ready: User[] = [];
  await Promise.all(users.map(async (u) => {
    try {
      for (const op of needed)
        await state(u, op);
      ready.push(u);
    }
    catch (e) {
      emit({type: 'user_failed', user: u.index, ...failure(e, 'setup: ')});
    }
  }));
  await handshake({type: 'window', phase: 'start'});
  const until = Date.now() + args.duration * 1000;
  // The runner's own load: a busy event loop delays every step it plays, and the delay counts as the server's.
  const lag = monitorEventLoopDelay({resolution: 10});
  lag.enable();
  const cpu = process.cpuUsage();
  const wall = performance.now();
  emit({type: 'load', phase: 'start', users: ready.map((u) => u.index), journeys: journeys.map((j) => j.name), until});
  const played = Promise.all(ready.map((u) => play(u, journeys, until)
    .catch((e) => emit({type: 'user_failed', user: u.index, ...failure(e)}))));
  let timer: ReturnType<typeof setTimeout> | undefined;
  const gaveUp = new Promise<boolean>((r) => {
    timer = setTimeout(() => r(true), until + STUCK_MS - Date.now());
  });
  if (await Promise.race([played.then(() => false), gaveUp]))
    giveUp();
  clearTimeout(timer);
  lag.disable();
  const used = process.cpuUsage(cpu);
  const mem = process.memoryUsage();
  emit({type: 'runner', pid: process.pid, users: ready.length,
    cpu_pct: Math.round(100 * (used.user + used.system) / 1000 / (performance.now() - wall)),
    lag_p99_ms: Math.round(lag.percentile(99) / 1e6), lag_max_ms: Math.round(lag.max / 1e6),
    heap_mib: Math.round(mem.heapUsed / 2 ** 20), rss_mib: Math.round(mem.rss / 2 ** 20)});
  emit({type: 'load', phase: 'end'});
  await handshake({type: 'window', phase: 'end'});
  // A user whose call never returned may never clean up either.
  const cleaned = Promise.all(users.map((u) => runAs(u, () => cleanupAll(u))));
  if (!stopped)
    await cleaned;
  else
    await Promise.race([cleaned, sleep(30_000)]);
}

/** The calls still running long after the window: each is a failed step, and the run ends without them. */
function giveUp(): void {
  stopped = true;
  const now = Date.now();
  for (const [user, c] of inflight) {
    emit({type: 'step', user, journey: c.journey, session: c.session, op: c.op, due: c.due, late: c.at - c.due,
      at: c.at, end: now, ms: performance.now() - c.t0, ok: false, stuck: true,
      error: `no answer in ${Math.round((now - c.at) / 1000)} s: still running ${STUCK_MS / 1000} s after the window`});
  }
  emit({type: 'stuck', users: [...inflight.keys()], ops: [...new Set([...inflight.values()].map((c) => c.op))]});
}

// ---------- main ----------

async function main(): Promise<void> {
  if (args.out)
    openEvents(args.out);
  if (args.mode === 'catalog') {
    const dir = join(PERF_DIR, 'journeys');
    const names = readdirSync(dir).filter((f) => f.endsWith('.yaml')).map((f) => f.replace(/\.yaml$/, ''));
    const journeys = loadJourneys(dir, names.join(','), operations);
    process.stdout.write(JSON.stringify({
      operations: operations.map((o) => ({name: o.name, description: o.description, needs: o.needs ?? [], admin: !!o.admin, heavy: !!o.heavy,
        source: o.source})),
      journeys: journeys.map((j) => ({name: j.name, description: j.description, weight: j.weight, think: j.think,
        file: j.file, all: j.all,
        steps: j.steps.map((s) => stepOps(s).join('|'))})),
    }, null, 2) + '\n');
    return;
  }
  const {startDatagrok, datagrokAsyncLocalStorage} = await import('datagrok-api/datagrok');
  als = datagrokAsyncLocalStorage as any;
  // No process-wide token: it would win over each user's, and every request would go as that one user. Detached
  // keeps no state of one user (startup data) for the others.
  await als.run({token: args.token ?? tokens()[0]}, () => startDatagrok({apiUrl: args.apiUrl!, detached: true}));
  const loader = await import(pathToFileURL(join(here, '..', '..', 'node-test-loader', 'register.mjs')).href);
  loader.bindRuntimeGlobals();
  if (args.mode === 'generate') {
    const {generate} = await import('./generate');
    await generate({spec: args.spec ?? fail('--spec is required'), seed: args.seed, admin: await makeUser(-1, args.token!),
      users: await Promise.all(tokens().map((t, i) => makeUser(i, t))), runAs: (u, f) => runAs(u as User, f)});
  }
  else {
    admin = args.token ? await makeUser(-1, args.token) : undefined;
    const all = args.tokensFile ? tokens() : [args.token!];
    const users = await Promise.all(all.map((t, i) => makeUser(Number(args.users?.split('-')[0] ?? 0) + i, t)));
    emit({type: 'start', mode: args.mode, pid: process.pid, users: users.length});
    if (args.mode === 'bench')
      await bench(users[0]);
    else
      await load(users);
  }
  emit({type: 'end'});
}

main().then(() => closeEvents().then(() => process.exit(0)), (e) => {
  emit({type: 'fatal', ...failure(e)});
  console.error(e);
  closeEvents().then(() => process.exit(2));
});

