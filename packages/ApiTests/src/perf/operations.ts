// The catalog of server operations that `grok-core perf bench` times one at a time and `perf stress` mixes
// into journeys (perf/journeys). Every operation runs as the user of its context, so it must not rely on
// anything a process keeps for one user (grok.shell.user, cached entities of another user).
import type * as _grok from 'datagrok-api/grok';
import type * as _DG from 'datagrok-api/dg';
declare let grok: typeof _grok, DG: typeof _DG;

export interface PerfContext {
  /** The number of the virtual user, from 0. */
  user: number;
  /** A name no other call of any user has: entities a call creates are named with it. */
  uid(prefix: string): string;
  /** Seeded: the same seed gives the same sequence. */
  random(): number;
  /** A route the JS API has no method for, as this user. */
  api(method: string, path: string, body?: unknown): Promise<any>;
}

/** What a run leaves behind, removed after the timing. */
export type Leftover = (() => Promise<unknown>) | void;

export interface Operation<S = any> {
  name: string;
  description: string;
  /** Packages the operation reads (published by `perf stress` and `perf bench`). */
  needs?: string[];
  /** Runs as the stack's admin whoever the user is: an ordinary user may not do it (create a group). */
  admin?: boolean;
  /** Too slow for every test run: `grok test` runs it in benchmark mode only. */
  heavy?: boolean;
  /** Once per user before the first run; not timed. */
  setup?(ctx: PerfContext): Promise<S>;
  /** Timed. Throws when the server's answer is wrong, and leaves nothing behind but what it returns. */
  run(ctx: PerfContext, state: S): Promise<Leftover>;
  /** Once per user after the last run; not timed. */
  cleanup?(ctx: PerfContext, state: S): Promise<void>;
  /** file:line of the definition. */
  source: string;
}

export const operations: Operation[] = [];

function op<S>(o: Omit<Operation<S>, 'source'>): void {
  const line = new Error().stack?.split('\n')[2]?.match(/(src\/perf\/[^:)]+:\d+)/)?.[1] ?? 'src/perf/operations.ts';
  operations.push({...o, source: `packages/ApiTests/${line}`});
}

function check(ok: boolean, what: string): void {
  if (!ok)
    throw new Error(what);
}

/** [rows] rows of an id, two numbers, a category and a short text, the same for the same random sequence. */
export function makeTable(random: () => number, name: string, rows: number): _DG.DataFrame {
  const ids = new Int32Array(rows), x = new Float32Array(rows), y = new Float32Array(rows);
  const cats = ['alpha', 'beta', 'gamma', 'delta', 'epsilon'];
  const cat: string[] = new Array(rows), text: string[] = new Array(rows);
  for (let i = 0; i < rows; i++) {
    ids[i] = i;
    x[i] = random() * 100;
    y[i] = x[i] * 0.5 + random() * 10;
    cat[i] = cats[i % cats.length];
    text[i] = `row ${i} ${Math.floor(random() * 1e6).toString(36)}`;
  }
  const df = DG.DataFrame.fromColumns([DG.Column.fromInt32Array('id', ids), DG.Column.fromFloat32Array('x', x),
    DG.Column.fromFloat32Array('y', y), DG.Column.fromStrings('category', cat), DG.Column.fromStrings('text', text)]);
  df.name = name;
  return df;
}

async function uploadTable(df: _DG.DataFrame): Promise<_DG.TableInfo> {
  const info = df.getTableInfo();
  await grok.dapi.tables.uploadDataFrame(df);
  return await grok.dapi.tables.save(info);
}

async function saveProject(ctx: PerfContext, df: _DG.DataFrame): Promise<_DG.Project> {
  const project = DG.Project.create();
  project.name = ctx.uid('perf_project');
  project.addChild(await uploadTable(df));
  return await grok.dapi.projects.save(project);
}

const allUsers = async (): Promise<_DG.Group> => await grok.dapi.groups.filter('name = "All users"').first();

// ---------- startup and the session ----------

op({name: 'startup', description: 'The data the client asks for when it starts: settings, permissions, the user',
  async run(ctx) {
    const data = await ctx.api('GET', '/admin/startup_data');
    check(!!data && typeof data === 'object', 'no startup data');
  }});

op({name: 'users.current', description: 'The current user',
  async run() { check(!!(await grok.dapi.users.current())?.id, 'no current user'); }});

op({name: 'packages.list', description: 'The installed packages, as the client lists them at startup',
  async run() { check((await grok.dapi.packages.list()).length > 0, 'no packages'); }});

// ---------- browsing ----------

op({name: 'tables.list', description: 'A page of 50 tables the user can see',
  async run() { await grok.dapi.tables.by(50).list(); }});

op({name: 'tables.search', description: 'Tables whose name has a few letters, a page of 20',
  async run(ctx) { await grok.dapi.tables.filter(`name like "%${'aeiou'[Math.floor(ctx.random() * 5)]}%"`).by(20).list(); }});

op({name: 'projects.list', description: 'A page of 50 projects the user can see',
  async run() { await grok.dapi.projects.by(50).list(); }});

op({name: 'groups.list', description: 'A page of 50 groups',
  async run() { check((await grok.dapi.groups.by(50).list()).length > 0, 'no groups'); }});

op({name: 'users.list', description: 'A page of 50 users',
  async run() { check((await grok.dapi.users.by(50).list()).length > 0, 'no users'); }});

op({name: 'connections.list', description: 'A page of 50 connections',
  async run() { await grok.dapi.connections.by(50).list(); }});

op({name: 'files.list', description: 'The files of a package folder',
  async run() { check((await grok.dapi.files.list('System:AppData/ApiTests/datasets', false)).length > 0, 'no files'); }});

op({name: 'files.readCsv', description: 'Read a CSV of 5,850 rows from a package folder into a table',
  async run() { check((await grok.dapi.files.readCsv('System:AppData/ApiTests/datasets/demog.csv')).rowCount === 5850, 'wrong row count'); }});

// ---------- tables and projects ----------

op<{df: _DG.DataFrame}>({name: 'tables.upload', description: 'Upload a table of 100,000 rows and 5 columns',
  async setup(ctx) { return {df: makeTable(ctx.random, 'perf_upload', 100_000)}; },
  async run(ctx, s) {
    s.df.name = ctx.uid('perf_upload');
    s.df.id = crypto.randomUUID();
    const info = await uploadTable(s.df);
    check(!!info?.id, 'the table was not saved');
    return () => grok.dapi.tables.delete(info);
  }});

op<{info: _DG.TableInfo}>({name: 'tables.download', description: 'Download a table of 100,000 rows and 5 columns',
  async setup(ctx) { return {info: await uploadTable(makeTable(ctx.random, ctx.uid('perf_download'), 100_000))}; },
  async run(_, s) { check((await grok.dapi.tables.getTable(s.info.id)).rowCount === 100_000, 'wrong row count'); },
  async cleanup(_, s) { await grok.dapi.tables.delete(s.info); }});

op<{df: _DG.DataFrame}>({name: 'projects.save', description: 'Save a project with one table of 100,000 rows',
  async setup(ctx) { return {df: makeTable(ctx.random, 'perf_project_table', 100_000)}; },
  async run(ctx, s) {
    s.df.name = ctx.uid('perf_project_table');
    s.df.id = crypto.randomUUID();
    const p = await saveProject(ctx, s.df);
    check(!!p?.id, 'the project was not saved');
    return async () => {
      for (const child of p.children)
        if (child instanceof DG.TableInfo)
          await grok.dapi.tables.delete(child);
      await grok.dapi.projects.delete(p);
    };
  }});

op<{project: _DG.Project}>({name: 'projects.open', description: 'Find a project and download its table of 100,000 rows',
  async setup(ctx) { return {project: await saveProject(ctx, makeTable(ctx.random, ctx.uid('perf_open'), 100_000))}; },
  async run(_, s) {
    const p = await grok.dapi.projects.find(s.project.id);
    const table = p.children.find((c) => c instanceof DG.TableInfo) as _DG.TableInfo;
    check(!!table, 'the project has no table');
    check((await grok.dapi.tables.getTable(table.id)).rowCount === 100_000, 'wrong row count');
  },
  async cleanup(_, s) { await grok.dapi.projects.delete(s.project); }});

// ---------- sharing ----------

op<{info: _DG.TableInfo}>({name: 'permissions.get', description: 'Who may view and edit a table',
  async setup(ctx) { return {info: await uploadTable(makeTable(ctx.random, ctx.uid('perf_perm'), 10))}; },
  async run(_, s) { check(!!(await grok.dapi.permissions.get(s.info)), 'no permissions'); },
  async cleanup(_, s) { await grok.dapi.tables.delete(s.info); }});

op<{info: _DG.TableInfo}>({name: 'permissions.check', description: 'May the user edit a table',
  async setup(ctx) { return {info: await uploadTable(makeTable(ctx.random, ctx.uid('perf_check'), 10))}; },
  async run(_, s) { check(await grok.dapi.permissions.check(s.info, 'Edit'), 'the owner may not edit'); },
  async cleanup(_, s) { await grok.dapi.tables.delete(s.info); }});

op<{info: _DG.TableInfo, group: _DG.Group}>({name: 'share', description: 'Share a table with All users to view',
  async setup(ctx) { return {info: await uploadTable(makeTable(ctx.random, ctx.uid('perf_share'), 10)), group: await allUsers()}; },
  async run(_, s) {
    await grok.dapi.permissions.grant(s.info, s.group, false);
    return () => grok.dapi.permissions.revoke(s.info, s.group);
  },
  async cleanup(_, s) { await grok.dapi.tables.delete(s.info); }});

// ---------- files and settings ----------

op({name: 'files.write', description: 'Write a text file of 10 KB',
  async run(ctx) {
    const path = `System:AppData/ApiTests/perf/${ctx.uid('file')}.txt`;
    await grok.dapi.files.writeAsText(path, 'x'.repeat(10_000));
    return () => grok.dapi.files.delete(path);
  }});

op<{path: string}>({name: 'files.read', description: 'Read a text file of 10 KB',
  async setup(ctx) {
    const path = `System:AppData/ApiTests/perf/${ctx.uid('read')}.txt`;
    await grok.dapi.files.writeAsText(path, 'x'.repeat(10_000));
    return {path};
  },
  async run(_, s) {
    const text = await grok.dapi.files.readAsText(s.path);
    check(text.length === 10_000, `read ${text.length} characters of 10,000: ${text.slice(0, 60)}`);
  },
  async cleanup(_, s) { await grok.dapi.files.delete(s.path); }});

op<{name: string}>({name: 'settings.write', description: 'Store a value in the user\'s settings and read it back',
  async setup(ctx) { return {name: ctx.uid('perf_settings')}; },
  async run(ctx, s) {
    const value = String(ctx.random());
    await grok.dapi.userDataStorage.postValue(s.name, 'key', value);
    check(await grok.dapi.userDataStorage.getValue(s.name, 'key') === value, 'wrong value');
  },
  async cleanup(_, s) { await grok.dapi.userDataStorage.remove(s.name, 'key'); }});

// ---------- queries ----------

// The DBTests queries the Benchmarks job times (DBTests: Performance, Sequential and Parallel select 1).
const query = (fn: string, rows: number) => async (): Promise<void> => {
  const df: _DG.DataFrame = await grok.functions.call(`DbTests:${fn}`);
  check(df.rowCount === rows, `${df.rowCount} rows, not ${rows}`);
};

op({name: 'query.select1', description: 'SELECT 1 through grok_connect: the cost of a query call itself', needs: ['DBTests'],
  run: query('SimpleSelect', 1)});

op({name: 'query.normal', description: 'A table of 71,000 rows and 10 columns through grok_connect', needs: ['DBTests'],
  run: query('PostgresqlTableNormal', 71_000)});

op({name: 'query.wide', description: 'A table of 1,000 rows and 11 columns through grok_connect', needs: ['DBTests'],
  run: query('PostgresqlTableWide', 1_000)});

op({name: 'query.long', description: 'A table of 10,000,000 rows and one column through grok_connect', needs: ['DBTests'], heavy: true,
  run: query('PostgresqlTableLong', 10_000_000)});

op<{connection: _DG.DataConnection}>({name: 'query.builder', description: 'A built query: join, aggregate, group and sort northwind products',
  needs: ['DBTests'],
  async setup() { return {connection: await grok.functions.eval('DbTests:PostgresTest')}; },
  async run(_, s) {
    const df = await s.connection.buildQuery('products').leftJoin('categories', ['categoryid'], ['categoryid'])
      .max('unitprice', 'max price').groupBy(['categoryname', 'unitprice']).sortBy('unitprice', false).build().executeTable();
    check(df.rowCount === 73, `${df.rowCount} rows, not 73`);
  }});

op<{connection: _DG.DataConnection}>({name: 'query.table', description: 'Read 77 rows of northwind products through grok_connect',
  needs: ['DBTests'],
  async setup() { return {connection: await grok.functions.eval('DbTests:PostgresTest')}; },
  async run(_, s) { check((await s.connection.buildQuery('products').build().executeTable()).rowCount === 77, 'wrong row count'); }});

// ---------- functions ----------

op({name: 'funccalls.save', description: 'Run a function on the client and save the call with its inputs',
  async run() {
    const call = await (await grok.functions.eval('Sin') as _DG.Func).prepare({x: 0.5}).call();
    call.newId();
    const saved = await grok.dapi.functions.calls.save(call);
    check(saved.inputs['x'] === 0.5, 'the input was not saved');
    return () => grok.dapi.functions.calls.delete(saved);
  }});

// ---------- administration ----------

op({name: 'groups.create', description: 'Create a group, then delete it', admin: true,
  async run(ctx) {
    const group = await grok.dapi.groups.createNew(ctx.uid('perf_group'));
    check(!!group?.id, 'the group was not created');
    return () => grok.dapi.groups.delete(group);
  }});
