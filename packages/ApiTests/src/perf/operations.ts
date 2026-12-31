// The catalog of server operations that `grok-core perf bench` times one at a time and `perf stress` mixes
// into journeys (perf/journeys). Every operation runs as the user of its context, so it must not rely on
// anything a process keeps for one user (grok.shell.user, cached entities of another user).
import type * as _grok from 'datagrok-api/grok';
import type * as _DG from 'datagrok-api/dg';
declare let grok: typeof _grok, DG: typeof _DG;

import {zip} from './zip';
import {startupOperations} from './startup';
import {dashboardOperations} from './dashboard';

export interface PerfContext {
  /** The number of the virtual user, from 0. */
  user: number;
  /** A name no other call of any user has: entities a call creates are named with it. */
  uid(prefix: string): string;
  /** Seeded: the same seed gives the same sequence. */
  random(): number;
  /** A route the JS API has no method for, as this user: JSON, bytes (an octet-stream answer), or the text; [auth] instead of
   * the user's session. */
  api(method: string, path: string, body?: unknown, auth?: string): Promise<any>;
  /** A WebSocket to the server's [path] (`admin/events/stream`), as this user. */
  socket(path: string): WebSocket;
  /** Whether this call decodes the result of [what] (a function) into a table, or only receives it (`receiveOnly`):
   * `--decode=all`, or the first call of each in the process and every 20th after (`--decode=sample`). Decoding costs
   * the load generator more CPU than the server spends; a sample still checks that what the server sends reads. */
  decode(what: string): boolean;
}

/** What a run leaves behind, removed after the timing. */
export type Leftover = (() => Promise<unknown>) | void;

export interface Operation<S = any, B = any> {
  name: string;
  description: string;
  /** Packages the operation reads (published by `perf stress` and `perf bench`). */
  needs?: string[];
  /** Runs as the stack's admin whoever the user is: an ordinary user may not do it (create a group). */
  admin?: boolean;
  /** Too slow for a test run: `grok test` skips it, and only `grok-core perf bench` runs it. */
  heavy?: boolean;
  /** Opens WebSockets (ctx.socket): the Node test runtime has none that sends the session cookie. */
  socket?: boolean;
  /** Needs the stack grok-core perf builds: its users' passwords are their logins. */
  perfStack?: boolean;
  /** Once per user before the first run; not timed. */
  setup?(ctx: PerfContext): Promise<S>;
  /** Before every call, not timed: what one call uses up, such as a table shared for the first time. A bench makes
   * them all before its window; a journey in the user's think time. */
  before?(ctx: PerfContext, state: S): Promise<B>;
  /** Timed. Throws when the server's answer is wrong, and leaves nothing behind but what it returns. */
  run(ctx: PerfContext, state: S, fresh: B): Promise<Leftover>;
  /** Once per user after the last run; not timed. */
  cleanup?(ctx: PerfContext, state: S): Promise<void>;
  /** file:line of the definition. */
  source: string;
}

export const operations: Operation[] = [];

function op<S, B = undefined>(o: Omit<Operation<S, B>, 'source'>): void {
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

// The upload saves the table's info too: its id is the frame's from then on.
async function uploadTable(df: _DG.DataFrame): Promise<_DG.TableInfo> {
  await grok.dapi.tables.uploadDataFrame(df);
  return df.getTableInfo();
}

async function saveProject(ctx: PerfContext, df: _DG.DataFrame): Promise<_DG.Project> {
  const project = DG.Project.create();
  project.name = ctx.uid('perf_project');
  project.addChild(await uploadTable(df));
  return await grok.dapi.projects.save(project);
}

const allUsers = async (): Promise<_DG.Group> => await grok.dapi.groups.filter('name = "All users"').first();

// ---------- startup and the session ----------

// Kept for the history it has: one request with both halves. The tab's real sequence is startup.tab (startup.ts).
op({name: 'startup', description: 'The startup data in one request, both halves: settings, functions, permissions, the user',
  async run(ctx) {
    const data = await ctx.api('GET', '/admin/startup_data');
    check(!!data && typeof data === 'object', 'no startup data');
    return endSession(ctx, data);
  }});

op({name: 'users.current', description: 'The current user',
  async run() { check(!!(await grok.dapi.users.current())?.id, 'no current user'); }});

const bearer = (token: string): string => token.startsWith('Bearer ') ? token : `Bearer ${token}`;

/** Startup data with a token refresh starts a session and leaves the old one: the new one ends after the timing. */
export const endSession = (ctx: PerfContext, data: any): Leftover =>
  data?.token ? () => ctx.api('POST', '/users/logout', undefined, bearer(data.token)) : undefined;

/** The user's developer key, which a CLI or an agent logs in with. */
async function devKey(ctx: PerfContext): Promise<string> {
  // `current`, not the user's id: by id, the server refuses a user without the Edit user privilege their own key.
  const key = await ctx.api('GET', '/users/current/dev_key');
  check(typeof key === 'string' && key.length > 0, 'no developer key');
  return key;
}

async function login(ctx: PerfContext, key: string): Promise<string> {
  const r = await ctx.api('POST', '/users/login/dev', undefined, `Dev ${key}`);
  check(r?.isSuccess === true && !!r.token, `the login failed: ${JSON.stringify(r).slice(0, 200)}`);
  return bearer(r.token);
}

const logout = (ctx: PerfContext, token: string): Promise<unknown> => ctx.api('POST', '/users/logout', undefined, token);

op<{key: string}>({name: 'login', description: 'Log in with a developer key, as a CLI or an agent does, and log out after',
  async setup(ctx) { return {key: await devKey(ctx)}; },
  async run(ctx, s) {
    const token = await login(ctx, s.key);
    return () => logout(ctx, token);
  }});

op<{token: string}>({name: 'session.refresh', description: 'Refresh a session\'s token, as an open client does before it expires',
  // A session of its own: refreshing replaces the token, and the user's other calls use theirs.
  async setup(ctx) { return {token: await login(ctx, await devKey(ctx))}; },
  async run(ctx, s) {
    const r = await ctx.api('POST', '/users/sessions/current/refresh', undefined, s.token);
    check(r?.isSuccess === true && !!r.token, `the refresh failed: ${JSON.stringify(r).slice(0, 200)}`);
    s.token = bearer(r.token);
  },
  async cleanup(ctx, s) { await logout(ctx, s.token); }});

op<{socket?: WebSocket}>({name: 'events.connect', socket: true,
  description: 'An open tab connects its event socket again: the server closes it after 60 s, and the tab reconnects',
  async setup() { return {}; },
  async run(ctx, s) {
    const socket = ctx.socket('admin/events/stream');
    await new Promise<void>((resolve, reject) => {
      const timer = setTimeout(() => reject(new Error('the server did not listen within 30 s')), 30_000);
      socket.onmessage = (m) => {
        if (m.data === 'LISTENING') {
          clearTimeout(timer);
          resolve();
        }
        else if (m.data === 'PING')
          socket.send('PING REPLY');
      };
      socket.onerror = () => { clearTimeout(timer); reject(new Error('the socket failed')); };
      socket.onclose = (e) => { clearTimeout(timer); reject(new Error(`the socket closed: ${e.code} ${e.reason}`)); };
    });
    // Held open, as a tab holds it, until the next reconnect or the cleanup.
    socket.onclose = socket.onerror = null;
    s.socket?.close();
    s.socket = socket;
  },
  async cleanup(_, s) { s.socket?.close(); }});

op({name: 'packages.list', description: 'The installed packages, as Browse > Platform > Plugins lists them',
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

async function saveAndRemove(ctx: PerfContext, df: _DG.DataFrame): Promise<Leftover> {
  df.name = ctx.uid('perf_project_table');
  df.id = crypto.randomUUID();
  const p = await saveProject(ctx, df);
  check(!!p?.id, 'the project was not saved');
  return async () => {
    for (const child of p.children)
      if (child instanceof DG.TableInfo)
        await grok.dapi.tables.delete(child);
    await grok.dapi.projects.delete(p);
  };
}

op<{df: _DG.DataFrame}>({name: 'projects.save', description: 'Save a project with one table of 100,000 rows',
  async setup(ctx) { return {df: makeTable(ctx.random, 'perf_project_table', 100_000)}; },
  run: (ctx, s) => saveAndRemove(ctx, s.df)});

op<{df: _DG.DataFrame}>({name: 'projects.save.large', description: 'Save a project with one table of 1,000,000 rows', heavy: true,
  async setup(ctx) { return {df: makeTable(ctx.random, 'perf_project_table', 1_000_000)}; },
  run: (ctx, s) => saveAndRemove(ctx, s.df)});

op<{project: _DG.Project}>({name: 'projects.open', description: 'Find a project and download its table of 100,000 rows',
  async setup(ctx) { return {project: await saveProject(ctx, makeTable(ctx.random, ctx.uid('perf_open'), 100_000))}; },
  async run(_, s) {
    const p = await grok.dapi.projects.find(s.project.id);
    const table = p.children.find((c) => c instanceof DG.TableInfo) as _DG.TableInfo;
    check(!!table, 'the project has no table');
    check((await grok.dapi.tables.getTable(table.id)).rowCount === 100_000, 'wrong row count');
  },
  async cleanup(_, s) { await grok.dapi.projects.delete(s.project); }});

op<{project: _DG.Project, tables: _DG.TableInfo[]}>({name: 'projects.open.many',
  description: 'Find a project with 20 small tables: the server loads each of its entities, no table data is read',
  async setup(ctx) {
    const project = DG.Project.create();
    project.name = ctx.uid('perf_many');
    const tables: _DG.TableInfo[] = [];
    for (let i = 0; i < 20; i++) {
      tables.push(await uploadTable(makeTable(ctx.random, ctx.uid('perf_many_table'), 10)));
      project.addChild(tables[i]);
    }
    return {project: await grok.dapi.projects.save(project), tables};
  },
  async run(_, s) {
    const n = (await grok.dapi.projects.find(s.project.id)).children.filter((c) => c instanceof DG.TableInfo).length;
    check(n === 20, `${n} tables, not 20`);
  },
  async cleanup(_, s) {
    await grok.dapi.projects.delete(s.project);
    for (const t of s.tables)
      await grok.dapi.tables.delete(t);
  }});

// ---------- sharing ----------

op<{info: _DG.TableInfo}>({name: 'permissions.get', description: 'Who may view and edit a table',
  async setup(ctx) { return {info: await uploadTable(makeTable(ctx.random, ctx.uid('perf_perm'), 10))}; },
  async run(_, s) { check(!!(await grok.dapi.permissions.get(s.info)), 'no permissions'); },
  async cleanup(_, s) { await grok.dapi.tables.delete(s.info); }});

op<{info: _DG.TableInfo}>({name: 'permissions.check', description: 'May the user edit a table',
  async setup(ctx) { return {info: await uploadTable(makeTable(ctx.random, ctx.uid('perf_check'), 10))}; },
  async run(_, s) { check(await grok.dapi.permissions.check(s.info, 'Edit'), 'the owner may not edit'); },
  async cleanup(_, s) { await grok.dapi.tables.delete(s.info); }});

op<{group: _DG.Group}, _DG.TableInfo>({name: 'share', description: 'Share a table with All users to view, one shared before',
  async setup() { return {group: await allUsers()}; },
  // A table of its own each call, shared and unshared once: its project exists, and the grant is a new one.
  async before(ctx, s) {
    const info = await uploadTable(makeTable(ctx.random, ctx.uid('perf_share'), 10));
    await grok.dapi.permissions.grant(info, s.group, false);
    await grok.dapi.permissions.revoke(info, s.group);
    return info;
  },
  async run(_, s, info) {
    await grok.dapi.permissions.grant(info, s.group, false);
    return () => grok.dapi.tables.delete(info);
  }});

op<{group: _DG.Group}, _DG.TableInfo>({name: 'share.first',
  description: 'Share a table that is in no project yet: the server makes its project first, as for a table shared for the first time',
  async setup() { return {group: await allUsers()}; },
  before: (ctx) => uploadTable(makeTable(ctx.random, ctx.uid('perf_first'), 10)),
  async run(_, s, info) {
    await grok.dapi.permissions.grant(info, s.group, false);
    return () => grok.dapi.tables.delete(info);
  }});

// The route of the Share dialog. grok.dapi.permissions.grant calls another one (`share`), with one grant of a bundle.
op<{group: _DG.Group, permissions: {id: string}[]}, _DG.Project>({name: 'share.dialog',
  description: 'Give All users every permission on a project in the Share dialog: a list of grants, one per permission',
  async setup(ctx) {
    const types = await Promise.all(['Project', 'TableInfo'].map((t) => ctx.api('GET', `/privileges/types/${t}/permissions`)));
    check(types.every((t) => t.length > 0), 'no permissions to give');
    return {group: await allUsers(), permissions: types.flat()};
  },
  before(ctx) {
    const project = DG.Project.create();
    project.name = ctx.uid('perf_dialog');
    return grok.dapi.projects.save(project);
  },
  async run(ctx, s, project) {
    await ctx.api('POST', '/privileges/permissions/list?notify=false', s.permissions.map((p) => ({'#type': 'EntityPermission',
      'id': crypto.randomUUID(), 'entityId': project.id, 'userGroup': {'#type': 'UserGroup', 'id': s.group.id},
      'permission': {'#type': 'EntityTypePermission', 'id': p.id}})));
    return () => grok.dapi.projects.delete(project);
  }});

// ---------- files and settings ----------

const perfFolder = 'System:AppData/ApiTests/perf/';

op({name: 'files.write', description: 'Write a text file of 10 KB',
  async run(ctx) {
    const path = `${perfFolder}${ctx.uid('file')}.txt`;
    await grok.dapi.files.writeAsText(path, 'x'.repeat(10_000));
    return () => grok.dapi.files.delete(path);
  }});

op<{path: string}>({name: 'files.read', description: 'Read a text file of 10 KB',
  async setup(ctx) {
    const path = `${perfFolder}${ctx.uid('read')}.txt`;
    await grok.dapi.files.writeAsText(path, 'x'.repeat(10_000));
    return {path};
  },
  async run(_, s) {
    const text = await grok.dapi.files.readAsText(s.path);
    check(text.length === 10_000, `read ${text.length} characters of 10,000: ${text.slice(0, 60)}`);
  },
  async cleanup(_, s) { await grok.dapi.files.delete(s.path); }});

op<undefined, string>({name: 'files.manage',
  description: 'Find a file by its path and by its name in a folder, delete it, and find it gone',
  // A file of its own each call, written before the timing, among the other users' files: the search finds it by name.
  async before(ctx) {
    const name = `${ctx.uid('manage')}.txt`;
    await grok.dapi.files.writeAsText(perfFolder + name, 'perf');
    return name;
  },
  async run(_, __, name) {
    const path = perfFolder + name;
    await orUndo(async () => {
      check(await grok.dapi.files.exists(path), 'the file is not there');
      const found = await grok.dapi.files.list(perfFolder, false, name);
      check(found.length === 1 && found[0].name === name, `found ${found.map((x) => x.name).join(', ') || 'nothing'}`);
      await grok.dapi.files.delete(path);
      check(!await grok.dapi.files.exists(path), 'the file is still there');
    }, () => grok.dapi.files.delete(path));
  }});

op<{name: string}>({name: 'settings.write', description: 'Store a value in the user\'s settings and read it back',
  async setup(ctx) { return {name: ctx.uid('perf_settings')}; },
  async run(ctx, s) {
    const value = String(ctx.random());
    await grok.dapi.userDataStorage.postValue(s.name, 'key', value);
    check(await grok.dapi.userDataStorage.getValue(s.name, 'key') === value, 'wrong value');
  },
  async cleanup(_, s) { await grok.dapi.userDataStorage.remove(s.name, 'key'); }});

// ---------- connections, sticky meta, the proxy ----------

/** Removes what [f] made when [f] fails: a failed call leaves nothing either. */
async function orUndo<R>(f: () => Promise<R>, undo: () => Promise<unknown>): Promise<R> {
  try {
    return await f();
  } catch (e) {
    await undo().catch(() => {});
    throw e;
  }
}

op<{group: _DG.Group}>({name: 'connections.save',
  description: 'Create a database connection, change its login twice, share it with All users, and delete it',
  async setup() {
    return {group: await allUsers()};
  },
  // Nothing connects to the database: saving a connection stores it and its credentials, no more. The connection is
  // created as the client sends it: DG.DataConnection.create needs the data sources of the startup data, which the
  // Node runtime does not load.
  async run(ctx, s) {
    const name = ctx.uid('perf_connection');
    const id = crypto.randomUUID();
    let credentialsId: string | undefined;
    await orUndo(async () => {
      await ctx.api('POST', '/connectors/connections', {'#type': 'DataConnection', 'id': id, 'name': name,
        'friendlyName': name, 'dataSource': 'PostgresDart',
        'parameters': {server: 'perf-connection.invalid', port: 5432, db: 'perf'},
        'credentials': {'#type': 'Credentials', 'parameters': {login: 'perf', password: 'perf'}}});
      let dc = await grok.dapi.connections.find(id);
      check(dc?.friendlyName === name && (dc.parameters as any)['db'] === 'perf', 'the connection was not saved');
      dc.credentials.parameters['login'] = 'perf_changed';
      dc = await grok.dapi.connections.save(dc);
      check(dc.credentials.openParameters['login'] === 'perf_changed', 'the login did not change');
      let credentials = await grok.dapi.credentials.forEntity(dc);
      credentials.parameters['login'] = 'perf';
      credentials = await grok.dapi.credentials.save(credentials);
      check(credentials.openParameters['login'] === 'perf', 'the credentials were not saved');
      credentialsId = credentials.id;
      await grok.dapi.permissions.grant(dc, s.group, false);
      await grok.dapi.connections.delete(dc);
      check(await grok.dapi.connections.find(id) == undefined, 'the connection is still there');
    }, () => ctx.api('DELETE', `/connectors/connections/${id}`));
    // The server leaves a deleted connection's credentials to its garbage collector (they are bound to the
    // connection's bind id): removed here, so a long run does not pile them up.
    return () => ctx.api('DELETE', `/credentials/${credentialsId}`);
  }});

interface StickyState { schema: _DG.Schema; typeId: string; entityId: string; handle: string; property: string; }

const idOf = (x: {dart: any}): string => new DG.Entity(x.dart).id;

// What grok.dapi.stickyMeta.setAllValues asks the server for a key whose entity exists, as REST calls: under Node the
// JS API has no setAllValues. What the client works out itself (the entity type from the column's semantic type, the
// key's handle) is not the server's work and is left out.
op<StickyState>({name: 'stickyMeta.save',
  description: 'Save a sticky meta value of an entity, as grok.dapi.stickyMeta.setAllValues does, and read it back',
  async setup(ctx) {
    const name = ctx.uid('perf-sm');
    const type = `${name}-type`;
    const property = 'perfValue';
    await grok.dapi.stickyMeta.createSchema(name, [{name: type, matchBy: `semtype=${name}-semtype`}],
      [{name: property, type: 'string'}]);
    const schema = (await grok.dapi.stickyMeta.getSchemas()).find((x) => x.name === name);
    check(!!schema, 'the schema was not saved');
    const entityType = (await grok.dapi.entityTypes.list()).find((t) => t.name === type);
    check(!!entityType, 'the entity type was not saved');
    const typeId = idOf(entityType!);
    // The entity of the key, as the first value saved for it makes it (SaveEntitiesImpl).
    const entityId = crypto.randomUUID();
    const handle = ctx.uid('perf_key');
    await ctx.api('POST', '/entities', {'#type': 'EntityRecord', 'id': entityId, 'handle': handle,
      'entityType': {'#type': 'EntityType', 'id': typeId}});
    return {schema: schema!, typeId, entityId, handle, property};
  },
  async run(ctx, s) {
    const found = await ctx.api('POST', '/entities/records', {typeIds: [s.typeId], handles: [s.handle]});
    check(found?.[0]?.id === s.entityId, `the key's entity was not found: ${JSON.stringify(found).slice(0, 200)}`);
    const value = String(ctx.random());
    const property = `${s.schema.name}:${s.property}`;
    await ctx.api('POST', '/entities/properties', [{entityId: s.entityId, property, value}]);
    const read = await ctx.api('GET', `/entities/${s.entityId}/properties`);
    check(JSON.stringify(read).includes(value), `read ${JSON.stringify(read).slice(0, 200)}, not ${value}`);
  },
  async cleanup(ctx, s) {
    await ctx.api('DELETE', `/entities/${s.entityId}`);
    await grok.dapi.stickyMeta.deleteSchema(idOf(s.schema));
    for (const t of (await grok.dapi.entityTypes.list()).filter((t) => idOf(t) === s.typeId))
      await grok.dapi.entityTypes.delete(t);
  }});

op<{url: string}>({name: 'fetch.proxy',
  description: 'Fetch a URL through the server, as grok.dapi.fetchProxy does: the server\'s own /info/server, ' +
    'so what is timed is the proxy, not another host',
  async setup() {
    return {url: `${grok.dapi.root}/info/server`};
  },
  // The route grok.dapi.fetchProxy calls, as the user: its fetch carries the session in a browser (the cookie), not
  // under Node.
  async run(ctx, s) {
    const info = await ctx.api('GET', `/connectors/proxy?url=${encodeURI(s.url)}`);
    check(!!info && typeof info === 'object' && Object.keys(info).length > 0,
      `not the server's info: ${String(info).slice(0, 200)}`);
  }});

// ---------- queries ----------

// The DBTests queries the Benchmarks job times (DBTests: Performance, Sequential and Parallel select 1).
// Undecoded (ctx.decode), the result is a table of the rows received and no columns.
const funcs = new Map<string, Promise<_DG.Func>>();
const query = (fn: string, rows: number) => async (ctx: PerfContext): Promise<void> => {
  const name = `DbTests:${fn}`;
  if (!funcs.has(name)) {
    funcs.set(name, grok.functions.eval(name).catch((e) => {
      funcs.delete(name);
      throw e;
    }));
  }
  const call = (await funcs.get(name)!).prepare();
  await call.call(false, undefined, {receiveOnly: !ctx.decode(name)});
  const df: _DG.DataFrame = call.getOutputParamValue();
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

op<{func: _DG.Func, calls: _DG.FuncCall[]}>({name: 'funccalls.history',
  description: 'The last 50 runs of a function, as its history lists them',
  async setup() {
    const func: _DG.Func = await grok.functions.eval('Sin');
    const calls: _DG.FuncCall[] = [];
    for (let i = 0; i < 50; i++) {
      const call = await func.prepare({x: i}).call();
      call.newId();
      calls.push(await grok.dapi.functions.calls.save(call));
    }
    return {func, calls};
  },
  async run(_, s) {
    const n = (await grok.dapi.functions.calls.filter(`func.id = "${s.func.id}"`).by(50).list()).length;
    check(n === 50, `${n} runs, not 50`);
  },
  async cleanup(_, s) {
    for (const c of s.calls)
      await grok.dapi.functions.calls.delete(c);
  }});

// ---------- administration ----------

op({name: 'groups.create', description: 'Create a group, then delete it', admin: true,
  async run(ctx) {
    const group = await grok.dapi.groups.createNew(ctx.uid('perf_group'));
    check(!!group?.id, 'the group was not created');
    return () => grok.dapi.groups.delete(group);
  }});

op({name: 'packages.publish', description: 'Publish a package of one small script as a debug version, then delete it', admin: true,
  async run(ctx) {
    const name = ctx.uid('perfpub').toLowerCase().replace(/[^a-z0-9]/g, '');
    const body = zip({
      'package.json': JSON.stringify({name: `@datagrok/${name}`, friendlyName: name, version: '0.0.1', description: 'grok-core perf'}),
      'dist/package.js': 'var perf = {};',
    });
    const log = await ctx.api('POST', `/packages/dev/@datagrok/${name}?debug=true&rebuild=false`, body);
    check(log?.['#type'] !== 'ApiError', `the publish failed: ${JSON.stringify(log).slice(0, 300)}`);
    return () => deletePackage(ctx, name);
  }});

/** The package and its versions. grok.dapi.packages are the published versions: deleting those leaves the package. */
async function deletePackage(ctx: PerfContext, name: string): Promise<void> {
  for (const p of await ctx.api('GET', `/packages?text=${encodeURIComponent(`name = "${name}"`)}`) ?? [])
    await ctx.api('DELETE', `/packages/${p.id}`);
}

/** A plugin of [funcs] annotated functions, [kb] KB of code and more [files], as `grok publish` uploads it. */
function pluginZip(name: string, funcs: number, kb: number, files: Record<string, string> = {}): Uint8Array {
  const lines: string[] = [];
  for (let f = 0; f < funcs; f++)
    lines.push(`//name: ${name}F${f}`, '//input: string x', '//output: string result', `export function ${name}F${f}(x) { return x; }`, '');
  return zip({
    'package.json': JSON.stringify({name: `@datagrok/${name}`, friendlyName: name, version: '1.0.0', description: 'grok-core perf'}),
    'src/package.js': lines.join('\n'),
    'dist/package.js': `var ${name} = {};\n` + `// ${'x'.repeat(1000)}\n`.repeat(kb),
    ...files,
  });
}

async function publishRelease(ctx: PerfContext, name: string, body: Uint8Array): Promise<void> {
  const log = await ctx.api('POST', `/packages/dev/@datagrok/${name}?debug=false&rebuild=false`, body);
  check(log?.['#type'] !== 'ApiError', `the publish failed: ${JSON.stringify(log).slice(0, 300)}`);
}

op({name: 'packages.publish.release',
  description: 'Publish a new plugin of 50 functions and 100 KB of code as a release, as grok publish --release does, then delete it',
  admin: true,
  async run(ctx) {
    const name = ctx.uid('perfrel').toLowerCase().replace(/[^a-z0-9]/g, '');
    await publishRelease(ctx, name, pluginZip(name, 50, 100));
    return () => deletePackage(ctx, name);
  }});

op({name: 'users.create', description: 'Create a user with their group and home project, as an administrator does',
  admin: true, perfStack: true, // a user cannot be deleted: only a database that is thrown away takes them
  async run(ctx) {
    const login = ctx.uid('perfnew').toLowerCase().replace(/[^a-z0-9]/g, '_');
    const user = await ctx.api('POST', '/users', {'#type': 'User', 'id': crypto.randomUUID(), 'login': login,
      'firstName': login, 'status': 'active'});
    check(user?.login === login, `the user was not created: ${JSON.stringify(user).slice(0, 300)}`);
  }});

/** A domain schema of [tables] tables with [columns] columns each. */
const domainSchema = (name: string, tables: number, columns: number): string => JSON.stringify({name, version: '1.0.0',
  tables: Object.fromEntries(Array.from({length: tables}, (_, t) => [`table_${t}`, {friendlyName: `Table ${t}`,
    columns: Object.fromEntries(Array.from({length: columns}, (_, c) =>
      [`column_${c}`, {type: ['string', 'int', 'double', 'datetime'][c % 4], friendlyName: `Column ${c}`}]))}]))});

op<{name: string, body: Uint8Array}>({name: 'packages.publish.schema',
  description: 'Publish a plugin with a domain schema of 10 tables and 150 columns again, nothing in it changed',
  admin: true, perfStack: true, // the server keeps a package's schema when the package is deleted
  async setup(ctx) {
    const name = ctx.uid('perfschema').toLowerCase().replace(/[^a-z0-9]/g, '');
    const s = {name, body: pluginZip(name, 1, 1, {[`databases/${name}/schema.json`]: domainSchema(name, 10, 15)})};
    await publishRelease(ctx, s.name, s.body);
    return s;
  },
  run: (ctx, s) => publishRelease(ctx, s.name, s.body),
  cleanup: (ctx, s) => deletePackage(ctx, s.name)});

// ---------- a tab starting: startup.ts ----------

startupOperations(op, check);
dashboardOperations(op, check);
