// What a browser tab asks the server for, from the login page until it is idle, as plain calls. The order and the
// parallelism follow the client: core/client/xamgle/web/login.html and login.dart (the startup data), xplorer_init.dart
// (the sockets, the Browse panel), func_sync.dart and interop/js_func.dart (the detectors bundle, the packages with an
// autostart), PowerPack's welcome view (the home view), browse_panel*.dart and favorites.dart (the Browse tree).
// What the client then runs in the browser (a package's init, its autostart) is not here: only what reaches the server.
import type {Leftover, Operation, PerfContext} from './operations';
import {endSession} from './operations';

type Op = <S, B = undefined>(o: Omit<Operation<S, B>, 'source'>) => void;

const bearer = (token: string): string => token.startsWith('Bearer ') ? token : `Bearer ${token}`;
const b64 = (s: string): string => btoa(String.fromCharCode(...new TextEncoder().encode(s)));

/** What the startup data says about the packages, and the user. */
interface Installed {
  login: string;
  /** name/version/build of every current package: the detectors bundle is asked for in chunks of 50 of them. */
  builds: string[];
  /** The URL of package.js of each package with an autostart function. */
  autostart: string[];
  personalGroup: string;
  groups: string[];
}

/** The server's per-part timings in a startup response (stats=true), in ms. */
export type StartupStats = Record<string, number>;

export function startupOperations(op: Op, check: (ok: boolean, what: string) => void): void {
  /** The two requests the login page sends at once, then: the user's half after a login, or a returning tab's. */
  async function startupData(ctx: PerfContext, user: string): Promise<any> {
    const [common, mine] = await Promise.all([
      ctx.api('GET', '/admin/startup_data?allUsersPermissions=true'),
      ctx.api('GET', `/admin/startup_data?allUsersPermissions=false&${user}`)]);
    check(!!common?.allFuncs || !!common?.serverInfo, 'no startup data for every user');
    check(!!mine?.user, `no startup data for the user: ${JSON.stringify(mine).slice(0, 200)}`);
    return mine;
  }

  function installed(data: any): Installed {
    const packages: any[] = Object.values(data.currentPackages ?? {});
    const funcs: any[] = Object.values(data.allFuncs ?? {});
    const isAutostart = (f: any): boolean => (f.entityTags ?? []).some((t: any) => t.tag === 'autostart') || (f.tags ?? []).includes('autostart');
    const withAutostart = new Set(funcs.filter(isAutostart).map((f) => f.package?.id).filter(Boolean));
    // GrokPublishedPackage.build and packageRootUrl, grok_shared/lib/src/grok_app.dart.
    const build = (p: any): string => `${p.buildHash}/${p.buildNumber}`;
    return {
      login: data.user.login,
      builds: packages.map((p) => `${p.name}/${p.version}/${build(p)}`).sort(),
      autostart: packages.filter((p) => withAutostart.has(p.id))
        .map((p) => `/packages/published/files/${p.name}/${p.version}/${build(p)}/${p.isWebpack ? 'dist/' : ''}package.js`),
      personalGroup: data.user.group?.id ?? data.user.groupId,
      groups: [],
    };
  }

  async function setupInstalled(ctx: PerfContext): Promise<Installed> {
    const i = installed(await startupData(ctx, 'refreshToken=false'));
    i.groups = ((await ctx.api('GET', '/groups/all_parents')) as any[] ?? []).map((g) => g.id).filter(Boolean);
    return i;
  }

  /** The sockets a tab opens and holds; each answers LISTENING, then PINGs. */
  const TAB_SOCKETS = ['connectors/preflight/stream', 'log/stream', 'admin/events/stream'];

  function listen(ctx: PerfContext, path: string): Promise<WebSocket> {
    const socket = ctx.socket(path);
    return new Promise<WebSocket>((resolve, reject) => {
      const timer = setTimeout(() => reject(new Error(`${path}: the server did not listen within 30 s`)), 30_000);
      socket.onmessage = (m) => {
        if (m.data === 'LISTENING') {
          clearTimeout(timer);
          resolve(socket);
        }
        else if (m.data === 'PING')
          socket.send('PING REPLY');
      };
      socket.onerror = () => { clearTimeout(timer); reject(new Error(`${path}: the socket failed`)); };
      socket.onclose = (e) => { clearTimeout(timer); reject(new Error(`${path}: the socket closed: ${e.code} ${e.reason}`)); };
    }).then((s) => { s.onclose = s.onerror = null; return s; });
  }

  const chunks = <T>(xs: T[], n: number): T[][] => Array.from({length: Math.ceil(xs.length / n)}, (_, i) => xs.slice(i * n, (i + 1) * n));

  /** The package files a tab without a cache downloads: the detectors of every package, the code of each with an autostart. */
  const packageFiles = (ctx: PerfContext, i: Installed): Promise<unknown> => Promise.all([
    ...chunks(i.builds, 50).map((c) => ctx.api('GET', `/packages/published/bundles/detectors.js?builds=${encodeURIComponent(c.join(','))}`)),
    ...i.autostart.map((url) => ctx.api('GET', url))]);

  /** The home view (PowerPack's welcome view) without its two queries: notifications, the user's group, favorites. */
  const home = (ctx: PerfContext, i: Installed): Promise<unknown> => Promise.all([
    ctx.api('GET', '/users/notifications/current?limit=20&order=createdAt'),
    i.personalGroup ? ctx.api('GET', `/groups/${i.personalGroup}`) : null,
    ctx.api('POST', '/entities/favorites/batch', [i.personalGroup, ...i.groups].filter(Boolean)),
    i.personalGroup ? ctx.api('GET', `/entities/favorites?groupId=${i.personalGroup}`) : null]);

  /** The Browse tree with every group closed: what it asks for anyway. */
  const browse = (ctx: PerfContext, i: Installed): Promise<unknown> => Promise.all([
    ctx.api('GET', '/connectors/connections?file=true&include=shares.connection&order=name'),
    ctx.api('GET', '/groups/all_parents'),
    ctx.api('POST', '/entities/favorites/batch', [i.personalGroup, ...i.groups].filter(Boolean))]);

  /** The groups a user left open last time (localStorage BrowseState): each loads when the tab starts. */
  const restored = (ctx: PerfContext): Promise<unknown> => Promise.all([
    ctx.api('GET', '/entities/recent'),
    ctx.api('GET', '/projects/namespaces?include=user'),
    ctx.api('GET', '/entities/stats?namespace=&linkedToProject=false'),
    ctx.api('GET', `/packages?text=${encodeURIComponent('publishedVersions.isLocal = true')}&order=category`)]);

  op<{login: string}>({name: 'login.password', perfStack: true,
    description: 'Log in with a login and password from the login page, and log out after',
    async setup(ctx) { return {login: (await ctx.api('GET', '/users/current')).login}; },
    async run(ctx, s) {
      // The login page asks for its settings while the user types.
      await ctx.api('GET', '/admin/signup_settings');
      // grok-core perf sets every perf user's password to their login.
      const r = await ctx.api('POST', '/users/login', {login: s.login, password: b64(s.login)}, '');
      check(r?.isSuccess === true && !!r.token, `the login failed: ${JSON.stringify(r).slice(0, 200)}`);
      const token = bearer(r.token);
      return () => ctx.api('POST', '/users/logout', undefined, token);
    }});

  op({name: 'startup.first', description: 'The startup data of a browser that has none cached: every function, after a login',
    async run(ctx) { await startupData(ctx, 'refreshToken=false'); }});

  op<{since: string}>({name: 'startup.returning', description: 'The startup data of a returning tab: the functions changed since its last visit, and a new token',
    async setup() { return {since: new Date().toISOString()}; },
    async run(ctx, s) { return endSession(ctx, await startupData(ctx, `lastTouched=${encodeURIComponent(s.since)}`)); }});

  op<{sockets: WebSocket[]}>({name: 'startup.sockets', socket: true, description: 'The three sockets a tab opens and holds: connectors preflight, the log, events',
    async setup() { return {sockets: []}; },
    async run(ctx, s) {
      const sockets = await Promise.all(TAB_SOCKETS.map((p) => listen(ctx, p)));
      s.sockets.forEach((x) => x.close());
      s.sockets = sockets;
    },
    async cleanup(_, s) { s.sockets.forEach((x) => x.close()); }});

  op<Installed>({name: 'startup.packages', description: 'The package files a tab with no cache downloads: every package\'s detectors, the code of each with an autostart',
    setup: setupInstalled,
    async run(ctx, i) { await packageFiles(ctx, i); }});

  op<Installed>({name: 'startup.home', description: 'The home view: notifications, the user\'s group, favorites (not its two queries)',
    setup: setupInstalled,
    async run(ctx, i) { await home(ctx, i); }});

  op<Installed>({name: 'startup.browse', description: 'The Browse tree, closed: the file connections, the user\'s groups, favorites',
    setup: setupInstalled,
    async run(ctx, i) { await browse(ctx, i); }});

  op({name: 'startup.restore', description: 'Browse groups a user left open: Recent, Spaces, My stuff, Plugins',
    async run(ctx) { await restored(ctx); }});

  // The time a person waits: the startup data, then everything the started tab asks for at once.
  async function tab(ctx: PerfContext, s: {sockets: WebSocket[]; groups?: string[]}, returning?: string): Promise<Leftover> {
    // A returning tab asks for the functions changed since its last visit, and gets a new token; its browser has the
    // package files (they are served immutable), so it downloads none.
    const data = await startupData(ctx, returning ? `lastTouched=${encodeURIComponent(returning)}` : 'refreshToken=false');
    const i = {...installed(data), groups: s.groups ?? []};
    s.sockets.forEach((x) => x.close());
    // Each socket is the state's as soon as it opens: a request of the tab that fails leaves none open.
    s.sockets = [];
    const opened = TAB_SOCKETS.map((p) => listen(ctx, p).then((x) => { s.sockets.push(x); return x; }));
    await Promise.all([Promise.all(opened), returning ? null : packageFiles(ctx, i), home(ctx, i), browse(ctx, i)]);
    return endSession(ctx, data);
  }

  const tabSetup = async (ctx: PerfContext) =>
    ({sockets: [] as WebSocket[], since: new Date().toISOString(), groups: ((await ctx.api('GET', '/groups/all_parents')) as any[] ?? []).map((g) => g.id)});

  op<{sockets: WebSocket[]; since: string; groups: string[]}>({name: 'startup.tab', socket: true,
    description: 'A tab from the login to idle with nothing cached (a first visit, or after a release): the startup data, ' +
      'then the sockets, package files, home view and Browse tree at once',
    setup: tabSetup,
    async run(ctx, s): Promise<Leftover> { return tab(ctx, s); },
    async cleanup(_, s) { s.sockets.forEach((x) => x.close()); }});

  op<{sockets: WebSocket[]; since: string; groups: string[]}>({name: 'startup.tab.returning', socket: true,
    description: 'A returning tab to idle: the functions changed since its last visit and a new token, then the sockets, ' +
      'home view and Browse tree at once; the browser has the package files',
    setup: tabSetup,
    async run(ctx, s): Promise<Leftover> { return tab(ctx, s, s.since); },
    async cleanup(_, s) { s.sockets.forEach((x) => x.close()); }});
}
