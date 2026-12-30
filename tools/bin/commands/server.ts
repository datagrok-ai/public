/// Docs: [Grok Dapi](/docs/plans/grok-dapi/)
import * as fs from 'fs';
import * as path from 'path';
import {randomUUID} from 'crypto';
import {NodeDapi, BatchRequest, BatchOperation, InternalDataSource, PackageOpResult, mapPositionalParams} from '../utils/node-dapi';
import {createClient, logSpecOf} from '../utils/server-client';
import {printOutput, printBatchOutput, printError, setOutputFormat, OutputFormat} from '../utils/server-output';
import {handleMigrate} from './server-migrate';
import {handleDomains} from './server-domains';
import {handleObserve, OBSERVE_USAGE, printRequestLog} from './server-observe';
import {isUuid} from '../utils/migrate/registry';
import {resolveEntity} from '../utils/migrate/walker';

/** `queries|scripts get <nqName>` resolves through `/entities`, which needs the entity type. */
const ENTITY_TYPES: Record<string, string> = {queries: 'DataQuery', scripts: 'Script', reports: 'UserReport'};

const ENTITIES = ['users', 'groups', 'functions', 'connections', 'queries', 'scripts', 'packages', 'reports', 'files', 'tables'];
const COMMANDS = ['shares', 'domains', 'raw', 'batch', 'describe', 'healthcheck', 'status', 'sync', 'pull', 'push', 'migrate', 'diff', 'bundle', 'token',
  'observe', 'o'];
const VERBS = ['list', 'count', 'get', 'delete'];
const SHARES_VERBS = ['add', 'list', 'revoke'];
const SHARES_USAGE = `Usage:
  grok s shares add <entity> <group>[,<group>...] [--access Use|Full|<permission>]   Share an entity (--access defaults to View)
  grok s shares list <entity>                                                        Who an entity is shared with
  grok s shares revoke <entity> <group>[,<group>...] [--access <permission>]         Remove a group's grants (all of them, or one permission)

<entity> is a UUID or a name: "JohnDoe:MyConnection", a package (Chem), a package repository (DatagrokPublic).
A grant held by a project or space the entity is in is listed with the holder's id in "via": revoke it there.`;

export async function server(argv: any): Promise<boolean> {
  const args: string[] = argv['_'].slice(1);
  const entity: string | undefined = args[0] === 'share' ? 'shares' : args[0];
  const verb: string | undefined = args[1];
  const rest: string[] = args.slice(2);

  const output: OutputFormat = argv.output ?? argv.o ?? 'table';
  setOutputFormat(output);
  const limit: number = Number(argv.limit ?? argv.l ?? 50);
  const offset: number = Number(argv.offset ?? 0);
  const filter: string = argv.filter ?? argv.f ?? '';
  const host: string | undefined = argv.host;
  const recursive: boolean = !!(argv.r ?? argv.recursive);

  if (!entity || argv.help) {
    console.log(HELP_SERVER);
    return true;
  }
  if ((entity === 'observe' || entity === 'o') && !verb) {
    console.log(OBSERVE_USAGE);
    return true;
  }
  if (entity === 'shares' && !SHARES_VERBS.includes(verb ?? '')) {
    if (verb) printError(new Error(`Unknown shares command '${verb}'`));
    console.log(SHARES_USAGE);
    if (verb) process.exitCode = 1;
    return true;
  }
  if (!ENTITIES.includes(entity) && !COMMANDS.includes(entity)) {
    printError(new Error(`Unknown command '${entity}'. Entities: ${ENTITIES.join(', ')}. Other commands: ${COMMANDS.join(', ')}. See grok s --help`));
    return false;
  }

  let client;
  const logSpec = logSpecOf(argv);
  const logId = logSpec || (entity === 'functions' && verb === 'run' && isDebug(argv)) ? randomUUID() : undefined;
  try {
    client = await createClient(host, !!argv.admin, logId ? {logId, spec: logSpec} : undefined);
  } catch (err: any) {
    // a bad alias, URL or key is not a usage error: no help dump, just the reason
    printError(err);
    process.exitCode = 1;
    return true;
  }
  const dapi = new NodeDapi(client);

  try {
    // await each handler so a rejection lands in the catch below instead of
    // escaping to grok.js as an unhandled rejection (stack trace + exit 255)
    if (['pull', 'push', 'migrate', 'diff', 'bundle'].includes(entity))
      return await handleMigrate(dapi, entity, [verb, ...rest].filter(Boolean), argv, output);
    if (entity === 'domains') return await handleDomains(dapi, verb, rest, argv, output);
    if (entity === 'observe' || entity === 'o') return await handleObserve(dapi, verb, rest[0], rest.slice(1), argv, output);
    if (entity === 'batch') return await handleBatch(dapi, argv, verb, rest, output);
    // Shell scripts that used to curl /users/login/dev get a token the same way
    // every other command does, whatever credential the config holds.
    if (entity === 'token') { console.log(client.token); return true; }
    if (entity === 'raw') return await handleRaw(dapi, verb, rest, argv, output);
    if (entity === 'describe') return await handleDescribe(dapi, verb ?? rest[0], output);
    if (entity === 'healthcheck') return await handleHealthcheck(dapi, argv, output);
    if (entity === 'status') return await handleStatus(dapi, output);
    if (entity === 'sync') return await handleSync(dapi, verb, rest, argv, output);
    if (entity === 'functions' && verb === 'run') return await handleFuncRun(dapi, rest, argv, output);
    if (entity === 'functions' && verb === 'list') return await handleFunctionsList(dapi, argv, limit, offset, filter, output);
    if (entity === 'files' && verb === 'list') {
      if (!rest[0]) { printError(new Error('Usage: grok s files list <connector>[/<path>] [-r]\n  e.g. grok s files list "System:AppData" -r')); return false; }
      const files = await dapi.files.list(String(rest[0]), recursive);
      if (output === 'json') printOutput(files, output);
      else if (output === 'quiet') { for (const f of files) console.log(f.path); }
      else printOutput(files.map((f) => ({path: f.path, kind: f.isFile ? 'file' : 'dir', size: f.isFile ? f.size ?? '' : '', updatedOn: f.updatedOn ?? ''})), output);
      return true;
    }
    if (entity === 'files' && verb === 'get') {
      process.stdout.write(await dapi.files.readBytes(rest[0]));
      return true;
    }
    if (entity === 'files' && verb === 'delete') {
      await dapi.files.delete(rest[0]);
      if (output !== 'quiet') console.log(`Deleted ${rest[0]}`);
      return true;
    }
    if (entity === 'files' && verb === 'put') return await handleFilesPut(dapi, rest, output);
    if (entity === 'shares' && verb === 'add') return await handleSharesAdd(dapi, rest, argv, output);
    if (entity === 'shares' && verb === 'list') return await handleSharesList(dapi, rest, output);
    if (entity === 'shares' && verb === 'revoke') return await handleSharesRevoke(dapi, rest, argv, output);
    if (entity === 'users' && verb === 'save') return await handleUserSave(dapi, argv, output);
    if (entity === 'groups' && verb === 'save') return await handleGroupSave(dapi, argv, output);
    if (entity === 'connections' && verb === 'save') return await handleConnSave(dapi, argv, output);
    if (entity === 'connections' && verb === 'test') return await handleConnTest(dapi, rest, argv, output);
    if (entity === 'groups' && verb === 'add-members') return await handleGroupAddMembers(dapi, rest, argv, output);
    if (entity === 'groups' && verb === 'remove-members') return await handleGroupRemoveMembers(dapi, rest, argv, output);
    if (entity === 'groups' && (verb === 'list-members' || verb === 'list-memberships')) return await handleGroupListMembers(dapi, verb, rest, argv, output);
    if (entity === 'users' && verb === 'block') return await handleUserBlock(dapi, rest, output);
    if (entity === 'users' && verb === 'unblock') return await handleUserUnblock(dapi, rest, output);
    if (entity === 'users' && verb === 'invite') return await handleUserInvite(dapi, rest, argv, output);
    if (entity === 'tables' && verb === 'download') return await handleTablesDownload(dapi, rest, argv, output);
    if (entity === 'tables' && verb === 'upload') return await handleTablesUpload(dapi, rest, output);
    if (entity === 'packages' && verb === 'install') return await handlePackagesInstall(dapi, rest, argv, output);
    if (entity === 'packages' && verb === 'uninstall') return await handlePackagesUninstall(dapi, rest, output);
    if (entity === 'packages' && verb === 'share') return await handlePackagesShare(dapi, rest, argv, output);
    if (entity === 'packages' && verb === 'versions') return await handlePackagesVersions(dapi, rest, output);
    if (entity === 'packages' && verb === 'set-version') return await handlePackagesSetVersion(dapi, rest, output);
    if (entity === 'packages' && verb === 'outdated') return await handlePackagesOutdated(dapi, output);
    if (entity === 'packages' && verb === 'update') return await handlePackagesUpdate(dapi, rest, argv, output);

    const source = (dapi as any)[entity];
    if (!verb) {
      console.log(`Usage: grok s ${entity} <${VERBS.join('|')}> [args]`);
      return true;
    }

    if (verb === 'list') {
      const listPage = (page: number): Promise<any[]> => source instanceof InternalDataSource
        ? source.list({text: filter || undefined, limit, page: page + 1})
        : source.filter(filter).by(limit).page(page).list();
      const page = Math.floor(offset / limit);
      const skip = offset % limit;
      const results = await listPage(page);
      printOutput(skip ? [...results, ...await listPage(page + 1)].slice(skip, skip + limit) : results, output);
      return true;
    }
    if (verb === 'count') {
      if (entity === 'reports') throw new Error('The server has no count endpoint for reports; use `grok s reports list --output quiet | wc -l`');
      const n = source instanceof InternalDataSource
        ? await source.count({text: filter || undefined})
        : await source.filter(filter).count();
      printOutput(n, output);
      return true;
    }
    if (verb === 'get') {
      if (!rest[0]) { printError(new Error('Usage: grok s <entity> get <id>')); return false; }
      // The internal routers find by id only; a name has to be resolved through /entities first.
      const id = source instanceof InternalDataSource && !isUuid(rest[0])
        ? (await resolveEntity(dapi, rest[0], ENTITY_TYPES[entity])).id
        : rest[0];
      const result = await source.find(id);
      printOutput(result, output);
      return true;
    }
    if (verb === 'delete') {
      if (!rest[0]) { printError(new Error('Usage: grok s <entity> delete <id>')); return false; }
      await source.delete(rest[0]);
      if (output !== 'quiet') console.log(`Deleted ${entity}/${rest[0]}`);
      return true;
    }

    const extraVerbs = entity === 'packages' ? ', install, uninstall, update, outdated, versions, set-version, share' : '';
    printError(new Error(`Unknown verb: '${verb}'. Valid: ${VERBS.join(', ')}${extraVerbs}`));
    return false;
  } catch (err: any) {
    // A runtime failure is not a usage error: report it and exit non-zero without
    // making grok.js dump the help block (which it does for every `false` result).
    printError(err, {verbose: !!argv.verbose});
    process.exitCode = 1;
    return true;
  }
  finally {
    if (logId)
      await printRequestLog(dapi, logId, output);
  }
}

/** `--debug` is not a declared boolean (grok publish reads it too), so it can arrive as a string. */
function isDebug(argv: any): boolean {
  return argv.debug !== undefined && argv.debug !== false && argv.debug !== 'false';
}

async function handleFilesPut(dapi: NodeDapi, rest: string[], output: OutputFormat): Promise<boolean> {
  const [localPath, remotePath] = rest;
  if (!localPath || !remotePath) {
    printError(new Error('Usage: grok s files put <local-path> <remote-path>\n  e.g. grok s files put ./smiles.csv "System:DemoFiles/smiles.csv"'));
    return false;
  }
  if (!fs.existsSync(localPath)) {
    printError(new Error(`Local file not found: ${localPath}`));
    return false;
  }
  const result = await dapi.files.put(localPath, remotePath);
  if (output === 'quiet') return true;
  if (output === 'json') printOutput(result, output);
  else console.log(`Uploaded ${result.size} bytes to ${result.path}`);
  return true;
}

async function handleUserBlock(dapi: NodeDapi, rest: string[], output: OutputFormat): Promise<boolean> {
  if (!rest[0]) {
    printError(new Error('Usage: grok s users block <id-or-login>'));
    return false;
  }
  const user = await dapi.users.find(rest[0]);
  await dapi.users.block(user);
  if (output !== 'quiet') console.log(`Blocked ${user?.login ?? rest[0]}`);
  return true;
}

async function handleUserUnblock(dapi: NodeDapi, rest: string[], output: OutputFormat): Promise<boolean> {
  if (!rest[0]) {
    printError(new Error('Usage: grok s users unblock <id-or-login>'));
    return false;
  }
  const user = await dapi.users.find(rest[0]);
  await dapi.users.unblock(user);
  if (output !== 'quiet') console.log(`Unblocked ${user?.login ?? rest[0]}`);
  return true;
}

async function handleUserInvite(dapi: NodeDapi, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  const email = rest[0] !== undefined ? String(rest[0]) : undefined;
  const prefix = argv.prefix !== undefined ? String(argv.prefix) : undefined;
  if (argv['send-email'] && (!email || prefix !== undefined)) {
    printError(new Error('Usage: grok s users invite <email> --send-email (no --prefix: only a link has a code)'));
    return false;
  }
  const link = await dapi.users.invite(email, !!argv['send-email'], prefix);
  if (output === 'json') printOutput({email: email ?? null, link: link || null}, output);
  else if (link) console.log(link);
  else if (output !== 'quiet') console.log(`Invitation sent to ${email}`);
  return true;
}

async function handleTablesDownload(dapi: NodeDapi, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  const name = rest[0];
  if (!name) {
    printError(new Error('Usage: grok s tables download <name-or-id> [-O <file>]'));
    return false;
  }
  const csv = await dapi.tables.download(name);
  const outFile: string | undefined = argv['output-file'] ?? argv.O;
  if (outFile) {
    fs.writeFileSync(outFile, csv);
    if (output !== 'quiet') console.log(`Wrote ${csv.length} bytes to ${outFile}`);
  }
  else
    process.stdout.write(csv);
  return true;
}

async function installPackages(dapi: NodeDapi, targets: {name: string; version: string}[], output: OutputFormat): Promise<PackageOpResult[]> {
  const results: PackageOpResult[] = [];
  for (const t of targets) {
    let name = t.name;
    try {
      const pkg = await dapi.packages.resolve(t.name);
      if (pkg) name = pkg.name;
      if (output === 'table') console.log(`Installing ${name} (${t.version})...`);
      const id = await dapi.packages.install(name, t.version);
      // the server returns the published id for any existing explicit version
      // (even an already-current one), so null means the version doesn't exist
      if (!id && t.version !== 'latest')
        results.push({package: name, version: t.version, status: 'error', error: `Version '${t.version}' not found`});
      else
        results.push({package: name, version: t.version, status: id ? 'installed' : 'noop', id: id ?? undefined});
    }
    catch (err: any) {
      results.push({package: name, version: t.version, status: 'error', error: (err?.message ?? String(err)).replace(/\s*\n\s*/g, '; ')});
    }
  }
  return results;
}

function printPackageOps(results: PackageOpResult[], output: OutputFormat): void {
  if (output === 'quiet') {
    for (const r of results)
      if (r.id) console.log(r.id);
  }
  else
    printOutput(results, output);
  if (results.some((r) => r.status === 'error')) process.exitCode = 1;
}

async function handlePackagesInstall(dapi: NodeDapi, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  if (!rest.length) {
    printError(new Error('Usage: grok s packages install <name> [<name> ...] [--version <v>]'));
    return false;
  }
  if (argv.version !== undefined && rest.length > 1) {
    printError(new Error('--version applies to a single package'));
    return false;
  }
  const version = argv.version !== undefined ? String(argv.version) : 'latest';
  const results = await installPackages(dapi, rest.map((r) => ({name: String(r), version})), output);
  printPackageOps(results, output);
  return true;
}

async function handlePackagesUninstall(dapi: NodeDapi, rest: string[], output: OutputFormat): Promise<boolean> {
  if (!rest[0]) {
    printError(new Error('Usage: grok s packages uninstall <name-or-id>'));
    return false;
  }
  const result = await dapi.packages.uninstall(rest[0]);
  if (output === 'json' || output === 'csv') printOutput(result, output);
  else if (output === 'quiet') console.log(result.id);
  else
    console.log(result.repoBacked
      ? `Uninstalled ${result.name} (package entry kept — reinstall with 'grok s packages install ${result.name}')`
      : `Deleted local package ${result.name}`);
  return true;
}

async function handlePackagesShare(dapi: NodeDapi, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  const [name, ...groupArgs] = rest;
  if (!name || !groupArgs.length) {
    printError(new Error('Usage: grok s packages share <name-or-id> <group>[,<group>...] [--access View|Edit]'));
    return false;
  }
  const groups = groupArgs.flatMap((g) => g.split(',')).map((g) => g.trim()).filter(Boolean).join(',');
  const access = typeof argv.access === 'string' ? argv.access : 'View';
  if (access !== 'View' && access !== 'Edit') {
    printError(new Error(`Invalid --access '${access}'. Use 'View' or 'Edit'.`));
    return false;
  }
  const pkg = await dapi.packages.resolve(name);
  if (!pkg) {
    printError(new Error(`Package '${name}' not found`));
    return false;
  }
  const result = await dapi.shares.share(pkg.id, groups, access);
  printOutput(result, output);
  if (result?.status === 'failed') process.exitCode = 1;
  return true;
}

async function handlePackagesVersions(dapi: NodeDapi, rest: string[], output: OutputFormat): Promise<boolean> {
  if (!rest[0]) {
    printError(new Error('Usage: grok s packages versions <name-or-id>'));
    return false;
  }
  const versions = await dapi.packages.versions(rest[0]);
  const flat = versions.map((v: any) => ({
    version: v?.version ?? '',
    current: v?.isCurrent ?? false,
    latest: v?.isLatest ?? false,
    local: v?.isLocal ?? false,
    remote: v?.isRemote ?? false,
    debug: v?.debug ?? false,
    id: v?.id ?? '',
  }));
  printOutput(flat, output);
  return true;
}

async function handlePackagesSetVersion(dapi: NodeDapi, rest: string[], output: OutputFormat): Promise<boolean> {
  if (!rest[0] || rest[1] === undefined) {
    printError(new Error('Usage: grok s packages set-version <name> <version>'));
    return false;
  }
  const version = String(rest[1]);
  const pkg = await dapi.packages.resolve(String(rest[0]));
  const name = pkg?.name ?? String(rest[0]);
  const id = await dapi.packages.install(name, version);
  if (!id) {
    printError(new Error(`Version '${version}' not found for package '${name}'`));
    return false;
  }
  if (output === 'quiet') console.log(id);
  else if (output === 'json' || output === 'csv') printOutput({package: name, version, id}, output);
  else console.log(`${name} -> ${version} (published package ${id})`);
  return true;
}

async function handlePackagesOutdated(dapi: NodeDapi, output: OutputFormat): Promise<boolean> {
  const rows = await dapi.packages.outdated();
  if (!rows.length && output === 'table') {
    console.log('All packages up to date.');
    return true;
  }
  printOutput(rows, output);
  return true;
}

async function handlePackagesUpdate(dapi: NodeDapi, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  const all = argv.all === true;
  if (!all && !rest.length) {
    printError(new Error('Usage: grok s packages update <name> [<name> ...] | --all'));
    return false;
  }
  const outdated = await dapi.packages.outdated();
  const results: PackageOpResult[] = [];
  // a package tracking 'latest' keeps that auto-update intent; a pinned one gets
  // pinned to the concrete registry-latest version
  const targetVersion = (o: {desiredVersion: string; latest: string}) => o.desiredVersion === 'latest' ? 'latest' : o.latest;
  let targets: {name: string; version: string}[];
  if (all) {
    targets = outdated.map((o) => ({name: o.name, version: targetVersion(o)}));
    if (!targets.length && output === 'table') {
      console.log('All packages up to date.');
      return true;
    }
  }
  else {
    targets = [];
    for (const r of rest) {
      const raw = String(r);
      let pkg: any = null;
      try {
        pkg = await dapi.packages.resolve(raw);
      }
      catch (err: any) {
        results.push({package: raw, version: '', status: 'error', error: (err?.message ?? String(err)).replace(/\s*\n\s*/g, '; ')});
        continue;
      }
      if (!pkg) {
        results.push({package: raw, version: '', status: 'error', error: 'Package not found'});
        continue;
      }
      const o = outdated.find((x) => x.name === pkg.name);
      if (o) {
        targets.push({name: pkg.name, version: targetVersion(o)});
        continue;
      }
      const versions: any[] = Array.isArray(pkg.publishedVersions) ? pkg.publishedVersions : [];
      const installed = versions.some((v) => v?.isCurrent && !v?.debug);
      results.push({package: pkg.name, version: '', status: 'noop', note: installed ? 'already up to date' : 'not installed'});
    }
  }
  results.push(...await installPackages(dapi, targets, output));
  printPackageOps(results, output);
  return true;
}

async function handleTablesUpload(dapi: NodeDapi, rest: string[], output: OutputFormat): Promise<boolean> {
  const [name, localPath] = rest;
  if (!name || !localPath) {
    printError(new Error('Usage: grok s tables upload <name> <file.csv|file.d42>'));
    return false;
  }
  if (!fs.existsSync(localPath)) {
    printError(new Error(`Local file not found: ${localPath}`));
    return false;
  }
  const ct = path.extname(localPath).toLowerCase() === '.d42'
    ? 'application/octet-stream' : 'text/csv';
  const result = await dapi.tables.upload(name, localPath, ct);
  if (output === 'quiet') console.log(result?.ID ?? result?.id ?? '');
  else printOutput(result, output);
  return true;
}

/**
 * Normalize common type aliases to the server's `source` field. The server uses
 * four discriminators: `function` (standalone), `function-package` (bundled in a
 * plugin package), `script`, `data-query`. `--type function` broadens to both
 * standalone and package funcs since that matches user intent.
 */
function funcTypeClause(t: string): string {
  const v = t.toLowerCase();
  if (v === 'query' || v === 'data-query' || v === 'dataquery') return 'source="data-query"';
  if (v === 'script') return 'source="script"';
  if (v === 'package' || v === 'package-function' || v === 'packagefunc') return 'source="function-package"';
  if (v === 'function' || v === 'func') return '(source="function" or source="function-package")';
  return `source="${v}"`;
}

async function handleFunctionsList(dapi: NodeDapi, argv: any, limit: number, offset: number,
                                   userFilter: string, output: OutputFormat): Promise<boolean> {
  const typeArg: string | undefined = argv.type;
  const language: string | undefined = argv.language;
  const pkg: string | undefined = argv.package;

  // --language only makes sense for scripts; if the user left --type off, imply 'script'.
  const effectiveType = typeArg ?? (language ? 'script' : undefined);

  const clauses: string[] = [];
  if (effectiveType) clauses.push(funcTypeClause(effectiveType));
  if (pkg) clauses.push(`package.shortName="${pkg}"`);
  if (userFilter) clauses.push(`(${userFilter})`);
  const composed = clauses.join(' and ');

  // Pull a generous batch; the server's public functions endpoint ignores limit/page
  // today, so pagination is done client-side below.
  let results: any[] = await dapi.functions.filter(composed).by(10000).list();

  // `language` lives on the Script subclass and isn't queryable via smart filter —
  // post-filter in Node. Same for any other subclass-only attribute we add later.
  if (language) {
    const want = language.toLowerCase();
    results = results.filter((f) => (f?.language ?? '').toLowerCase() === want);
  }

  if (offset > 0) results = results.slice(offset);
  if (limit > 0) results = results.slice(0, limit);

  printOutput(results, output);
  return true;
}

async function handleRaw(dapi: NodeDapi, method: string | undefined, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  if (!method || !rest[0]) {
    printError(new Error('Usage: grok s raw <METHOD> <path> [--json body.json | --data \'{"k": 1}\']\n  e.g. grok s raw GET /users/current   (paths are API-relative; a leading /api is accepted)'));
    return false;
  }
  let body: any;
  if (argv.json)
    body = readJsonFile(argv.json);
  else if (argv.data !== undefined) {
    try { body = JSON.parse(String(argv.data)); }
    catch { body = String(argv.data); }
  }
  const result = await dapi.raw(method, String(rest[0]), body);
  printOutput(result, output);
  return true;
}

async function handleSync(dapi: NodeDapi, subject: string | undefined, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  // Read-only mirror of core/server/datlas/lib/src/routers/sync.dart. A setup is an
  // EntitySyncFunc (/entity_sync_funcs); the server has no run route, runs come from
  // the UI or the setup's schedule.
  const verb = rest[0];
  // a 1.27 server has no /sync routes at all: report that as "not found", not as a failure
  const callSync = async (method: string, path: string, body?: any): Promise<any> => {
    try {
      return await dapi.raw(method, path, body);
    } catch (err: any) {
      if (err?.apiError?.errorCode === 404) return null;
      throw err;
    }
  };
  if (subject === 'pairs' && verb === 'list') {
    const status = argv.status ? `?status=${encodeURIComponent(argv.status)}` : '';
    const pairs = await callSync('GET', `/sync/pairs${status}`);
    printOutput(pairs, output);
    return true;
  }
  if (subject === 'setups' && verb === 'list') {
    const pairId = argv.pair ?? rest[1];
    if (!pairId) { printError(new Error('Usage: grok s sync setups list --pair <pair-id>')); return false; }
    const setups = await callSync('GET', `/entity_sync_funcs?pairId=${encodeURIComponent(pairId)}`);
    printOutput(setups, output);
    return true;
  }
  if (subject === 'setup' && verb === 'get') {
    const id = rest[1];
    if (!id) { printError(new Error('Usage: grok s sync setup get <setup-id>')); return false; }
    const setup = await callSync('GET', `/entity_sync_funcs/${encodeURIComponent(id)}`);
    printOutput(setup, output);
    return true;
  }
  if (subject === 'setup' && verb === 'runs') {
    const id = rest[1];
    if (!id) { printError(new Error('Usage: grok s sync setup runs <setup-id>')); return false; }
    const runs = await callSync('GET', `/entity_sync_funcs/${encodeURIComponent(id)}/runs`);
    printOutput(runs, output);
    return true;
  }
  printError(new Error(
    'Usage:\n' +
    '  grok s sync pairs list [--status active|pending|revoked]\n' +
    '  grok s sync setups list --pair <pair-id>\n' +
    '  grok s sync setup get <setup-id>\n' +
    '  grok s sync setup runs <setup-id>'));
  return false;
}

async function handleHealthcheck(dapi: NodeDapi, argv: any, output: OutputFormat): Promise<boolean> {
  const module: string | undefined = argv.module;
  const path = module
    ? `/public/v1/healthcheck?module=${encodeURIComponent(module)}`
    : '/public/v1/healthcheck';
  const result = await dapi.client.get(path);
  const services: any[] = Array.isArray(result?.services) ? result.services : [];

  if (output === 'json') {
    printOutput(result, output);
    return true;
  }

  if (output !== 'quiet') {
    console.log(`status:  ${result?.status ?? ''}`);
    console.log(`server:  ${result?.server ?? ''}`);
    console.log(`version: ${result?.version ?? ''}`);
    console.log(`time:    ${result?.time ?? ''}`);
    console.log('');
  }
  if (services.length)
    printOutput(services, output);
  else if (module)
    throw new Error(`Module '${module}' is not reported by the server`);
  else if (output !== 'quiet')
    console.log('(no services reported)');
  return true;
}

async function handleStatus(dapi: NodeDapi, output: OutputFormat): Promise<boolean> {
  const [info, extended] = await Promise.all([dapi.serverStatus(), dapi.serverStatus(true)]);
  if (output === 'json') {
    printOutput({server: info, extended}, output);
    return true;
  }
  if (output === 'quiet') {
    console.log(info?.Version ?? '');
    return true;
  }
  const http = info?.['Http Server'];
  const fields = {...info, 'Http Server': undefined};
  const width = Math.max(...Object.keys(fields).map((k) => k.length)) + 2;
  for (const [k, v] of Object.entries(fields))
    if (v !== undefined) console.log(`${(k + ':').padEnd(width)}${v ?? ''}`);
  if (http)
    console.log(`${'Http Server:'.padEnd(width)}total ${http.total}, active ${http.active}, idle ${http.idle}, closing ${http.closing}`);
  // Non-admins get the plain count back; admins get {"METHOD url": inFlight}.
  const active = extended?.['Http Server']?.active;
  if (active && typeof active === 'object') {
    console.log('');
    const rows = Object.entries(active).map(([request, count]) => ({request, count}));
    if (rows.length) printOutput(rows, output);
    else console.log('(no requests in flight)');
  }
  return true;
}

async function handleDescribe(dapi: NodeDapi, entityType: string | undefined, output: OutputFormat): Promise<boolean> {
  if (!entityType) {
    printError(new Error('Usage: grok s describe <entity|type>   e.g. grok s describe connections, grok s describe Project'));
    return false;
  }
  const result = await dapi.describe(String(entityType));
  if (output === 'json') {
    printOutput(result, output);
    return true;
  }
  if (output !== 'quiet' && result.type)
    console.log(`${result.type.name}${result.type.friendlyName && result.type.friendlyName !== result.type.name ? ` (${result.type.friendlyName})` : ''}  id ${result.type.id}${result.type.isPackageEntity ? '  package entity' : ''}\n`);
  if (!result.fields.length) {
    if (output !== 'quiet') console.log('(no entity of this type exists on the server to derive the fields from)');
    return true;
  }
  printOutput(output === 'quiet' ? result.fields.map((f) => f.field) : result.fields, output);
  return true;
}

async function handleFuncRun(dapi: NodeDapi, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  // `--debug 'Pkg:f()'` hands the call to --debug.
  let funcName = rest[0] ?? (typeof argv.debug === 'string' ? argv.debug : undefined);
  const debug = isDebug(argv);
  if (!funcName) {
    printError(new Error('Usage: grok s functions run <Name:function(args...)> [--json params.json] [--debug]'));
    return false;
  }

  let params: Record<string, any> = {};

  if (argv.json) {
    const fs = require('fs');
    try {
      params = JSON.parse(fs.readFileSync(argv.json, 'utf8'));
    } catch (err: any) {
      printError(new Error(`Cannot read params file: ${err.message}`));
      return false;
    }
  } else {
    const parsed = parseFuncCall(funcName);
    funcName = parsed.name;
    params = parsed.params;
    if (Object.keys(params).some((k) => /^\d+$/.test(k)))
      params = mapPositionalParams(params, (await dapi.functions.find(funcName))?.parameterInfos, funcName);
  }

  const result = await dapi.functions.run(funcName, params, debug);
  printOutput(result, output);
  return true;
}

function readJsonFile(jsonPath: string): any {
  return JSON.parse(fs.readFileSync(jsonPath, 'utf8'));
}

function readJsonBody(argv: any, entity: string): any {
  if (!argv.json)
    throw new Error(`Usage: grok s ${entity} save --json ${entity}.json`);
  try {
    return readJsonFile(argv.json);
  } catch (err: any) {
    throw new Error(`Cannot read ${entity} file '${argv.json}': ${err.message}`);
  }
}

async function handleSharesAdd(dapi: NodeDapi, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  const [entity, ...groupArgs] = rest;
  if (!entity || !groupArgs.length) {
    printError(new Error('Usage: grok s shares add <entity-id-or-name> <group>[,<group>...] [--access Use|Full|<permission>]'));
    return false;
  }
  const groups = groupArgs.flatMap((g) => g.split(',')).map((g) => g.trim()).filter(Boolean).join(',');
  const access = typeof argv.access === 'string' ? argv.access : 'View';
  const result = await dapi.shares.share(await packageOrRepositoryId(dapi, String(entity)) ?? entity, groups, access);
  printOutput(result, output);
  if (result?.status === 'failed') process.exitCode = 1;
  return true;
}

async function handleSharesList(dapi: NodeDapi, rest: string[], output: OutputFormat): Promise<boolean> {
  if (!rest[0]) {
    printError(new Error('Usage: grok s shares list <entity-id-or-name>   e.g. grok s shares list "Admin:MyConnection"'));
    return false;
  }
  const entityId = await sharedEntityId(dapi, String(rest[0]));
  const perms: any[] = await dapi.shares.list(entityId);
  // the permissions route returns group ids only; a share touches a handful of groups
  const groups = new Map<string, any>();
  for (const id of new Set(perms.map((p) => p?.userGroup?.id).filter(Boolean)))
    groups.set(id, await dapi.groups.find(id));
  const flat = perms.map((p: any) => {
    const g = groups.get(p?.userGroup?.id) ?? p?.userGroup ?? {};
    return {
      group: g.friendlyName ?? g.name ?? g.id ?? '',
      groupId: g.id ?? '',
      access: p?.permission?.name ?? p?.permission?.friendlyName ?? '',
      personal: g.personal ?? false,
      inherited: p?.inheritedByLink === true,
      via: p?.entityId === entityId ? '' : p?.entityId ?? '',
    };
  });
  printOutput(flat, output);
  return true;
}

/** A bare name is a package or a package repository first: `/entities` answers a package's name with its
 *  published versions and files too, and never with a repository. */
async function packageOrRepositoryId(dapi: NodeDapi, token: string): Promise<string | undefined> {
  if (isUuid(token) || token.includes(':')) return undefined;
  const packages: any[] = await dapi.packages.listFull();
  const want = token.toLowerCase();
  const named = (e: any) => [e?.name, e?.friendlyName].some((n) => (n ?? '').toLowerCase() === want);
  return (packages.find(named) ?? packages.map((p) => p?.repository).find(named))?.id;
}

async function sharedEntityId(dapi: NodeDapi, token: string): Promise<string> {
  return isUuid(token) ? token : await packageOrRepositoryId(dapi, token) ?? (await resolveEntity(dapi, token)).id;
}

export async function handleSharesRevoke(dapi: NodeDapi, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  const [entity, ...groupArgs] = rest;
  if (!entity || !groupArgs.length) {
    printError(new Error('Usage: grok s shares revoke <entity-id-or-name> <group>[,<group>...] [--access <permission>]'));
    return false;
  }
  const entityId = await sharedEntityId(dapi, String(entity));
  const access = typeof argv.access === 'string' ? argv.access.toLowerCase() : undefined;
  const perms: any[] = await dapi.shares.list(entityId);
  const result: any[] = [];
  for (const name of groupArgs.flatMap((g) => String(g).split(',')).map((g) => g.trim()).filter(Boolean)) {
    const group = await dapi.groups.resolve(name);
    const granted = perms.filter((p) => p?.userGroup?.id === group.id &&
      (!access || (p?.permission?.name ?? '').toLowerCase() === access));
    for (const p of granted) {
      // a grant held by a containing project or space covers everything in it
      const own = p.entityId === entityId && p.inheritedByLink !== true;
      if (own) await dapi.shares.revoke(p.id);
      result.push({group: group.friendlyName ?? group.name, access: p.permission?.name ?? '',
        status: own ? 'revoked' : 'inherited', via: own ? '' : p.entityId ?? ''});
    }
    if (!granted.length)
      result.push({group: group.friendlyName ?? group.name, access: argv.access ?? '', status: 'not shared', via: ''});
  }
  printOutput(result, output);
  if (!result.some((r) => r.status === 'revoked')) process.exitCode = 1;
  return true;
}

async function handleUserSave(dapi: NodeDapi, argv: any, output: OutputFormat): Promise<boolean> {
  let body: any;
  try { body = readJsonBody(argv, 'users'); }
  catch (err: any) { printError(err); return false; }
  const result = await dapi.users.save(body);
  printOutput(result, output);
  return true;
}

async function handleGroupSave(dapi: NodeDapi, argv: any, output: OutputFormat): Promise<boolean> {
  let body: any;
  try { body = readJsonBody(argv, 'groups'); }
  catch (err: any) { printError(err); return false; }
  const saveRelations = argv['save-relations'] === true || argv.saveRelations === true;
  const result = await dapi.groups.save(body, saveRelations);
  printOutput(result, output);
  return true;
}

async function handleConnSave(dapi: NodeDapi, argv: any, output: OutputFormat): Promise<boolean> {
  if (!argv.json) {
    printError(new Error('Usage: grok s connections save --json conn.json [--save-credentials]'));
    return false;
  }
  let body: any;
  try {
    body = readJsonFile(argv.json);
  } catch (err: any) {
    printError(new Error(`Cannot read connection file '${argv.json}': ${err.message}`));
    return false;
  }
  const saveCredentials = argv['save-credentials'] === true || argv.saveCredentials === true;
  const result = await dapi.connections.save(body, saveCredentials);
  printOutput(result, output);
  return true;
}

async function handleConnTest(dapi: NodeDapi, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  let body: any;
  if (argv.json) {
    try {
      body = readJsonFile(argv.json);
    } catch (err: any) {
      printError(new Error(`Cannot read connection file '${argv.json}': ${err.message}`));
      return false;
    }
  } else if (rest[0]) {
    body = await dapi.connections.find(rest[0]);
  } else {
    printError(new Error('Usage: grok s connections test <id-or-name> | --json conn.json'));
    return false;
  }
  await dapi.connections.test(body);
  if (output !== 'quiet') console.log('ok');
  return true;
}

async function handleGroupAddMembers(dapi: NodeDapi, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  const [group, ...members] = rest;
  if (!group || !members.length) {
    printError(new Error('Usage: grok s groups add-members <group> <member> [<member> ...] [--admin] [--user]'));
    return false;
  }
  const isAdmin = argv.admin === true;
  const personalOnly = argv.user === true;
  const results = await dapi.groups.addMembers(group, members, isAdmin, personalOnly);
  printOutput(results, output);
  const anyError = results.some((r) => r.status === 'error');
  if (anyError) process.exitCode = 1;
  return true;
}

async function handleGroupRemoveMembers(dapi: NodeDapi, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  const [group, ...members] = rest;
  if (!group || !members.length) {
    printError(new Error('Usage: grok s groups remove-members <group> <member> [<member> ...] [--user]'));
    return false;
  }
  const personalOnly = argv.user === true;
  const results = await dapi.groups.removeMembers(group, members, personalOnly);
  printOutput(results, output);
  const anyError = results.some((r) => r.status === 'error');
  if (anyError) process.exitCode = 1;
  return true;
}

async function handleGroupListMembers(dapi: NodeDapi, verb: string, rest: string[], argv: any, output: OutputFormat): Promise<boolean> {
  if (!rest[0]) {
    printError(new Error(`Usage: grok s groups ${verb} <group-or-login> [--admin | --no-admin] [--user]`));
    return false;
  }
  const admin: boolean | undefined = typeof argv.admin === 'boolean' ? argv.admin : undefined;
  const personalOnly = argv.user === true;
  const result = verb === 'list-members'
    ? await dapi.groups.getMembers(String(rest[0]), admin, personalOnly)
    : await dapi.groups.getMemberships(String(rest[0]), admin, personalOnly);
  printOutput(result, output);
  return true;
}

async function handleBatch(dapi: NodeDapi, argv: any, verb: string | undefined, rest: string[], output: OutputFormat): Promise<boolean> {
  let request: BatchRequest;

  if (verb?.endsWith('.json') && rest.length === 0) {
    // grok s batch manifest.json
    let raw: any;
    try {
      raw = JSON.parse(fs.readFileSync(verb, 'utf8'));
    } catch (err: any) {
      printError(new Error(`Cannot read manifest file '${verb}': ${err.message}`));
      return false;
    }
    request = resolveManifestSources(raw);
  } else if (verb && ENTITIES.includes(verb)) {
    const batchVerb: string | undefined = rest[0];
    if (!batchVerb) {
      printError(new Error(`Usage: grok s batch ${verb} <verb> [args...]`));
      return false;
    }
    if (argv.json) {
      // grok s batch users create --json users.json
      let paramsArray: any[];
      try {
        const raw = JSON.parse(fs.readFileSync(argv.json, 'utf8'));
        paramsArray = Array.isArray(raw) ? raw : [raw];
      } catch (err: any) {
        printError(new Error(`Cannot read params file '${argv.json}': ${err.message}`));
        return false;
      }
      request = buildInlineManifest(verb, batchVerb, paramsArray);
    } else {
      // grok s batch files delete path1 path2 ...
      const batchArgs = rest.slice(1);
      if (!batchArgs.length) {
        printError(new Error(`Usage: grok s batch ${verb} ${batchVerb} <arg1> [arg2 ...]`));
        return false;
      }
      request = buildInlineManifest(verb, batchVerb, batchArgs);
    }
  } else {
    printError(new Error('Usage: grok s batch <entity> <verb> [args]\n       grok s batch <entity> <verb> --json params.json\n       grok s batch manifest.json'));
    return false;
  }

  const result = await dapi.batch(request);
  printBatchOutput(result, output);
  return result.summary.failed === 0 && result.summary.partial === 0;
}

export function buildInlineManifest(entity: string, verb: string, args: any[]): BatchRequest {
  const action = `${entity}.${verb}`;
  let operations: BatchOperation[];

  if (args.length > 0 && typeof args[0] === 'object') {
    // Array of param objects (from --json array)
    operations = args.map((p, i) => ({id: `op${i}`, action, params: p}));
  } else {
    // Array of string args — map to appropriate param key
    const paramKey = entity === 'files' ? 'path' : 'id';
    operations = (args as string[]).map((arg, i) => ({
      id: `op${i}`,
      action,
      params: {[paramKey]: arg},
    }));
  }

  return {operations};
}

export function resolveManifestSources(manifest: any): BatchRequest {
  if (!manifest.operations) return manifest;
  const operations = manifest.operations.map((op: any) => {
    if (op.action === 'files.put' && op.params?.source) {
      const sourcePath: string = op.params.source;
      const content = fs.readFileSync(sourcePath).toString('base64');
      const {source: _dropped, ...rest} = op.params;
      return {...op, params: {...rest, content}};
    }
    return op;
  });
  return {...manifest, operations};
}

export function parseFuncCall(expr: string): {name: string; params: Record<string, any>} {
  const parenIdx = expr.indexOf('(');
  if (parenIdx === -1) return {name: expr, params: {}};

  const name = expr.slice(0, parenIdx);
  const inner = expr.slice(parenIdx + 1, expr.lastIndexOf(')')).trim();

  if (!inner) return {name, params: {}};

  if (inner.startsWith('{')) {
    try {
      return {name, params: JSON.parse(inner.replace(/"(?:[^"\\]|\\.)*"|([{,]\s*)([a-zA-Z_]\w*)(\s*:)/g,
        (text, before, key, after) => key ? `${before}"${key}"${after}` : text))};
    }
    catch (err: any) {
      throw new Error(`Cannot parse the arguments ${inner}: ${err.message}. Expected JSON with double quotes: {name: "value"}`);
    }
  }

  // A quote opens a string only at the start of an argument, and a backslash is an ordinary character: 5'-ACGT, C/C=C\C
  const args = `${inner},`.matchAll(/\s*(?:"(.*?)"|'(.*?)'|([^,]*?))\s*,/gs);
  const positional = [...args].map(([, double, single, bare]) => double ?? single ?? (isNaN(Number(bare)) ? bare : Number(bare)));
  return {name, params: Object.fromEntries(positional.map((v, i) => [String(i), v]))};
}

export const HELP_SERVER = `
Usage: grok server <entity> <verb> [args] [options]
       grok s <entity> <verb> [args] [options]

Manage a Datagrok server from the command line.

Entities:
  users, groups, functions, connections, queries, scripts, packages, reports, files, tables
  (plus domains, shares, batch, raw, describe, healthcheck, sync, pull/push/migrate/diff/bundle below)
  observe (alias o): problems, problem rules, logger settings, errors, health metrics, timeline, cloud logs; grok s observe prints its verbs

Verbs:
  list      List entities (--filter, --limit, --offset)
  count     Count entities (--filter)
  get       Get a single entity by ID or name
  delete    Delete an entity by ID or name (users cannot be deleted: block them; functions: scripts and queries only)

Special commands:
  grok s functions run <Name:func(args)>              Call a function (positional args map onto its inputs)
  grok s functions list [--type <t>] [--language <l>] [--package <p>] [--filter <expr>]
                                                      Type: script|query|function|package
                                                      Language applies to scripts (python, r, julia, nodejs, octave, grok)
  grok s files list <connector>[/<path>] [-r]         List a share (recursive with -r): path, kind, size
  grok s files get <path>                             Download a file (returns bytes)
  grok s files delete <path>                          Delete a file
  grok s files put <local> <remote>                   Upload a local file
  grok s raw <METHOD> <path> [--json f | --data j]    Any API endpoint; path is API-relative (/users/current), /api prefix optional
  grok s describe <entity|type>                       Fields of an entity type (registry record + a live sample)
  grok s healthcheck [--module <name>]                Check server + per-module health
  grok s status                                       Server build, uptime, DB pool and HTTP connections
                                                      (/info/server); admins also see requests in flight
  grok s shares add <entity> <group>[,<group>...] [--access Use|Full|<permission>]
                                                      Share an entity with one or more groups
  grok s shares list <entity-id-or-name>              List who an entity is shared with
  grok s shares revoke <entity> <group>[,<group>...] [--access <permission>]
                                                      Remove a group's grants on an entity (all, or one permission)
  grok s users save --json user.json                  Create or update a user from a JSON file
  grok s groups save --json group.json [--save-relations]
                                                      Create or update a group from a JSON file
  grok s connections save --json conn.json [--save-credentials]
                                                      Create or update a connection from a JSON file
  grok s connections test <id-or-name>                Test connectivity of an existing connection
  grok s connections test --json conn.json            Test connectivity of a connection defined in JSON
  grok s groups add-members <group> <m>... [--admin]  Add one or more users/groups as members
  grok s groups remove-members <group> <m>...         Remove members (no-op if not a member)
  grok s groups list-members <group> [--admin] [--user]
                                                      List members (optionally filter by admin; --user: personal group)
  grok s groups list-memberships <group> [--admin] [--user]
                                                      List parent groups
  grok s users block <id-or-login>                    Block a user from the platform
  grok s users unblock <id-or-login>                  Unblock a previously blocked user
  grok s users invite [<email>] [--prefix <P>] [--send-email]
                                                      Invite a user; prints a login link (no email sent).
                                                      --prefix starts the code with <P> (e.g. ALEX-);
                                                      --send-email mails the invitation instead
  grok s tables upload <name> <file.csv|file.d42>     Upload a CSV or d42 binary as a Datagrok table
  grok s tables download <name|Project:Table|id> [-O <file>]
                                                      Download a table as CSV (stdout by default)
  grok s packages install <name>... [--version <v>]   Install latest (or pinned) versions from the registry
  grok s packages uninstall <name>                    Uninstall a package (repository entry is kept)
  grok s packages update <name>... | --all            Upgrade to the latest registry version
  grok s packages outdated                            Show installed vs latest registry versions
  grok s packages versions <name>                     List published versions (current/latest/debug flags)
  grok s packages set-version <name> <version>        Activate a specific published version
  grok s packages share <name> <group>[,...] [--access View|Edit]
                                                      Share a package with one or more groups
  grok s pull [<nqName|id>...] --out <dir>            Export entities into a bundle directory
  grok s push <bundle-dir> [--dry-run]                Import a bundle into the target server
  grok s migrate <selection> --from <a> --to <b>      Pull from one instance and push into another
  grok s diff <bundle-dir>                            What a push would change (read-only, plans with skip)
  grok s bundle ls <bundle-dir>                       List what a bundle contains
  grok s domains list [<schema>] [--filter <text>]    Domain schemas, or the tables of one schema
  grok s domains get <schema>|<schema.table> [<id>]   Manifest, a table's columns, or one row
  grok s domains query <schema.table> [--filter <expr>] [--columns a,b] [--sort 'a,!b'] [--expand x] [--limit n] [--offset n]
  grok s domains count <schema.table> [--filter <expr>]
  grok s domains insert <schema.table> --json rows.json | col=value ... [--error-on-duplicate]
  grok s domains update <schema.table> <id> --json values.json | col=value ... [--version n]
  grok s domains delete <schema.table> <id> | --filter <expr> [--limit n]
  grok s domains delete <schema> --force              Purge a user-managed schema with its data
  grok s domains upload <schema.table> <file.csv|.d42|.json> [--upsert] [--no-all-or-nothing] [--error-on-duplicate]
  grok s domains download <schema.table> [-O out.csv|out.d42] [--filter <expr>] [--columns a,b] [--sort s]
  grok s domains aggregate <schema.table> --measures 'count,sum(x) as t' [--group-by a,b] [--filter <expr>]
  grok s domains transaction <schema> --json ops.json  Ordered insert/update/delete ops, atomically
  grok s domains audit <schema>|<schema.table> [<id>] [--limit n]
  grok s domains access <schema.table>                What the current user may do on the table, per field
  grok s domains grants <schema>|<schema.table>       Direct permission grants on a schema or table
  grok s domains grant <schema>|<schema.table> <group>[,...] [--access View|Edit|Delete|Share|Extend]
  grok s domains revoke <schema>|<schema.table> <group>[,...] [--access <permission>]
  grok s domains create <name> [--friendly-name <t>] [--description <t>]
  grok s domains apply <schema> --json manifest.json [--dry-run] [--confirm-destructive] [--if-version <v>]
  grok s batch <entity> <verb> arg1 [arg2 ...]        Batch operation (one round-trip)
  grok s batch <entity> <verb> --json params.json     Batch from JSON array
  grok s batch manifest.json                          Run a workflow manifest
  grok s sync pairs list [--status <s>]               List cross-instance sync pairs (status: active|pending|revoked)
  grok s sync setups list --pair <pair-id>            List the named sync setups under a pair
  grok s sync setup get <setup-id>                    Inspect a setup (entries, direction, last run)
  grok s sync setup runs <setup-id>                   A setup's past runs (per-item outcome in options.syncResult)

Pull / push / migrate options:
  --out <dir>           Bundle directory to write (pull; merges into an existing bundle)
  --type <t,t>          conn, query, script, project, dashboard, space, view, layout, table,
                        file, group, job, notebook, model
  --name <glob>         Entity name glob: 'Cereal*' matches by prefix, '*demo*' anywhere
  --namespace <ns>      Everything under a namespace, recursively
  --space <nqName>      The space itself plus everything under it
  --author <login>      Entities authored by a login
  --tag <tag>           Entities carrying a tag
  --since <2w|date>     Entities updated since ('2w' means '-2w'; also --since=-2w)
  --filter <expr>       Smart-filter expression ANDed with the other flags
  --no-deps             Do not follow dependencies (never-travels rules still apply)
  --no-include-data     Do not pull table data (.d42) for pulled tables
  --include-files       Also pull the bytes of pulled files
  --replace             Clear the bundle directory before writing
  --dry-run             Push: print the plan and stop
  --on-conflict <p>     Push: what to do when the name is taken on the target by another id —
                        fail (default) aborts before any write, skip leaves the target alone
                        (and fails whatever depends on it), adopt writes into the twin and
                        records idmap.json, duplicate creates the bundle entity under its own
                        id next to the twin (a UserGroup cannot be duplicated — group names
                        are unique, so that row fails)
  --creds <file.yaml>   Push: target-side connection secrets, 'Ns:Conn:' then '  password: \${VAR}'
                        (a covered connection is always written, so a push rotates the secret)
  --from <alias|url>    Migrate: source instance (pulled from, never written to)
  --to <alias|url>      Migrate: target instance
  --keep                Migrate: keep the temporary bundle and print its path on stderr

Options:
  --host <alias|url>    Server alias from config or full URL
  --admin               Ask the server for an admin session, so the run sees entities the key's
                        own account cannot (other people's spaces). Refused unless the account
                        may start one; lasts for this command only
  --output <format>     Output format: table (default), json, csv, quiet
  --filter <text>       Smart filter expression
  --limit <n>           Page size (default: 50)
  --offset <n>          Start offset (default: 0)
  -r, --recursive       Recursive (for files list)
  --verbose             Print the stack of a runtime failure, not just its message
  --log [<spec>]        Keep what this command's requests log at <spec>, then collect it from
                        every server instance and print it to stderr: verbose (default),
                        standard, levels (error, warning, info, debug, audit, usage) and debug
                        flags (db, storage, credentials, ..., or all), comma-separated. Only
                        these requests are affected; no permission is needed
  --debug               functions run: a debug call, as the query debugger runs it; its log (the
                        query's stages) prints the same way
  --json <file>         Read a JSON body from a file (save, functions run, batch, raw)
  --data '<json>'       Inline JSON body for raw
  -O, --output-file     Write table download to a file instead of stdout
  --type <t>            Function discriminator: script | query | function | package
  --language <lang>     Script language: python, r, julia, nodejs, octave, grok
  --package <name>      Restrict to functions belonging to a package (by short name)
  --version <v>         Package version for 'packages install' (default: latest)
  --all                 For 'packages update': upgrade every outdated package

Batch manifest options (in manifest.json):
  stopOnError           Stop on first failure (default: true)
  transaction           Wrap DB ops in transaction (default: false)
  concurrency           Accepted (always treated as 1)

Examples:
  grok s users list
  grok s users list --output json --limit 10
  grok s users count --filter 'status = "active"'
  grok s users save --json user.json
  grok s groups save --json group.json --save-relations
  grok s shares add "JohnDoe:MyConnection" Chemists,Admins --access Edit
  grok s shares list <entity-uuid>
  grok s shares revoke "JohnDoe:MyConnection" Chemists
  grok s connections list --filter "PostgreSQL"
  grok s connections get <id>
  grok s connections delete <id>
  grok s connections save --json conn.json --save-credentials
  grok s connections test "JohnDoe:MyConnection"
  grok s connections test --json conn.json
  grok s functions run 'Chem:smilesToMw("ccc")'
  grok s functions run Chem:test --json params.json
  grok s functions run 'MyPkg:MyQuery()' --debug                   # the query's own log
  grok s functions run UsageAnalysis:Groups --log verbose,db       # and every SQL statement it ran
  grok s functions list --type script --language python --limit 20
  grok s functions list --package Chem --type query
  grok s functions list --package PowerPack --type package --filter 'name contains "grid"'
  grok s files list "System:AppData" -r
  grok s files put ./smiles.csv "System:DemoFiles/smiles.csv"
  grok s packages install Chem Bio PowerGrid
  grok s packages install Chem --version 1.14.0
  grok s packages update --all
  grok s packages versions Chem
  grok s packages share Chem Chemists --access View
  grok s raw GET /users/current
  grok s raw POST /public/v1/functions/Sin/call --data '{"x": 1}'
  grok s describe connections
  grok s tables download MyTable -O ./my-table.csv
  grok s users list --host dev
  grok s users list --host "https://mygrok.com/api"
  grok s groups add-members Admins alice bob --admin
  grok s groups remove-members Admins alice
  grok s groups list-members Admins --admin
  grok s groups list-memberships alice
  grok s pull Admin:CerealDemog --out ./bundle --host dev
  grok s pull Chemists --out ./bundle --host dev
  grok s pull --type script --author alice --no-deps --out ./bundle
  grok s bundle ls ./bundle
  grok s push ./bundle --host local --dry-run
  grok s push ./bundle --host local --on-conflict adopt
  grok s pull --type space --namespace MySpace --include-files --out ./bundle
  grok s push ./bundle --host prod --creds ./creds.yaml
  grok s migrate Chem:TargetDashboard --from dev --to prod --dry-run
  grok s diff ./bundle --host local
  grok s domains list
  grok s domains get grit.issue
  grok s domains query grit.issue --filter 'status = "open"' --sort '!created_on' --limit 20
  grok s domains insert grit.issue title="Crash on save" status=open
  grok s domains upload grit.issue ./issues.csv --upsert
  grok s domains download grit.issue -O ./issues.csv
  grok s domains grant grit.issue Chemists --access Edit
  grok s batch files delete "System:AppData/old.txt" "System:DemoFiles/tmp.txt"
  grok s batch users create --json users.json
  grok s batch manifest.json
  grok s batch files delete "System:AppData/a" "System:DemoFiles/b" --output json
`;
