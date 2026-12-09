#!/usr/bin/env node
// Which package tests a change needs: the packages it changes and the packages that depend on them.
// The Packages workflow runs it on a pull request; a developer runs the same from the repo root:
//
//   node .github/scripts/affected-tests.mjs                  # the working tree against origin/master
//   node .github/scripts/affected-tests.mjs --base HEAD^1 --head HEAD
//
// Source of truth: Turborepo's package graph and its list of affected packages (`turbo query`, the
// graph `turbo run --filter=...[base]` uses in the Workspace workflow), plus `grok.testDependencies`
// of each package.json: the packages a test run publishes to the stand next to the tested one.
// The limits (how many dependents a pull request tests, which packages stand in for the rest) are
// in .github/config/affected-tests.json of the repo under test.
import {execFileSync} from 'node:child_process';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import {fileURLToPath} from 'node:url';

// The stand serves this package from its image; the test job replaces it with the one built from
// the change (`serveJsApi` below). The root reaches it through the tools, but it is not one of them.
const JS_API = 'datagrok-api';

// What the test jobs run with. No package depends on these files, so the graph cannot tell.
const INFRA = [/^\.github\/workflows\/(packages|common_check)\.yaml$/, /^\.github\/(scripts|actions)\//,
  /^\.github\/config\/affected-tests\.json$/, /^docker\//];

// Names and paths come from the change under test and are printed to the job log and the summary
const safe = (s) => String(s).replace(/[^\w.@/+:= -]/g, '?');

const hasTests = (p) => !!p.manifest.scripts?.test && p.manifest.skipCI !== true &&
  path.basename(p.path).toLowerCase() !== 'docking'; // as Generate matrix decides

/**
 * files: [{status, path}] of the diff (renames split into a deletion and an addition).
 * packages: [{name, path, deps: [name], manifest}], the workspace.
 * affected: Map name -> reason as Turborepo reports it (its type, then `: file` if it names one), or
 *   null: Turborepo could not tell.
 * packageDirs: the glob of package folders, e.g. packages/* or plugins/STAR/STAR.
 * config: {budget, wide: [folder name], onlyWhenChanged: [folder name], nightly: [folder name]}.
 * baseManifest: folder -> the package.json it had before the change, or null.
 * lockfile: the folders whose entries in pnpm-lock.yaml the change touches.
 * seed: the pull request number: which of the dependents over the limit get their turn.
 */
export function select({files, packages, affected, packageDirs, config = {}, baseManifest = () => null, lockfile = new Set(), seed = 0}) {
  const budget = config.budget ?? 12;
  const wide = config.wide ?? [];
  const late = config.onlyWhenChanged ?? [];
  const glob = packageDirs.split('/');
  const inDirs = (p) => {
    const s = p.split('/');
    return s.length === glob.length && glob.every((g, i) => g === '*' || g === s[i]);
  };
  const byName = new Map(packages.map((p) => [p.name, p]));
  const owners = packages.filter((p) => p.path).sort((a, b) => b.path.length - a.path.length);
  const owner = (f) => owners.find((p) => f.startsWith(p.path + '/'));

  const changed = new Set();
  const removed = new Set();
  const infra = [];
  let outside = 0;
  const held = new Map(); // folder -> whether it held a package before the change
  const formerPackage = (f) => f.split('/').slice(0, -1).map((_, i, s) => s.slice(0, s.length - i).join('/'))
    .find((d) => held.has(d) ? held.get(d) : held.set(d, !!baseManifest(d)?.name).get(d));
  for (const {status, path: f} of files) {
    const o = owner(f);
    const dir = f.split('/').slice(0, glob.length).join('/');
    const former = !o && status === 'D' ? formerPackage(f) : null;
    if (o)
      changed.add(o.name);
    else if (f.split('/').length > glob.length && inDirs(dir))
      removed.add(dir); // a package folder with no package.json any more
    else if (former)
      removed.add(former); // a library, or another package outside the package folders
    else if (INFRA.some((r) => r.test(f)))
      infra.push(f);
    else
      outside++;
  }

  // Who uses whom. A dependency is compiled into its user's bundle, so it carries a change on to the
  // user's users. A test dependency is published to the user's stand and carries it one step only.
  const users = new Map(packages.map((p) => [p.name, new Set()]));
  const testUsers = new Map(packages.map((p) => [p.name, []]));
  for (const p of packages) {
    for (const d of p.deps)
      if (d !== p.name) users.get(d)?.add(p.name);
    for (const d of p.manifest.grok?.testDependencies ?? [])
      testUsers.get(d)?.push(p.name);
  }
  // name -> how far: 1 uses it directly, 2 through another library, 3 as a test dependency
  const reach = (from) => {
    const seen = new Map();
    for (const queue = [from]; queue.length;) {
      const at = queue.shift();
      for (const u of users.get(at)) {
        if (!seen.has(u) && seen.set(u, at === from ? 1 : 2))
          queue.push(u);
      }
    }
    for (const u of [from, ...seen.keys()])
      testUsers.get(u).forEach((t) => seen.has(t) || seen.set(t, 3));
    return seen;
  };
  const closure = (from, skip = []) => {
    const seen = new Set();
    for (const queue = [from]; queue.length;) {
      for (const d of byName.get(queue.pop())?.deps ?? [])
        if (!seen.has(d) && d !== '//' && !skip.includes(d) && seen.add(d)) queue.push(d);
    }
    return seen;
  };
  // The repo's own build and test tools (what the root package depends on): every job runs with them
  const tools = closure('//', [JS_API]);
  const toolsChanged = [...changed].filter((c) => tools.has(c));
  const via = new Map(); // package -> {from: how it uses the change, far}
  const reached = (name, from, far) => via.set(name, {from: [...new Set([...(via.get(name)?.from ?? []), from])], far: Math.min(far, via.get(name)?.far ?? 3)});
  const label = (far, what) => `${far === 3 ? 'tests with' : 'uses'} ${what}`;
  for (const c of changed) {
    if (!tools.has(c))
      reach(c).forEach((far, u) => reached(u, label(far, safe(c)), far));
  }
  // A library whose own dependencies changed in the lockfile: its users, as for a change to it
  for (const p of packages) {
    if (lockfile.has(p.path) && p.path && !inDirs(p.path) && !tools.has(p.name) && !changed.has(p.name))
      reach(p.name).forEach((far, u) => reached(u, label(far, `${safe(p.name)} (its dependencies changed in pnpm-lock.yaml)`), far));
  }
  // A removed package is in no graph any more: its users are the packages that name it now or did before
  const gone = [];
  const lost = [];
  const moved = [];
  const names = (m, name) => m && (['dependencies', 'devDependencies', 'peerDependencies'].some((k) => name in (m[k] ?? {})) ? 1 :
    (m.grok?.testDependencies ?? []).includes(name) ? 3 : 0);
  for (const dir of removed) {
    const m = baseManifest(dir);
    if (!m?.name) {
      lost.push(dir);
      continue;
    }
    if (byName.has(m.name)) { // moved or renamed: its new folder is a changed package
      moved.push(`${safe(dir)} → ${safe(byName.get(m.name).path)}`);
      continue;
    }
    gone.push(dir);
    const what = `${safe(m.name)} (removed by this change)`;
    for (const p of packages) {
      const far = names(p.manifest, m.name) || (p.path ? names(baseManifest(p.path), m.name) : 0);
      if (far)
        reached(p.name, label(far, what), far);
      if (far === 1)
        reach(p.name).forEach((f, u) => reached(u, label(f === 3 ? 3 : 2, what), f === 3 ? 3 : 2));
    }
  }
  const few = (list) => list.slice(0, 3).map(safe).join(', ') + (list.length > 3 ? ', ...' : '');
  const cause = affected === null ? 'Turborepo could not tell what the change affects' :
    infra.length ? `the change touches what every test job runs with (${few(infra)})` :
      toolsChanged.length ? `the change touches the build and test tools (${few(toolsChanged)})` :
        lost.length ? `the change touches a package folder that has no package.json, now or before (${few(lost)})` : null;

  const run = [];
  const notRun = [];
  const dependents = [];
  const unknown = [];
  const tooLong = [];
  const tested = new Set(); // what runs with its tests, not build and check only
  for (const p of packages.filter((p) => inDirs(p.path)).sort((a, b) => a.path.localeCompare(b.path))) {
    const reason = affected?.get(p.name)?.split(':')[0];
    let dep;
    if (changed.has(p.name)) {
      if (hasTests(p))
        tested.add(p.path);
      run.push({dir: p.path, why: hasTests(p) ? 'changed' : 'changed; it has no tests in CI: build and check only'});
      continue;
    }
    if (!hasTests(p))
      continue;
    if (via.has(p.name))
      dep = {why: via.get(p.name).from.join(', '), far: via.get(p.name).far};
    else if ((!cause && reason === 'LockfileChanged') || lockfile.has(p.path)) // also under a global change, which hides it
      dep = {why: 'its dependencies changed in pnpm-lock.yaml', far: 1};
    else if (!cause && !reason)
      continue; // not affected
    if (late.includes(path.basename(p.path)))
      tooLong.push(p.path);
    else if (dep)
      dependents.push({dir: p.path, ...dep});
    else // root configuration, or a reason this script cannot explain
      unknown.push({dir: p.path, reason: cause ?? `Turborepo reports ${safe(affected.get(p.name))}`});
  }

  const notes = [];
  const isWide = (d) => wide.includes(path.basename(d.dir));
  // The stand-ins, then the nearest; among equals each pull request starts at another package, so
  // every one of them gets its turn
  const order = (d) => (isWide(d) ? 0 : 100) + d.far * 10;
  const turn = (list) => [...list.slice(seed % list.length), ...list.slice(0, seed % list.length)];
  const ordered = [...new Set(dependents.map(order))].sort((a, b) => a - b)
    .flatMap((o) => turn(dependents.filter((d) => order(d) === o)));
  run.push(...ordered.slice(0, budget).map(({dir, why}) => (tested.add(dir), {dir, why})));
  if (ordered.length > budget) {
    notes.push(`${ordered.length} packages are affected through their dependencies; a pull request tests ${budget} of them: ` +
      'the stand-ins first, then the direct users of the changed code, then the indirect ones. Among equals the choice ' +
      'moves on with the pull request number, so each of them gets its turn.');
    notRun.push({kind: 'budget', why: `Affected through their dependencies, over the limit of ${budget}.`,
      dirs: ordered.slice(budget).map((d) => d.dir).sort()});
  }
  if (tooLong.length)
    notRun.push({kind: 'late', why: 'Affected, but run only when they change themselves: their run is too long for a pull request.', dirs: tooLong});

  if (unknown.length) {
    // The stand-ins that run with their tests stand in for the rest. If none does (renamed, moved, out of CI), all run.
    const standIn = wide.length && [...run.filter((r) => tested.has(r.dir)), ...unknown].some(isWide);
    const picked = standIn ? unknown.filter(isWide) : unknown;
    run.push(...picked.map((u) => ({dir: u.dir, why: standIn ? 'a stand-in for every package' : 'every package may be affected'})));
    const standing = wide.filter((w) => [...tested, ...picked.map((u) => u.dir)].some((d) => path.basename(d) === w));
    const absent = wide.filter((w) => !standing.includes(w));
    const except = tooLong.length ? ', except the ones that run only when they change themselves' : '';
    notes.push(`Every package may be affected: ${[...new Set(unknown.map((u) => u.reason))].join('; ')}. ` +
      (standIn ? `The stand-ins (${standing.map(safe).join(', ')}) run for all of them.` +
        (absent.length ? ` Not standing in: ${absent.map(safe).join(', ')} (no tests in CI here).` : '') :
        wide.length ? `None of the stand-ins (${wide.map(safe).join(', ')}) is a package with tests here, so all of them run${except}.` :
          `All of them run${except}.`));
    const rest = unknown.filter((u) => !picked.includes(u));
    if (rest.length)
      notRun.push({kind: 'stand-ins', why: 'May be affected; the dependency graph cannot tell. The stand-ins run for them.', dirs: rest.map((u) => u.dir)});
  }
  // What the nightly build does not test either is tested nowhere until it changes itself
  if (config.nightly) {
    for (const n of notRun)
      n.nowhere = n.dirs.filter((d) => !config.nightly.includes(path.basename(d)));
  }

  const jsApi = byName.get(JS_API);
  const reachesJsApi = !!jsApi && [JS_API, ...closure(JS_API)].some((n) => changed.has(n));
  const generated = reachesJsApi ? files.filter((f) => f.path.startsWith(jsApi.path + '/') && f.path.endsWith('.g.ts')) : [];
  // Generated files come with a platform change: served on a stand without it, every test could fail
  const serveJsApi = reachesJsApi && !generated.length;
  if (serveJsApi)
    notes.push(`The change reaches ${JS_API}: each test job builds it and puts it in its stand, so the tests run with the changed API.`);
  else if (reachesJsApi) {
    notes.push(`**Not covered here:** the change includes generated API files (${few(generated.map((f) => f.path))}). They come with a ` +
      'platform change that the stand (the `bleeding-edge` image) may not have yet, so the test jobs keep the stand\'s own js-api: ' +
      'the selected packages are built with the changed API but run with the old one.');
  }
  if (gone.length)
    notes.push(`Removed packages: ${gone.map(safe).join(', ')}. The packages that depend on them or test with them, now or before the change, are selected.`);
  if (moved.length)
    notes.push(`Moved packages: ${moved.join(', ')}.`);
  if (!run.length && !notRun.length)
    notes.push(`No changed file (of ${files.length}) affects a package with tests: no package test is needed.`);
  if (outside)
    notes.push(`Changed files outside every package: ${outside}.`);

  run.sort((a, b) => a.dir.localeCompare(b.dir));
  return {run, notRun, notes, serveJsApi};
}

export function summary({run, notRun, notes}, title, script = '.github/scripts/affected-tests.mjs') {
  const out = [`### ${title}`, ''];
  const list = (dirs) => dirs.map((d) => `\`${safe(d)}\``).join(', ');
  if (run.length) {
    out.push(`**Run (${run.length})**`, '', '| Package | Why |', '|---|---|');
    for (const r of run)
      out.push(`| \`${safe(r.dir)}\` | ${r.why} |`);
  }
  else
    out.push('**Nothing runs.**');
  for (const n of notRun) {
    out.push('', `**Not run (${n.dirs.length}).** ${n.why}`, '', list(n.dirs));
    if (n.nowhere?.length) {
      out.push('', `The nightly build tests ${n.dirs.length - n.nowhere.length} of them. **Tested nowhere until they change themselves ` +
        `(${n.nowhere.length}):** ${list(n.nowhere)}`);
    }
    else if (n.nowhere)
      out.push('', 'The nightly build tests all of them.');
  }
  if (notes.length)
    out.push('', ...notes.map((n) => `- ${n}`));
  out.push('', `<sub>Selected by <code>${script}</code>; run it from the repo root to see the same locally.</sub>`);
  return out.join('\n') + '\n';
}

// ---- command line ----

function git(...args) {
  return execFileSync('git', args, {encoding: 'utf8', maxBuffer: 1 << 28});
}

function turbo(root, query) {
  const local = path.join(root, 'node_modules', '.bin', 'turbo');
  const env = {...process.env, TURBO_TELEMETRY_DISABLED: '1'};
  const opts = {encoding: 'utf8', maxBuffer: 1 << 28, env, stdio: ['ignore', 'pipe', 'ignore']};
  let out;
  // In CI the checkout is the change under test: nothing in it is run, and its .npmrc is not read
  if (!process.env.CI && fs.existsSync(local))
    out = execFileSync(local, ['query', query], {...opts, cwd: root});
  else {
    // Not installed (the selection job installs nothing): the version the lockfile pins, from npm
    const version = /^ {2}turbo@(\d+\.\d+\.\d+[\w.-]*):/m.exec(fs.readFileSync(path.join(root, 'pnpm-lock.yaml'), 'utf8'))?.[1];
    if (!version)
      throw new Error('pnpm-lock.yaml pins no turbo version');
    const outside = fs.mkdtempSync(path.join(os.tmpdir(), 'affected-tests-'));
    // --skip-infer: not a turbo binary the change committed under node_modules
    out = execFileSync('npx', ['--yes', '--registry=https://registry.npmjs.org/', `turbo@${version}`, '--skip-infer', '--cwd', root, 'query', query],
      {...opts, cwd: outside});
  }
  const res = JSON.parse(out);
  if (res.errors?.length || !res.data)
    throw new Error(`turbo query: ${JSON.stringify(res.errors)}`);
  return res.data;
}

function listDirs(root, glob) {
  let dirs = [''];
  for (const g of glob.split('/')) {
    dirs = dirs.flatMap((d) => g !== '*' ? [path.join(d, g)] :
      fs.readdirSync(path.join(root, d), {withFileTypes: true}).filter((e) => e.isDirectory()).map((e) => path.join(d, e.name)));
    dirs = dirs.filter((d) => fs.existsSync(path.join(root, d)));
  }
  return dirs.map((d) => d.split(path.sep).join('/'));
}

// The workspace without Turborepo: the folders pnpm-workspace.yaml lists and what their package.json
// files depend on. Anything it cannot read is an error: a broken setup must not pass as nothing to test.
export function workspaceFromDisk(root) {
  const lines = fs.readFileSync(path.join(root, 'pnpm-workspace.yaml'), 'utf8').split(/\r?\n/);
  const start = lines.findIndex((l) => /^packages:\s*$/.test(l));
  const globs = [];
  for (let i = start + 1; start >= 0 && i < lines.length && !/^\S/.test(lines[i]); i++) {
    const m = /^\s+-\s+['"]?([^'"#\s]+)['"]?\s*(#.*)?$/.exec(lines[i]);
    if (m)
      globs.push(m[1]);
  }
  if (!globs.length || globs.some((g) => /[!{]|\*\*|[^/]\*|\*[^/]/.test(g)))
    throw new Error(`pnpm-workspace.yaml: cannot read the package folders (${globs.join(' ')})`);
  const manifest = (dir) => JSON.parse(fs.readFileSync(path.join(root, dir, 'package.json'), 'utf8'));
  const found = [{name: '//', path: '', manifest: manifest('')},
    ...globs.flatMap((g) => listDirs(root, g)).filter((d) => fs.existsSync(path.join(root, d, 'package.json')))
      .map((d) => ({name: manifest(d).name, path: d, manifest: manifest(d)}))];
  const names = new Set(found.map((p) => p.name));
  return found.map((p) => ({...p, deps: ['dependencies', 'devDependencies', 'peerDependencies', 'optionalDependencies']
    .flatMap((k) => Object.keys(p.manifest[k] ?? {})).filter((d) => names.has(d))}));
}

// importer folder -> its text in the `importers:` section of pnpm-lock.yaml
export function importers(text) {
  const out = new Map();
  let section = false;
  let key = null;
  for (const line of text.split(/\r?\n/)) {
    if (/^\S/.test(line))
      [section, key] = [line === 'importers:', null];
    else if (section && /^ {2}\S.*:\s*$/.test(line))
      out.set(key = line.trim().slice(0, -1).replace(/^(['"])(.*)\1$/, '$2'), '');
    else if (key !== null)
      out.set(key, out.get(key) + line + '\n');
  }
  return out;
}

function main() {
  const args = process.argv.slice(2);
  const arg = (name, def) => args.includes(name) ? args[args.indexOf(name) + 1] : def;
  const root = git('rev-parse', '--show-toplevel').trim();
  const head = arg('--head'); // none: the working tree
  const base = git('merge-base', arg('--base', 'origin/master'), head ?? 'HEAD').trim();
  const packageDirs = arg('--package-dirs', 'packages/*');
  const configPath = path.join(root, '.github', 'config', 'affected-tests.json');
  const config = fs.existsSync(configPath) ? JSON.parse(fs.readFileSync(configPath, 'utf8')) : {};
  const headSha = head ? git('rev-parse', head).trim() : null;
  const seed = parseInt(arg('--seed', ''), 10) || parseInt((headSha ?? '0').slice(0, 8), 16);

  const diff = git('-C', root, 'diff', '--name-status', '--no-renames', '-z', base, ...(head ? [head] : [])).split('\0');
  const files = [];
  for (let i = 0; i + 1 < diff.length; i += 2)
    files.push({status: diff[i], path: diff[i + 1]});
  if (!head) // the working tree: new files not added yet count too
    files.push(...git('-C', root, 'ls-files', '--others', '--exclude-standard', '-z').split('\0').filter(Boolean).map((f) => ({status: 'A', path: f})));
  const manifests = new Map();
  const baseManifest = (dir) => {
    if (!manifests.has(dir)) {
      try {
        manifests.set(dir, JSON.parse(execFileSync('git', ['-C', root, 'show', `${base}:${dir}/package.json`], {encoding: 'utf8', stdio: ['ignore', 'pipe', 'ignore']})));
      }
      catch {
        manifests.set(dir, null);
      }
    }
    return manifests.get(dir);
  };

  const manifest = (dir) => JSON.parse(fs.readFileSync(path.join(root, dir, 'package.json'), 'utf8'));
  let packages;
  let affected = null;
  try {
    const graph = turbo(root, 'query { packages { items { name path directDependencies { items { name } } } } }');
    packages = graph.packages.items.map((p) => ({name: p.name, path: p.path.split(path.sep).join('/'),
      deps: p.directDependencies.items.map((d) => d.name), manifest: manifest(p.path)}));
    const q = `query { affectedPackages(base: "${base}"${headSha ? `, head: "${headSha}"` : ''}) { items { name reason {
      __typename ... on GlobalDepsChanged { filePath } ... on DefaultGlobalFileChanged { filePath } } } } }`;
    affected = new Map(turbo(root, q).affectedPackages.items.map((p) =>
      [p.name, p.reason.__typename + (p.reason.filePath ? `: ${p.reason.filePath}` : '')]));
  }
  catch (e) {
    console.error(`::warning title=Affected tests::Turborepo could not tell what the change affects (${safe(String(e.message).split('\n')[0].slice(0, 80))}); selecting broadly`);
    packages = workspaceFromDisk(root);
  }

  const lockfile = new Set();
  if (files.some((f) => f.path === 'pnpm-lock.yaml')) {
    const show = (rev) => execFileSync('git', ['-C', root, 'show', `${rev}:pnpm-lock.yaml`], {encoding: 'utf8', maxBuffer: 1 << 28, stdio: ['ignore', 'pipe', 'ignore']});
    const read = (rev) => {
      try {
        return importers(rev ? show(rev) : fs.readFileSync(path.join(root, 'pnpm-lock.yaml'), 'utf8'));
      }
      catch {
        return new Map();
      }
    };
    const [before, after] = [read(base), read(headSha)];
    for (const k of new Set([...before.keys(), ...after.keys()]))
      if (before.get(k) !== after.get(k)) lockfile.add(k);
  }
  const result = select({files, packages, affected, packageDirs, config, baseManifest, lockfile, seed});
  // The folders go into a job matrix and from there into shell commands
  const bad = result.run.find((r) => !/^[\w.@/-]+$/.test(r.dir));
  if (bad)
    throw new Error(`Refusing a package folder with unusual characters: ${JSON.stringify(bad.dir)}`);
  // Another repo runs public's copy of this script
  const here = path.relative(root, fileURLToPath(import.meta.url)).split(path.sep).join('/');
  const script = here === '.github/scripts/affected-tests.mjs' ? here : 'datagrok-ai/public: .github/scripts/affected-tests.mjs';
  const text = summary(result, `Package tests for this change (${base.slice(0, 8)}..${headSha ? headSha.slice(0, 8) : 'working tree'})`, script);
  console.log(text);
  const count = (kind) => result.notRun.filter((n) => !kind || n.kind === kind).reduce((n, s) => n + s.dirs.length, 0);
  if (process.env.GITHUB_STEP_SUMMARY) {
    fs.appendFileSync(process.env.GITHUB_STEP_SUMMARY, text);
    // A warning only for what a look at the list could change: the dependents over the limit
    const over = count('budget');
    console.log(`::${over ? 'warning' : 'notice'} title=Package tests::${result.run.length} selected, ${count()} affected and not run` +
      (over ? ` (${over} of them over the limit of dependents)` : '') + '. The job summary lists them with the reasons.');
  }
  if (process.env.GITHUB_OUTPUT) {
    fs.appendFileSync(process.env.GITHUB_OUTPUT, `dirs=${result.run.map((r) => r.dir).join(' ')}\nselected=${result.run.length}\n` +
      `left=${count()}\njs_api=${result.serveJsApi}\n`);
  }
}

if (process.argv[1] && fs.realpathSync(process.argv[1]) === fileURLToPath(import.meta.url))
  main();
