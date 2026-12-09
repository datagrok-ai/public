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
import path from 'node:path';
import {fileURLToPath} from 'node:url';

// The test stand serves its own copy of these (build-config: PLATFORM_EXTERNALS; the stand's image
// has /js/api/js-api.js), so a package bundle never contains them and a stand test cannot see a
// change to them. Their consumers are reported, not run.
const STAND_PROVIDED = ['datagrok-api'];

// What the test jobs run with. No package depends on these files, so the graph cannot tell.
const INFRA = [/^\.github\/workflows\/(packages|common_check)\.yaml$/, /^\.github\/(scripts|actions)\//,
  /^\.github\/config\/affected-tests\.json$/, /^docker\//];

// Turborepo's reasons that the package graph explains; any other one is root configuration
const GRAPH_REASONS = ['FileChanged', 'DependencyChanged', 'DependentChanged', 'RootInternalDepChanged'];

const NIGHTLY = 'Not run on this pull request: the nightly build tests the packages on its list.';

/**
 * files: [{status, path}] of the diff (renames split into a deletion and an addition).
 * packages: [{name, path, deps: [name], manifest}], the workspace; with `affected` null (Turborepo
 *   could not tell) only the package folders are needed.
 * affected: Map name -> reason as Turborepo reports it (its type, then `: file` if it names one), or null.
 * packageDirs: the glob of package folders, e.g. packages/* or plugins/STAR/STAR.
 * config: {budget, wide: [folder name], onlyWhenChanged: [folder name]}.
 */
export function select({files, packages, affected, packageDirs, config = {}}) {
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
  for (const {path: f} of files) {
    const o = owner(f);
    const dir = f.split('/').slice(0, glob.length).join('/');
    if (o)
      changed.add(o.name);
    else if (f.split('/').length > glob.length && inDirs(dir))
      removed.add(dir); // a package folder with no package.json any more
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
  const reach = (from, through) => {
    const seen = new Map();
    for (const queue = [from]; queue.length;) {
      const at = queue.shift();
      for (const u of users.get(at)) {
        if (!seen.has(u) && seen.set(u, at === from ? 1 : 2) && through(u))
          queue.push(u);
      }
    }
    for (const u of [from, ...seen.keys()]) {
      if (through(u))
        testUsers.get(u).forEach((t) => seen.has(t) || seen.set(t, 3));
    }
    return seen;
  };
  // The repo's own build and test tools (what the root package depends on): every job runs with them
  const tools = new Set();
  for (const queue = ['//']; queue.length;) {
    for (const d of byName.get(queue.pop())?.deps ?? [])
      if (!tools.has(d) && d !== '//' && !STAND_PROVIDED.includes(d) && tools.add(d)) queue.push(d);
  }
  const toolsChanged = [...changed].filter((c) => tools.has(c));
  const via = new Map(); // package -> {from: the changed packages whose change its bundle or its stand gets, far}
  const viaStand = new Set(); // reached only through a package the stand provides
  for (const c of changed) {
    const real = STAND_PROVIDED.includes(c) || tools.has(c) ? new Map() : reach(c, (u) => !STAND_PROVIDED.includes(u));
    for (const [u, far] of real)
      via.set(u, {from: [...(via.get(u)?.from ?? []), c], far: Math.min(far, via.get(u)?.far ?? 3)});
    for (const u of reach(c, () => true).keys())
      if (!real.has(u)) viaStand.add(u);
  }
  const cause = affected === null ? 'Turborepo could not tell what the change affects' :
    infra.length ? `the change touches what every test job runs with (${infra.slice(0, 3).join(', ')}${infra.length > 3 ? ', ...' : ''})` :
      toolsChanged.length ? `the change touches the build and test tools (${toolsChanged.join(', ')})` : null;

  const hasTests = (p) => !!p.manifest.scripts?.test && p.manifest.skipCI !== true &&
    path.basename(p.path).toLowerCase() !== 'docking'; // as Generate matrix decides
  const run = [];
  const notRun = [];
  const dependents = [];
  const unknown = [];
  const standOnly = [];
  const tooLong = [];
  for (const p of packages.filter((p) => inDirs(p.path)).sort((a, b) => a.path.localeCompare(b.path))) {
    const reason = affected?.get(p.name)?.split(':')[0];
    if (changed.has(p.name))
      run.push({dir: p.path, why: hasTests(p) ? 'changed' : 'changed; it has no tests in CI: build and check only'});
    else if (!hasTests(p))
      continue;
    else if (via.has(p.name) && late.includes(path.basename(p.path)))
      tooLong.push(p.path);
    else if (via.has(p.name))
      dependents.push({dir: p.path, why: `uses ${via.get(p.name).from.join(', ')}`, far: via.get(p.name).far});
    else if (cause)
      unknown.push({dir: p.path, reason: cause});
    else if (!reason)
      continue; // not affected
    else if (reason === 'LockfileChanged')
      dependents.push({dir: p.path, why: 'its dependencies changed in pnpm-lock.yaml', far: 1});
    else if (GRAPH_REASONS.includes(reason) && viaStand.has(p.name))
      standOnly.push(p.path);
    else
      unknown.push({dir: p.path, reason: `Turborepo reports ${affected.get(p.name)}`}); // root configuration, or a reason this script cannot explain
  }

  const notes = [];
  const isWide = (d) => wide.includes(path.basename(d.dir));
  // Nearest first, the stand-ins before the rest
  dependents.sort((a, b) => isWide(b) - isWide(a) || a.far - b.far || a.dir.localeCompare(b.dir));
  run.push(...dependents.slice(0, budget).map(({dir, why}) => ({dir, why})));
  if (dependents.length > budget) {
    notes.push(`${dependents.length} packages are affected through their dependencies; a pull request tests ${budget} of them: ` +
      'the stand-ins first, then the direct users of the changed code, then the indirect ones.');
    notRun.push({why: `Affected through their dependencies, over the limit of ${budget}. ${NIGHTLY}`,
      dirs: dependents.slice(budget).map((d) => d.dir).sort()});
  }
  if (tooLong.length)
    notRun.push({why: `Affected through their dependencies, but run only when they change themselves: their run is too long for a pull request. ${NIGHTLY}`, dirs: tooLong});

  if (unknown.length) {
    const picked = wide.length ? unknown.filter(isWide) : unknown;
    run.push(...picked.map((u) => ({dir: u.dir, why: wide.length ? 'a stand-in for every package' : 'every package may be affected'})));
    notes.push(`Every package may be affected: ${[...new Set(unknown.map((u) => u.reason))].join('; ')}. ` +
      (wide.length ? `The stand-ins (${wide.join(', ')}) run for all of them.` : 'All of them run.'));
    const rest = unknown.filter((u) => !picked.includes(u));
    if (rest.length)
      notRun.push({why: `May be affected; the dependency graph cannot tell. ${NIGHTLY}`, dirs: rest.map((u) => u.dir)});
  }
  if (standOnly.length) {
    notRun.push({why: `Reached only through ${STAND_PROVIDED.join(', ')}. The stand runs the copy in its own image, not the one ` +
      'built from this change, so a stand test would not see it. The JS API workflow (unit tests) and the Workspace workflow ' +
      `(build and type-check of every user) do. ${NIGHTLY}`, dirs: standOnly});
  }
  if (removed.size)
    notes.push(`No longer packages (removed, or no package.json): ${[...removed].join(', ')}. Nothing to test there.`);
  if (!changed.size && !infra.length && !unknown.length && !removed.size)
    notes.push(`No changed file (of ${files.length}) belongs to a package, a library or the test setup: no package test is needed.`);
  else if (outside)
    notes.push(`Changed files outside every package: ${outside}.`);

  run.sort((a, b) => a.dir.localeCompare(b.dir));
  return {run, notRun, notes};
}

export function summary({run, notRun, notes}, title) {
  const out = [`### ${title}`, ''];
  if (run.length) {
    out.push(`**Run (${run.length})**`, '', '| Package | Why |', '|---|---|');
    for (const r of run)
      out.push(`| \`${r.dir}\` | ${r.why} |`);
  }
  else
    out.push('**Nothing runs.**');
  for (const n of notRun)
    out.push('', `**Not run (${n.dirs.length}).** ${n.why}`, '', n.dirs.map((d) => `\`${d}\``).join(', '));
  if (notes.length)
    out.push('', ...notes.map((n) => `- ${n}`));
  out.push('', '<sub>Selected by <code>.github/scripts/affected-tests.mjs</code>; run it from the repo root to see the same locally.</sub>');
  return out.join('\n') + '\n';
}

// ---- command line ----

function git(...args) {
  return execFileSync('git', args, {encoding: 'utf8', maxBuffer: 1 << 28});
}

function turbo(root, query) {
  const local = path.join(root, 'node_modules', '.bin', 'turbo');
  const env = {...process.env, TURBO_TELEMETRY_DISABLED: '1'};
  const opts = {cwd: root, encoding: 'utf8', maxBuffer: 1 << 28, env, stdio: ['ignore', 'pipe', 'ignore']};
  let out;
  if (fs.existsSync(local))
    out = execFileSync(local, ['query', query], opts);
  else {
    // Not installed (the selection job installs nothing): the version the lockfile pins, from npm
    const version = /^ {2}turbo@(\d+\.\d+\.\d+[\w.-]*):/m.exec(fs.readFileSync(path.join(root, 'pnpm-lock.yaml'), 'utf8'))?.[1];
    if (!version)
      throw new Error('pnpm-lock.yaml pins no turbo version');
    out = execFileSync('npx', ['--yes', `turbo@${version}`, 'query', query], opts);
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

function main() {
  const args = process.argv.slice(2);
  const arg = (name, def) => args.includes(name) ? args[args.indexOf(name) + 1] : def;
  const root = git('rev-parse', '--show-toplevel').trim();
  const head = arg('--head'); // none: the working tree
  const base = git('merge-base', arg('--base', 'origin/master'), head ?? 'HEAD').trim();
  const packageDirs = arg('--package-dirs', 'packages/*');
  const configPath = path.join(root, '.github', 'config', 'affected-tests.json');
  const config = fs.existsSync(configPath) ? JSON.parse(fs.readFileSync(configPath, 'utf8')) : {};

  const diff = git('-C', root, 'diff', '--name-status', '--no-renames', '-z', base, ...(head ? [head] : [])).split('\0');
  const files = [];
  for (let i = 0; i + 1 < diff.length; i += 2)
    files.push({status: diff[i], path: diff[i + 1]});

  const manifest = (dir) => JSON.parse(fs.readFileSync(path.join(root, dir, 'package.json'), 'utf8'));
  let packages;
  let affected = null;
  try {
    const graph = turbo(root, 'query { packages { items { name path directDependencies { items { name } } } } }');
    packages = graph.packages.items.map((p) => ({name: p.name, path: p.path.split(path.sep).join('/'),
      deps: p.directDependencies.items.map((d) => d.name), manifest: manifest(p.path)}));
    const q = `query { affectedPackages(base: "${base}"${head ? `, head: "${git('rev-parse', head).trim()}"` : ''}) { items { name reason {
      __typename ... on GlobalDepsChanged { filePath } ... on DefaultGlobalFileChanged { filePath } } } } }`;
    affected = new Map(turbo(root, q).affectedPackages.items.map((p) =>
      [p.name, p.reason.__typename + (p.reason.filePath ? `: ${p.reason.filePath}` : '')]));
  }
  catch (e) {
    console.error(`::warning title=Affected tests::Turborepo could not tell what the change affects (${String(e.message).split('\n')[0].slice(0, 80)}); selecting broadly`);
    packages = listDirs(root, packageDirs).filter((d) => fs.existsSync(path.join(root, d, 'package.json')))
      .map((d) => ({name: manifest(d).name, path: d, deps: [], manifest: manifest(d)}));
  }

  const result = select({files, packages, affected, packageDirs, config});
  // The folders go into a job matrix and from there into shell commands
  const bad = result.run.find((r) => !/^[\w.@/-]+$/.test(r.dir));
  if (bad)
    throw new Error(`Refusing a package folder with unusual characters: ${JSON.stringify(bad.dir)}`);
  const text = summary(result, `Package tests for this change (${base.slice(0, 8)}..${head ? git('rev-parse', '--short=8', head).trim() : 'working tree'})`);
  console.log(text);
  if (process.env.GITHUB_STEP_SUMMARY) {
    fs.appendFileSync(process.env.GITHUB_STEP_SUMMARY, text);
    // The run page and the checks show this line; a green run with packages left out must say so
    const left = result.notRun.reduce((n, s) => n + s.dirs.length, 0);
    console.log(`::${left ? 'warning' : 'notice'} title=Package tests::${result.run.length} selected` +
      (left ? `, ${left} affected but not run on this pull request` : '') + '. The job summary lists them with the reasons.');
  }
  if (process.env.GITHUB_OUTPUT)
    fs.appendFileSync(process.env.GITHUB_OUTPUT, `dirs=${result.run.map((r) => r.dir).join(' ')}\n`);
}

if (process.argv[1] && fs.realpathSync(process.argv[1]) === fileURLToPath(import.meta.url))
  main();
