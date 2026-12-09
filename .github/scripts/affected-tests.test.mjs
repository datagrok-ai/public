// node --test .github/scripts/affected-tests.test.mjs
import {test} from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import {select, summary, workspaceFromDisk} from './affected-tests.mjs';

const pkg = (name, path, deps = [], manifest = {scripts: {test: 'grok test'}}) => ({name, path, deps, manifest});
const workspace = [
  pkg('//', '', ['datagrok-tools', '@datagrok/build-config'], {}),
  pkg('datagrok-tools', 'tools', ['datagrok-api'], {}),
  pkg('@datagrok/build-config', 'build-config', [], {}),
  pkg('datagrok-api', 'js-api', ['@l/meta'], {}),
  pkg('@l/meta', 'libraries/meta', [], {}),
  pkg('@l/utils', 'libraries/utils', ['datagrok-api'], {}),
  pkg('@l/stats', 'libraries/stats', ['datagrok-api', '@l/utils'], {}),
  pkg('@d/a', 'packages/A', ['datagrok-api', '@l/utils']),
  pkg('@d/b', 'packages/B', ['datagrok-api', '@l/stats']),
  pkg('@d/c', 'packages/C', ['datagrok-api'], {scripts: {test: 'grok test'}, grok: {testDependencies: ['@d/b']}}),
  pkg('@d/d', 'packages/D', ['datagrok-api', '@l/meta']),
  pkg('@d/e', 'packages/E', ['datagrok-api'], {scripts: {test: 'grok test'}, grok: {testDependencies: ['@d/c']}}),
  pkg('@d/plain', 'packages/Plain', ['datagrok-api', '@l/utils'], {scripts: {build: 'grok build'}}),
  pkg('@d/skipped', 'packages/Skipped', ['datagrok-api', '@l/utils'], {scripts: {test: 'grok test'}, skipCI: true}),
];
const all = (reason) => new Map(workspace.map((p) => [p.name, reason]));
const of = (...names) => new Map(names.map((n) => [n, n.startsWith('!') ? 'FileChanged' : 'DependencyChanged']));
const files = (...paths) => paths.map((path) => ({status: 'M', path}));
const sel = (paths, affected, config = {}, packages = workspace, packageDirs = 'packages/*') =>
  select({files: files(...paths), packages, affected, packageDirs, config});
const dirs = (r) => r.run.map((x) => x.dir);
const skipped = (r) => r.notRun.flatMap((x) => x.dirs);

test('one package: only that package', () => {
  const r = sel(['packages/D/src/x.ts'], of('@d/d'));
  assert.deepEqual(r.run, [{dir: 'packages/D', why: 'changed'}]);
  assert.deepEqual(r.notRun, []);
});

test('a library: the packages that use it, through other libraries and test dependencies too', () => {
  const r = sel(['libraries/utils/src/x.ts'], of('@l/utils', '@l/stats', '@d/a', '@d/b', '@d/plain', '@d/skipped'));
  // C tests with B on its stand; E tests with C, which this change does not reach
  assert.deepEqual(dirs(r), ['packages/A', 'packages/B', 'packages/C']);
  assert.equal(r.run[0].why, 'uses @l/utils');
  assert.deepEqual(r.notRun, []); // Plain has no tests, Skipped opts out: neither is a skipped test set
});

test('two packages and a file moved between packages', () => {
  assert.deepEqual(dirs(sel(['packages/A/a.ts', 'packages/D/d.ts'], of('@d/a', '@d/d'))), ['packages/A', 'packages/D']);
  const moved = select({files: [{status: 'D', path: 'packages/A/x.ts'}, {status: 'A', path: 'packages/D/x.ts'}],
    packages: workspace, affected: of('@d/a', '@d/d'), packageDirs: 'packages/*'});
  assert.deepEqual(dirs(moved), ['packages/A', 'packages/D']);
});

test('a removed package: the packages that depend on it or test with it run', () => {
  const gone = [{status: 'D', path: 'packages/Gone/package.json'}, {status: 'D', path: 'packages/Gone/src/p.ts'}];
  const ws = [...workspace, pkg('@d/f', 'packages/F', ['datagrok-api'], {scripts: {test: 'grok test'}, dependencies: {'@d/gone': '^1.0.0'}}),
    pkg('@d/g', 'packages/G', ['datagrok-api'], {scripts: {test: 'grok test'}, grok: {testDependencies: ['@d/gone']}})];
  const r = select({files: gone, packages: ws, affected: new Map(), packageDirs: 'packages/*', baseManifest: () => ({name: '@d/gone'})});
  assert.deepEqual(r.run, [{dir: 'packages/F', why: 'uses @d/gone (removed by this change)'}, {dir: 'packages/G', why: 'tests with @d/gone (removed by this change)'}]);
  assert.match(r.notes.join(' '), /Removed packages: packages\/Gone/);
  // Nothing names it: nothing to run, and the summary does not claim the opposite
  const alone = select({files: gone, packages: workspace, affected: new Map(), packageDirs: 'packages/*', baseManifest: () => ({name: '@d/gone'})});
  assert.deepEqual(alone.run, []);
  // Its package.json cannot be read: the stand-ins, as for anything the graph cannot explain
  const lost = select({files: gone, packages: workspace, affected: new Map(), packageDirs: 'packages/*', config: {wide: ['A']}});
  assert.deepEqual(dirs(lost), ['packages/A']);
  assert.match(lost.notes.join(' '), /has no package.json, now or before \(packages\/Gone\)/);
});

test('a changed package without tests still gets its build and check job', () => {
  assert.deepEqual(sel(['packages/Plain/src/x.ts'], of('@d/plain')).run,
    [{dir: 'packages/Plain', why: 'changed; it has no tests in CI: build and check only'}]);
});

test('js-api: a library like any other, and the test jobs are told to serve it', () => {
  const r = sel(['js-api/src/x.ts'], all('RootInternalDepChanged'), {budget: 3, wide: ['D']});
  assert.deepEqual(dirs(r), ['packages/A', 'packages/B', 'packages/D']); // the stand-in, then two of the other four
  assert.deepEqual(skipped(r), ['packages/C', 'packages/E']);
  assert.equal(r.serveJsApi, true);
  assert.equal(r.run[0].why, 'uses datagrok-api');
  assert.doesNotMatch(r.notes.join(' '), /Not covered here/);
});

test('js-api: generated files of a platform change are named as not covered', () => {
  const r = sel(['js-api/src/api/grok_api.g.ts'], all('RootInternalDepChanged'));
  assert.match(r.notes.join(' '), /Not covered here.*js-api\/src\/api\/grok_api\.g\.ts/);
});

test('a library that js-api bundles: its users run and js-api is served; no js-api, nothing to serve', () => {
  const r = sel(['libraries/meta/m.ts'], all('RootInternalDepChanged'));
  assert.deepEqual(dirs(r), ['packages/A', 'packages/B', 'packages/C', 'packages/D', 'packages/E']);
  assert.equal(r.run[3].why, 'uses @l/meta');
  assert.equal(r.serveJsApi, true);
  assert.equal(sel(['libraries/utils/x.ts'], of('@d/a')).serveJsApi, false);
  assert.equal(sel(['packages/D/d.ts'], of('@d/d'), {}, workspace.filter((p) => p.name !== 'datagrok-api')).serveJsApi, false);
});

test('root configuration, the tools, the test setup: the stand-ins, the rest listed', () => {
  for (const [paths, affected] of [[['turbo.json'], all('DefaultGlobalFileChanged: turbo.json')], [['pnpm-lock.yaml'], all('LockfileChangeDetectionFailed')],
    [['tools/bin/x.ts'], all('RootInternalDepChanged')], [['.github/workflows/packages.yaml'], new Map()],
    [['docker/localhost.docker-compose.yaml'], new Map()], [['.github/scripts/dev-login.sh'], new Map()]]) {
    const r = sel(paths, affected, {wide: ['A', 'D']});
    assert.deepEqual(dirs(r), ['packages/A', 'packages/D'], paths[0]);
    assert.deepEqual(skipped(r), ['packages/B', 'packages/C', 'packages/E'], paths[0]);
    assert.match(r.notes.join(' '), /Every package may be affected/);
  }
});

test('no stand-ins configured: everything that may be affected runs', () => {
  assert.deepEqual(dirs(sel(['turbo.json'], all('GlobalDepsChanged'))), ['packages/A', 'packages/B', 'packages/C', 'packages/D', 'packages/E']);
});

test('more dependents than the limit: stand-ins, then the nearest; the rest are listed', () => {
  const affected = of('@d/a', '@d/b');
  const r = sel(['libraries/utils/x.ts'], affected, {budget: 2, wide: ['C', 'D']});
  assert.deepEqual(dirs(r), ['packages/A', 'packages/C']); // C is a stand-in, A uses utils directly, B through stats
  assert.deepEqual(skipped(r), ['packages/B']);
  assert.match(r.notRun[0].why, /over the limit of 2/);
  assert.deepEqual(dirs(sel(['libraries/utils/x.ts'], affected, {budget: 1})), ['packages/A']);
  assert.deepEqual(dirs(sel(['libraries/utils/x.ts'], affected, {budget: 3, wide: ['B']})), ['packages/A', 'packages/B', 'packages/C']);
});

test('a package too long for a pull request runs when it changes, not as a dependent', () => {
  const r = sel(['libraries/utils/x.ts'], of('@d/a', '@d/b'), {onlyWhenChanged: ['B']});
  assert.deepEqual(dirs(r), ['packages/A', 'packages/C']);
  assert.deepEqual(skipped(r), ['packages/B']);
  assert.deepEqual(dirs(sel(['packages/B/b.ts'], of('@d/b'), {onlyWhenChanged: ['B']})), ['packages/B', 'packages/C']);
});

test('a lockfile change Turborepo narrows to packages: those run, the long ones still only when they change', () => {
  const r = sel(['pnpm-lock.yaml'], new Map([['@d/d', 'LockfileChanged'], ['@d/b', 'LockfileChanged']]), {onlyWhenChanged: ['B']});
  assert.deepEqual(r.run, [{dir: 'packages/D', why: 'its dependencies changed in pnpm-lock.yaml'}]);
  assert.deepEqual(r.notRun.map((n) => [n.kind, n.dirs]), [['late', ['packages/B']]]);
  assert.doesNotMatch(summary(r, 't'), /no package test is needed/);
});

test('the dependents over the limit take turns by pull request, the larger runner included', () => {
  const user = (n, tests = []) => pkg(`@d/u${n}`, `packages/U${n}`, ['@l/utils'], {scripts: {test: 'grok test'}, grok: {testDependencies: tests}});
  const ws = [pkg('//', '', [], {}), pkg('@l/utils', 'libraries/utils', [], {}), user(1, ['@datagrok/chem']), user(2), user(3), user(4)];
  const pick = (seed) => dirs(select({files: files('libraries/utils/x.ts'), packages: ws, affected: of('@l/utils'), packageDirs: 'packages/*',
    config: {budget: 2}, seed}));
  assert.deepEqual(pick(0), ['packages/U1', 'packages/U2']); // U1 tests with Chem: the larger runner, in turn like the rest
  assert.deepEqual(pick(1), ['packages/U2', 'packages/U3']);
  assert.deepEqual(pick(3), ['packages/U1', 'packages/U4']);
  assert.deepEqual(pick(4), pick(0));
});

test('not run: the kind tells the limit from the rest, and what the nightly build does not test is named', () => {
  const r = sel(['libraries/utils/x.ts'], of('@d/a', '@d/b'), {budget: 1, onlyWhenChanged: ['C'], nightly: ['C']});
  assert.deepEqual(r.notRun.map((n) => [n.kind, n.dirs, n.nowhere]), [['budget', ['packages/B'], ['packages/B']], ['late', ['packages/C'], []]]);
  assert.match(summary(r, 't'), /Tested nowhere until they change themselves \(1\):\*\* `packages\/B`[\s\S]*The nightly build tests all of them/);
  const wide = sel(['turbo.json'], all('GlobalDepsChanged'), {wide: ['A']});
  assert.deepEqual(wide.notRun.map((n) => n.kind), ['stand-ins']);
  assert.doesNotMatch(summary(wide, 't'), /nightly/); // no list configured: no claim about it
});

test('no stand-in is a package with tests any more: everything that may be affected runs', () => {
  const r = sel(['turbo.json'], all('GlobalDepsChanged'), {wide: ['Renamed', 'Skipped'], onlyWhenChanged: ['E']});
  assert.deepEqual(dirs(r), ['packages/A', 'packages/B', 'packages/C', 'packages/D']);
  assert.match(r.notes.join(' '), /None of the stand-ins/);
  // A stand-in that runs because it changed still stands in
  assert.deepEqual(dirs(sel(['turbo.json', 'packages/A/a.ts'], all('GlobalDepsChanged'), {wide: ['A']})), ['packages/A']);
});

test('names and paths from the change cannot start a line in the log or break the summary', () => {
  const evil = 'packages/Gone\n::error::x|`y';
  const r = select({files: [{status: 'D', path: `${evil}/a.ts`}, {status: 'M', path: '.github/scripts/a\n::warning::b.sh'}],
    packages: [...workspace, pkg('@d/z\n::notice::z', 'packages/Z', ['@l/utils'])], affected: new Map(), packageDirs: 'packages/*'});
  const text = summary(r, 't');
  assert.doesNotMatch(text, /^::/m);
  assert.doesNotMatch(text.replace(/^\|.*\|$/gm, ''), /[|`]y/);
  const lib = select({files: files('libraries/utils/x.ts'), packages: [...workspace, pkg('@d/z', 'packages/Z', ['@l/bad\n::error::x']),
    pkg('@l/bad\n::error::x', 'libraries/bad', ['@l/utils'], {})], affected: new Map(), packageDirs: 'packages/*'});
  assert.doesNotMatch(summary(lib, 't'), /^::/m);
});

test('Turborepo could not tell: what the normal path selects and the stand-ins, never less', () => {
  const r = sel(['packages/D/d.ts', 'libraries/stats/x.ts'], null, {wide: ['A']});
  assert.deepEqual(r.run, [{dir: 'packages/A', why: 'a stand-in for every package'}, {dir: 'packages/B', why: 'uses @l/stats'},
    {dir: 'packages/C', why: 'tests with @l/stats'}, {dir: 'packages/D', why: 'changed'}]);
  assert.deepEqual(skipped(r), ['packages/E']);
  assert.deepEqual(dirs(sel(['pnpm-lock.yaml'], null)), ['packages/A', 'packages/B', 'packages/C', 'packages/D', 'packages/E']);
});

test('the workspace without Turborepo: folders from pnpm-workspace.yaml, dependencies from each package.json', () => {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), 'affected-tests-'));
  const write = (file, text) => {
    fs.mkdirSync(path.dirname(path.join(root, file)), {recursive: true});
    fs.writeFileSync(path.join(root, file), typeof text === 'string' ? text : JSON.stringify(text));
  };
  write('pnpm-workspace.yaml', "packages:\n  - packages/*\n  - 'libraries/*'\n  - js-api # the API\n\ncatalog:\n  - not/a/folder\n");
  write('package.json', {name: 'root', devDependencies: {'datagrok-api': 'workspace:^', 'eslint': '^8.0.0'}});
  write('js-api/package.json', {name: 'datagrok-api'});
  write('libraries/utils/package.json', {name: '@l/utils', peerDependencies: {'datagrok-api': '^1.0.0'}});
  write('packages/A/package.json', {name: '@d/a', dependencies: {'@l/utils': 'workspace:^'}, devDependencies: {'datagrok-api': 'workspace:^'}});
  write('packages/notes/readme.md', 'no package here');
  assert.deepEqual(workspaceFromDisk(root).map((p) => [p.name, p.path, p.deps]), [['//', '', ['datagrok-api']], ['@d/a', 'packages/A', ['@l/utils', 'datagrok-api']],
    ['@l/utils', 'libraries/utils', ['datagrok-api']], ['datagrok-api', 'js-api', []]]);
  write('packages/A/package.json', '{broken');
  assert.throws(() => workspaceFromDisk(root));
  write('pnpm-workspace.yaml', 'packages:\n  - packages/**\n');
  assert.throws(() => workspaceFromDisk(root), /cannot read the package folders/);
});

test('docs only: nothing runs and the summary says so', () => {
  const r = sel(['help/a.md', 'README.md'], new Map([['//', 'FileChanged']]));
  assert.deepEqual([r.run, r.notRun], [[], []]);
  assert.match(summary(r, 't'), /Nothing runs[\s\S]*no package test is needed/);
});

test('package folders two levels deep (plugins/*/*)', () => {
  const ws = [pkg('//', '', [], {}), pkg('@d/chem', 'plugins/chem/Chem'),
    pkg('@d/bio', 'plugins/bio/Bio', [], {scripts: {test: 'grok test'}, grok: {testDependencies: ['@d/chem']}}),
    pkg('@d/pmx', 'plugins/compute/Pmx')];
  const r = sel(['plugins/chem/Chem/src/x.ts', 'plugins/chem/Old/package.json', 'plugins/README.md'], of('@d/chem'), {}, ws, 'plugins/*/*');
  assert.deepEqual(r.run, [{dir: 'plugins/bio/Bio', why: 'tests with @d/chem'}, {dir: 'plugins/chem/Chem', why: 'changed'},
    {dir: 'plugins/compute/Pmx', why: 'every package may be affected'}]);
  assert.match(r.notes.join(' '), /plugins\/chem\/Old/); // no package.json there before either: said so
});
