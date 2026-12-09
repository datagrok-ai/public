// node --test .github/scripts/affected-tests.test.mjs
import {test} from 'node:test';
import assert from 'node:assert/strict';
import {select, summary} from './affected-tests.mjs';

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

test('a removed package: reported, never selected', () => {
  const r = select({files: [{status: 'D', path: 'packages/Gone/package.json'}, {status: 'D', path: 'packages/Gone/src/p.ts'}],
    packages: workspace, affected: new Map(), packageDirs: 'packages/*'});
  assert.deepEqual(r.run, []);
  assert.match(r.notes.join(' '), /packages\/Gone/);
});

test('a changed package without tests still gets its build and check job', () => {
  assert.deepEqual(sel(['packages/Plain/src/x.ts'], of('@d/plain')).run,
    [{dir: 'packages/Plain', why: 'changed; it has no tests in CI: build and check only'}]);
});

test('js-api: its users are reported as not run, with the reason', () => {
  const r = sel(['js-api/src/x.ts'], all('RootInternalDepChanged'));
  assert.deepEqual(r.run, []);
  assert.deepEqual(skipped(r), ['packages/A', 'packages/B', 'packages/C', 'packages/D', 'packages/E']);
  assert.match(r.notRun[0].why, /The stand runs the copy in its own image/);
});

test('js-api together with a package and a library: those still select', () => {
  const r = sel(['js-api/src/x.ts', 'packages/D/d.ts', 'libraries/stats/s.ts'], all('RootInternalDepChanged'));
  assert.deepEqual(dirs(r), ['packages/B', 'packages/C', 'packages/D']);
  assert.deepEqual(skipped(r), ['packages/A', 'packages/E']);
});

test('a library that js-api bundles: its direct users run, the rest see it only through js-api', () => {
  const r = sel(['libraries/meta/m.ts'], all('RootInternalDepChanged'), {wide: ['A']});
  assert.deepEqual(r.run, [{dir: 'packages/D', why: 'uses @l/meta'}]);
  assert.deepEqual(skipped(r), ['packages/A', 'packages/B', 'packages/C', 'packages/E']);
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

test('a lockfile change Turborepo narrows to packages: those run', () => {
  const r = sel(['pnpm-lock.yaml'], new Map([['@d/d', 'LockfileChanged']]));
  assert.deepEqual(r.run, [{dir: 'packages/D', why: 'its dependencies changed in pnpm-lock.yaml'}]);
});

test('Turborepo could not tell: the changed packages and everything else, never less', () => {
  const folders = workspace.filter((p) => p.path.startsWith('packages/')).map((p) => ({...p, deps: []}));
  const r = sel(['packages/D/d.ts', 'libraries/utils/x.ts'], null, {}, folders);
  assert.deepEqual(dirs(r), ['packages/A', 'packages/B', 'packages/C', 'packages/D', 'packages/E']);
  assert.equal(r.run[3].why, 'changed');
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
  assert.deepEqual(r.run, [{dir: 'plugins/bio/Bio', why: 'uses @d/chem'}, {dir: 'plugins/chem/Chem', why: 'changed'}]);
  assert.match(r.notes.join(' '), /plugins\/chem\/Old/);
});
