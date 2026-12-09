// node --test .github/scripts/affected-tests.test.mjs
import {test} from 'node:test';
import assert from 'node:assert/strict';
import {select, importers} from './affected-tests.mjs';

const pkg = (name, path, deps = [], manifest = {scripts: {test: 'grok test'}}) => ({name, path, deps, manifest});
const workspace = [
  pkg('//', '', ['datagrok-tools'], {}),
  pkg('datagrok-tools', 'tools', [], {}),
  pkg('datagrok-api', 'js-api', [], {}),
  pkg('@l/utils', 'libraries/utils', ['datagrok-api'], {}),
  pkg('@l/stats', 'libraries/stats', ['datagrok-api', '@l/utils'], {}),
  pkg('@d/a', 'packages/A', ['datagrok-api', '@l/utils']),
  pkg('@d/b', 'packages/B', ['datagrok-api', '@l/stats']),
  pkg('@d/c', 'packages/C', ['datagrok-api'], {scripts: {test: 'grok test'}, grok: {testDependencies: ['@d/b']}}),
  pkg('@d/d', 'packages/D', ['datagrok-api']),
];
const all = (reason) => new Map(workspace.map((p) => [p.name, reason]));
const files = (...paths) => paths.map((path) => ({status: 'M', path}));
const sel = (paths, affected, config = {}, extra = {}) =>
  select({files: files(...paths), packages: workspace, affected, packageDirs: 'packages/*', config, ...extra});
const dirs = (r) => r.run.map((x) => x.dir);

test('dependents through libraries and test dependencies', () => {
  assert.deepEqual(dirs(sel(['libraries/utils/x.ts'], new Map())), ['packages/A', 'packages/B', 'packages/C']);
});

test('budget: stand-ins, then the nearest; the rest listed', () => {
  const r = sel(['libraries/utils/x.ts'], new Map(), {budget: 2, wide: ['C']});
  assert.deepEqual(dirs(r), ['packages/A', 'packages/C']);
  assert.deepEqual(r.notRun.map((n) => [n.kind, n.dirs]), [['budget', ['packages/B']]]);
});

test('the turn moves with the seed and reaches every dependent', () => {
  const ws = [pkg('@l/u', 'libraries/u', [], {}), ...[1, 2, 3, 4, 5].map((i) => pkg(`@d/u${i}`, `packages/U${i}`, ['@l/u']))];
  const seen = new Set();
  for (let seed = 0; seed < 5; seed++) {
    select({files: files('libraries/u/x.ts'), packages: ws, affected: new Map(), packageDirs: 'packages/*', config: {budget: 2}, seed})
      .run.forEach((r) => seen.add(r.dir));
  }
  assert.equal(seen.size, 5);
});

test('lockfile entries under a global change: those packages run beside the stand-ins', () => {
  const r = sel(['pnpm-workspace.yaml', 'pnpm-lock.yaml'], all('GlobalDepsChanged'), {wide: ['A']}, {lockfile: new Set(['packages/D'])});
  assert.deepEqual(dirs(r), ['packages/A', 'packages/D']);
  const lock = "importers:\n  .:\n    x: 1\n  'packages/D':\n    y: 2\npackages:\n  z@1: {}\n";
  assert.deepEqual([...importers(lock).keys()], ['.', 'packages/D']);
});

test('a deleted library selects its former users', () => {
  const ws = workspace.filter((p) => p.name !== '@l/utils').map((p) => ({...p, deps: p.deps.filter((d) => d !== '@l/utils')}));
  const before = {'libraries/utils': {name: '@l/utils'}, 'packages/A': {dependencies: {'@l/utils': '1'}}};
  const r = select({files: [{status: 'D', path: 'libraries/utils/package.json'}], packages: ws, affected: new Map(),
    packageDirs: 'packages/*', baseManifest: (d) => before[d] ?? null});
  assert.deepEqual(r.run, [{dir: 'packages/A', why: 'uses @l/utils (removed by this change)'}]);
});

test('js-api: served to the tests, except with generated .g.ts files', () => {
  assert.equal(sel(['js-api/src/x.ts'], new Map()).serveJsApi, true);
  const g = sel(['js-api/src/api/grok_api.g.ts'], new Map());
  assert.equal(g.serveJsApi, false);
  assert.match(g.notes.join(' '), /Not covered here/);
});

test('a root change: the stand-ins run, the rest listed', () => {
  const r = sel(['turbo.json'], all('GlobalDepsChanged'), {wide: ['A']});
  assert.deepEqual(dirs(r), ['packages/A']);
  assert.deepEqual(r.notRun.map((n) => n.kind), ['stand-ins']);
});
