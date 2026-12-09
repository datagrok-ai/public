// node --test .github/scripts/bundle-size.test.mjs
import {test} from 'node:test';
import assert from 'node:assert/strict';
import {compare, pick, commentBody} from './bundle-size.mjs';

const pkg = (main) => ({exists: true, bundles: true, built: true, files: 1, sizes: {'package.js': main}});
const failed = {exists: true, bundles: true, built: false, files: 0, sizes: {}};
const absent = {exists: false, bundles: false, built: false, files: 0, sizes: {}};
const one = (base, head) => compare(base && {'packages/A': base}, {'packages/A': head});

test('a size on one side counts from zero, unless a build failed', () => {
  assert.match(one(absent, pkg(2048)).text, /\*\*new\*\* \| package\.js \| – \| 2\.0 KB \| \+2\.0 KB \|/);
  assert.match(one(pkg(2048), failed).text, /\*\*build failed in the PR\*\* \| package\.js \| 2\.0 KB \| – \|  \|/);
  assert.deepEqual(one(pkg(2048), failed).broken, ['A']);
});

test('a build broken in base is not blamed on the PR', () => {
  assert.deepEqual(one(failed, failed).broken, []);
  assert.deepEqual(one(failed, pkg(2048)).broken, []);
});

const P = (p, name, deps = []) => ({path: p, name, deps});
const ws = [
  P('js-api', 'datagrok-api', ['@datagrok-libraries/meta']),
  P('libraries/meta', '@datagrok-libraries/meta'),
  P('libraries/utils', '@datagrok-libraries/utils', ['datagrok-api']),
  ...[...Array(10)].map((_, i) => P(`packages/U${i}`, `u${i}`, ['@datagrok-libraries/utils', 'datagrok-api'])),
  P('packages/Chem', 'chem', ['@datagrok-libraries/meta', 'datagrok-api']),
];
const opts = (files, extra = {}) => ({files, packages: ws, dirs: 'packages/*', paths: '^$', limit: 20, pr: 0,
  isPackage: () => true, cost: (d) => d.includes('/U') ? Number(d.at(-1)) : 99, ...extra});

test('pick: js-api is a row of its own; its dependents are not followed', () => {
  const r = pick(opts(['libraries/meta/a.ts']));
  assert.equal(r.api, 'js-api');
  assert.deepEqual(r.measured, ['packages/Chem']);
});

test('pick: over the cap, the direct ones and a rotated sample of the cheaper half', () => {
  const p0 = pick(opts(['libraries/utils/a.ts', 'packages/Chem/a.ts'], {limit: 3, pr: 0}));
  assert.deepEqual(p0.measured, ['packages/Chem', 'packages/U0', 'packages/U1']);
  assert.match(p0.note, /^Measured 3 of the 11 affected packages: the 1 changed directly and 2 of the 10/);
  assert.deepEqual(pick(opts(['libraries/utils/a.ts'], {limit: 3, pr: 1})).measured, ['packages/U0', 'packages/U3', 'packages/U4']);
});

test('body: escaped, cut under the limit, never half a surrogate pair', () => {
  assert.equal(commentBody('<b> & @team #12', 'R'), '&lt;b> &amp; @​team #​12');
  assert.ok(commentBody('&'.repeat(1 << 20), 'R').length < 65536);
  assert.ok(commentBody('abc😀xyz', 'R', 4).startsWith('abc\n\n**Truncated**'));
});
