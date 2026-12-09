// node --test .github/scripts/bundle-size.test.mjs
import {test} from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import {measure, compare} from './bundle-size.mjs';

const pkg = (main, extra = {}) => ({exists: true, bundles: true, built: true, files: 1,
  sizes: {'package.js': main, 'all files': main, 'all files, gzip': main / 2, 'package-test.js': 100}, ...extra});
const failed = {exists: true, bundles: true, built: false, files: 0, sizes: {}};
const sourceOnly = {exists: true, bundles: false, built: true, files: 0, sizes: {}};
const absent = {exists: false, bundles: false, built: false, files: 0, sizes: {}};
const one = (base, head) => compare(base && {'packages/A': base}, {'packages/A': head});

test('unchanged and source-only packages print nothing', () => {
  assert.deepEqual(one(pkg(2048), pkg(2048)), {text: '', broken: []});
  assert.deepEqual(one(sourceOnly, sourceOnly), {text: '', broken: []});
  assert.deepEqual(one(absent, sourceOnly), {text: '', broken: []});
  assert.deepEqual(one(null, sourceOnly), {text: '', broken: []});
});

test('grew and shrank', () => {
  assert.match(one(pkg(2048), pkg(4096)).text, /\| \*\*A\*\* \| package\.js \| 2\.0 KB \| 4\.0 KB \| \+2\.0 KB \| \+100\.00% \|/);
  assert.match(one(pkg(4096), pkg(2048)).text, /\| \*\*A\*\* \| package\.js \| 4\.0 KB \| 2\.0 KB \| -2\.0 KB \| -50\.00% \|/);
});

test('an unchanged package is listed next to a changed one', () => {
  const {text} = compare({'packages/A': pkg(1), 'packages/B': pkg(1)}, {'packages/A': pkg(2), 'packages/B': pkg(1)});
  assert.match(text, /\nUnchanged: B$/);
});

test('a test-only change shows the test bundle alone', () => {
  const head = pkg(2048);
  head.sizes['package-test.js'] = 300;
  const rows = one(pkg(2048), head).text.split('\n').slice(2);
  assert.deepEqual(rows, ['| **A** | package-test.js | 100 B | 300 B | +200 B | +200.00% |']);
});

test('new and removed are labelled', () => {
  assert.match(one(absent, pkg(2048)).text, /\*\*A\*\* — \*\*new\*\* \| package\.js \| – \| 2\.0 KB \| \+2\.0 KB \|  \|/);
  assert.match(one(pkg(2048), absent).text, /\*\*A\*\* — \*\*removed\*\* \| package\.js \| 2\.0 KB \| – \| -2\.0 KB \|  \|/);
  assert.match(one(sourceOnly, pkg(2048)).text, /— \*\*new\*\*/); // a source-only package starts to bundle
  assert.deepEqual(compare({}, {'packages/A': pkg(1)}).broken, []); // base measured, package not in it
});

test('a build broken by the PR fails, also for a new package', () => {
  const r = one(pkg(2048), failed);
  assert.deepEqual(r.broken, ['A']);
  assert.match(r.text, /\*\*A\*\* — \*\*build failed in the PR\*\* \| package\.js \| 2\.0 KB \| – \|  \|  \|/);
  assert.deepEqual(one(absent, failed).broken, ['A']);
  assert.match(one(absent, failed).text, /new, build failed in the PR/);
});

test('a build broken in base is not blamed on the PR', () => {
  const both = one(failed, failed);
  assert.deepEqual(both.broken, []);
  assert.match(both.text, /does not build in base or PR/);
  const baseOnly = one(failed, pkg(2048));
  assert.deepEqual(baseOnly.broken, []);
  assert.match(baseOnly.text, /\*\*A\*\* — \*\*does not build in base\*\* \| package\.js \| – \| 2\.0 KB \|  \|  \|/);
});

test('without a base: PR sizes only, nothing fails', () => {
  const r = compare(null, {'packages/A': pkg(2048), 'packages/B': failed, 'packages/S': sourceOnly});
  assert.deepEqual(r.broken, []);
  assert.match(r.text, /^\*\*Base could not be built: no comparison\.\*\*/);
  assert.match(r.text, /\| \*\*A\*\* \| package\.js \| 2\.0 KB \|/);
  assert.match(r.text, /\| \*\*B\*\* — \*\*did not build\*\* \| \| \|/);
  assert.doesNotMatch(r.text, /\*\*S\*\*/);
});

test('failures first, then the largest change', () => {
  const {text} = compare({'p/A': pkg(1000), 'p/B': pkg(1000), 'p/C': pkg(1000)}, {'p/A': pkg(1001), 'p/B': pkg(5000), 'p/C': failed});
  assert.deepEqual([...text.matchAll(/\*\*([ABC])\*\*/g)].map((m) => m[1]), ['C', 'B', 'A']);
});

test('measure: the build result comes from the task, not from dist', () => {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), 'bundle-size-'));
  const write = (file, text) => {
    fs.mkdirSync(path.dirname(path.join(root, file)), {recursive: true});
    fs.writeFileSync(path.join(root, file), text);
  };
  write('packages/A/package.json', '{"name": "a"}');
  write('packages/A/src/package.ts', '');
  write('packages/A/dist/package.js', 'x'.repeat(10));
  write('packages/A/dist/package.js.map', 'x'.repeat(99));
  write('packages/A/dist/chunk.wasm', 'x'.repeat(5));
  write('packages/A/dist/package-test.js', 'x'.repeat(7));
  write('packages/S/package.json', '{"name": "s"}'); // source-only: `build` is an echo
  write('js-api/package.json', '{"name": "datagrok-api"}');
  write('js-api/datagrok.js', 'x'.repeat(4));
  write('js-api/ui_ts.datagrok.js', 'x'.repeat(6));
  write('browser/js-api.js', 'x'.repeat(8));
  write('browser/js-api.js.map', 'x'.repeat(99));

  const a = measure(root, 'packages/A', {'packages/A': 0});
  assert.equal(a.built && a.bundles, true);
  assert.equal(a.files, 2);
  assert.deepEqual([a.sizes['package.js'], a.sizes['all files'], a.sizes['package-test.js']], [10, 15, 7]);
  // dist is there, but the build exited with an error, or did not run
  assert.deepEqual(measure(root, 'packages/A', {'packages/A': 1}).sizes, {});
  assert.equal(measure(root, 'packages/A', {}).built, false);
  assert.equal(measure(root, 'packages/A').built, true); // no summary: judged by the output
  assert.equal(measure(root, 'packages/S', {'packages/S': 0}).bundles, false);
  assert.equal(measure(root, 'packages/None', {}).exists, false);

  const api = measure(root, 'js-api', {'js-api': 0}, path.join(root, 'browser'));
  assert.deepEqual([api.sizes['js-api.js (browser)'], api.sizes['datagrok.js and chunks (npm)']], [8, 10]);
  assert.equal(measure(root, 'js-api', {'js-api': 0}, path.join(root, 'none')).built, false);
  fs.rmSync(root, {recursive: true});
});
