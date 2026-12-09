// node --test .github/scripts/bundle-size.test.mjs
import {test} from 'node:test';
import assert from 'node:assert/strict';
import fs from 'node:fs';
import os from 'node:os';
import path from 'node:path';
import zlib from 'node:zlib';
import {execFileSync} from 'node:child_process';
import {measure, compare, pick, rotate, folderRegex, escapeName, commentBody, main, fmt, signed} from './bundle-size.mjs';

const pkg = (main, extra = {}) => ({exists: true, bundles: true, built: true, files: 1,
  sizes: {'package.js': main, 'all files': main, 'all files, gzip': main / 2, 'package-test.js': 100}, ...extra});
const failed = {exists: true, bundles: true, built: false, files: 0, sizes: {}};
const sourceOnly = {exists: true, bundles: false, built: true, files: 0, sizes: {}};
const absent = {exists: false, bundles: false, built: false, files: 0, sizes: {}};
const one = (base, head) => compare(base && {'packages/A': base}, {'packages/A': head});

function tmpRoot(files) {
  const root = fs.mkdtempSync(path.join(os.tmpdir(), 'bundle-size-'));
  for (const [file, text] of Object.entries(files)) {
    fs.mkdirSync(path.dirname(path.join(root, file)), {recursive: true});
    fs.writeFileSync(path.join(root, file), text);
  }
  return root;
}

function run(args) {
  let out = '';
  let err = '';
  const code = main(args, (s) => out += s, (s) => err += s);
  return {code, out, err};
}

// --- compare -----------------------------------------------------------------------------------

test('unchanged and source-only packages print nothing', () => {
  assert.deepEqual(one(pkg(2048), pkg(2048)), {text: '', broken: []});
  assert.deepEqual(one(sourceOnly, sourceOnly), {text: '', broken: []});
  assert.deepEqual(one(absent, sourceOnly), {text: '', broken: []});
  assert.deepEqual(one(null, sourceOnly), {text: '', broken: []});
});

test('sizes: bytes, KB from 1024, MB from 1024 KB, signed', () => {
  assert.deepEqual([1023, 1024, 1024 * 1024 - 1, 1024 * 1024, -2048].map(fmt), ['1023 B', '1.0 KB', '1024.0 KB', '1.00 MB', '-2.0 KB']);
  assert.deepEqual([102400, 100 * 1024 * 1024].map(fmt), ['100.0 KB', '100.00 MB']);
  assert.deepEqual([0, 1, -1].map(signed), ['0 B', '+1 B', '-1 B']);
});

test('grew and shrank', () => {
  assert.match(one(pkg(2048), pkg(4096)).text, /\| \*\*A\*\* \| package\.js \| 2\.0 KB \| 4\.0 KB \| \+2\.0 KB \| \+100\.00% \|/);
  assert.match(one(pkg(4096), pkg(2048)).text, /\| \*\*A\*\* \| package\.js \| 4\.0 KB \| 2\.0 KB \| -2\.0 KB \| -50\.00% \|/);
  assert.match(one(pkg(1000), pkg(3000)).text, /\| 1000 B \| 2\.9 KB \| \+2\.0 KB \|/);
});

test('a change under 1 KB, or under 0.5% of a larger figure, is one line', () => {
  // 1023 B on 100 KB: under both; 1024 B on 100 KB: 1 KB is the larger floor
  assert.equal(one(pkg(102400), pkg(102400 + 1023)).text, '1 package changed by less than 1 KB, or 0.5% when that is more: A');
  assert.match(one(pkg(102400), pkg(102400 + 1024)).text, /\| \*\*A\*\* \|/);
  // 4 KB on 1 MB: 0.5% (5243 B) is the larger floor
  assert.match(one(pkg(1 << 20), pkg((1 << 20) + 5242)).text, /^1 package changed by less than/);
  assert.match(one(pkg(1 << 20), pkg((1 << 20) + 5243)).text, /\| \*\*A\*\* \|/);
  // a test-only change counts on its own figure
  const head = pkg(2048);
  head.sizes['package-test.js'] = 100 + 1024;
  assert.match(one(pkg(2048), head).text, /\| \*\*A\*\* \| package-test\.js \|/);
  // new, removed and failed always get a row, however small
  assert.match(one(absent, pkg(10)).text, /\*\*new\*\*/);
  assert.match(one(pkg(10), absent).text, /\*\*removed\*\*/);
  assert.match(one(pkg(10), failed).text, /build failed/);
  const {text} = compare({'p/A': pkg(1e5), 'p/B': pkg(1e5), 'p/C': pkg(1e5), 'p/D': pkg(1e5)},
    {'p/A': pkg(2e5), 'p/B': pkg(1e5 + 1), 'p/C': pkg(1e5 + 2), 'p/D': pkg(1e5)});
  assert.match(text, /\n\n2 packages changed by less than 1 KB, or 0\.5% when that is more: B, C\n\nUnchanged: D$/);
  const many = Object.fromEntries([...Array(16)].map((_, i) => [`p/P${i}`, pkg(1e5)]));
  const manyHead = Object.fromEntries([...Array(16)].map((_, i) => [`p/P${i}`, pkg(1e5 + 1)]));
  assert.equal(compare(many, manyHead).text, '16 packages changed by less than 1 KB, or 0.5% when that is more');
  delete many['p/P15'];
  delete manyHead['p/P15'];
  assert.match(compare(many, manyHead).text, /^15 packages changed by less than 1 KB, or 0\.5% when that is more: P0, P1, P10, /);
  assert.match(compare({'p/Z': pkg(1e5), 'p/A': pkg(1e5)}, {'p/Z': pkg(1e5 + 1), 'p/A': pkg(1e5 + 1)}).text, /: A, Z$/);
});

test('an unchanged package is listed next to a changed one', () => {
  const {text} = compare({'packages/A': pkg(1), 'packages/B': pkg(1)}, {'packages/A': pkg(2000), 'packages/B': pkg(1)});
  assert.match(text, /\nUnchanged: B$/);
  const many = Object.fromEntries([...Array(16)].map((_, i) => [`p/P${i}`, pkg(1)]));
  assert.match(compare({...many, 'p/A': pkg(1)}, {...many, 'p/A': pkg(2000)}).text, /\nUnchanged: 16 packages$/);
  delete many['p/P15'];
  assert.match(compare({...many, 'p/A': pkg(1)}, {...many, 'p/A': pkg(2000)}).text, /\nUnchanged: P0, P1, P10, /);
  assert.match(compare({'p/Z': pkg(1), 'p/Y': pkg(1), 'p/A': pkg(1)}, {'p/Z': pkg(1), 'p/Y': pkg(1), 'p/A': pkg(2000)}).text, /\nUnchanged: Y, Z$/);
});

test('a test-only change shows the test bundle alone', () => {
  const head = pkg(2048);
  head.sizes['package-test.js'] = 3000;
  const rows = one(pkg(2048), head).text.split('\n').slice(2);
  assert.deepEqual(rows, ['| **A** | package-test.js | 100 B | 2.9 KB | +2.8 KB | +2900.00% |']);
});

test('all files: the file count, and how it changed', () => {
  assert.match(one(pkg(2048, {files: 2}), pkg(4096, {files: 3})).text, /\| all files \(2 → 3\) \|/);
  assert.match(one(pkg(2048, {files: 2}), pkg(4096, {files: 2})).text, /\| all files \(2\) \|/);
  assert.match(one(pkg(2048, {files: 2}), absent).text, /\| all files \(2\) \|/);
});

test('a size on one side only counts from zero, unless a build failed', () => {
  assert.match(one(absent, pkg(2048)).text, /\*\*A\*\* — \*\*new\*\* \| package\.js \| – \| 2\.0 KB \| \+2\.0 KB \|  \|/);
  assert.match(one(pkg(2048), absent).text, /\*\*A\*\* — \*\*removed\*\* \| package\.js \| 2\.0 KB \| – \| -2\.0 KB \|  \|/);
  assert.match(one(absent, pkg(2048)).text, /\| package-test\.js \| – \| 100 B \| \+100 B \|  \|/);
  assert.match(one(pkg(2048), absent).text, /\| package-test\.js \| 100 B \| – \| -100 B \|  \|/);
  assert.match(one(pkg(2048), sourceOnly).text, /\*\*A\*\* — \*\*stopped bundling\*\* \| package\.js \| 2\.0 KB \| – \| -2\.0 KB \|/);
  assert.match(one(sourceOnly, pkg(2048)).text, /— \*\*new\*\*/); // a source-only package starts to bundle
  const base = pkg(2048);
  delete base.sizes['package.js']; // a file that appears in a package that built on both sides
  assert.match(one(base, pkg(2048)).text, /\| package\.js \| – \| 2\.0 KB \| \+2\.0 KB \|  \|/);
  const notInBase = compare({}, {'packages/A': pkg(1)}); // base measured, package not in it
  assert.deepEqual(notInBase.broken, []);
  assert.match(notInBase.text, /\*\*A\*\* — \*\*new\*\*/);
});

test('a build broken by the PR fails, also for a new package', () => {
  const r = one(pkg(2048), failed);
  assert.deepEqual(r.broken, ['A']);
  assert.match(r.text, /\*\*A\*\* — \*\*build failed in the PR\*\* \| package\.js \| 2\.0 KB \| – \|  \|  \|/);
  assert.deepEqual(one(absent, failed).broken, ['A']);
  assert.match(one(absent, failed).text, /new, build failed in the PR\*\* \| \| \| \| \| \|/);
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
  assert.equal(compare(null, {'packages/A': pkg(2048)}).text, ['**Base could not be built: no comparison.** Sizes in the PR:', '',
    '| Package | File | Size |', '|---|---|--:|', '| **A** | package.js | 2.0 KB |', '|  | all files | 2.0 KB |', '|  | all files, gzip | 1.0 KB |',
    '|  | package-test.js | 100 B |'].join('\n'));
});

test('failures first, then the largest change, base failures last', () => {
  const {text} = compare({'p/A': pkg(10000), 'p/B': pkg(10000), 'p/C': pkg(10000), 'p/D': failed},
    {'p/A': pkg(12000), 'p/B': pkg(50000), 'p/C': failed, 'p/D': pkg(1)});
  assert.deepEqual([...text.matchAll(/\*\*([ABCD])\*\*/g)].map((m) => m[1]), ['C', 'B', 'A', 'D']);
});

test('names: folder, or the path where two share one; escaped', () => {
  const {text} = compare({'plugins/a/Chem': pkg(1), 'plugins/b/Chem': pkg(1), 'plugins/b/Bio': pkg(1)},
    {'plugins/a/Chem': pkg(5000), 'plugins/b/Chem': pkg(6000), 'plugins/b/Bio': pkg(7000)});
  assert.deepEqual([...text.matchAll(/^\| \*\*([^*]+)\*\*/gm)].map((m) => m[1]), ['Bio', 'plugins/b/Chem', 'plugins/a/Chem']);
  assert.equal(escapeName('a|b[c](d)![e]\\#12 #x'), 'a\\|b\\[c\\](d)\\!\\[e\\]\\\\#​12 #x');
  const evil = compare({'p/[x](e)': pkg(1), 'p/#4834': pkg(1)}, {'p/[x](e)': pkg(5000), 'p/#4834': pkg(6000)}).text;
  assert.match(evil, /\*\*\\\[x\\\]\(e\)\*\*/);
  assert.match(evil, /\*\*#​4834\*\*/);
  assert.doesNotMatch(evil, /[^\\]\[x/);
});

// --- pick --------------------------------------------------------------------------------------

const P = (p, name, deps = []) => ({path: p, name, deps});
const ws = [
  P('js-api', 'datagrok-api', ['@datagrok-libraries/meta']),
  P('tools', 'datagrok-tools'),
  P('build-config', '@datagrok/build-config'),
  P('libraries/meta', '@datagrok-libraries/meta'),
  P('libraries/utils', '@datagrok-libraries/utils', ['datagrok-api']),
  P('libraries/bio', '@datagrok-libraries/bio', ['@datagrok-libraries/utils']),
  ...[...Array(10)].map((_, i) => P(`packages/U${i}`, `u${i}`, ['@datagrok-libraries/utils', 'datagrok-api'])),
  P('packages/Bio', 'bio', ['@datagrok-libraries/bio']),
  P('packages/Chem', 'chem', ['@datagrok-libraries/meta', 'datagrok-api']),
  P('packages/Dep', 'dep', ['chem']),
];
const real = new Set(ws.map((p) => p.path));
const opts = (files, extra = {}) => ({files, packages: ws, dirs: 'packages/*', paths: '^(pnpm-lock\\.yaml|turbo\\.json)$',
  limit: 20, pr: 0, isPackage: (d) => real.has(d) || d === 'packages/Removed', cost: (d) => d.length, ...extra});

test('pick: a package and the dependents of a library, transitively', () => {
  assert.deepEqual(pick(opts(['packages/Chem/src/a.ts'])).measured, ['packages/Chem', 'packages/Dep']);
  assert.deepEqual(pick(opts(['libraries/bio/src/a.ts'])).measured, ['packages/Bio']);
  assert.deepEqual(pick(opts(['libraries/bio/src/a.ts'])).api, '');
  assert.equal(pick(opts(['libraries/utils/a.ts'])).affected, 11);
});

test('pick: js-api is a row of its own, also when a library it bundles changes; its dependents are not followed', () => {
  assert.deepEqual(pick(opts(['js-api/src/a.ts'])), {measured: [], api: 'js-api', direct: 0, affected: 0, sampled: 0, note: ''});
  const meta = pick(opts(['libraries/meta/a.ts']));
  assert.equal(meta.api, 'js-api');
  assert.deepEqual(meta.measured, ['packages/Chem', 'packages/Dep']); // not the U packages that use js-api
});

test('pick: the build tools, the build config and the matching root files reach everything', () => {
  for (const f of ['tools/bin/a.js', 'build-config/index.js', 'pnpm-lock.yaml']) {
    const r = pick(opts([f], {limit: 100}));
    assert.equal(r.affected, 13, f);
    assert.equal(r.api, 'js-api', f);
  }
  assert.equal(pick(opts(['README.md'])).affected, 0); // a root file that does not match
  assert.equal(pick(opts(['docs/pnpm-lock.yaml'])).affected, 0); // a root file name, not at the root
});

test('pick: only folders with a package.json count, removed packages included', () => {
  const r = pick(opts(['packages/README.md', 'packages/Notes/a.md', 'packages/Removed/package.json', 'packages/Chem/a b\t"ü".ts']));
  assert.deepEqual(r.measured, ['packages/Chem', 'packages/Dep', 'packages/Removed']);
  assert.equal(r.direct, 2);
  assert.equal(r.affected, 3);
});

test('pick: package folders from globs, at their depth only', () => {
  const re = folderRegex('plugins/*/*  libs/*');
  assert.equal(re.exec('plugins/chem/Chem/src/a.ts')[1], 'plugins/chem/Chem');
  assert.equal(re.exec('libs/x/a.ts')[1], 'libs/x');
  assert.equal(re.exec('plugins/README.md'), null);
  assert.equal(folderRegex('pack.ges/*').exec('packXges/A/a'), null);
  const r = pick({...opts(['plugins/chem/Chem/a.ts', 'plugins/x.md']), dirs: 'plugins/*/*', packages: [P('plugins/chem/Chem', 'chem')],
    isPackage: () => true});
  assert.deepEqual(r.measured, ['plugins/chem/Chem']);
});

test('pick: over the cap, the direct ones and a sample of the cheaper dependents, rotated by the PR', () => {
  const r = pick(opts(['libraries/utils/a.ts', 'packages/Chem/a.ts'], {limit: 4, pr: 0}));
  assert.equal(r.affected, 13); // Chem, Dep, 10 U and Bio
  assert.equal(r.direct, 1);
  assert.equal(r.sampled, 3);
  assert.equal(r.measured.length, 4);
  assert.ok(r.measured.includes('packages/Chem'));
  assert.match(r.note, /^Measured 4 of the 13 affected packages: the 1 changed directly and 3 of the 12 that the change reaches/);
  // cheaper half: the 6 of 12 with the shortest names; PR 1 starts 3 further
  const cheap = ['packages/U0', 'packages/U1', 'packages/U2', 'packages/U3', 'packages/U4', 'packages/U5'];
  const p0 = pick(opts(['libraries/utils/a.ts'], {limit: 3, pr: 0, cost: (d) => d.includes('/U') ? 1 + Number(d.at(-1)) : 99}));
  assert.deepEqual(p0.measured, ['packages/U0', 'packages/U1', 'packages/U2']);
  const p1 = pick(opts(['libraries/utils/a.ts'], {limit: 3, pr: 1, cost: (d) => d.includes('/U') ? 1 + Number(d.at(-1)) : 99}));
  assert.deepEqual(p1.measured, ['packages/U3', 'packages/U4', 'packages/U5']);
  assert.ok([...p0.measured, ...p1.measured].every((d) => cheap.includes(d)));
  // same PR, same pick
  assert.deepEqual(pick(opts(['libraries/utils/a.ts'], {limit: 3, pr: 7})), pick(opts(['libraries/utils/a.ts'], {limit: 3, pr: 7})));
});

test('pick: exactly the cap is all of them', () => {
  const r = pick(opts(['packages/Chem/a.ts'], {limit: 2}));
  assert.deepEqual([r.measured, r.note], [['packages/Chem', 'packages/Dep'], '']);
});

test('pick: the pool is the cheaper half, or as many as there are slots', () => {
  const cost = (d) => d.includes('/U') ? 1 + Number(d.at(-1)) : 99;
  // 12 reached, 3 slots: pool of 6, PR 2 starts at 6 % 6 = 0
  assert.deepEqual(pick(opts(['libraries/utils/a.ts'], {limit: 3, pr: 2, cost})).measured, ['packages/U0', 'packages/U1', 'packages/U2']);
  // 12 reached, 8 slots: pool of 8, PR 1 starts at 8
  assert.deepEqual(pick(opts(['libraries/utils/a.ts'], {limit: 8, pr: 1, cost})).measured,
    ['packages/U0', 'packages/U1', 'packages/U2', 'packages/U3', 'packages/U4', 'packages/U5', 'packages/U6', 'packages/U7']);
  // measured in folder order, the direct ones among the sampled
  const r = pick(opts(['libraries/utils/a.ts', 'packages/U9/a.ts'], {limit: 3, pr: 0, cost}));
  assert.deepEqual(r.measured, ['packages/U0', 'packages/U1', 'packages/U9']);
  assert.equal(pick(opts(['libraries/meta/a.ts'], {limit: 1})).note,
    'Measured 1 of the 2 affected packages: 1 of the 2 that the change reaches through a library, the lockfile or the build tools, ' +
    'picked by the PR number among the cheapest to build (more than 1 are affected).');
});

test('pick: more packages changed directly than the cap: a rotated part of them, worded on its own', () => {
  const files = [...Array(10)].map((_, i) => `packages/U${i}/a.ts`);
  const r = pick(opts([...files].reverse(), {limit: 4, pr: 1})); // rotated in folder order, whatever the diff order
  assert.deepEqual(r.measured, ['packages/U4', 'packages/U5', 'packages/U6', 'packages/U7']);
  assert.equal(r.note, 'Measured 4 of the 10 packages changed directly, picked by the PR number. Not measured: the other 6 (more than 4 are affected).');
  const withLib = pick(opts([...files, 'libraries/meta/a.ts'], {limit: 4}));
  assert.match(withLib.note, /the other 6 and the 2 that the change reaches through a library/);
});

test('pick: max-packages 0 measures nothing but js-api, and says so', () => {
  const r = pick(opts(['libraries/meta/a.ts'], {limit: 0}));
  assert.deepEqual([r.measured, r.api, r.affected], [[], 'js-api', 2]);
  assert.match(r.note, /^Measured 0 of the 2 affected packages/);
  assert.match(pick(opts(['packages/Chem/a.ts'], {limit: 0})).note, /^Measured 0 of the 1 packages changed directly/);
});

test('rotate', () => {
  assert.deepEqual(rotate([1, 2, 3, 4, 5], 2, 0), [1, 2]);
  assert.deepEqual(rotate([1, 2, 3, 4, 5], 2, 2), [5, 1]);
  assert.deepEqual(rotate([1, 2, 3], 5, 1), [3, 1, 2]);
  assert.deepEqual(rotate([1, 2, 3], 0, 1), []);
  assert.deepEqual(rotate([], 2, 1), []);
});

// --- body --------------------------------------------------------------------------------------

test('body: no HTML, mentions or issue references; invalid UTF-8 survives', () => {
  assert.equal(commentBody('<img src=x> & @team #12 #x', 'R'), '&lt;img src=x> &amp; @​team #​12 #x');
  assert.equal(commentBody(Buffer.from([0x61, 0xff, 0xe2, 0x86])), 'a��');
});

test('body: 1 MB of & and 30000 arrows stay under the comment limit, cut with a pointer to the run', () => {
  const amp = commentBody('&'.repeat(1 << 20), 'https://run');
  assert.ok(amp.length < 65536 - 100);
  assert.match(amp, /^(&amp;)+&?a?m?p?\n\n\*\*Truncated\*\*: the full report is in the job summary of \[the run\]\(https:\/\/run\)\.\n$/);
  const arrows = commentBody('→'.repeat(30000), 'R');
  assert.equal(arrows, '→'.repeat(30000)); // 90 KB, 30000 characters
  const more = commentBody('→'.repeat(70000), 'R');
  assert.ok(more.startsWith('→'.repeat(60000) + '\n\n**Truncated**'));
  // never half a surrogate pair
  assert.ok(commentBody('abc😀xyz', 'R', 4).startsWith('abc\n\n**Truncated**'));
  assert.ok(commentBody('abc😀xyz', 'R', 5).startsWith('abc😀\n\n**Truncated**'));
  assert.equal(commentBody('abcd', 'R', 4), 'abcd'); // at the limit: whole
});

// --- measure -----------------------------------------------------------------------------------

test('measure: the build result comes from the task, not from dist', () => {
  const root = tmpRoot({
    'packages/A/package.json': '{"name": "a"}',
    'packages/A/src/package.ts': '',
    'packages/A/dist/package.js': 'x'.repeat(10),
    'packages/A/dist/package.js.map': 'x'.repeat(99),
    'packages/A/dist/chunk.wasm': 'x'.repeat(5),
    'packages/A/dist/package-test.js': 'x'.repeat(7),
    'packages/R/package.json': '{"name": "r"}',
    'packages/R/rspack.config.js': '',
    'packages/R/dist/package.js': 'a'.repeat(1000),
    'packages/J/package.json': '{"name": "j"}',
    'packages/J/src/package.js': '',
    'packages/J/dist/x/package.js': 'x',
    'packages/S/package.json': '{"name": "s"}', // source-only: `build` is an echo
    'packages/S/dist/index.js': 'x',
    'js-api/package.json': '{"name": "datagrok-api"}',
    'js-api/datagrok.js': 'x'.repeat(4),
    'js-api/ui_ts.datagrok.js': 'x'.repeat(6),
    'js-api/other.js': 'x'.repeat(50),
    'browser/js-api.js': 'a'.repeat(800),
    'browser/js-api.js.map': 'x'.repeat(99),
  });

  const a = measure(root, 'packages/A', {'packages/A': 0});
  assert.equal(a.built && a.bundles, true);
  assert.equal(a.files, 2);
  assert.deepEqual([a.sizes['package.js'], a.sizes['all files'], a.sizes['package-test.js']], [10, 15, 7]);
  // dist is there, but the build exited with an error, or did not run
  assert.deepEqual(measure(root, 'packages/A', {'packages/A': 1}).sizes, {});
  assert.equal(measure(root, 'packages/A', {'packages/A': null}).built, false);
  assert.equal(measure(root, 'packages/A', {}).built, false);
  assert.equal(measure(root, 'packages/A').built, true); // no summary: judged by the output
  // rspack.config.js or src/package.js bundle too
  assert.equal(measure(root, 'packages/R', {'packages/R': 0}).bundles, true);
  assert.equal(measure(root, 'packages/J', {'packages/J': 0}).bundles, true);
  assert.equal(measure(root, 'packages/J', {'packages/J': 0}).sizes['all files'], 1); // in a subfolder
  assert.equal(measure(root, 'packages/S', {'packages/S': 0}).bundles, false);
  assert.deepEqual(measure(root, 'packages/S', {'packages/S': 0}).sizes, {});
  assert.deepEqual(measure(root, 'packages/None', {}), absent);
  assert.equal(measure(root, 'packages/S').built, true); // has output, no summary
  fs.rmSync(path.join(root, 'packages/S/dist'), {recursive: true});
  assert.equal(measure(root, 'packages/S').built, false); // no output, no summary
  // gzip: compressed, smaller than raw for a repetitive file
  const r = measure(root, 'packages/R', {'packages/R': 0}).sizes;
  assert.equal(r['all files'], 1000);
  assert.equal(r['all files, gzip'], zlib.gzipSync('a'.repeat(1000), {level: 9}).length);

  const api = measure(root, 'js-api', {'js-api': 0}, path.join(root, 'browser'));
  assert.deepEqual([api.sizes['js-api.js (browser)'], api.sizes['datagrok.js and chunks (npm)']], [800, 10]);
  assert.equal(api.sizes['js-api.js (browser), gzip'], zlib.gzipSync('a'.repeat(800), {level: 9}).length);
  assert.equal(api.bundles, true);
  assert.equal(measure(root, 'js-api', null, path.join(root, 'browser')).built, true); // no summary
  assert.equal(measure(root, 'js-api', {'js-api': 0}).built, false); // no browser bundle
  assert.equal(measure(root, 'js-api', {'js-api': 0}, path.join(root, 'none')).built, false);
  assert.equal(measure(root, 'js-api', {'js-api': 1}, path.join(root, 'browser')).built, false); // the build failed
  fs.rmSync(path.join(root, 'js-api/ui_ts.datagrok.js'));
  assert.equal(measure(root, 'js-api', {'js-api': 0}, path.join(root, 'browser')).sizes['datagrok.js and chunks (npm)'], 4);
  fs.rmSync(path.join(root, 'js-api/datagrok.js'));
  assert.equal(measure(root, 'js-api', {'js-api': 0}, path.join(root, 'browser')).built, false); // no npm bundle
  fs.rmSync(root, {recursive: true});
});

// --- main --------------------------------------------------------------------------------------

test('main: measure reads build results from the turbo summary, compare exits 3 when the PR breaks a build', () => {
  const root = tmpRoot({
    'packages/A/package.json': '{"name": "a"}',
    'packages/A/src/package.ts': '',
    'packages/A/dist/package.js': 'x'.repeat(10),
    'packages/B/package.json': '{"name": "b"}',
    'packages/B/src/package.ts': '',
    'packages/B/dist/package.js': 'x'.repeat(5000),
    'packages/C/package.json': '{"name": "c"}',
    'packages/C/src/package.ts': '',
    'packages/C/dist/package.js': 'x',
    'summary.json': JSON.stringify({tasks: [
      {task: 'build', directory: 'packages/A', execution: {exitCode: 0}},
      {task: 'typecheck', directory: 'packages/B', execution: {exitCode: 0}}, // not the build
      {task: 'build', directory: 'packages/C'}, // did not run: no exit code
    ]}),
  });
  const j = (f) => path.join(root, f);
  assert.equal(run(['measure', root, j('pr.json'), '--summary', j('summary.json'), 'packages/A/', 'packages/B', 'packages/C']).code, 0);
  const pr = JSON.parse(fs.readFileSync(j('pr.json'), 'utf8'));
  assert.deepEqual([pr['packages/A'].built, pr['packages/B'].built, pr['packages/C'].built], [true, false, false]);
  assert.equal(run(['measure', root, j('base.json'), 'packages/A', 'packages/B', 'packages/C']).code, 0); // no summary: by output
  const r = run(['compare', j('base.json'), j('pr.json')]);
  assert.equal(r.code, 3);
  assert.match(r.err, /^::error title=Bundle size::These packages fail to build in the PR: B, C\n$/);
  assert.match(r.out, /\*\*B\*\* — \*\*build failed in the PR\*\*/);
  // no base.json: PR sizes only, never 3
  const nb = run(['compare', j('missing.json'), j('pr.json')]);
  assert.deepEqual([nb.code, nb.err], [0, '']);
  assert.match(nb.out, /^\*\*Base could not be built/);
  // unchanged: prints nothing
  assert.deepEqual(run(['compare', j('base.json'), j('base.json')]), {code: 0, out: '', err: ''});
  assert.equal(run(['compare', j('base.json')]).code, 2);
  assert.equal(run(['size', 'a', 'b']).code, 2);
  fs.rmSync(root, {recursive: true});
});

test('main: pick reads the diff and the workspace, writes measured.txt and pick.json', () => {
  const root = tmpRoot({
    'js-api/package.json': '{"name": "datagrok-api", "devDependencies": {"@datagrok-libraries/meta": "workspace:^"}}',
    'libraries/meta/package.json': '{"name": "@datagrok-libraries/meta"}',
    'packages/A/package.json': '{"name": "a", "dependencies": {"@datagrok-libraries/meta": "workspace:^"}}',
    'packages/A/src/package.ts': 'x'.repeat(100),
    'packages/B/package.json': '{"name": "b", "peerDependencies": {"@datagrok-libraries/meta": "^1"}}',
    'packages/B/src/package.ts': 'x',
    'packages/C/package.json': '{"name": "c", "optionalDependencies": {"datagrok-api": "^1"}}',
    'all.json': JSON.stringify({packages: {items: [{name: 'root', path: ''}, {name: 'datagrok-api', path: 'js-api'},
      {name: '@datagrok-libraries/meta', path: 'libraries/meta'}, {name: 'a', path: 'packages/A'}, {name: 'b', path: 'packages/B'},
      {name: 'c', path: 'packages/C'}]}}),
    'files.z': 'libraries/meta/a b.ts\0',
  });
  const j = (f) => path.join(root, f);
  const args = ['pick', root, j('files.z'), j('all.json'), root, '--dirs', 'packages/*', '--paths', '^x$', '--pr', '0'];
  assert.equal(run([...args, '--limit', '']).code, 0); // empty: 20
  assert.equal(fs.readFileSync(j('measured.txt'), 'utf8'), 'packages/A\npackages/B\njs-api\n');
  assert.deepEqual(JSON.parse(fs.readFileSync(j('pick.json'), 'utf8')), {api: 'js-api', direct: 0, affected: 2, sampled: 0, note: '', measured: 2});
  run([...args, '--limit', '1']); // the cheaper one: B
  assert.equal(fs.readFileSync(j('measured.txt'), 'utf8'), 'packages/B\njs-api\n');
  run([...args, '--limit', '0']);
  assert.equal(fs.readFileSync(j('measured.txt'), 'utf8'), 'js-api\n');
  assert.equal(JSON.parse(fs.readFileSync(j('pick.json'), 'utf8')).measured, 0);
  fs.rmSync(root, {recursive: true});
});

test('main: pick finds a package the PR removes in the base commit; defaults', () => {
  const root = tmpRoot({'all.json': JSON.stringify({packages: {items: [{name: 'a', path: 'packages/A'}]}}),
    'packages/A/package.json': '{"name": "a"}', 'packages/Gone/package.json': '{"name": "gone"}'});
  const git = (...args) => execFileSync('git', ['-C', root, '-c', 'user.name=t', '-c', 'user.email=t@t', ...args], {stdio: 'ignore'});
  git('init', '-q');
  git('add', '.');
  git('commit', '-qm', 'base');
  git('rm', '-q', 'packages/Gone/package.json');
  git('commit', '-qm', 'pr');
  fs.writeFileSync(path.join(root, 'files.z'), 'packages/Gone/package.json\0packages/Nothing/a.md\0');
  const out = fs.mkdtempSync(path.join(os.tmpdir(), 'bundle-size-out-'));
  // no --dirs: packages/*; '.*' as the root pattern: the empty name after the last NUL is no file
  assert.equal(run(['pick', root, path.join(root, 'files.z'), path.join(root, 'all.json'), out, '--paths', '.*']).code, 0);
  assert.equal(fs.readFileSync(path.join(out, 'measured.txt'), 'utf8'), 'packages/Gone\n');
  fs.rmSync(root, {recursive: true});
  fs.rmSync(out, {recursive: true});
});

test('main: body', () => {
  const root = tmpRoot({'r.md': '@a <b>'});
  assert.deepEqual(run(['body', path.join(root, 'r.md'), 'R']), {code: 0, out: '@​a &lt;b>', err: ''});
  fs.rmSync(root, {recursive: true});
});
