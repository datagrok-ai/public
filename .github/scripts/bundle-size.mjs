// Measures the built bundles of packages and compares two measurements as a markdown table.
//
//   node .github/scripts/bundle-size.mjs measure <repo root> <out.json> [packages/Name ...]
//   node .github/scripts/bundle-size.mjs compare <base.json> <head.json>
//
// measure: without package directories it takes every packages/* of the root.
// compare: prints nothing when no size differs; exits 3 when a package fails to build in head
// and base does not show it already broken. A missing base.json means that base did not build at all.
// Counted: every file under dist/ except source maps and package-test.js, which the platform
// loads only to run tests; that one gets its own row when it changes.
import fs from 'node:fs';
import path from 'node:path';
import zlib from 'node:zlib';

const [mode, a, b, ...args] = process.argv.slice(2);
if (!b || !['measure', 'compare'].includes(mode)) {
  console.error('Usage: bundle-size.mjs measure <repo root> <out.json> [packages/Name ...]\n' +
    '       bundle-size.mjs compare <base.json> <head.json>');
  process.exit(2);
}

function listFiles(dir) {
  return fs.readdirSync(dir, {withFileTypes: true}).flatMap((e) => {
    const p = path.join(dir, e.name);
    return e.isDirectory() ? listFiles(p) : e.name.endsWith('.map') ? [] : [p];
  });
}

/** Sizes in bytes; null when there is no such file or no dist. */
function measure(root, pkgDir) {
  const dist = path.join(root, pkgDir, 'dist');
  const m = {exists: fs.existsSync(path.join(root, pkgDir, 'package.json')), main: null, test: null, all: null, gzip: null, files: 0};
  for (const f of fs.existsSync(dist) ? listFiles(dist) : []) {
    const size = fs.statSync(f).size;
    const rel = path.relative(dist, f);
    if (rel === 'package-test.js') {
      m.test = size;
      continue;
    }
    if (rel === 'package.js')
      m.main = size;
    m.all += size;
    m.gzip += zlib.gzipSync(fs.readFileSync(f), {level: 9}).length;
    m.files++;
  }
  return m;
}

if (mode === 'measure') {
  const dirs = args.length ? args.map((d) => d.replace(/\/+$/, '')) : fs.readdirSync(path.join(a, 'packages')).map((n) => `packages/${n}`);
  fs.writeFileSync(b, JSON.stringify(Object.fromEntries(dirs.map((d) => [d, measure(a, d)]))));
  process.exit(0);
}

function fmt(n) {
  if (n == null) return 'n/a';
  const abs = Math.abs(n);
  return abs < 1024 ? `${n} B` : abs < 1024 * 1024 ? `${(n / 1024).toFixed(1)} KB` : `${(n / 1024 / 1024).toFixed(2)} MB`;
}

function row(pkg, label, before, after, noDiff) {
  const diff = (after ?? 0) - (before ?? 0);
  const pct = before && after != null ? `${diff > 0 ? '+' : ''}${(diff / before * 100).toFixed(2)}%` : '';
  return `| ${pkg} | ${label} | ${fmt(before)} | ${fmt(after)} | ${noDiff ? '' : (diff > 0 ? '+' : '') + fmt(diff)} | ${pct} |`;
}

const base = fs.existsSync(a) ? JSON.parse(fs.readFileSync(a, 'utf8')) : null;
const head = JSON.parse(fs.readFileSync(b, 'utf8'));
const none = {exists: false, main: null, test: null, all: null, gzip: null, files: 0};
const FAILED = 'build failed in the PR';
const changed = [];
const same = [];
for (const dir of new Set([...Object.keys(base ?? {}), ...Object.keys(head)])) {
  const bm = base?.[dir] ?? none;
  const hm = head[dir] ?? none;
  if (bm.all == null && hm.all == null && !hm.exists)
    continue;
  const name = path.basename(dir).replaceAll('|', '\\|');
  // A package that is there but has no bundle did not build; one that is not there is new or removed.
  // A PR-side failure is the PR's unless base shows the package already broken.
  const note = hm.all == null && hm.exists ? (base && bm.exists && bm.all == null ? 'does not build in base or PR' : FAILED) :
    bm.all == null && (!base || bm.exists) ? 'base did not build' : '';
  if (!note && ['main', 'test', 'all', 'gzip'].every((k) => bm[k] === hm[k]))
    same.push(name);
  else
    changed.push({name, bm, hm, note, delta: note ? 0 : Math.abs((hm.all ?? 0) - (bm.all ?? 0))});
}
// PR build failures first, then by size change, base failures last
const rank = (c) => c.note === FAILED ? 0 : c.note ? 2 : 1;
changed.sort((x, y) => rank(x) - rank(y) || y.delta - x.delta || x.name.localeCompare(y.name));

if (changed.length) {
  const files = (bm, hm) => bm.files === hm.files ? `${hm.files}` : `${bm.files} → ${hm.files}`;
  console.log('| Package | File | Before | After | Diff | % |\n|---|---|--:|--:|--:|--:|');
  for (const {name, bm, hm, note} of changed) {
    console.log(row(`**${name}**${note ? ` — **${note}**` : ''}`, 'package.js', bm.main, hm.main, note));
    console.log(row('', `all files (${files(bm, hm)})`, bm.all, hm.all, note));
    console.log(row('', 'all files, gzip', bm.gzip, hm.gzip, note));
    if (bm.test !== hm.test)
      console.log(row('', 'package-test.js', bm.test, hm.test, note));
  }
  if (same.length)
    console.log(`\nUnchanged: ${same.length > 15 ? `${same.length} packages` : same.sort().join(', ')}`);
}

const broken = changed.filter((c) => rank(c) === 0).map((c) => c.name);
if (broken.length) {
  console.error(`::error title=Bundle size::These packages fail to build in the PR: ${broken.join(', ')}`);
  process.exit(3);
}
