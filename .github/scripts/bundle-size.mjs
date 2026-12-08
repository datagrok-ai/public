// Compares the built JS of packages in two checkouts and prints a markdown table.
// Prints nothing when no size differs.
//
//   node .github/scripts/bundle-size.mjs <base root> <head root> [packages/Name ...]
//
// Without package directories it compares every packages/* found in either root.
// Counted: *.js under dist/ (source maps are not). "all JS" leaves out package-test.js,
// which the platform loads only to run tests; it gets its own row when it changes.
import fs from 'node:fs';
import path from 'node:path';
import zlib from 'node:zlib';

const [baseRoot, headRoot, ...args] = process.argv.slice(2);
if (!headRoot) {
  console.error('Usage: bundle-size.mjs <base root> <head root> [packages/Name ...]');
  process.exit(2);
}

function listJs(dir) {
  return fs.readdirSync(dir, {withFileTypes: true}).flatMap((e) => {
    const p = path.join(dir, e.name);
    return e.isDirectory() ? listJs(p) : e.name.endsWith('.js') ? [p] : [];
  });
}

/** Sizes in bytes; a missing file or package is null. */
function measure(root, pkgDir) {
  const dist = path.join(root, pkgDir, 'dist');
  const files = fs.existsSync(dist) ? listJs(dist) : [];
  const m = {main: null, test: null, all: null, gzip: null, files: 0};
  for (const f of files) {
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

function packageDirs(root) {
  const dir = path.join(root, 'packages');
  return fs.existsSync(dir) ? fs.readdirSync(dir).map((n) => `packages/${n}`) : [];
}

function fmt(n) {
  if (n == null) return 'n/a';
  const a = Math.abs(n);
  return a < 1024 ? `${n} B` : a < 1024 * 1024 ? `${(n / 1024).toFixed(1)} KB` : `${(n / 1024 / 1024).toFixed(2)} MB`;
}

function row(pkg, label, before, after) {
  const diff = (after ?? 0) - (before ?? 0);
  const pct = before && after != null ? `${diff > 0 ? '+' : ''}${(diff / before * 100).toFixed(2)}%` : '';
  return `| ${pkg} | ${label} | ${fmt(before)} | ${fmt(after)} | ${diff > 0 ? '+' : ''}${fmt(diff)} | ${pct} |`;
}

const dirs = [...new Set(args.length ? args.map((d) => d.replace(/\/+$/, '')) : [...packageDirs(baseRoot), ...packageDirs(headRoot)])];
const changed = [];
const same = [];
for (const dir of dirs) {
  const b = measure(baseRoot, dir);
  const h = measure(headRoot, dir);
  if (b.all == null && b.test == null && h.all == null && h.test == null)
    continue;
  const name = path.basename(dir);
  if (['main', 'test', 'all', 'gzip'].every((k) => b[k] === h[k]))
    same.push(name);
  else
    changed.push({name, dir, b, h, delta: Math.abs((h.all ?? 0) - (b.all ?? 0))});
}
changed.sort((x, y) => y.delta - x.delta || x.name.localeCompare(y.name));

if (changed.length) {
  const files = (b, h) => b.files === h.files ? `${h.files}` : `${b.files} → ${h.files}`;
  console.log('| Package | File | Before | After | Diff | % |\n|---|---|--:|--:|--:|--:|');
  for (const {name, dir, b, h} of changed) {
    // The package is still in the PR but has no bundle: its build failed, it was not removed
    const failed = h.all == null && b.all != null && fs.existsSync(path.join(headRoot, dir, 'package.json'));
    console.log(row(`**${name}**${failed ? ' — **build failed in the PR**' : ''}`, 'package.js', b.main, h.main));
    console.log(row('', `all JS (files: ${files(b, h)})`, b.all, h.all));
    console.log(row('', 'all JS, gzip', b.gzip, h.gzip));
    if (b.test !== h.test)
      console.log(row('', 'package-test.js', b.test, h.test));
  }
  if (same.length)
    console.log(`\nUnchanged: ${same.length > 15 ? `${same.length} packages` : same.sort().join(', ')}`);
}
