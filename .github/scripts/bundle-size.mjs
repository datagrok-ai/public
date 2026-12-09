// Measures the built bundles of packages and compares two measurements as a markdown table.
//
//   node bundle-size.mjs measure <repo root> <out.json> [--summary <file>] [--browser <dir>] <package dir>...
//   node bundle-size.mjs compare <base.json> <head.json>
//
// To reproduce a report: build the packages on both commits (`turbo run build --summarize`),
// measure each side, compare.
//
// measure: --summary is the JSON that `turbo run build --summarize` writes; a package is built when
// its build task exits with 0. Without it, a package is built when it has output. A package bundles
// when `grok build` bundles it (rspack.config.js or src/package.ts|js); the others (libraries,
// source-only packages) are skipped by compare. Counted: every file under dist/ except source maps
// and package-test.js, which the platform loads only to run tests and has its own row.
// js-api (datagrok-api) is counted differently: the browser bundle, taken from --browser, and the
// bundle published to npm, datagrok.js with its chunks.
// compare: prints nothing when no size differs; exits 3 when a package builds in base and fails
// in head, or is new and fails. A missing base.json means that the base side is unavailable: head
// sizes are printed alone and nothing is blamed on head.
import fs from 'node:fs';
import path from 'node:path';
import zlib from 'node:zlib';
import {fileURLToPath} from 'node:url';

function listFiles(dir) {
  if (!fs.existsSync(dir))
    return [];
  return fs.readdirSync(dir, {withFileTypes: true}).flatMap((e) => {
    const p = path.join(dir, e.name);
    return e.isDirectory() ? listFiles(p) : e.name.endsWith('.map') ? [] : [p];
  });
}

const gzip = (f) => zlib.gzipSync(fs.readFileSync(f), {level: 9}).length;
const sum = (files, size) => files.reduce((s, f) => s + size(f), 0);
const bytes = (f) => fs.statSync(f).size;

/**
 * One package on one side: {exists, bundles, built, sizes: {label: bytes}, files}.
 * `tasks` maps a package directory to the exit code of its build, null when unknown.
 */
export function measure(root, pkgDir, tasks = null, browserDir = null) {
  const dir = path.join(root, pkgDir);
  const m = {exists: fs.existsSync(path.join(dir, 'package.json')), bundles: false, built: false, sizes: {}, files: 0};
  if (!m.exists)
    return m;
  const taskOk = tasks ? tasks[pkgDir] === 0 : null;

  if (JSON.parse(fs.readFileSync(path.join(dir, 'package.json'), 'utf8')).name === 'datagrok-api') {
    const browser = browserDir ? listFiles(browserDir) : [];
    const node = fs.readdirSync(dir).filter((n) => n === 'datagrok.js' || n.endsWith('.datagrok.js')).map((n) => path.join(dir, n));
    m.bundles = true;
    m.built = (taskOk ?? true) && browser.length > 0 && node.length > 0;
    if (m.built) {
      m.sizes = {'js-api.js (browser)': sum(browser, bytes), 'js-api.js (browser), gzip': sum(browser, gzip),
        'datagrok.js and chunks (npm)': sum(node, bytes)};
    }
    return m;
  }

  m.bundles = fs.existsSync(path.join(dir, 'rspack.config.js')) ||
    ['ts', 'js'].some((e) => fs.existsSync(path.join(dir, 'src', `package.${e}`)));
  const dist = path.join(dir, 'dist');
  const files = listFiles(dist);
  m.built = taskOk ?? files.length > 0;
  if (!m.bundles || !m.built)
    return m;
  const counted = files.filter((f) => path.relative(dist, f) !== 'package-test.js');
  const named = (name) => fs.existsSync(path.join(dist, name)) ? {[name]: bytes(path.join(dist, name))} : {};
  m.files = counted.length;
  m.sizes = {...named('package.js'), 'all files': sum(counted, bytes), 'all files, gzip': sum(counted, gzip), ...named('package-test.js')};
  return m;
}

function fmt(n) {
  const abs = Math.abs(n);
  return abs < 1024 ? `${n} B` : abs < 1024 * 1024 ? `${(n / 1024).toFixed(1)} KB` : `${(n / 1024 / 1024).toFixed(2)} MB`;
}

const signed = (n) => (n > 0 ? '+' : '') + fmt(n);
const NONE = {exists: false, bundles: false, built: false, sizes: {}, files: 0};
const FAILED = 'build failed in the PR';

/**
 * `base` and `head` map a package directory to its measurement; `base` is null when the base
 * side is unavailable. Returns {text, broken}: the markdown ('' when no size differs) and the
 * packages whose build the PR breaks.
 */
export function compare(base, head) {
  const changed = [];
  const same = [];
  for (const dir of new Set([...Object.keys(base ?? {}), ...Object.keys(head)])) {
    const bm = base?.[dir] ?? NONE;
    const hm = head[dir] ?? NONE;
    const inBase = bm.exists && bm.bundles;
    const inHead = hm.exists && hm.bundles;
    if (!inBase && !inHead || !base && !inHead)
      continue; // a library or a source-only package: nothing to measure
    const note = !base ? (hm.built ? '' : 'did not build') :
      !inBase ? (hm.built ? 'new' : `new, ${FAILED}`) :
        !inHead ? 'removed' :
          !hm.built ? (bm.built ? FAILED : 'does not build in base or PR') :
            !bm.built ? 'does not build in base' : '';
    const labels = [...new Set([...Object.keys(bm.sizes), ...Object.keys(hm.sizes)])];
    // Without a base every size is news; with one, only what differs
    const rows = labels.filter((l) => !base || note || bm.sizes[l] !== hm.sizes[l]);
    const name = path.basename(dir).replaceAll('|', '\\|');
    if (!note && (!base || !rows.length))
      same.push({name, hm, labels});
    else {
      const delta = (l) => Math.abs((hm.sizes[l] ?? 0) - (bm.sizes[l] ?? 0));
      changed.push({name, bm, hm, note, rows, delta: Math.max(0, ...rows.map(delta))});
    }
  }
  const broken = changed.filter((c) => c.note.endsWith(FAILED)).map((c) => c.name);
  // PR build failures first, then by size change, packages broken on the base side last
  const rank = (c) => c.note.endsWith(FAILED) ? 0 : c.note.startsWith('does not build') ? 2 : 1;
  changed.sort((x, y) => rank(x) - rank(y) || y.delta - x.delta || x.name.localeCompare(y.name));

  const out = [];
  const title = (c) => `**${c.name}**${c.note ? ` — **${c.note}**` : ''}`;
  if (!base) {
    const all = [...changed, ...same.map((s) => ({...s, note: '', rows: s.labels}))].sort((x, y) => x.name.localeCompare(y.name));
    if (all.length) {
      out.push('**Base could not be built: no comparison.** Sizes in the PR:', '', '| Package | File | Size |', '|---|---|--:|');
      for (const c of all) {
        if (!c.rows.length)
          out.push(`| ${title(c)} | | |`);
        c.rows.forEach((l, i) => out.push(`| ${i ? '' : title(c)} | ${l} | ${fmt(c.hm.sizes[l])} |`));
      }
    }
    return {text: out.join('\n'), broken: []};
  }
  if (changed.length) {
    out.push('| Package | File | Before | After | Diff | % |', '|---|---|--:|--:|--:|--:|');
    for (const c of changed) {
      if (!c.rows.length)
        out.push(`| ${title(c)} | | | | | |`);
      c.rows.forEach((l, i) => {
        const [b, h] = [c.bm.sizes[l], c.hm.sizes[l]];
        const files = l !== 'all files' ? '' : c.bm.files && c.hm.files && c.bm.files !== c.hm.files ?
          ` (${c.bm.files} → ${c.hm.files})` : ` (${c.hm.files || c.bm.files})`;
        const both = b != null && h != null;
        // One side only (new, removed, a failed build): the note says why; there is no percentage
        const diff = both ? signed(h - b) : c.note === 'new' ? signed(h ?? 0) : c.note === 'removed' ? signed(-(b ?? 0)) : '';
        const pct = both && b ? `${h > b ? '+' : ''}${((h - b) / b * 100).toFixed(2)}%` : '';
        out.push(`| ${i ? '' : title(c)} | ${l}${files} | ${b == null ? '–' : fmt(b)} | ${h == null ? '–' : fmt(h)} | ${diff} | ${pct} |`);
      });
    }
    if (same.length)
      out.push('', `Unchanged: ${same.length > 15 ? `${same.length} packages` : same.map((s) => s.name).sort().join(', ')}`);
  }
  return {text: out.join('\n'), broken};
}

function main([mode, a, b, ...args]) {
  if (!b || !['measure', 'compare'].includes(mode)) {
    console.error('Usage: bundle-size.mjs measure <repo root> <out.json> [--summary <file>] [--browser <dir>] <package dir>...\n' +
      '       bundle-size.mjs compare <base.json> <head.json>');
    return 2;
  }
  if (mode === 'measure') {
    const opt = (name) => args.includes(name) ? args.splice(args.indexOf(name), 2)[1] : null;
    const summary = opt('--summary');
    const browser = opt('--browser');
    const tasks = summary && Object.fromEntries(JSON.parse(fs.readFileSync(summary, 'utf8')).tasks
      .filter((t) => t.task === 'build').map((t) => [t.directory, t.execution?.exitCode ?? null]));
    const dirs = args.map((d) => d.replace(/\/+$/, ''));
    fs.writeFileSync(b, JSON.stringify(Object.fromEntries(dirs.map((d) => [d, measure(a, d, tasks, browser)]))));
    return 0;
  }
  const {text, broken} = compare(fs.existsSync(a) ? JSON.parse(fs.readFileSync(a, 'utf8')) : null, JSON.parse(fs.readFileSync(b, 'utf8')));
  if (text)
    console.log(text);
  if (broken.length)
    console.error(`::error title=Bundle size::These packages fail to build in the PR: ${broken.join(', ')}`);
  return broken.length ? 3 : 0;
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url))
  process.exitCode = main(process.argv.slice(2));
