// Picks the packages a pull request reaches, measures their built bundles, compares two
// measurements as a markdown table, and makes the PR comment body from the report.
//
//   node bundle-size.mjs pick <repo root> <files> <packages.json> <out dir> --dirs <globs> --paths <regex> --limit <n> --pr <n>
//   node bundle-size.mjs measure <repo root> <out.json> [--summary <file>] [--browser <dir>] <package dir>...
//   node bundle-size.mjs compare <base.json> <head.json>
//   node bundle-size.mjs body <report.md> <run url>
//
// To reproduce a report: pick on the merge commit, build the picked packages on both commits
// (`turbo run build --summarize`), measure each side, compare.
//
// pick: <files> is `git diff -z --name-only` of the merge commit against its first parent;
// <packages.json> is `turbo ls --output=json`. Writes measured.txt (the folders to build and
// measure) and pick.json (the counts and the sentence for the report).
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
// body: the report made safe to post as the bot: valid UTF-8, no HTML, no mentions, no issue
// references, short enough for a comment.
import fs from 'node:fs';
import path from 'node:path';
import zlib from 'node:zlib';
import {execFileSync} from 'node:child_process';
import {fileURLToPath} from 'node:url';

const API = 'datagrok-api';
// Reach every bundle: a change to these measures every package
const EVERYTHING = ['datagrok-tools', '@datagrok/build-config'];
const DEP_FIELDS = ['dependencies', 'devDependencies', 'peerDependencies', 'optionalDependencies'];

// --- pick --------------------------------------------------------------------------------------

/** `packages/* plugins/*\/*` as a regular expression that captures the package folder of a path */
export function folderRegex(globs) {
  const one = (g) => g.replace(/\/+$/, '').split('*').map((s) => s.replace(/[.+?^${}()|[\]\\]/g, '\\$&')).join('[^/]+');
  return new RegExp(`^(${globs.split(/\s+/).filter(Boolean).map(one).join('|')})/`);
}

/** `n` items of `list` from a position that moves with the pull request number, wrapping around */
export function rotate(list, n, pr) {
  const start = (pr * n) % list.length;
  return [...list.slice(start), ...list.slice(0, start)].slice(0, n);
}

/**
 * Which packages a change reaches. `files`: the changed paths. `packages`: [{path, name, deps}],
 * the workspace packages (no root) with the names of their dependencies. `isPackage(dir)`: the
 * folder holds a package on either side. `cost(dir)`: how long its build takes, relatively.
 * Dependents are followed through every library but js-api: packages do not bundle js-api (the
 * platform provides it), so a change that reaches js-api gets the js-api row and stops there.
 * Returns {measured, api, direct, affected, sampled, note}: the package folders to measure, the
 * js-api folder or '' and the sentence that says what was left out.
 */
export function pick({files, packages, dirs, paths, limit, pr, isPackage, cost}) {
  const folder = folderRegex(dirs);
  const inDirs = (p) => folder.test(`${p}/`) && folder.exec(`${p}/`)[1] === p;
  const direct = [...new Set(files.map((f) => folder.exec(f)?.[1]).filter((d) => d && isPackage(d)))].sort();
  const byName = new Map(packages.map((p) => [p.name, p]));
  const changed = packages.filter((p) => files.some((f) => f.startsWith(`${p.path}/`)));
  const rootChange = files.some((f) => !f.includes('/') && new RegExp(paths).test(f));
  let api = '';
  let reached;
  if (rootChange || changed.some((p) => EVERYTHING.includes(p.name))) {
    reached = packages;
    api = byName.get(API)?.path ?? '';
  } else {
    const dependents = new Map();
    for (const p of packages) {
      for (const d of p.deps)
        dependents.set(d, [...(dependents.get(d) ?? []), p]);
    }
    const seen = new Set();
    const visit = (p) => {
      if (seen.has(p))
        return;
      seen.add(p);
      if (p.name === API)
        api = p.path; // not followed further
      else
        (dependents.get(p.name) ?? []).forEach(visit);
    };
    changed.forEach(visit);
    reached = [...seen];
  }
  const affected = [...new Set([...direct, ...reached.map((p) => p.path).filter((p) => inDirs(p) && isPackage(p))])].sort();

  let measured;
  let sampled = 0;
  let note = '';
  const reachedOnly = affected.filter((d) => !direct.includes(d));
  if (affected.length <= limit)
    measured = affected;
  else if (direct.length > limit) {
    measured = rotate(direct, limit, pr).sort();
    note = `Measured ${measured.length} of the ${direct.length} packages changed directly, picked by the PR number. ` +
      `Not measured: the other ${direct.length - measured.length}` +
      (reachedOnly.length ? ` and the ${reachedOnly.length} that the change reaches through a library, the lockfile or the build tools` : '') +
      ` (more than ${limit} are affected).`;
  } else {
    // The cheaper half to build, at least as many as there are slots, in a stable order
    const byCost = reachedOnly.map((d) => [d, cost(d)]).sort((x, y) => x[1] - y[1] || x[0].localeCompare(y[0])).map((x) => x[0]);
    const pool = byCost.slice(0, Math.max(limit - direct.length, Math.ceil(byCost.length / 2)));
    const sample = rotate(pool, limit - direct.length, pr);
    sampled = sample.length;
    measured = [...direct, ...sample].sort();
    note = `Measured ${measured.length} of the ${affected.length} affected packages: ` +
      (direct.length ? `the ${direct.length} changed directly and ` : '') +
      `${sampled} of the ${reachedOnly.length} that the change reaches through a library, the lockfile or the build tools, ` +
      `picked by the PR number among the cheapest to build (more than ${limit} are affected).`;
  }
  return {measured, api, direct: direct.length, affected: affected.length, sampled, note};
}

/** Bytes of source: how long a build takes, roughly */
function sourceBytes(dir) {
  if (!fs.existsSync(dir))
    return 0;
  return fs.readdirSync(dir, {withFileTypes: true}).reduce((s, e) => e.name === 'node_modules' ? s :
    s + (e.isDirectory() ? sourceBytes(path.join(dir, e.name)) : fs.statSync(path.join(dir, e.name)).size), 0);
}

function readJson(file) {
  return JSON.parse(fs.readFileSync(file, 'utf8'));
}

function workspace(root, listFile) {
  return readJson(listFile).packages.items.filter((p) => p.path !== '').map((p) => {
    const json = readJson(path.join(root, p.path, 'package.json'));
    return {path: p.path, name: p.name, deps: [...new Set(DEP_FIELDS.flatMap((f) => Object.keys(json[f] ?? {})))]};
  });
}

// --- measure -----------------------------------------------------------------------------------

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

  if (readJson(path.join(dir, 'package.json')).name === API) {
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

// --- compare -----------------------------------------------------------------------------------

export function fmt(n) {
  const abs = Math.abs(n);
  return abs < 1024 ? `${n} B` : abs < 1024 * 1024 ? `${(n / 1024).toFixed(1)} KB` : `${(n / 1024 / 1024).toFixed(2)} MB`;
}

export const signed = (n) => (n > 0 ? '+' : '') + fmt(n);
const NONE = {exists: false, bundles: false, built: false, sizes: {}, files: 0};
const FAILED = 'build failed in the PR';
const ONE_SIDED = ['', 'new', 'removed', 'stopped bundling'];
// Below this a change is noise (a hash, a reordered chunk) for any figure; it scales with the
// figure, so a raw size, its gzip and the test bundle are each judged against their own size
export const FLOOR = {bytes: 1024, ratio: 0.005};
const big = (b, h) => Math.abs(h - b) >= Math.max(FLOOR.bytes, FLOOR.ratio * b);
const SMALL = 'changed by less than 1 KB, or 0.5% when that is more';

/** A file or package name as markdown text: no table breaks, links, images or issue references */
export const escapeName = (s) => s.replace(/[\\|[\]!]/g, '\\$&').replace(/#(?=\d)/g, '#\u200b');

/**
 * `base` and `head` map a package directory to its measurement; `base` is null when the base
 * side is unavailable. Returns {text, broken}: the markdown ('' when no size differs) and the
 * packages whose build the PR breaks.
 */
export function compare(base, head) {
  const changed = [];
  const small = [];
  const same = [];
  const dirs = [...new Set([...Object.keys(base ?? {}), ...Object.keys(head)])];
  const basenames = dirs.map((d) => path.basename(d));
  // The folder name, or the path where two folders share a name
  const nameOf = (dir) => escapeName(basenames.filter((b) => b === path.basename(dir)).length > 1 ? dir : path.basename(dir));
  for (const dir of dirs) {
    const bm = base?.[dir] ?? NONE;
    const hm = head[dir] ?? NONE;
    const inBase = bm.exists && bm.bundles;
    const inHead = hm.exists && hm.bundles;
    if (!inBase && !inHead || !base && !inHead)
      continue; // a library or a source-only package: nothing to measure
    const note = !base ? (hm.built ? '' : 'did not build') :
      !inBase ? (hm.built ? 'new' : `new, ${FAILED}`) :
        !inHead ? (hm.exists ? 'stopped bundling' : 'removed') :
          !hm.built ? (bm.built ? FAILED : 'does not build in base or PR') :
            !bm.built ? 'does not build in base' : '';
    const labels = [...new Set([...Object.keys(bm.sizes), ...Object.keys(hm.sizes)])];
    // Without a base every size is news; with one, only what differs
    const rows = labels.filter((l) => !base || bm.sizes[l] !== hm.sizes[l]);
    const name = nameOf(dir);
    if (!note && (!base || !rows.length))
      same.push({name, hm, labels});
    else if (!note && !rows.some((l) => big(bm.sizes[l] ?? 0, hm.sizes[l] ?? 0)))
      small.push(name);
    else {
      const delta = (l) => Math.abs((hm.sizes[l] ?? 0) - (bm.sizes[l] ?? 0));
      changed.push({name, bm, hm, note, rows, delta: Math.max(0, ...rows.map(delta))});
    }
  }
  const broken = changed.filter((c) => c.note.endsWith(FAILED)).map((c) => c.name);
  // PR build failures first, then by size change, packages broken on the base side last
  const rank = (c) => c.note.endsWith(FAILED) ? 0 : c.note.startsWith('does not build') ? 2 : 1;
  changed.sort((x, y) => rank(x) - rank(y) || y.delta - x.delta || x.name.localeCompare(y.name));
  const names = (list) => list.length > 15 ? '' : `: ${[...list].sort().join(', ')}`;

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
        // A file on one side only counts from zero, unless a build failed: the note says why
        const diff = both || ONE_SIDED.includes(c.note) ? signed((h ?? 0) - (b ?? 0)) : '';
        const pct = both && b ? `${h > b ? '+' : ''}${((h - b) / b * 100).toFixed(2)}%` : '';
        out.push(`| ${i ? '' : title(c)} | ${l}${files} | ${b == null ? '–' : fmt(b)} | ${h == null ? '–' : fmt(h)} | ${diff} | ${pct} |`);
      });
    }
  }
  if (small.length)
    out.push(...(out.length ? [''] : []), `${small.length} ${small.length === 1 ? 'package' : 'packages'} ${SMALL}${names(small)}`);
  if (same.length && out.length)
    out.push('', `Unchanged: ${same.length > 15 ? `${same.length} packages` : same.map((s) => s.name).sort().join(', ')}`);
  return {text: out.join('\n'), broken};
}

// --- body --------------------------------------------------------------------------------------

/**
 * The comment text for a report that may hold anything: invalid UTF-8 becomes U+FFFD, then no
 * HTML, no mentions, no issue references, then cut to `limit` characters (UTF-16 code units, never
 * half a pair) with a line that points to the run. GitHub takes 65536 characters.
 */
export function commentBody(report, runUrl, limit = 60000) {
  let s = Buffer.from(report).toString('utf8')
    .replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/@/g, '@\u200b').replace(/#(?=\d)/g, '#\u200b');
  if (s.length > limit) {
    const cut = /[\uD800-\uDBFF]/.test(s[limit - 1]) ? limit - 1 : limit;
    s = `${s.slice(0, cut)}\n\n**Truncated**: the full report is in the job summary of [the run](${runUrl}).\n`;
  }
  return s;
}

// --- command line ------------------------------------------------------------------------------

const USAGE = 'Usage: bundle-size.mjs pick <repo root> <files> <packages.json> <out dir> --dirs <globs> --paths <regex> --limit <n> --pr <n>\n' +
  '       bundle-size.mjs measure <repo root> <out.json> [--summary <file>] [--browser <dir>] <package dir>...\n' +
  '       bundle-size.mjs compare <base.json> <head.json>\n' +
  '       bundle-size.mjs body <report.md> <run url>';

export function main([mode, a, b, ...args], out = (s) => process.stdout.write(s), err = (s) => process.stderr.write(s)) {
  const opt = (name) => args.includes(name) ? args.splice(args.indexOf(name), 2)[1] : null;
  if (!b || !['pick', 'measure', 'compare', 'body'].includes(mode)) {
    err(`${USAGE}\n`);
    return 2;
  }
  if (mode === 'pick') {
    const [packagesFile, outDir] = args.splice(0, 2);
    const isPackage = (d) => fs.existsSync(path.join(a, d, 'package.json')) || (() => {
      try { // removed by the PR: in the base only
        execFileSync('git', ['-C', a, 'cat-file', '-e', `HEAD^1:${d}/package.json`], {stdio: 'ignore'});
        return true;
      } catch {
        return false;
      }
    })();
    const limitArg = opt('--limit');
    const r = pick({files: fs.readFileSync(b, 'utf8').split('\0').filter(Boolean), packages: workspace(a, packagesFile),
      dirs: opt('--dirs') ?? 'packages/*', paths: opt('--paths') ?? '^$', limit: limitArg === '' || limitArg == null ? 20 : Math.max(0, Number(limitArg)),
      pr: Number(opt('--pr') ?? 0), isPackage, cost: (d) => sourceBytes(path.join(a, d, 'src'))});
    fs.writeFileSync(path.join(outDir, 'measured.txt'), [...r.measured, ...(r.api ? [r.api] : [])].map((d) => `${d}\n`).join(''));
    const {measured, ...rest} = r;
    fs.writeFileSync(path.join(outDir, 'pick.json'), JSON.stringify({...rest, measured: measured.length}));
    out(`${JSON.stringify({...rest, measured})}\n`);
    return 0;
  }
  if (mode === 'measure') {
    const summary = opt('--summary');
    const browser = opt('--browser');
    const tasks = summary && Object.fromEntries(readJson(summary).tasks
      .filter((t) => t.task === 'build').map((t) => [t.directory, t.execution?.exitCode ?? null]));
    const dirs = args.map((d) => d.replace(/\/+$/, ''));
    fs.writeFileSync(b, JSON.stringify(Object.fromEntries(dirs.map((d) => [d, measure(a, d, tasks, browser)]))));
    return 0;
  }
  if (mode === 'body') {
    out(commentBody(fs.readFileSync(a), b));
    return 0;
  }
  const {text, broken} = compare(fs.existsSync(a) ? readJson(a) : null, readJson(b));
  if (text)
    out(`${text}\n`);
  if (broken.length)
    err(`::error title=Bundle size::These packages fail to build in the PR: ${broken.join(', ')}\n`);
  return broken.length ? 3 : 0;
}

if (process.argv[1] && path.resolve(process.argv[1]) === fileURLToPath(import.meta.url))
  process.exitCode = main(process.argv.slice(2));
