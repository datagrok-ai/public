#!/usr/bin/env node
'use strict';
// Builds js-api and writes its API report; with --base <ref>, also the report of the merge base of <ref> and HEAD and the difference.

const {execFileSync} = require('node:child_process');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {diff, counts, render} = require('./api-diff.cjs');

const jsApi = path.resolve(__dirname, '..');
const repo = path.resolve(jsApi, '..');
const COMMENT_LINES = 150;
// API Extractor 7.60 fails on a private field named like a type parameter (LruCache<K, V>), so private fields go
const PRIVATE_FIELD = /^(?:[ \t]+\/\*\*(?:[^*]|\*(?!\/))*\*\/\r?\n)?[ \t]+private (?:static )?(?:readonly )?[\w$]+\??;\r?\n/gm;
// A private constructor is reported as protected: both forbid `new X()`
const PRIVATE_CONSTRUCTOR = /^([ \t]+)private constructor\(/gm;

const run = (cwd, cmd, ...args) => execFileSync(cmd, args, {cwd, stdio: ['ignore', 2, 2]});
const build = (root) => run(root, 'pnpm', 'turbo', 'run', 'build', '--filter=datagrok-api');

/** `datagrok-api/<path>` specifiers imported anywhere in this repository outside js-api. */
function importedPaths() {
  let found = '';
  try {
    found = execFileSync('git', ['grep', '-hoE', `['"]datagrok-api/[^'"]+['"]`, '--', ':(exclude)js-api',
      '*.ts', '*.tsx', '*.js', '*.mjs', '*.cjs'], {cwd: repo, encoding: 'utf8', maxBuffer: 1 << 28});
  } catch (e) {
    if (e.status !== 1) // 1: nothing found
      throw e;
  }
  return [...new Set(found.split('\n').filter(Boolean).map((s) => s.slice('"datagrok-api/'.length, -1)))].sort();
}

/** Declaration files to report: the `types` of every `exports` entry, plus the `./*` modules that `imported` names */
function entryPoints(packageDir, imported) {
  const exportsMap = JSON.parse(fs.readFileSync(path.join(packageDir, 'package.json'), 'utf8')).exports;
  const explicit = Object.entries(exportsMap).filter(([key, target]) => !key.includes('*') && target.types)
    .map(([, target]) => path.normalize(target.types));
  for (const file of explicit) {
    if (!fs.existsSync(path.join(packageDir, file)))
      throw new Error(`${file}, an entry point in package.json, is not built in ${packageDir}`);
  }
  const wildcard = exportsMap['./*']?.types;
  const deep = !wildcard ? [] : imported.map((spec) => path.normalize(wildcard.replace('*', spec.replace(/\.js$/, ''))))
    .filter((file) => fs.existsSync(path.join(packageDir, file)));
  return [...new Set([...explicit, ...deep])];
}

/** dist/src/u2core/index.d.ts -> src_u2core */
const namespaceOf = (file) => file.replace(/^dist\//, '').replace(/(\/index)?\.d\.ts$/, '').replace(/\W/g, '_');

/** The report of the package built in `packageDir`, which holds package.json and dist/. */
function report(packageDir, label, imported) {
  const stage = path.join(jsApi, 'temp', 'api-report', label); // inside js-api: imports resolve from its node_modules
  fs.rmSync(stage, {recursive: true, force: true});
  for (const file of fs.readdirSync(path.join(packageDir, 'dist'), {recursive: true})) {
    if (!file.endsWith('.d.ts'))
      continue;
    fs.mkdirSync(path.dirname(path.join(stage, 'dist', file)), {recursive: true});
    fs.writeFileSync(path.join(stage, 'dist', file),
      fs.readFileSync(path.join(packageDir, 'dist', file), 'utf8').replace(PRIVATE_FIELD, '')
        .replace(PRIVATE_CONSTRUCTOR, '$1protected constructor('));
  }
  const entries = entryPoints(packageDir, imported);
  fs.writeFileSync(path.join(stage, 'entry.d.ts'),
    entries.map((file) => `export * as ${namespaceOf(file)} from './${file.replace(/\.d\.ts$/, '')}';\n`).join(''));

  const {Extractor, ExtractorConfig} = require('@microsoft/api-extractor');
  const silent = {logLevel: 'none', addToApiReportFile: false};
  const result = Extractor.invoke(ExtractorConfig.prepare({
    configObjectFullPath: undefined,
    packageJsonFullPath: path.join(jsApi, 'package.json'),
    configObject: {
      projectFolder: jsApi,
      mainEntryPointFilePath: path.join(stage, 'entry.d.ts'),
      newlineKind: 'lf',
      compiler: {overrideTsconfig: {extends: './tsconfig.json', files: [path.join(stage, 'entry.d.ts')], include: [], exclude: []}},
      apiReport: {enabled: true, reportFileName: 'api', reportFolder: stage, reportTempFolder: path.join(stage, 'tmp'),
        includeForgottenExports: true},
      docModel: {enabled: false},
      dtsRollup: {enabled: false},
      tsdocMetadata: {enabled: false},
      // The report is wanted, not API Extractor's opinion of the doc comments
      messages: {
        tsdocMessageReporting: {default: silent},
        extractorMessageReporting: {default: silent, 'ae-wrong-input-file-type': {logLevel: 'error'}},
      },
    },
  }), {
    localBuild: true, // writes the report instead of comparing it with a committed one
    messageCallback: (message) => message.handled ||= message.messageId === 'console-api-report-created',
  });
  if (!result.succeeded)
    throw new Error(`API Extractor failed on ${packageDir}`);
  const text = fs.readFileSync(path.join(stage, 'api.api.md'), 'utf8');
  fs.rmSync(stage, {recursive: true, force: true});
  return text;
}

/** The report of `ref`, built in a temporary worktree; null when it does not build. */
function baseReport(ref, imported) {
  const temp = fs.mkdtempSync(path.join(os.tmpdir(), 'js-api-base-'));
  const tree = path.join(temp, 'public');
  try {
    const mergeBase = execFileSync('git', ['merge-base', ref, 'HEAD'], {cwd: repo, encoding: 'utf8'}).trim();
    run(repo, 'git', 'worktree', 'add', '--detach', tree, mergeBase);
    run(tree, 'pnpm', 'install', '--frozen-lockfile');
    build(tree);
    return report(path.join(tree, 'js-api'), 'base', imported);
  } catch (e) {
    console.error(`The base (${ref}) has no API report: ${e.message}`);
    return null;
  } finally {
    try {
      run(repo, 'git', 'worktree', 'remove', '--force', tree);
    } catch { /* it was never added */ }
    fs.rmSync(temp, {recursive: true, force: true});
  }
}

function main(args) {
  const options = {out: path.join(jsApi, 'temp', 'api-report')};
  for (let i = 0; i < args.length; i += 2) {
    if (!['--base', '--out'].includes(args[i]) || !args[i + 1]) {
      console.error('Usage: node scripts/api-report.cjs [--base <ref>] [--out <dir>]');
      return 2;
    }
    options[args[i].slice(2)] = args[i + 1];
  }
  const write = (name, text) => fs.writeFileSync(path.join(options.out, name), text);
  for (const name of ['head.api.md', 'base.api.md', 'api.diff', 'comment.diff', 'counts', 'status'])
    fs.rmSync(path.join(options.out, name), {force: true}); // nothing left from an earlier run
  const imported = importedPaths();
  build(repo);
  const head = report(jsApi, 'head', imported);
  fs.mkdirSync(options.out, {recursive: true});
  write('head.api.md', head);
  if (!options.base) {
    console.log(`API report: ${path.join(options.out, 'head.api.md')}`);
    return 0;
  }
  const base = baseReport(options.base, imported);
  if (base === null) {
    write('status', 'nobase\n');
    return 0;
  }
  const items = diff(base, head);
  write('base.api.md', base);
  write('api.diff', render(items, Infinity, Infinity)); // whole: no member is cut
  write('comment.diff', render(items, COMMENT_LINES));
  write('counts', `${counts(items)}\n`);
  write('status', items.length ? 'changed\n' : 'same\n');
  console.log(`JS API against ${options.base}: ${counts(items)}\n${render(items)}`);
  return 0;
}

if (require.main === module) {
  try {
    process.exitCode = main(process.argv.slice(2));
  } catch (e) {
    console.error(`No API report: ${e.message}`);
    process.exitCode = 1;
  }
}
