#!/usr/bin/env node
'use strict';
// Classifies the difference between two API reports (API Extractor's `*.api.md`, written by
// api-report.cjs) into removed, changed and added API members. No dependencies.
//
//   node scripts/api-diff.cjs <base.api.md> <head.api.md> [--max <lines>]
//
// A report is a list of declarations separated by blank lines. A class, interface, enum or
// namespace is compared member by member, anything else as a whole. A rename is a removal plus an
// addition: nothing here guesses that two names are the same member.

const MODIFIER = /^(?:export|declare|default|abstract|public|protected|static|readonly|override|async|get|set|function|const|let|var|class|interface|type|enum|namespace)\s+(?=\S)/;
const CONTAINER = /^(?:class|interface|enum|namespace)$/;
/** Entry points that name a declaration first when several export it. */
const PREFERRED = ['dg', 'ui', 'grok', 'datagrok'];

const isComment = (line) => line.trimStart().startsWith('//');
const indent = (line) => line.length - line.trimStart().length;

/** Declarations of a report, as lines. "(undocumented)" is dropped: a first doc comment is not an API change. */
function chunks(report) {
  const code = /```ts\n([\s\S]*?)\n```/.exec(report);
  if (!code)
    throw new Error('Not an API report: no ```ts block');
  return code[1].split(/\n\s*\n/).map((chunk) => chunk.split('\n')
    .map((line) => isComment(line) ? line.replace(/ ?\(undocumented\)/, '') : line)
    .filter((line) => line.trim() !== '' && line.trim() !== '//'));
}

/** Kind and name of a declaration or a member: `static get foo(): X` -> {kind: 'get', name: 'foo (static)'}. */
function signature(line) {
  let rest = line.trim();
  let kind = '';
  let isStatic = false;
  for (let m; (m = MODIFIER.exec(rest)); rest = rest.slice(m[0].length)) {
    kind = m[0].trim();
    isStatic ||= kind === 'static';
  }
  const name = /^(?:[\w$#]+|\[[^\]]*\]|"[^"]*"|'[^']*'|\()/.exec(rest)?.[0] ?? rest;
  return {kind, name: (name === '(' ? '()' : name) + (isStatic ? ' (static)' : '')};
}

/** Members of a container body: comment lines belong to the member after them, deeper or closing lines to the one before. */
function members(body) {
  const result = [];
  let pending = [];
  for (const line of body) {
    const starts = indent(line) === indent(body[0]) && !/^[})\]|&]/.test(line.trim());
    if (isComment(line) && starts)
      pending.push(line);
    else if (starts) {
      result.push([signature(line).name, [...pending, line]]);
      pending = [];
    } else
      result.at(-1)[1].push(line);
  }
  return result;
}

/**
 * Name -> {text, head, members, exports}. `exports` (exported name -> local name) is set for the
 * `declare namespace X { export { a, b as c } }` list of an entry point or a re-exported namespace.
 * Declarations that share a name (overloads, a class merged with an interface) are one entry.
 */
function parse(report) {
  const decls = new Map();
  const add = (map, key, lines) => map.set(key, [...map.get(key) ?? [], ...lines]);
  for (const lines of chunks(report)) {
    const first = lines.findIndex((line) => !isComment(line));
    if (first < 0 || lines[first].startsWith('import '))
      continue;
    const {kind, name} = signature(lines[first]);
    if (!decls.has(name))
      decls.set(name, {text: [], head: [], members: new Map(), exports: null});
    const decl = decls.get(name);
    decl.text.push(...lines);
    if (!CONTAINER.test(kind) || !lines[first].endsWith('{') || lines.length < first + 2) {
      decl.head.push(...lines);
      continue;
    }
    decl.head.push(...lines.slice(0, first + 1));
    const body = lines.slice(first + 1, -1);
    if (body[0]?.trim() === 'export {') {
      decl.exports ??= new Map();
      for (const line of body.slice(1, -1)) {
        const [local, exported = local] = line.trim().replace(/,$/, '').split(' as ');
        decl.exports.set(exported, local);
        add(decl.members, exported, [`    export { ${local === exported ? local : `${local} as ${exported}`} }`]);
      }
    } else {
      for (const [key, text] of members(body))
        add(decl.members, key, text);
    }
  }
  return decls;
}

/** Local name -> the shortest way to import it: `dg.Grid`, `dg.U2.signal`. Not exported: no entry. */
function importPaths(decls) {
  const reexported = new Set([...decls.values()].flatMap((d) => d.exports ? [...d.exports.values()] : []));
  const rank = (name) => (PREFERRED.indexOf(name) + 1) || PREFERRED.length + 1;
  const roots = [...decls.keys()].filter((name) => decls.get(name).exports && !reexported.has(name))
    .sort((a, b) => rank(a) - rank(b) || (a < b ? -1 : 1));
  const paths = new Map(roots.map((root) => [root, root]));
  const queue = [...roots];
  for (let i = 0; i < queue.length; i++) {
    for (const [exported, local] of decls.get(queue[i]).exports) {
      if (paths.has(local))
        continue;
      paths.set(local, `${paths.get(queue[i])}.${exported}`);
      if (decls.get(local)?.exports)
        queue.push(local);
    }
  }
  return paths;
}

/** Drops the lines both sides start and end with. */
function changedLines(minus, plus) {
  let start = 0;
  while (start < Math.min(minus.length, plus.length) && minus[start] === plus[start])
    start++;
  let end = 0;
  while (end < Math.min(minus.length, plus.length) - start && minus.at(-1 - end) === plus.at(-1 - end))
    end++;
  return {minus: minus.slice(start, minus.length - end), plus: plus.slice(start, plus.length - end)};
}

/** [{type: 'removed' | 'changed' | 'added', name, minus, plus}], removed first, then changed, then added. */
function diff(baseReport, headReport) {
  const base = parse(baseReport);
  const head = parse(headReport);
  const basePaths = importPaths(base);
  const headPaths = importPaths(head);
  const items = [];
  const compare = (name, minus, plus) => {
    if (!plus)
      items.push({type: 'removed', name, minus, plus: []});
    else if (!minus)
      items.push({type: 'added', name, minus: [], plus});
    else if (minus.join('\n') !== plus.join('\n'))
      items.push({type: 'changed', name, ...changedLines(minus, plus)});
  };
  for (const name of new Set([...base.keys(), ...head.keys()])) {
    const b = base.get(name);
    const h = head.get(name);
    const path = (h ? headPaths : basePaths).get(name) ?? name;
    if (!b || !h) {
      compare(path, b?.text, h?.text);
      continue;
    }
    compare(path, b.head, h.head);
    for (const key of new Set([...b.members.keys(), ...h.members.keys()])) {
      // A declaration that is gone or new is reported once, not once more per entry point that exports it
      const local = (b.exports?.get(key) ?? h.exports?.get(key));
      if (local && (!base.has(local) || !head.has(local)))
        continue;
      compare(`${path}.${key}`, b.members.get(key), h.members.get(key));
    }
  }
  const order = ['removed', 'changed', 'added'];
  return items.sort((x, y) => order.indexOf(x.type) - order.indexOf(y.type) || (x.name < y.name ? -1 : x.name > y.name ? 1 : 0));
}

/** "2 removed, 1 changed, 0 added" */
function counts(items) {
  const count = (type) => items.filter((item) => item.type === type).length;
  return `${count('removed')} removed, ${count('changed')} changed, ${count('added')} added`;
}

/** A unified-diff-like text: a `@@` line per member, then its `-` and `+` lines. Cut at maxLines, whole members only. */
function render(items, maxLines = Infinity, maxMemberLines = 30) {
  const out = [];
  for (const [i, item] of items.entries()) {
    const lines = [...item.minus.map((line) => `-${line}`), ...item.plus.map((line) => `+${line}`)];
    const shown = lines.length > maxMemberLines ? [...lines.slice(0, maxMemberLines), ` ... ${lines.length - maxMemberLines} more lines`] : lines;
    if (i > 0 && out.length + 1 + shown.length > maxLines) {
      out.push(`@@ ${items.length - i} more not shown: ${counts(items.slice(i))} @@`);
      break;
    }
    out.push(`@@ ${item.type[0].toUpperCase()}${item.type.slice(1)}: ${item.name} @@`, ...shown);
  }
  return out.join('\n') + (out.length ? '\n' : '');
}

module.exports = {parse, importPaths, diff, counts, render};

if (require.main === module) {
  const fs = require('node:fs');
  const [basePath, headPath, flag, max] = process.argv.slice(2);
  if (!basePath || !headPath || (flag && (flag !== '--max' || !(Number(max) > 0)))) {
    console.error('Usage: node scripts/api-diff.cjs <base.api.md> <head.api.md> [--max <lines>]');
    process.exit(2);
  }
  const items = diff(fs.readFileSync(basePath, 'utf8'), fs.readFileSync(headPath, 'utf8'));
  console.error(counts(items));
  process.stdout.write(render(items, flag ? Number(max) : Infinity));
}
