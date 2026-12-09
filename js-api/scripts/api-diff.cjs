#!/usr/bin/env node
'use strict';
// Classifies the difference between two API reports (API Extractor's `*.api.md`, written by
// api-report.cjs) into removed, changed and added API members. No dependencies.
//
//   node scripts/api-diff.cjs <base.api.md> <head.api.md> [--max <lines>]
//
// A report is a list of declarations separated by blank lines. A class, interface, enum or
// namespace is compared member by member, anything else as a whole. A rename is a removal plus an
// addition: nothing here guesses that two names are the same member. Overloads share a name: an
// added overload is an addition, a removed one a removal.
//
// Known limits:
// - A declaration no entry point exports (API Extractor's "forgotten export", named without an
//   import path) is reported when it changes, not when it comes or goes: that shows through the
//   members that use it.
// - `declare global` augmentations are not in the report, and neither are the versions of the
//   packages whose types the API uses (rxjs, dayjs, wu, TypeScript): a lockfile bump is not reported.
// - A local alias that shadows an exported name (`type Project = any`) makes API Extractor rename
//   one of them `Project_2`; the suffix can move when unrelated declarations change.

// A modifier is followed by a name: in `readonly readonly = 1` the second one is the name
const MODIFIER = /^(?:export|declare|default|abstract|public|protected|static|readonly|override|async|get|set|function|const|let|var|class|interface|type|enum|namespace)\s+(?=[\w$#["'*])/;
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
  // An undocumented namespace `const // (undocumented)\n    X = 1;` is one line, as a documented one is
  const text = code[1].replace(/^([ \t]*(?:export )?(?:const|let|var)) \/\/ \(undocumented\)\n[ \t]*/gm, '$1 ');
  return text.split(/\n\s*\n/).map((chunk) => chunk.split('\n')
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
 * Declarations that share a name (overloads, a class merged with an interface) are one entry;
 * `head` and each member are lists of units, one per declaration of the name, each a list of lines.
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
      decl.head.push(lines);
      continue;
    }
    decl.head.push(lines.slice(0, first + 1));
    const body = lines.slice(first + 1, -1);
    if (body[0]?.trim() === 'export {') {
      decl.exports ??= new Map();
      for (const line of body.slice(1, -1)) {
        const [local, exported = local] = line.trim().replace(/,$/, '').split(' as ');
        decl.exports.set(exported, local);
        add(decl.members, exported, [[`    export { ${local === exported ? local : `${local} as ${exported}`} }`]]);
      }
    } else {
      for (const [key, text] of members(body))
        add(decl.members, key, [text]);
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

/** The units of `a` that `b` does not have, each as often as `a` has it more. */
function without(a, b) {
  const left = b.map((unit) => unit.join('\n'));
  return a.filter((unit) => {
    const i = left.indexOf(unit.join('\n'));
    return i < 0 || !left.splice(i, 1);
  });
}

/** [{type: 'removed' | 'changed' | 'added', name, minus, plus}], removed first, then changed, then added. */
function diff(baseReport, headReport) {
  const base = parse(baseReport);
  const head = parse(headReport);
  const basePaths = importPaths(base);
  const headPaths = importPaths(head);
  const items = [];
  /** Compares the units of a name: an overload that only one side has is a removal or an addition. */
  const compare = (name, minus, plus) => {
    if (!plus)
      return items.push({type: 'removed', name, minus: minus.flat(), plus: []});
    if (!minus)
      return items.push({type: 'added', name, minus: [], plus: plus.flat()});
    if (minus.flat().join('\n') === plus.flat().join('\n'))
      return;
    const gone = without(minus, plus);
    const fresh = without(plus, minus);
    if (!gone.length && fresh.length)
      items.push({type: 'added', name, minus: [], plus: fresh.flat()});
    else if (gone.length && !fresh.length)
      items.push({type: 'removed', name, minus: gone.flat(), plus: []});
    else if (gone.length) // a changed overload
      items.push({type: 'changed', name, ...changedLines(gone.flat(), fresh.flat())});
    else // the same overloads in another order
      items.push({type: 'changed', name, ...changedLines(minus.flat(), plus.flat())});
  };
  for (const name of new Set([...base.keys(), ...head.keys()])) {
    const b = base.get(name);
    const h = head.get(name);
    const path = (h ? headPaths : basePaths).get(name) ?? name;
    if (!b || !h) {
      // Not importable on either side: shows through the members that use it
      if (basePaths.has(name) || headPaths.has(name))
        compare(path, b && [b.text], h && [h.text]);
      continue;
    }
    compare(path, b.head, h.head);
    for (const key of new Set([...b.members.keys(), ...h.members.keys()])) {
      // A declaration that is gone or new is reported once, not once more per entry point that
      // exports it. A re-export of another package's symbol (`wu_3 as wu`) is on neither side.
      const local = (b.exports?.get(key) ?? h.exports?.get(key));
      if (local && base.has(local) !== head.has(local))
        continue;
      const [minus, plus] = [b.members.get(key), h.members.get(key)];
      // A class without a constructor has the implicit `constructor()`: adding one changes it
      if (key === 'constructor' && (!minus || !plus))
        items.push({type: 'changed', name: `${path}.${key}`, minus: minus?.flat() ?? [], plus: plus?.flat() ?? []});
      else
        compare(`${path}.${key}`, minus, plus);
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

/**
 * A unified-diff-like text: a `@@` line per member, then its `-` and `+` lines. A member longer
 * than maxMemberLines is cut there; the text is cut at maxLines before a member that does not fit.
 */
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

module.exports = {signature, parse, importPaths, diff, counts, render};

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
