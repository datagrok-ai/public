const test = require('node:test');
const assert = require('node:assert/strict');
const {diff, counts, render} = require('../api-diff.cjs');

/** A report in API Extractor's layout from declarations; `dg` exports the names in `exported`. */
const report = (declarations, exported = ['Grid', 'IGridSettings', 'U2']) => [
  '## API Report File for "datagrok-api"', '', '```ts', '',
  'import { Observable } from \'rxjs\';', '',
  ...declarations.flatMap((d) => [d, '']),
  `declare namespace dg {\n    export {\n${exported.map((e) => `        ${e}`).join(',\n')}\n    }\n}`, '',
  'declare namespace U2 {\n    export {\n        effect as rawEffect\n    }\n}', '',
  '// (No @packageDocumentation comment for this package)', '', '```', '',
].join('\n');

const GRID = `// @public
class Grid extends Viewer {
    // (undocumented)
    get rebuild(): void;
    sort(columns: string[]): Grid;
    static create(table: {
        name: string;
    }): Grid;
}`;
const SETTINGS = `// @public (undocumented)
interface IGridSettings {
    maxFontSize: number;
    rowHeight: number;
}`;
const EFFECT = '// @public\nfunction effect(fn: () => void): void;';
const BASE = report([GRID, SETTINGS, EFFECT]);
const names = (items) => items.map((item) => `${item.type} ${item.name}`);

test('the same report has no difference', () => {
  assert.deepEqual(diff(BASE, BASE), []);
  assert.equal(render([]), '');
});

test('a removed member is named by its import path and shown in red', () => {
  const items = diff(BASE, report([GRID, SETTINGS.replace('    maxFontSize: number;\n', ''), EFFECT]));
  assert.equal(counts(items), '1 removed, 0 changed, 0 added');
  assert.equal(render(items), '@@ Removed: dg.IGridSettings.maxFontSize @@\n-    maxFontSize: number;\n');
});

test('a rename is a removal and an addition, removal first', () => {
  const items = diff(BASE, report([GRID.replace('get rebuild', 'get revalidate'), SETTINGS, EFFECT]));
  assert.deepEqual(names(items), ['removed dg.Grid.rebuild', 'added dg.Grid.revalidate']);
});

test('a changed signature shows the old and the new line only', () => {
  const items = diff(BASE, report([GRID.replace('name: string;', 'name?: string;'), SETTINGS, EFFECT]));
  assert.deepEqual(names(items), ['changed dg.Grid.create (static)']);
  assert.deepEqual([items[0].minus, items[0].plus], [['        name: string;'], ['        name?: string;']]);
});

test('a changed base class is a change of the declaration, not of its members', () => {
  assert.deepEqual(names(diff(BASE, report([GRID.replace('extends Viewer', 'extends Widget'), SETTINGS, EFFECT]))),
    ['changed dg.Grid']);
});

test('a deprecation is a change, a first doc comment is not', () => {
  assert.deepEqual(diff(BASE, report([GRID.replace('    // (undocumented)\n', ''), SETTINGS.replace(' (undocumented)', ''), EFFECT])), []);
  assert.deepEqual(names(diff(BASE, report([GRID, SETTINGS, EFFECT.replace('@public', '@public @deprecated')]))),
    ['changed dg.U2.rawEffect']);
});

test('a removed declaration is reported once, a dropped export on its own', () => {
  assert.deepEqual(names(diff(BASE, report([GRID, EFFECT], ['Grid', 'U2']))), ['removed dg.IGridSettings']);
  assert.deepEqual(names(diff(BASE, report([GRID, SETTINGS, EFFECT], ['Grid', 'U2']))), ['removed dg.IGridSettings']);
  assert.deepEqual(names(diff(report([GRID, SETTINGS, EFFECT], ['Grid', 'U2']), BASE)), ['added dg.IGridSettings']);
});

test('overloads are one member', () => {
  const overload = EFFECT + '\n\n// @public\nfunction effect(fn: () => void, scope: object): void;';
  const items = diff(report([GRID, SETTINGS, overload]), BASE);
  assert.deepEqual(names(items), ['changed dg.U2.rawEffect']);
  assert.deepEqual(items[0].minus, ['// @public', 'function effect(fn: () => void, scope: object): void;']);
});

test('a long difference is cut at whole members and says what is left', () => {
  const settings = (n) => `interface IGridSettings {\n${Array.from({length: n}, (_, i) => `    p${i}: number;`).join('\n')}\n}`;
  const items = diff(report([GRID, settings(1), EFFECT]), report([settings(41), EFFECT]));
  assert.equal(counts(items), '1 removed, 0 changed, 40 added');
  const text = render(items, 20, 5);
  assert.match(text, /^@@ Removed: dg\.Grid @@\n(-.*\n){5} \.\.\. 3 more lines\n/);
  assert.match(text, /\n@@ 34 more not shown: 0 removed, 0 changed, 34 added @@\n$/);
  assert.ok(text.split('\n').length <= 22);
});

test('a text that is not a report is an error', () => {
  assert.throws(() => diff('404: Not Found', BASE), /Not an API report/);
});
