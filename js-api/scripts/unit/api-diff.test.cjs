const test = require('node:test');
const assert = require('node:assert/strict');
const {diff, counts, render} = require('../api-diff.cjs');

/** A report in API Extractor's layout from declarations; `dg` exports the names in `exported`. */
const report = (declarations, exported = ['Grid', 'IGridSettings', 'U2'], imports = 'import { Observable } from \'rxjs\';') => [
  '## API Report File for "datagrok-api"', '', '```ts', '',
  imports, '',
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

test('a rename is a removal and an addition, removal first', () => {
  const items = diff(BASE, report([GRID.replace('get rebuild', 'get revalidate'), SETTINGS, EFFECT]));
  assert.deepEqual(names(items), ['removed dg.Grid.rebuild', 'added dg.Grid.revalidate']);
});

test('a changed signature shows the old and the new line only', () => {
  const items = diff(BASE, report([GRID.replace('name: string;', 'name?: string;'), SETTINGS, EFFECT]));
  assert.deepEqual(names(items), ['changed dg.Grid.create (static)']);
  assert.deepEqual([items[0].minus, items[0].plus], [['        name: string;'], ['        name?: string;']]);
});

test('a removed declaration is reported once, a dropped export on its own', () => {
  assert.deepEqual(names(diff(BASE, report([GRID, EFFECT], ['Grid', 'U2']))), ['removed dg.IGridSettings']);
  assert.deepEqual(names(diff(BASE, report([GRID, SETTINGS, EFFECT], ['Grid', 'U2']))), ['removed dg.IGridSettings']);
  assert.deepEqual(names(diff(report([GRID, SETTINGS, EFFECT], ['Grid', 'U2']), BASE)), ['added dg.IGridSettings']);
});

test('an added overload is an addition, a removed one a removal, a changed one a change', () => {
  const overload = '// @public\nfunction effect(fn: () => void, scope: object): void;';
  const added = diff(BASE, report([GRID, SETTINGS, `${overload}\n\n${EFFECT}`]));
  assert.deepEqual(names(added), ['added dg.U2.rawEffect']);
  assert.deepEqual([added[0].minus, added[0].plus], [[], overload.split('\n')]);
  const removed = diff(report([GRID, SETTINGS, `${EFFECT}\n\n${overload}`]), BASE);
  assert.deepEqual(names(removed), ['removed dg.U2.rawEffect']);
  assert.deepEqual(removed[0].minus, overload.split('\n'));
  const changed = diff(report([GRID, SETTINGS, `${EFFECT}\n\n${overload}`]),
    report([GRID, SETTINGS, `${EFFECT}\n\n${overload.replace('object', 'Element')}`]));
  assert.deepEqual(names(changed), ['changed dg.U2.rawEffect']);
  assert.deepEqual([changed[0].minus, changed[0].plus], [[overload.split('\n')[1]], [overload.split('\n')[1].replace('object', 'Element')]]);
});

test('a constructor added to a class that had the implicit one is a change', () => {
  const items = diff(BASE, report([GRID.replace('    // (undocumented)\n', '    protected constructor();\n    // (undocumented)\n'), SETTINGS, EFFECT]));
  assert.deepEqual(names(items), ['changed dg.Grid.constructor']);
  assert.deepEqual(items[0].plus, ['    protected constructor();']);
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
