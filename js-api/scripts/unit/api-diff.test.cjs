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
  const swapped = diff(report([GRID, SETTINGS, `${EFFECT}\n\n${overload}`]), report([GRID, SETTINGS, `${overload}\n\n${EFFECT}`]));
  assert.deepEqual(names(swapped), ['changed dg.U2.rawEffect']);
  assert.equal(swapped[0].plus[0], overload.split('\n')[1]);
  const grid = GRID.replace('    sort(', '    sort(column: string): Grid;\n    sort(');
  assert.deepEqual(names(diff(BASE, report([grid, SETTINGS, EFFECT]))), ['added dg.Grid.sort']);
});

test('adding or removing a re-export of another package is reported', () => {
  const nodeApi = 'declare namespace node_api {\n    export {\n        effect,\n        wu_3 as wu\n    }\n}';
  const withWu = report([GRID, SETTINGS, EFFECT, nodeApi], ['Grid', 'IGridSettings', 'U2', 'node_api']);
  const without = withWu.replace(',\n        wu_3 as wu', '');
  assert.deepEqual(names(diff(withWu, without)), ['removed dg.node_api.wu']);
  assert.deepEqual(names(diff(without, withWu)), ['added dg.node_api.wu']);
});

test('an undocumented namespace const is one member, and its first doc comment is no change', () => {
  const ns = (...consts) => `// @public\nnamespace Test {\n${consts.join('\n')}\n    function f(): void;\n}`;
  const a = '    const // (undocumented)\n    A = 1;';
  const b = '    const // (undocumented)\n    NEW_CONST = 5;';
  const exported = ['Grid', 'IGridSettings', 'U2', 'Test'];
  const items = diff(report([ns(a)], exported), report([ns(a, b)], exported));
  assert.equal(counts(items), '0 removed, 0 changed, 1 added');
  assert.deepEqual([items[0].name, items[0].plus], ['dg.Test.NEW_CONST', ['    const NEW_CONST = 5;']]);
  assert.deepEqual(diff(report([ns(a)], exported), report([ns('    const A = 1;')], exported)), []);
});

test('a declaration that no entry point exports is reported when it changes, not when it comes or goes', () => {
  const storage = '// @public\nclass UserSettingsStorage {\n    flush(): Promise<void>;\n}';
  const settings = '// @public\nconst userSettings: UserSettingsStorage;';
  const exported = ['Grid', 'IGridSettings', 'U2', 'userSettings'];
  const before = report([GRID, SETTINGS, EFFECT, settings, storage], exported);
  assert.deepEqual(names(diff(before, BASE)), ['removed dg.userSettings']);
  assert.deepEqual(names(diff(before, before.replace('flush()', 'flush(force: boolean)'))), ['changed UserSettingsStorage.flush']);
});

test('a constructor added to a class that had the implicit one is a change', () => {
  const items = diff(BASE, report([GRID.replace('    // (undocumented)\n', '    protected constructor();\n    // (undocumented)\n'), SETTINGS, EFFECT]));
  assert.deepEqual(names(items), ['changed dg.Grid.constructor']);
  assert.deepEqual(items[0].plus, ['    protected constructor();']);
});

test('a member named like a modifier is named by itself', () => {
  const grid = (member) => GRID.replace('    sort(', `    ${member}\n    sort(`);
  assert.deepEqual(names(diff(report([grid('static readonly readonly = 1;'), SETTINGS, EFFECT]),
    report([grid('static readonly readonly = 2;'), SETTINGS, EFFECT]))), ['changed dg.Grid.readonly (static)']);
  assert.deepEqual(names(diff(BASE, report([grid('get get(): number;'), SETTINGS, EFFECT]))), ['added dg.Grid.get']);
});

test('a doc comment belongs to the member after it', () => {
  const items = diff(BASE, report([GRID.replace('    sort(', '    // @deprecated\n    sort('), SETTINGS, EFFECT]));
  assert.deepEqual(names(items), ['changed dg.Grid.sort']);
  assert.deepEqual([items[0].minus, items[0].plus], [[], ['    // @deprecated']]);
});

test('a line at member depth that closes a type or goes on with a union belongs to the member before', () => {
  assert.deepEqual(names(diff(BASE, report([GRID.replace('    }): Grid;', '    }): Viewer;'), SETTINGS, EFFECT]))),
    ['changed dg.Grid.create (static)']);
  const union = (t) => SETTINGS.replace('    rowHeight: number;', `    rowHeight: number\n    | ${t};`);
  assert.deepEqual(names(diff(report([GRID, union('string'), EFFECT]), report([GRID, union('null'), EFFECT]))),
    ['changed dg.IGridSettings.rowHeight']);
});

test('imports are not API', () => {
  assert.deepEqual(diff(BASE, report([GRID, SETTINGS, EFFECT], undefined, 'import { Observable, Subject } from \'rxjs\';')), []);
});

test('removals come first, then changes, then additions, each by name', () => {
  const head = report([GRID.replace('    sort(', '    z(): void;\n    a(): void;\n    sort(').replace('get rebuild(): void', 'get rebuild(): number'),
    SETTINGS.replace('    rowHeight: number;\n', '').replace('    maxFontSize: number;\n', ''), EFFECT]);
  assert.deepEqual(names(diff(BASE, head)), ['removed dg.IGridSettings.maxFontSize', 'removed dg.IGridSettings.rowHeight',
    'changed dg.Grid.rebuild', 'added dg.Grid.a', 'added dg.Grid.z']);
});

test('a declaration that several entry points export is named by dg, ui, grok, datagrok first, then by name', () => {
  const roots = (...names) => names.map((n) => `declare namespace ${n} {\n    export {\n        Grid\n    }\n}`);
  const named = (...ns) => names(diff(report([SETTINGS, EFFECT, ...roots(...ns)], ['U2']),
    report([GRID, SETTINGS, EFFECT, ...roots(...ns)], ['U2'])));
  assert.deepEqual(named('zeta', 'datagrok', 'grok'), ['added grok.Grid']);
  assert.deepEqual(named('zeta', 'datagrok'), ['added datagrok.Grid']);
  assert.deepEqual(named('zeta', 'alpha'), ['added alpha.Grid']);
});

test('a call signature is a member named ()', () => {
  const call = (t) => SETTINGS.replace('    rowHeight', `    (row: number): ${t};\n    rowHeight`);
  assert.deepEqual(names(diff(report([GRID, call('string'), EFFECT]), report([GRID, call('number'), EFFECT]))),
    ['changed dg.IGridSettings.()']);
});

test('a first member longer than the whole limit is still shown', () => {
  const items = [{type: 'added', name: 'dg.x', minus: [], plus: ['a', 'b']}];
  assert.equal(render(items, 1), '@@ Added: dg.x @@\n+a\n+b\n');
});

test('a member of exactly the limit is not cut', () => {
  const items = [{type: 'added', name: 'dg.x', minus: [], plus: ['a', 'b']}];
  assert.equal(render(items, Infinity, 2), '@@ Added: dg.x @@\n+a\n+b\n');
  assert.equal(render(items, Infinity, 1), '@@ Added: dg.x @@\n+a\n ... 1 more lines\n');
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

test('[test] the Report job dies before its upload', () => assert.fail('on purpose'));
