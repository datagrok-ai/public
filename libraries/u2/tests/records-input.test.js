/* RecordsInput: an editable list of typed records — keyed rows of inline inputs under a header, add, remove
   and (orderable) move; the value is the records, a new array per edit; a failing cell names its row. */

import {test} from './owned-test.js';
import {test as kitTest} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {fire, flush, resetDom} from './dom-shim.js';
import {Scope, RecordsInput, TextInput, ChoiceInput, Form, Tooltip, confirmDialog} from '../src/index.js';
import {u2test, mount as place, byName, byItem, byPart, user} from '../src/testing/index.js';

function smoke(name, body) {
  test(name, async () => {
    const live = Scope.liveCount;
    try {
      await body();
    } finally {
      resetDom();
      await flush();
    }
    assert.equal(Scope.liveCount, live, 'live scopes back to baseline');
  });
}

const text = (value) => new TextInput({inline: true, value: value ?? '', required: true});
const fields = (options = {}) => new RecordsInput({
  label: 'Fields',
  columns: [{name: 'name', header: 'Name', input: text},
    {name: 'type', header: 'Type', width: '120px',
      input: (value) => new ChoiceInput({inline: true, items: ['String', 'Number'], value: value ?? 'String'})}],
  newItem: () => ({name: '', type: 'String'}),
  addText: 'Add field',
  ...options,
});

function mount(input) {
  document.body.append(input.root);
  return input;
}

const rows = (input) => [...input.root.querySelector('.u2-records-body').children];
const cell = (input, row, column) => rows(input)[row].querySelectorAll('.u2-records-cell')[column];

function type(el, value) {
  el.value = value;
  fire(el, 'input');
}

smoke('a row per record, an inline input per field, under a header that hides with no rows', () => {
  const input = mount(fields({value: [{name: 'Chemist', type: 'String'}, {name: 'Dose', type: 'Number'}]}));
  assert.equal(input.root.dataset.u2, 'records-input');
  assert.equal(rows(input).length, 2);
  assert.equal(cell(input, 1, 0).querySelector('input').value, 'Dose');
  assert.equal(cell(input, 1, 1).querySelector('select').value, 'Number');
  const head = input.root.querySelector('.u2-records-head');
  assert.deepEqual([...head.querySelectorAll('[role="columnheader"]')].map((h) => h.textContent), ['Name', 'Type']);
  assert.equal(head.hidden, false);
  input.value = [];
  assert.equal(rows(input).length, 0);
  assert.equal(head.hidden, true, 'no header over no rows');
  input.dispose();
});

smoke('typing in a cell rewrites that record — a new array, the other records as they were', () => {
  const first = {name: 'Chemist', type: 'String'};
  const second = {name: 'Dose', type: 'Number'};
  const input = mount(fields({value: [first, second]}));
  const kept = rows(input)[1];
  type(cell(input, 0, 0).querySelector('input'), 'Biologist');
  const value = input.value;
  assert.deepEqual(value, [{name: 'Biologist', type: 'String'}, second]);
  assert.ok(value[1] === second, 'an untouched record keeps its identity');
  assert.ok(value[0] !== first);
  assert.ok(rows(input)[1] === kept, 'an edit never rebuilds another row');
  input.dispose();
});

smoke('add appends a new record and focuses its first cell; remove takes a row out', async () => {
  const input = mount(fields({value: [{name: 'Chemist', type: 'String'}]}));
  const add = input.root.querySelector('[data-u2-part="add"]');
  assert.equal(add.textContent, 'Add field');
  fire(add, 'click');
  assert.equal(rows(input).length, 2);
  assert.deepEqual(input.value, [{name: 'Chemist', type: 'String'}, {name: '', type: 'String'}]);
  await flush();
  assert.ok(document.activeElement === cell(input, 1, 0).querySelector('input'), 'the new row\'s first cell');
  fire(rows(input)[0].querySelector('.u2-records-remove'), 'click');
  assert.deepEqual(input.value, [{name: '', type: 'String'}]);
  input.dispose();
});

smoke('the verdict names the row and the field; a whole-list rule goes through addValidator', () => {
  const input = mount(fields({value: [{name: 'Chemist', type: 'String'}, {name: '', type: 'String'}],
    rowName: (_, i) => `Field ${i + 1}`}));
  assert.equal(input.validity.value, 'Field 2: Name: Value can\'t be empty');
  assert.equal(input.getItems().list[1].invalid, true);
  type(cell(input, 1, 0).querySelector('input'), 'Chemist');
  assert.equal(input.validity.value, null);
  input.addValidator((records) => new Set(records.map((r) => r.name)).size < records.length ?
    'Names must be unique' : null);
  assert.equal(input.validity.value, 'Names must be unique');
  input.dispose();
});

smoke('one column: the verdict is the row\'s; required refuses an empty list', () => {
  const input = mount(new RecordsInput({label: 'Stages', required: true,
    columns: [{name: 'name', input: text}], value: [{name: ''}], rowName: (_, i) => `Stage ${i + 1}`}));
  assert.equal(input.validity.value, 'Stage 1: Value can\'t be empty');
  input.remove(0);
  assert.equal(input.validity.value, 'Value can\'t be empty');
  assert.equal(input.root.classList.contains('u2-input-required'), true);
  input.dispose();
});

smoke('orderable: a handle per row, move() and Alt+↑/↓ reorder the records, the rows kept', async () => {
  const input = mount(new RecordsInput({columns: [{name: 'name', input: text}], orderable: true,
    value: [{name: 'Design'}, {name: 'Synthesis'}, {name: 'Assay'}]}));
  assert.equal(rows(input)[0].querySelectorAll('[data-u2-part="handle"]').length, 1);
  const assay = rows(input)[2];
  input.move(2, 0);
  assert.deepEqual(input.value.map((r) => r.name), ['Assay', 'Design', 'Synthesis']);
  assert.ok(rows(input)[0] === assay, 'the row moved, not rebuilt');
  const editor = cell(input, 0, 0).querySelector('input');
  editor.focus();
  fire(editor, 'keydown', {key: 'ArrowDown', altKey: true});
  assert.deepEqual(input.value.map((r) => r.name), ['Design', 'Assay', 'Synthesis']);
  await flush();
  assert.ok(document.activeElement === editor, 'the moved row keeps the focus');
  input.dispose();
});

smoke('a value written from elsewhere reloads the rows; the items are keyed by the first field', () => {
  const input = mount(fields({value: [{name: 'Chemist', type: 'String'}]}));
  input.value = [{name: 'Target', type: 'String'}, {name: 'Dose', type: 'Number'}];
  assert.deepEqual(input.getItems().list.map((i) => i.key), ['Target', 'Dose']);
  assert.deepEqual(rows(input).map((r) => r.dataset.u2Item), ['Target', 'Dose'], 'the DOM keys are the items\' keys');
  type(cell(input, 1, 0).querySelector('input'), 'Volume');
  assert.equal(rows(input)[1].dataset.u2Item, 'Volume');
  assert.equal(input.getState().kind, 'records-input');
  assert.equal(input.getState().items.count, 2);
  input.reset([{name: 'Only', type: 'String'}]);
  assert.equal(rows(input).length, 1);
  input.dispose();
});

smoke('read-only: every cell refuses edits, rows added later too', () => {
  const input = mount(fields({value: [{name: 'Chemist', type: 'String'}], readOnly: true}));
  assert.equal(cell(input, 0, 0).querySelector('input').readOnly, true);
  input.add();
  assert.equal(cell(input, 1, 0).querySelector('input').readOnly, true);
  input.dispose();
});

smoke('in a form: the form goes by the records\' verdict', () => {
  const input = fields({value: [{name: '', type: 'String'}]});
  const form = new Form().add(input);
  mount(form);
  assert.match(form.validity.value, /Row 1: Name: Value can't be empty/);
  form.dispose();
  input.dispose();
});

const verdictOf = (input, row) => rows(input)[row].querySelector('[data-u2-part="row-error"]');

smoke('a failing cell says why on a line of its row, from under the cell; the list\'s own line keeps to the list\'s ' +
  'rules', () => {
  const input = mount(fields({orderable: true, value: [{name: 'Chemist', type: 'String'}, {name: 'Dose', type: 'Number'}]}));
  assert.equal(verdictOf(input, 1).hidden, true);
  const editor = cell(input, 1, 0).querySelector('input');
  type(editor, '');
  const verdict = verdictOf(input, 1);
  assert.equal(verdict.hidden, false);
  assert.equal(verdict.textContent, 'Value can\'t be empty', 'the cell\'s own words: the line is under its column');
  assert.equal(verdict.style.gridColumnStart, '2', 'from the Name column, past the handle');
  assert.equal(editor.title, 'Value can\'t be empty', 'and the cell\'s tooltip');
  assert.equal(verdictOf(input, 0).hidden, true, 'the other rows say nothing');
  assert.equal(input.error.value, 'Row 2: Name: Value can\'t be empty', 'what OK and a status line still read');
  assert.equal(input.root.classList.contains('u2-records-verdict-at-row'), true, 'not told again under the list');
  type(editor, 'Dose');
  assert.equal(verdict.hidden, true);
  input.addValidator((records) => records.length > 1 ? 'One field only' : null);
  assert.equal(input.error.value, 'One field only');
  assert.equal(input.root.classList.contains('u2-records-verdict-at-row'), false, 'a rule of the list is told under it');
  const sheet = readFileSync(new URL('../css/records-input.css', import.meta.url), 'utf8');
  assert.match(sheet, /\.u2-records-verdict-at-row > \.u2-input-error \{\s*display: none;/);
  assert.match(sheet, /\.u2-records-verdict \{\s*grid-column-end: -1;/);
  assert.match(sheet, /\.u2-records-verdict \{[^}]*line-height: 16px;/, 'a whole-pixel line: the rows under it stay on whole pixels');
  assert.match(sheet, /\.u2-records-body > \.u2-records-row \{\s*grid-template-rows: minmax\(var\(--dg-control-height\), auto\);/,
    'the cells\' line keeps its 28px over a verdict');
  input.dispose();
});

smoke('a form\'s validate shows every failing cell at its row, not only the list\'s line', () => {
  const input = fields({value: [{name: 'Chemist', type: 'String'}, {name: '', type: 'String'}]});
  const form = new Form().add(input);
  mount(form);
  assert.equal(verdictOf(input, 1).hidden, true, 'waits for the user');
  assert.equal(form.validate(), false);
  assert.equal(verdictOf(input, 1).hidden, false);
  assert.equal(verdictOf(input, 1).textContent, 'Value can\'t be empty');
  assert.equal(cell(input, 1, 0).querySelector('input').classList.contains('u2-invalid'), true, 'its underline red');
  form.dispose();
  input.dispose();
});

test('the headers start where their cells\' content does, past the editors\' text inset', () => {
  const sheet = readFileSync(new URL('../css/records-input.css', import.meta.url), 'utf8');
  assert.match(sheet, /\.u2-records-header \{\s*padding-left: var\(--dg-space-s\);/);
  const inputs = readFileSync(new URL('../css/inputs.css', import.meta.url), 'utf8');
  assert.match(inputs, /\.u2-input-editor \{[^}]*padding: 0 var\(--dg-space-s\);/, 'a text editor\'s inset');
  assert.match(inputs, /\.u2-input-box > \.u2-input-editor\.u2-input-bool \{[^}]*padding: 0 var\(--dg-space-s\);/,
    'where a check box sits');
});

test('a dragged row and the row it would go onto are tinted through their editors', () => {
  const sheet = readFileSync(new URL('../css/reorder.css', import.meta.url), 'utf8');
  assert.match(sheet, /:is\(\.u2-reorder-dragging, \.u2-reorder-onto\) \.u2-input-editor \{\s*background-color: transparent;/);
});

const ROW = 28;
const names = (input) => input.value.map((r) => r.name);
const handleOf = (row) => row.querySelector('[data-u2-part="handle"]');
const rect = (x, y, width, height) => ({x, y, left: x, top: y, width, height, right: x + width, bottom: y + height});

/** Each row's rect follows its place in the body, as a browser lays the rows out; its handle sits at its start. */
function lay(input) {
  const body = input.root.querySelector('.u2-records-body');
  for (const row of body.children) {
    row.getBoundingClientRect = () => rect(0, ROW * [...body.children].indexOf(row), 320, ROW);
    row.getClientRects = () => [row.getBoundingClientRect()];
    const handle = handleOf(row);
    if (handle !== null) {
      handle.getBoundingClientRect = () => rect(2, row.getBoundingClientRect().top + 6, 16, 16);
      handle.getClientRects = () => [handle.getBoundingClientRect()];
    }
  }
}

const GROUP_INTO_GROUP = 'A group does not go into a group';
const joined = (options = {}) => new RecordsInput({
  columns: [{name: 'name', input: text}],
  combine: (from, onto) => ({name: `${onto.name}+${from.name}`}),
  combineDisabled: (from, onto) => from.name.startsWith('Group') && onto.name.startsWith('Group') ?
    GROUP_INTO_GROUP : null,
  ...options,
});

kitTest('combine: a row let go over the middle of another becomes one row, the record combine answers, in its place',
  u2test(() => {
    const edits = [];
    const stages = place(() => joined({orderable: true, onInput: (v) => edits.push(v.map((r) => r.name)),
      value: [{name: 'Design'}, {name: 'Synthesis'}, {name: 'Assay'}]}));
    lay(stages);
    const [design, synthesis, assay] = rows(stages);
    user.drag(byPart(assay, 'handle'), design, {onto: true});
    assert.deepEqual(names(stages), ['Design+Assay', 'Synthesis']);
    assert.ok(rows(stages)[1] === synthesis, 'the rows around it are kept');
    assert.ok(!rows(stages).includes(design) && !assay.isConnected, 'the two rows became a new one');
    assert.deepEqual(edits, [['Design+Assay', 'Synthesis']], 'one edit, the user\'s');
    assert.equal(document.querySelector('.u2-reorder-onto'), null, 'no row is left marked');
  }));

kitTest('combine: a drag between two rows still moves the row, past a middle it went over', u2test(() => {
  const stages = place(() => joined({orderable: true,
    value: [{name: 'Design'}, {name: 'Synthesis'}, {name: 'Assay'}]}));
  lay(stages);
  const [design, , assay] = rows(stages);
  user.drag(byPart(design, 'handle'), assay);
  assert.deepEqual(names(stages), ['Synthesis', 'Assay', 'Design']);
  user.drag(byPart(design, 'handle'), rows(stages)[0]);
  assert.deepEqual(names(stages), ['Design', 'Synthesis', 'Assay']);
}));

const ASSAYS = ['TPSA', 'Mass and series', 'NIBR logD', 'Ki'];
const assayLines = (options = {}) => new RecordsInput({columns: [{name: 'name', input: text}], orderable: true,
  keyOf: (r) => r.name, value: ASSAYS.map((name) => ({name})), ...options});
const onScreen = (input) => rows(input).map((row) => row.dataset.u2Item);
const dragging = () => document.querySelectorAll('.u2-reorder-dragging').length;

// a row moved up the list is put back into the DOM, which ends its handle's pointer capture in a browser (and in
// user.drag): the drag must go on, and end, without it
kitTest('orderable: a drag up past several rows goes on after the row is moved, and commits what the screen shows',
  u2test(() => {
    const edits = [];
    const lines = place(() => assayLines({onInput: (v) => edits.push(v.map((r) => r.name))}));
    lay(lines);
    user.drag(byPart(byItem(lines, 'Ki'), 'handle'), byItem(lines, 'TPSA'));
    assert.deepEqual(onScreen(lines), ['Ki', 'TPSA', 'Mass and series', 'NIBR logD']);
    assert.deepEqual(names(lines), onScreen(lines), 'the value is what the screen shows');
    assert.equal(dragging(), 0, 'the drag ended');
    assert.deepEqual(edits, [['Ki', 'TPSA', 'Mass and series', 'NIBR logD']], 'committed once, as the user\'s');
    user.drag(byPart(byItem(lines, 'TPSA'), 'handle'), byItem(lines, 'NIBR logD'));
    assert.deepEqual(names(lines), ['Ki', 'Mass and series', 'NIBR logD', 'TPSA'], 'and down again');
    assert.equal(dragging(), 0);
  }));

kitTest('combine: a drop onto a row several places above or below joins them', u2test(() => {
  const lines = place(() => assayLines({combine: (from, onto) => ({name: `${onto.name}+${from.name}`})}));
  lay(lines);
  user.drag(byPart(byItem(lines, 'Ki'), 'handle'), byItem(lines, 'TPSA'), {onto: true});
  assert.deepEqual(names(lines), ['TPSA+Ki', 'Mass and series', 'NIBR logD']);
  assert.deepEqual(names(lines), onScreen(lines));
  assert.equal(dragging(), 0);
  lay(lines);
  user.drag(byPart(byItem(lines, 'TPSA+Ki'), 'handle'), byItem(lines, 'NIBR logD'), {onto: true});
  assert.deepEqual(names(lines), ['Mass and series', 'NIBR logD+TPSA+Ki']);
  assert.equal(dragging(), 0);
}));

kitTest('orderable: a press let go where the handle never heard it still ends the drag and keeps the moves',
  u2test(() => {
    const lines = place(() => assayLines());
    lay(lines);
    const ki = byItem(lines, 'Ki');
    fire(byPart(ki, 'handle'), 'pointerdown', {button: 0, buttons: 1, clientY: 98});
    fire(byItem(lines, 'TPSA'), 'pointermove', {buttons: 1, clientY: 3});
    assert.deepEqual(onScreen(lines), ['Ki', 'TPSA', 'Mass and series', 'NIBR logD'], 'a move over another row');
    assert.deepEqual(names(lines), ASSAYS, 'not committed while the button is held');
    fire(document.body, 'pointermove', {buttons: 0, clientY: 300});
    assert.equal(dragging(), 0, 'a move with no button held ends it: the release was outside the window');
    assert.deepEqual(names(lines), ['Ki', 'TPSA', 'Mass and series', 'NIBR logD']);
    fire(byPart(ki, 'handle'), 'pointerdown', {button: 0, buttons: 1, clientY: 14});
    fire(document.body, 'pointermove', {buttons: 1, clientY: 100});
    fire(document.body, 'pointercancel', {});
    assert.equal(dragging(), 0, 'a cancelled pointer ends it too');
    assert.deepEqual(names(lines), ['TPSA', 'Mass and series', 'NIBR logD', 'Ki']);
  }));

kitTest('combine: the row a drag would go onto is marked; a refused one is not, and says why', u2test(() => {
  const groups = place(() => joined({value: [{name: 'Group A'}, {name: 'IC50'}, {name: 'Group B'}]}));
  lay(groups);
  const [a, ic50, b] = rows(groups);
  const grip = byPart(b, 'handle');
  fire(grip, 'pointerdown', {button: 0, buttons: 1, clientY: 70});
  assert.equal(b.classList.contains('u2-reorder-dragging'), true);
  fire(grip, 'pointermove', {buttons: 1, clientY: 42});
  assert.equal(ic50.classList.contains('u2-reorder-onto'), true, 'over the middle of IC50');
  fire(grip, 'pointermove', {buttons: 1, clientY: 30});
  assert.equal(ic50.classList.contains('u2-reorder-onto'), false, 'between two rows is no target');
  fire(grip, 'pointermove', {buttons: 1, clientY: 14});
  assert.equal(a.classList.contains('u2-reorder-onto'), false, 'a group refuses a group');
  assert.equal(Tooltip.root.textContent, GROUP_INTO_GROUP);
  assert.match(a.getAttribute('aria-describedby') ?? '', /u2-tooltip/);
  fire(grip, 'pointerup', {clientY: 14});
  assert.equal(Tooltip.isVisible, false);
  assert.deepEqual(names(groups), ['Group A', 'IC50', 'Group B'], 'not orderable: a refused drop changes nothing');
  assert.equal(rows(groups).every((row) => handleOf(row) !== null), true, 'combine alone gives the rows handles');
}));

kitTest('combine: Alt+Shift+↑/↓ puts a row onto its neighbour, the focus going along; a refusal says why',
  u2test(async () => {
    const groups = place(() => joined({value: [{name: 'Group A'}, {name: 'IC50'}, {name: 'Group B'}]}));
    assert.equal(rows(groups)[0].getAttribute('aria-keyshortcuts'), 'Alt+Shift+ArrowUp Alt+Shift+ArrowDown');
    const ic50 = cell(groups, 1, 0).querySelector('input');
    ic50.focus();
    fire(ic50, 'keydown', {key: 'ArrowDown', altKey: true, shiftKey: true});
    assert.deepEqual(names(groups), ['Group A', 'Group B+IC50']);
    await flush();
    const combined = cell(groups, 1, 0).querySelector('input');
    assert.equal(document.activeElement, combined, 'the row they became has the focus');
    fire(combined, 'keydown', {key: 'ArrowUp', altKey: true, shiftKey: true});
    assert.deepEqual(names(groups), ['Group A', 'Group B+IC50'], 'refused');
    assert.equal(Tooltip.root.textContent, GROUP_INTO_GROUP);
    assert.match(combined.getAttribute('aria-describedby') ?? '', /u2-tooltip/, 'the reason describes the focused cell');
    fire(combined, 'keydown', {key: 'ArrowUp', altKey: true});
    assert.equal(Tooltip.isVisible, false, 'the next key takes the reason away');
    assert.deepEqual(names(groups), ['Group A', 'Group B+IC50'], 'not orderable: Alt+↑ moves nothing');
    fire(combined, 'keydown', {key: 'ArrowDown', altKey: true, shiftKey: true});
    assert.deepEqual(names(groups), ['Group A', 'Group B+IC50'], 'no row below');
    groups.add({name: 'Ki'});
    groups.readOnly = true;
    fire(cell(groups, 2, 0).querySelector('input'), 'keydown', {key: 'ArrowUp', altKey: true, shiftKey: true});
    assert.deepEqual(names(groups), ['Group A', 'Group B+IC50', 'Ki'], 'a read-only input takes no combining');
    await flush();
  }));

kitTest('combineRows(): from code as a drop does; false where refused or not offered', u2test(() => {
  const groups = place(() => joined({orderable: true,
    value: [{name: 'Group A'}, {name: 'IC50'}, {name: 'Group B'}, {name: 'Ki'}]}));
  assert.equal(rows(groups)[0].getAttribute('aria-keyshortcuts'),
    'Alt+ArrowUp Alt+ArrowDown Alt+Shift+ArrowUp Alt+Shift+ArrowDown');
  assert.equal(groups.combineRows(2, 0), false);
  assert.equal(groups.combineRows(1, 1), false);
  assert.equal(groups.combineRows(3, 0), true);
  assert.deepEqual(names(groups), ['Group A+Ki', 'IC50', 'Group B']);
  assert.equal(groups.combineRows(0, 2), false, 'Group A+Ki is a group too');
  assert.equal(groups.combineRows(1, 2), true);
  assert.deepEqual(names(groups), ['Group A+Ki', 'Group B+IC50']);
  const plain = place(() => new RecordsInput({columns: [{name: 'name', input: text}],
    value: [{name: 'A'}, {name: 'B'}]}));
  assert.equal(plain.combineRows(0, 1), false, 'no combine given');
  assert.deepEqual(names(plain), ['A', 'B']);
}));

smoke('without combine: no handle unless orderable, the keys an orderable row has named, Alt+Shift+↑/↓ moving as ' +
  'Alt+↑/↓ does', () => {
  const plain = mount(new RecordsInput({columns: [{name: 'name', input: text}], value: [{name: 'A'}, {name: 'B'}]}));
  assert.equal(handleOf(rows(plain)[0]), null);
  assert.equal(rows(plain)[0].hasAttribute('aria-keyshortcuts'), false, 'no keys, none named');
  plain.dispose();
  const input = mount(new RecordsInput({columns: [{name: 'name', input: text}], orderable: true,
    value: [{name: 'A'}, {name: 'B'}]}));
  assert.equal(rows(input)[0].getAttribute('aria-keyshortcuts'), 'Alt+ArrowUp Alt+ArrowDown');
  const editor = cell(input, 0, 0).querySelector('input');
  editor.focus();
  fire(editor, 'keydown', {key: 'ArrowDown', altKey: true, shiftKey: true});
  assert.deepEqual(input.value.map((r) => r.name), ['B', 'A']);
  input.dispose();
});

kitTest('remove(): the focus in the row goes to the same control of the row after, else the row before, else to ' +
  'the add link; a focus elsewhere stays', u2test(() => {
  const lines = place(() => fields({value: [{name: 'A', type: 'String'}, {name: 'B', type: 'Number'},
    {name: 'C', type: 'String'}, {name: 'D', type: 'String'}]}));
  const type = (row) => cell(lines, row, 1).querySelector('select');
  type(1).focus();
  lines.remove(1);
  assert.equal(document.activeElement, type(1), 'C\'s Type, now the second row');
  user.click(byName(rows(lines)[2], 'Remove'));
  assert.deepEqual(names(lines), ['A', 'C']);
  assert.equal(document.activeElement, rows(lines)[1].querySelector('.u2-records-remove'),
    'the last row gone: the remove button of the row before');
  const a = cell(lines, 0, 0).querySelector('input');
  a.focus();
  lines.remove(1);
  assert.equal(document.activeElement, a, 'a focus outside the row stays where it is');
  user.press(rows(lines)[0].querySelector('.u2-records-remove'), 'Enter');
  assert.deepEqual(names(lines), []);
  assert.equal(document.activeElement, byName(lines, 'Add field'), 'no row left: the add link');
}));

kitTest('confirmRemove: the remove button asks first; the row goes on a yes; remove() from code is not asked',
  u2test(() => {
    const asked = [];
    let answer = false;
    const stages = place(() => new RecordsInput({columns: [{name: 'name', input: text}],
      confirmRemove: (record, index) => {
        asked.push(`${record.name}@${index}`);
        return answer;
      },
      value: [{name: 'Design'}, {name: 'Assay'}, {name: 'Notes'}]}));
    user.click(byName(rows(stages)[1], 'Remove'));
    assert.deepEqual(names(stages), ['Design', 'Assay', 'Notes'], 'a no keeps the row');
    answer = true;
    user.click(byName(rows(stages)[1], 'Remove'));
    assert.deepEqual(names(stages), ['Design', 'Notes']);
    stages.remove(0);
    assert.deepEqual(names(stages), ['Notes']);
    assert.deepEqual(asked, ['Assay@1', 'Assay@1']);
  }));

kitTest('confirmRemove with confirmDialog: asked once while open, CANCEL keeps the row, the action removes it',
  u2test(async () => {
    const lines = place(() => new RecordsInput({columns: [{name: 'name', input: text}],
      confirmRemove: (line) => !line.name.includes('+') || confirmDialog({title: 'Remove line', name: 'remove-line',
        message: `Remove "${line.name}"?`, confirmText: 'Remove', destructive: true}),
      value: [{name: 'IC50+Ki'}, {name: 'Notes'}]}));
    const joinedRow = rows(lines)[0];
    user.click(byName(joinedRow, 'Remove'));
    user.press(byName(joinedRow, 'Remove'), 'Enter');
    assert.equal(document.querySelectorAll('[data-u2-name="remove-line"]').length, 1, 'one question at a time');
    user.click(byName(byName(document, 'remove-line'), 'Cancel'));
    await flush();
    assert.deepEqual(names(lines), ['IC50+Ki', 'Notes']);
    user.click(byName(joinedRow, 'Remove'));
    lines.move(0, 1);
    user.click(byName(byName(document, 'remove-line'), 'Remove'));
    await flush();
    assert.deepEqual(names(lines), ['Notes'], 'the row asked about goes, wherever it is now');
    user.click(byName(rows(lines)[0], 'Remove'));
    assert.deepEqual(names(lines), [], 'a row not worth asking about goes at once');
  }));

kitTest('confirmRemove: a hook that fails keeps the row and tells the input\'s owner; the next press asks again',
  u2test(async () => {
    const failures = [];
    let calls = 0;
    const stages = place(() => new RecordsInput({columns: [{name: 'name', input: text}],
      confirmRemove: () => ++calls === 1 ? Promise.reject(new Error('Lines unavailable')) : Promise.resolve(true),
      value: [{name: 'Design'}]}));
    stages.scope.onError = (e) => failures.push(e.message);
    user.click(byName(rows(stages)[0], 'Remove'));
    await flush();
    assert.deepEqual(failures, ['Lines unavailable']);
    assert.deepEqual(names(stages), ['Design']);
    user.click(byName(rows(stages)[0], 'Remove'));
    await flush();
    assert.deepEqual(names(stages), []);
  }));
