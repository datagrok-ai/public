/* TypeAhead: sync filtering with a custom row renderer, keyboard picking, selection/text
   coupling, and the async loading/error/retry states driven by hand-resolved promises.
   `userInput` (src/dg/inputs/user-input.ts) is not covered here — it imports datagrok-api, which does
   not load headless; it is exercised in the platform gallery instead. */

import {test} from './owned-test.js';
import {test as kitTest} from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {fire, flush, resetDom} from './dom-shim.js';
import {Scope, Combobox, RecordsInput, TextInput, button, on} from '../src/index.js';
import {u2test, mount as place, user} from '../src/testing/index.js';
import {TypeAhead} from '../src/components/inputs/typeahead.js';

const USERS = [
  {name: 'Ada Almeida', login: 'adaalmeida'},
  {name: 'Bruno Bauer', login: 'brunobauer'},
  {name: 'Chen Costa', login: 'chencosta'},
];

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

function mount(component) {
  document.body.append(component.root);
  return component;
}

function texts(root, selector) {
  return [...root.querySelectorAll(selector)].map((el) => el.textContent);
}

function userRow(user) {
  const row = document.createElement('div');
  row.className = 'test-user';
  row.textContent = `${user.name} <${user.login}>`;
  return row;
}

function users(options = {}) {
  return mount(new TypeAhead({
    source: USERS,
    itemText: (u) => u.name,
    render: userRow,
    placeholder: 'Assignee',
    ...options,
  }));
}

function type(input, value) {
  input.value = value;
  fire(input, 'input');
}

smoke('sync: filters by itemText and renders every option through the callback', async () => {
  const typeahead = users();
  const input = typeahead.root.querySelector('input');
  input.focus();
  fire(input, 'keydown', {key: 'ArrowDown'});
  await flush();

  const popup = document.body.querySelector('.u2-typeahead-popup');
  assert.equal(typeahead.isOpen.value, true);
  assert.equal(typeahead.machineState.value, 'open');
  assert.equal(input.getAttribute('aria-expanded'), 'true');
  assert.equal(popup.getAttribute('role'), 'listbox');
  assert.equal(popup.querySelectorAll('.u2-typeahead-option').length, 3);
  assert.deepEqual(texts(popup, '.u2-typeahead-option .test-user'),
    ['Ada Almeida <adaalmeida>', 'Bruno Bauer <brunobauer>', 'Chen Costa <chencosta>']);
  assert.equal(popup.querySelector('.u2-typeahead-option').getAttribute('role'), 'option');
  assert.equal(popup.classList.contains('u2-suggest-popup'), true, 'the shared skin class');
  assert.equal(popup.querySelector('.u2-suggest-option.u2-typeahead-option') != null, true);

  type(input, 'bau');
  await flush();
  assert.deepEqual(texts(popup, '.u2-typeahead-option .test-user'), ['Bruno Bauer <brunobauer>']);

  type(input, 'zzz');
  await flush();
  assert.equal(popup.querySelectorAll('.u2-typeahead-option').length, 0);
  assert.equal(popup.querySelector('.u2-typeahead-empty').textContent, 'No matches');
  assert.equal(popup.querySelector('.u2-suggest-empty.u2-typeahead-empty') != null, true);
  typeahead.dispose();
});

smoke('keyboard: ArrowDown/Enter picks the active option and fills the input', async () => {
  const typeahead = users();
  const input = typeahead.root.querySelector('input');
  input.focus();
  fire(input, 'keydown', {key: 'ArrowDown'});
  await flush();

  const popup = document.body.querySelector('.u2-typeahead-popup');
  fire(input, 'keydown', {key: 'ArrowDown'});
  fire(input, 'keydown', {key: 'ArrowDown'});
  const active = popup.querySelectorAll('.u2-typeahead-option')[1];
  assert.equal(active.getAttribute('aria-selected'), 'true');
  assert.equal(active.classList.contains('u2-typeahead-option-active'), true);
  assert.equal(active.classList.contains('u2-suggest-option-active'), true);
  assert.equal(input.getAttribute('aria-activedescendant'), active.id);

  fire(input, 'keydown', {key: 'ArrowUp'});
  fire(input, 'keydown', {key: 'Enter'});
  assert.equal(typeahead.selected.value, USERS[0]);
  assert.equal(typeahead.text.value, 'Ada Almeida');
  assert.equal(input.value, 'Ada Almeida');
  assert.equal(typeahead.isOpen.value, false);
  assert.equal(popup.isConnected, false);
  typeahead.dispose();
});

smoke('a dropdown takes a row named exactly or the one row left, never the highlighted first of several',
  async () => {
    const typeahead = users();
    typeahead.explicitEnter = true;
    const input = typeahead.root.querySelector('input');
    input.focus();
    type(input, 'a');
    await flush();
    fire(input, 'keydown', {key: 'Enter'});
    assert.equal(typeahead.selected.value, null, 'the highlighted first of several rows is not taken');
    type(input, 'chen');
    await flush();
    fire(input, 'keydown', {key: 'Enter'});
    assert.equal(typeahead.selected.value, USERS[2], 'the one row left is the one shown highlighted');
    type(input, 'bruno bauer');
    await flush();
    fire(input, 'keydown', {key: 'Enter'});
    assert.equal(typeahead.selected.value, USERS[1]);
    typeahead.dispose();
  });

smoke('a typed query highlights the first match, so plain Enter accepts it', async () => {
  const typeahead = users();
  const input = typeahead.root.querySelector('input');
  input.focus();
  type(input, 'bau');
  await flush();

  const popup = document.body.querySelector('.u2-typeahead-popup');
  const first = popup.querySelector('.u2-typeahead-option');
  assert.equal(first.classList.contains('u2-typeahead-option-active'), true);
  assert.equal(input.getAttribute('aria-activedescendant'), first.id);

  fire(input, 'keydown', {key: 'Enter'});
  assert.equal(typeahead.selected.value, USERS[1]);
  assert.equal(input.value, 'Bruno Bauer');

  fire(input, 'keydown', {key: 'ArrowDown'});
  await flush();
  type(input, '');
  await flush();
  assert.equal(document.body.querySelector('.u2-typeahead-option-active'), null,
    'an empty box offers everything and pre-selects nothing');
  typeahead.dispose();
});

smoke('pointerdown on a row picks it; typing afterwards drops the stale selection', async () => {
  const typeahead = users();
  const input = typeahead.root.querySelector('input');
  input.focus();
  fire(input, 'keydown', {key: 'ArrowDown'});
  await flush();

  const popup = document.body.querySelector('.u2-typeahead-popup');
  fire(popup.querySelectorAll('.u2-typeahead-option .test-user')[2], 'pointerdown');
  assert.equal(typeahead.selected.value, USERS[2]);
  assert.equal(input.value, 'Chen Costa');

  type(input, 'Chen Cost');
  await flush();
  assert.equal(typeahead.selected.value, null, 'an edited text never keeps the old object');
  assert.equal(typeahead.text.value, 'Chen Cost', 'clearing the selection leaves the typed text');
  typeahead.dispose();
});

smoke('programmatic selection writes the text; Esc closes, second Esc clears', async () => {
  const typeahead = users();
  const input = typeahead.root.querySelector('input');
  typeahead.selected.value = USERS[1];
  assert.equal(input.value, 'Bruno Bauer');
  assert.equal(typeahead.text.value, 'Bruno Bauer');

  input.focus();
  fire(input, 'keydown', {key: 'ArrowDown'});
  await flush();
  assert.equal(typeahead.isOpen.value, true);

  fire(input, 'keydown', {key: 'Escape'});
  assert.equal(typeahead.isOpen.value, false);
  assert.equal(typeahead.machineState.value, 'focused');
  assert.equal(typeahead.selected.value, USERS[1], 'the first Esc only closes');

  fire(input, 'keydown', {key: 'Escape'});
  assert.equal(typeahead.selected.value, null);
  assert.equal(typeahead.text.value, '');
  assert.equal(input.value, '');
  typeahead.dispose();
});

smoke('Tab closes and keeps the pick', async () => {
  const typeahead = users();
  const input = typeahead.root.querySelector('input');
  input.focus();
  fire(input, 'keydown', {key: 'ArrowDown'});
  await flush();
  fire(input, 'keydown', {key: 'ArrowDown'});
  fire(input, 'keydown', {key: 'Enter'});
  fire(input, 'keydown', {key: 'ArrowDown'});
  await flush();

  fire(input, 'keydown', {key: 'Tab'});
  assert.equal(typeahead.isOpen.value, false);
  assert.equal(typeahead.selected.value, USERS[0]);
  assert.equal(input.value, 'Ada Almeida');
  typeahead.dispose();
});

smoke('minChars: the popup hints until the query is long enough', async () => {
  let calls = 0;
  const typeahead = mount(new TypeAhead({
    source: (query) => {
      calls++;
      return Promise.resolve(USERS.filter((u) => u.name.toLowerCase().includes(query)));
    },
    itemText: (u) => u.name,
    minChars: 2,
    debounceMs: 0,
  }));
  const input = typeahead.root.querySelector('input');
  input.focus();
  type(input, 'a');
  await flush();

  const popup = document.body.querySelector('.u2-typeahead-popup');
  assert.equal(calls, 0, 'a short query never reaches the source');
  assert.equal(popup.querySelector('.u2-typeahead-hint').textContent, 'Type 2 or more characters');

  type(input, 'al');
  await flush();
  assert.equal(calls, 1);
  assert.deepEqual(texts(popup, '.u2-typeahead-option'), ['Ada Almeida']);

  type(input, 'a');
  await flush();
  assert.equal(popup.querySelectorAll('.u2-typeahead-option').length, 0, 'stale options are dropped');
  assert.equal(popup.querySelector('.u2-typeahead-hint').isConnected, true);
  typeahead.dispose();
});

smoke('async: debounced loading, error row, Retry, then a pick', async () => {
  const calls = [];
  const typeahead = mount(new TypeAhead({
    source: (query, abort) => {
      const call = {query, abort};
      const promise = new Promise((resolve, reject) => Object.assign(call, {resolve, reject}));
      calls.push(call);
      return promise;
    },
    itemText: (u) => u.name,
    render: userRow,
    debounceMs: 0,
  }));
  const input = typeahead.root.querySelector('input');
  input.focus();
  type(input, 'b');
  await flush();

  const popup = document.body.querySelector('.u2-typeahead-popup');
  assert.equal(calls.length, 1);
  assert.equal(popup.querySelector('.u2-typeahead-loading').textContent, 'Loading…');

  calls[0].reject(new Error('Directory unavailable'));
  await flush();
  assert.equal(popup.querySelector('.u2-typeahead-error').textContent, 'Directory unavailableRetry');

  fire(popup.querySelector('.u2-typeahead-retry'), 'pointerdown');
  await flush();
  assert.equal(calls.length, 2);
  assert.equal(calls[1].query, 'b');

  calls[1].resolve([USERS[1]]);
  await flush();
  assert.deepEqual(texts(popup, '.u2-typeahead-option .test-user'), ['Bruno Bauer <brunobauer>']);

  fire(input, 'keydown', {key: 'ArrowDown'});
  fire(input, 'keydown', {key: 'Enter'});
  assert.equal(typeahead.selected.value, USERS[1]);
  assert.equal(input.value, 'Bruno Bauer');
  typeahead.dispose();
});

smoke('dispose: closes the popup and releases the option scopes', async () => {
  const before = Scope.liveCount;
  const typeahead = users();
  const input = typeahead.root.querySelector('input');
  input.focus();
  fire(input, 'keydown', {key: 'ArrowDown'});
  await flush();

  const popup = document.body.querySelector('.u2-typeahead-popup');
  assert.ok(Scope.liveCount > before);
  typeahead.dispose();
  assert.equal(popup.isConnected, false);
  assert.equal(Scope.liveCount, before);

  fire(input, 'keydown', {key: 'ArrowDown'});
  await flush();
  assert.equal(document.body.querySelector('.u2-typeahead-popup'), null, 'listeners died with the scope');
});

const ASSAYS = [
  {column: 'IC50', group: 'Kinase panel'},
  {column: 'Solubility', group: 'ADME'},
  {column: 'Ki', group: 'Kinase panel'},
  {column: 'Clearance', group: 'ADME'},
  {column: 'Notes', group: null},
];

function assays(options = {}) {
  return mount(new TypeAhead({source: ASSAYS, itemText: (a) => a.column, groupOf: (a) => a.group,
    label: 'Find and add assays', ...options}));
}

const groupsOf = (popup) => [...popup.querySelectorAll('.u2-suggest-options > [role="group"]')].map((g) => ({
  name: document.getElementById(g.getAttribute('aria-labelledby')).textContent,
  count: g.querySelector('.u2-suggest-group-count').textContent,
  options: texts(g, '[role="option"]'),
}));

smoke('groupOf: a group per heading, named by it with its count, its items together in the order they first come',
  async () => {
    const typeahead = assays();
    const input = typeahead.root.querySelector('input');
    input.focus();
    fire(input, 'keydown', {key: 'ArrowDown'});
    await flush();

    const popup = document.body.querySelector('.u2-typeahead-popup');
    assert.equal(popup.getAttribute('role'), 'listbox');
    assert.deepEqual(groupsOf(popup), [{name: 'Kinase panel', count: '2', options: ['IC50', 'Ki']},
      {name: 'ADME', count: '2', options: ['Solubility', 'Clearance']}]);
    const list = popup.querySelector('.u2-suggest-options');
    assert.equal(list.lastElementChild.getAttribute('role'), 'option', 'an item of no heading sits in the listbox');
    assert.equal(list.lastElementChild.textContent, 'Notes');
    const group = list.querySelector('[role="group"]');
    const heading = group.querySelector('.u2-suggest-group-heading');
    assert.equal(heading.getAttribute('role'), 'presentation');
    assert.equal(heading.contains(document.getElementById(group.getAttribute('aria-labelledby'))), true);
    assert.equal(group.dataset.u2Item, undefined, 'a group is no item to automation');
    assert.deepEqual([...list.querySelectorAll('[data-u2-item]')].map((o) => o.dataset.u2Item),
      ['IC50', 'Ki', 'Solubility', 'Clearance', 'Notes']);
    typeahead.dispose();
  });

smoke('groupOf: the arrows pass over the headings; Enter picks the option the active descendant names', async () => {
  const typeahead = assays();
  const input = typeahead.root.querySelector('input');
  input.focus();
  fire(input, 'keydown', {key: 'ArrowDown'});
  await flush();
  for (let i = 0; i < 3; i++)
    fire(input, 'keydown', {key: 'ArrowDown'});
  const active = document.getElementById(input.getAttribute('aria-activedescendant'));
  assert.equal(active.getAttribute('role'), 'option');
  assert.equal(active.textContent, 'Solubility', 'the third option, past the ADME heading');
  assert.equal(active.getAttribute('aria-selected'), 'true');
  assert.equal(active.closest('[role="group"]').querySelector('.u2-suggest-group-name').textContent, 'ADME');
  fire(input, 'keydown', {key: 'Enter'});
  assert.equal(typeahead.selected.value, ASSAYS[1]);
  assert.equal(input.value, 'Solubility');
  typeahead.dispose();
});

smoke('groupOf: typing filters across the groups; a group left with no match goes, the counts follow', async () => {
  const typeahead = assays();
  const input = typeahead.root.querySelector('input');
  input.focus();
  type(input, 'i');
  await flush();
  const popup = document.body.querySelector('.u2-typeahead-popup');
  assert.deepEqual(groupsOf(popup), [{name: 'Kinase panel', count: '2', options: ['IC50', 'Ki']},
    {name: 'ADME', count: '1', options: ['Solubility']}]);
  assert.equal(document.getElementById(input.getAttribute('aria-activedescendant')).textContent, 'IC50',
    'the first match is highlighted, as without groups');
  type(input, 'k');
  await flush();
  assert.deepEqual(groupsOf(popup), [{name: 'Kinase panel', count: '1', options: ['Ki']}]);
  type(input, 'note');
  await flush();
  assert.deepEqual(groupsOf(popup), []);
  assert.deepEqual(texts(popup, '[role="option"]'), ['Notes']);
  type(input, 'zzz');
  await flush();
  assert.equal(popup.querySelectorAll('[role="group"], [role="option"]').length, 0);
  assert.equal(popup.querySelector('.u2-typeahead-empty').textContent, 'No matches');
  typeahead.dispose();
});

smoke('groupOf: a press on a heading picks nothing and keeps the popup open', async () => {
  const typeahead = assays();
  const input = typeahead.root.querySelector('input');
  input.focus();
  fire(input, 'keydown', {key: 'ArrowDown'});
  await flush();
  const heading = document.body.querySelector('.u2-suggest-group-heading');
  assert.equal(fire(heading.firstChild, 'pointerdown', {cancelable: true}), false, 'the box keeps the focus');
  assert.equal(typeahead.selected.value, null);
  assert.equal(typeahead.isOpen.value, true);
  fire(document.body.querySelectorAll('[role="option"]')[1].firstChild, 'pointerdown');
  assert.equal(typeahead.selected.value, ASSAYS[2], 'a press on an option inside a group picks it');
  typeahead.dispose();
});

smoke('without groupOf the options sit straight in the listbox, as before', async () => {
  const typeahead = users();
  const input = typeahead.root.querySelector('input');
  input.focus();
  fire(input, 'keydown', {key: 'ArrowDown'});
  await flush();
  const list = document.body.querySelector('.u2-typeahead-popup .u2-suggest-options');
  assert.equal(list.querySelectorAll('[role="group"], .u2-suggest-group-heading').length, 0);
  assert.deepEqual([...list.children].map((el) => el.getAttribute('role')), ['option', 'option', 'option']);
  typeahead.dispose();
});

smoke('groupOf over an async source: the answer\'s items are brought together under their headings', async () => {
  const typeahead = mount(new TypeAhead({source: async () => ASSAYS, itemText: (a) => a.column,
    groupOf: (a) => a.group, debounceMs: 0}));
  const input = typeahead.root.querySelector('input');
  input.focus();
  type(input, 'x');
  await flush();
  const popup = document.body.querySelector('.u2-typeahead-popup');
  assert.deepEqual(texts(popup, '[role="option"]'), ['IC50', 'Ki', 'Solubility', 'Clearance', 'Notes']);
  fire(input, 'keydown', {key: 'ArrowDown'});
  fire(input, 'keydown', {key: 'Enter'});
  assert.equal(typeahead.selected.value, ASSAYS[2], 'the second row shown, not the source\'s second item');
  typeahead.dispose();
});

smoke('keepQuery: each pick runs onPick with the item and leaves the query, the candidates and no selection',
  async () => {
    const picked = [];
    const changes = [];
    const typeahead = assays({keepQuery: true, onPick: (assay) => picked.push(assay.column)});
    typeahead.on('change', (x) => changes.push(x));
    const input = typeahead.root.querySelector('input');
    input.focus();
    type(input, 'i');
    await flush();
    fire(input, 'keydown', {key: 'Enter'});
    assert.deepEqual(picked, ['IC50']);
    assert.equal(input.value, 'i');
    assert.equal(typeahead.text.value, 'i');
    assert.equal(typeahead.selected.value, null);
    assert.equal(typeahead.isOpen.value, true, 'the candidates stay open for the next pick');
    fire(input, 'keydown', {key: 'ArrowDown'});
    fire(input, 'keydown', {key: 'Enter'});
    fire(document.body.querySelectorAll('[role="option"]')[2].firstChild, 'pointerdown');
    assert.deepEqual(picked, ['IC50', 'Ki', 'Solubility']);
    assert.equal(input.value, 'i');

    input.blur();
    await flush();
    assert.equal(input.value, 'i', 'a blur keeps the query');
    assert.equal(typeahead.isOpen.value, false);
    input.focus();
    fire(input, 'keydown', {key: 'Escape'});
    assert.equal(input.value, '', 'Escape on the closed popup clears it');
    assert.deepEqual(picked, ['IC50', 'Ki', 'Solubility'], 'clearing is no pick');
    assert.deepEqual(changes, [], 'selected never changed: one channel for a pick, onPick');
    typeahead.dispose();
  });

smoke('keepQuery over an async source: a pick asks again, so the source drops what was taken', async () => {
  const taken = new Set();
  const queries = [];
  const typeahead = mount(new TypeAhead({
    source: async (query) => {
      queries.push(query);
      return ASSAYS.filter((a) => !taken.has(a.column) && a.column.toLowerCase().includes(query));
    },
    itemText: (a) => a.column, groupOf: (a) => a.group, keepQuery: true, debounceMs: 0,
    onPick: (assay) => taken.add(assay.column)}));
  const input = typeahead.root.querySelector('input');
  input.focus();
  type(input, 'i');
  await flush();
  const popup = document.body.querySelector('.u2-typeahead-popup');
  fire(input, 'keydown', {key: 'Enter'});
  await flush();
  assert.deepEqual(queries, ['i', 'i']);
  assert.deepEqual(groupsOf(popup), [{name: 'ADME', count: '1', options: ['Solubility']},
    {name: 'Kinase panel', count: '1', options: ['Ki']}], 'the headings in the order the new answer brings them');
  assert.equal(input.value, 'i');
  typeahead.dispose();
});

// the recipe's assays editor: a line per pick. Leaving the box with the query kept makes the browser fire the box's
// DOM `change`, which bubbles to the root; it is no pick, and no `change` of the type-ahead's (the first recipe added
// lines from `on('change')`, and an empty one when OK was pressed)
kitTest('keepQuery: leaving the box after picks adds no line; on(\'change\') never hears the box\'s DOM change',
  u2test(() => {
    const lines = place(() => new RecordsInput({label: 'Assays', allowAdd: false, keyOf: (l) => l.columns[0],
      columns: [{name: 'label', input: (label, line) => new TextInput({inline: true,
        value: label ?? line.columns.join(' / ')})}]}));
    const finder = place(() => new TypeAhead({source: ASSAYS, itemText: (a) => a.column, groupOf: (a) => a.group,
      keepQuery: true, label: 'Find and add assays', onPick: (choice) => {
        lines.value = [...lines.records, {columns: [choice.column]}];
      }}));
    const changes = [];
    finder.on('change', (x) => changes.push(x));
    let native = 0;
    on(finder.root.querySelector('input'), 'change', () => native++);
    const ok = place(() => button('OK', () => {}));
    user.type(finder, 'i');
    user.pick(finder, 'Ki');
    user.pick(finder, 'IC50');
    user.click(ok);
    assert.equal(native, 1, 'leaving the box with "i" in it fired its DOM change');
    assert.deepEqual(lines.value.map((l) => l.columns), [['Ki'], ['IC50']], 'a line per pick, none for the leave');
    assert.deepEqual(changes, [], 'neither a pick (selected stays empty) nor the DOM change');
  }));

kitTest('on(\'change\') hears the changes of selected, by the user or by code, never the box\'s DOM change',
  u2test(() => {
    const changes = [];
    const finder = place(() => new TypeAhead({source: ASSAYS, itemText: (a) => a.column, label: 'Assay'}));
    finder.on('change', (x) => changes.push(x === null ? null : x.column ?? x.constructor.name));
    const ok = place(() => button('OK', () => {}));
    user.type(finder, 'sol');
    user.press(finder.root.querySelector('input'), 'Enter');
    user.click(ok);
    finder.selected.value = ASSAYS[0];
    user.type(finder, 'zz');
    user.click(ok);
    assert.deepEqual(changes, ['Solubility', 'IC50', null],
      'the pick, the write from code, the typing that dropped it; neither leave of the box (each fired a DOM change)');
  }));

kitTest('openOnFocus: a click into the box opens the candidates, and again once Escape or a pick closed them',
  u2test(() => {
    const finder = place(() => new TypeAhead({source: ASSAYS, itemText: (a) => a.column, label: 'Assay',
      openOnFocus: true}));
    const input = finder.root.querySelector('input');
    user.click(input);
    assert.equal(finder.isOpen.value, true, 'opened by the focus the click gave');
    user.press(input, 'Escape');
    assert.equal(finder.isOpen.value, false);
    user.click(input);
    assert.equal(finder.isOpen.value, true, 'a click into the focused box opens them again');
    user.pick(finder, 'Ki');
    assert.equal(finder.isOpen.value, false, 'a pick closes them');
    user.click(input);
    assert.equal(finder.isOpen.value, true);
    user.press(input, 'Escape');
    const plain = place(() => new TypeAhead({source: ASSAYS, itemText: (a) => a.column, label: 'Plain'}));
    user.click(plain.root.querySelector('input'));
    assert.equal(plain.isOpen.value, false, 'without openOnFocus a click opens nothing, as before');
  }));

kitTest('onPick: each of the user\'s picks, with the item; never a write to selected from code', u2test(() => {
  const picks = [];
  const plain = place(() => new TypeAhead({source: ASSAYS, itemText: (a) => a.column, label: 'Assay',
    onPick: (assay, typeAhead) => picks.push(`${assay.column}:${typeAhead.selected.peek()?.column}`)}));
  const adder = place(() => new TypeAhead({source: ASSAYS, itemText: (a) => a.column, keepQuery: true,
    label: 'Add assay', onPick: (assay, typeAhead) => picks.push(`${assay.column}:${typeAhead.selected.peek()}`)}));
  user.type(plain, 'sol');
  user.press(plain.root.querySelector('input'), 'Enter');
  plain.selected.value = ASSAYS[0];
  user.type(adder, 'n');
  user.pick(adder, 'Notes');
  user.press(adder.root.querySelector('input'), 'Enter');
  assert.deepEqual(picks, ['Solubility:Solubility', 'Notes:null', 'Clearance:null'],
    'the pick, selected already set; none for the code\'s write; keepQuery leaves selected empty, Enter takes the ' +
    'highlighted first match');
}));

/* The `EditableChoiceInput` exemption (plan WO-14.3): the platform's select-or-type hybrid keeps
   unmatched text AS the value (`editable_choice_input.dart:42-48`). Combobox must do the same,
   or the exemption would be wrong and it would need a `freeText` option. */
smoke('Combobox: typed text that matches nothing IS the value', async () => {
  const combobox = mount(new Combobox({items: ['acid', 'base']}));
  const input = combobox.root.querySelector('input');

  input.value = 'ester';
  fire(input, 'input');
  await flush();
  assert.equal(combobox.value, 'ester', 'free text is the value, no item needed');
  assert.equal(document.body.querySelector('.u2-combobox-empty').textContent, 'No matches');

  fire(input, 'keydown', {key: 'Enter'});
  assert.equal(combobox.value, 'ester', 'Enter with nothing highlighted leaves it alone');

  input.value = 'aci';
  fire(input, 'input');
  await flush();
  fire(input, 'keydown', {key: 'ArrowDown'});
  fire(input, 'keydown', {key: 'Enter'});
  assert.equal(combobox.value, 'acid', 'and picking an item still commits the item');
  combobox.dispose();
});

test('the list is framed as the platform\'s popups and u2\'s menus, its rows on whole pixels; the text inset is a field\'s', () => {
  const read = (name) => readFileSync(new URL(`../css/${name}`, import.meta.url), 'utf8');
  const inputs = read('inputs.css');
  const popup = inputs.slice(inputs.indexOf('.u2-suggest-popup {'), inputs.indexOf('}', inputs.indexOf('.u2-suggest-popup {')));
  assert.match(popup, /border: none;\s*border-radius: 0;\s*box-shadow: 0 0 2px var\(--dg-steel-5\);/);
  assert.match(read('menu.css'), /\.u2-menu \{[^}]*border-radius: 0;\s*box-shadow: 0 0 2px var\(--dg-steel-5\);/, 'the menu\'s frame');
  assert.match(popup, /line-height: 16px;/);
  assert.match(inputs, /\.u2-suggest-option \{\s*padding: var\(--dg-space-s\);/,
    '4 + 16 + 4: a 24px row, its text 4px in, under the field\'s');
  assert.match(read('typeahead.css'), /\.u2-typeahead-input \{[^}]*padding: 0 var\(--dg-space-s\);/);
  assert.match(inputs, /\.u2-suggest-group-heading \{[^}]*padding: var\(--dg-space-s\) var\(--dg-space-s\) var\(--dg-space-xs\);/,
    'a group\'s heading on the same edge');
  for (const rows of ['.u2-suggest-hint {', '.u2-suggest-footer {']) {
    const at = inputs.indexOf(rows);
    assert.match(inputs.slice(at, inputs.indexOf('}', at)), /padding: var\(--dg-space-xs\) var\(--dg-space-s\);/, rows);
  }
});
