/* Icon buttons and the button group on the node DOM shim: composition and icon side, the toggle
   signal round trip, radio vs multi vs action semantics, roving focus, auto-tooltips and enabling.
   Same contract as smoke.test.js — every test leaves the live-scope count where it found it. */

import {test as nodeTest} from 'node:test';
import {test} from './owned-test.js';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {fire, flush, resetDom} from './dom-shim.js';
import {signal, Scope, Control, SpecContext, renderSpec, registerAll, button, Tooltip} from '../src/index.js';
import {iconButton, buttonWithIcon, dropDownButton} from '../src/components/actions/buttons.js';
import {ButtonGroup} from '../src/components/actions/button-group.js';

registerAll();

function ui(name, body, run = test) {
  run(name, async () => {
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

/** A test with no owner around its body: what a button does with none, or a press made as a user's is. */
function unowned(name, body) {
  ui(name, body, nodeTest);
}

function cells(group) {
  return [...group.root.querySelectorAll('.u2-btn-group-item')];
}

function cell(group, id) {
  return group.root.querySelector(`[data-id="${id}"]`);
}

function tabStops(group) {
  return [...cells(group)].filter((el) => el.tabIndex === 0).map((el) => el.dataset.id);
}

ui('button: disabled with a reason — the reason is the tooltip; a signal drives it live', async () => {
  const c = new Control();
  const reason = signal('Only the author can delete');
  const [del, edit, plain] = c.build(() => [
    button('Delete', () => {}, {disabled: reason}),
    button('Edit', () => {}, {disabled: 'Only its owner edits it', tooltip: 'Edit the collection'}),
    button('Open', () => {}, {tooltip: 'Open it'}),
  ]);
  document.body.append(del, edit, plain);
  assert.equal(del.disabled, true);
  assert.equal(del.getAttribute('aria-description'), 'Only the author can delete', 'a screen reader says it on focus');
  fire(del, 'pointerenter');
  await new Promise((r) => setTimeout(r, 700));
  assert.equal(Tooltip.root.textContent, 'Only the author can delete');
  fire(del, 'pointerleave');
  reason.value = null;
  assert.equal(del.disabled, false);
  assert.equal(del.hasAttribute('aria-description'), false);
  assert.equal(edit.disabled, true);
  assert.equal(edit.getAttribute('aria-description'), 'Only its owner edits it', 'a literal reason is described too');
  assert.equal(plain.disabled, false);
  c.dispose();
});

ui('button: disabled is aria-disabled, never native — it keeps its tab stop and a press does nothing', async () => {
  const c = new Control();
  const pressed = [];
  const heard = [];
  const reason = signal('Pick a file first');
  const save = c.build(() => button('Save', () => pressed.push('save'), {disabled: reason}));
  const host = document.createElement('div');
  host.addEventListener('click', () => heard.push('host'));
  host.append(save);
  document.body.append(host);
  assert.equal(save.getAttribute('aria-disabled'), 'true');
  assert.equal(save.hasAttribute('disabled'), false);
  save.click();
  assert.deepEqual([pressed, heard], [[], []], 'neither the button nor what it bubbles to hears the press');
  save.disabled = false;
  assert.equal(save.hasAttribute('aria-disabled'), false, '`disabled` writes the ARIA state');
  save.click();
  assert.deepEqual(pressed, ['save']);
  save.disabled = true;
  assert.equal(save.disabled, true, 'and reads it');
  save.setAttribute('disabled', '');
  save.disabled = false;
  assert.equal(save.disabled, true, 'a native disabled — a disabled input sets one inside it — still reads as disabled');
  c.dispose();
});

ui('buttonWithIcon: icon then label, primary skin, and iconRight flips the order', () => {
  const clicks = [];
  const el = buttonWithIcon('Save', 'save', () => clicks.push('save'));
  assert.equal(el.classList.contains('u2-btn'), true);
  assert.equal(el.dataset.u2, 'button');
  assert.equal(el.children.length, 2);
  assert.equal(el.children[0].dataset.u2, 'icon');
  assert.equal(el.children[0].classList.contains('fa-save'), true);
  assert.equal(el.children[1].className, 'u2-btn-label');
  assert.equal(el.textContent, 'Save');
  fire(el, 'click');
  assert.deepEqual(clicks, ['save']);

  const primary = buttonWithIcon('Add', 'plus', () => {}, {primary: true});
  assert.equal(primary.classList.contains('u2-btn-primary'), true);

  const right = buttonWithIcon('Next', 'arrow-right', () => {}, {iconRight: true});
  assert.equal(right.children[0].className, 'u2-btn-label');
  assert.equal(right.children[1].dataset.u2, 'icon');
});

unowned('buttonWithIcon and iconButton: a tooltip without an owner falls back to title', () => {
  const el = buttonWithIcon('Delete', 'trash-alt', () => {}, {tooltip: 'Delete the selected rows'});
  assert.equal(el.title, 'Delete the selected rows');

  const square = iconButton('pencil', () => {}, {tooltip: 'Edit'});
  assert.equal(square.title, 'Edit');
  assert.equal(square.getAttribute('aria-label'), 'Edit', 'the tooltip names an icon-only button');
});

ui('iconButton: icon-only square button that fires its click', () => {
  const clicks = [];
  const el = iconButton('sync', () => clicks.push('refresh'), {variant: 'solid'});
  assert.equal(el.dataset.u2, 'icon-button');
  assert.equal(el.classList.contains('u2-icon-btn'), true);
  assert.equal(el.children.length, 1, 'no label — the icon is the whole button');
  assert.equal(el.children[0].classList.contains('fas'), true, 'the variant reaches the icon');
  fire(el, 'click');
  fire(el, 'click');
  assert.deepEqual(clicks, ['refresh', 'refresh']);
});

ui('iconButton: the toggle signal drives aria-pressed, and the button drives the signal', () => {
  const starred = signal(false);
  const clicks = [];
  const owner = Control.build(() => iconButton('star', () => clicks.push('star'), {toggle: starred}));
  const el = owner.root;
  assert.equal(el.getAttribute('aria-pressed'), 'false');

  fire(el, 'click');
  assert.equal(starred.value, true);
  assert.equal(el.getAttribute('aria-pressed'), 'true');
  assert.equal(el.classList.contains('u2-icon-btn-pressed'), true);
  assert.deepEqual(clicks, ['star'], 'onClick fires alongside the toggle');

  fire(el, 'click');
  assert.equal(starred.value, false);
  assert.equal(el.getAttribute('aria-pressed'), 'false');

  starred.value = true;
  assert.equal(el.getAttribute('aria-pressed'), 'true', 'a programmatic write shows up too');

  owner.dispose();
  starred.value = false;
  assert.equal(el.getAttribute('aria-pressed'), 'true', 'the effect died with its owner');
});

unowned('iconButton: a toggling button needs an ambient owner', () => {
  assert.throws(() => iconButton('star', () => {}, {toggle: signal(false)}), /needs an owner/);
});

ui('ButtonGroup single: radio semantics — selects, never deselects, one tab stop', () => {
  const group = new ButtonGroup({items: [
    {id: 'left', text: 'Left', icon: 'align-left'},
    {id: 'center', text: 'Center', icon: 'align-center'},
    {id: 'right', text: 'Right', icon: 'align-right'},
  ], toggle: 'single'});
  assert.equal(group.root.dataset.u2, 'button-group');
  assert.equal(group.root.getAttribute('role'), 'radiogroup');
  assert.equal(cells(group).length, 3);
  assert.equal(cell(group, 'left').getAttribute('role'), 'radio');
  assert.equal(cell(group, 'left').getAttribute('aria-checked'), 'false');
  assert.deepEqual(group.selected.value, []);
  assert.deepEqual(tabStops(group), ['left'], 'a single tab stop');

  fire(cell(group, 'center'), 'click');
  assert.deepEqual(group.selected.value, ['center']);
  assert.equal(cell(group, 'center').getAttribute('aria-checked'), 'true');
  assert.equal(cell(group, 'center').classList.contains('u2-btn-group-selected'), true);

  fire(cell(group, 'center'), 'click');
  assert.deepEqual(group.selected.value, ['center'], 'clicking the active cell keeps it selected');

  fire(cell(group, 'right'), 'click');
  assert.deepEqual(group.selected.value, ['right']);
  assert.equal(cell(group, 'center').getAttribute('aria-checked'), 'false');
  group.dispose();
});

ui('ButtonGroup: ←/→ rove the single tab stop and move focus', () => {
  const group = new ButtonGroup({items: [
    {id: 'a', text: 'A'}, {id: 'b', text: 'B'}, {id: 'c', text: 'C'},
  ], toggle: 'single'});
  document.body.append(group.root);

  fire(group.root, 'keydown', {key: 'ArrowRight'});
  assert.deepEqual(tabStops(group), ['b']);
  assert.equal(document.activeElement, cell(group, 'b'));

  fire(group.root, 'keydown', {key: 'ArrowRight'});
  fire(group.root, 'keydown', {key: 'ArrowRight'});
  assert.deepEqual(tabStops(group), ['a'], 'the roving wraps around');

  fire(group.root, 'keydown', {key: 'ArrowLeft'});
  assert.deepEqual(tabStops(group), ['c']);
  assert.equal(cell(group, 'c').getAttribute('aria-checked'), 'false', 'roving alone selects nothing');

  cell(group, 'b').focus();
  assert.deepEqual(tabStops(group), ['b'], 'focus from outside syncs the roving index');
  group.dispose();
});

ui('ButtonGroup multi: independent toggles, aria-pressed, fresh arrays on every write', () => {
  const group = new ButtonGroup({items: [
    {id: 'grid', text: 'Grid'}, {id: 'cards', text: 'Cards'}, {id: 'chart', text: 'Chart'},
  ], toggle: 'multi'});
  assert.equal(group.root.getAttribute('role'), 'group');
  assert.equal(cell(group, 'grid').hasAttribute('role'), false, 'multi stays plain buttons');
  assert.equal(cell(group, 'grid').getAttribute('aria-pressed'), 'false');

  const empty = group.selected.value;
  fire(cell(group, 'grid'), 'click');
  const one = group.selected.value;
  fire(cell(group, 'chart'), 'click');
  const two = group.selected.value;
  assert.deepEqual(one, ['grid']);
  assert.deepEqual(two, ['grid', 'chart']);
  assert.notEqual(one, empty, 'a write never mutates the previous array');
  assert.notEqual(two, one);
  assert.deepEqual(empty, [], 'the first array is still empty');
  assert.equal(cell(group, 'chart').getAttribute('aria-pressed'), 'true');

  fire(cell(group, 'grid'), 'click');
  assert.deepEqual(group.selected.value, ['chart'], 'a second click toggles it back off');
  assert.equal(cell(group, 'grid').getAttribute('aria-pressed'), 'false');
  group.dispose();
});

ui('ButtonGroup none: fires onClick and selects nothing', () => {
  const fired = [];
  const group = new ButtonGroup({items: [
    {id: 'add', text: 'Add row', icon: 'plus', onClick: () => fired.push('add')},
    {id: 'copy', text: 'Copy', icon: 'copy', onClick: () => fired.push('copy')},
  ]});
  fire(cell(group, 'add'), 'click');
  fire(cell(group, 'add'), 'click');
  fire(cell(group, 'copy'), 'click');
  assert.deepEqual(fired, ['add', 'add', 'copy']);
  assert.deepEqual(group.selected.value, []);
  assert.equal(cell(group, 'add').hasAttribute('aria-pressed'), false);
  assert.equal(cell(group, 'add').classList.contains('u2-btn-group-selected'), false);
  group.dispose();
});

ui('ButtonGroup iconOnly: labels become the tooltip and the accessible name', () => {
  const group = new ButtonGroup({items: [
    {id: 'add', text: 'Add row', icon: 'plus'},
    {id: 'delete', text: 'Delete', icon: 'trash-alt', tooltip: 'Delete the selected rows'},
  ], iconOnly: true});
  assert.equal(group.root.classList.contains('u2-btn-group-icons'), true);
  assert.equal(cell(group, 'add').querySelector('.u2-btn-group-label'), null, 'no visible label');
  assert.equal(cell(group, 'add').textContent, '');
  assert.equal(cell(group, 'add').getAttribute('aria-label'), 'Add row');
  assert.equal(cell(group, 'delete').getAttribute('aria-label'), 'Delete the selected rows',
    'an explicit tooltip wins over the label');
  assert.equal(cell(group, 'add').children[0].classList.contains('fa-plus'), true);
  group.dispose();

  const labelled = new ButtonGroup({items: [{id: 'add', text: 'Add row', icon: 'plus'}]});
  assert.equal(cell(labelled, 'add').querySelector('.u2-btn-group-label').textContent, 'Add row');
  assert.equal(cell(labelled, 'add').hasAttribute('aria-label'), false, 'a visible label is the name');
  labelled.dispose();
});

ui('ButtonGroup: densities are class-driven; a disabled cell is aria-disabled, reachable and inert', () => {
  for (const density of ['form', 'toolbar', 'ribbon']) {
    const group = new ButtonGroup({items: [{id: 'a', text: 'A'}], density});
    assert.equal(group.root.classList.contains(`u2-btn-group-${density}`), true);
    group.dispose();
  }

  const clicked = [];
  const group = new ButtonGroup({items: [
    {id: 'run', text: 'Run'},
    {id: 'stop', text: 'Stop', disabled: 'Nothing is running', onClick: () => clicked.push('stop')},
    {id: 'reset', text: 'Reset'},
  ], toggle: 'single', density: 'toolbar'});
  const stop = cell(group, 'stop');
  assert.equal(stop.disabled, true);
  assert.equal(stop.getAttribute('aria-disabled'), 'true');
  assert.equal(stop.hasAttribute('disabled'), false, 'never the native attribute: it keeps its tab stop');

  document.body.append(group.root);
  fire(group.root, 'keydown', {key: 'ArrowRight'});
  assert.deepEqual(tabStops(group), ['stop'], 'the roving focus reaches a disabled cell, whose tooltip says why');
  stop.click();
  assert.deepEqual(clicked, [], 'a press on it does nothing');
  assert.deepEqual(group.selected.value, [], 'and selects nothing');

  group.setDisabled('stop', null);
  assert.equal(stop.disabled, false);
  assert.equal(stop.hasAttribute('aria-disabled'), false);
  stop.click();
  assert.deepEqual(clicked, ['stop']);

  group.setDisabled('run', 'Already running');
  assert.equal(cell(group, 'run').disabled, true);
  assert.equal(cell(group, 'run').getAttribute('aria-description'), 'Already running');
  group.dispose();
});

ui('ButtonGroup: dispose releases the selection effect and the click listeners', () => {
  const fired = [];
  const group = new ButtonGroup({items: [
    {id: 'a', text: 'A', onClick: () => fired.push('a')},
  ], toggle: 'multi'});
  const el = cell(group, 'a');
  group.dispose();

  fire(el, 'click');
  assert.deepEqual(fired, [], 'the click listener died with the group');
  group.selected.value = ['a'];
  assert.equal(el.getAttribute('aria-pressed'), 'false', 'the selection effect died with the group');
});

function mount(el) {
  document.body.append(el);
  return el;
}

function menuPanel() {
  return document.body.querySelector('.u2-menu');
}

function menuLabels() {
  return [...menuPanel().querySelectorAll('.u2-menu-label')].map((el) => el.textContent);
}

function items() {
  return [...menuPanel().querySelectorAll('.u2-menu-item')];
}

unowned('dropDownButton: click opens the menu, an item closes it, and it reopens', async () => {
  const fired = [];
  const el = mount(dropDownButton('Export', (m) => m
    .item('CSV', () => fired.push('CSV'))
    .item('JSON', () => fired.push('JSON'))
    .separator()
    .group('More')
    .item('Deep', () => fired.push('Deep'))
    .endGroup()));
  assert.equal(el.dataset.u2, 'dropdown-button');
  assert.equal(el.classList.contains('u2-btn'), true);
  assert.equal(el.children[0].className, 'u2-btn-label');
  assert.equal(el.children[1].classList.contains('u2-dropdown-chevron'), true);
  assert.equal(el.children[1].classList.contains('fa-chevron-down'), true);
  assert.equal(el.getAttribute('aria-haspopup'), 'menu');
  assert.equal(el.getAttribute('aria-expanded'), 'false');

  fire(el, 'click');
  assert.equal(el.getAttribute('aria-expanded'), 'true');
  assert.deepEqual(menuLabels(), ['CSV', 'JSON', 'More']);

  fire(items()[0], 'click');
  assert.deepEqual(fired, ['CSV']);
  assert.equal(el.getAttribute('aria-expanded'), 'false');
  assert.equal(menuPanel(), null);

  fire(el, 'click');
  assert.equal(el.getAttribute('aria-expanded'), 'true');
  fire(items()[1], 'click');
  assert.deepEqual(fired, ['CSV', 'JSON'], 'the reopened menu is live too');
  await flush();
});

unowned('dropDownButton: clicking the open button closes the menu instead of reopening it', async () => {
  const el = mount(dropDownButton('Export', (m) => m.item('CSV', () => {})));
  fire(el, 'click');
  const opened = menuPanel();
  fire(el, 'click');
  assert.equal(opened.isConnected, false);
  assert.equal(menuPanel(), null);
  assert.equal(el.getAttribute('aria-expanded'), 'false');

  fire(el, 'click');
  assert.notEqual(menuPanel(), null, 'a third click opens it again');
  fire(el, 'click');
  await flush();
});

unowned('dropDownButton split: the main part fires its action, only the arrow opens the menu', async () => {
  const fired = [];
  const el = mount(dropDownButton('Run', (m) => m.item('Run with parameters', () => fired.push('params')),
    {icon: 'play', primary: true, split: () => fired.push('run')}));
  assert.equal(el.dataset.u2, 'dropdown-button');
  assert.equal(el.classList.contains('u2-dropdown-split'), true);
  const [main, arrow] = el.children;
  assert.equal(main.classList.contains('u2-btn-primary'), true);
  assert.equal(arrow.classList.contains('u2-btn-primary'), true, 'primary skins the whole control');
  assert.equal(main.hasAttribute('aria-haspopup'), false);
  assert.equal(arrow.getAttribute('aria-haspopup'), 'menu');
  assert.equal(arrow.getAttribute('aria-label'), 'More');
  assert.equal(main.children[0].classList.contains('fa-play'), true);
  assert.equal(arrow.children[0].classList.contains('u2-dropdown-chevron'), true);

  fire(main, 'click');
  assert.deepEqual(fired, ['run']);
  assert.equal(menuPanel(), null, 'the main part never opens the menu');
  assert.equal(arrow.getAttribute('aria-expanded'), 'false');

  fire(arrow, 'click');
  assert.equal(arrow.getAttribute('aria-expanded'), 'true');
  fire(items()[0], 'click');
  assert.deepEqual(fired, ['run', 'params']);
  assert.equal(arrow.getAttribute('aria-expanded'), 'false');
  await flush();
});

unowned('dropDownButton: ArrowDown opens the menu, from the button and from either split segment', async () => {
  const plain = mount(dropDownButton('View', (m) => m.item('Grid', () => {})));
  fire(plain, 'keydown', {key: 'ArrowDown'});
  assert.equal(plain.getAttribute('aria-expanded'), 'true');
  fire(document, 'keydown', {key: 'Escape'});
  assert.equal(plain.getAttribute('aria-expanded'), 'false');

  const el = mount(dropDownButton('Run', (m) => m.item('Run with parameters', () => {}), {split: () => {}}));
  const [main, arrow] = el.children;
  fire(main, 'keydown', {key: 'ArrowDown'});
  assert.equal(arrow.getAttribute('aria-expanded'), 'true', 'ArrowDown anywhere in the control opens');
  fire(document, 'keydown', {key: 'Escape'});
  assert.equal(arrow.getAttribute('aria-expanded'), 'false');
  await flush();
});

unowned('dropDownButton: the menu is rebuilt on every open, so checked state is never stale', async () => {
  const wrap = signal(false);
  const el = mount(dropDownButton('Options', (m) => m
    .item('Word wrap', () => wrap.value = !wrap.peek(), {check: wrap.peek()})));
  fire(el, 'click');
  assert.equal(items()[0].getAttribute('aria-checked'), 'false');
  fire(items()[0], 'click');
  assert.equal(wrap.value, true);

  fire(el, 'click');
  assert.equal(items()[0].getAttribute('aria-checked'), 'true', 'the second open reads the new value');
  fire(el, 'click');
  await flush();
});

ui('dropDownButton: disposing the owner closes the menu and releases the listeners', async () => {
  const fired = [];
  const owner = Control.build(() =>
    dropDownButton('Export', (m) => m.item('CSV', () => fired.push('CSV'))));
  const el = mount(owner.root);
  fire(el, 'click');
  assert.equal(el.getAttribute('aria-expanded'), 'true');

  owner.dispose();
  assert.equal(el.getAttribute('aria-expanded'), 'false', 'disposal closes the open menu');
  assert.equal(menuPanel(), null);

  fire(el, 'keydown', {key: 'ArrowDown'});
  fire(el, 'click');
  assert.equal(menuPanel(), null, 'both listeners died with the owner');
  assert.deepEqual(fired, []);
  await flush();
});

ui('a control whose root is a button is named by its own text, as the spec-built u2-button is', () => {
  const instance = renderSpec({$schema: 'dg-ui/1', root: {tag: 'u2-button', name: 'save', props: {text: 'Save'}}},
    new SpecContext());
  const control = Control.forElement(instance.root.querySelector('button'));
  assert.equal(control.getState().label, 'Save');
  const div = document.createElement('div');
  div.setAttribute('role', 'button');
  div.textContent = ' Open  file ';
  const custom = new Control(div);
  assert.equal(custom.getState().label, 'Open file');
  custom.dispose();
  instance.dispose();
});

unowned('button: with no owner, the reason and the tooltip fall back to the title, and nothing is held', () => {
  const live = Scope.liveCount;
  const del = button('Delete', () => {}, {disabled: 'Only the author can delete'});
  const open = button('Open', () => {}, {tooltip: 'Open it'});
  assert.equal(del.disabled, true);
  assert.equal(del.title, 'Only the author can delete');
  assert.equal(open.title, 'Open it');
  assert.equal(Scope.liveCount, live);
});

ui('tooltip: role tooltip, and the anchor is described by it only while it shows (keeping its own ids)', async () => {
  const c = new Control();
  const el = c.build(() => button('Delete', () => {}, {tooltip: 'Delete the selected rows'}));
  el.setAttribute('aria-describedby', 'own-hint');
  document.body.append(el);
  fire(el, 'pointerenter');
  await new Promise((r) => setTimeout(r, 400));
  assert.equal(Tooltip.root.getAttribute('role'), 'tooltip');
  assert.equal(el.getAttribute('aria-describedby'), 'own-hint u2-tooltip');
  fire(el, 'pointerleave');
  assert.equal(el.getAttribute('aria-describedby'), 'own-hint', 'the link goes with the tooltip');
  c.dispose();
});

ui('iconButton, buttonWithIcon: disabled with a reason, as button() takes it; without one, as before', async () => {
  const c = new Control();
  const reason = signal('Run the plan first');
  const [save, remove, plain] = c.build(() => [
    buttonWithIcon('Save', 'save', () => {}, {disabled: reason, tooltip: 'Save the plan'}),
    iconButton('times', () => {}, {disabled: 'Kept by the template', tooltip: 'Remove'}),
    iconButton('list', () => {}, {tooltip: 'Choose'}),
  ]);
  document.body.append(save, remove, plain);
  assert.equal(save.disabled, true);
  assert.equal(remove.disabled, true);
  assert.equal(plain.disabled, false);
  assert.equal(remove.getAttribute('aria-label'), 'Remove', 'an icon-only button keeps its accessible name');
  assert.equal(plain.getAttribute('aria-label'), 'Choose');
  fire(save, 'pointerenter');
  await new Promise((r) => setTimeout(r, 700));
  assert.equal(Tooltip.root.textContent, 'Run the plan first', 'the reason is the tooltip while disabled');
  fire(save, 'pointerleave');
  reason.value = null;
  assert.equal(save.disabled, false);
  c.dispose();
});

ui('iconButton: a tooltip signal is the hover text and the accessible name, both live, disabled or not', async () => {
  const c = new Control();
  const tip = signal('Group by. Current: None');
  const [group, off] = c.build(() => [iconButton('layer-group', () => {}, {tooltip: tip}),
    iconButton('eye', () => {}, {tooltip: tip, disabled: 'Loading…'})]);
  document.body.append(group, off);
  assert.equal(group.getAttribute('aria-label'), 'Group by. Current: None');
  tip.value = 'Group by. Current: Status';
  assert.equal(group.getAttribute('aria-label'), 'Group by. Current: Status', 'the name follows');
  assert.equal(off.getAttribute('aria-label'), 'Group by. Current: Status');
  const delay = Tooltip.delay;
  Tooltip.delay = 0;
  try {
    fire(group, 'pointerenter');
    assert.equal(Tooltip.root.textContent, 'Group by. Current: Status');
    fire(group, 'pointerleave');
  }
  finally {
    Tooltip.delay = delay;
  }
  c.dispose();
});

ui('iconButton: a click answering an object that throws on any property it lacks (a DG.Row) reports nothing', async () => {
  const reported = [];
  const c = new Control();
  c.scope.onError = (e) => reported.push(e.message);
  const row = new Proxy({}, {get: (_, name) => { throw new Error(`No such column: ${String(name)}`); }});
  const el = c.build(() => iconButton('plus', () => row, {tooltip: 'Add new row'}));
  fire(el, 'click');
  await flush();
  assert.deepEqual(reported, []);
  c.dispose();
});

ui('iconButton: the click\'s promise reaches the owner, a rejection reported there', async () => {
  const reported = [];
  const c = new Control();
  c.scope.onError = (e) => reported.push(e.message);
  const el = c.build(() => iconButton('sync', async () => { throw new Error('Offline'); }, {tooltip: 'Refresh'}));
  fire(el, 'click');
  await flush();
  assert.deepEqual(reported, ['Offline']);
  c.dispose();
});

test('one focus ring under keyboard focus: an icon button, a check box and a radio take the text buttons\' own', () => {
  const read = (name) => readFileSync(new URL(`../css/${name}`, import.meta.url), 'utf8');
  const ring = /\{\s*outline: var\(--dg-focus-ring\);\s*outline-offset: 1px;/;
  assert.match(read('elements.css'), new RegExp(/\.u2-btn:focus-visible /.source + ring.source));
  assert.doesNotMatch(read('buttons.css'), /\.u2-icon-btn:focus-visible/, 'an icon button is a .u2-btn: no ring of its own');
  assert.match(read('inputs.css'), new RegExp(/\.u2-input-checkbox:focus-visible /.source + ring.source));
  assert.match(read('radio.css'), new RegExp(/\.u2-input-radio:focus-visible /.source + ring.source));
});
