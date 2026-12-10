/* TextInput variants: the password eye and the auto-resizing field. */

import {test, testOwner} from './owned-test.js';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {fire, flush, resetDom} from './dom-shim.js';
import {layout} from './layout.mjs';
import {Scope, TextInput, signal, batch} from '../src/index.js';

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

function field(input) {
  return input.root.querySelector('input');
}

smoke('password: masked by default, the eye toggles the field both ways', async () => {
  const input = mount(new TextInput({label: 'Password', password: true, value: 'hunter2'}));
  const eye = input.root.querySelector('.u2-input-eye');
  const glyph = eye.querySelector('.u2-icon');
  assert.equal(field(input).type, 'password');
  assert.equal(eye.getAttribute('aria-label'), 'Show password');
  assert.equal(glyph.classList.contains('fa-eye'), true);

  fire(eye, 'click');
  assert.equal(field(input).type, 'text');
  assert.equal(eye.getAttribute('aria-label'), 'Hide password');
  assert.equal(glyph.classList.contains('fa-eye-slash'), true);
  assert.equal(glyph.classList.contains('fa-eye'), false);

  fire(eye, 'click');
  assert.equal(field(input).type, 'password');
  assert.equal(glyph.classList.contains('fa-eye'), true);

  field(input).value = 'hunter3';
  fire(field(input), 'input');
  assert.equal(input.value, 'hunter3', 'the value binding is the plain one');
  input.dispose();
});

smoke('autoResize: the width follows the measured text between minWidth and maxWidth', async () => {
  const input = mount(new TextInput({label: 'Name', autoResize: true, placeholder: 'Compound'}));
  const measure = input.root.querySelector('.u2-input-measure');
  assert.equal(measure.textContent, 'Compound', 'an empty field is measured by its placeholder');
  assert.equal(field(input).style.width, '100px', 'never below minWidth');

  layout(measure, {offsetWidth: 150});
  input.value = 'Acetylsalicylic acid';
  assert.equal(measure.textContent, 'Acetylsalicylic acid');
  assert.equal(field(input).style.width, '160px', 'text width plus the caret allowance');

  layout(measure, {offsetWidth: 600});
  input.value = 'N-(4-hydroxyphenyl)acetamide, analytical standard, 99%';
  assert.equal(field(input).style.width, '300px', 'never above maxWidth');

  const custom = mount(new TextInput({label: 'Name', autoResize: true, minWidth: 40, maxWidth: 60}));
  layout(custom.root.querySelector('.u2-input-measure'), {offsetWidth: 200});
  custom.value = 'long';
  assert.equal(custom.root.querySelector('input').style.width, '60px');
  custom.dispose();
  input.dispose();
});

smoke('the plain and search variants are untouched by the new options', async () => {
  const plain = mount(new TextInput({label: 'Name', value: 'Aspirin'}));
  assert.equal(plain.root.querySelector('.u2-input-editor').tagName, 'INPUT');
  assert.equal(plain.root.querySelector('.u2-input-measure'), null);
  assert.equal(plain.root.querySelector('.u2-input-eye'), null);
  plain.dispose();

  const search = mount(new TextInput({label: 'Filter', search: true, value: 'ac'}));
  const clear = search.root.querySelector('.u2-input-clear');
  assert.equal(clear.hidden, false);
  fire(clear, 'click');
  assert.equal(search.value, '');
  assert.equal(clear.hidden, true);
  search.dispose();
});

smoke('follow: shows the model value, never echoes it to onChanged, user commits still reach it', async () => {
  const name = signal('orders');
  const changes = [];
  const input = mount(new TextInput({label: 'Name', value: '', commitOn: 'change', onChanged: (v) => changes.push(v)}))
    .follow(() => name.value);
  assert.equal(field(input).value, 'orders');

  name.value = 'order_lines';
  batch(() => name.value = 'lines');
  assert.equal(field(input).value, 'lines');
  assert.deepEqual(changes, []);

  field(input).value = 'items';
  fire(field(input), 'change');
  assert.deepEqual(changes, ['items']);
  input.dispose();
});

smoke('follow: a re-read with an unchanged value leaves the field being typed in alone', async () => {
  const revision = signal(0);
  const input = mount(new TextInput({label: 'Name', value: '', commitOn: 'change'}))
    .follow(() => (revision.value, 'orders'));
  const editor = field(input);
  editor.value = 'ord';
  revision.value++;
  assert.equal(field(input), editor);
  assert.equal(editor.value, 'ord');
  assert.equal(input.value, 'orders');
  input.dispose();
});

smoke('tooltipText: u2 tooltip over the caption, the editor\'s description; none over the editor', async () => {
  const {Tooltip} = await import('../src/index.js');
  const input = mount(testOwner().build(() => new TextInput({label: 'Name', tooltipText: 'The compound\'s registered name'})));
  const caption = input.root.querySelector('.u2-input-label');
  assert.equal(input.root.title, '', 'no native title');
  assert.equal(field(input).getAttribute('aria-description'), 'The compound\'s registered name');
  fire(caption, 'pointerenter');
  await new Promise((r) => setTimeout(r, 400));
  assert.equal(Tooltip.root.textContent, 'The compound\'s registered name');
  fire(caption, 'pointerleave');
  input.tooltipText = '';
  assert.equal(field(input).hasAttribute('aria-description'), false);
  fire(caption, 'pointerenter');
  await new Promise((r) => setTimeout(r, 400));
  assert.equal(Tooltip.isVisible, false, 'an emptied tooltip shows nothing');
  fire(caption, 'pointerleave');

  const bare = mount(testOwner().build(() => new TextInput({tooltipText: 'Filter rows'})));
  fire(bare.root, 'pointerenter');
  await new Promise((r) => setTimeout(r, 400));
  assert.equal(Tooltip.root.textContent, 'Filter rows', 'no caption: the whole input carries it');
  fire(bare.root, 'pointerleave');
  input.dispose();
  bare.dispose();
});

test('focus anywhere in the box — the ⋮ on its rail too — underlines the whole field; an invalid one stays red', () => {
  const sheet = readFileSync(new URL('../css/inputs.css', import.meta.url), 'utf8');
  assert.match(sheet, /\.u2-input-box:focus-within > \.u2-input-editor:not\(\.u2-invalid\) \{\s*border-bottom-color: var\(--dg-focus\);/);
  assert.match(sheet, /\.u2-input-box:focus-within > \.u2-input-editor \+ \.u2-input-options \{\s*border-bottom: var\(--dg-input-border-focus\);/,
    'and the rail\'s');
});

test('a text area\'s first line is centred in the control height, as a one-line editor\'s text is: on its caption\'s line', () => {
  const sheet = readFileSync(new URL('../css/inputs.css', import.meta.url), 'utf8');
  assert.match(sheet,
    /^textarea\.u2-input-editor \{[^}]*padding: calc\(\(var\(--dg-control-height\) - var\(--dg-line-height\) \* 1em\) \/ 2\) var\(--dg-space-s\) var\(--dg-space-xs\);/m);
});
