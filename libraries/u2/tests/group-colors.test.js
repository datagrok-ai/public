import {test} from 'node:test';
import assert from 'node:assert/strict';
import {register} from 'node:module';

register('./dg-stub.mjs', import.meta.url);
const DG = await import('datagrok-api/dg');
const {CONTROL_COLOR, MUTED_COLOR, groupHue, groupSlots, slotsAfter, groupColors, colorGroups, copyColors} =
  await import('../src/dg/viewers/group-colors.js');

const [BLUE, ORANGE, GREEN] = ['#1f77b4', '#ff7f0e', '#2ca02c'];

test('groupHue skips the palette\'s greys and wraps', () => {
  assert.deepEqual([0, 1, 2, 3].map(groupHue), [BLUE, ORANGE, GREEN, BLUE]);
});

test('groupColors: control slate, muted grey, treated hues by name whatever the order', () => {
  const groups = ['Placebo', 'High Dose', 'Low Dose', 'Screen Failure'];
  const options = {controls: ['Placebo'], muted: ['Screen Failure']};
  const colors = groupColors(groups, options);
  assert.equal(colors['Placebo'], CONTROL_COLOR);
  assert.equal(colors['Screen Failure'], MUTED_COLOR);
  assert.deepEqual([colors['High Dose'], colors['Low Dose']], [BLUE, ORANGE]);
  assert.deepEqual(groupColors([...groups].reverse(), options), colors);
  assert.deepEqual(Object.keys(colors), groups, 'the map keeps the order given');
});

test('groupColors: the user\'s own colours and kept places win', () => {
  const colors = groupColors(['A', 'B', 'C'], {own: {B: '#123456'}, slots: {C: 0}});
  assert.deepEqual(colors, {A: ORANGE, B: '#123456', C: BLUE});
});

test('groupSlots: a kept place stays, a place given twice goes to the first, the rest fill the gaps by name', () => {
  assert.deepEqual(groupSlots(['b', 'a', 'c'], {c: 1}), {c: 1, a: 0, b: 2});
  assert.deepEqual(groupSlots(['x', 'y'], {x: 0, y: 0}), {x: 0, y: 1});
});

test('groupSlots: places read back from storage that are no place are ignored', () => {
  assert.deepEqual(groupSlots(['a', 'b', 'c', 'd'], {a: -1, b: 1.5, c: NaN, d: '2'}), {a: 0, b: 1, c: 2, d: 3});
});

test('groups named after Object.prototype members get colours of their own', () => {
  const colors = groupColors(['constructor', 'toString'], {controls: ['toString']});
  assert.deepEqual(colors, {constructor: BLUE, toString: CONTROL_COLOR});
});

test('slotsAfter: added, removed and renamed groups recolour no other', () => {
  const slots = groupSlots(['A', 'B', 'C']);
  assert.deepEqual(slotsAfter(slots, ['A', 'B', 'C'], ['A', 'C']), {A: 0, C: 2}, 'B removed: C keeps its place');
  assert.deepEqual(slotsAfter(slots, ['A', 'B', 'C'], ['A', 'B2', 'C']), {A: 0, B2: 1, C: 2}, 'B renamed in place');
  assert.deepEqual(slotsAfter({A: 0, C: 2}, ['A', 'C'], ['A', 'C', 'D']), {A: 0, C: 2, D: 1}, 'D takes the gap');
  assert.equal(slotsAfter(slots, ['A', 'B', 'C'], []), slots, 'no names yet: the places stay');
});

test('colorGroups writes the categories present; copyColors carries the coding to another column', () => {
  let written = null;
  const col = {type: DG.TYPE.STRING, categories: ['Placebo', 'Other'],
    getTag: (t) => t === DG.TAGS.COLOR_CODING_CATEGORICAL ? '{"Other":"#123456"}' : null,
    meta: {colors: {setCategorical: (m) => written = m}}};
  colorGroups(col, {'Placebo': CONTROL_COLOR, 'Absent': BLUE});
  assert.deepEqual(written, {'Other': '#123456', 'Placebo': CONTROL_COLOR}, 'the colours it had stay');
  written = null;
  colorGroups(col, {'Absent': BLUE});
  assert.equal(written, null, 'nothing to colour: the coding is left alone');
  colorGroups({...col, type: DG.TYPE.INT}, {'Placebo': CONTROL_COLOR});
  assert.equal(written, null, 'not a string column: left alone');

  const from = new DG.Column('ARM');
  const to = new DG.Column('ARM');
  from.setTag(DG.TAGS.COLOR_CODING_TYPE, 'Categorical');
  from.setTag(DG.TAGS.COLOR_CODING_CATEGORICAL, '{"Placebo":"#5b6b7f"}');
  copyColors(from, to);
  assert.equal(to.getTag(DG.TAGS.COLOR_CODING_TYPE), 'Categorical');
  assert.equal(to.getTag(DG.TAGS.COLOR_CODING_CATEGORICAL), '{"Placebo":"#5b6b7f"}');

  const linear = new DG.Column('AGE');
  const copied = new DG.Column('AGE');
  linear.setTag(DG.TAGS.COLOR_CODING_TYPE, 'Linear');
  linear.setTag(DG.TAGS.COLOR_CODING_LINEAR, '[4294944000, 4278255360]');
  copyColors(linear, copied);
  assert.equal(copied.getTag(DG.TAGS.COLOR_CODING_LINEAR), '[4294944000, 4278255360]', 'a linear coding comes whole');
});
