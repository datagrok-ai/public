import {category, expect, test} from '@datagrok-libraries/test/src/test';

import type {Phase} from '../analyze/analyze';
import {animalVsGroup, controlVsOthers, overTimeFact, sameInGroup} from '../analyze/growth-phases';

// an animal's growth phases against its group's, and a control against the other controls (0.1.4, design
// pmx-app-notes/animal-phases-panel-design-2026-11-30.md)
category('PmxStudio: animal against its group', () => {
  const g = (label: string, starts: number | null = 6, lost: number | null = 15): Phase =>
    ({label, starts, lost, held_to: null});
  const an = (cls: string, slower: number | null = 7, regrew: number | null = 16) =>
    ({class: cls, slower_from: slower, regrew_from: regrew});
  const vs = (cls: string, label: string) => animalVsGroup(an(cls), g(label), 3);

  test('each row of the mapping table', async () => {
    for (const label of ['sustained', 'delayed', 'unclear_end']) {
      for (const cls of ['kept_slower', 'shrank_held'])
        expect(vs(cls, label)!.words, 'Followed its group (from about day 7; the group from day 6)');
      expect(vs('regrew', label)!.words, 'Regrew from about day 16 while its group held');
      expect(vs('never_slower', label)!.words, 'No clear slowing seen, while its group slowed');
    }
    for (const label of ['transient', 'rebound']) {
      expect(vs('regrew', label)!.words, 'Regrew like its group (about day 16; the group about day 15)');
      for (const cls of ['kept_slower', 'shrank_held'])
        expect(vs(cls, label)!.words, 'Held while its group regrew (from about day 15)');
      expect(vs('never_slower', label)!.words, 'No clear slowing seen, while its group slowed');
    }
    for (const cls of ['kept_slower', 'shrank_held'])
      expect(vs(cls, 'none')!.words, 'Slower than its twin, unlike its group');
    expect(vs('regrew', 'none')!.words, 'Slowed for a time, unlike its group');
    expect(vs('never_slower', 'none')!.words, 'Like its group: no stretch clearly slower');
    // clearly smaller than its twin (a responder): neither "no change" nor the Result's words; its kind kept (PMX-3)
    expect(animalVsGroup(an('never_slower'), g('none', null), 3, true)!.words,
      'Its group: no stretch clearly slower either');
    expect(animalVsGroup(an('never_slower'), g('sustained'), 3, true)!.kind, 'unclear');
    expect(overTimeFact(an('never_slower'), null, null, true)!.value,
      'Smaller than its twin, but no stretch of the study clearly slower on its own');
    expect(overTimeFact(an('never_slower'), null)!.value, 'No clear change against its twin');
    // a group with no onset reads as none, as its sentence does
    expect(animalVsGroup(an('kept_slower'), g('sustained', null), 3)!.kind, 'unlike group');
    expect(vs('kept_slower', 'too_few'), null);
    expect(vs('too_short', 'sustained'), null);
    expect(animalVsGroup(an('kept_slower'), null, 3), null);
    expect(animalVsGroup(undefined, g('sustained'), 3), null);
  });

  test('later or earlier: 2 windows or more from the group', async () => {
    const at = (slower: number) => animalVsGroup(an('kept_slower', slower), g('sustained', 10), 3)!;
    expect(at(15).kind, 'followed', '5 days: under 2 windows of 3');
    expect(at(16).words, 'Responded later than its group (day 16 vs day 10)');
    expect(at(4).words, 'Responded earlier than its group (day 4 vs day 10)');
    expect(at(5).kind, 'followed');
    expect(animalVsGroup(an('kept_slower', null), g('sustained', 10), 3)!.words, 'Followed its group');
  });

  test('k of N in its group did the same, from 3 animals', async () => {
    const group = g('sustained', 6);
    const peers = [an('kept_slower'), an('shrank_held', 8), an('regrew'), an('too_short')];
    expect(sameInGroup('followed', peers, group, 3), '2 of 3 in its group did the same');
    expect(sameInGroup('regrew', peers, group, 3), '1 of 3 in its group did the same');
    expect(sameInGroup('followed', peers.slice(0, 2), group, 3), null, 'hidden below 3');
  });

  test('a control against the other controls: one odd day marks nothing, two in a row do', async () => {
    const row = (day: number, pit: number) => ({day, pit, inside: pit >= 0.05 && pit <= 0.95});
    expect(controlVsOthers([row(0, 0.5), row(3, 0.4), row(7, 0.6)]), 'Within their range on every day');
    expect(controlVsOthers([row(0, 0.5), row(3, 0.99), row(7, 0.6)]), null, 'one odd day');
    expect(controlVsOthers([row(0, 0.5), row(3, 0.99), row(7, 0.01)]), null, 'two days, opposite sides');
    expect(controlVsOthers([row(7, 0.99), row(0, 0.5), row(3, 0.97)]),
      'Grew faster than the other controls from day 3', 'in day order');
    expect(controlVsOthers([row(0, 0.5), row(3, 0.02), row(7, 0.01)]), 'Slower than the other controls from day 3');
    expect(controlVsOthers([]), null);
  });
});
