import {category, expect, expectArray, test} from '@datagrok-libraries/test/src/test';
import {NO_PICKS, gestureOf, pick} from '../viewer/picks';

const CARDS = [10, 11, 12, 13, 14, 15];
const keys = (shiftKey = false, metaKey = false, ctrlKey = false) => ({shiftKey, metaKey, ctrlKey});

category('Picks', () => {
  test('a click picks only that card; clicking the only picked card clears', async () => {
    const one = pick(NO_PICKS, CARDS, 12, 'only');
    expectArray(one.rows, [12]);
    expectArray(pick(one, CARDS, 14, 'only').rows, [14]);
    expectArray(pick(one, CARDS, 12, 'only').rows, []);
    const two = pick(one, CARDS, 13, 'toggle');
    expectArray(pick(two, CARDS, 12, 'only').rows, [12]);
  });

  test('Cmd or Ctrl toggles a card, keeping the pick order', async () => {
    let picks = pick(NO_PICKS, CARDS, 13, 'toggle');
    picks = pick(picks, CARDS, 10, 'toggle');
    expectArray(picks.rows, [13, 10]);
    expectArray(pick(picks, CARDS, 13, 'toggle').rows, [10]);
  });

  test('Shift picks the range from the last clicked card, either way, and keeps the anchor', async () => {
    const anchored = pick(NO_PICKS, CARDS, 13, 'only');
    const down = pick(anchored, CARDS, 15, 'range');
    expectArray(down.rows, [13, 14, 15]);
    const up = pick(down, CARDS, 11, 'range');
    expectArray(up.rows, [13, 12, 11]);
    expect(up.anchor, 13);
  });

  test('Shift from a toggled card ranges from it, not from the smallest pick', async () => {
    let picks = pick(NO_PICKS, CARDS, 10, 'only');
    picks = pick(picks, CARDS, 14, 'toggle');
    expectArray(pick(picks, CARDS, 12, 'range').rows, [14, 13, 12]);
  });

  test('Shift with nothing picked picks just that card', async () => {
    const picks = pick(NO_PICKS, CARDS, 12, 'range');
    expectArray(picks.rows, [12]);
    expect(picks.anchor, 12);
  });

  test('Shift with no anchor among the cards ranges from the first picked card', async () => {
    const picks = pick({rows: [14, 11], anchor: null}, CARDS, 13, 'range');
    expectArray(picks.rows, [11, 12, 13]);
    expect(picks.anchor, 11);
    expectArray(pick({rows: [14, 11], anchor: 99}, CARDS, 15, 'range').rows, [11, 12, 13, 14, 15]);
  });

  test('Shift after clearing ranges from the card cleared, the last clicked',
    async () => {
      const cleared = pick(pick(NO_PICKS, CARDS, 11, 'only'), CARDS, 11, 'only');
      expectArray(cleared.rows, []);
      expectArray(pick(cleared, CARDS, 13, 'range').rows, [11, 12, 13]);
    });

  test('Shift after a toggle-off ranges from the card toggled off, the last clicked', async () => {
    let picks = pick(NO_PICKS, CARDS, 11, 'only');
    picks = pick(picks, CARDS, 14, 'toggle');
    picks = pick(picks, CARDS, 14, 'toggle');
    expectArray(picks.rows, [11]);
    expectArray(pick(picks, CARDS, 15, 'range').rows, [14, 15]);
  });

  test('a pick filtered out stays: a toggle keeps it, a plain click on the only card picked in sight clears all',
    async () => {
      // 13 is picked but no card now
      const picks = {rows: [11, 13], anchor: 11};
      const shown = [10, 11, 12, 14, 15];
      expectArray(pick(picks, shown, 14, 'toggle').rows, [11, 13, 14]);
      expectArray(pick(picks, shown, 11, 'only').rows, []);
      expectArray(pick(picks, shown, 12, 'only').rows, [12]);
    });

  test('gestures: Shift ranges, Cmd or Ctrl toggles, also with Shift, a plain click picks only',
    async () => {
      expect(gestureOf(keys(true)), 'range');
      expect(gestureOf(keys(false, true)), 'toggle');
      expect(gestureOf(keys(false, false, true)), 'toggle');
      expect(gestureOf(keys(true, true)), 'toggle');
      expect(gestureOf(keys(true, false, true)), 'toggle');
      expect(gestureOf(keys()), 'only');
    });
});
