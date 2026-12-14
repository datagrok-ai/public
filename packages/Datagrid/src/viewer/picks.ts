/** A click on a card: on its own, with Cmd or Ctrl (toggle) or with Shift (range). */
export type Gesture = 'only' | 'toggle' | 'range';

/** The picked cards, in the order they were picked, and the card the last plain or toggle click was on (where a
 * Shift range starts). */
export interface Picks {
  rows: readonly number[];
  anchor: number | null;
}

export const NO_PICKS: Picks = {rows: [], anchor: null};

export function gestureOf(e: {shiftKey: boolean, metaKey: boolean, ctrlKey: boolean}): Gesture {
  return e.metaKey || e.ctrlKey ? 'toggle' : e.shiftKey ? 'range' : 'only';
}

/** The picks after a click on `row` (one of `cards`); picks of rows that are no cards now (filtered out) may be among
 * them. A plain click picks only that card, or clears the picks when it is the only card picked; a toggle adds or
 * drops it, keeping the others; a range picks the cards from the anchor to it, keeping the anchor for the next
 * Shift-click. With no anchor among the cards (none clicked, or its card went) a range starts at the first picked
 * card; with none picked it picks just that card. */
export function pick(picks: Picks, cards: readonly number[], row: number, gesture: Gesture): Picks {
  switch (gesture) {
  case 'only': {
    const shown = new Set(cards);
    const seen = picks.rows.filter((r) => shown.has(r));
    return seen.length === 1 && seen[0] === row ? {rows: [], anchor: row} : {rows: [row], anchor: row};
  }
  case 'toggle':
    return {rows: picks.rows.includes(row) ? picks.rows.filter((r) => r !== row) : [...picks.rows, row], anchor: row};
  case 'range': {
    const picked = new Set(picks.rows);
    const anchor = picks.anchor !== null && cards.includes(picks.anchor) ? picks.anchor :
      cards.find((card) => picked.has(card)) ?? null;
    if (anchor === null)
      return {rows: [row], anchor: row};
    const from = cards.indexOf(anchor);
    const to = cards.indexOf(row);
    const step = from <= to ? 1 : -1;
    const rows: number[] = [];
    for (let i = from; i !== to + step; i += step)
      rows.push(cards[i]);
    return {rows, anchor};
  }
  }
}
