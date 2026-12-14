import * as DG from 'datagrok-api/dg';
import {MODES, Mode} from '../model';

/** What the cards are sorted by: a line of the card (double-click on its label) or a column (Order by). */
export interface SortBy {
  /** What the chip names: the line's label or the column's name. */
  label: string;
  columns: string[];
  ascending: boolean;
}

/** The order of the cards: the rows' own, the user's (moves, Order by IDs) or a sort. */
export type Order =
  | {kind: 'source'}
  | {kind: 'custom', rows: readonly number[]}
  | {kind: 'sorted', by: SortBy};

export const SOURCE_ORDER: Order = {kind: 'source'};

export type Move = 'top' | 'bottom' | 'up' | 'down';

/** The rows the mode shows, in their own order. Cherry pick: selected and passing the filter, in table order.
 * Select: passing the filter, in the order of `gridOrder` (the rows of the viewer's own grid, top to bottom); a
 * filtered row the grid does not list yet goes after the rest. */
export function sourceRows(mode: Mode, selection: DG.BitSet, filter: DG.BitSet,
  gridOrder: ArrayLike<number> | null): number[] {
  if (mode === MODES.cherryPick)
    return Array.from(selection.clone().and(filter).getSelectedIndexes());
  const rows = filter.getSelectedIndexes();
  if (gridOrder === null)
    return Array.from(rows);
  // per row: 1 passing the filter, 2 placed; typed arrays, as a million rows go through here
  const state = new Uint8Array(filter.length);
  for (let i = 0; i < rows.length; i++)
    state[rows[i]] = 1;
  const ordered: number[] = [];
  for (let i = 0; i < gridOrder.length; i++) {
    const row = gridOrder[i];
    if (state[row] === 1) {
      state[row] = 2;
      ordered.push(row);
    }
  }
  for (let i = 0; i < rows.length; i++) {
    if (state[rows[i]] === 1)
      ordered.push(rows[i]);
  }
  return ordered;
}

/** The cards in `order`. A custom order keeps its rows that are still cards, new cards after them in their own
 * order; a sort works on the cards as they are now, so a new card lands at its sorted place. */
export function arrange(source: readonly number[], order: Order,
  sort: (rows: readonly number[], by: SortBy) => number[]): number[] {
  switch (order.kind) {
  case 'source':
    return [...source];
  case 'sorted':
    return sort(source, order.by);
  case 'custom': {
    // per row: 1 a card, 2 placed; typed, as a million rows go through here
    let size = 0;
    for (const row of source)
      size = Math.max(size, row + 1);
    const state = new Uint8Array(size);
    for (const row of source)
      state[row] = 1;
    const cards: number[] = [];
    for (const row of order.rows) {
      if (state[row] === 1) {
        state[row] = 2;
        cards.push(row);
      }
    }
    for (const row of source) {
      if (state[row] === 1)
        cards.push(row);
    }
    return cards;
  }
  }
}

/** `cards` (in their order) with the rows a filter or a deselection hides among them, at their places by table
 * order: `hidden` (ascending) each just before the first card after it in the table. */
export function withHidden(cards: readonly number[], hidden: readonly number[]): number[] {
  const rows: number[] = [];
  let h = 0;
  for (const card of cards) {
    while (h < hidden.length && hidden[h] < card)
      rows.push(hidden[h++]);
    rows.push(card);
  }
  while (h < hidden.length)
    rows.push(hidden[h++]);
  return rows;
}

/** `full` (the cards and hidden rows among them) after the cards were put in the order `moved`: each card takes the
 * next slot a card had, the hidden rows keep theirs, so a hidden row that comes back sits where it was. */
export function keepHidden(full: readonly number[], cards: ReadonlySet<number>, moved: readonly number[]): number[] {
  let next = 0;
  return full.map((row) => cards.has(row) ? moved[next++] : row);
}

/** The cards after moving the `picked` ones: to the top or bottom (keeping their order), or one place up or down
 * each (a picked card at the edge, or next to one that cannot move, stays). */
export function move(cards: readonly number[], picked: ReadonlySet<number>, where: Move): number[] {
  const result = [...cards];
  switch (where) {
  case 'top':
    return [...cards.filter((row) => picked.has(row)), ...cards.filter((row) => !picked.has(row))];
  case 'bottom':
    return [...cards.filter((row) => !picked.has(row)), ...cards.filter((row) => picked.has(row))];
  case 'up':
    for (let i = 1; i < result.length; i++) {
      if (picked.has(result[i]) && !picked.has(result[i - 1]))
        [result[i - 1], result[i]] = [result[i], result[i - 1]];
    }
    return result;
  case 'down':
    for (let i = result.length - 2; i >= 0; i--) {
      if (picked.has(result[i]) && !picked.has(result[i + 1]))
        [result[i], result[i + 1]] = [result[i + 1], result[i]];
    }
    return result;
  }
}

/** The IDs typed into Order by: separated by white space, commas, semicolons or new lines; repeats dropped (any
 * case). */
export function parseIds(text: string): string[] {
  const seen = new Set<string>();
  const ids: string[] = [];
  for (const id of text.split(/[\s,;]+/)) {
    const key = id.toLowerCase();
    if (id !== '' && !seen.has(key)) {
      seen.add(key);
      ids.push(id);
    }
  }
  return ids;
}

/** The cards with those whose ID is in `ids` (any case) first, in the order typed, the rest after in their order;
 * `unknown` lists the IDs no card has. */
export function orderByIds(cards: readonly number[], idOf: (row: number) => string,
  ids: readonly string[]): {rows: number[], unknown: string[]} {
  const place = new Map<string, number>();
  ids.forEach((id, i) => {
    if (!place.has(id.toLowerCase()))
      place.set(id.toLowerCase(), i);
  });
  const found: number[][] = ids.map(() => []);
  for (const row of cards) {
    const i = place.get(idOf(row).toLowerCase());
    if (i !== undefined)
      found[i].push(row);
  }
  const first = found.flat();
  const placed = new Set(first);
  return {rows: [...first, ...cards.filter((row) => !placed.has(row))],
    unknown: ids.filter((id) => found[place.get(id.toLowerCase())!].length === 0)};
}

/** A column's texts as the cards show them: a string column's through its categories, read once, as a million rows
 * at a time through the platform take seconds; others a row at a time; '' without a column. */
export function textOf(column: DG.Column | null): (row: number) => string {
  if (column === null)
    return () => '';
  if (column.type !== DG.COLUMN_TYPE.STRING)
    return (row) => column.getString(row);
  const categories = column.categories;
  const raw = column.getRawData();
  return (row) => categories[raw[row]];
}

/** The next step of a label's double-click: ascending, then descending, then the rows' own order. */
export function cycleSort(order: Order, line: {label: string, columns: string[]}): Order {
  const same = order.kind === 'sorted' && order.by.columns.join('\n') === line.columns.join('\n');
  if (!same)
    return {kind: 'sorted', by: {label: line.label, columns: line.columns, ascending: true}};
  return order.by.ascending ? {kind: 'sorted', by: {...order.by, ascending: false}} : SOURCE_ORDER;
}

/** Where the `held` rows (row → key, the ones holding most first) went when the table gained `delta` rows (one block,
 * inserted anywhere) or lost `-delta` (anywhere): their new indexes, a lost row missing. The table says neither where
 * nor which, so a row is found again by its key, what its card shows; `before` and `after` list each key's rows in
 * table order. While a key has as many rows as before, the change took none of them, and its k-th row before is its
 * k-th after. Rows of a key that went cannot be told from the rest: the ones holding least are taken to have gone,
 * rows not held first, so the k-th of those left is the k-th after. Otherwise (a row of the key came) a row goes where
 * it moved least of the places the change can have moved it to: by 0 or `delta` on a gain, by 0 to `-delta` back on a
 * loss. Rows keep their order. */
export function remapRows(held: ReadonlyMap<number, string>, before: ReadonlyMap<string, readonly number[]>,
  after: ReadonlyMap<string, readonly number[]>, delta: number): Map<number, number> {
  const rank = new Map([...held.keys()].map((row, i) => [row, i]));
  const left = new Map([...before].map(([key, was]): [string, readonly number[]] => {
    const count = after.get(key)?.length ?? 0;
    return [key, was.length <= count ? was : [...was].sort((a, b) => (rank.get(a) ?? rank.size) -
      (rank.get(b) ?? rank.size)).slice(0, count).sort((a, b) => a - b)];
  }));
  const moved = new Map<number, number>();
  let next = 0;
  for (const row of [...held.keys()].sort((a, b) => a - b)) {
    const key = held.get(row)!;
    const was = left.get(key) ?? [];
    const now = after.get(key) ?? [];
    if (!was.includes(row))
      continue;
    const reachable = (to: number) => to >= next &&
      (delta >= 0 ? to === row || to === row + delta : to >= row + delta && to <= row);
    const kth = was.length === now.length ? now[was.indexOf(row)] : -1;
    const places = reachable(kth) ? [kth] : now.filter(reachable);
    const to = delta >= 0 ? places[0] : places.at(-1);
    if (to !== undefined) {
      moved.set(row, to);
      next = to + 1;
    }
  }
  return moved;
}

/** The chip over the cards while an order of the user's is on; null for the rows' own order. */
export function orderCaption(order: Order): string | null {
  switch (order.kind) {
  case 'source': return null;
  case 'custom': return 'Custom order';
  case 'sorted': return `Sorted by ${order.by.label}`;
  }
}
