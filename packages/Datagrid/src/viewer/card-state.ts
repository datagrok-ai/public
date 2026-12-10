import * as DG from 'datagrok-api/dg';
import {ReadonlySignal, Scope, Signal, VirtualGrid, batch, computed, signal, untracked}
  from '@datagrok-libraries/u2';
import {CARD_LIMIT, Line, MODES, Settings} from '../model';
import {Move, Order, SOURCE_ORDER, SortBy, arrange, cycleSort, keepHidden, move, orderByIds, remapRows, sourceRows,
  textOf, withHidden} from './card-rows';
import {Gesture, NO_PICKS, Picks, pick} from './picks';
import {sortRows} from './sorting';

/** What the viewer shows instead of the cards: why there are none, or what to do about too many. */
interface CardMessage {
  text: string;
  note?: string;
}

/** A change in the table that cards may show: of `column` (null: of any) in `rows` (null: in every row). */
export interface CardChange {
  column: DG.Column | null;
  rows: readonly number[] | null;
}

/** The cards of one viewer on one table, and what the user does with them. */
export interface CardState {
  readonly df: DG.DataFrame;
  readonly settings: ReadonlySignal<Settings>;
  /** The rows shown as cards, in card order; none while {@link message} shows instead. */
  readonly cards: ReadonlySignal<number[]>;
  readonly message: ReadonlySignal<CardMessage | null>;
  /** How many cards the view can scroll to, set by the view: rows of cards past the tallest box the browser lays out
   * are out of reach, so more cards than this show the message instead. Unbounded until the view knows its width. */
  readonly reachable: Signal<number>;
  readonly order: ReadonlySignal<Order>;
  /** Cherry pick: the picked cards; Select: the selected ones. A pick lasts while its row is in the table: a card
   * filtered out or deselected is not marked, and comes back picked. */
  readonly marked: ReadonlySignal<ReadonlySet<number>>;
  /** The current row while auto scroll is on, else -1. */
  readonly current: ReadonlySignal<number>;
  /** The last change of what cards can show in place: values, a format, colour coding. */
  readonly changes: ReadonlySignal<CardChange | null>;
  /** The marked cards in card order. */
  markedRows(): number[];
  /** The marked cards in the order they were picked (Cherry pick), else in card order. */
  pickOrder(): number[];
  click(row: number, gesture: Gesture): void;
  move(where: Move): void;
  /** A drag's drop: the cards at `indexes` (places among the cards) go before the card at `before` (the number of
   * cards: after the last), in their order, the rest keeping theirs; the cards are then in a custom order. */
  drop(indexes: readonly number[], before: number): void;
  sortByLine(line: Line): void;
  sortBy(by: SortBy): void;
  /** Puts the cards of `ids` first; answers the IDs no card has. */
  orderByIds(ids: string[]): string[];
  resetOrder(): void;
  /** Cherry pick: deselects the picked rows in the table, so their cards go from every viewer of it. */
  removePicked(): void;
  /** Starts following the sorts of the grid of the viewer's own view, once the viewer is in one. */
  followGrid(): void;
}

const LIMIT_TEXT = CARD_LIMIT.toLocaleString('en-US');
const MESSAGES = {
  [MODES.cherryPick]: {empty: 'Select rows to show them here.',
    limit: `Select at most ${LIMIT_TEXT} rows to show them here.`,
    tall: 'Widen the viewer, or select fewer rows, to show them here.'},
  [MODES.select]: {empty: 'No rows pass the filter.',
    limit: `Filter the table to at most ${LIMIT_TEXT} rows to show them here.`,
    tall: 'Widen the viewer, or filter the table, to show them here.'},
};
const LIMIT_NOTE = `The Datagrid shows up to ${LIMIT_TEXT} cards.`;
const TALL_NOTE = 'At this width the rows of cards would be taller than the browser can scroll.';
/** What the platform's colour-coding tags start with (`.color-coding-type`, `.color-coding-linear`, ...). */
const COLOR_CODING = '.color-coding';
/** Between the texts of a row's key: no cell text holds it. */
const KEY_SEPARATOR = '\u0000';

/** The cards' state, its subscriptions owned by `owner`. `ownGrid` finds the grid of the viewer's own table view,
 * whose row order Select follows. */
export function cardState(owner: Scope, df: DG.DataFrame, settings: ReadonlySignal<Settings>,
  ownGrid: () => DG.Grid | null): CardState {
  const selectionChanged = signal(0);
  const rowsChanged = signal(0);
  const gridSorted = signal(0);
  const sortedValuesChanged = signal(0);
  const changes = signal<CardChange | null>(null);
  const order = signal<Order>(SOURCE_ORDER);
  const picks = signal<Picks>(NO_PICKS);
  const currentRow = signal(df.currentRowIdx);
  const mode = computed(() => settings.value.mode);
  // Select's anchor holds while the selection is as the viewer's last click left it (`anchorVersion`); changed
  // elsewhere, a Shift range starts at the first selected card again
  let selectAnchor: number | null = null;
  let anchorVersion = -1;

  // Picks, a custom order and the anchors hold rows by number, which an inserted or removed row shifts, and the
  // table's events say neither where nor which: each held row is found again by its key, what its card shows, and
  // its place among the rows of that key (remapRows). The table is read for that only while rows are held: each held
  // key's rows (`before`), in one pass when the table changes, and for a key a click brings through an index of rows
  // by the first key column, built when a click first needs one; all of it dropped when the table changes.
  let rowCount = df.rowCount;
  let held = new Map<number, string>();
  let before = new Map<string, readonly number[]>();
  let keys = new Map<number, string>();
  let alike: ((row: number) => ArrayLike<number>) | null = null;
  let readWith: unknown[] = [];
  const keyColumns = () => {
    const {headerColumn, structureColumn, lines} = settings.peek();
    return [headerColumn, structureColumn, ...lines.flatMap((line) => line.columns)]
      .filter((column): column is DG.Column => column !== null);
  };
  const forget = () => {
    keys = new Map();
    before = new Map();
    alike = null;
  };
  const keyOf = (row: number) => {
    let key = keys.get(row);
    if (key === undefined) {
      key = keyColumns().map((column) => column.getString(row)).join(KEY_SEPARATOR);
      keys.set(row, key);
    }
    return key;
  };
  /** The rows of each of `wanted`, in one pass over the table. */
  const scan = (wanted: ReadonlySet<string>) => {
    const rows = new Map([...wanted].map((key): [string, number[]] => [key, []]));
    const first = keyColumns()[0];
    const firstOf = textOf(first ?? null);
    const firsts = new Set([...wanted].map((key) => key.split(KEY_SEPARATOR)[0]));
    for (let i = 0; i < df.rowCount; i++) {
      if (first === undefined || firsts.has(firstOf(i)))
        rows.get(keyOf(i))?.push(i);
    }
    return rows;
  };
  const heldRows = () => {
    const {rows, anchor} = picks.peek();
    const by = order.peek();
    return [...rows, ...by.kind === 'custom' ? by.rows : [], anchor, selectAnchor]
      .filter((row): row is number => row !== null);
  };
  const remember = () => {
    const columns = keyColumns().map((column) => column.dart);
    if (columns.length !== readWith.length || columns.some((column, i) => column !== readWith[i])) {
      forget();
      readWith = columns;
    }
    held = new Map(heldRows().map((row) => [row, keyOf(row)]));
    const read = new Map<string, readonly number[]>();
    for (const [row, key] of held) {
      if (!before.has(key) && !read.has(key)) {
        alike ??= rowsAlike(keyColumns()[0] ?? null, df.rowCount);
        read.set(key, Array.from(alike(row)).filter((other) => keyOf(other) === key));
      }
    }
    before = new Map([...held.values()].map((key) => [key, before.get(key) ?? read.get(key)!]));
  };
  /** Moves the held rows with the rows inserted or removed since the last call; false when none were. */
  const followRows = () => {
    const delta = df.rowCount - rowCount;
    if (delta === 0)
      return false;
    rowCount = df.rowCount;
    const was = before;
    forget();
    if (held.size === 0)
      return true;
    const now = scan(new Set(held.values()));
    const moved = remapRows(held, was, now, delta);
    before = now;
    const to = (row: number | null) => row === null ? null : moved.get(row) ?? null;
    const kept = (rows: readonly number[]) => rows.map(to).filter((row): row is number => row !== null);
    const {rows, anchor} = picks.peek();
    const by = order.peek();
    selectAnchor = to(selectAnchor);
    anchorVersion = df.selection.version;
    batch(() => {
      picks.value = {rows: kept(rows), anchor: to(anchor)};
      // a custom order lasts while any of its rows is in the table
      if (by.kind === 'custom') {
        const left = kept(by.rows);
        order.value = left.length > 0 ? {kind: 'custom', rows: left} : SOURCE_ORDER;
      }
    });
    return true;
  };

  const source = computed(() => {
    rowsChanged.value;
    if (mode.value === MODES.cherryPick)
      selectionChanged.value;
    else
      gridSorted.value;
    return untracked(() => sourceRows(mode.peek(), df.selection, df.filter,
      mode.peek() === MODES.select ? ownGrid()?.getRowOrder() ?? null : null));
  });
  const sort = (rows: readonly number[], by: SortBy) => {
    const columns = by.columns.map((name) => df.col(name)).filter((c): c is DG.Column => c !== null);
    return sortRows(rows, columns, by.ascending);
  };
  const reachable = signal(Infinity);
  // too many rows for the cards: no card shows, and the picks and the order wait for fewer
  const tooMany = computed(() => source.value.length > Math.min(CARD_LIMIT, reachable.value));
  const cards = computed((): number[] => {
    const rows = source.value;
    const by = order.value;
    if (by.kind === 'sorted')
      sortedValuesChanged.value;
    return tooMany.value ? [] : untracked(() => arrange(rows, by, sort));
  });
  const message = computed((): CardMessage | null => {
    const count = source.value.length;
    const texts = MESSAGES[mode.value];
    if (count > CARD_LIMIT)
      return {text: texts.limit, note: LIMIT_NOTE};
    if (count > reachable.value)
      return {text: texts.tall, note: TALL_NOTE};
    return count === 0 ? {text: texts.empty} : null;
  });
  const shownRows = computed(() => new Set(cards.value));
  const marked = computed((): ReadonlySet<number> => {
    if (mode.value === MODES.cherryPick) {
      const rows = picks.value.rows;
      if (rows.length === 0)
        return new Set();
      const shown = shownRows.value;
      return new Set(rows.filter((row) => shown.has(row)));
    }
    selectionChanged.value;
    // Select's cards are the filtered rows: the selected ones among them, without reading a row at a time
    cards.value;
    return untracked(() => new Set(df.selection.clone().and(df.filter).getSelectedIndexes()));
  });
  const current = computed(() => settings.value.autoScroll ? currentRow.value : -1);

  owner.effect(() => {
    picks.value;
    order.value;
    settings.value;
    untracked(remember);
  });

  // a row inserted or removed changes the selection and the filter first, then fires its own event
  owner.subscribe(df.onSelectionChanged, () => {
    if (!followRows() && df.selection.version !== anchorVersion)
      selectAnchor = null;
    selectionChanged.value++;
  });
  for (const rowsEvent of [df.onFilterChanged, df.onRowsAdded, df.onRowsRemoved]) {
    owner.subscribe(rowsEvent, () => {
      followRows();
      rowsChanged.value++;
    });
  }
  owner.subscribe(df.onColumnNameChanged, (e: {args: {oldName: string, newName: string}}) => {
    const by = order.peek();
    if (by.kind === 'sorted' && by.by.columns.includes(e.args.oldName)) {
      const renamed = (name: string) => name === e.args.oldName ? e.args.newName : name;
      order.value = {kind: 'sorted', by: {...by.by, label: renamed(by.by.label), columns: by.by.columns.map(renamed)}};
    }
  });
  owner.subscribe(df.onCurrentRowChanged, () => currentRow.value = df.currentRowIdx);
  owner.subscribe(df.onValuesChanged, (e: DG.EventData<DG.CellRangeArgs> | null) => {
    followRows();
    const column = e?.args?.column ?? null;
    const indexes = e?.args?.indexes ?? [];
    const by = order.peek();
    if (by.kind === 'sorted' && (column === null || by.by.columns.includes(column.name)))
      sortedValuesChanged.value++;
    if (column === null || keyColumns().some((key) => key.name === column.name)) {
      forget();
      remember();
    }
    // a whole column set at once comes with no indexes
    changes.value = {column, rows: indexes.length > 0 ? Array.from(indexes) : null};
  });
  owner.subscribe(df.onMetadataChanged, (e: DG.EventData<DG.MapChangeArgs<string, string>>) => {
    const key = e.args.key ?? '';
    if (key === DG.TAGS.FORMAT || key.startsWith(COLOR_CODING))
      changes.value = {column: e.args.source instanceof DG.Column ? e.args.source : null, rows: null};
  });

  let followed: unknown = null;
  let unfollow: (() => void) | null = null;
  const followGrid = () => {
    const grid = ownGrid();
    if (grid === null || grid.dart === followed)
      return;
    unfollow?.();
    followed = grid.dart;
    unfollow = owner.subscribe(grid.onRowsSorted, () => gridSorted.value++);
    gridSorted.value++;
  };
  // the grid of a closed view, with its canvases, is not kept by cards that went with it; nor what was read off the
  // table
  owner.own(() => {
    followed = null;
    unfollow = null;
    held = new Map();
    readWith = [];
    forget();
  });

  const markedRows = () => cards.peek().filter((row) => marked.peek().has(row));

  // the cards in their order with the rows hidden among them that come back to their places: a custom order's own
  // rows; else, placed by the order, the hidden picks and the rows the filter hides (Cherry pick: of the selected
  // ones), these while no more than the cards' limit
  const fullOrder = (): number[] => {
    const shown = cards.peek();
    const by = order.peek();
    if (by.kind === 'custom') {
      const listed = new Set(by.rows);
      return [...by.rows, ...shown.filter((row) => !listed.has(row))];
    }
    const visible = shownRows.peek();
    const filteredOut = mode.peek() === MODES.cherryPick ? df.selection.clone().andNot(df.filter, false) :
      df.filter.clone().invert(false);
    const hidden = new Set(picks.peek().rows.filter((row) => !visible.has(row)));
    if (filteredOut.trueCount <= CARD_LIMIT)
      filteredOut.getSelectedIndexes().forEach((row) => hidden.add(row));
    const rows = [...hidden].sort((a, b) => a - b);
    return by.kind === 'sorted' ? sort([...shown, ...rows], by.by) : withHidden(shown, rows);
  };
  // a move among the cards leaves the hidden rows in their slots
  const reorder = (moved: number[]) => {
    order.value = {kind: 'custom', rows: keepHidden(fullOrder(), shownRows.peek(), moved)};
  };

  return {
    df, settings, cards, message, reachable, order, marked, current, changes,
    markedRows,
    pickOrder: () => mode.peek() === MODES.cherryPick ? picks.peek().rows.filter((row) => marked.peek().has(row)) :
      markedRows(),
    click: (row, gesture) => {
      // a plain click makes the row current, as the grid's does, so the context panel shows it
      if (gesture === 'only')
        df.currentRowIdx = row;
      if (mode.peek() === MODES.cherryPick) {
        picks.value = pick(picks.peek(), cards.peek(), row, gesture);
        return;
      }
      const next = pick({rows: markedRows(), anchor: selectAnchor}, cards.peek(), row, gesture);
      // the selection is these rows and no other, set row by row: a predicate would be called for every row
      df.selection.setAll(false, false);
      for (const selected of next.rows)
        df.selection.set(selected, true, false);
      df.selection.fireChanged();
      selectAnchor = next.anchor;
      anchorVersion = df.selection.version;
      remember();
    },
    move: (where) => reorder(move(cards.peek(), marked.peek(), where)),
    drop: (indexes, before) => reorder(VirtualGrid.moveItems(cards.peek(), indexes, before)),
    sortByLine: (line) => {
      order.value = cycleSort(order.peek(), {label: line.label, columns: line.columns.map((c) => c.name)});
    },
    sortBy: (by) => {
      order.value = {kind: 'sorted', by};
    },
    orderByIds: (ids) => {
      const header = settings.peek().headerColumn;
      const result = orderByIds(cards.peek(), textOf(header), ids);
      if (result.unknown.length < ids.length)
        reorder(result.rows);
      return result.unknown;
    },
    resetOrder: () => {
      order.value = SOURCE_ORDER;
    },
    removePicked: () => {
      for (const row of markedRows())
        df.selection.set(row, false, false);
      df.selection.fireChanged();
    },
    followGrid,
  };
}

/** For any of the first `count` rows, the rows whose `column` reads as its own: by category for a string column,
 * worked out in one pass, and by value for a number column, a pass per call (both on raw data, no text read); by
 * text otherwise; every row when there is no column. */
function rowsAlike(column: DG.Column | null, count: number): (row: number) => ArrayLike<number> {
  if (column === null) {
    const all = Int32Array.from({length: count}, (_, i) => i);
    return () => all;
  }
  if (column.type === DG.COLUMN_TYPE.INT || column.type === DG.COLUMN_TYPE.FLOAT) {
    const raw = column.getRawData();
    return (row) => {
      const value = raw[row];
      const rows: number[] = [];
      for (let i = 0; i < count; i++) {
        if (raw[i] === value || (value !== value && raw[i] !== raw[i]))
          rows.push(i);
      }
      return rows;
    };
  }
  if (column.type === DG.COLUMN_TYPE.STRING) {
    // the rows of category c are byCategory[start[c]] up to byCategory[start[c + 1]]
    const codes = column.getRawData();
    let categories = 0;
    for (let i = 0; i < count; i++)
      categories = Math.max(categories, codes[i] + 1);
    const start = new Int32Array(categories + 1);
    for (let i = 0; i < count; i++)
      start[codes[i] + 1]++;
    for (let c = 0; c < categories; c++)
      start[c + 1] += start[c];
    const next = start.slice(0, categories);
    const byCategory = new Int32Array(count);
    for (let i = 0; i < count; i++)
      byCategory[next[codes[i]]++] = i;
    return (row) => byCategory.subarray(start[codes[row]], start[codes[row] + 1]);
  }
  const byText = new Map<string, number[]>();
  for (let i = 0; i < count; i++) {
    const text = column.getString(i);
    const rows = byText.get(text);
    if (rows === undefined)
      byText.set(text, [i]);
    else
      rows.push(i);
  }
  return (row) => byText.get(column.getString(row)) ?? [];
}
