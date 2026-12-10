import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {Control, Scope, Tooltip, VirtualGrid, afterFlush, component, div, effect, iconButton, on, signal, span,
  untracked} from '@datagrok-libraries/u2';
import {Line, MODES, Settings} from '../model';
import {fontSize} from '../settings/settings';
import {valueColor, valueText} from '../cards/values';
import {drawStructure, scaffoldColumn, structureMolblock} from '../cards/structure';
import {curveImageUrl} from '../cards/curves';
import {freshnessDateColumn, freshnessTooltip} from '../cards/freshness';
import {CardChange, CardState} from './card-state';
import {orderCaption} from './card-rows';
import {gestureOf} from './picks';
import {labelColumn} from './label-column';
import '../../css/datagrid.css';

export const STRUCTURE_HEIGHT = 120;
/** A line's height with the usual fonts, and at least. */
export const LINE_HEIGHT = 24;
/** A line's height for its font's size: room for the tallest letters a font draws. */
const LINE_SPACING = 1.25;
const STRUCTURE_PADDING = 4;
/** A tooltip's molecule or curve image, square. */
const TOOLTIP_PICTURE_SIZE = 100;
/** Above the header line in place of a structure box, a line's height. */
const ROW_GAP = 24;
const MIN_LABEL_COLUMN_WIDTH = 80;

/** How high the header line (its ID and, beside it, its label) and every other line (a value and its label) are: 24
 * px, or as high as their fonts need. */
function lineHeights(settings: Settings): {header: number, line: number} {
  const needs = (font: string) => Math.max(LINE_HEIGHT, Math.ceil(fontSize(font) * LINE_SPACING));
  const label = needs(settings.labelFont);
  return {header: Math.max(needs(settings.headerFont), label), line: Math.max(needs(settings.valueFont), label)};
}

let tallest = 0;

/** The tallest box the browser lays out, measured once: about 33.5 million px in Chrome, 17.9 million in Firefox. */
function tallestBox(): number {
  if (tallest === 0) {
    const probe = document.createElement('div');
    probe.style.cssText = 'position: absolute; visibility: hidden; width: 1px; height: 1000000000px;';
    document.body.append(probe);
    tallest = probe.offsetHeight;
    probe.remove();
  }
  return tallest;
}

/** A card's height: the structure box (without a structure column a gap, so rows of cards stay apart), the header line
 * and a line per entry of the cards' columns. */
function cardHeight(settings: Settings): number {
  const {header, line} = lineHeights(settings);
  return (settings.structureColumn === null ? ROW_GAP : STRUCTURE_HEIGHT) + header + line * settings.lines.length;
}

/** What the cards draw with, worked out once per settings. */
interface Drawing {
  settings: Settings;
  scaffolds: DG.Column | null;
  /** Each value column's date column, for its freshness dot. */
  dates: Map<DG.Column, DG.Column | null>;
  /** The names of the columns the cards read: a change in another column leaves them as they are. */
  columns: Set<string>;
  /** What the cards draw, as text when worked out: another key means drawing them again. */
  key: string;
  /** Keeps count of the structures still being drawn. */
  track: (work: Promise<void>) => Promise<void>;
}

/** The cards: a virtualized grid of them with the label column at the start of every row, a status line above them
 * (the count, and the user's order with a reset while there is one), and a message instead of them when there are
 * none to show or too many (past the card limit, or more rows of cards than the browser can scroll at this width).
 * Cards are dragged to a new place. A right-click opens the platform's viewer menu; the user scrolling the cards or
 * starting a drag calls `closeMenu`. `rendered` is called whenever what shows has landed on the page, structures
 * drawn; `renderPending` says until then. */
export function cardView(state: CardState, closeMenu: () => void, rendered: () => void):
  Control & {grid: VirtualGrid<number>, renderPending: () => boolean} {
  return component((self) => {
    let drawings = 0;
    const renderPending = () => drawings > 0 ||
      (state.cards.peek().length > 0 && grid.root.clientWidth > 0 && grid.renderedCount === 0);
    const announce = () => {
      if (!renderPending())
        rendered();
    };
    const track = async (work: Promise<void>) => {
      drawings++;
      try {
        await work;
      } finally {
        drawings--;
        // a draw that ends after the cards went announces nothing
        if (!self.isDisposed)
          announce();
      }
    };
    let drawing = drawingOf(state.settings.peek(), track);
    const first = drawing.settings;
    // a card is found by its ID (the header value), by its row where that is empty
    const idOf = (row: number) => drawing.settings.headerColumn?.getString(row) || `#${row}`;
    const grid = new VirtualGrid<number>({
      cellWidth: first.cardWidth,
      cellHeight: cardHeight(first),
      stretch: false,
      selectable: false,
      keyOf: idOf,
      labelOf: idOf,
      // too narrow for the labels and a card, the labels give way to the card, down to 80 px, then the grid scrolls
      // sideways, its labels pinned. The grid narrows them in its own layout pass: from a ResizeObserver here they
      // would lag a frame, which loops with classic scrollbars
      rowHeader: {width: first.labelColumnWidth, minWidth: MIN_LABEL_COLUMN_WIDTH,
        render: () => labelColumn(drawing.settings, state.order, (line) => state.sortByLine(line))},
      render: (row) => card(row, drawing, state),
      // a marked card (picked, or selected in Select) takes every marked card along, in their order; another goes
      // alone. The grid asks once the press has moved far enough to be a drag, which closes the menu
      reorder: {
        itemsToMove: (index) => {
          closeMenu();
          const cards = state.cards.peek();
          const marked = state.marked.peek();
          if (!marked.has(cards[index]))
            return [index];
          const indexes: number[] = [];
          cards.forEach((row, i) => {
            if (marked.has(row))
              indexes.push(i);
          });
          return indexes;
        },
        onDrop: (indexes, before) => state.drop(indexes, before),
      },
    });
    grid.root.classList.add('datagrid-cards');
    grid.setItems(state.cards);

    const count = span('', 'datagrid-count');
    const caption = span('', 'datagrid-order-caption');
    Tooltip.bind(caption, () => caption.scrollWidth > caption.clientWidth ? caption.textContent ?? '' : '');
    const order = div([caption, iconButton('times', () => state.resetOrder(), {tooltip: 'Reset order'})],
      'datagrid-order');
    const status = div([count, order], 'datagrid-status');
    const message = div([], 'datagrid-message');
    const root = div([status, grid, message], 'datagrid');
    // the CSS lays the cards and labels out by these, as the grid does (the line heights with the fonts, below)
    root.style.setProperty('--datagrid-structure-height', `${STRUCTURE_HEIGHT}px`);
    root.style.setProperty('--datagrid-row-gap', `${ROW_GAP}px`);
    // the user's scroll closes the menu (wheel, scrollbar, keys); one the viewer makes leaves it open: auto scroll, or
    // the grid laid out again (a resize, other cards or settings) keeping its first row or clamped to fewer. Such a
    // scroll is told by where it leaves the cards, noted when the viewer is done, as its event comes a frame later
    let own: {top: number, left: number} | null = null;
    const scrolledItself = () => own = {top: grid.root.scrollTop, left: grid.root.scrollLeft};
    on(grid.root, 'scroll', () => {
      const mine = own !== null && own.top === grid.root.scrollTop && own.left === grid.root.scrollLeft;
      own = null;
      if (!mine)
        closeMenu();
    });
    on(grid.root, 'wheel', () => closeMenu());

    // only read: a width gained renders the cards (announce), gives auto scroll rows of cards to scroll by and tells
    // how many cards can be reached
    const width = signal(0);
    const resize = new ResizeObserver(() => {
      width.value = grid.root.clientWidth;
      scrolledItself();
      announce();
    });
    resize.observe(grid.root);
    self.own(() => resize.disconnect());
    // rows of cards past the tallest box the browser lays out cannot be scrolled to: the cards that fit above it
    self.effect(() => {
      const columns = grid.columns.value;
      const height = cardHeight(state.settings.value);
      state.reachable.value = width.value === 0 ? Infinity : Math.floor(tallestBox() / height) * columns;
    });

    self.effect(() => {
      const settings = state.settings.value;
      untracked(() => {
        const before = drawing;
        drawing = drawingOf(settings, track);
        root.style.setProperty('--datagrid-header-font', settings.headerFont);
        root.style.setProperty('--datagrid-label-font', settings.labelFont);
        root.style.setProperty('--datagrid-value-font', settings.valueFont);
        const heights = lineHeights(settings);
        root.style.setProperty('--datagrid-header-height', `${heights.header}px`);
        root.style.setProperty('--datagrid-line-height', `${heights.line}px`);
        root.classList.toggle('datagrid-select', settings.mode === MODES.select);
        grid.setLayout({cellWidth: settings.cardWidth, cellHeight: cardHeight(settings),
          rowHeaderWidth: settings.labelColumnWidth});
        if (before.key !== drawing.key)
          grid.refresh();
      });
    });
    self.effect(() => {
      const change = state.changes.value;
      if (change !== null)
        untracked(() => redraw(change));
    });
    self.effect(() => {
      const shown = state.message.value;
      grid.root.style.visibility = shown === null ? '' : 'hidden';
      message.replaceChildren(...shown === null ? [] :
        [span(shown.text), ...shown.note === undefined ? [] : [span(shown.note, 'datagrid-message-note')]]);
    });
    // the status line is there whenever the cards are, so none moves when an order starts or ends; a message instead
    // of the cards says it all
    self.effect(() => {
      status.hidden = state.message.value !== null;
      const cards = state.cards.value.length;
      count.textContent = `${cards.toLocaleString('en-US')} ${cards === 1 ? 'card' : 'cards'}`;
      const text = orderCaption(state.order.value);
      caption.textContent = text ?? '';
      order.hidden = text === null;
    });
    // auto scroll: the current row's card into view, scrolling the least, whenever its row of cards is not the one
    // last scrolled to; while it has no card that row is kept, so a return there scrolls nothing. It looks once the
    // task's changes are done (a card that leaves and comes back in one task moved nothing)
    let scrolledTo = -1;
    let looking = false;
    const follow = () => {
      looking = false;
      // closed since the look was asked for, or before the grid has a width (no rows of cards to scroll by)
      if (self.isDisposed || width.peek() === 0)
        return;
      const row = state.current.peek();
      const index = row < 0 ? -1 : state.cards.peek().indexOf(row);
      const line = Math.floor(index / Math.max(1, grid.columns.peek()));
      if (index >= 0 && line !== scrolledTo) {
        scrolledTo = line;
        grid.scrollToIndex(index);
        scrolledItself();
      }
    };
    self.effect(() => {
      state.current.value;
      state.cards.value;
      grid.columns.value;
      width.value;
      if (!looking) {
        looking = true;
        queueMicrotask(follow);
      }
    });
    // whatever the cards show changed, it is on the page once the effects above have run
    self.effect(() => {
      for (const shown of [state.cards, state.settings, state.changes, state.message, state.order, state.marked,
        state.current])
        shown.value;
      afterFlush(announce);
    });
    // once the grid has laid out: a write outside a batch runs the effects one by one, this one maybe first
    self.effect(() => {
      state.cards.value;
      state.settings.value;
      queueMicrotask(scrolledItself);
    });

    function redraw({column, rows}: CardChange): void {
      if (column !== null && !drawing.columns.has(column.name))
        return;
      // a new ID is a new key: the cards are found by index then
      if (rows === null || column === null || column.name === drawing.settings.headerColumn?.name) {
        grid.refresh();
        return;
      }
      const changed = new Set(rows);
      state.cards.peek().forEach((row, i) => {
        if (changed.has(row) && grid.cellAt(i) !== null)
          grid.refresh(idOf(row));
      });
    }

    return {root, grid, renderPending};
  }, {name: 'datagrid-cards'});
}

function drawingOf(settings: Settings, track: Drawing['track']): Drawing {
  const values = settings.lines.flatMap((line) => line.columns);
  const scaffolds = settings.structureColumn === null ? null : scaffoldColumn(settings.structureColumn);
  const dates = new Map(values.map((column) => [column, freshnessDateColumn(column, settings.freshnessTag)]));
  const columns = [settings.structureColumn, settings.headerColumn, scaffolds, ...values, ...dates.values()]
    .filter((column): column is DG.Column => column !== null);
  return {settings, scaffolds, dates, track, columns: new Set(columns.map((column) => column.name)),
    key: JSON.stringify([settings.structureColumn?.name, settings.headerColumn?.name, settings.cardWidth,
      settings.lines.map((line) => [line.label, line.columns.map((c) => c.name)]), scaffolds?.name,
      [...dates.values()].map((date) => date?.name), settings.curveSemType, settings.curveImageUrl])};
}

function card(row: number, drawing: Drawing, state: CardState): HTMLElement {
  const settings = drawing.settings;
  const el = div([
    settings.structureColumn === null ? div([], 'datagrid-row-gap') : structure(row, drawing),
    header(row, settings.headerColumn),
    ...settings.lines.map((line, i) => lineOf(row, line, i, drawing)),
  ], 'datagrid-card');
  on(el, 'click', (e: MouseEvent) => state.click(row, gestureOf(e)));
  // Ctrl+click on a Mac is a right-click to the browser: here it toggles the card, as Cmd+click does
  on(el, 'contextmenu', (e: MouseEvent) => {
    if (e.ctrlKey && e.button === 0) {
      e.preventDefault();
      e.stopPropagation();
      state.click(row, 'toggle');
    }
  });
  effect(() => {
    el.classList.toggle('datagrid-card-marked', state.marked.value.has(row));
    el.classList.toggle('datagrid-card-current', state.current.value === row);
  });
  return el;
}

function structure(row: number, drawing: Drawing): HTMLElement {
  const box = div([], 'datagrid-structure');
  const molecule = drawing.settings.structureColumn!.getString(row);
  if (molecule !== '') {
    const canvas = document.createElement('canvas');
    box.append(canvas);
    const scaffold = drawing.scaffolds?.getString(row) ?? '';
    const width = drawing.settings.cardWidth - 2 * STRUCTURE_PADDING;
    const height = STRUCTURE_HEIGHT - 2 * STRUCTURE_PADDING;
    Scope.ambient!.task((t) => drawing.track(draw(canvas, molecule, scaffold, width, height, false, t.signal)));
  }
  return box;
}

/** What a card draws for `molecule`: laid out on `scaffold`, its row's value of the scaffold column, when there is
 * one. */
export async function structureFor(molecule: string, scaffold: string): Promise<string> {
  return (scaffold === '' ? null : await structureMolblock(molecule, scaffold)) ?? molecule;
}

/** Draws `molecule` laid out on `scaffold` on `canvas`, `width` × `height` CSS pixels; `fit` makes it fill them.
 * Nothing is drawn once `signal` is aborted (the card or the tooltip went while the layout was worked out). */
async function draw(canvas: HTMLCanvasElement, molecule: string, scaffold: string, width: number, height: number,
  fit = false, signal?: AbortSignal): Promise<void> {
  const ratio = window.devicePixelRatio;
  const laidOut = await structureFor(molecule, scaffold);
  if (signal?.aborted)
    return;
  await drawStructure(canvas, laidOut, Math.max(1, width) * ratio, height * ratio, false, fit);
}

function header(row: number, column: DG.Column | null): HTMLElement {
  const text = column === null ? '' : valueText(column, row);
  if (text === '') {
    const missing = div([span('-', 'datagrid-missing')], 'datagrid-header');
    Tooltip.bind(missing, 'No data available');
    return missing;
  }
  const copy = iconButton('copy', (e) => {
    e.stopPropagation();
    navigator.clipboard.writeText(text).catch(() => grok.shell.warning(`The browser did not let "${text}" be copied`));
  }, {tooltip: 'Copy content'});
  copy.classList.add('datagrid-copy');
  const value = span(text, 'datagrid-header-value');
  Tooltip.bind(value, () => value.scrollWidth > value.clientWidth ? text : '');
  const el = div([value, copy], 'datagrid-header');
  // a cut ID, hovered, ends before the copy icon so its "…" shows; one that fits keeps its place
  on(el, 'pointerenter', () => value.classList.toggle('datagrid-header-cut', value.scrollWidth > value.clientWidth));
  return el;
}

/** A line of a card: the value, or a joined line's values side by side ("-" for an empty one) split by "/"; each in
 * its column's colour, a fresh one with a dot. A value hovered shows, beside it, the line's full text while the line
 * is cut, a molecule's drawing, or a curve's image (a note naming its id when the image does not load). */
function lineOf(row: number, line: Line, index: number, drawing: Drawing): HTMLElement {
  const joined = line.columns.length > 1;
  const texts = line.columns.map((column) => valueText(column, row));
  const parts = line.columns.flatMap((column, i) => [
    ...i > 0 ? [span('/', 'datagrid-separator')] : [],
    ...texts[i] === '' ? joined ? [span('-', 'datagrid-missing')] : [] : value(row, column, texts[i], drawing),
  ]);
  const el = div(parts, index % 2 === 1 ? 'datagrid-line datagrid-line-odd' : 'datagrid-line');
  const column = line.columns[0];
  const tooltipText = joined ? texts.map((text) => text || '-').join('/') : texts[0];
  if (tooltipText === '' || (joined && texts.every((text) => text === '')))
    return el;
  const owner = Scope.ambient!;
  // each value's tooltip opens at it, the text only while the line cuts it, a molecule or a curve always
  const cut = () => el.scrollWidth > el.clientWidth ? tooltipText : '';
  const content = () => {
    if (joined)
      return cut();
    if (column.semType === DG.SEMTYPE.MOLECULE) {
      const canvas = document.createElement('canvas');
      canvas.className = 'datagrid-tooltip-image';
      owner.task((t) => draw(canvas, column.getString(row), drawing.scaffolds?.getString(row) ?? '',
        TOOLTIP_PICTURE_SIZE, TOOLTIP_PICTURE_SIZE, true, t.signal));
      return canvas;
    }
    const url = curveImageUrl(column, row, drawing.settings);
    if (url === null)
      return cut();
    const image = document.createElement('img');
    image.className = 'datagrid-tooltip-image';
    image.width = image.height = TOOLTIP_PICTURE_SIZE;
    image.onerror = () => image.replaceWith(`Curve image unavailable for ${tooltipText}`);
    image.src = url;
    return image;
  };
  for (const anchor of el.querySelectorAll<HTMLElement>('.datagrid-value'))
    Tooltip.bind(anchor, content);
  return el;
}

function value(row: number, column: DG.Column, text: string, drawing: Drawing): HTMLElement[] {
  const el = span(text, 'datagrid-value');
  el.style.color = valueColor(column, row) ?? '';
  const dates = drawing.dates.get(column);
  const fresh = dates ? freshnessTooltip(dates, row) : null;
  if (fresh === null)
    return [el];
  const dot = span('', 'datagrid-fresh');
  Tooltip.bind(dot, fresh);
  return [el, dot];
}
