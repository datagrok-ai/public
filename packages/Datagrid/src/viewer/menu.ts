import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {MODES} from '../model';
import {CardState} from './card-state';
import {Move} from './card-rows';
import {extractRows} from './extract';

/** What the menu asks of the viewer beyond its cards. */
interface MenuHost {
  orderBy(): void;
  /** Saves the cards of `rows` to PowerPoint, an export the viewer owns. */
  exportCards(rows: readonly number[]): void;
}

const MOVES: [string, Move][] = [['Move to top', 'top'], ['Move to bottom', 'bottom'], ['Move up', 'up'],
  ['Move down', 'down']];

/** Adds the cards' items to the viewer's context menu (the platform's, with its own viewer items after them): moves,
 * deselecting, order, PowerPoint and extracts, with the counts, and the reasons of what is off now. */
export function addCardItems(menu: DG.Menu, state: CardState, host: MenuHost): void {
  const cards = state.cards.peek();
  const marked = state.markedRows();
  const cherryPick = state.settings.peek().mode === MODES.cherryPick;
  const what = cherryPick ? 'picked' : 'selected';
  const count = (n: number) => n > 0 ? ` (${n})` : '';
  const noneMarked = marked.length > 0 ? null : cherryPick ? 'Click a card to pick it first' :
    'Click a card to select it first';
  const noCards = cards.length > 0 ? null : 'There are no cards';
  // added before the platform's own viewer items, so in an unordered place they come first
  const item = (label: string, run: () => void, off: string | null) =>
    menu.item(label, run, null, {isEnabled: () => off});
  for (const [label, where] of MOVES)
    item(label, () => state.move(where), noneMarked);
  menu.separator();
  if (cherryPick) {
    item(`Deselect picked rows${count(marked.length)}`, () => state.removePicked(), noneMarked);
    menu.separator();
  }
  item('Order by...', () => host.orderBy(), noCards);
  item('Reset order', () => state.resetOrder(),
    state.order.peek().kind === 'source' ? 'The cards are in their usual order' : null);
  menu.separator();
  item(`Export all to PowerPoint${count(cards.length)}`, () => host.exportCards(cards), noCards);
  item(`Export ${what} to PowerPoint${count(marked.length)}`, () => host.exportCards(marked), noneMarked);
  item(`Extract all to new table${count(cards.length)}`, () => extract(state, cards, 'cards'), noCards);
  item(`Extract ${what} to new table${count(marked.length)}`, () => extract(state, marked, what), noneMarked);
  menu.separator();
}

/** Opens the cards of `rows` (in card order) as a new table, every column of the viewer's table, in a view of its
 * own: "SPGI (picked)", "(selected)" or "(cards)". */
function extract(state: CardState, rows: readonly number[], what: string): void {
  grok.shell.addTableView(extractRows(state.df, rows, `${state.df.name} (${what})`));
}
