import * as DG from 'datagrok-api/dg';
import {ChoiceInput, ChoiceItem, Dialog, Form, Owner, RadioInput, TextArea, computed, div, effect, span}
  from '@datagrok-libraries/u2';
import {Settings} from '../model';
import {columnChoices} from '../settings/column-lines';
import {CardState} from './card-state';
import {orderByIds, parseIds, textOf} from './card-rows';

const BY_COLUMN = 'By column';
const BY_IDS = 'By IDs';
const ASCENDING = 'Ascending';
// the viewer's Columns property: the lines the cards show
const LINES_GROUP = 'Columns';
const OTHER_COLUMNS = 'Other columns';

/** The Order by dialog open per viewer, by its cards: a closed one leaves it. */
export const openOrderByDialogs = new WeakMap<CardState, Dialog>();

/** "Order by": the cards sorted by a line or any column, ascending or descending, or the cards of typed IDs first,
 * in the order typed. IDs no card has are named before OK. A viewer has one: chosen again, the open one comes to the
 * front. */
export function orderByDialog(state: CardState, owner: Owner): Dialog {
  const open = openOrderByDialogs.get(state);
  if (open?.isOpen.peek())
    return open.show();
  const settings = state.settings.peek();
  const choices = sortChoices(settings, state.df);
  const items: ChoiceItem[] = [...choices].map(([value, {label, group}]) => ({value, label, group}));
  const by = new RadioInput({label: 'Order', items: [BY_COLUMN, BY_IDS], value: BY_COLUMN});
  const byColumn = computed(() => by.value === BY_COLUMN);
  const column = new ChoiceInput({label: 'Column', items, value: choices.keys().next().value ?? null,
    nullable: false, visible: byColumn});
  const direction = new RadioInput({label: 'Direction', items: [ASCENDING, 'Descending'], value: ASCENDING,
    visible: byColumn});
  const ids = new TextArea({label: 'IDs', rows: 6, visible: computed(() => !byColumn.value),
    placeholder: 'IDs separated by spaces, commas, semicolons or new lines'});
  const idOf = textOf(settings.headerColumn);
  const typed = computed(() => parseIds(ids.value));
  const unknown = computed(() => orderByIds(state.cards.peek(), idOf, typed.value).unknown);

  const missing = computed(() => byColumn.value ? [] : unknown.value);
  const dialog = new Dialog('Order by')
    .add(() => {
      // in full under the box, however many, each ID kept whole across lines (the footer's status is cut at two)
      const notFound = div([], 'datagrid-not-found');
      effect(() => {
        notFound.hidden = missing.value.length === 0;
        notFound.replaceChildren(...missing.value.length === 0 ? [] : ['Not found: ',
          ...missing.value.flatMap((id, i) => [...i > 0 ? [', '] : [], span(id, 'datagrid-not-found-id')])]);
        // starting where the box does, as an input's message: u2 names no property for its form's label column
        if (!notFound.hidden) {
          const indent = ids.box.getBoundingClientRect().left - notFound.getBoundingClientRect().left;
          notFound.style.paddingLeft = `${Math.max(0, indent)}px`;
        }
      });
      return new Form().addAll([by, column, direction, ids]).addElement(notFound);
    })
    .okDisabled(computed(() => {
      if (byColumn.value)
        return column.value === null ? 'Choose a column' : null;
      if (typed.value.length === 0)
        return 'Type the IDs to put first';
      return unknown.value.length === typed.value.length ? 'No card has these IDs' : null;
    }), {footer: true})
    .status(computed(() => missing.value.length === 0 ? null :
      `${missing.value.length} ${missing.value.length === 1 ? 'ID' : 'IDs'} not found`))
    .onOK(() => {
      if (!byColumn.value) {
        state.orderByIds(typed.peek());
        return;
      }
      const {label, columns} = choices.get(column.value!)!;
      state.sortBy({label, columns, ascending: direction.value === ASCENDING});
    }, {text: 'ORDER'})
    .show({width: 360, owner});
  openOrderByDialogs.set(state, dialog);
  dialog.onClose(() => {
    if (openOrderByDialogs.get(state) === dialog)
      openOrderByDialogs.delete(state);
  });
  return dialog;
}

interface SortChoice {
  label: string;
  group: string;
  columns: string[];
}

/** What the cards can be sorted by, by item key: the card's lines first, then every other column, grouped as the
 * Columns picker groups them (by the column group tag), else together. */
function sortChoices(settings: Settings, df: DG.DataFrame): Map<string, SortChoice> {
  const lines = settings.lines;
  const shown = new Set(lines.filter((line) => line.columns.length === 1).map((line) => line.columns[0].name));
  return new Map([
    ...lines.map((line, i): [string, SortChoice] =>
      [`line ${i}`, {label: line.label, group: LINES_GROUP, columns: line.columns.map((c) => c.name)}]),
    ...columnChoices(df, settings.columnGroupTag).filter((choice) => !shown.has(choice.column))
      .map((choice): [string, SortChoice] => [`column ${choice.column}`,
        {label: choice.column, group: choice.group || OTHER_COLUMNS, columns: [choice.column]}]),
  ]);
}
