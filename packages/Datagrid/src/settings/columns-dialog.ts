import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {BoolInput, ConfirmDialogOptions, Dialog, Form, Menu, Owner, RecordsInput, Signal, TextInput, TypeAhead,
  computed, confirmDialog, effect, iconButton, link, on, signal} from '@datagrok-libraries/u2';
import {ColumnLine} from '../model';
import {packageSettings} from '../package-instance';
import {ColumnChoice, columnChoices, columnLine, defaultLabel, joinLine, labelOf, parseLines, pruneLines,
  renameColumn, serializeLines, splitLine} from './column-lines';
import {PropValues, effectiveSettings, tableDefaults} from './settings';

/** The Columns dialog open per viewer: a closed one leaves it. */
export const openColumnsDialogs = new WeakMap<DG.Viewer, Dialog>();

/** The property grid's editor of `columns` (`editor: '_Datagrid:editColumns'`): the Columns dialog over the lines of
 * the viewer whose look `source` is, whose OK writes the property once through `prop` when it changed, empty for the
 * table's defaults. A viewer has one: pressed again, the editor brings the open one to the front. */
export function editColumns(source: unknown, prop: DG.Property): Dialog {
  const viewer = viewerOf(source);
  const open = openColumnsDialogs.get(viewer);
  if (open?.isOpen.peek())
    return open.show();
  const df = viewer.dataFrame;
  const look = viewer.getOptions().look as Partial<PropValues>;
  const dialog = showColumnsDialog(df, parseLines(prop.get(source)), (edited, followsDefaults) => {
    const value = followsDefaults ? '' : serializeLines(edited);
    if (value !== prop.get(source))
      prop.set(source, value);
  }, {defaults: tableDefaults(look, df, packageSettings()),
    groupTag: effectiveSettings(look, packageSettings()).columnGroupTag,
    owner: ((viewer as {attachment?: Owner | null}).attachment ?? viewer) as Owner});
  openColumnsDialogs.set(viewer, dialog);
  dialog.onClose(() => {
    if (openColumnsDialogs.get(viewer) === dialog)
      openColumnsDialogs.delete(viewer);
  });
  return dialog;
}

/** The open viewer whose look is `look`: the current object is not it in a detached property grid. A JS viewer
 * answers itself as its property target, so the look is read through a plain viewer over the same handle. */
function viewerOf(look: unknown): DG.Viewer {
  for (const view of grok.shell.tableViews) {
    for (const viewer of view.viewers) {
      if (new DG.Viewer(viewer.dart).propertyTarget === look)
        return viewer;
    }
  }
  throw new Error('The Columns editor found no open Datagrid with these properties');
}

interface ColumnsDialogOptions {
  /** The table's default lines, shown when `lines` is null and by "Use the table's defaults". */
  defaults?: ColumnLine[];
  /** The column tag whose values group the picker's columns; none groups them. */
  groupTag?: string;
  /** The dialog closes with it. */
  owner?: Owner;
}

/** The Columns dialog over `lines` of `df`, or over the table's defaults when `lines` is null: OK hands the edited
 * lines to `onOK`, and whether they are the defaults it follows (it opened on them, or the user went back to them,
 * and they are unchanged); CANCEL, ✕ and Escape drop them. */
export function showColumnsDialog(df: DG.DataFrame, lines: ColumnLine[] | null,
  onOK: (lines: ColumnLine[], followsDefaults: boolean) => void, options: ColumnsDialogOptions = {}): Dialog {
  const defaults = options.defaults ?? [];
  const edited = signal(pruneLines(lines ?? defaults, df));
  const following = signal(lines === null);
  const defaultJson = serializeLines(pruneLines(defaults, df));
  const followsDefaults = computed(() => following.value && serializeLines(edited.value) === defaultJson);
  const dialog = new Dialog('Columns', {name: 'columns'});
  dialog.subscribe(df.onColumnNameChanged, (e: {args: {oldName: string, newName: string}}) => {
    edited.value = renameColumn(edited.peek(), e.args.oldName, e.args.newName);
  });
  return dialog
    .add(() => {
      const allExported = computed(() => edited.value.every((line) => line.export !== false));
      const exportAll = link(computed(() => allExported.value ? 'Export none' : 'Export all'), () => {
        const exported = !allExported.peek();
        edited.value = edited.peek().map((line) => ({...line, export: exported}));
      });
      const useDefaults = link('Use the table\'s defaults', () => {
        edited.value = pruneLines(defaults, df);
        following.value = true;
      });
      effect(() => exportAll.hidden = edited.value.length === 0);
      effect(() => useDefaults.hidden = followsDefaults.value);
      return new Form({layout: 'tall'}).addElement(columnPicker(df, edited, options.groupTag ?? '').root)
        .add(linesInput(edited, dialog)).addButtons((row) => row.append(exportAll, useDefaults));
    })
    .onOK(() => onOK(edited.peek().map((line) => columnLine(line.columns, line.label, line.export !== false)),
      followsDefaults.peek()))
    .show({width: 480, owner: options.owner});
}

/** Finds columns by name (or group, under which they are listed when there is a group tag) and adds each pick as a
 * line of its own; the query stays for the next pick, and what was taken leaves the list. */
function columnPicker(df: DG.DataFrame, lines: Signal<ColumnLine[]>, groupTag: string): TypeAhead<ColumnChoice> {
  const picker = new TypeAhead<ColumnChoice>({
    source: async (query) => {
      const used = new Set(lines.peek().flatMap((line) => line.columns));
      const text = query.trim().toLowerCase();
      return columnChoices(df, groupTag).filter((choice) => !used.has(choice.column) &&
        (choice.column.toLowerCase().includes(text) || choice.group.toLowerCase().includes(text)));
    },
    itemText: (choice) => choice.column,
    groupOf: groupTag ? (choice) => choice.group : undefined,
    keepQuery: true,
    placeholder: 'Find and add columns',
    label: 'Find and add columns',
    debounceMs: 0,
    // the lines are assigned, not add()ed, since add() takes the focus from the search box to the new row
    onPick: (choice) => {
      lines.value = [...lines.peek(), {columns: [choice.column]}];
    },
  });
  // a click opens the list; openOnFocus would open it as the dialog focuses the box, over the lines
  on(picker.root, 'click', () => {
    if (!picker.isOpen.peek())
      picker.open();
  });
  return picker;
}

/** One row per line: a drag to reorder, or onto another line to join them; the label edited in place (a renamed
 * line shows its columns beside it), an Export check, the line's actions and its removal. What would discard a
 * joined line or a custom label asks first, over `dialog`. */
function linesInput(lines: Signal<ColumnLine[]>, dialog: Dialog): RecordsInput<ColumnLine> {
  // a column belongs to one line, so its first column finds the line again after an edit replaced the record
  const indexOf = (line: ColumnLine) => lines.peek().findIndex((other) => other.columns[0] === line.columns[0]);
  const ask = (options: ConfirmDialogOptions) => confirmDialog({...options, modal: true, owner: dialog});

  const labelInput = (label: string | undefined, line: ColumnLine): TextInput => {
    const original = defaultLabel(line.columns);
    const text = signal(label ?? original);
    const input = new TextInput({inline: true, bind: text, required: true,
      postfix: computed(() => text.value.trim() === original ? '' : original)});
    const custom = () => {
      const typed = text.peek().trim();
      return typed === '' || typed === original ? null : typed;
    };
    const restore = () => {
      const typed = custom();
      if (typed === null) {
        text.value = original;
        return;
      }
      return ask({title: 'Restore original label', name: 'restore-label',
        message: `Replace "${typed}" with "${original}"?`, detail: 'The custom label is discarded.',
        confirmText: 'Restore', onConfirm: () => {
          text.value = original;
        }});
    };
    const split = () => {
      const at = indexOf(line);
      const parts = splitLine([lines.peek()[at]], 0);
      records.remove(at);
      // added last to first, so the focus ends in the first of them
      parts.reverse().forEach((part) => records.add(part, at));
    };
    const menu = () => {
      const others = lines.peek().map((other, i) => ({other, i})).filter(({i}) => i !== indexOf(line));
      const actions = new Menu();
      if (others.length === 0)
        actions.item('Join with', () => {}, {disabled: 'There is no other line to join'});
      else {
        actions.group('Join with');
        for (const {other, i} of others) {
          actions.item(labelOf(other), () => {
            records.combineRows(indexOf(line), i);
          });
        }
        actions.endGroup();
      }
      actions.item('Split', () => {
        const typed = custom();
        if (typed === null)
          return split();
        // split once the question has closed and given the focus back, so the focus ends in the first part
        ask({title: 'Split line', name: 'split-line', message: `Split "${typed}" into its columns?`,
          detail: 'The custom label is discarded.', confirmText: 'Split'}).then((confirmed) => {
          if (confirmed)
            split();
        });
      }, {disabled: line.columns.length > 1 ? null : 'Only a joined line splits'});
      actions.item('Restore original label', restore,
        {disabled: computed(() => text.value.trim() === original ? 'The label is the original one' : null)});
      return actions;
    };
    input.addOptions(iconButton('ellipsis-v', () => {}, {tooltip: 'Line actions', menu}));
    return input;
  };

  const records = new RecordsInput<ColumnLine>({
    name: 'lines',
    bind: lines,
    label: computed(() => `Columns (${lines.value.reduce((n, line) => n + line.columns.length, 0)})`),
    orderable: true,
    allowAdd: false,
    keyOf: (line) => defaultLabel(line.columns),
    rowName: (line) => defaultLabel(line.columns),
    combine: joinLine,
    confirmRemove: (line) => line.columns.length === 1 || ask({title: 'Remove line', name: 'remove-line',
      message: `Remove "${labelOf(line)}"?`, detail: `Its ${line.columns.length} joined columns leave the cards.`,
      confirmText: 'Remove', destructive: true}),
    columns: [
      {name: 'label', header: 'Label', input: labelInput},
      {name: 'export', header: 'Export', width: '44px',
        input: (exported) => new BoolInput({inline: true, value: exported !== false})},
    ],
  });
  return records;
}
