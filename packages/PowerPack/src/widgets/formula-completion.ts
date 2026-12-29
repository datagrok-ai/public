import * as DG from 'datagrok-api/dg';
import {insertCompletionText, pickedCompletion} from '@codemirror/autocomplete';
import type {Completion, CompletionContext, CompletionResult, CompletionSource} from '@codemirror/autocomplete';
import type {EditorView} from '@codemirror/view';
import {AddNewColumnDialog} from '../dialogs/add-new-column';

const MAX_VALUES = 100;

/** As core's `FormulaMask.isFormula` tells a formula from a pattern of the column's values. */
export const isFormula = (text: string): boolean => text.includes('${') || text.includes('$[');

/** Completes a formula: columns after `$`, and functions, or the given `words`, anywhere else but in quotes. */
export function formulaCompletion(getTable: () => DG.DataFrame | null, words?: string[]): CompletionSource {
  let options: Completion[] | undefined;
  return (context) => AddNewColumnDialog.isInQuotes(context.state.doc.toString(), context.pos) ? null :
    completeColumn(context, getTable()) ??
      completeWord(context, options ??= words?.map((label) => ({label, type: 'constant'})) ?? functionOptions());
}

/** Completes a conditional coloring rule: as a formula if it is one (or on Ctrl+Space), otherwise columns after `$`
 * and the values of a text column. */
export function ruleCompletion(column: DG.Column): CompletionSource {
  const completeFormula = formulaCompletion(() => column.dataFrame);
  let categories: string[] = [];
  let version = -1;
  // reading the categories decodes them all when the column keeps them compressed
  const getCategories = () => {
    if (version !== column.version) {
      version = column.version;
      categories = column.categories;
    }
    return categories;
  };
  return (context) => isFormula(context.state.doc.toString()) ||
    context.explicit && column.type !== DG.COLUMN_TYPE.STRING ? completeFormula(context) :
    completeColumn(context, column.dataFrame) ?? completeValue(context, column, getCategories);
}

function completeColumn(context: CompletionContext, table: DG.DataFrame | null): CompletionResult | null {
  const ref = context.matchBefore(/\$(?:[{[][^}\]]*|\w*)/);
  if (!ref)
    return null;
  const bracket = /^\$[{[]/.test(ref.text) ? ref.text[1] : '';
  const call = /(\w+)\(\s*$/.exec(context.state.sliceDoc(0, ref.from))?.[1].toLowerCase();
  const wholeColumn = bracket ? bracket === '[' : Object.values(DG.AGG).includes(call as DG.AGG);
  const names = table?.columns.names().filter((name) => !name.startsWith('~')) ?? [];
  return {
    from: ref.from + 1 + bracket.length,
    options: names.map((name) => ({label: name, type: 'variable',
      apply: (view: EditorView, completion: Completion, _from: number, to: number) => {
        const closing = bracket === '[' ? ']' : '}';
        const end = bracket && view.state.sliceDoc(to, to + 1) === closing ? to + 1 : to;
        const reference = AddNewColumnDialog.columnReference(name, wholeColumn);
        view.dispatch({...insertCompletionText(view.state, reference, ref.from, end),
          annotations: pickedCompletion.of(completion)});
      }})),
  };
}

// typed in full, these can end a formula: Enter would replace them with a function of the same letters
const COMPLETE = /^(true|false|null|pi|e|row|end|\d.*)$/i;

function completeWord(context: CompletionContext, options: Completion[]): CompletionResult | null {
  const word = context.matchBefore(/[\w:]+/);
  if (word && !context.explicit && COMPLETE.test(word.text))
    return null;
  return word || context.explicit ? {from: word?.from ?? context.pos, options,
    validFor: (text) => /^[\w:]*$/.test(text) && !COMPLETE.test(text)} : null;
}

function completeValue(context: CompletionContext, column: DG.Column,
  getCategories: () => string[]): CompletionResult | null {
  const typed = context.state.sliceDoc(0, context.pos).toLowerCase();
  if (column.type !== DG.COLUMN_TYPE.STRING || !typed && !context.explicit)
    return null;
  const values: string[] = [];
  for (const value of getCategories()) {
    if (value && !isFormula(value) && value.toLowerCase().startsWith(typed) && values.push(value) === MAX_VALUES)
      break;
  }
  // Enter takes the first one
  values.sort((a, b) => Number(b.toLowerCase() === typed) - Number(a.toLowerCase() === typed));
  const to = context.state.doc.length;
  return {from: 0, to, filter: false, options: values.map((label) => ({label, type: 'text'}))};
}

function functionOptions(): Completion[] {
  return AddNewColumnDialog.formulaFunctions().map((func) => {
    const label = AddNewColumnDialog.formulaName(func);
    return {
      label, type: 'function', info: func.description || undefined,
      detail: `(${func.inputs.map((p) => p.name).join(', ')})`,
      apply: (view: EditorView, completion: Completion, from: number, to: number) =>
        view.dispatch({changes: {from, to, insert: `${label}()`},
          selection: {anchor: from + label.length + (func.inputs.length ? 1 : 2)},
          annotations: pickedCompletion.of(completion)}),
    };
  });
}
