import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {computed, Dialog, FilterBuilder, Filters, iconButton, signal} from '@datagrok-libraries/u2';
import type {FilterCondition, FilterGroup, FilterNode, FilterScalar, FilterSchema, FilterValue}
  from '@datagrok-libraries/u2';
import {FilterSchemas} from '@datagrok-libraries/u2/dg';
import {AddNewColumnDialog} from '../dialogs/add-new-column';
import type {FormulaInput} from './formula-input';

const COMPARISONS: Record<string, string> = {'=': 'Eq', '!=': 'NotEq', '>': 'Greater', '>=': 'NotSmaller',
  '<': 'Smaller', '<=': 'NotGreater'};
const TEXT_TESTS: Record<string, string> = {like: 'Contains', starts: 'StartsWith', ends: 'EndsWith'};
/** The builder's operators that a formula computes the same way. */
const OPERATORS = [...Object.keys(COMPARISONS), 'between', 'in', 'not in', ...Object.keys(TEXT_TESTS), 'is null',
  'is not null'];
/** The columns a formula compares, with what `typeof` says of the values their editors give. */
const TYPES: Record<string, string> = {[DG.COLUMN_TYPE.STRING]: 'string', [DG.COLUMN_TYPE.INT]: 'number',
  [DG.COLUMN_TYPE.FLOAT]: 'number', [DG.COLUMN_TYPE.BOOL]: 'boolean', [DG.COLUMN_TYPE.DATE_TIME]: 'object'};

/** The columns and operators a formula can express. A semantic type is left out: its own operators have no formula;
 * so is a column with a dot in its name, which u2 reads as a path into another table. */
export function formulaSchema(table: DG.DataFrame): FilterSchema {
  const schema = FilterSchemas.forDataFrame(table);
  return {
    ...schema,
    properties: schema.properties.filter((p) => p.type! in TYPES && !p.name.includes('.'))
      .map((p) => ({name: p.name, type: p.type})),
    // a bool cell is never empty, and "not true" is "false"
    operators: (prop, offered) => offered.filter((o) =>
      prop.type === DG.COLUMN_TYPE.BOOL ? o.id === '=' : OPERATORS.includes(o.id)),
  };
}

function literal(value: FilterScalar): string {
  if (!(value instanceof Date))
    return JSON.stringify(value);
  // local parts: the day and time that the date editor shows
  const parts = [value.getFullYear(), value.getMonth() + 1, value.getDate(), value.getHours(), value.getMinutes(),
    value.getSeconds(), value.getMilliseconds()];
  return parts.slice(3).some((part) => part !== 0) ? `DateTime(${parts.join(', ')})` :
    `Date(${parts.slice(0, 3).join(', ')})`;
}

/** The condition as a formula, and whether it is two terms joined by `&&`. */
function writeCondition(c: FilterCondition): [string, boolean] {
  const column = AddNewColumnDialog.columnReference(c.property, false);
  // a formula does not order dates, so the sign of their difference does
  const compare = (sign: string, value: FilterScalar) => value instanceof Date && sign !== '==' && sign !== '!=' ?
    `DateDiff(${column}, ${literal(value)}) ${sign} 0` : `${column} ${sign} ${literal(value)}`;
  // an empty cell passes `!=` in a formula, and none of the builder's conditions
  const guarded = (test: string): [string, boolean] => [`IsNotEmpty(${column}) && ${test}`, true];
  const list = () => `${column} in [${(c.value as FilterScalar[]).map(literal).join(', ')}]`;
  switch (c.operator) {
  case 'is null': return [`IsEmpty(${column})`, false];
  case 'is not null': return [`IsNotEmpty(${column})`, false];
  case 'in': return [list(), false];
  case 'not in': return guarded(`!(${list()})`);
  case '!=': return guarded(compare('!=', c.value as FilterScalar));
  case 'between': {
    const [low, high] = c.value as FilterScalar[];
    return [`${compare('>=', low)} && ${compare('<=', high)}`, true];
  }
  }
  // the builder's text tests ignore case
  return c.operator in TEXT_TESTS ?
    [`${TEXT_TESTS[c.operator]}(ToLowerCase(${column}), ${literal(String(c.value).toLowerCase())})`, false] :
    [compare(c.operator === '=' ? '==' : c.operator, c.value as FilterScalar), false];
}

function write(node: FilterNode, nested: boolean): string {
  if (!Filters.isGroup(node)) {
    const [text, joined] = writeCondition(node);
    return nested && joined ? `(${text})` : text;
  }
  const many = node.nodes.length > 1;
  const text = node.nodes.map((n) => write(n, many || nested && !node.not)).join(node.op === 'and' ? ' && ' : ' || ');
  return node.not ? `!(${text})` : nested && many ? `(${text})` : text;
}

/** The formula of a tree that {@link treeProblem} accepts. */
export function toFormula(tree: FilterGroup, schema: FilterSchema): string {
  return write(Filters.pruneInvalid(tree, schema, 'dataframe'), false);
}

/** Why the tree has no formula, or null. A tree read from a formula may hold what the builder's rows never do:
 * an operator that is not offered, or a value of another type. */
function treeProblem(tree: FilterGroup, schema: FilterSchema): string | null {
  const conditions: FilterCondition[] = [];
  Filters.walk(tree, (n) => !Filters.isGroup(n) && conditions.push(n));
  if (conditions.length === 0)
    return 'Add a condition';
  const values = conditions.map((c) => [c.value ?? []].flat());
  const offered = conditions.every((c, i) => {
    const prop = schema.properties.find((p) => p.name === c.property);
    return prop && schema.operators!(prop, Filters.operators.for(prop)).some((o) => o.id === c.operator) &&
      values[i].every((value) => typeof value === TYPES[prop.type!]);
  });
  return Filters.validate(tree, schema, 'dataframe')[0]?.message ??
    (values.flat().some(Filters.isSpan) ? 'A relative date has no formula: pick a date' :
      offered ? null : 'A condition has no formula');
}

const isCall = (x: unknown, ...names: string[]): x is DG.FuncCall =>
  x instanceof DG.FuncCall && (names.length === 0 || names.includes(x.func.name));
const args = (call: DG.FuncCall): unknown[] => call.func.inputs.map((p) => call.inputs[p.name]);

function condition(column: unknown, operator: string, value?: unknown): FilterCondition | null {
  return isCall(column, 'GetCurrentRowField') ? Filters.cond(args(column)[0] as string, operator,
    value as FilterValue) : null;
}

function readCondition(call: DG.FuncCall): FilterCondition | null {
  const name = call.func.name;
  const [a, b] = args(call);
  if (name === 'IsEmpty' || name === 'IsNotEmpty')
    return condition(a, name === 'IsEmpty' ? 'is null' : 'is not null');
  if (name === 'In' && isCall(b, 'Ret'))
    return condition(a, 'in', args(b)[0]);
  const textTest = Object.keys(TEXT_TESTS).find((id) => TEXT_TESTS[id] === name);
  if (textTest !== undefined)
    return isCall(a, 'ToLowerCase') ? condition(args(a)[0], textTest, b) : null;
  const comparison = Object.keys(COMPARISONS).find((id) => COMPARISONS[id] === name);
  if (comparison === undefined)
    return null;
  const [left, right] = isCall(a, 'DateDiff') && b === 0 ? args(a) : [a, b];
  if (!isCall(right, 'Date', 'DateTime'))
    return condition(left, comparison, right);
  const [year, month, day, hours = 0, minutes = 0, seconds = 0, milliseconds = 0] = args(right) as number[];
  return condition(left, comparison, new Date(year, month - 1, day, hours, minutes, seconds, milliseconds));
}

/** A condition written as two terms: a guarded `!=` or "not in", and `between`. */
function readPair(call: DG.FuncCall): FilterCondition | null {
  const [a, b] = args(call);
  const negated = isCall(b, 'Not') ? args(b)[0] : null;
  const first = isCall(a) ? readCondition(a) : null;
  const second = isCall(negated ?? b) ? readCondition((negated ?? b) as DG.FuncCall) : null;
  if (call.func.name !== 'And' || !first || !second || first.property !== second.property)
    return null;
  if (first.operator === 'is not null' && second.operator === (negated ? 'in' : '!='))
    return {...second, operator: negated ? 'not in' : '!='};
  return first.operator === '>=' && second.operator === '<=' && !negated ?
    Filters.cond(first.property, 'between', [first.value, second.value] as FilterValue) : null;
}

/** The terms of `a && b && c`, which the parser nests to the left. */
function terms(call: DG.FuncCall): (FilterNode | null)[] {
  const [a, b] = args(call);
  return [...(isCall(a, call.func.name) && !readPair(a) ? terms(a) : [read(a)]), read(b)];
}

function read(x: unknown): FilterNode | null {
  if (!isCall(x))
    return null;
  if (x.func.name === 'Not') {
    const inner = read(args(x)[0]);
    return !inner ? null : Filters.isGroup(inner) && !inner.not ? {...inner, not: true} :
      Filters.group('and', [inner], {not: true});
  }
  if (x.func.name !== 'And' && x.func.name !== 'Or')
    return readCondition(x);
  const nodes = readPair(x) ?? terms(x);
  return !Array.isArray(nodes) ? nodes : nodes.includes(null) ? null :
    Filters.group(x.func.name === 'And' ? 'and' : 'or', nodes as FilterNode[]);
}

function same(a: unknown, b: unknown): boolean {
  if (isCall(a) && isCall(b))
    return a.func.name === b.func.name && same(args(a), args(b));
  return Array.isArray(a) && Array.isArray(b) ? a.length === b.length && a.every((x, i) => same(x, b[i])) : a === b;
}

/** The tree of a formula that the builder writes, in any spelling of it; null for any other formula. */
export function fromFormula(formula: string, table: DG.DataFrame): FilterGroup | null {
  const call = grok.functions.parse(formula);
  const node = read(call);
  if (!node)
    return null;
  const tree = Filters.isGroup(node) ? node : Filters.group('and', [node]);
  const schema = formulaSchema(table);
  // what the reading left out, such as a missing guard, shows as another formula
  return treeProblem(tree, schema) === null && same(call, grok.functions.parse(toFormula(tree, schema))) ? tree : null;
}

/** Opens the builder on the formula of `input`; a new one starts with a condition on the `seed` column. */
function buildFormula(table: DG.DataFrame, input: FormulaInput, seed: string | undefined, entered?: () => void): void {
  const schema = formulaSchema(table);
  const seeded = schema.properties.some((p) => p.name === seed) ? [Filters.cond(seed!, '=')] : [];
  const initial = input.peek().trim() === '' ? Filters.group('and', seeded) : fromFormula(input.peek(), table);
  // the button follows the text, and the table may have changed under it
  if (!initial)
    return;
  const tree = signal(initial);
  const dialog = new Dialog('Build a condition', {name: 'formula-builder'});
  dialog.add(() => new FilterBuilder({schema, bind: tree, target: 'dataframe', inline: true,
    mode: Filters.isFlat(initial) ? 'simple' : 'advanced'}));
  dialog.build(() => {
    const problem = computed(() => treeProblem(tree.value, schema));
    dialog.status(computed(() => problem.value === null ? toFormula(tree.value, schema) : null))
      .okDisabled(problem, {footer: true});
  });
  // modal: the field must not change, or go, under the dialog
  dialog.onOK(() => {
    input.value = toFormula(tree.peek(), schema);
    entered?.();
  }).show({width: 700, resizable: true, modal: true});
}

/** The button of a formula field that opens the builder. It is off on a formula that the builder does not write. */
export function builderButton(table: DG.DataFrame, input: FormulaInput, seed?: string,
  entered?: () => void): HTMLButtonElement {
  return iconButton('sliders-h', () => buildFormula(table, input, seed, entered), {
    tooltip: 'Build from conditions',
    disabled: computed(() => input.value.trim() === '' || fromFormula(input.value, table) ? null :
      'Not written by the builder: edit it as text'),
  });
}
