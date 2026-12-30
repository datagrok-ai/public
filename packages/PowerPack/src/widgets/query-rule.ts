import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {computed, Dialog, FilterBuilder, Filters, Input, signal} from '@datagrok-libraries/u2';
import type {FilterCondition, FilterGroup, FilterScalar, FilterSchema, InputOptions, Signal}
  from '@datagrok-libraries/u2';
import {FilterSchemas, toBitSet} from '@datagrok-libraries/u2/dg';
import {OperatorSets} from '../filter/operator-sets';
import type {Validate} from './formula-input';

// A color rule that is a query of the filter builder: this and the condition tree as JSON. Core knows the same prefix
// (`QueryMask`), reads the columns from the tree, and shows the `text` of each condition.
const PREFIX = 'query:';

let openBuilder: Dialog | null = null;

/** The text of a query rule, as core shows it in legends. */
export type DescribeQuery = (pattern: string) => string;

export const isQuery = (pattern: string): boolean => pattern.startsWith(`${PREFIX}{`);

let lastRun: Promise<unknown> = Promise.resolve();

/** The rows that match the tree of a query rule. One at a time: Chem drops a substructure search of a column, with no
 * error, when another one starts on it. */
export function queryRows(table: DG.DataFrame, query: string): Promise<DG.BitSet> {
  const run = lastRun.then(async () => {
    await OperatorSets.discover();
    // a datetime cell is a time with no zone, held as if it were UTC: so are the dates of a rule and the current time
    const now = new Date();
    now.setTime(now.getTime() - now.getTimezoneOffset() * 60000);
    return toBitSet(table, Filters.fromJson(JSON.parse(query)), {now});
  });
  lastRun = run.catch(() => {});
  return run;
}

function valueText(value: FilterScalar): string {
  if (value instanceof Date)
    return value.toISOString().replace('T00:00:00.000Z', '').slice(0, 16).replace('T', ' ');
  if (typeof value !== 'string' || !DG.chem.isMolBlock(value))
    return Filters.formatValue(value);
  try {
    return grok.chem.convert(value, DG.chem.Notation.MolBlock, DG.chem.Notation.Smiles);
  } catch {
    return 'a structure';
  }
}

function conditionText(c: FilterCondition, schema: FilterSchema): string {
  const prop = Filters.property(schema, c.property);
  const label = Filters.operators.get(c.operator, prop ?? undefined)?.label ?? c.operator;
  const values = [c.value ?? []].flat() as FilterScalar[];
  return `${label} ${values.map(valueText).join(c.operator === 'between' ? ' and ' : ', ')}`.trim();
}

/** The rule of a tree without problems. The ids of the nodes are left out: the same query is the same rule. */
export function toRule(tree: FilterGroup, schema: FilterSchema): string {
  const rule = Filters.pruneInvalid(tree, schema, 'dataframe');
  const conditions = new Map<string, string>();
  Filters.walk(rule, (n) => !Filters.isGroup(n) && conditions.set(n.id, conditionText(n, schema)));
  const plain = (node: Filters.FilterJsonNode): object => {
    const {id, ...rest} = node;
    return 'nodes' in rest ? {...rest, nodes: rest.nodes.map(plain)} : {...rest, text: conditions.get(id!)};
  };
  return PREFIX + JSON.stringify(plain(Filters.toJson(rule)));
}

/** The tree of a rule, as the builder edits it. */
export function fromRule(rule: string): FilterGroup {
  return Filters.fromJson(JSON.parse(rule.slice(PREFIX.length)));
}

export function querySchema(table: DG.DataFrame): FilterSchema {
  const schema = FilterSchemas.forDataFrame(table);
  // u2 reads a dot in a name as a path into another table
  return {...schema, properties: schema.properties.filter((p) => !p.name.includes('.'))};
}

/** Opens the builder on the rule of `input`; a new query starts with a condition on the `seed` column. */
export async function editQuery(table: DG.DataFrame, input: Input<string>, seed: string, describe: DescribeQuery,
  onRule: (rule: string) => void): Promise<void> {
  const pattern = input.peek();
  await OperatorSets.discover();
  // the field may be gone or edited by now, or a second click may have come
  if (!input.root.isConnected || input.peek() !== pattern || openBuilder?.isOpen.peek())
    return;
  const schema = querySchema(table);
  const prop = schema.properties.find((p) => p.name === seed);
  const start = isQuery(pattern) ? fromRule(pattern) :
    Filters.group('and', prop ? [Filters.cond(seed, Filters.operators.for(prop)[0].id)] : []);
  const tree = signal(start);
  const dialog = openBuilder = new Dialog('Build a query', {name: 'query-builder'});
  dialog.add(() => new FilterBuilder({schema, bind: tree, target: 'dataframe', inline: true, utcDates: true,
    mode: Filters.isFlat(start) ? 'simple' : 'advanced'}));
  dialog.build(() => {
    const problem = computed(() => Filters.count(tree.value) === 0 ? 'Add a condition' :
      Filters.validate(tree.value, schema, 'dataframe')[0]?.message ?? null);
    dialog.status(computed(() => problem.value === null ? describe(toRule(tree.value, schema)) : null))
      .okDisabled(problem, {footer: true});
  });
  // modal: the rule must not change, or go, under the dialog
  dialog.onOK(() => onRule(toRule(tree.peek(), schema))).show({width: 700, resizable: true, modal: true});
}

export interface QueryInputOptions extends InputOptions<string> {
  describe: DescribeQuery;
  validate: Validate;
  edit: (input: QueryInput) => void;
}

/** A query rule as text that opens the builder on a click. */
export class QueryInput extends Input<string, QueryInputOptions> {
  // built by createEditor(), which the base constructor calls before subclass initializers would run
  private declare problem: Signal<string | null>;

  constructor(options: QueryInputOptions) {
    super(options, '');
    this.addValidator(() => this.problem.value);
  }

  protected createEditor(): HTMLElement {
    const text = document.createElement('button');
    text.type = 'button';
    text.className = 'power-pack-query-rule';
    text.addEventListener('click', () => this.options.edit(this));
    this.problem = signal<string | null>(null);
    this.effect(() => {
      text.textContent = text.title = this.options.describe(this.value);
      void this.check(this.value);
    });
    return text;
  }

  private async check(pattern: string): Promise<void> {
    const problem = await this.options.validate(pattern);
    if (this.scope.isDisposed || pattern !== this.peek())
      return;
    this.problem.value = problem;
    if (problem)
      this.touch();
  }
}
