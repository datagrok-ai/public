import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {computed, iconButton, Input, RecordsInput, Scope} from '@datagrok-libraries/u2';
import type {InputOptions} from '@datagrok-libraries/u2';
import type {CompletionSource} from '@codemirror/autocomplete';
import {ruleCompletion} from './formula-completion';
import {FormulaInput} from './formula-input';
import type {Validate} from './formula-input';
import {editQuery, isQuery, QueryInput} from './query-rule';
import type {DescribeQuery} from './query-rule';

type Rule = {pattern: string, color: string};
type BindColorPicker =
  (swatch: HTMLElement, color: string, title: () => string, onColor: (color: string) => void) => void;

/** A swatch that opens the platform's color picker. */
class SwatchInput extends Input<string, InputOptions<string> & {bindPicker: (swatch: HTMLElement) => void}> {
  protected createEditor(): HTMLElement {
    const swatch = document.createElement('button');
    swatch.type = 'button';
    swatch.className = 'power-pack-color-rule-swatch';
    this.effect(() => {
      swatch.style.backgroundColor = this.value;
    });
    this.options.bindPicker(swatch);
    return swatch;
  }
}

function ruleHint(column: DG.Column): HTMLElement {
  const examples = column.type === DG.COLUMN_TYPE.STRING ?
    ['a value', 'starts with A', 'contains A', 'in (A, B)', 'regex ^A.+', '> 60'] :
    column.type === DG.COLUMN_TYPE.BOOL ? ['true', 'false'] : ['40', '> 60', '10 - 20', 'in (1, 2)'];
  return ui.divV([
    ui.divText('The first matching rule gives the color. A rule is a pattern of the values:'),
    ...examples.map((example) => ui.divText(example)),
    ui.divText('or a formula over any columns:'),
    ui.divText('${age} > 60 && ${sex} == "F"'),
    ui.divText('An empty rule can also be built as a query of conditions.'),
  ]);
}

function toJson(records: Rule[]): string {
  const rules = new Map<string, string>();
  for (const {pattern, color} of records) {
    if (!rules.has(pattern))
      rules.set(pattern, color);
  }
  return JSON.stringify([...rules]);
}

export class ConditionalColorsWidget extends DG.Widget {
  /** Gets the rules as a JSON list of `[pattern, color]`: an object would move keys such as `40` to the front. */
  onChanged: (rules: string) => void = () => {};
  /** What is wrong with a pattern, or null. */
  validate: Validate = async () => null;
  /** Opens the formula dialog on a pattern; `done` gets the formula once it is confirmed. */
  editFormula: (pattern: string, done: (formula: string) => void) => void = () => {};
  /** The text of a query rule. Set by a platform that evaluates queries: without it, none can be added. */
  describeQuery: DescribeQuery | null = null;
  /** Opens the platform's color picker on a click of the swatch. */
  bindColorPicker: BindColorPicker = () => {};
  private readonly input: RecordsInput<Rule>;
  private readonly owner = Scope.root('conditional color rules');

  constructor(private readonly column: DG.Column) {
    super(document.createElement('div'));
    this.root.className = 'power-pack-color-rules';
    // the Dart section creates and disposes this widget, so the input lives on a tree of its own
    const owner = this.owner;
    // one for all the rows: it keeps the functions and the column's categories
    const completion = ruleCompletion(column);
    this.input = owner.build(() => new RecordsInput<Rule>({
      name: 'rules',
      inline: true,
      fill: true,
      orderable: true,
      addText: 'Add rule',
      newItem: () => ({pattern: '', color: this.unusedColor()}),
      rowName: (rule) => this.textOf(rule.pattern),
      columns: [
        {name: 'pattern', header: 'Rule',
          input: (value) => isQuery(value) ? this.queryInput(value) : this.patternInput(completion, value)},
        {name: 'color', header: 'Color', width: '40px',
          input: (value) => this.swatchInput(value)},
      ],
      onChanged: () => this.onChanged(this.getRules()),
    }));
    this.input.addValidator((rules) => {
      const patterns = rules.map((rule) => rule.pattern);
      const repeated = patterns.find((pattern, i) => patterns.indexOf(pattern) !== i);
      return repeated === undefined ? null : `"${this.textOf(repeated)}" is listed twice: the first one is used`;
    });
    this.input.effect(() => {
      void this.input.value;
      // the rows of a new value are built after this effect
      queueMicrotask(() => this.numberRows());
    });
    this.root.append(this.input.root);
    ui.tooltip.bind(this.root.querySelector<HTMLElement>('.u2-records-header')!, () => ruleHint(column));
    this.own(() => owner.dispose());
  }

  getRules(): string {
    return toJson(this.input.records);
  }

  setRules(rules: string): void {
    if (rules === this.getRules())
      return;
    const pairs: [string, string | null][] = JSON.parse(rules);
    this.input.reset(pairs.map(([pattern, color]) => ({pattern, color: color ?? ''})));
  }

  private patternInput(completion: CompletionSource, value: string): FormulaInput {
    const input = new FormulaInput({inline: true, value, completion, placeholder: '(no value)',
      validate: (pattern) => this.validate(pattern)});
    input.addOptions(iconButton('ellipsis-h', () => this.editFormula(input.peek(), (formula) => input.value = formula),
      {tooltip: 'Edit as a formula'}) as HTMLButtonElement, {edits: true});
    if (this.describeQuery && this.column.dataFrame) {
      input.addOptions(iconButton('sliders-h', () => this.editQuery(input), {
        tooltip: 'Build a query',
        disabled: computed(() => input.value.trim() === '' ? null : 'Add an empty rule to build a query'),
      }), {edits: true});
    }
    return input;
  }

  private queryInput(value: string): QueryInput {
    return new QueryInput({inline: true, value, describe: (pattern) => this.textOf(pattern),
      validate: (pattern) => this.validate(pattern), edit: (input) => this.editQuery(input)});
  }

  private editQuery(input: Input<string>): void {
    const row = this.rows('[data-u2-item]').findIndex((el) => el.contains(input.root));
    const edited = input.peek();
    const setRule = (pattern: string) => {
      const records = this.input.records;
      // the rules may be replaced under the dialog, by another viewer say
      const at = records[row]?.pattern === edited ? row : records.findIndex((rule) => rule.pattern === edited);
      const rules = records.map((rule, i) => i === at ? {...rule, pattern} : rule);
      // the sketcher of a molecule shows it in the context panel, in place of this editor
      if (this.owner.isDisposed)
        this.onChanged(toJson(rules));
      else
        this.input.value = rules;
    };
    void editQuery(this.column.dataFrame!, input, this.column.name, (pattern) => this.textOf(pattern), setRule);
  }

  private textOf(pattern: string): string {
    return isQuery(pattern) ? this.describeQuery?.(pattern) ?? pattern : pattern || '(no value)';
  }

  private swatchInput(value: string): SwatchInput {
    const input: SwatchInput = new SwatchInput({inline: true, value, bindPicker: (swatch) =>
      this.bindColorPicker(swatch, value, () => this.textOf(this.patternOf(swatch)),
        (color) => input.value = color)}, '');
    return input;
  }

  private rows(selector: string): HTMLElement[] {
    return [...this.root.querySelectorAll<HTMLElement>(selector)];
  }

  private patternOf(swatch: HTMLElement): string {
    return this.input.records[this.rows('.power-pack-color-rule-swatch').indexOf(swatch)]?.pattern ?? '';
  }

  private numberRows(): void {
    const number = (selector: string, name: string) =>
      this.rows(selector).forEach((el, i) => el.setAttribute('aria-label', `${name} ${i + 1}`));
    number('.power-pack-formula-input .cm-content, .power-pack-query-rule', 'Pattern');
    number('.power-pack-color-rule-swatch', 'Color');
  }

  private unusedColor(): string {
    const used = new Set(this.input.records.map((rule) => rule.color.toLowerCase()));
    const colors = DG.Color.categoricalPalette.map((color) => DG.Color.toHtml(color).toLowerCase());
    return colors.find((color) => !used.has(color)) ?? colors[0];
  }
}
