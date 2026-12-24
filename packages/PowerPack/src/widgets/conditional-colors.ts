import * as DG from 'datagrok-api/dg';
import {iconButton, Input, RecordsInput, Scope, signal} from '@datagrok-libraries/u2';
import type {InputOptions} from '@datagrok-libraries/u2';
import {autocompletion, completionStatus} from '@codemirror/autocomplete';
import type {CompletionSource} from '@codemirror/autocomplete';
import {EditorState} from '@codemirror/state';
import {EditorView, keymap, placeholder, tooltips} from '@codemirror/view';
import {minimalSetup} from 'codemirror';
import {ruleCompletion} from './formula-completion';

const VALIDATION_DELAY_MS = 300;

const joinLines = (text: string): string => text.replace(/\s*\n\s*/g, ' ');

type Rule = {pattern: string, color: string};
type Validate = (pattern: string) => Promise<string | null>;
type BindColorPicker =
  (swatch: HTMLElement, color: string, title: () => string, onColor: (color: string) => void) => void;

interface PatternInputOptions extends InputOptions<string> {
  completion: CompletionSource;
  validate: Validate;
}

/** One line of CodeMirror holding a pattern of the column's values or a formula. */
export class PatternInput extends Input<string, PatternInputOptions> {
  // built by createEditor(), which the base constructor calls before subclass initializers would run
  declare view: EditorView;

  constructor(options: PatternInputOptions) {
    super(options, '');
  }

  protected createEditor(): HTMLElement {
    const root = document.createElement('div');
    root.className = 'power-pack-color-rule-pattern';
    const view = this.view = new EditorView({parent: root, state: EditorState.create({
      doc: this.peek(),
      extensions: [
        autocompletion({override: [this.options.completion], icons: false,
          tooltipClass: () => 'power-pack-color-rule-completion'}),
        // before minimalSetup, whose keymap adds a line on these keys
        keymap.of([{key: 'Enter', run: () => true, shift: () => true}, {key: 'Mod-Enter', run: () => true}]),
        minimalSetup,
        // a rule is one line: pasted ones are joined, and so is what gets in another way, such as a drop
        EditorView.clipboardInputFilter.of(joinLines),
        EditorState.transactionFilter.of((tr) => tr.newDoc.lines === 1 ? tr :
          [{changes: {from: 0, to: tr.startState.doc.length, insert: joinLines(tr.newDoc.toString())}}]),
        EditorView.lineWrapping,
        placeholder('(no value)'),
        tooltips({position: 'fixed', parent: document.body}),
        EditorView.updateListener.of((update) => {
          if (update.docChanged)
            this.value = update.state.doc.toString();
        }),
      ],
    })});
    this.own(() => view.destroy());
    this.effect(() => {
      const value = this.value;
      if (value !== view.state.doc.toString())
        view.dispatch({changes: {from: 0, to: view.state.doc.length, insert: value}});
    });

    // the keys that answer the completion list do not reach the dialog around the editor
    let completing = false;
    root.addEventListener('keydown', () => completing = completionStatus(view.state) !== null, {capture: true});
    root.addEventListener('keydown', (e) => {
      if (completing && (e.key === 'Enter' || e.key === 'Escape'))
        e.stopPropagation();
    });

    this.wireValidation();
    return root;
  }

  private wireValidation(): void {
    const problem = signal<string | null>(null);
    let cancel: (() => void) | undefined;
    const check = async (pattern: string) => {
      const error = await this.options.validate(pattern);
      if (this.scope.isDisposed || pattern !== this.peek())
        return;
      problem.value = error;
      if (error)
        this.touch();
    };
    this.effect(() => {
      const pattern = this.value;
      cancel?.();
      cancel = this.scope.setTimeout(() => void check(pattern), VALIDATION_DELAY_MS);
    });
    this.addValidator(() => problem.value);
  }
}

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

export class ConditionalColorsWidget extends DG.Widget {
  /** Gets the rules as a JSON list of `[pattern, color]`: an object would move keys such as `40` to the front. */
  onChanged: (rules: string) => void = () => {};
  /** What is wrong with a pattern, or null. */
  validate: Validate = async () => null;
  /** Opens the formula dialog on a pattern; `done` gets the formula once it is confirmed. */
  editFormula: (pattern: string, done: (formula: string) => void) => void = () => {};
  /** Opens the platform's color picker on a click of the swatch. */
  bindColorPicker: BindColorPicker = () => {};
  private readonly input: RecordsInput<Rule>;

  constructor(column: DG.Column) {
    super(document.createElement('div'));
    this.root.className = 'power-pack-color-rules';
    // the Dart section creates and disposes this widget, so the input lives on a tree of its own
    const owner = Scope.root('conditional color rules');
    // one for all the rows: it keeps the functions and the column's categories
    const completion = ruleCompletion(column);
    this.input = owner.build(() => new RecordsInput<Rule>({
      name: 'rules',
      inline: true,
      fill: true,
      orderable: true,
      addText: 'Add rule',
      newItem: () => ({pattern: '', color: this.unusedColor()}),
      rowName: (rule) => rule.pattern || '(no value)',
      columns: [
        {name: 'pattern', header: 'Rule', input: (value) => this.patternInput(completion, value)},
        {name: 'color', header: 'Color', width: '40px',
          input: (value) => this.swatchInput(value)},
      ],
      onChanged: () => this.onChanged(this.getRules()),
    }));
    this.input.addValidator((rules) => {
      const patterns = rules.map((rule) => rule.pattern);
      const repeated = patterns.find((pattern, i) => patterns.indexOf(pattern) !== i);
      return repeated === undefined ? null : `"${repeated || '(no value)'}" is listed twice: the first one is used`;
    });
    this.input.effect(() => {
      void this.input.value;
      // the rows of a new value are built after this effect
      queueMicrotask(() => this.numberRows());
    });
    this.root.append(this.input.root);
    this.own(() => owner.dispose());
  }

  getRules(): string {
    const rules = new Map<string, string>();
    for (const {pattern, color} of this.input.records) {
      if (!rules.has(pattern))
        rules.set(pattern, color);
    }
    return JSON.stringify([...rules]);
  }

  setRules(rules: string): void {
    if (rules === this.getRules())
      return;
    const pairs: [string, string | null][] = JSON.parse(rules);
    this.input.reset(pairs.map(([pattern, color]) => ({pattern, color: color ?? ''})));
  }

  private patternInput(completion: CompletionSource, value: string): PatternInput {
    const input = new PatternInput({inline: true, value, completion, validate: (pattern) => this.validate(pattern)});
    input.addOptions(iconButton('ellipsis-h', () => this.editFormula(input.peek(), (formula) => input.value = formula),
      {tooltip: 'Edit as a formula'}) as HTMLButtonElement, {edits: true});
    return input;
  }

  private swatchInput(value: string): SwatchInput {
    const input: SwatchInput = new SwatchInput({inline: true, value, bindPicker: (swatch) =>
      this.bindColorPicker(swatch, value, () => this.patternOf(swatch), (color) => input.value = color)}, '');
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
    number('.power-pack-color-rule-pattern .cm-content', 'Pattern');
    number('.power-pack-color-rule-swatch', 'Color');
  }

  private unusedColor(): string {
    const used = new Set(this.input.records.map((rule) => rule.color.toLowerCase()));
    const colors = DG.Color.categoricalPalette.map((color) => DG.Color.toHtml(color).toLowerCase());
    return colors.find((color) => !used.has(color)) ?? colors[0];
  }
}
