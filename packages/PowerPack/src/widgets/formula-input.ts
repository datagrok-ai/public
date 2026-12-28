import {Input, signal} from '@datagrok-libraries/u2';
import type {InputOptions, Signal} from '@datagrok-libraries/u2';
import {autocompletion, completionStatus} from '@codemirror/autocomplete';
import type {CompletionSource} from '@codemirror/autocomplete';
import {EditorState} from '@codemirror/state';
import {EditorView, keymap, placeholder, tooltips} from '@codemirror/view';
import {minimalSetup} from 'codemirror';

const VALIDATION_DELAY_MS = 300;

export const joinLines = (text: string): string => text.replace(/\s*\n\s*/g, ' ');

/** What is wrong with a formula, or null. */
export type Validate = (formula: string) => Promise<string | null>;

export interface FormulaInputOptions extends InputOptions<string> {
  completion: CompletionSource;
  placeholder?: string;
  /** Asked after a pause in typing, once the completion list is closed. */
  validate: Validate;
}

/** One line of CodeMirror that completes a formula and shows what is wrong with it. */
export class FormulaInput extends Input<string, FormulaInputOptions> {
  // built by createEditor(), which the base constructor calls before subclass initializers would run
  declare view: EditorView;
  private declare problem: Signal<string | null>;

  constructor(options: FormulaInputOptions) {
    super(options, '');
    this.root.dataset.u2 = 'formula-input';
    this.addValidator(() => this.problem.value);
  }

  protected createEditor(): HTMLElement {
    const root = document.createElement('div');
    root.className = 'power-pack-formula-input';
    const view = this.view = new EditorView({parent: root, state: EditorState.create({
      doc: joinLines(this.peek()),
      extensions: [
        autocompletion({override: [this.options.completion], icons: false,
          tooltipClass: () => 'power-pack-formula-completion'}),
        // before minimalSetup, whose keymap adds a line on these keys
        keymap.of([{key: 'Enter', run: () => true, shift: () => true}, {key: 'Mod-Enter', run: () => true}]),
        minimalSetup,
        // a formula is one line: pasted ones are joined, and so is what gets in another way, such as a drop;
        // a cell copied from Excel ends with a line break
        EditorView.clipboardInputFilter.of((text) => joinLines(text.replace(/\s*\n\s*$/, ''))),
        EditorState.transactionFilter.of((tr) => tr.newDoc.lines === 1 ? tr :
          [{changes: {from: 0, to: tr.startState.doc.length, insert: joinLines(tr.newDoc.toString())}}]),
        EditorView.lineWrapping,
        placeholder(this.options.placeholder ?? ''),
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
    root.addEventListener('keydown', () => completing = completionStatus(view.state) === 'active', {capture: true});
    root.addEventListener('keydown', (e) => {
      if (completing && (e.key === 'Enter' || e.key === 'Escape'))
        e.stopPropagation();
    });

    this.problem = signal<string | null>(null);
    let cancel: (() => void) | undefined;
    this.effect(() => {
      void this.value;
      const checkLater = () => {
        cancel = this.scope.setTimeout(() => completionStatus(view.state) ? checkLater() : void this.check(),
          VALIDATION_DELAY_MS);
      };
      cancel?.();
      checkLater();
    });
    return root;
  }

  /** Validates the formula now: the data it reads may have changed. */
  async check(): Promise<void> {
    const formula = this.peek();
    const problem = await this.options.validate(formula);
    if (this.scope.isDisposed || formula !== this.peek())
      return;
    this.problem.value = problem;
    if (problem)
      this.touch();
  }
}
