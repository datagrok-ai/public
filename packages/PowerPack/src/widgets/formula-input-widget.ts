import * as DG from 'datagrok-api/dg';
import {Scope} from '@datagrok-libraries/u2';
import {formulaCompletion} from './formula-completion';
import {FormulaInput} from './formula-input';
import type {Validate} from './formula-input';

/** The {@link FormulaInput} the platform puts in its property panel. */
export class FormulaInputWidget extends DG.Widget {
  /** Gets the formula once it is entered: on Enter, or on leaving the field. */
  onChanged: (formula: string) => void = () => {};
  validate: Validate = async () => null;
  private readonly input: FormulaInput;
  private entered = '';

  constructor(table: DG.DataFrame | null) {
    super(document.createElement('div'));
    this.root.className = 'power-pack-formula-input-widget';
    // the Dart property editor creates and disposes this widget, so the input lives on a tree of its own
    const owner = Scope.root('formula input');
    this.input = owner.build(() => new FormulaInput({name: 'Formula', inline: true, fill: true,
      completion: formulaCompletion(() => table), validate: (formula) => this.validate(formula)}));
    this.root.append(this.input.root);
    this.root.addEventListener('focusout', () => this.enter());
    this.root.addEventListener('keydown', (e) => {
      if (e.key === 'Enter')
        this.enter();
      else if (e.key === 'Escape') {
        e.stopPropagation();
        this.input.value = this.entered;
        this.input.view.contentDOM.blur();
      }
    });
    this.own(() => owner.dispose());
  }

  setValue(formula: string): void {
    if (formula === this.entered)
      return;
    this.input.reset(formula);
    // as the field shows it: lines are joined
    this.entered = this.input.peek();
  }

  check(): void {
    void this.input.check();
  }

  private enter(): void {
    const formula = this.input.peek();
    if (formula === this.entered)
      return;
    this.entered = formula;
    this.onChanged(formula);
  }
}
