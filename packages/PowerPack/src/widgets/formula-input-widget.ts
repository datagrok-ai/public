import * as DG from 'datagrok-api/dg';
import {Scope} from '@datagrok-libraries/u2';
import {builderButton} from './formula-builder';
import {formulaCompletion} from './formula-completion';
import {FormulaInput, joinLines} from './formula-input';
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
    this.root.className = 'power-pack-formula-input-widget power-pack-formula-row d4-flex-row';
    // the Dart property editor creates and disposes this widget, so the input lives on a tree of its own
    const owner = Scope.root('formula input');
    this.input = owner.build(() => new FormulaInput({name: 'Formula', inline: true, fill: true,
      completion: formulaCompletion(() => table), validate: (formula) => this.validate(formula)}));
    this.root.append(this.input.root);
    // beside the field and not on its rail, which is underlined while this field is not
    if (table)
      this.root.append(owner.build(() => builderButton(table, this.input, undefined, () => this.enter())));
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
    formula = joinLines(formula);
    if (formula === this.entered)
      return;
    this.input.reset(formula);
    this.entered = formula;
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
