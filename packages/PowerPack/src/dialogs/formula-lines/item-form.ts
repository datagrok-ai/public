import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {Scope} from '@datagrok-libraries/u2';
import type {InputOptions} from '@datagrok-libraries/u2';

import {validateBandFormula, validateFormulaNames, validateLineFormula} from './formulas';
import {EditorItem} from './types';
import {formulaCompletion} from '../../widgets/formula-completion';
import {FormulaInput} from '../../widgets/formula-input';

/** What a form needs from the editor it belongs to. */
export interface FormContext {
  dataFrame: DG.DataFrame,
  /** The table whose columns the item's formula refers to: the source table for a DataFrame item,
   *  the preview's one (aggregated, for a line chart) for a viewer item. */
  namesDataFrame: DG.DataFrame,
  /** Single-axis viewers (box plot, histogram, bar chart) restrict the column picker
   *  to their value column. `undefined` means "no restriction" (scatter / line / density). */
  singleAxisColumnName?: string,
  /** Per-host default for the Arrange dropdown when an item's `zIndex` is unset. */
  defaultItemZIndex: number,
  /** Shows the changed item in the table and on the preview; false if the preview failed to render it. */
  onItemChanged: () => boolean,
  onFormulaValidation: (isValid: boolean) => void,
  /** The form checks the saved values again: the dialog holds the item invalid, so a fix made elsewhere counts. */
  recheck: boolean,
  /** Runs [change] so that the axes it moves on the preview are not synced back to the item. */
  applyChange: (change: () => void) => void,
}

/** A color as the viewers draw it: layouts saved before the alpha may hold an ARGB number, and no alpha is opaque. */
export const savedColor = (color: number | string): number =>
  DG.Color.opaqueIfNoAlpha(typeof color === 'string' ? DG.Color.fromHtml(color) : color);

/** Inputs of one item, grouped into accordion panes; the parts shared by the lines and the regions. */
export abstract class ItemForm<T extends EditorItem> {
  public abstract readonly root: HTMLElement;

  // the forms are created and dropped as items are picked, so their u2 inputs live on a tree of their own
  private readonly owner = Scope.root('formula lines form');
  /** What a click on the formula of the item in the list goes to. */
  protected formulaField?: FormulaInput | DG.InputBase;
  private readonly formulaErrors = new Map<FormulaInput, string>();

  constructor(protected item: T, protected ctx: FormContext) {}

  public dispose(): void {
    this.owner.dispose();
  }

  public get isFormulaFocused(): boolean {
    return this.formulaField?.root.contains(document.activeElement) ?? false;
  }

  public focusFormula(): void {
    const field = this.formulaField;
    if (field instanceof FormulaInput) {
      field.view.dispatch({selection: {anchor: field.view.state.doc.length}});
      field.view.focus();
    } else
      field?.input.focus();
  }

  // [words] are completed instead of functions
  protected createFormulaInput(options: InputOptions<string>, words?: string[]): FormulaInput {
    const input: FormulaInput = this.owner.build(() => new FormulaInput({...options, fill: true, placeholder: 'Formula',
      completion: formulaCompletion(() => this.ctx.namesDataFrame, words),
      validate: async () => this.formulaErrors.get(input) || null}));
    return input;
  }

  protected createPane(): HTMLElement {
    return ui.div([], {classes: 'ui-form', style: {marginLeft: '-20px', overflowX: 'auto'}});
  }

  protected createAccordion(panes: {[name: string]: HTMLElement}): HTMLElement {
    const combinedPanels = ui.accordion();
    for (const [name, pane] of Object.entries(panes))
      combinedPanels.addPane(name, () => pane, true);
    return ui.div([combinedPanels.root]);
  }

  // Pairs ui-input-roots on a single row when there's enough width; wraps to
  // separate rows when the container is narrower than ~2× the basis.
  protected inlineInputs(...children: HTMLElement[]): HTMLElement {
    const row = ui.divH(children);
    row.style.flexWrap = 'wrap';
    row.style.gap = '4px 8px';
    for (const child of children) {
      // flex-shrink: 0 so wrap is decided by the basis, not by intrinsic min-content
      // (color picker shrinks far below 180px, while a bool input doesn't, which would
      // otherwise leave the color row side-by-side at narrow widths and the bool row stacked).
      child.style.flex = '1 0 180px';
      child.style.minWidth = '0';
    }
    return row;
  }

  // A handler that writes the value of an input to the [key] field of the item
  protected setField<K extends keyof T>(key: K): (value: T[K]) => void {
    return (value) => {
      this.item[key] = value;
      this.ctx.onItemChanged();
    };
  }

  protected inputDescription(): HTMLElement {
    const ibDescription = ui.input.textArea('Description', {value: this.item.description ?? '',
      onValueChanged: this.setField('description')});
    ibDescription.input.setAttribute('style', 'height: 40px; font-family: inherit; font-size: inherit;');
    return ibDescription.root;
  }

  // [fallbackZIndex] applies while `zIndex` is unset
  protected inputArrange(fallbackZIndex: number): HTMLElement {
    const effectiveZIndex = this.item.zIndex ?? fallbackZIndex;

    const ibArrange = ui.input.choice('Arrange', {
      value: effectiveZIndex >= 0 ? 'above markers' : 'below markers',
      items: ['above markers', 'below markers'],
      onValueChanged: (value) => {
        this.item.zIndex = value === 'above markers' ? 100 : -100;
        this.ctx.onItemChanged();
      }});

    ibArrange.input.setAttribute('style', 'width: 204px; max-width: none;');

    return ui.divH([ibArrange.root]);
  }

  // [resultOk] is false when the formula does not parse; marks [ibFormula] and returns whether [value] is valid.
  // [checkNames] also checks the columns and names it refers to
  protected checkFormula(resultOk: boolean, value: string, ibFormula: FormulaInput,
    isBand: boolean = false, checkNames: boolean = true): boolean {
    const structureError = isBand ?
      validateBandFormula(value) :
      validateLineFormula(value, this.ctx.singleAxisColumnName);
    // Expression syntax validation comes last
    const namesError = checkNames ? validateFormulaNames(value, this.ctx.namesDataFrame, isBand) : '';
    const error = structureError || namesError || (resultOk ? '' : 'Invalid formula syntax');
    this.formulaErrors.set(ibFormula, error);
    return error === '';
  }

  // Shows [error] on [input], red while there is one; returns whether there is none
  protected markInput(input: DG.InputBase, error: string): boolean {
    input.setTooltip(error);
    input.input.classList.toggle('d4-forced-invalid', error !== '');
    return error === '';
  }
}
