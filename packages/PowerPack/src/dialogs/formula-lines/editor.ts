import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {AnnotationRegionForm} from './annotation-region-form';
import {FormulaLineForm} from './formula-line-form';
import {ItemList} from './item-list';
import {FormContext} from './item-form';
import {EditorItem} from './types';

/**
 * Editor Helper for Formula Lines (form with corresponding inputs).
 */
export class Editor {
  /** True while a change of the item moves the axes of the preview, which must not be synced back to the item. */
  public applyingChange: boolean = false;

  private form: HTMLElement = ui.form([]);
  private formulaLineForm?: FormulaLineForm;

  public get root(): HTMLElement {return this.form;}

  /** The "Column" input of the constant line being edited. */
  public get columnInput(): DG.InputBase<DG.Column | null> | undefined {return this.formulaLineForm?.columnInput;}

  constructor(
    public items: ItemList,
    private dataFrame: DG.DataFrame,
    private onItemChangedAction: (rowIdx: number) => boolean,
    private onFormulaValidation: (item: EditorItem, isValid: boolean) => void,
    private isInvalid: (item: EditorItem) => boolean,
    private singleAxisColumnName: string | undefined,
    private defaultItemZIndex: number,
    private sourceDataFrame: DG.DataFrame,
    private isTableItems: (items: ItemList) => boolean,
  ) {}

  /** Creates and fills editor for the item of the [rowIdx] row; [check] checks the item, as one edited in the list */
  public update(rowIdx: number, check: boolean = false) {
    const item = this.items.at(rowIdx);
    this.formulaLineForm = undefined;

    let newForm: HTMLElement;
    if (!item)
      newForm = this.emptyForm();
    else if (this.items.isFormulaLine(rowIdx)) {
      this.formulaLineForm = new FormulaLineForm(item, this.formContext(rowIdx, item, check));
      newForm = this.formulaLineForm.root;
    } else
      newForm = new AnnotationRegionForm(item, this.formContext(rowIdx, item, check)).root;

    this.form.replaceWith(newForm);
    this.form = newForm;
  }

  /** Runs [change] with {@link applyingChange} set. */
  public applyChange(change: () => void): void {
    this.applyingChange = true;
    try {
      change();
    } finally {
      this.applyingChange = false;
    }
  }

  private formContext(rowIdx: number, item: EditorItem, check: boolean): FormContext {
    const tableItems = this.isTableItems(this.items);
    return {
      dataFrame: this.dataFrame,
      // The formulas of the table refer to its own columns, whatever the viewer shows
      namesDataFrame: tableItems ? this.sourceDataFrame : this.dataFrame,
      singleAxisColumnName: tableItems ? undefined : this.singleAxisColumnName,
      defaultItemZIndex: this.defaultItemZIndex,
      onItemChanged: () => this.onItemChangedAction(rowIdx),
      onFormulaValidation: (isValid) => this.onFormulaValidation(item, isValid),
      invalid: check || this.isInvalid(item),
      applyChange: (change) => this.applyChange(change),
    };
  }

  private emptyForm(): HTMLElement {
    return ui.div(['No formula line or annotation region selected, add one to edit.'], {classes: 'ui-form', style: {
      padding: '12px',
      textAlign: 'center',
      whiteSpace: 'normal',
      wordBreak: 'normal',
    }});
  }
}
