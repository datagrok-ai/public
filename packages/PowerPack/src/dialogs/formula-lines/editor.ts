import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {AnnotationRegionForm} from './annotation-region-form';
import {FormulaLineForm} from './formula-line-form';
import {Host} from './host';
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
  private itemForm?: FormulaLineForm | AnnotationRegionForm;

  public get root(): HTMLElement {return this.form;}

  /** The "Column" input of the constant line being edited. */
  public get columnInput(): DG.InputBase<DG.Column | null> | undefined {
    return this.itemForm instanceof FormulaLineForm ? this.itemForm.columnInput : undefined;
  }

  constructor(
    public items: ItemList,
    private dataFrame: DG.DataFrame,
    private onItemChangedAction: (rowIdx: number) => boolean,
    private onFormulaValidation: (item: EditorItem, isValid: boolean) => void,
    private isInvalid: (item: EditorItem) => boolean,
    private host: Host,
  ) {}

  /** Creates and fills editor for the item of the [rowIdx] row; [recheck] checks the item, as one edited in the list */
  public update(rowIdx: number, recheck: boolean = false) {
    const item = this.items.at(rowIdx);
    this.dispose();
    this.itemForm = !item ? undefined : this.items.isFormulaLine(rowIdx) ?
      new FormulaLineForm(item, this.formContext(rowIdx, item, recheck)) :
      new AnnotationRegionForm(item, this.formContext(rowIdx, item, recheck));

    const newForm = this.itemForm?.root ?? this.emptyForm();
    this.form.replaceWith(newForm);
    this.form = newForm;
  }

  public dispose(): void {
    this.itemForm?.dispose();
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

  private formContext(rowIdx: number, item: EditorItem, recheck: boolean): FormContext {
    const tableItems = this.items === this.host.dframeItems;
    return {
      dataFrame: this.dataFrame,
      // The formulas of the table refer to its own columns, whatever the viewer shows
      namesDataFrame: tableItems ? this.host.dataFrame : this.dataFrame,
      singleAxisColumnName: tableItems ? undefined : this.host.singleAxisColumnName,
      defaultItemZIndex: this.host.defaultItemZIndex,
      onItemChanged: () => this.onItemChangedAction(rowIdx),
      onFormulaValidation: (isValid) => this.onFormulaValidation(item, isValid),
      recheck: recheck || this.isInvalid(item),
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
