/* eslint-disable max-len */
/* eslint-disable valid-jsdoc */
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import type {EditorSelection, EditorState, Extension, StateEffectType} from '@codemirror/state';
import type {DecorationSet, EditorView, ViewUpdate} from '@codemirror/view';
import type {Completion, CompletionContext, CompletionResult} from '@codemirror/autocomplete';
import type {StateEffect, StateField} from '@codemirror/state';
import type {Decoration} from '@codemirror/view';
import {Subject} from 'rxjs';
import dayjs from 'dayjs';

/**
 * Class AddNewColumnDialog is a useful method to add a new column to the table
 * or to edit formula for an existing column.
 *
 * It uses user-friendly and functional Dialog Window that allows to use
 * formulas, functions and other columns to create a new column and immediately
 * see the preview result.
 */

const SYNTAX_ERROR = 'Possible syntax error';

/** The expression-editor host contract (see `publishValidity`). Exported as
 *  plain strings because the hosts live in other packages: a widget arrives
 *  there as a fresh JS wrapper around the same Dart handle, so its DOM root is
 *  the only channel that survives the crossing. The attribute carries the
 *  current verdict (absent = valid); the event announces each change. */
export const EXPRESSION_ERROR_ATTR = 'data-expression-error';
export const EXPRESSION_VALIDATED_EVENT = 'expression-validated';

type PropInfo = {
  propName: string,
  propertyType: string,
  semType?: string,
  /** `options.table`: the sibling parameter that supplies this column parameter's table. */
  tableParam?: string,
  columnTypeFilter?: string,
}

type ArgumentKind = 'table' | 'column';

type CallContext = {
  funcName: string,
  argIndex: number,
  argStart: number,
  args: string[],
}

type FuncInfo = {
  params: PropInfo[],
  isVectorFunc: boolean,
  func?: DG.Func,
}

type UpdatePreviewParams = {
  expression: string,
  changeName: boolean
}

type ColumnNamesAndSelections = {
  quotesSelection: {from: number, to: number}[],
  columnSelections: {from: number, to: number}[],
  unmatchedBracketsSelections: {from: number, to: number}[],
  columnNames: string[],
  isSingleCol: boolean,
}

const VALIDATION_TYPES_MAPPING: { [key: string]: string[] } = {
  'num': ['number', 'int', 'double', 'float', 'qnum', 'bigint'],
  'number': ['num', 'int', 'double', 'float', 'qnum', 'bigint'],
  'double': ['int', 'float', 'number', 'num', 'qnum', 'bigint'],
  'float': ['int', 'qnum'],
  'int': ['num', 'number', 'qnum'],
  'bool': ['boolean'],
  'boolean': ['bool'],
  [DG.TYPE.LIST]: [DG.TYPE.OBJECT],
  [DG.TYPE.COLUMN_LIST]: [DG.TYPE.OBJECT],
  [DG.TYPE.DATA_FRAME_LIST]: [DG.TYPE.OBJECT],
  ['num_list']: [DG.TYPE.OBJECT],
};

const TYPED_LISTS: {[key: string]: string[]} = {
  [DG.TYPE.COLUMN_LIST]: [DG.TYPE.COLUMN],
  [DG.TYPE.DATA_FRAME_LIST]: [DG.TYPE.DATA_FRAME],
  [DG.TYPE.STRING_LIST]: [DG.TYPE.STRING],
  ['num_list']: [DG.TYPE.QNUM, DG.TYPE.FLOAT, DG.TYPE.INT, DG.TYPE.NUM, DG.TYPE.BIG_INT, 'number', 'float'],
};


const FLOATING_POINT_TYPES = ['float', 'double'];
const ALLOWED_OUTPUT_TYPES = ['dynamic', DG.TYPE.DATE_TIME, DG.TYPE.QNUM];
const PACKAGES_TO_EXCLUDE = ['ApiTests', 'CvmTests'];
const TAGS_TO_EXCLUDE = ['internal'];

const COLUMN_FUNCTION_NAME = 'GetCurrentRowField';
const GET_VAR_FUNCTION_NAME = 'GetVar';
const TABLE_BOUND_FUNCTION_NAMES = ['GetRowIndex', 'GetCurrentTable', 'RowCount', 'Table', 'Column', 'Value'];
const RESERVED_FUNC_NAMES_AND_TYPES: {[key: string]: string} = {
  'GetRowIndex': DG.TYPE.INT,
};

const DEFAULT_HINT = `Type '$' to select a column or press 'Ctrl + Space' to select a function`;
const FUNC_OUTPUT_TYPE = 'output';
const ARG_COMPLETION_TYPE = 'argument';

/** How long typing settles before the expression is published back onto the
 *  call. Shorter than the preview debounce — the host is storing a value, not
 *  recomputing a grid. */
const EXPRESSION_PUBLISH_DEBOUNCE_MS = 500;

const LEAVE_EMPTY = 'Leave empty';
const USE_VALUE = 'Use value';
/** The error column the preview counts failed rows in when the user asked for none. */
const PREVIEW_ERRORS = '~preview errors';
const WALL_CLOCK_FORMAT = 'YYYY-MM-DDTHH:mm:ss.SSS';

/** A value the rows the formula fails on can get, as the value input edits it. */
type ErrorValue = number | string | boolean | dayjs.Dayjs;

/** The `errorBehavior` parameter of AddNewColumn and EditColumnFormula, and the column tag it is kept in. */
type ErrorBehaviorParam = {valueOnError?: number | string | boolean, errorColName?: string};

/** What the dialog does with the rows the formula fails on; sent to AddNewColumn as `errorBehavior`. */
type ErrorBehaviorSettings = {
  useValue: boolean,
  value: ErrorValue | null,
  /** The column type [value] was entered for; a value of another type is not used. Unset for a value a call brought. */
  valueType?: string,
  errorColumn: boolean,
  errorColName: string,
  /** The name is "<result column> errors" and follows the result column's name until one is typed in. */
  errorColNameSuggested?: boolean,
}

type PreviewFailure = {failed: number, total: number, row: number, message: string};

const isNumerical = (type: string) => type == DG.TYPE.INT || type == DG.TYPE.FLOAT ||
  type == DG.TYPE.NUM || type == DG.TYPE.QNUM || type == DG.TYPE.BIG_INT;

const numericCast: {[key: string]: {[key: string]: string}} = {
  [DG.TYPE.INT]: {[DG.TYPE.FLOAT]: DG.TYPE.FLOAT, [DG.TYPE.NUM]: DG.TYPE.FLOAT,
    [DG.TYPE.QNUM]: DG.TYPE.QNUM, [DG.TYPE.BIG_INT]: ''},
  [DG.TYPE.FLOAT]: {[DG.TYPE.INT]: DG.TYPE.FLOAT, [DG.TYPE.NUM]: DG.TYPE.FLOAT,
    [DG.TYPE.QNUM]: '', [DG.TYPE.BIG_INT]: ''},
  [DG.TYPE.NUM]: {[DG.TYPE.INT]: DG.TYPE.FLOAT, [DG.TYPE.FLOAT]: DG.TYPE.FLOAT,
    [DG.TYPE.QNUM]: '', [DG.TYPE.BIG_INT]: ''},
  'number': {[DG.TYPE.INT]: DG.TYPE.FLOAT, [DG.TYPE.FLOAT]: DG.TYPE.FLOAT, [DG.TYPE.QNUM]: '', [DG.TYPE.BIG_INT]: ''},
  [DG.TYPE.QNUM]: {[DG.TYPE.INT]: DG.TYPE.QNUM, [DG.TYPE.FLOAT]: '', [DG.TYPE.NUM]: '', [DG.TYPE.BIG_INT]: ''},
  [DG.TYPE.BIG_INT]: {[DG.TYPE.INT]: '', [DG.TYPE.FLOAT]: '', [DG.TYPE.NUM]: '', [DG.TYPE.QNUM]: ''},
};

export class AddNewColumnDialog {
  addColumnTitle: string = 'Add New Column';
  editColumnTitle: string = 'Edit Column Formula';
  helpUrl: string = '/help/transform/add-new-column.md';
  visibleTags: string[] = ['math', 'text', 'date', 'timespan', 'binning', 'logic', 'stats'];
  supportedTypes: string[] = [DG.COLUMN_TYPE.FLOAT, DG.COLUMN_TYPE.INT,
    DG.COLUMN_TYPE.STRING, DG.COLUMN_TYPE.DATE_TIME, DG.COLUMN_TYPE.BOOL, DG.COLUMN_TYPE.QNUM];
  defaultType: string = DG.COLUMN_TYPE.STRING;
  autoType: string = 'auto';
  plainTextType: string = 'plain text';
  placeholderName: string = 'Name';
  placeholderType: string = 'Type'; // Used only for uniformity when saving inputs history.
  placeholderExpression: string = 'Expression';
  maxAutoNameLength: number = 50;
  maxPreviewRowCount: number = 20;
  newColumnBgColor: number = 0xFFFDFFE7; // The same bg-color as the bg-color of tooltips.
  tooltips = {
    name: 'Column name.',
    type: 'Column type. When set to "auto", type is determined based on the expression.',
    expression: `Formula for calculating column values.<br>
      Columns and functions can be drag-n-dropped into this field.`,
    preview: 'Preview result columns.',
  };

  sourceDf: DG.DataFrame | null = null; // Represents Source Table.
  previwDf?: DG.DataFrame; // Represents Preview Table.
  columnsDf?: DG.DataFrame; // Represents Columns Widget.
  gridPreview?: DG.Grid;
  widgetColumns?: DG.ColumnGrid;
  widgetFunctions?: DG.Widget;
  resultColumnType?: string;
  /** The expression [resultColumnType] was computed for. */
  previewedExpression?: string;
  private previews: Promise<void> = Promise.resolve();
  dialogTitle: string = '';
  call: DG.FuncCall;
  edit: boolean = false;
  currentCalculatedColName = '';
  currentErrorColName = '';

  inputName?: DG.InputBase;
  inputType?: DG.InputBase;
  uiPreview?: HTMLDivElement;
  uiColumns?: HTMLDivElement;
  uiFunctions?: HTMLDivElement;
  uiDialog?: DG.Dialog;
  codeMirror?: EditorView;
  private _EditorSelection!: (typeof import('@codemirror/state'))['EditorSelection'];
  private _hoverTooltip!: (typeof import('@codemirror/view'))['hoverTooltip'];
  private _startCompletion!: (typeof import('@codemirror/autocomplete'))['startCompletion'];
  codeMirrorDiv = ui.div('', {style: {border: 'dotted 1px var(--grey-3)'}});
  errorDiv = ui.div('', 'cm-errort-div cm-hint-div');
  hintDiv = ui.div('', 'cm-hint-div');
  columnNames: string[] = [];
  columnNamesLowerCase: string[] = [];
  coreFunctionsNames: string[] = [];
  coreFunctionsParams: {[key: string]: FuncInfo} = {};
  packageFunctionsNames: {[key: string]: string[]} = {};
  fullPackageFunctionNames: string[] = [];
  packageFunctionsParams: {[key: string]: FuncInfo} = {};
  packageNames: string[] = [];
  packageAutocomplete = false;
  functionAutocomplete = false;
  autocompleteEnter = false;
  selectedColumn: DG.Column | null = null;
  error = '';
  changedType = false;
  multipleColsOutput = false;
  mutationObserver: MutationObserver | null = null;
  mouseDownOnCm = false;
  updatePreviewEvent = new Subject<UpdatePreviewParams>();
  widget?: DG.Widget;
  applyFormulaButton?: HTMLButtonElement;
  colNameWidget = '';
  colTypeWidget = '';
  autocompleteOpened = false;
  errorBehavior: ErrorBehaviorSettings = {useValue: false, value: null, errorColumn: false, errorColName: ''};
  /** The column's behavior when the dialog opened, so that an edit resets it only when there was one. */
  initialErrorBehavior: string | null = null;
  errorBehaviorIcon?: HTMLElement;
  previewFailure: PreviewFailure | null = null;

  private get isFilterFormulaEditor(): boolean {
    return this.call.aux['filterFormulaEditor'] == true;
  }

  /** Widget mode with no column at the end of it: the expression itself is the
   *  result, so there is nothing to apply and nothing to preview. Set by hosts
   *  that edit a formula as a *value* — a pipeline node's filter condition, a
   *  viewer's filter property. They read the text back by subscribing to
   *  `call.inputParams['expression'].onChanged`, which the debounced publish
   *  below feeds. */
  private get isExpressionEditor(): boolean {
    return this.call.aux['expressionEditorOnly'] == true;
  }

  /** Expression mode AS THE HOSTED WIDGET. "Edit in dialog" opens a second
   *  editor on the SAME call, so the dialog sees `expressionEditorOnly` too —
   *  but a dialog has a preview grid and must build it. Without this
   *  distinction the dialog silently took the widget's no-preview path: its
   *  grid never updated, and it republished the formula on every keystroke,
   *  which made the host rebuild the panel and pull focus out of the dialog
   *  mid-word. */
  private get isWidgetExpressionEditor(): boolean {
    return this.widget != null && this.isExpressionEditor;
  }

  constructor(call: DG.FuncCall, widget?: DG.Widget) {
    // `widget`, not `this.widget` — the field is assigned below, so this always
    // read undefined and every widget-hosted editor got the tall dialog height.
    this.codeMirrorDiv.classList.add(widget ? 'add-new-column-widget-cm-div' : 'add-new-column-dialog-cm-div');
    this.call = call;
    const table = call.getParamValue('table');

    DG.debounce(this.updatePreviewEvent, this.isExpressionEditor ? EXPRESSION_PUBLISH_DEBOUNCE_MS : 1000)
      .subscribe(async (params: UpdatePreviewParams) => {
        if (this.isWidgetExpressionEditor) {
          this.call.setParamValue('expression', params.expression);
          await this.validateExpressionOnly(params.expression);
          return;
        }
        await this.updatePreview(params.expression, params.changeName);
      });

    if (table) {
      this.sourceDf = table;
      this.edit = table.columns.names().includes(call?.getParamValue('name'));
    } else
      this.sourceDf = grok.shell.t;

    if (widget)
      this.widget = widget;
    else {
      this.dialogTitle = this.isFilterFormulaEditor || this.isExpressionEditor ?
        'Edit Formula' : (this.edit ? this.editColumnTitle : this.addColumnTitle);
      this.uiDialog = ui.dialog({title: this.dialogTitle, helpUrl: this.helpUrl});
      this.uiDialog.root.classList.add('add-new-column-dialog-root');
    }

    if (this.sourceDf) {
      if (!this.sourceDf.rowCount) {
        grok.shell.error('Column can not be added to empty dataframe');
        return;
      }
      this.columnNames = this.sourceDf.columns.names();
      this.columnNamesLowerCase = this.sourceDf.columns.names().map((it) => it.toLowerCase());
      this.hintDiv.append(ui.divText(DEFAULT_HINT));
      this.init();
    } else
      grok.shell.error('Table not found');
  }

  /** Initializes all parameters and opens a Dialog Window. */
  async init(): Promise<void> {
    // preview df will be used for both widget and dialog
    const previewRowCount = Math.min(this.sourceDf!.rowCount, this.maxPreviewRowCount);
    this.previwDf = this.sourceDf!.clone(DG.BitSet.create(previewRowCount, (idx) => idx < previewRowCount));

    if (!this.widget) {
      this.inputName = this.initInputName();
      this.inputType = this.initInputType();
      if (!this.isFilterFormulaEditor && !this.isExpressionEditor)
        this.initErrorBehavior();

      // Not necessary, but if the Dialog knows about inputs, then it can implement extra-logic:
      this.uiDialog!
        .add(this.inputName)
        .add(this.inputType);

      if (this.isFilterFormulaEditor) {
        // if the editor is created for editing viewer filter formula, we do not need name and type inputs, and they must be fixed
        this.inputName!.root.style.display = 'none';
        this.inputType!.root.style.display = 'none';
        this.inputName!.value = 'Filter Formula'; // does not matter, not used anywhere
        this.inputType!.value = DG.COLUMN_TYPE.BOOL; // needs to be bool only to assist with validation
      } else if (this.isExpressionEditor) {
        // Opened from an expression editor: the formula is the whole result, so
        // there is no column to name or type — the host's own parameters decide
        // that. Preview and validation still run, against the call's type.
        this.inputName!.root.style.display = 'none';
        this.inputType!.root.style.display = 'none';
        this.inputName!.value = this.call.getParamValue('name') || 'Formula';
      }

      this.uiDialog!
        .add(await this.initUiLayout())
        .onOK(async () => {
          await this.addNewColumnAction();
        });
      // OK and the history read the editor: create it before the dialog is shown,
      // but after OK exists, so that validating the initial formula can disable it
      this.codeMirror = await this.initCodeMirror();
      this.uiDialog!.show({resizable: true, width: 750, height: 540});

      this.uiDialog!.onClose.subscribe((_) => {
        this.codeMirror?.destroy();
        this.mutationObserver?.disconnect();
      });

      this.uiDialog!.history(
        () => this.saveInputHistory(),
        (x) => this.loadInputHistory(x),
      );
      this.prepareForSeleniumTests();
    } else {
      const editButton = ui.button('Edit in dialog', () => {
        this.call.setParamValue('expression', this.codeMirror!.state.doc.toString());
        if (this.applyFormulaButton) this.applyFormulaButton.disabled = true;
        editButton.disabled = true;
        const editDlg = new AddNewColumnDialog(this.call);
        editDlg.uiDialog?.onCancel(() => {
          if (this.applyFormulaButton) this.applyFormulaButton.disabled = false;
          editButton.disabled = false;
        });
        // Both editors are open on one call, and only the dialog's CodeMirror
        // knows what was accepted — pull it back so the widget doesn't keep
        // showing the pre-edit formula (and re-publish it as if nothing changed).
        editDlg.uiDialog?.onClose.subscribe(() => {
          if (this.applyFormulaButton) this.applyFormulaButton.disabled = false;
          editButton.disabled = false;
          this.setExpressionText(this.call.getParamValue('expression') ?? '');
        });
      }, 'Edit with preview');
      // No Apply in expression mode — the host owns the value, and a button that
      // silently appended a column to the user's table would be a trap.
      if (!this.isWidgetExpressionEditor) {
        this.applyFormulaButton = ui.button('Apply', async () => {
          this.applyFormulaButton!.disabled = true;
          await this.addNewColumnAction();
          this.applyFormulaButton!.disabled = false;
        }, 'Apply to the column');
      }
      const buttons: HTMLElement[] = [editButton];
      if (this.applyFormulaButton) buttons.push(this.applyFormulaButton);
      this.widget.root.append(ui.divV([
        this.codeMirrorDiv!,
        this.errorDiv,
        ui.divH(buttons, {style: {justifyContent: 'right'}}),
      ], {style: {maxWidth: '400px'}}));
      this.widget.detach = () => {
        this.mutationObserver?.disconnect();
        this.codeMirror?.destroy();
      };
      this.codeMirror = await this.initCodeMirror();
    }

    this.codeMirrorDiv.addEventListener('keydown', (e: KeyboardEvent) => {
      //do not close the dialog when autocompleting using Enter button
      if (e.code === 'Enter' && this.autocompleteEnter) {
        e.stopPropagation();
        this.autocompleteEnter = false;
      } else if (e.key === 'Escape') //do not close the dialog if press Ecs over the codeMirror
        e.stopPropagation();
      else if (e.code === 'KeyA' && (e.ctrlKey || e.metaKey)) {
        e.stopPropagation();
        this.codeMirror?.dispatch({
          selection: {
            anchor: 0,
            head: this.codeMirror?.state.doc.length,
          },
        });
      }
    });
    //set initial focus on code mirror
    // Dialogs only. A hosted widget is mounted by whatever renders the panel it
    // lives in, and grabbing focus 50ms later steals it from wherever the user
    // actually is — including a dialog this very widget opened.
    if (!this.widget)
      ui.tools.waitForElementInDom(this.codeMirrorDiv).then(() => setTimeout(() => this.codeMirror?.focus(), 50));

    if (!this.call.getParamValue('expression')) {
      const columnsAndSelections = this.getColumnNamesAndSelections(this.codeMirror!.state.doc.toString());
      this.error = this.validateFormula(this.codeMirror!.state.doc.toString(), columnsAndSelections.columnNames,
        columnsAndSelections.isSingleCol);
      if (this.isWidgetExpressionEditor)
        await this.validateExpressionOnly(this.codeMirror!.state.doc.toString());
      else
        await this.updatePreview(this.codeMirror!.state.doc.toString(), false);
    }
    this.prepareFunctionsListForAutocomplete();
  }

  /** The functions a formula can call: one scalar result, or a vector function or an accessor. */
  static formulaFunctions(): DG.Func[] {
    const returnTypeCond = (it: DG.Func) => {
      return (DG.TYPES_SCALAR.has(it.outputs[0].propertyType) ||
       ALLOWED_OUTPUT_TYPES.includes(it.outputs[0].propertyType)) || it.options['vectorFunc'] || it.options[DG.FuncOptions.Accessor];
    };
    return DG.Func.find().filter((it) => TAGS_TO_EXCLUDE.every((tag) => !it.hasTag(tag)) && it.outputs.length === 1 &&
      returnTypeCond(it) && !PACKAGES_TO_EXCLUDE.includes(AddNewColumnDialog.packageName(it) ?? ''));
  }

  /** Null for a core function, whose `package` throws. */
  static packageName(func: DG.Func): string | null {
    try {
      return func.package.name;
    } catch {
      return null;
    }
  }

  /** What a formula calls the function by. */
  static formulaName(func: DG.Func, packageName = AddNewColumnDialog.packageName(func)): string {
    return packageName ? `${packageName}:${func.name}` : func.nqName.startsWith('core:') ? func.name : func.nqName;
  }

  prepareFunctionsListForAutocomplete() {
    for (const func of AddNewColumnDialog.formulaFunctions()) {
      const params: PropInfo[] = func.inputs.map((it) => {
        return {propName: it.name, propertyType: it.propertyType, semType: it.semType,
          tableParam: it.options[DG.FuncParamOptions.Table], columnTypeFilter: it.columnTypeFilter ?? undefined};
      });
      //the last param in the list is return value
      params.push({propName: FUNC_OUTPUT_TYPE, propertyType: func.outputs[0].propertyType,
        semType: func.outputs[0].semType});
      const funcInfo = {params: params, isVectorFunc: func.options['vectorFunc'], func};
      const packageName = AddNewColumnDialog.packageName(func);
      const formulaName = AddNewColumnDialog.formulaName(func, packageName);
      if (!packageName) {
        this.coreFunctionsNames.push(formulaName);
        this.coreFunctionsParams[formulaName] = funcInfo;
        continue;
      }
      if (!this.packageFunctionsNames[packageName]) {
        this.packageNames.push(packageName);
        this.packageFunctionsNames[packageName] = [];
      }
      this.packageFunctionsNames[packageName].push(func.name);
      this.fullPackageFunctionNames.push(formulaName);
      this.packageFunctionsParams[formulaName] = funcInfo;
    }
  }

  /** Prepares form inputs for Selenium tests by given them unique names. */
  prepareForSeleniumTests() {
    (this.inputName!.input as HTMLInputElement).name = 'input-Add-New-Column---Name';
    (this.inputType!.input as HTMLInputElement).name = 'input-Add-New-Column---Type';
    this.uiDialog!.getButton('OK').name = 'button-Add-New-Column---OK';
    this.uiDialog!.getButton('CANCEL').name = 'button-Add-New-Column---CANCEL';
  }

  /** Returns values of the input fields to be saved in history. */
  saveInputHistory(): any {
    const typeForHistory =
        this.getSelectedType()[0] == this.autoType ?
          this.resultColumnType :
        this.inputType!.value;

    return Object.fromEntries([
      [this.placeholderName, this.inputName!.value],
      [this.placeholderType, typeForHistory],
      [this.placeholderExpression, this.codeMirror!.state.doc.toString()],
    ]);
  }

  /** Loads values of the input fields from the history and applies them. */
  loadInputHistory(history: any): void {
    this.inputName!.value = history[this.placeholderName];
    this.inputType!.value = history[this.placeholderType];
    this.codeMirror!.dispatch({changes: {
      from: 0,
      to: this.codeMirror!.state.doc.length,
      insert: history[this.placeholderExpression],
    }});
  }

  /** Creates and initializes the "Column Name" input field. */
  initInputName(): DG.InputBase {
    const control = ui.input.string('', {value: ''});
    control.onInput.subscribe(async () => {
      if (!this.codeMirror)
        return;
      await this.updatePreview(this.codeMirror.state.doc.toString(), true);
    });
    control.setTooltip(this.tooltips['name']);

    const input = control.input as HTMLInputElement;
    input.classList.add('ui-input-addnewcolumn-name');
    input.placeholder = this.placeholderName;
    if (this.call.getParamValue('name'))
      input.value = this.call.getParamValue('name');

    return control;
  }

  /** Creates and initializes the "Column Type" input field. */
  initInputType(): DG.InputBase {
    const defaultChoice = `${this.autoType} (${this.defaultType})`;
    this.supportedTypes.unshift(defaultChoice); // The first item of the ChoiceBox will be "Auto".
    this.supportedTypes.push(this.plainTextType); // The last item of the ChoiceBox will be "Treat As String".

    const control = ui.input.choice('', {value: this.call.getParamValue('table') && this.call.getParamValue('type') ?
      this.call.getParamValue('type') : defaultChoice, items: this.supportedTypes});
    control.onInput.subscribe(async () => {
      this.changedType = true;
      if (!this.codeMirror)
        return;
      await this.updatePreview(this.codeMirror.state.doc.toString(), false);
    });
    control.setTooltip(this.tooltips['type']);

    const input = control.input as HTMLInputElement;
    input.classList.add('ui-input-addnewcolumn-type');
    input.insertBefore(ui.element('hr'), // Separator before the last item in the ChoiceBox.
      (input as any)[(input as any).length - 1]);

    return control;
  }

  /** Adds the icon next to the type that sets what happens to the rows the formula fails on. */
  initErrorBehavior(): void {
    if (!DG.Func.find({name: 'AddNewColumn'})[0]?.inputs.some((p) => p.name === 'errorBehavior' && p.propertyType === DG.TYPE.MAP))
      return;
    const col = this.edit ? this.sourceDf!.col(this.call.getParamValue('name')) : null;
    this.initialErrorBehavior = col?.getTag(DG.Tags.FormulaErrorBehavior) || null;
    // an edit starts from the column's tag, an add from what the call it was opened with already carries
    const saved: ErrorBehaviorParam | null = this.initialErrorBehavior ? JSON.parse(this.initialErrorBehavior) :
      this.edit ? null : this.call.getParamValue('errorBehavior') ?? null;
    if (saved) {
      const v = saved.valueOnError;
      const value = v == null ? null : col?.type === DG.COLUMN_TYPE.DATE_TIME ? dayjs(dayjs.utc(`${v}`).format(WALL_CLOCK_FORMAT)) :
        col?.type === DG.COLUMN_TYPE.QNUM ? DG.Qnum.parse(`${v}`) : v;
      this.errorBehavior = {useValue: value != null, value, valueType: col?.type,
        errorColumn: !!saved.errorColName, errorColName: saved.errorColName ?? ''};
    }
    this.errorBehaviorIcon = ui.iconFA('cog', () => this.showErrorBehaviorPopup());
    this.errorBehaviorIcon.classList.add('add-new-column-error-behavior-icon');
    this.errorBehaviorIcon.setAttribute('aria-label', 'Rows that fail');
    ui.tooltip.bind(this.errorBehaviorIcon, () => this.createErrorBehaviorTooltip());
    this.inputType!.root.append(this.errorBehaviorIcon);
    this.updateErrorBehaviorIcon();
  }

  /** The type of the new column, which is also the type of the value that failed rows get. */
  getErrorValueType(): string {
    const [type, treatAsString] = this.getSelectedType();
    return treatAsString ? DG.COLUMN_TYPE.STRING : type !== this.autoType ? type : this.resultColumnType ?? DG.COLUMN_TYPE.STRING;
  }

  /** The value that failed rows get; null when they are left empty. */
  getErrorValue(): ErrorValue | null {
    const b = this.errorBehavior;
    return b.useValue && b.value != null && (b.valueType == null || b.valueType === this.getErrorValueType()) ? b.value : null;
  }

  /** [getErrorValue] as a column stores it: the date input edits local time, and date columns keep the time as UTC. */
  getErrorColumnValue(): ErrorValue | null {
    const value = this.getErrorValue();
    return dayjs.isDayjs(value) ? dayjs.utc(value.format(WALL_CLOCK_FORMAT)) : value;
  }

  formatErrorValue(value: ErrorValue): string {
    if (dayjs.isDayjs(value))
      return value.format(value.hour() || value.minute() ? 'YYYY-MM-DD HH:mm' : 'YYYY-MM-DD');
    return typeof value === 'number' && this.getErrorValueType() === DG.COLUMN_TYPE.QNUM ? DG.Qnum.toString(value) : `${value}`;
  }

  /** The name typed in for the error column, or the one suggested from the result column's name. */
  getErrorColName(): string {
    const b = this.errorBehavior;
    return b.errorColNameSuggested ? `${this.getResultColumnName().colName} errors` : b.errorColName;
  }

  /** The `errorBehavior` parameter of AddNewColumn and EditColumnFormula; null when failed rows are just left empty. */
  getErrorBehaviorParam(): ErrorBehaviorParam | null {
    const value = this.getErrorColumnValue();
    const errorColName = this.errorBehavior.errorColumn ? this.getErrorColName().trim() : '';
    if (value == null && !errorColName)
      return null;
    const param: ErrorBehaviorParam = {};
    const isQnum = this.getErrorValueType() === DG.COLUMN_TYPE.QNUM;
    if (value != null)
      param.valueOnError = dayjs.isDayjs(value) ? value.toISOString() : isQnum && typeof value === 'number' ? DG.Qnum.toString(value) : value;
    if (errorColName)
      param.errorColName = errorColName;
    return param;
  }

  createErrorBehaviorTooltip(): HTMLElement {
    const value = this.getErrorValue();
    const lines = [`If a row fails: ${value == null ? 'leave it empty' : `use ${this.formatErrorValue(value)}`}`];
    const param = this.getErrorBehaviorParam();
    if (param?.errorColName)
      lines.push(`Error column: ${param.errorColName}`);
    return ui.divV(lines.map((line) => ui.divText(line)));
  }

  updateErrorBehaviorIcon(): void {
    this.errorBehaviorIcon?.classList.toggle('add-new-column-error-behavior-set', this.getErrorBehaviorParam() != null);
  }

  async showErrorBehaviorPopup(): Promise<void> {
    // the value's editor takes the type the formula returns: opened within the preview's debounce, it would be a
    // string editor whose value the computed type then discards
    const expression = this.codeMirror?.state.doc.toString();
    if (expression != null && expression !== this.previewedExpression)
      await this.updatePreview(expression, false).catch(() => {});
    this.openErrorBehaviorPopup();
  }

  /** Rows are hidden rather than removed: the popup closes on a click whose target has left the DOM. */
  private openErrorBehaviorPopup(): void {
    const b = this.errorBehavior;
    const changed = () => {
      value.root.style.display = b.useValue ? '' : 'none';
      name.root.style.display = b.errorColumn ? '' : 'none';
      this.updateErrorBehaviorIcon();
      if (this.codeMirror)
        this.updatePreviewEvent.next({expression: this.codeMirror.state.doc.toString(), changeName: false});
    };
    const mode = ui.input.choice('If a row fails', {value: b.useValue ? USE_VALUE : LEAVE_EMPTY,
      items: [LEAVE_EMPTY, USE_VALUE], onValueChanged: (v) => {
        b.useValue = v === USE_VALUE;
        changed();
      }});
    const value = this.createErrorValueInput(changed);
    const errorColumn = ui.input.bool('Error column', {value: b.errorColumn, onValueChanged: (v) => {
      b.errorColumn = v;
      if (v && !b.errorColName) {
        b.errorColNameSuggested = true;
        name.value = this.getErrorColName();
      }
      changed();
    }});
    const name = ui.input.string('Column name', {value: this.getErrorColName(), onValueChanged: (v) => {
      if (v === this.getErrorColName())
        return;
      b.errorColName = v;
      b.errorColNameSuggested = false;
      changed();
    }});
    value.root.style.display = b.useValue ? '' : 'none';
    name.root.style.display = b.errorColumn ? '' : 'none';
    ui.showPopup(ui.div([ui.form([mode, value, errorColumn, name])], 'add-new-column-error-popup'),
      this.errorBehaviorIcon!, {vertical: true});
  }

  /** The editor of the value that failed rows get, for the type of the new column. */
  createErrorValueInput(onChanged: () => void): DG.InputBase<ErrorValue | null> {
    const b = this.errorBehavior;
    const type = this.getErrorValueType();
    if (b.valueType != null && b.valueType !== type)
      b.value = type === DG.COLUMN_TYPE.BOOL ? false : null;
    b.valueType = type;
    const onValueChanged = (v: ErrorValue | null) => {
      b.value = v;
      onChanged();
    };
    const number = typeof b.value === 'number' ? b.value : undefined;
    if (type === DG.COLUMN_TYPE.INT)
      return ui.input.int('Value', {value: number, showPlusMinus: true, onValueChanged});
    if (type === DG.COLUMN_TYPE.FLOAT)
      return ui.input.float('Value', {value: number, onValueChanged});
    if (type === DG.COLUMN_TYPE.BOOL)
      return ui.input.bool('Value', {value: b.value === true, onValueChanged});
    return ui.input.forProperty(DG.Property.js('Value', type as DG.TYPE), null, {value: b.value, onValueChanged});
  }

  /** How many rows [errors], a formula's column of per-row messages, lists, and the first of them; null when none. */
  countFailures(errors: DG.Column | null): PreviewFailure | null {
    if (!errors)
      return null;
    let failed = 0;
    let row = -1;
    for (let i = 0; i < errors.length; i++) {
      if (errors.isNone(i))
        continue;
      failed++;
      if (row < 0)
        row = i;
    }
    return failed ? {failed, total: errors.length, row, message: errors.get(row)} : null;
  }

  /** Says how many rows failed and what they got. [preview] tells the preview rows from the added column. */
  createFailureText(failure: PreviewFailure, preview: boolean, change: () => void): HTMLElement {
    const value = this.getErrorValue();
    const param = this.getErrorBehaviorParam();
    const outcome = value == null ? 'left empty' : `filled with ${this.formatErrorValue(value)}`;
    const messages = param?.errorColName ? ` Messages are in "${param.errorColName}".` : '';
    const text = ui.divText(`${failure.failed} of ${failure.total} ${preview ? 'preview rows failed and will be' : 'rows failed and were'} ` +
      `${outcome}.${messages} First, row ${failure.row + 1}: ${failure.message.split('\n')[0].replace(/^\w*(Exception|Error): /, '')} `);
    text.append(ui.link('Change...', change, 'Set what happens to the rows that fail'));
    return text;
  }

  createPreviewFailureLine(): HTMLElement | null {
    if (!this.previewFailure || !this.errorBehaviorIcon)
      return null;
    return ui.divH([ui.iconFA('exclamation-triangle'), this.createFailureText(this.previewFailure, true, () => this.showErrorBehaviorPopup())],
      'cm-warning-div add-new-column-failure');
  }

  /** Warns when rows of the column just added or edited failed, which its error column tells, when it has one. */
  reportFailedRows(col: DG.Column | null): void {
    const errors = col?.dataFrame?.columns.toList().find((c) => c.getTag(DG.Tags.FormulaErrorColumn) === col.name);
    const failure = this.countFailures(errors ?? null);
    if (!failure || !this.errorBehaviorIcon)
      return;
    grok.shell.warning(ui.divV([ui.divText(`${this.edit ? 'Updated' : 'Added'} "${col!.name}".`),
      this.createFailureText(failure, false, () => new AddNewColumnDialog(prepareAddNewColumnFuncCall(col!)))]));
  }


  async initCodeMirror(): Promise<EditorView> {
    const {EditorView, keymap, hoverTooltip, Decoration} = await import('@codemirror/view');
    const {EditorState, EditorSelection, StateEffect, StateField} = await import('@codemirror/state');
    const {autocompletion, startCompletion} = await import('@codemirror/autocomplete');
    const {minimalSetup} = await import('codemirror');
    const {bracketMatching} = await import('@codemirror/language');
    this._EditorSelection = EditorSelection;
    this._hoverTooltip = hoverTooltip;
    this._startCompletion = startCompletion;

    this.codeMirrorDiv!.onclick = () => {
      cm.focus();
    };

    this.codeMirrorDiv!.onmousedown = () => {
      this.mouseDownOnCm = true;
    };

    if (!this.widget) {
      this.uiDialog!.root.onmouseleave = () => {
        if (this.mouseDownOnCm) {
          this.mouseDownOnCm = false;
          cm.focus();
        }
      };

      this.uiDialog!.root.onclick = () => {
        setTimeout(() => {
          this.setCodeMirrorFocus(cm);
        }, 100);
      };

      // Columns and functions can be drag-n-dropped into the Expression field:
      ui.makeDroppable(this.codeMirrorDiv!, {
        acceptDrop: (dragObject) => this.typeOf(dragObject, DG.Column, DG.Func),
        doDrop: (args) => {
          cm.focus();
          this.insertIntoCodeMirror(args.dragObject, cm);
        },
      });
    }

    //autocompletion extension
    const autocomplete = autocompletion({
      override: [this.functionsCompletions(this.columnNames, this.packageNames, this.fullPackageFunctionNames,
        this.coreFunctionsNames, this.packageFunctionsNames, this.packageFunctionsParams, this.coreFunctionsParams)],
      activateOnCompletion: ({apply, type}) => {
        this.autocompleteEnter = true;
        // An argument picked from the table/column selector is complete in itself.
        if (type === ARG_COMPLETION_TYPE)
          return false;
        //check for column autocompletion
        if (typeof apply === 'string' && (apply.startsWith('{') ||
          apply.endsWith('}') || apply.startsWith('[') || apply.endsWith(']')))
          return true;
        //in case this is not a column name - we have either package or function
        this.packageAutocomplete = typeof apply === 'string' && apply.slice(-1) === ':';
        this.functionAutocomplete = !this.packageAutocomplete;
        return this.packageAutocomplete;
      },
      closeOnBlur: false,
    });

    //functions tooltip extension
    const wordHover = this.hoverTooltipCustom();

    //highlight column names
    const addColHighlight = StateEffect.define<{from: number, to: number}>({
      map: ({from, to}, change) => ({from: change.mapPos(from), to: change.mapPos(to)}),
    });

    //highlight unmatched parentheses
    const addUnmatchedParentheses = StateEffect.define<{ from: number, to: number }>({
      map: ({from, to}, change) => ({from: change.mapPos(from), to: change.mapPos(to)}),
    });

    //highlight text within quotes
    const addTextWithinQuotes = StateEffect.define<{ from: number, to: number }>({
      map: ({from, to}, change) => ({from: change.mapPos(from), to: change.mapPos(to)}),
    });

    //remove all highlights
    const removeHighlight = StateEffect.define<{ from: number, to: number }>({
      map: ({from, to}, change) => ({from: change.mapPos(from), to: change.mapPos(to)}),
    });

    const highlightMark = Decoration.mark({class: 'cm-column-name'});
    const unmatchedParenthesesMark = Decoration.mark({class: 'cm-unmatched-bracket'});
    const withinQuotesMark = Decoration.mark({class: 'cm-within-quotes'});
    const highlightTheme = EditorView.baseTheme({
      '.cm-column-name': {
        'color': 'var(--blue-2)',
        'font-weight': 'bold',
      },
      '.cm-unmatched-bracket': {
        'color': 'red',
        'font-weight': 'bold',
      },
      '.cm-within-quotes': {
        'color': '#c27706',
      },
    });

    const highlightField = StateField.define<DecorationSet>({
      create() {
        return Decoration.none;
      },
      update(underlines, tr) {
        underlines = underlines.map(tr.changes);
        for (const e of tr.effects) {
          if (e.is(addColHighlight)) {
            underlines = underlines.update({
              add: [highlightMark.range(e.value.from, e.value.to)],
            });
          } else if (e.is(addUnmatchedParentheses)) {
            underlines = underlines.update({
              add: [unmatchedParenthesesMark.range(e.value.from, e.value.to)],
            });
          } else if (e.is(addTextWithinQuotes)) {
            underlines = underlines.update({
              add: [withinQuotesMark.range(e.value.from, e.value.to)],
            });
          } else if (e.is(removeHighlight))
            underlines = Decoration.none;
        }
        return underlines;
      },
      provide: (f) => EditorView.decorations.from(f),
    });

    const setSelection = (view: EditorView, selections: any[], stateEffect: StateEffectType<unknown>) => {
      const effects: StateEffect<unknown>[] = selections.map(({from, to}) => stateEffect.of({from, to}));
      if (!effects.length)
        return false;

      if (!view.state.field(highlightField, false))
        effects.push(StateEffect.appendConfig.of([highlightField, highlightTheme]));
      view.dispatch({effects});
      return true;
    };

    const cutSelection = (v: EditorView) => {
      const selectionContents = v.state.sliceDoc(v.state.selection.main.from, v.state.selection.main.to);
      navigator.clipboard.writeText(selectionContents);
      v.dispatch({changes: {from: v.state.selection.main.from, to: v.state.selection.main.to, insert: ''}});
      return true;
    };

    // const addRegexpSelection = (regexp: string, stateEffect: StateEffectType<{ from: number; to: number; }>) => {
    //   const cursor = new RegExpCursor(cm.state.doc, regexp);

    //   const selections = [];
    //   while (!cursor.done) {
    //     cursor.next();
    //     if (cursor.value.from !== -1 && cursor.value.to !== -1)
    //       selections.push({from: cursor.value.from, to: cursor.value.to});
    //   }
    //   if (selections.length)
    //     setSelection(cm, selections, stateEffect);
    // };

    //create code mirror
    const cm = new EditorView({
      parent: this.codeMirrorDiv!,
      state: EditorState.create({
        doc: '',
        extensions: [
          EditorView.lineWrapping,
          autocomplete,
          wordHover,
          minimalSetup,
          highlightTheme,
          highlightField,
          bracketMatching({brackets: '()[]{}'}),
          keymap.of([
            {
              key: 'Shift-Delete',
              run: cutSelection,
            },
          ]),
          EditorView.updateListener.of(async (e: ViewUpdate) => {
            //update hint: the function under the caret, else the call the caret is inside of
            ui.empty(this.hintDiv);
            const head = cm.state.selection.main.head;
            const resFunc = this.getFunctionNameAtPosition(cm, head, -1);
            const fullFuncName = resFunc?.funcName;
            const hintFuncName = resFunc?.signature ? fullFuncName : this.getCallContext(cm.state.doc.toString(), head)?.funcName;
            const hint = hintFuncName ? this.functionInfo(hintFuncName) : [];
            this.hintDiv.append(...(hint.length ? hint : [ui.divText(DEFAULT_HINT)]));

            // In a widget this would replace the context panel that hosts the editor.
            if (!this.widget && e.selectionSet && e.transactions.some((tr) => tr.isUserEvent('select'))) {
              const func = fullFuncName ? this.findFunc(fullFuncName) : null;
              if (func)
                grok.shell.o = func;
            }

            //return in case formula hasn't been changed
            if (!e.docChanged)
              return;

            this.setCodeMirrorFocus(cm);

            const cmValue = cm.state.doc.toString();

            //remove highlight
            setSelection(cm, [{from: 0, to: cmValue.length}], removeHighlight);

            const columnsAndSelections = this.getColumnNamesAndSelections(cmValue);

            //add column highlight
            setSelection(cm, columnsAndSelections.columnSelections, addColHighlight);

            //add text in quotes addTextWithinQuotes
            setSelection(cm, columnsAndSelections.quotesSelection, addTextWithinQuotes);

            setSelection(cm, columnsAndSelections.unmatchedBracketsSelections, addUnmatchedParentheses);

            if (!this.widget) {
              (this.inputName!.input as HTMLInputElement).placeholder =
                ((!cmValue || (cmValue.length > this.maxAutoNameLength)) ? this.placeholderName : cmValue).trim();
            }
            this.error = '';
            if (cmValue) {
              if (this.packageAutocomplete) {
                // a completion cannot start inside the editor's update listener
                setTimeout(() => startCompletion(cm));
              } else if (fullFuncName?.includes(':')) {
                const packAndFuncNames = fullFuncName.split(':');
                const packName: string | undefined =
                  getKeyCaseInsensitive(this.packageFunctionsNames, packAndFuncNames[0]);
                if (!packName || !this.packageNames.includes(packName))
                  this.error = `Package ${packAndFuncNames[0]} not found`;
                else if (packAndFuncNames[1] && packName &&
                    !this.packageFunctionsNames[packName]
                      .some((it) => it.toLowerCase() === packAndFuncNames[1].toLowerCase()))
                  this.error = `Function ${packAndFuncNames[1]} not found in ${packAndFuncNames[0]} package`;
                else {
                  this.error = this.validateFormula(cmValue, columnsAndSelections.columnNames,
                    columnsAndSelections.isSingleCol);
                }
              } else {
                if (this.functionAutocomplete)
                  this.setSelection(cm.state.selection.main.head, true);
                this.error = this.validateFormula(cmValue, columnsAndSelections.columnNames,
                  columnsAndSelections.isSingleCol);
              }
            }
            this.packageAutocomplete = false;
            this.functionAutocomplete = false;
            if (!this.autocompleteOpened)
              this.updateError();
            //in case of syntax error we try to run expression to save string interpolation functionality
            this.updatePreviewEvent
              .next({expression: cmValue, changeName: false});
          }),
        ],
      }),
    });

    //remove error in case autocomplete is open
    this.mutationObserver = new MutationObserver((mutationsList, observer) => {
      mutationsList.forEach((m) => {
        if (Array.from(m.removedNodes)
          .filter((it) => (it as HTMLElement).classList.contains('cm-tooltip-autocomplete')).length) {
          this.autocompleteOpened = false;
          this.updateError();
          return;
        }
        if (Array.from(m.addedNodes)
          .filter((it) => (it as HTMLElement).classList.contains('cm-tooltip-autocomplete')).length) {
          this.autocompleteOpened = true;
          ui.empty(this.errorDiv);
        }
      });
    });
    this.mutationObserver.observe(cm.dom, {attributes: true, childList: true});

    if (this.call.getParamValue('expression')) {
      cm!.dispatch({
        changes: {
          from: 0,
          to: cm.state.doc.length,
          insert: this.call.getParamValue('expression'),
        },
      });
    }

    return cm;
  }

  updateError() {
    ui.empty(this.errorDiv);
    const failure = this.error ? null : this.createPreviewFailureLine();
    if (this.error)
      this.errorDiv.append(ui.divText(this.error, 'cm-error-div'));
    else if (failure)
      this.errorDiv.append(failure);
    // Expression mode has no button to gate — the error text is the whole
    // feedback, and the host stores whatever the user typed either way.
    const buttonToDisable = this.widget ? this.applyFormulaButton : this.uiDialog!.getButton('OK');
    if (buttonToDisable)
      buttonToDisable.disabled = !!this.error && this.error !== SYNTAX_ERROR;
  }

  setCodeMirrorFocus(cm: EditorView) {
    if (!this.widget) {
      if (!this.inputName!.root.contains(document.activeElement) &&
        !this.uiColumns!.contains(document.activeElement) &&
        !this.uiFunctions!.contains(document.activeElement) &&
        !this.inputType!.root.contains(document.activeElement))
        cm!.focus();
    }
  }

  getIntervalsWithinAndOutsideQuotes(formula: string):
    {quotesSelection: {from: number, to: number}[], intervalsWithoutQuotes: [number, number][]} {
    const re = /".*?"|'.*?'/gm;
    let match = null;
    const quotesSelection: {from: number, to: number}[] = [];
    const intervalsWithoutQuotes: [number, number][] = [];
    let counter = 0;
    while ((match = re.exec(formula)) != null) {
      if (!counter && match.index > 0)
        intervalsWithoutQuotes.push([0, match.index]);

      if (counter)
        intervalsWithoutQuotes.push([quotesSelection[counter - 1].to, match.index]);

      quotesSelection.push({from: match.index, to: match.index + match[0].length});
      counter++;
    }
    if (counter) {
      if (quotesSelection[counter - 1].to < formula.length)
        intervalsWithoutQuotes.push([quotesSelection[counter - 1].to, formula.length]);
    } else
      intervalsWithoutQuotes.push([0, formula.length]);


    return {quotesSelection, intervalsWithoutQuotes};
  }

  getColumnNamesAndSelections(formula: string): ColumnNamesAndSelections {
    //first check for parts in quotes and collect indexes outside quotes to check them for column names
    const leadingSpaces = formula.length - formula.trimStart().length;
    const closingSpaces = formula.length - formula.trimEnd().length;
    let isSingleCol = false;
    const columnSelections: {from: number, to: number}[] = [];
    const columnNames: string[] = [];

    const {quotesSelection, intervalsWithoutQuotes} = this.getIntervalsWithinAndOutsideQuotes(formula);

    const openBrackets: number[] = [];
    const closeBrackets: number[] = [];

    const isOpeningBracket = (i: number): string => {
      let bracket = '';
      if (i > 0 && formula[i - 1] === '$')
        bracket = formula[i] === '{' ? '{' : formula[i] === '[' ? '[' : '';
      return bracket;
    };

    const isClosingBracket = (i: number): boolean => AddNewColumnDialog.closesReference(formula, i, closingBracket);
    const getClosingBracketSym = (sym: string) => {
      return sym === '{' ? '}' : sym === '[' ? ']' : '';
    };

    let openingBracket = '';
    let openingBracketIdx: number | null = null;
    let closingBracket = '';
    for (let i = 0; i < intervalsWithoutQuotes.length; i++) {
      for (let j = intervalsWithoutQuotes[i][0]; j < intervalsWithoutQuotes[i][1]; j++) {
        if (formula[j] === '(') {
          openBrackets.push(j);
          continue;
        }
        if (formula[j] === ')') {
          if (!openBrackets.length)
            closeBrackets.push(j);
          else
            openBrackets.pop();
          continue;
        }

        const bracket = isOpeningBracket(j);
        if (!openingBracket && bracket) {
          openingBracket = bracket;
          openingBracketIdx = j - 1;
          closingBracket = getClosingBracketSym(bracket);
          continue;
        }
        if (openingBracket && isClosingBracket(j)) {
          columnSelections.push({from: openingBracketIdx!, to: j + 1});
          columnNames.push(AddNewColumnDialog.unescapeColumnName(formula.substring(openingBracketIdx! + 2, j),
            openingBracket === '['));
          if (openingBracketIdx === 0 + leadingSpaces && j === formula.length - 1 - closingSpaces)
            isSingleCol = true;
          openingBracket = '';
          openingBracketIdx = null;
          closingBracket = '';
        }
      }
    }

    const unmatchedBracketsSelections: {from: number, to: number}[] = [];
    openBrackets.concat(closeBrackets).forEach((it) => {
      unmatchedBracketsSelections.push({from: it, to: it + 1});
    });

    return {quotesSelection, columnSelections, columnNames, isSingleCol, unmatchedBracketsSelections};
  }

  validateFormula(formula: string, columnNames: string[], isSingleCol: boolean): string {
    const unmatchedCols: string[] = [];
    for (const colName of columnNames) {
      const unescapedMatch = grok.functions.handleOuterBracketsInColName(colName, false);
      if (!this.columnNamesLowerCase.includes(unescapedMatch.toLowerCase()) && !unmatchedCols.includes(colName))
        unmatchedCols.push(colName);
    }
    if (unmatchedCols.length) {
      return unmatchedCols.length > 1 ? `Columns ${unmatchedCols.join(',')} are missing` :
        `Column ${unmatchedCols[0]} is missing`;
    }
    //check for single column formula
    if (isSingleCol)
      return '';
    //check syntax errors
    try {
      const funcCall = grok.functions.parse(formula, false);
      if (funcCall.func.outputs.length && (funcCall.func.outputs[0] as DG.Property).type === DG.TYPE.DATA_FRAME)
        this.multipleColsOutput = true;
      const error = this.validateFuncCallTypes(funcCall);
      return this.getErrorMessage(error);
    } catch (e: any) {
      this.multipleColsOutput = false;
      return this.getErrorMessage(e.message ?? e);
    }
  }

  getErrorMessage(message: string) {
    return message?.endsWith(': end of input expected]') ? 'Possible syntax error' : message;
  }

  mappingMatch (type: string, actualType: string) {
    return VALIDATION_TYPES_MAPPING[type.toLowerCase()] &&
      VALIDATION_TYPES_MAPPING[type.toLowerCase()].includes(actualType.toLowerCase());
  }

  validateFuncCallTypes(funcCall: DG.FuncCall): string {
    const innerFuncCalls: string[] = [];
    const actualInputParamTypes: { [key: string]: string } = {};
    const actualInputSemTypes: { [key: string]: string } = {};

    if (funcCall.func.name.toLowerCase() === 'if') {
      try {
        this.getIfFuncOutputParam(funcCall);
      } catch (e: any) {
        return e.message ?? e;
      }
    }
    //collect actual input parameter types
    for (const key of Object.keys(funcCall.inputs)) {
      const value = funcCall.inputs[key];
      if (value instanceof DG.FuncCall) {
        //do not allow functions with multiple outputs
        if (value.func.outputs.length > 1)
          return `Function ${value.func} returns multiple values`;
        //treat $COLUMN_NAME as scalar
        if (value.func.name !== COLUMN_FUNCTION_NAME)
          innerFuncCalls.push(key);
        if (value.func.outputs.length) {
          actualInputParamTypes[key] = value.func.outputs[0].propertyType;
          actualInputSemTypes[key] = value.func.outputs[0].semType;
        } else
          actualInputParamTypes[key] = 'dynamic';
      } else {
        actualInputParamTypes[key] = Array.isArray(value) && value.length !== 0 ?
          typeof value[0] : value == null ? 'undefined' : typeof value; // temp for debug
      }
    }

    //validate types for current function
    for (const property of funcCall.func.inputs) {
      //skip validation of dataframe parameter for vector functions
      if (funcCall.func.options['vectorFunc'] === 'true' && property.propertyType === DG.TYPE.DATA_FRAME)
        continue;
      let actualInputType = actualInputParamTypes[property.name].toLowerCase();
      let actualSemType = actualInputSemTypes[property.name];
      const input = funcCall.inputs[property.name];
      const unresolved = this.unresolvedNameArgument(funcCall, property);
      if (unresolved)
        return unresolved;
      //check for variables missing in the context
      //TODO: preview with variables doesn't work
      if (input?.func && input.func.name === GET_VAR_FUNCTION_NAME) {
        try {
          const res = input.callSync();
          actualInputType = typeof res.getOutputParamValue();
        } catch (e: any) {
          //throw new Error(`Variable ${funcCall.inputs[property.name].inputs['variableName']} is not declared`);
          return e.message ?? e;
        }
      }
      //a nested vector function is computed once per column, and the enclosing call gets its per-row values
      if (actualInputType === DG.TYPE.COLUMN && property.propertyType !== DG.TYPE.COLUMN &&
        input?.func?.options['vectorFunc'] === 'true')
        actualInputType = DG.TYPE.DYNAMIC;
      //handling dynamic type in actual input
      if (actualInputType === DG.TYPE.DYNAMIC) {
        //extract type from column in case $COLUMN_NAME was passed to formula
        if (input?.func && input.func.name === COLUMN_FUNCTION_NAME) {
          actualInputType = this.sourceDf!.col(input.inputs['field'])!.type;
          actualSemType = this.sourceDf!.col(input.inputs['field'])!.semType;
        }
        //handling 'row' function
        //TODO: Handle other similar functions
        for (const reservedFunc of Object.keys(RESERVED_FUNC_NAMES_AND_TYPES)) {
          if (input?.func.name === reservedFunc) {
            actualInputType = RESERVED_FUNC_NAMES_AND_TYPES[reservedFunc];
            break;
          }
        }
      }
      //dynamic allows any type
      if (property.propertyType === DG.TYPE.DYNAMIC || (actualInputType === DG.TYPE.DYNAMIC &&
        property.propertyType !== DG.TYPE.COLUMN && property.propertyType !== DG.TYPE.LIST))
        continue;
      //check for optional parameter
      if ((property.nullable || property.isOptional) && actualInputType === 'undefined')
        continue;
      //check for semType match
      if (property.semType && actualSemType && property.semType !== actualSemType)
        // eslint-disable-next-line max-len
        return `Function ${funcCall.func.name} '${property.name}' param should be ${property.semType} semantic type instead of ${actualSemType}`;
      //check column type
      if (property.propertyType === DG.TYPE.COLUMN) {
        const argFunc: DG.Func | undefined = funcCall.inputs[property.name].func;
        const returnsColumn = argFunc?.outputs[0]?.propertyType === DG.TYPE.COLUMN;
        if (argFunc?.name !== COLUMN_FUNCTION_NAME && !returnsColumn)
          return `Function ${funcCall.func.name} '${property.name}' param should be column type`;
        if (returnsColumn)
          continue;
        if (property.propertySubType && property.propertySubType !== actualInputType &&
          !this.mappingMatch(property.propertySubType, actualInputType))
          // eslint-disable-next-line max-len
          return `Function ${funcCall.func.name} '${property.name}' param should be ${property.propertySubType} column`;
        //check list type
      } else if (property.propertyType === DG.TYPE.LIST) {
        if (!Array.isArray(funcCall.inputs[property.name]))
          return `Function ${funcCall.func.name} '${property.name}' param should be array type`;
        //check type of array if array is not empty
        if (property.propertySubType && property.propertySubType !== actualInputType &&
          !this.mappingMatch(property.propertySubType, actualInputType) && funcCall.inputs[property.name].length > 0)
          // eslint-disable-next-line max-len
          return `Function ${funcCall.func.name} '${property.name}' param should be array of ${property.propertySubType}`;
        //check for typed lists
      } else if (TYPED_LISTS[property.propertyType]) {
        if (!TYPED_LISTS[property.propertyType].includes(actualInputType))
          // eslint-disable-next-line max-len
          return `Function ${funcCall.func.name} '${property.name}' param type should be ${TYPED_LISTS[property.propertyType].join(' or ')} instead of ${actualInputType}`;
      } else {
        //check for type match
        if (property.propertyType !== actualInputType) {
          //check for type match in mapping
          if (!this.mappingMatch(property.propertyType, actualInputType))
            // eslint-disable-next-line max-len
            return `Function ${funcCall.func.name} '${property.name}' param should be ${property.propertyType} type instead of ${actualInputType}`;
        }
      }
    }
    //validate inner func calls recursively
    if (innerFuncCalls.length) {
      for (const param of innerFuncCalls) {
        const error = this.validateFuncCallTypes(funcCall.inputs[param]);
        if (error)
          return error;
      }
    }
    return '';
  }

  /** A table or column passed by name that does not exist, which would fail on every row. */
  private unresolvedNameArgument(funcCall: DG.FuncCall, property: DG.Property): string {
    const name = funcCall.inputs[property.name];
    if (typeof name !== 'string' || !name)
      return '';
    if (property.semType === DG.SEMTYPE.TABLE_NAME)
      return this.tableByName(name) ? '' : `Table ${name} is missing`;
    if (property.semType !== DG.SEMTYPE.COLUMN_NAME)
      return '';
    const tableName = funcCall.inputs[property.options[DG.FuncParamOptions.Table]];
    const table = typeof tableName === 'string' && tableName ? this.tableByName(tableName) : this.sourceDf;
    // a missing table is reported by its own argument
    return !table || table.col(name) ? '' : `Column ${name} is missing`;
  }

  private tableByName(name: string): DG.DataFrame | null {
    return name === this.sourceDf?.name ? this.sourceDf : grok.shell.tableByName(name);
  }

  /** A formula that reads whole columns, the row index or the table gives other values on a few rows. */
  private readsWholeTable(expression: string): boolean {
    if (expression.includes('$['))
      return true;
    try {
      return AddNewColumnDialog.boundToTable(grok.functions.parse(expression, false));
    } catch {
      return false;
    }
  }

  /** Core vector functions read whole columns; a package `vectorFunc` is a row-wise batch. */
  private static boundToTable(call: DG.FuncCall): boolean {
    const func = call.func;
    return TABLE_BOUND_FUNCTION_NAMES.includes(func.name) || (func.options['vectorFunc'] === 'true' && !func.package) ||
      Object.values(call.inputs).some((v) => v instanceof DG.FuncCall && AddNewColumnDialog.boundToTable(v));
  }

  /** A `$[..]` (whole column) or `${..}` reference to the column, written as core's formula parser reads it. */
  static columnReference(name: string, wholeColumn: boolean): string {
    const escaped = AddNewColumnDialog.escapeColumnName(name, wholeColumn);
    return wholeColumn ? `$[${escaped}]` : `\${${escaped}}`;
  }

  /** As core's `replaceColumnName` writes a name: a nested reference escaped by `handleOuterBracketsInColName`,
   * otherwise `\` and `]` escaped with a backslash inside `$[..]`, and `}` as `]>` inside `${..}`. */
  static escapeColumnName(name: string, inBrackets: boolean): string {
    const escaped = grok.functions.handleOuterBracketsInColName(name, true);
    if (escaped.includes('$\\{') || escaped.includes('$\\['))
      return escaped;
    return inBrackets ? escaped.replace(/[\\\]]/g, '\\$&') : escaped.replace(/}/g, ']>');
  }

  /** The name {@link escapeColumnName} wrote, as core's formula parser reads it; a nested reference stays escaped. */
  static unescapeColumnName(name: string, inBrackets: boolean): string {
    if (inBrackets && !name.includes('$\\{') && !name.includes('$\\['))
      name = name.replace(/\\([\\\]])/g, '$1');
    return name.replace(/<\[/g, '{').replace(/]>/g, '}').replace(/\^\^/g, '"');
  }

  /** Whether `text[i]` is the `close` bracket that ends a reference: inside `$[..]` a backslash escapes the next
   * character, so `\\]` ends it. */
  static closesReference(text: string, i: number, close: string): boolean {
    if (text[i] !== close)
      return false;
    let backslashes = 0;
    while (i - backslashes > 0 && text[i - backslashes - 1] === '\\')
      backslashes++;
    return close === ']' ? backslashes % 2 === 0 : backslashes === 0;
  }

  getFunctionNameAtPosition(view: EditorView, pos: number, side: number):
    { funcName: string, signature?: string, start: number, end: number } | null {
    const {from, to, text} = view.state.doc.lineAt(pos);
    if (AddNewColumnDialog.isInQuotes(text, pos - from))
      return null;
    let start = pos; let end = pos;
    while (start > from && /\w|:/.test(text[start - from - 1]))
      start--;
    while (end < to && /\w|:/.test(text[end - from]))
      end++;
    if (start == pos && side < 0 || end == pos && side > 0)
      return null;
    const funcName = text.slice(start - from, end - from);
    return {funcName, signature: this.getSignature(funcName) ?? undefined, start, end};
  }

  inputParams(funcName: string): PropInfo[] {
    return this.getFuncInfo(funcName)?.params.filter((it) => it.propName !== FUNC_OUTPUT_TYPE) ?? [];
  }

  /** `Name(param:type, ...): outputType` for a registered function, or null. */
  getSignature(funcName: string): string | null {
    const info = this.getFuncInfo(funcName);
    if (!info)
      return null;
    const type = (it?: PropInfo) => it?.semType ?? it?.propertyType ?? '';
    const inputs = this.inputParams(funcName);
    return `${funcName}${inputs.length ? `(${inputs.map((it) => `${it.propName}:${type(it)}`).join(', ')})` : ''}: ` +
      type(info.params.find((it) => it.propName === FUNC_OUTPUT_TYPE));
  }

  /** Signature and description of a registered function: the hint line and the autocomplete info. */
  functionInfo(funcName: string): HTMLElement[] {
    const signature = this.getSignature(funcName);
    const description = this.findFunc(funcName)?.description;
    return !signature ? [] :
      [ui.divText(signature), ...(description ? [ui.divText(description, 'cm-hint-description')] : [])];
  }

  hoverTooltipCustom(): Extension {
    return this._hoverTooltip((view: EditorView, pos: number, side: number) => {
      const res = this.getFunctionNameAtPosition(view, pos, side);
      if (!res || !res.signature)
        return null;
      return {
        pos: res.start,
        end: res.end,
        above: true,
        create(view) {
          const dom = document.createElement('div');
          dom.textContent = res.signature!;
          return {dom};
        },
      };
    });
  }

  setSelection(cursorPos: number, fromEnd?: boolean) {
    const openParenthesis = fromEnd ? this.codeMirror!.state.doc.toString().lastIndexOf('(', cursorPos) :
      this.codeMirror!.state.doc.toString().indexOf('(', cursorPos);
    if (openParenthesis === -1)
      return;
    const closeParenthesisIdx = this.codeMirror!.state.doc.toString().indexOf(')', openParenthesis);
    if (closeParenthesisIdx === -1)
      return;
    const commaIdx = this.codeMirror!.state.doc.toString().indexOf(',', openParenthesis);
    let firstParamEnd = commaIdx;
    if (commaIdx === -1 || commaIdx > closeParenthesisIdx)
      firstParamEnd = closeParenthesisIdx;
    this.codeMirror!.dispatch({
      selection: this._EditorSelection.create([
        this._EditorSelection.range(openParenthesis + 1, firstParamEnd),
      ]),
    });
    setTimeout(() => {
      this.codeMirror!.focus();
      if (this.getArgumentParam(this.codeMirror!.state.doc.toString(), firstParamEnd))
        this._startCompletion(this.codeMirror!);
    });
  }

  findFunc(name: string): DG.Func | null {
    return this.getFuncInfo(name)?.func ?? null;
  }

  /** Registered as `Package:name` for package functions and by the bare name for core ones. */
  getFuncInfo(name: string): FuncInfo | null {
    const registry = name.includes(':') ? this.packageFunctionsParams : this.coreFunctionsParams;
    const key = Object.prototype.hasOwnProperty.call(registry, name) ? name : getKeyCaseInsensitive(registry, name);
    return key ? registry[key] : null;
  }

  /** Whether `pos` lies inside a quoted string of `text` (an unclosed one runs to the end), as {@link getCallContext}
   *  reads quotes: a colon there, as in the SMARTS `'[#6]1:[#6]:1'`, names no package. */
  static isInQuotes(text: string, pos: number): boolean {
    for (let i = 0; i < pos; i++) {
      const c = text[i];
      if (c === '"' || c === '\'') {
        const close = text.indexOf(c, i + 1);
        if (close === -1 || close >= pos)
          return true;
        i = close;
      } else if (c === '$' && (text[i + 1] === '{' || text[i + 1] === '[')) {
        const close = text[i + 1] === '{' ? '}' : ']';
        i += 2;
        while (i < text.length && !AddNewColumnDialog.closesReference(text, i, close))
          i++;
      }
    }
    return false;
  }

  /** Scans `text` up to `pos`, treating quoted strings and `${...}` / `$[...]`
   *  column references as opaque, and returns the innermost call still open at `pos`. */
  getCallContext(text: string, pos: number): CallContext | null {
    type Call = {name: string, argStarts: number[], end: number};
    const stack: Call[] = [];
    // The scan continues past the caret so that arguments after it (the table
    // name in Column(columnName, tableName)) are known too.
    const snapshot = () => ({call: stack[stack.length - 1], argIndex: (stack[stack.length - 1]?.argStarts.length ?? 0) - 1});
    let atCaret: {call: Call | undefined, argIndex: number} | null = null;
    for (let i = 0; i < text.length; i++) {
      if (!atCaret && i >= pos)
        atCaret = snapshot();
      const c = text[i];
      if (c === '"' || c === '\'') {
        const close = text.indexOf(c, i + 1);
        i = close === -1 ? text.length : close;
      } else if (c === '$' && (text[i + 1] === '{' || text[i + 1] === '[')) {
        const close = text[i + 1] === '{' ? '}' : ']';
        i += 2;
        while (i < text.length && !AddNewColumnDialog.closesReference(text, i, close))
          i++;
      } else if (c === '(') {
        let start = i;
        while (start > 0 && /[\w:]/.test(text[start - 1]))
          start--;
        stack.push({name: text.slice(start, i), argStarts: [i + 1], end: text.length});
      } else if (c === ')') {
        const closed = stack.pop();
        if (closed)
          closed.end = i;
      } else if (c === ',' && stack.length)
        stack[stack.length - 1].argStarts.push(i + 1);
    }
    atCaret ??= snapshot();
    if (!atCaret.call?.name)
      return null;
    const {name, argStarts, end} = atCaret.call;
    const argIndex = atCaret.argIndex;
    const args = argStarts.map((s, i) => text.slice(s, i + 1 < argStarts.length ? argStarts[i + 1] - 1 : end).trim());
    let argStart = argStarts[argIndex];
    while (argStart < pos && text[argStart] === ' ')
      argStart++;
    return {funcName: name, argIndex, argStart, args};
  }

  /** What a parameter names: a table (`dataframe` type or `TableName` semtype),
   *  a column (`column` type or `ColumnName` semtype), or neither. */
  static argumentKind(param: PropInfo): ArgumentKind | null {
    if (param.propertyType === DG.TYPE.DATA_FRAME || param.semType === DG.SEMTYPE.TABLE_NAME)
      return 'table';
    if (param.propertyType === DG.TYPE.COLUMN || param.semType === DG.SEMTYPE.COLUMN_NAME)
      return 'column';
    return null;
  }

  /** The parameter the caret is inside of, if it names a table or a column. */
  getArgumentParam(text: string, pos: number):
    {ctx: CallContext, param: PropInfo, kind: ArgumentKind, inputs: PropInfo[]} | null {
    const ctx = this.getCallContext(text, pos);
    if (!ctx)
      return null;
    const inputs = this.inputParams(ctx.funcName);
    const param = inputs[ctx.argIndex];
    const kind = param ? AddNewColumnDialog.argumentKind(param) : null;
    return kind ? {ctx, param, kind, inputs} : null;
  }

  /** The table named by the `options.table` parameter, else by the call's table parameter, else the
   *  formula's own table. Only a quoted literal resolves. */
  private tableForColumnArgument(ctx: CallContext, param: PropInfo, inputs: PropInfo[]): DG.DataFrame {
    const tableArgIdx = param.tableParam ? inputs.findIndex((it) => it.propName === param.tableParam) :
      inputs.findIndex((it, i) => i !== ctx.argIndex && AddNewColumnDialog.argumentKind(it) === 'table');
    const tableName = tableArgIdx !== -1 ? (ctx.args[tableArgIdx] ?? '').replace(/^["']|["']$/g, '') : '';
    return (tableName ? grok.shell.tableByName(tableName) : null) ?? this.sourceDf!;
  }

  argumentCompletions(context: CompletionContext): CompletionResult | null {
    const text = context.state.doc.toString();
    const found = this.getArgumentParam(text, context.pos);
    if (!found)
      return null;
    const {ctx, param, kind, inputs} = found;
    const argText = text.slice(ctx.argStart, context.pos);
    if (argText.startsWith('$'))
      return null;
    const quote = argText.startsWith('"') || argText.startsWith('\'') ? argText[0] : '';
    const closed = quote !== '' && text[context.pos] === quote;
    const quoted = (name: string) => `${quote ? '' : '"'}${name}${closed ? '' : (quote || '"')}`;
    let names: string[];
    let apply: (name: string) => string = quoted;
    if (kind === 'table')
      names = grok.shell.tables.map((t) => t.name);
    else {
      const table = this.tableForColumnArgument(ctx, param, inputs);
      const filter = param.columnTypeFilter as DG.ColumnTypeFilter | undefined;
      names = filter ? table.columns.toList().filter((c) => c.matches(filter)).map((c) => c.name) :
        table.columns.names();
      // A `column` parameter on the formula's own table takes a column reference;
      // a string parameter, or a column of another table, takes the name.
      if (table.name === this.sourceDf!.name && param.propertyType === DG.TYPE.COLUMN && !quote) {
        const isAggr = Object.values(DG.AGG).includes(ctx.funcName.toLowerCase() as DG.AGG);
        apply = (name) => AddNewColumnDialog.columnReference(name, isAggr);
      }
    }
    return {
      from: ctx.argStart + quote.length,
      options: names.map((name) => ({label: name, type: ARG_COMPLETION_TYPE, apply: apply(name)})),
      // A placeholder left by the inserted signature is not something the user typed.
      filter: argText !== param.propName,
    };
  }


  /** Creates and initializes the Preview Grid. */
  initUiPreview(): HTMLDivElement {
    this.gridPreview = DG.Viewer.grid(this.previwDf!);
    this.gridPreview.root.classList.add('ui-grid-with-thin-scrollbars');

    // Making the Preview Grid less interactive:
    const props = this.gridPreview.props;
    props.showCellTooltip = false;
    props.showCurrentCellOutline = false;
    props.showDefaultPopupMenu = false;
    props.allowDynamicMenus = false;
    props.autoScrollRowIntoView = false;
    props.autoScrollColumnIntoView = false;
    props.allowRowDragging = false;
    props.allowColReordering = false;
    props.allowEdit = false;
    props.allowColSelection = false;
    props.allowRowSelection = false;
    props.allowBlockSelection = false;
    props.colHeaderFont = props.defaultCellFont;

    const previewRoot = this.gridPreview.root;
    previewRoot.setAttribute('style', 'height: -webkit-fill-available !important;');

    const control = ui.div(previewRoot);
    control.append(this.gridPreview.root);
    control.classList.add('ui-addnewcolumn-preview');
    control.style.flexGrow = '1';
    ui.tooltip.bind(control, this.tooltips['preview']);

    return control;
  }

  /** Creates and initializes the "Column List Widget". */
  async initUiColumns(): Promise<HTMLDivElement> {
    this.widgetColumns = DG.ColumnGrid.popup(this.sourceDf!, {widgetMode: true});

    if (this.widgetColumns!.grid) { //added check for grid property for backward compatibility
      const columnsGrid = this.widgetColumns?.grid!;
      columnsGrid.autoSize(350, 345, undefined, undefined, true);
      columnsGrid.root.classList.add('add-new-column-columns-grid');
      ui.onSizeChanged(this.uiDialog!.root).subscribe(() => {
        const gridEl = this.uiDialog!.root.getElementsByClassName('add-new-column-columns-grid');
        if (gridEl.length) {
          const newHeight = gridEl[0].clientHeight - 5;
          columnsGrid.autoSize(350, newHeight, undefined, undefined, true);
        }
      });
    }

    this.columnsDf = this.widgetColumns!.dfColumns;
    this.columnsDf?.onCurrentRowChanged.subscribe(() => {
      if (this.columnsDf && this.columnsDf!.currentRowIdx !== -1) {
        const colName = this.widgetColumns!.nameCol.get(this.columnsDf!.currentRowIdx);
        if (this.sourceDf) {
          this.selectedColumn = this.sourceDf.col(colName);
          this.widgetFunctions!.props.sortByColType = this.selectedColumn;
        } else {
          this.selectedColumn = null;
          this.widgetFunctions!.props.sortByColType = null;
        }
      }
    });

    const control = ui.box();
    control.append(this.widgetColumns!.root);
    control.classList.add('ui-widget-addnewcolumn-columns');

    return control;
  }

  /** Creates and initializes the "Function List Widget". */
  async initUiFunctions(): Promise<HTMLDivElement> {
    this.widgetFunctions = await DG.Func.byName('FunctionsWidget').apply({
      scalarOnly: true,
      plusIconOnHover: true,
      includeVectorFuncs: true,
      ignoreTags: TAGS_TO_EXCLUDE,
      ignorePackages: PACKAGES_TO_EXCLUDE,
    });
    this.widgetFunctions!.props.visibleCategories = this.visibleTags.join(',');
    this.widgetFunctions!.props.showSignature = true;
    (this.widgetFunctions as DG.FunctionsWidget)!.onActionPlusIconClicked.subscribe((e: DG.Func) => {
      if (this.codeMirror)
        this.insertIntoCodeMirror(e, this.codeMirror);
    });
    (this.widgetFunctions as DG.FunctionsWidget)!.onActionClicked.subscribe((e: DG.Func) => {
      if (this.codeMirror)
        this.insertIntoCodeMirror(e, this.codeMirror);
    });
    const control = ui.box();
    control.append(this.widgetFunctions!.root);
    control.classList.add('ui-widget-addnewcolumn-functions');
    control.style.height = 'inherit';
    // Opt out of ui.css's broad `div.ui-box > *` overflow:auto rule so our own
    // overflow-x: hidden wins (see power-pack.css). `.ui-div` is in that rule's
    // :not() exclusion list and has minimal styling side effects.
    this.widgetFunctions!.root.classList.add('ui-div');
    return control;
  }

  /** Creates the Global UI Layout for the Dialog Window. */
  async initUiLayout(): Promise<HTMLDivElement> {
    this.uiPreview = this.initUiPreview();
    this.uiColumns = await this.initUiColumns();
    this.uiFunctions = await this.initUiFunctions();

    const flexStyle = {display: 'flex', flexGrow: '1'};
    const layout =
        ui.div([
          ui.div([
            ui.div([
              ui.div([this.inputName!.root], 'add-new-column-name'),
              ui.div([this.inputType!.root], 'add-new-column-type'),
            ], 'add-new-column-name-row'),
            ui.block([this.codeMirrorDiv!, this.hintDiv, this.errorDiv]),
            ui.block([this.uiPreview], {style: flexStyle}),
          ], 'ui-addnewcolumn-expression-pane'),

          ui.div([
            ui.block([this.uiColumns], {style: Object.assign({}, {flexDirection: 'column'}, flexStyle)}),
          ], 'ui-addnewcolumn-columns-pane'),

          ui.div([
            ui.block([this.uiFunctions], {style: flexStyle}),
          ], 'ui-addnewcolumn-functions-pane'),
        ]);
    layout.classList.add('ui-addnewcolumn-layout');
    return layout;
  }

  /** Updates the Preview Grid. Executed every time the controls are changed. */
  /** Previews run one at a time: two at once take each other's columns out of the preview table. A failed
   *  one rejects for its caller and lets the next run. */
  updatePreview(expression: string, changeName: boolean): Promise<void> {
    const run = this.previews.then(() => this.computePreview(expression, changeName));
    this.previews = run.catch(() => {});
    return run;
  }

  private async computePreview(expression: string, changeName: boolean): Promise<void> {
    //get result column name
    let colName = this.widget ? this.call.getParamValue('name') : this.getResultColumnName().colName;
    const emptyColumnType = this.getEmptyColumnType(expression);
    if (emptyColumnType)
      this.error = '';

    if (this.error && this.error !== SYNTAX_ERROR && !this.changedType) {
      //clearing preview df in case of error (use only within dialog)
      if (!this.widget)
        this.showEmptyPreviewColumn(colName, DG.COLUMN_TYPE.STRING);
      return;
    }

    this.changedType = false;

    //in case name was changed in nameInput, do not recalculate preview
    if (changeName) {
      if (!this.error)
        this.updateError();
      //check if column with the same name already exists
      if (this.sourceDf?.columns.names().some((name) => name.toLowerCase() === colName.toLowerCase()) && !this.error &&
        !(this.edit && this.call.getParamValue('name')?.toLowerCase() === colName.toLowerCase())) {
        const unusedColName = this.getResultColumnName().unusedName;
        this.errorDiv.append(ui.divText(
          `Column named ${colName} already exists. Column will be named ${unusedColName}`, 'cm-warning-div'));
        colName = unusedColName;
      }
      const gridPreviewCol = this.gridPreview!.dataFrame.col(this.currentCalculatedColName);
      if (gridPreviewCol) {
        gridPreviewCol.name = colName;
        this.gridPreview!.invalidate();
        this.currentCalculatedColName = colName;
      }
      const errorColName = this.getErrorBehaviorParam()?.errorColName;
      const gridErrorCol = this.currentErrorColName ? this.gridPreview!.dataFrame.col(this.currentErrorColName) : null;
      if (gridErrorCol && errorColName) {
        gridErrorCol.name = errorColName;
        this.gridPreview!.invalidate();
        this.currentErrorColName = errorColName;
      }
      return;
    }

    if (emptyColumnType) {
      this.showEmptyPreviewColumn(colName, emptyColumnType);
      this.resultColumnType = emptyColumnType;
      this.previewedExpression = expression;
      this.previewFailure = null;
      this.updateError();
      this.setAutoType();
      return;
    }

    // Making the Column List for the Preview dataframe:
    const columnIds = this.findUniqueColumnNamesInExpression(expression);

    const type = this.widget ? this.call.getParamValue('type') : this.getSelectedType()[0];

    // Looking for non-empty rows in columns used in formula
    this.findNonEmptyRowsForPreview(columnIds);
    const table = this.readsWholeTable(expression) ? this.sourceDf!.clone() : this.previwDf!;
    const potentialColIds: string[] = [];
    const errorColIds: string[] = [];

    //set update indicator only in case we are within dialog
    if (!this.widget)
      ui.setUpdateIndicator(this.gridPreview!.root, true);

    await this.getPreviewResults(colName, type, expression, potentialColIds, errorColIds, table);

    //do not validate column type in case function returns multiple columns
    if (this.multipleColsOutput)
      this.error = '';

    //do not need to create preview grid in case of widget, so return
    if (this.widget) {
      this.updateError();
      return;
    }

    ui.setUpdateIndicator(this.gridPreview!.root, false);

    if (potentialColIds.length === 0)
      potentialColIds[0] = colName;
    const result = table.col(potentialColIds[0]);
    this.resultColumnType = result?.type ?? this.resultColumnType;
    this.previewedExpression = expression;
    this.previewFailure = this.countFailures(errorColIds.length ? table.col(errorColIds[0]) : null);
    this.updateError();
    this.updateErrorBehaviorIcon();

    const errorColName = this.getErrorBehaviorParam()?.errorColName;
    columnIds.push(...potentialColIds);
    if (errorColName)
      columnIds.push(...errorColIds);
    const shownRows = this.previwDf!.rowCount;
    const previewDf = table.clone(table === this.previwDf ? null :
      DG.BitSet.create(table.rowCount, (idx) => idx < shownRows), columnIds);
    if (errorColName && errorColIds.length)
      previewDf.col(errorColIds[0])!.name = errorColName;
    // before the grid takes the table, so it sizes the columns for the formatted values
    for (const col of previewDf.columns.toList()) {
      if (FLOATING_POINT_TYPES.includes(col.type))
        col.tags[DG.TAGS.FORMAT] = '#.00000';
    }
    this.gridPreview!.dataFrame = previewDf;
    for (const colName of errorColName && errorColIds.length ? potentialColIds.concat(errorColName) : potentialColIds)
      this.gridPreview!.col(colName)!.backColor = this.newColumnBgColor;
    this.currentCalculatedColName = potentialColIds[0];
    this.currentErrorColName = errorColName && errorColIds.length ? errorColName : '';

    for (const colName of potentialColIds.concat(errorColIds))
      table.columns.remove(colName);

    this.setAutoType(); // Adding (or removing) the column auto-type caption to "Auto" item in the ChoiceBox.

    // the name input may have changed while the preview was being computed
    if (this.getResultColumnName().colName !== colName && (!this.error || this.error === SYNTAX_ERROR))
      await this.computePreview(expression, true);
  }

  /** Show `text` in this editor, unless it is already what is shown (a no-op
   *  dispatch would still fire the update listener and republish it). */
  private setExpressionText(text: string): void {
    const cm = this.codeMirror;
    if (!cm || cm.state.doc.toString() === text) return;
    try {
      cm.dispatch({changes: {from: 0, to: cm.state.doc.length, insert: text}});
    } catch {
      // The host may have rebuilt its panel on the accepted value already,
      // which destroys this editor — it has the new text either way.
    }
  }

  /** Expression mode: the formula IS the result, so there is no preview grid to
   *  build — but it still has to be VALIDATED, and the decisive check (does it
   *  evaluate to the required type?) is a real computation, since the platform
   *  infers a formula's type by evaluating it. This runs the dialog's own
   *  preview path over the same small preview frame, so a condition is refused
   *  here for exactly the reasons it would fail later, and the user's table is
   *  never touched.
   *
   *  A blank expression is not an error — whether the parameter is required is
   *  the host's business, not the editor's. */
  private async validateExpressionOnly(expression: string): Promise<void> {
    // Nothing typed yet is not a mistake — but the syntax check upstream parses
    // the empty string and reports `: "(" expected]`, which a freshly opened
    // editor would then show (and publish) as its verdict.
    if (expression.trim() === '')
      this.error = '';
    else if (this.previwDf && (!this.error || this.error === SYNTAX_ERROR)) {
      const added: string[] = [];
      try {
        await this.getPreviewResults(this.call.getParamValue('name') || 'Formula',
          this.call.getParamValue('type') ?? 'auto', expression, added);
      } catch (e: any) {
        this.error = this.getErrorMessage(e?.message ?? String(e));
      }
      // The check computes a real column into the preview frame — drop it, or
      // every keystroke leaves another one behind.
      for (const name of added) this.previwDf.columns.remove(name);
    }
    this.updateError();
    this.publishValidity(expression);
  }

  /** Tell the host whether the current formula is usable.
   *
   *  A widget crosses a package boundary as a NEW JS wrapper around the same
   *  Dart handle, so a field set here would not survive the trip — the DOM
   *  does. The root carries the current verdict and fires an event whenever it
   *  changes, which is how a caller can gate on a formula it did not compute
   *  itself. `SYNTAX_ERROR` is deliberately not fatal: string-interpolation
   *  expressions parse as syntax errors and still work. */
  private publishValidity(expression: string): void {
    const root = this.widget?.root;
    if (!root) return;
    const error = this.error === SYNTAX_ERROR ? '' : this.error;
    if (error) root.setAttribute(EXPRESSION_ERROR_ATTR, error);
    else root.removeAttribute(EXPRESSION_ERROR_ATTR);
    // Bubbles: the host mounts this widget somewhere inside its own element and
    // listens there, so it never has to hold on to the root itself.
    root.dispatchEvent(new CustomEvent(EXPRESSION_VALIDATED_EVENT,
      {detail: {expression, error}, bubbles: true}));
  }

  /** A filter/condition editor has no type input to change — the formula itself
   *  has to be a comparison, so say that instead of pointing at a control that
   *  is hidden (the viewer filter dialog) or absent (a hosted editor). */
  private typeMismatchError(actual: string, expected: string): string {
    if (this.isFilterFormulaEditor)
      return `The formula is ${actual}, not a true/false condition. Compare something, e.g. \${age} > 30`;
    return `Result column type (${actual}) doesn't match with current column type (${expected}).
          Change column type ${this.widget ? 'using \'Edit in dialog\'' : ''} or modify formula.`;
  }

  /** Runs the formula on the preview table. [errorColIds] gets the column of per-row messages, when one is asked for. */
  async getPreviewResults(colName: string, colType: string, expression: string, potentialColIds: string[],
    errorColIds: string[] = [], table: DG.DataFrame = this.previwDf!): Promise<void> {
    // the preview table still holds the column being edited, next to which the result would be named "<name> (2)"
    const edited = this.edit ? table.col(this.call.getParamValue('name')) : null;
    if (edited)
      table.columns.remove(edited.name);
    const treatAsString = !this.widget && this.inputType ? this.getSelectedType()[1] :
      this.call.getParamValue('treatAsString') ?? false;
    const params: {[key: string]: unknown} = {table: table, name: colName, expression: expression, type: 'auto',
      treatAsString: treatAsString, subscribeOnChanges: false};
    const errorBehavior = this.errorBehaviorIcon ? this.getErrorBehaviorParam() : null;
    // The preview is of the type the formula returns; a value for another type the user picked applies on OK.
    if (errorBehavior?.valueOnError != null && this.resultColumnType != null && this.resultColumnType !== this.getErrorValueType())
      delete errorBehavior.valueOnError;
    // with a setting on, the preview also gets an error column to count the failed rows, shown only when the user asked for one;
    // without one, scripts are asked for nothing new, so they keep working on older kernel images
    if (errorBehavior)
      params.errorBehavior = {errorColName: PREVIEW_ERRORS, ...errorBehavior};
    const call = (DG.Func.find({name: 'AddNewColumn'})[0]).prepare(params);
    const sub = table.onColumnsAdded.subscribe((args: DG.ColumnsArgs) => {
      if (this.errorBehaviorIcon && args.columns[0].getTag(DG.Tags.FormulaErrorColumn)) {
        errorColIds.push(args.columns[0].name);
        return;
      }
      potentialColIds[potentialColIds.length] = args.columns[0].name;
      const mappedTypes = VALIDATION_TYPES_MAPPING[colType] ?? [];
      // any result converts to a string column
      this.error = colType !== 'auto' && colType !== DG.COLUMN_TYPE.STRING && expression.trim() !== 'null' &&
       args.columns[0].type !== colType && !mappedTypes.includes(args.columns[0].type) ?
        this.typeMismatchError(args.columns[0].type, colType) : '';
    });
    await call.call(false, undefined, {processed: true, report: false});
    /*    await this.previwDf!.columns.addNewCalculated(
        colName,
        this.inputExpression!.value,
        ...this.getSelectedType()
    );*/
    sub.unsubscribe();
  }

  findNonEmptyRowsForPreview(columnIds: string[]) {
    let nonEmptyIdx = 0;
    if (columnIds.length) {
      const rowCount = this.sourceDf!.rowCount;
      for (let i = 0; i < rowCount; i++) {
        if (columnIds.every((colName) => !this.sourceDf!.col(colName)!.isNone(i))) {
          nonEmptyIdx = i;
          break;
        }
      }
      const minRowIdx = nonEmptyIdx + this.previwDf!.rowCount <= rowCount ?
        nonEmptyIdx : rowCount - this.previwDf!.rowCount;
      const maxRowIdx = minRowIdx + this.previwDf!.rowCount;
      this.previwDf = this.sourceDf!.clone(DG.BitSet.create(maxRowIdx,
        (idx) => idx >= minRowIdx && idx < maxRowIdx));
    }
  }

  /** Finds all unique column names used in the Expression input field. */
  findUniqueColumnNamesInExpression(expression: string): string[] {
    const columnsAndSelections = this.getColumnNamesAndSelections(expression);

    if (!columnsAndSelections.columnNames.length)
      return [];

    const lcSourceColumnNames = (this.sourceDf!.columns.names() as string[]).map((name) => name.toLowerCase());

    return columnsAndSelections.columnNames
      .filter((v, i, a) => a.indexOf(v) === i) // Selecting only unique names.
      .filter((v) => lcSourceColumnNames.includes(v.toLowerCase())); // Selecting only real column names.
  }

  /** Inserts drag-n-dropping object into the Expression input field. */
  insertIntoCodeMirror(x: any, cm: EditorView): void {
    let snippet: string = '';

    if (this.typeOf(x, DG.Column)) {
      const cursorPos = cm.state.selection.main.head;
      let parenthesesPos = cursorPos;
      while (parenthesesPos > 0) {
        if (cm.state.doc.toString()[parenthesesPos] === '(')
          break;
        parenthesesPos--;
      }
      const funcName = this.getFunctionNameAtPosition(cm, parenthesesPos, -1)?.funcName;
      const isAggr = funcName ?
        Object.entries(DG.AGG).map(([key, value]) => value).includes(funcName!.toLocaleLowerCase() as DG.AGG) : false;
      snippet = AddNewColumnDialog.columnReference(x.name, isAggr);
    } else if (this.typeOf(x, DG.Func)) {
      const params = (x as DG.Func).inputs.map((it) => it.name);
      const colPos = this.findColumnTypeMatchingParam(x);
      if (colPos !== -1) {
        const isAggr = Object.entries(DG.AGG).map(([key, value]) => value)
          .includes((x as DG.Func).name.toLocaleLowerCase() as DG.AGG);
        params[colPos] = AddNewColumnDialog.columnReference(this.selectedColumn!.name, isAggr);
      }
      const paramsStr = params.join(', ');
      const funcName = (x as DG.Func).nqName.startsWith('core:') ? (x as DG.Func).name : (x as DG.Func).nqName;
      snippet = `${funcName}(${paramsStr})`;
    } else
      return;
    const value = cm.state.doc.toString();
    const cursorPos = cm.state.selection.main.head;
    const newValue = value.slice(0, cursorPos) + snippet + value.slice(cursorPos);
    cm.dispatch({
      changes: {
        from: 0,
        to: cm.state.doc.length,
        insert: newValue,
      },
    });
    this.setSelection(cursorPos);
  }

  findColumnTypeMatchingParam(f: DG.Func): number {
    if (!this.selectedColumn)
      return -1;
    let finalPos = -1;
    let bestTypePosFound = false;
    let bestDynamicTypePosFound = false;
    for (let i = 0; i < f.inputs.length; i++) {
      const mappedTypes = VALIDATION_TYPES_MAPPING[f.inputs[i].propertyType] ?? [];
      if (this.selectedColumn.semType && f.inputs[i].semType === this.selectedColumn.semType) {
        finalPos = i;
        break;
      } else if ((this.selectedColumn.type === f.inputs[i].propertyType ||
        mappedTypes.includes(this.selectedColumn.type)) && f.inputs[i].semType == null && !bestTypePosFound) {
        bestTypePosFound = true;
        finalPos = i;
        if (!this.selectedColumn.semType)
          break;
      } else if (f.inputs[i].propertyType === 'dynamic' && !bestDynamicTypePosFound) {
        bestDynamicTypePosFound = true;
        finalPos = i;
      }
    }
    return finalPos;
  }

  /** Creates new unique Column Name. */
  getResultColumnName(): {colName: string, unusedName: string} {
    const input = this.inputName!.input as HTMLInputElement;
    let value: string = input.value;
    if ((value ?? '') == '')
      value = input.placeholder;
    return {colName: value, unusedName: this.sourceDf!.columns.getUnusedName(value)};
  }

  /** Detects selected item in the ChoiceBox. */
  getSelectedType(): any[] {
    const selectedType: any[] = [];

    if (this.inputType!.value == this.plainTextType)
      selectedType.push(DG.COLUMN_TYPE.STRING, true); // Prepare for AddNewColumn with the treatAsString param.
    else {
      selectedType.push(
          this.inputType!.value ?
          this.inputType!.value.split(' ')[0] :
            this.autoType,
          false);
    }

    return selectedType;
  }

  /** The type of the plain empty column OK adds when the formula is left empty, auto being string; null when OK
   *  runs a formula. */
  getEmptyColumnType(expression: string): string | null {
    if (this.widget || this.edit || this.isFilterFormulaEditor || this.isExpressionEditor || expression.trim() !== '')
      return null;
    const type = this.getSelectedType()[0];
    return type === this.autoType ? DG.COLUMN_TYPE.STRING : type;
  }

  showEmptyPreviewColumn(colName: string, type: string): void {
    const rowCount = this.gridPreview!.dataFrame.rowCount;
    this.gridPreview!.dataFrame = DG.DataFrame.fromColumns([DG.Column.fromType(type as DG.COLUMN_TYPE, colName, rowCount)]);
    this.gridPreview!.col(colName)!.backColor = this.newColumnBgColor;
    this.currentCalculatedColName = colName;
  }

  /** Adds (or removes) the column auto-type caption to "Auto" item in the ChoiceBox. */
  setAutoType(): void {
    const input = (this.inputType!.input as any)[0];

    if (this.getSelectedType()[0] == this.autoType) {
      // Adding auto-type caption if "Auto" item is selected.
      input.innerHTML = `${this.autoType} (${this.resultColumnType})`;
    } else
      input.innerHTML = this.autoType; // Removing auto-type caption from "Auto" item if any other items are selected.
  }

  /** Checks if an object is an instance of one of the listed classes. */
  typeOf(x: any, ...types: any[]): boolean {
    return types.some((t) => x instanceof t);
  }

  // Returns types and semtypes of selected items in the Columns Widget.
  getTypesOfSelectedColumns(): Array<string[]> {
    const selectedIndexes: Int32Array = this.columnsDf!.selection.getSelectedIndexes();
    const selectedColumns: DG.Column[] = (this.sourceDf!.columns as DG.ColumnList)
      .toList().filter((v, i) => selectedIndexes.includes(i));
    let types: string[] = [];
    let semTypes: string[] = [];
    selectedColumns.forEach((v) => { types.push(v.type), semTypes.push(v.semType); });
    types = types.filter((v, i, a) => a.indexOf(v) === i);
    semTypes = semTypes.filter((v, i, a) => a.indexOf(v) === i && v != null);
    return [types, semTypes];
  }

  /** Adds a New Column to the source table or edit formula for an existing column. */
  async addNewColumnAction(): Promise<void> {
    // Expression mode: publishing the formula onto the call IS the action. The
    // host is storing a value — running AddNewColumn here would append a column
    // to a table it merely captured to autocomplete against.
    if (this.isExpressionEditor) {
      this.call.setParamValue('expression', this.codeMirror!.state.doc.toString());
      return;
    }
    const emptyColumnType = this.getEmptyColumnType(this.codeMirror!.state.doc.toString());
    const df = this.sourceDf!;
    const edited = this.edit ? df.col(this.call!.getParamValue('name')) : null;
    const before = edited?.clone() ?? null;
    const beforeIndex = edited ? df.columns.names().indexOf(edited.name) : -1;
    let added: DG.Column | null = null;
    if (this.edit) {
      const colToUpdate = this.sourceDf?.col(this.call!.getParamValue('name'));
      if (colToUpdate) {
        const name = this.widget ? this.call!.getParamValue('name') : this.inputName!.value;
        const type = this.widget ? this.call.getParamValue('type') : this.getSelectedType()[0];
        const treatAsString = this.widget ? this.call.getParamValue('treatAsString') : this.getSelectedType()[1];
        const expression = this.codeMirror!.state.doc.toString();
        const oldName = colToUpdate.name;
        const formula = treatAsString ? expression : expression.trim();
        const editFunc = DG.Func.find({name: 'EditColumnFormula'})[0];
        const params: {[key: string]: unknown} = {table: this.sourceDf, name: oldName, expression: formula, type, treatAsString};
        // an empty map resets the behavior the column had; no map keeps it
        if (this.errorBehaviorIcon)
          params.errorBehavior = this.getErrorBehaviorParam() ?? (this.initialErrorBehavior ? {} : null);
        if (editFunc)
          await editFunc.prepare(params).call(false, undefined, {processed: false});
        else
          await colToUpdate.applyFormula(formula, type, treatAsString);
        let finalName = oldName;
        if (name !== oldName) {
          finalName = this.sourceDf!.columns.getUnusedName(name);
          await DG.Func.byName('RenameColumn')
            .prepare({table: this.sourceDf, oldColName: oldName, newColName: finalName})
            .call(false, undefined, {processed: false});
        }
        added = this.sourceDf!.col(finalName);
        grok.shell.o = added;
        this.reportFailedRows(added);
      } else
        grok.shell.error(`Column ${this.call!.getParamValue('name')} is missing in the table`);
    } else if (emptyColumnType)
      added = this.sourceDf!.columns.addNew(this.getResultColumnName().unusedName, emptyColumnType as DG.ColumnType);
    else {
      if (!this.call.getParamValue('table'))
        this.call.setParamValue('table', this.sourceDf);
      this.call.setParamValue('name', this.edit ? this.inputName!.value : this.getResultColumnName().unusedName);
      const expression = this.codeMirror!.state.doc.toString();
      this.call.setParamValue('expression', this.getSelectedType()[1] ? expression : expression.trim());
      this.call.setParamValue('type', this.getSelectedType()[0]);
      this.call.setParamValue('treatAsString', this.getSelectedType()[1]);
      if (!this.edit)
        this.call.setParamValue('subscribeOnChanges', true);
      if (this.errorBehaviorIcon)
        this.call.setParamValue('errorBehavior', this.getErrorBehaviorParam());
      await this.call.call(false, undefined, {processed: false});
      const result = this.call.getOutputParamValue();
      added = result instanceof DG.Column ? result : null;
      this.reportFailedRows(added);
    }
    if (this.sourceDf)
      grok.data.detectSemanticTypes(this.sourceDf);
    if (added)
      this.pushUndo(df, before, beforeIndex, added);
  }

  /** Makes the add or the edit one undo step: the column is swapped for its copy from before (none for an add) and back. */
  pushUndo(df: DG.DataFrame, before: DG.Column | null, beforeIndex: number, added: DG.Column): void {
    const after = added.clone();
    const afterIndex = df.columns.names().indexOf(added.name);
    const swap = (from: DG.Column | null, to: DG.Column | null, at: number) => {
      if (from && df.col(from.name))
        df.columns.remove(from.name);
      if (to)
        df.columns.insert(to.clone(), at);
    };
    DG.UndoService.push(`${before ? 'Edit' : 'Add'} column ${after.name}`, () => swap(after, before, beforeIndex), {
      redo: () => swap(before, after, afterIndex),
      context: df,
    });
  }

  /** Closes Add New Column Dialog Window. */
  close(): void {
    this.uiDialog!.close();
  }

  /** Opens Add New Column Dialog Window. */
  open(): void {
    this.uiDialog!.show({resizable: true});
  }

  functionsCompletions(colNames: string[], packageNames: string[], fullPackageFunctionNames: string[],
    coreFunctionsNames: string[], packageFunctionsNames: {[key: string]: string[]},
    packageFunctionsParams: {[key: string]: FuncInfo}, coreFunctionsParams: {[key: string]: FuncInfo}) {
    return (context: CompletionContext) => {
      const argumentResult = this.argumentCompletions(context);
      if (argumentResult)
        return argumentResult;
      const word = context.matchBefore(/[\w|:|$|${|$\[|'|"]*/);
      if (!word || word?.from === word?.to && !context.explicit)
        return null;

      //check if word is inside quotes and if yes - do not show autocomplete
      const {quotesSelection} =
        this.getIntervalsWithinAndOutsideQuotes(context.state.doc.toString());
      for (let i = 0; i < quotesSelection.length; i++) {
        if (word.from >= quotesSelection[i].from && word.to <= quotesSelection[i].to)
          return null;
      }

      const options: Completion[] = [];
      let index = word!.from;
      let filter = true;
      const getFuncSignature = (name: string, propInfo: PropInfo[]) => {
        return `${name}(${propInfo
          .filter((it) => it.propName !== FUNC_OUTPUT_TYPE)
          .map((it)=> it.propName).join(', ')})`;
      };
      if (word.text.includes(':')) {
        const colonIdx = word.text.indexOf(':');
        const packNameCaseIns = word.text.substring(0, word.text.indexOf(':'));
        const packName = getKeyCaseInsensitive(packageFunctionsNames, packNameCaseIns);
        if (packName) {
          packageFunctionsNames[packName].forEach((name: string, idx: number) => {
            options.push({
              label: name,
              type: 'variable',
              apply: getFuncSignature(name, packageFunctionsParams[`${packName}:${name}`].params),
              info: () => ui.divV(this.functionInfo(`${packName}:${name}`)),
            });
          });
        }
        index = word!.from + colonIdx + 1;
        filter = !word.text.endsWith(':');
      } else if (word.text.includes('$') || word.text.includes('${') || word.text.includes('$[')) {
        const dollarIdx = word.text.lastIndexOf('$');
        //check if there is a function before dollar sign (only in case index > 2: function name at least one letter and an opening brace) and if it is an aggregation function which requires square braces
        let openingSym = '{';
        if (context.view && index > 1) {
          const funcName = this.getFunctionNameAtPosition(context.view!, index - 2, -1)?.funcName;
          const isAggr = funcName ?
            Object.entries(DG.AGG).map(([key, value]) => value).includes(funcName!.toLocaleLowerCase() as DG.AGG) : false;
          if (isAggr)
            openingSym = '[';
        }
        const closingSym = openingSym === '{' ? '}' : ']';
        const openingBracketIdx = word.text.indexOf(openingSym) > dollarIdx ? word.text.indexOf(openingSym) : -1;
        const closingBracket = context.state.doc.length > word.text.length ?
          context.state.doc.toString()[word.to] === closingSym : false;
        const escaped = (name: string) => AddNewColumnDialog.escapeColumnName(name, openingSym === '[');
        colNames.forEach((name: string) => options.push({label: name, type: 'variable',
          apply: openingBracketIdx !== -1 ?
            closingBracket ? escaped(name) : `${escaped(name)}${closingSym}` :
            closingBracket ? `${openingSym}${escaped(name)}` : `${openingSym}${escaped(name)}${closingSym}`}));
        index = word!.from + (openingBracketIdx === -1 ? word.text.lastIndexOf('$') + 1 : openingBracketIdx + 1);
        filter = !word.text.endsWith('$') && !word.text.endsWith(openingSym);
      } else {
        //number of core functions
        const cf = coreFunctionsNames.length;
        //number of core functions + package functions
        const cpf = cf + fullPackageFunctionNames.length;
        coreFunctionsNames.concat(fullPackageFunctionNames).concat(packageNames)
          .forEach((name: string, idx: number) => options.push({
            label: name, type: 'variable',
            apply: idx < cf ? getFuncSignature(name, coreFunctionsParams[name].params) :
              idx < cpf ? getFuncSignature(name, packageFunctionsParams[name].params) :
                `${name}:`,
            info: idx < cpf ? (c: Completion) => ui.divV(this.functionInfo(c.label)) : undefined,
            detail: idx < cpf ? '' : 'package',
            section: idx < cpf ? '' : 'packages',
          }));
      }
      return {
        from: index,
        options: options,
        filter: filter,
      } as CompletionResult;
    };
  }

  getValueType(value: any): string {
    if (!value)
      return 'null';
    let type: string = typeof value;
    if (typeof value === 'number') {
      const str = value.toString();
      type = str.indexOf('.') === -1 && str.indexOf(',') === -1 ? DG.TYPE.INT : DG.TYPE.FLOAT;
    }
    return type;
  }

  getIfFuncOutputParam(call: DG.FuncCall) {
    let outType = '';

    const values = Object.entries(call.inputParams).map(([key, value]) => value);

    for (const ip of values) {
      if (ip.name == 'ifTrue' || ip.name == 'ifFalse') {
        let pType = '';
        if ((ip as DG.FuncCallParam).value instanceof DG.FuncCall &&
          (ip as DG.FuncCallParam).value.func.name.toLowerCase() === 'if')
          pType = this.getIfFuncOutputParam((ip as DG.FuncCallParam).value);
        else { //in case columns is passed as parameter (GetCurrentRowFieldFunc) - we take column type
          pType = (ip as DG.FuncCallParam).value instanceof DG.FuncCall ?
            (ip as DG.FuncCallParam).value.func.name === 'GetCurrentRowField' ?
              this.sourceDf?.col((ip as DG.FuncCallParam).value.inputs['field'])?.type ?? 'null' :
              Object.keys((ip as DG.FuncCallParam).value.outputParams).length > 0 ?
                // eslint-disable-next-line max-len
                (ip as DG.FuncCallParam).value.outputParams[Object.keys((ip as DG.FuncCallParam).value.outputParams)[0]].property.propertyType : 'null' :
            this.getValueType((ip as DG.FuncCallParam).value);
        }
        if (outType == '') {
          outType = pType;
          continue;
        } else
          outType = this.getOutputParamType(outType, pType);
      }
    }
    return outType;
  }

  getOutputParamType(first: string, second: string) {
    const isNullParam = (param: string) => param == 'null' || param == 'undefined' || param == null;
    if (isNullParam(first))
      return !isNullParam(second) ? second : DG.TYPE.STRING;
    else {
      if (isNullParam(second))
        return first;
      else {
        if (second.toLowerCase() == first.toLowerCase())
          return second;
        else {
          if (first == DG.TYPE.DYNAMIC || second == DG.TYPE.DYNAMIC)
            return DG.TYPE.DYNAMIC;
          if (isNumerical(second) && isNumerical(first)) {
            const resType = numericCast[first][second];
            if (resType == '')
              // eslint-disable-next-line max-len
              throw new Error(`If function params types (${first}, ${second}) do not match and cannot be casted to each other`);
            return resType;
          } else {
            if (!this.mappingMatch(second.toLowerCase(), first.toLowerCase()))
              // eslint-disable-next-line max-len
              throw new Error(`If function params types (${first}, ${second}) do not match and cannot be casted to each other`);
            else
              return second;
          }
        }
      }
    }
  }
}

export function prepareAddNewColumnFuncCall(col: DG.Column): DG.FuncCall {
  const expression = col.getTag(DG.Tags.Formula);
  const table = col.dataFrame;
  const f = DG.Func.byName('AddNewColumn');
  const fc = f.prepare({
    'table': table,
    'expression': expression,
    'name': col.name,
    'type': col.type,
  });
  return fc;
}

function getKeyCaseInsensitive(obj: Record<string, any>, keyCaseIns: string): string | undefined {
  const lower = keyCaseIns.toLowerCase();
  return Object.keys(obj).find((objKey) => objKey.toLowerCase() === lower);
}
