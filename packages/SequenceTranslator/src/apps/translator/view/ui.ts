/* Do not change these import lines to match external modules in webpack configuration */
import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';

import $ from 'cash-dom';
import {Subject, BehaviorSubject, Observable, Subscription} from 'rxjs';

import {ISeqHelper} from '@datagrok-libraries/bio/src/utils/seq-helper';
import {NOTATION} from '@datagrok-libraries/bio/src/utils/macromolecule';

import {DEFAULT_FORMATS} from '../../common/model/const';
import {download} from '../../common/model/helpers';
import {ColoredTextInput} from '../../common/view/components/colored-input/colored-text-input';
import {highlightInvalidSubsequence} from '../../common/view/components/colored-input/input-painters';
import {MoleculeImage} from '../../common/view/components/molecule-img';
import {APP_NAME, DEFAULT_AXOLABS_INPUT} from '../../common/view/const';
import {IsolatedAppUIBase} from '../../common/view/isolated-app-ui';
import {MonomerLibViewer} from '../../common/view/monomer-lib-viewer';
import {MonomerNotFoundError} from '../../structure/model/monomer-code-parser';
import {SequenceToMolfileConverter} from '../../structure/model/sequence-to-molfile';
import {convert, getSupportedTargetFormats, getTranslatedSequences} from '../model/conversion-utils';
import {ITranslationHelper} from '../../../types';

import {NUCLEOTIDES_FORMAT, SEQUENCE_COPIED_MSG, SEQ_TOOLTIP_MSG} from './const';
import {_package} from '../../../package';
//@ts-ignore
import './style.css';

const enum REQUIRED_COLUMN_LABEL {
  SEQUENCE = 'Sequence',
}

const REQUIRED_COLUMN_LABELS = [REQUIRED_COLUMN_LABEL.SEQUENCE];

class TranslatorAppLayout {
  private eventBus: EventBus;
  private inputFormats = Object.keys(_package.jsonData.codesToHelmDict).concat(DEFAULT_FORMATS.HELM);
  private readonly seqHelper: ISeqHelper = _package.seqHelper;

  /** [subs]: the view's, cancelled when it closes; the workspace subscriptions of the bulk controls go there. */
  constructor(
    private readonly th: ITranslationHelper,
    private readonly subs: Subscription[] = [],
  ) {
    this.moleculeImgDiv = ui.div([]);
    this.moleculeImgDiv.className = 'mol-host';
    this.moleculeImgDiv.style.border = '1px solid var(--grey-2)';
    this.moleculeImgDiv.style.borderRadius = '1px';
    this.moleculeImgDiv.style.marginTop = '12px';

    this.outputTableDiv = ui.div([]);
    this.formatChoiceInput = ui.input.choice('', {
      value: DEFAULT_FORMATS.HELM, items: this.inputFormats,
      onValueChanged: async (value, input) => {
        this.format = value;
        this.molfile = this.getMolfile();
        this.updateTable();
        await this.updateMolImg();
      }
    });
    this.formatChoiceInput.root.setAttribute('name', 'input-host-Single-sequence-format');

    this.sequenceInputBase = ui.input.textArea(
      '', {value: DEFAULT_AXOLABS_INPUT, onValueChanged: () => { this.onInput.next(); }}
    );

    this.init();

    DG.debounce<string>(this.onInput, 300).subscribe(async () => {
      this.init();
      this.formatChoiceInput.value = this.format;
      this.updateTable();
      await this.updateMolImg();
    });

    // the bulk choices (table, columns, formats) are this view's: another Translator keeps its own
    this.eventBus = new EventBus();
  }

  // todo: reduce # of state vars by further refactoring legacy code
  private onInput = new Subject<string>();
  private moleculeImgDiv: HTMLDivElement;
  private outputTableDiv: HTMLDivElement;
  private formatChoiceInput: DG.InputBase;
  private sequenceInputBase: DG.InputBase;
  private molfile: string;
  public sequence: string;
  private format: string | null;

  async getHtmlElement(): Promise<HTMLDivElement> {
    const singleSequenceControls = this.constructSingleSequenceControls();
    const bulkControls = this.constructBulkTranslationControls();
    const layout = ui.box(
      ui.panel([
        singleSequenceControls,
        bulkControls,
        ui.block([ui.box(this.moleculeImgDiv)])
      ])
    );

    this.formatChoiceInput.value = this.format;
    this.updateTable();
    await this.updateMolImg();
    return layout;
  }

  private constructBulkTranslationControls(): HTMLDivElement {
    const title = ui.h1('Bulk');
    ui.tooltip.bind(title, 'Bulk translation from table input');

    const tableControlsManager = new TableControlsManager(this.eventBus, this.subs);
    const tableControls = tableControlsManager.createUIComponents();
    const inputFormats = ui.input.choice('Input format', {
      value: DEFAULT_FORMATS.AXOLABS,
      items: this.inputFormats, onValueChanged: (value) => this.eventBus.selectInputFormat(value)
    });

    const outputFormats = ui.input.choice('Output format', {
      value: NUCLEOTIDES_FORMAT,
      items: getSupportedTargetFormats(this.th), onValueChanged: (value) => this.eventBus.selectOutputFormat(value)
    });
    const convertBulkButton = this.createConvertBulkButton();

    const tableControlsContainer = ui.div([
      ...tableControls,
      inputFormats,
      outputFormats,
      convertBulkButton
    ], 'ui-form');

    const bulkTranslationControls = ui.block25([
      title,
      tableControlsContainer,
    ]);
    return bulkTranslationControls;
  }

  private createConvertBulkButton(): HTMLButtonElement {
    const convertBulkButton = ui.bigButton('Convert', () => this.processConvertBulkButtonClick());

    ui.tooltip.bind(convertBulkButton, 'Convert sequences from table input');
    $(convertBulkButton).css({
      'float': 'right',
      'margin-top': '20px',
    });

    return convertBulkButton;
  }

  private processConvertBulkButtonClick(): void {
    const selectedTable = this.eventBus.getSelectedTable();
    if (!selectedTable) {
      grok.shell.warning('No table selected');
      return;
    }

    const inputFormat = this.eventBus.getSelectedInputFormat();
    const outputFormat = this.eventBus.getSelectedOutputFormat();
    const sequenceColumn = this.eventBus.getSelectedColumn(REQUIRED_COLUMN_LABEL.SEQUENCE);
    if (!sequenceColumn) {
      grok.shell.warning('No sequence column selected');
      return;
    }

    const newColumnName = selectedTable.columns.getUnusedName(`${sequenceColumn.name} (${outputFormat})`);
    const translatedColumn = DG.Column.fromList(
      DG.TYPE.STRING,
      newColumnName,
      sequenceColumn.toList().map((sequence: string) => {
        const result = convert(sequence, inputFormat, outputFormat, this.th);
        return result;
      })
    );

    if (outputFormat === NUCLEOTIDES_FORMAT || outputFormat === DEFAULT_FORMATS.HELM) {
      translatedColumn.semType = DG.SEMTYPE.MACROMOLECULE;
      const units = outputFormat == NUCLEOTIDES_FORMAT ? NOTATION.FASTA : NOTATION.HELM;
      translatedColumn.meta.units = units;
      const seqHandler = this.seqHelper.getSeqHandler(translatedColumn as DG.Column<string>);
      const setUnits = outputFormat == NUCLEOTIDES_FORMAT ? this.seqHelper.setUnitsToFastaColumn :
        this.seqHelper.setUnitsToHelmColumn;
      setUnits(seqHandler);
    }

    // add newColumn to the table
    selectedTable.columns.add(translatedColumn);
    // update the view

    grok.data.detectSemanticTypes(selectedTable);
    grok.shell.v = grok.shell.tableView(selectedTable.name);
  }

  private constructSingleSequenceControls(): HTMLDivElement {
    const sequenceColoredInput = new ColoredTextInput(this.sequenceInputBase,
      (s: string) => { return highlightInvalidSubsequence(s, this.th); });

    const downloadMolfileButton = ui.button(
      'Get SDF',
      () => { this.saveMolfile(); },
      'Save structure as SDF');

    const copySmilesButton = ui.button(
      'Copy SMILES',
      () => { this.copySmiles(); },
      'Copy SMILES for the sequence');

    const formatChoiceInput = ui.div([this.formatChoiceInput]);

    const clearButton = ui.button(
      ui.icons.delete(() => { sequenceColoredInput.inputBase.value = ''; }, 'Delete'),
      () => {}
    );
    ui.tooltip.bind(clearButton, 'Clear input');

    const inputTableRow = {
      format: formatChoiceInput,
      textInput: sequenceColoredInput.root,
      clearBtn: clearButton
    };
    const singleSequenceInputControls = ui.table(
      [inputTableRow], (item) => [item.format, item.textInput, item.clearBtn]
    );
    singleSequenceInputControls.classList.add('st-translator-input-table');

    const singleSequenceOutputTable = ui.block([
      this.outputTableDiv,
      downloadMolfileButton,
      copySmilesButton,
    ]);

    const singleSequenceControls = ui.block75([
      ui.h1('Single sequence'),
      singleSequenceInputControls,
      singleSequenceOutputTable,
    ]);

    return singleSequenceControls;
  }

  private saveMolfile(): void {
    if (this.hasStructure('Unable to save SDF'))
      download(this.sequence + '.sdf', encodeURIComponent(this.molfile + '\n$$$$'));
  }

  private copySmiles(): void {
    if (!this.hasStructure('Unable to copy SMILES'))
      return;
    const smiles = DG.chem.convert(this.molfile, DG.chem.Notation.MolBlock, DG.chem.Notation.Smiles);
    navigator.clipboard.writeText(smiles).then(
      () => grok.shell.info(SEQUENCE_COPIED_MSG)
    );
  }

  private hasStructure(failureMessage: string): boolean {
    if (!this.molfile)
      grok.shell.warning(`${failureMessage}: no structure for the sequence '${this.sequence}'`);
    return !!this.molfile;
  }

  private updateTable(): void {
    this.outputTableDiv.innerHTML = '';
    // todo: does not detect correctly (U-A)(U-A)
    const indexOfInvalidChar = (!this.format) ? 0 :
      this.th.createSequenceValidator(this.sequence).getInvalidCodeIndex(this.format!);
    const translatedSequences = getTranslatedSequences(
      this.sequence, indexOfInvalidChar, this.format!, this.th);
    const tableRows = [];

    for (const key of Object.keys(translatedSequences)) {
      const sequence = ('indexOfFirstInvalidChar' in translatedSequences) ?
        ui.divH([]) :
        ui.link(
          translatedSequences[key],
          () => navigator.clipboard.writeText(translatedSequences[key])
            .then(() => grok.shell.info(SEQUENCE_COPIED_MSG)),
          SEQ_TOOLTIP_MSG, ''
        );
      tableRows.push({
        format: key,
        sequence: sequence,
      });
    }
    const outputTable = ui.table(tableRows, (item) => [item.format, item.sequence], ['FORMAT', 'SEQUENCE']);

    this.outputTableDiv.append(outputTable);
    this.outputTableDiv.classList.add('st-translator-output-table');
  }

  private async updateMolImg(): Promise<void> {
    const canvasWidth = 500;
    const canvasHeight = 170;
    const molImgObj = new MoleculeImage(this.molfile);
    await molImgObj.drawMolecule(this.moleculeImgDiv, canvasWidth, canvasHeight);
    // should the canvas be returned from the above function?
  }

  // todo: sort mehtods
  private init(): void {
    this.sequence = this.getFormattedSequence();

    this.format = this.th.createFormatDetector(this.sequence).getFormat();

    // warning: getMolfile relies on 'this.format', so the order is important
    this.molfile = this.getMolfile();
  }

  private getFormattedSequence(): string {
    return this.sequenceInputBase.value.replace(/\s/g, '');
  }

  private getMolfile(): string {
    if (!this.format)
      return '';
    try {
      if (this.format === DEFAULT_FORMATS.HELM) {
        const axolabs = this.th.createFormatConverter(this.sequence, this.format)
          .convertTo(DEFAULT_FORMATS.AXOLABS);
        return (new SequenceToMolfileConverter(axolabs, false, DEFAULT_FORMATS.AXOLABS).convert());
      }
      return (new SequenceToMolfileConverter(this.sequence, false, this.format)).convert();
    } catch (e) {
      // codes with no monomer (input mid-typing, unmapped HELM monomers) have no structure to draw
      if (e instanceof MonomerNotFoundError)
        return '';
      throw e;
    }
  }
}

// todo: port to dedicated file, together with event bus
class TableControlsManager {
  private tableInputManager: TableInputManager;
  private columnInputManager: ColumnInputsManager;

  constructor(eventBus: EventBus, subs: Subscription[]) {
    this.tableInputManager = new TableInputManager(eventBus, subs);
    this.columnInputManager = new ColumnInputsManager(eventBus);
  }

  createUIComponents(): HTMLElement[] {
    const tableInput = this.tableInputManager.getTableInputContainer();
    const columnControls = this.columnInputManager.getColumnControlsContainer();

    return [
      tableInput,
      columnControls,
    ];
  }
}

class TableInputManager {
  private availableTables: DG.DataFrame[] = [];
  private tableInputContainer: HTMLDivElement = ui.div([]);

  constructor(private eventBus: EventBus, private subs: Subscription[]) {
    this.subscribeToTableEvents();
    this.refreshTableInput();
  }

  getTableInputContainer(): HTMLDivElement {
    return this.tableInputContainer;
  }

  private subscribeToTableEvents(): void {
    // the view's subscriptions: a closed Translator no longer follows the tables opened after it
    this.subs.push(
      grok.events.onTableAdded.subscribe((eventData) => this.handleTableAdded(eventData)),
      grok.events.onTableRemoved.subscribe((eventData) => this.handleTableRemoved(eventData)));
    this.eventBus.tableSelected$.subscribe(() => this.handleTableChoice());
  }

  private getTableFromEventData(eventData: DG.EventData<DG.DataFrameArgs>): DG.DataFrame {
    return eventData.args.dataFrame;
  }

  private handleTableAdded(eventData: DG.EventData<DG.DataFrameArgs>): void {
    const table = this.getTableFromEventData(eventData);

    if (this.availableTables.some((t: DG.DataFrame) => t.name === table.name))
      return;

    this.availableTables.push(table);
    this.eventBus.selectTable(table);
    this.refreshTableInput();
  }

  private handleTableRemoved(eventData: any): void {
    const removedTable = this.getTableFromEventData(eventData);
    this.availableTables = this.availableTables.filter((table: DG.DataFrame) =>
      table.name !== removedTable.name && this.isTableDisplayed(table));
    this.eventBus.selectTable(this.availableTables[0] ?? null);
    this.refreshTableInput();
  }

  private refreshTableInput(): void {
    const tableInput = this.createTableInput();
    $(this.tableInputContainer).empty();
    this.tableInputContainer.append(tableInput.root);
  }

  private createTableInput(): DG.InputBase<DG.DataFrame | null> {
    const currentlySelectedTable = this.eventBus.getSelectedTable();

    const tableInput = ui.input.table('Table', {
      value: currentlySelectedTable!, items: this.availableTables,
      onValueChanged: (value) => {
        // WARNING: non-null check necessary to prevent resetting columns to
        // null upon handling onTableAdded
        if (value !== null)
          this.eventBus.selectTable(value);
      }
    });
    return tableInput;
  }

  private handleTableChoice(): void {
    const selectedTable = this.eventBus.getSelectedTable();
    if (!selectedTable) return;
    if (!this.isTableDisplayed(selectedTable))
      this.displayTable(selectedTable);
  }

  private isTableDisplayed(table: DG.DataFrame): boolean {
    return grok.shell.tableNames.includes(table.name);
  }

  private displayTable(table: DG.DataFrame): void {
    const previousView = grok.shell.v;
    grok.shell.addTableView(table);
    grok.shell.v = previousView;
  }
}

class ColumnInputsManager {
  private columnControlsContainer: HTMLDivElement = ui.div([]);

  constructor(private eventBus: EventBus) {
    this.eventBus.tableSelected$.subscribe(() => this.handleTableChoice());
    this.refreshColumnControls();
  }

  getColumnControlsContainer(): HTMLDivElement {
    return this.columnControlsContainer;
  }

  private handleTableChoice(): void {
    this.refreshColumnControls();
  }

  private refreshColumnControls(): void {
    const columnInputs = this.createColumnInputs();
    $(this.columnControlsContainer).empty();
    const inputRoots = columnInputs.map((input) => input.root);
    this.columnControlsContainer.append(
      ...inputRoots
    );
  }

  private createColumnInputs(): DG.ChoiceInput<string | null>[] {
    const selectedTable = this.eventBus.getSelectedTable();
    const columnNames = selectedTable !== null ?
      selectedTable.columns.names().sort((a, b) => a.localeCompare(b)) : [];

    const columnInputs = REQUIRED_COLUMN_LABELS.map((columnLabel: REQUIRED_COLUMN_LABEL) => {
      const input = this.createColumnInput(columnLabel, columnNames, selectedTable);
      return input;
    });
    return columnInputs;
  }

  private createColumnInput(
    columnLabel: REQUIRED_COLUMN_LABEL,
    columnNames: string[],
    selectedTable: DG.DataFrame | null
  ): DG.ChoiceInput<string | null> {
    const namePattern = columnLabel.toLowerCase();
    const matchingColumnName = columnNames.find((name: string) => name.toLowerCase().includes(namePattern));
    const selectedColumnName = matchingColumnName ? matchingColumnName : columnNames[0];
    this.selectColumnIfTableNotNull(selectedTable, selectedColumnName, columnLabel);

    const input = ui.input.choice(`${columnLabel}`, {
      value: selectedColumnName, items: columnNames,
      onValueChanged: (value) => this.selectColumnIfTableNotNull(selectedTable, value, columnLabel)
    });

    return input;
  }

  private selectColumnIfTableNotNull(
    table: DG.DataFrame | null, columnName: string, columnLabel: REQUIRED_COLUMN_LABEL
  ): void {
    if (table !== null && columnName) {
      const selectedColumn = table.col(columnName);
      if (selectedColumn)
        this.eventBus.selectColumn(columnLabel, selectedColumn);
    }
  }
}

export class EventBus {
  private _tableSelection$ = new BehaviorSubject<DG.DataFrame | null>(null);
  private _columnSelection = Object.fromEntries(REQUIRED_COLUMN_LABELS.map((columnLabel: string) => {
    const columnSelection$ = new BehaviorSubject<DG.Column<string> | null>(null);
    return [columnLabel, columnSelection$];
  }));
  private _inputFormatSelection$ = new BehaviorSubject<string>(DEFAULT_FORMATS.AXOLABS);
  private _outputFormatSelection$ = new BehaviorSubject<string>(NUCLEOTIDES_FORMAT);


  get tableSelected$(): Observable<DG.DataFrame | null> {
    return this._tableSelection$.asObservable();
  }

  getSelectedTable(): DG.DataFrame | null {
    return this._tableSelection$.getValue();
  }

  selectTable(table: DG.DataFrame | null): void {
    this._tableSelection$.next(table);
  }

  selectColumn(columnLabel: REQUIRED_COLUMN_LABEL, column: DG.Column<string>): void {
    this._columnSelection[columnLabel].next(column);
  }

  getSelectedColumn(columnLabel: REQUIRED_COLUMN_LABEL): DG.Column<string> | null {
    return this._columnSelection[columnLabel].getValue();
  }

  getSelectedInputFormat(): string {
    return this._inputFormatSelection$.getValue();
  }

  selectInputFormat(format: string): void {
    this._inputFormatSelection$.next(format);
  }

  selectOutputFormat(format: string): void {
    this._outputFormatSelection$.next(format);
  }

  getSelectedOutputFormat(): string {
    return this._outputFormatSelection$.getValue();
  }
}

export class OligoTranslatorUI extends IsolatedAppUIBase {
  private readonly topPanel: HTMLElement[];
  private readonly layout: TranslatorAppLayout;

  constructor(
    private readonly th: ITranslationHelper
  ) {
    super(APP_NAME.TRANSLATOR);

    this.th = _package;
    this.layout = new TranslatorAppLayout(this.th, this.view.subs);
    const viewMonomerLibIcon = ui.iconFA('book', MonomerLibViewer.view, 'View monomer library');
    this.topPanel = [
      viewMonomerLibIcon,
    ];
    this.view.setRibbonPanels([this.topPanel]);
  }

  protected getContent(): Promise<HTMLDivElement> {
    return this.layout.getHtmlElement();
  };
}

