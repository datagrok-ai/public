import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';
import * as grok from 'datagrok-api/grok';
import {merge, Observable, Subject} from 'rxjs';
import {filter} from 'rxjs/operators';
import {formsViewerStatus} from './forms-viewer-status';
// @ts-ignore
import '../../css/forms.css';

const COLS_LIMIT_EXCEEDED_WARNING = `Number of columns is more than 20. First 20 columns are shown`;
const BOOLEAN_INPUT_TOP_MARGIN = 15;

const SAME_AS_GRID = 'Same as grid';

const numberFormats: {[label: string]: string} = {
  '3 significant digits': '3 significant digits',
  'Scientific': 'scientific',
  '2 digits after comma': '0.00',
  '4 significant digits': '4 significant digits',
  '3 digits after comma': '0.000',
};

export class FormsViewer extends DG.JsViewer {
  get type(): string { return 'FormsViewer'; }

  rendererSize: 'small' | 'normal' | 'large';
  font: string;
  numberFormat: string;
  fieldsColumnNames: string[];
  colorCode: boolean;
  showCurrentRow: boolean;
  showMouseOverRow: boolean;
  showSelectedRows: boolean;
  showFixedRows = false;
  useGridSort = true;
  sortByColumnName?: string;
  sortAscending: boolean;

  indexes: number[] | Int32Array;
  pinnedRowIndexes: number[] = [];
  pinnedRowColumnNames: string[];
  pinnedRowValues: string[];
  /** The row count [pinnedRowIndexes] are valid for; -1 once a pin has to be looked up again. */
  private pinnedRowCount = -1;
  contextMenuRowIdx = -1;
  contextMenuColName = '';
  contextMenuSubscribed = false;
  pinnedFormsDiv: HTMLDivElement;
  columnHeadersDiv: HTMLDivElement;
  virtualView: DG.VirtualView;
  columnLabelWidth: number = 0;
  cardSize: DG.Point | null = null;
  currentRowIndicator = ui.div('', 'd4-multi-form-form-indicator d4-multi-form-form-indicator-current-row');
  mouseOverRowIndicator = ui.div('', 'd4-multi-form-form-indicator d4-multi-form-form-indicator-mouse-over-row');
  splitColLeft: HTMLElement;
  splitColRight: HTMLElement;
  inputClicked: Subject<string> = new Subject();
  private _renderPending = 0;
  private _timers = new Set<any>();
  private _onRendered = new Subject<void>();

  /** Fires after every render pass — what automation settles on together with `isRenderPending`. */
  get onRendered(): Observable<void> { return this._onRendered; }

  get isRenderPending(): boolean { return this._renderPending > 0; }

  private get renderDelay(): number {
    try {
      return this.immediateRendering ? 0 : 50;
    } catch {
      return 50;
    }
  }

  getWidgetStatus(): DG.IWidgetStatus { return formsViewerStatus(this); }

  set dataframe(df: DG.DataFrame) {
    this.dataFrame = df;
    this.onTableAttached();
  }

  set fixedRowNumbers(idxs: number[]) {
    this.indexes = idxs;
    this.showCurrentRow = false;
    this.showMouseOverRow = false;
    this.showSelectedRows = false;
    this.showFixedRows = true;
    this.render();
  }

  set columns(colNames: string[]) {
    this.fieldsColumnNames = colNames;
    this.render();
  }

  protected getRendererSize(renderer: DG.GridCellRenderer): DG.Point {
    const width = renderer.defaultWidth;
    const height = renderer.defaultHeight;

    if (!width || !height)
      return this.getSize();

    switch (this.rendererSize) {
      case 'normal': return new DG.Point(width, height);
      case 'large': return new DG.Point(Math.floor(width * 1.5), Math.floor(height * 1.5));
      case 'small':
      default: return new DG.Point(Math.floor(width * 0.66), Math.floor(height * 0.66));
    }
  }

  protected getSize(): DG.Point {
    switch (this.rendererSize) {
      case 'normal': return new DG.Point(200, 100);
      case 'large': return new DG.Point(300, 150);
      case 'small':
      default: return new DG.Point(120, 60);
    }
  }

  constructor() {
    super();

    this.helpUrl = 'https://datagrok.ai/help/visualize/viewers/forms';

    // properties
    this.fieldsColumnNames = this.addProperty('fieldsColumnNames', DG.TYPE.COLUMN_LIST);
    this.colorCode = this.bool('colorCode', true);
    this.showCurrentRow = this.bool('showCurrentRow', true);
    this.showMouseOverRow = this.bool('showMouseOverRow', true);
    this.showSelectedRows = this.bool('showSelectedRows', true);
    this.useGridSort = this.bool('useGridSort', true, {description: 'Sort values the same way as in the spreadsheet'});
    this.sortByColumnName = this.column('sortBy');
    this.sortAscending = this.bool('sortAscending', false);
    this.rendererSize = this.string('rendererSize', 'small', {choices: ['small', 'normal', 'large'], description: 'Sets the display size of rendered content'}) as 'small' | 'normal' | 'large';
    this.font = this.string('font', 'normal normal 13px "Roboto"', {editor: 'font', description: 'Font for labels and values'});
    this.numberFormat = this.string('numberFormat', SAME_AS_GRID, {choices: [SAME_AS_GRID, ...Object.keys(numberFormats)], description: 'Number format applied to numeric fields'});
    this.pinnedRowColumnNames = this.stringList('pinnedRowColumnNames', [], {userEditable: false});
    this.pinnedRowValues = this.stringList('pinnedRowValues', [], {userEditable: false, category: 'Data'});

    //fields
    this.indexes = [];

    // init
    this.root.classList.add('d4-multi-form');
    this.columnHeadersDiv = ui.div([], 'd4-multi-form-header');
    this.virtualView = ui.virtualView(0, (i: number) => this.renderForm(i), false, 1);
    const columnHeadersBox = ui.div(this.columnHeadersDiv);
    this.pinnedFormsDiv = ui.div([], 'd4-multi-form-pinned-forms');
    const formsPane = ui.div([this.pinnedFormsDiv, this.virtualView.root], 'd4-multi-form-forms-pane');
    const formWithHeaderDiv = ui.splitH([columnHeadersBox, formsPane], null, true);
    this.root.appendChild(formWithHeaderDiv);

    this.splitColLeft = formWithHeaderDiv.firstElementChild as HTMLElement;
    this.splitColRight = formWithHeaderDiv.lastElementChild as HTMLElement;

    ui.tooltip.bind(this.currentRowIndicator, 'Current row');
    ui.tooltip.bind(this.mouseOverRowIndicator, 'Mouse over row');

    this.root.addEventListener('contextmenu', () => this.contextMenuRowIdx = -1, true);
    // a card re-rendered under the pointer goes without its mouseleave, so leaving the viewer clears the row
    this.root.addEventListener('mouseleave', () => {
      if (this.dataFrame && this.dataFrame.mouseOverRowIdx >= 0)
        this.dataFrame.mouseOverRowIdx = -1;
    });

    ui.tools.waitForElementInDom(this.root).then((_) => {
      this.columnHeadersDiv.style.setProperty('overflow', 'hidden', 'important');
      Object.assign(this.columnHeadersDiv.style, {
        // oveflow:'hidden !important',
        minWidth: '150px',
        flexShrink: '0'
      });

      this.splitColLeft.style.setProperty('overflow', 'hidden', 'important');
      columnHeadersBox.style.setProperty('overflow', 'scroll', 'important');
      Object.assign(columnHeadersBox.style, {
        boxSizing: 'content-box',
        width: '100%',
        position: 'relative',
        display: 'flex',
        paddingRight: '17px',
        paddingBottom: '17px'});

      columnHeadersBox.addEventListener('scroll', (e: Event) => {
        this.virtualView.root.scrollTop = columnHeadersBox.scrollTop;
        this.pinnedFormsDiv.scrollTop = columnHeadersBox.scrollTop;
      });

      this.virtualView.root.addEventListener('scroll', (e: Event) => {
        columnHeadersBox.scrollTop = this.virtualView.root.scrollTop;
        this.pinnedFormsDiv.scrollTop = this.virtualView.root.scrollTop;
      });

      this.pinnedFormsDiv.addEventListener('wheel', (e: WheelEvent) => {
        this.virtualView.root.scrollTop += e.deltaY;
        e.preventDefault();
      }, {passive: false});
    });

    ui.tools.waitForElementInDom(this.virtualView.root).then((_) => {
      this.fitHeaderToLabelWidth();
    });
  }

  fitHeaderToLabelWidth(width?: number) {
    const w = width ?? this.columnLabelWidth;
    const rootWidth = this.root.getBoundingClientRect().width;
    this.splitColLeft.style.width = `${w + 30}px`;
    this.splitColRight.style.width = `${rootWidth - w - 30 - 4}px`;
  }

  getColumnWidth(el:HTMLElement) {
    return parseInt(el.style.width);
  }

  onTableAttached() {
    if (this.fieldsColumnNames === null)
      this.setFieldsColumnNames(this.dataFrame.columns.names());
    if (this.dataFrame.columns.bySemType('fit') != null && this.rendererSize === 'small')
      this.rendererSize = 'normal';

    const sub = (stream: Observable<unknown>, action: Function) => {
      let timer: any = null;
      this.subs.push(stream.subscribe((_) => {
        if (timer) {
          clearTimeout(timer);
          this._timers.delete(timer);
        } else
          this._renderPending++;
        timer = setTimeout(() => {
          this._timers.delete(timer);
          timer = null;
          try {
            action();
          } finally {
            this._renderPending--;
            this._onRendered.next();
          }
        }, this.renderDelay);
        this._timers.add(timer);
      }));
    };

    if (!this.contextMenuSubscribed) {
      this.contextMenuSubscribed = true;
      this.subs.push(this.onContextMenu.subscribe((menu: DG.Menu) => {
        const row = this.contextMenuRowIdx;
        if (row < 0)
          return;
        const pinned = this.pinnedRowIndexes.includes(row);
        menu.item(pinned ? 'Unpin Row' : 'Pin Row', () => {
          pinned ? this.unpinRow(row) : this.pinRow(row, this.contextMenuColName);
          this.render();
        });
      }));
    }

    sub(this.dataFrame.selection.onChanged, () => this.render());
    sub(this.dataFrame.filter.onChanged, () => this.render());
    sub(this.dataFrame.onMetadataChanged, () => this.render());
    sub(this.dataFrame.onValuesChanged.pipe(filter((e) => this.isColumnUsed(e?.args?.column))), () => this.render());
    this.subs.push(this.dataFrame.onValuesChanged.subscribe(() => this.updatePinnedValues()));
    this.subs.push(merge(this.dataFrame.onRowsAdded, this.dataFrame.onRowsRemoved)
      .subscribe(() => this.pinnedRowCount = this.pinnedRowIndexes.every((row, i) =>
        this.holdsValue(row, this.pinnedRowColumnNames[i], this.pinnedRowValues[i])) ? this.dataFrame.rowCount : -1));

    const gridSubTimer = setTimeout(() => {
      this._timers.delete(gridSubTimer);
      const grid = this.getGrid();
      if (grid)
        sub(grid.onRowsSorted, () => this.render());
    });
    this._timers.add(gridSubTimer);

    sub(this.dataFrame.onColumnsRemoved, () => {
      this.render();
    });

    sub(this.dataFrame.onColumnNameChanged, () => {
      const filtered = this.fieldsColumnNames.filter((n) => !n.startsWith('~'));
      if (filtered.length !== this.fieldsColumnNames.length) {
        this.fieldsColumnNames = filtered;
        this.render();
      }
    });

    sub(this.dataFrame.onCurrentRowChanged.pipe(filter((_) => this.showCurrentRow)),
      () => this.virtualView.refreshItem(this.currentRowPos!));

    sub(this.dataFrame.onMouseOverRowChanged.pipe(filter((_) => this.showMouseOverRow)),
      () => this.virtualView.refreshItem(this.mouseOverPos!));

    sub(this.dataFrame.onRowsAdded, () => {
      this.resolvePinnedRows(this.pinnedRowIndexes);
      this.render();
    });
    sub(this.dataFrame.onRowsRemoved, () => {
      this.resolvePinnedRows(this.pinnedRowIndexes);
      this.render();
    });

    this.resolvePinnedRows();
    this.render();
  }

  setFieldsColumnNames(dfColumns: string[]) {
    const visible = dfColumns.filter((n) => !n.startsWith('~'));
    this.fieldsColumnNames = visible.length > 20 ? visible.slice(0, 20) : visible;
  }

  updateFieldsColumnNames() {
    this.fieldsColumnNames = this.fieldsColumnNames.filter((name) => this.dataFrame.col(name) !== null);
  }

  onPropertyChanged(property: DG.Property): void {
    if ((property.name === 'showCurrentRow' || property.name === 'showMouseOverRow' ||
      property.name === 'showSelectedRows' && property.get(this) === true) && this.showFixedRows)
      grok.shell.warning(`Cannot set ${property.name} to true since fixed rows are set`);
    // new names come before their values: matching them with the old values would drop every pin
    if (property.name === 'pinnedRowValues' ||
      property.name === 'pinnedRowColumnNames' && this.pinnedRowIndexes.length === 0)
      this.resolvePinnedRows();
    this.render();
  }

  renderHeader() {
    ui.empty(this.columnHeadersDiv);
    const form = this.renderForm(0, true);
    form.classList.add('temp');
    document.body.appendChild(form);
    this.cardSize = new DG.Point(form.offsetWidth, form.offsetHeight);

    for (const name of this.fieldsColumnNames) {
      const formField = form.querySelector(`[column="${CSS.escape(name)}"]`) as HTMLInputElement;
      if (formField) {
        const columnLabel = ui.bind(this.dataFrame.col(name), ui.divText(name));
        const closeIcon = ui.iconFA('times', () => {
          this.fieldsColumnNames = this.fieldsColumnNames.filter((value) => value !== name);
          this.render();
        }, 'Remove');
        const columnLabelContainer = ui.div([columnLabel, closeIcon], 'd4-multi-form-column-name d4-flex-row');
        columnLabelContainer.style.font = this.font;
        columnLabelContainer.style.fontWeight = 'bold';
        const idx = this.getSortByColumns().indexOf(name);
        if (idx > -1)
          columnLabelContainer.append(ui.divText(this.getSortByTypes()[idx] ? '↑' : '↓', 'd4-multi-form-column-sort-indicator'));

        const offsetTop = formField.type === 'checkbox' ?
          formField.offsetTop - BOOLEAN_INPUT_TOP_MARGIN : formField.offsetTop;
        columnLabelContainer.style.top = `${offsetTop + 10}px`;
        this.columnHeadersDiv.appendChild(columnLabelContainer);

        columnLabel.onclick = (_: MouseEvent) => {
          this.dataFrame.currentCol = this.dataFrame.col(name)!;
        };

        columnLabel.ondblclick = (_: MouseEvent) => {
          if (!this.sortByColumnName) {
            this.sortByColumnName = name;
            this.sortAscending = false;
          } else if (this.sortAscending)
            this.sortByColumnName = undefined;
          else
            this.sortAscending = true;
          this.render();
        };

        if (columnLabel.getBoundingClientRect().width > this.columnLabelWidth)
          this.columnLabelWidth = columnLabel.getBoundingClientRect().width;
        columnLabelContainer.onmouseenter = (e: MouseEvent) => closeIcon.style.visibility = 'visible';
        columnLabelContainer.onmouseleave = (e: MouseEvent) => closeIcon.style.visibility = 'hidden';
      }
    }

    this.columnHeadersDiv.style.minHeight = `${form.offsetHeight + 5}px`;
    form.remove();
  }

  get currentRowPos() { return this.showCurrentRow ? 0 : null; }
  get mouseOverPos() { return this.showMouseOverRow ? (this.showCurrentRow ? 1 : 0) : null; }

  getGrid() {
    if (this.view && (this.view as DG.TableView).grid)
      return (this.view as DG.TableView).grid;
    if (this.dataFrame && grok.shell.tv && grok.shell.tv.dataFrame === this.dataFrame && grok.shell.tv.grid)
      return grok.shell.tv.grid;
    const tv = Array.from(grok.shell.tableViews).find((tv) => tv.dataFrame === this.dataFrame);
    if (tv && tv.grid)
      return tv.grid;
    return null;
  }

  renderForm(row: number, header?: boolean) {
    const savedIdx = row;

    if (header)
      row = 0;
    else {
      if (this.showCurrentRow && row === this.currentRowPos)
        row = this.dataFrame.currentRowIdx;
      else if (this.showMouseOverRow && row === this.mouseOverPos)
        row = this.dataFrame.mouseOverRowIdx;
      else
        row = this.indexes[row - (this.showCurrentRow ? 1 : 0) - (this.showMouseOverRow ? 1 : 0)];
    }

    return this.buildForm(row, header ? -1 : savedIdx);
  }

  buildForm(row: number, savedIdx: number, pinned = false) {
    const grid = this.getGrid();

    const form = ui.divV(
      this.fieldsColumnNames.map((name) => {
        let resDiv: HTMLElement = ui.div();
        if (row === -1)
          return resDiv;

        try {
          // for molecules, use the gridCol renderer instead of inputBase
          const col = this.dataFrame.col(name)!;
          if (col.semType && col.meta.cellRenderer && grid?.col(name)?.renderer) {
            const renderer = grid!.col(name)!.renderer!;
            const rendererSize = this.getRendererSize(renderer);
            const gridCell = DG.GridCell.fromColumnRow(grid!, name, grid!.tableRowToGrid(row));
            const canvas = ui.canvas(rendererSize.x, rendererSize.y);
            canvas.width = rendererSize.x * window.devicePixelRatio;
            canvas.height = rendererSize.y * window.devicePixelRatio;
            const ctx = canvas.getContext('2d')!;
            // ctx.fillRect(0, 0, canvas.width, canvas.height);
            ctx.scale(window.devicePixelRatio, window.devicePixelRatio);

            canvas.setAttribute('column', name);

            gridCell.render({context: ctx, bounds: new DG.Rect(0, 0, rendererSize.x, rendererSize.y)});
            resDiv = canvas;
            resDiv.style.background = 'white'; // fixes before changes of viertual view not removing old items
            resDiv.onclick = (e: MouseEvent) => {
              this.dataFrame.currentCell = this.dataFrame.cell(row, name);
              this.inputClicked.next(name);
            };
            ui.tooltip.bind(resDiv, name);
          } else {
            const input = DG.InputBase.forColumn(col);
            if (input) {
              if (this.dataFrame.col(name)!.semType === DG.SEMTYPE.MOLECULE)
                input.input.classList.add(`d4-multi-form-molecule-input-${this.rendererSize}`);
              input.input.setAttribute('column', name);
              input.input.style.font = this.font;
              const fmt = col.type === DG.TYPE.FLOAT ? numberFormats[this.numberFormat] : null;
              if (fmt) {
                input.format = fmt;
                input.value = col.isNone(row) ? null : this.dataFrame.get(name, row);
              } else
                input.stringValue = col.getString(row);
              input.readOnly = true;

              if (this.colorCode) {
                if (grid) {
                  const gc = grid.col(name);

                  const color = this.dataFrame.col(name)?.meta.colors.getColor(row);
                  if (color && color != 4294967295) {
                    if (gc?.isTextColorCoded)
                      input.input.style.setProperty('color', DG.Color.toHtml(color), 'important');
                    else {
                      input.input.style.setProperty('color', DG.Color.toHtml(DG.Color.getContrastColor(color)), 'important');
                      input.input.style.backgroundColor = DG.Color.toHtml(color);
                    }
                  } else {
                    if (gc?.contentCellStyle?.textColor)
                      input.input.style.color = DG.Color.toHtml(gc!.contentCellStyle!.textColor);

                    if (gc?.contentCellStyle?.backColor)
                      input.input.style.backgroundColor = DG.Color.toHtml(gc!.contentCellStyle!.backColor);
                  }

                  if (gc?.contentCellStyle?.horzAlign == 'center' || gc?.contentCellStyle?.horzAlign == 'right')
                    input.input.style.textAlign = gc!.contentCellStyle.horzAlign!;

                  if (gc!.contentCellStyle?.font)
                    input.input.style.font = gc!.contentCellStyle.font;
                }
              }
              input.input.onclick = (e: MouseEvent) => {
                this.dataFrame.currentCell = this.dataFrame.cell(row, name);
                this.inputClicked.next(name);
              };
              ui.tooltip.bind(input.input, name);

              resDiv = input.input;
              resDiv.remove();
              ui.remove(input.root);
            }
          }
        } catch (e) {
          console.error(e);
        }
        return resDiv;
      }
      ), 'd4-multi-form-form');

    if (this.showMouseOverRow && savedIdx == this.mouseOverPos)
      form.append(this.mouseOverRowIndicator);
    if (this.showCurrentRow && savedIdx === this.currentRowPos)
      form.append(this.currentRowIndicator);
    // the virtual view sizes its layout by its first item, so a card for no row keeps a real card's size
    if (row === -1) {
      if (this.cardSize) {
        form.style.minWidth = `${this.cardSize.x}px`;
        form.style.minHeight = `${this.cardSize.y}px`;
      }
      return form;
    }
    if (pinned) {
      const pinnedRowIndicator = ui.div('', 'd4-multi-form-form-indicator');
      pinnedRowIndicator.style.backgroundColor = DG.Color.toHtml(DG.Color.scatterPlotMarker);
      ui.tooltip.bind(pinnedRowIndicator, 'Pinned row');
      form.append(pinnedRowIndicator);
    }

    form.oncontextmenu = (e: MouseEvent) => {
      this.contextMenuRowIdx = row;
      this.contextMenuColName = (e.target as HTMLElement).closest('[column]')?.getAttribute('column') ??
        this.fieldsColumnNames[0];
    };
    form.onclick = (event: MouseEvent) => {
      const control = event.ctrlKey || event.metaKey;
      if (control && event.shiftKey)
        this.dataFrame.selection.and(DG.BitSet.create(this.dataFrame.rowCount, (i) => i > row));
      else {
        if (control) {
          const currentSelection = this.dataFrame.selection.get(row);
          this.dataFrame.selection.set(row, !currentSelection);
        } else if (event.shiftKey)
          this.dataFrame.selection.init((i) => i <= row);
        else {
          if (!this.showCurrentRow || savedIdx !== this.currentRowPos)
            this.dataFrame.currentRowIdx = row;
        }
      }
    };
    if (!this.showMouseOverRow || savedIdx !== this.mouseOverPos) {
      form.onmouseenter = () => this.dataFrame.mouseOverRowIdx = row;
      form.onmouseleave = () => this.dataFrame.mouseOverRowIdx = -1;
    }
    return form;
  }

  getSortByColumns(): string[] {
    const grid = this.getGrid();
    if (this.sortByColumnName && this.dataFrame.columns.contains(this.sortByColumnName))
      return [this.sortByColumnName];
    else if (this.useGridSort && grid && grid?.sortByColumns?.length > 0)
      return grid.sortByColumns.map((c) => c.name);
    else
      return [];
  }

  getSortByTypes(): boolean[] {
    const grid = this.getGrid();
    if (this.sortByColumnName && this.dataFrame.columns.contains(this.sortByColumnName))
      return [this.sortAscending];
    else if (this.useGridSort && grid && grid?.sortByColumns?.length > 0)
      return grid.sortTypes;
    else
      return [];
  }

  /** Whether the cards show, sort by or take colors from [col]; a change of no particular column may be of any. */
  private isColumnUsed(col?: DG.Column): boolean {
    return !col || this.getSortByColumns().includes(col.name) ||
      this.fieldsColumnNames.some((name) => name === col.name ||
        this.dataFrame.col(name)?.getTag(DG.Tags.ColorCodingLinkedColumnName) === col.name);
  }

  render() {
    if (this.dataFrame == null)
      return;
    if (this.fieldsColumnNames)
      this.updateFieldsColumnNames();
    const grid = this.getGrid();

    if (this.pinnedRowIndexes.some((i) => i >= this.dataFrame.rowCount))
      this.resolvePinnedRows(this.pinnedRowIndexes);

    if (!this.showFixedRows) {
      this.indexes = [];
      if (this.showSelectedRows && this.dataFrame.selection.trueCount > 0) {
        const selectionAndFilter = this.dataFrame.selection.clone().and(this.dataFrame.filter);
        const sortBy = this.getSortByColumns();
        this.indexes = sortBy.length > 0
          ? this.dataFrame.getSortedOrder(sortBy, this.getSortByTypes(), selectionAndFilter)
          : selectionAndFilter.getSelectedIndexes();
      }
      if (this.pinnedRowIndexes.length > 0)
        this.indexes = Array.from(this.indexes).filter((i) => !this.pinnedRowIndexes.includes(i));
    }

    ui.empty(this.columnHeadersDiv);

    this.renderHeader();
    this.renderPinnedForms();

    this.virtualView.setData(
      this.indexes.length + (this.showCurrentRow ? 1 : 0) + (this.showMouseOverRow ? 1 : 0),
      (i: number) => this.renderForm(i));

    this.renderFinished();
  }

  /** The virtual view lays the cards out on a 100 ms timer while its root is out of the document,
   * so a render requested before the viewer is attached is not done when `render` returns. */
  private renderFinished() {
    if (document.contains(this.virtualView.root)) {
      this._onRendered.next();
      return;
    }
    this._renderPending++;
    const timer = setTimeout(() => {
      this._timers.delete(timer);
      this._renderPending--;
      this._onRendered.next();
    }, 110);
    this._timers.add(timer);
  }

  detach() {
    for (const timer of this._timers)
      clearTimeout(timer);
    this._timers.clear();
    this._renderPending = 0;
    this.contextMenuSubscribed = false;
    super.detach();
  }

  renderPinnedForms() {
    ui.empty(this.pinnedFormsDiv);
    for (const idx of this.pinnedRowIndexes)
      this.pinnedFormsDiv.append(this.buildForm(idx, -1, true));
    this.pinnedFormsDiv.style.display = this.pinnedRowIndexes.length > 0 ? 'flex' : 'none';
  }

  pinRow(row: number, fieldColName: string) {
    const col = this.dataFrame.col(fieldColName) ?? this.dataFrame.col(this.fieldsColumnNames[0])!;
    const value = String(col.get(row));
    if (this.findRowByValue(col, value) !== row)
      grok.shell.warning('You have pinned a non-unique value. It won\'t be applied from the layout.');
    this.addPin(row, col.name, value);
  }

  /** Makes new lists: **Pick Up / Apply** hands the same ones to several viewers. */
  private addPin(row: number, columnName: string, value: string) {
    this.pinnedRowIndexes = [...this.pinnedRowIndexes, row];
    this.pinnedRowColumnNames = [...this.pinnedRowColumnNames, columnName];
    this.pinnedRowValues = [...this.pinnedRowValues, value];
  }

  unpinRow(row: number) {
    const pos = this.pinnedRowIndexes.indexOf(row);
    if (pos === -1)
      return;
    const isKept = (_: unknown, i: number) => i !== pos;
    this.pinnedRowIndexes = this.pinnedRowIndexes.filter(isKept);
    this.pinnedRowColumnNames = this.pinnedRowColumnNames.filter(isKept);
    this.pinnedRowValues = this.pinnedRowValues.filter(isKept);
  }

  /** Maps the persisted (column, value) pairs back to row indexes, dropping the stale ones. A pin keeps its row of
   * [lastRows] while that row holds the value; otherwise the value has to be unique. */
  resolvePinnedRows(lastRows: number[] = []) {
    this.pinnedRowIndexes = [];
    if (this.dataFrame == null || this.pinnedRowColumnNames == null || this.pinnedRowValues == null ||
      this.pinnedRowColumnNames.length !== this.pinnedRowValues.length)
      return;
    this.pinnedRowCount = this.dataFrame.rowCount;
    const names = this.pinnedRowColumnNames;
    const values = this.pinnedRowValues;
    this.pinnedRowColumnNames = [];
    this.pinnedRowValues = [];
    for (let i = 0; i < names.length; i++) {
      const col = this.dataFrame.col(names[i]);
      const idx = this.holdsValue(lastRows[i], names[i], values[i]) ? lastRows[i] :
        col ? this.findRowByValue(col, values[i]) : -1;
      if (idx !== -1 && !this.pinnedRowIndexes.includes(idx))
        this.addPin(idx, names[i], values[i]);
    }
  }

  private holdsValue(row: number, columnName: string, value: string): boolean {
    const col = this.dataFrame.col(columnName);
    return col !== null && row < col.length && String(col.get(row)) === value;
  }

  private updatePinnedValues() {
    if (this.pinnedRowIndexes.length === 0 || this.pinnedRowCount !== this.dataFrame.rowCount)
      return;
    this.pinnedRowValues = this.pinnedRowValues.map((value, i) => {
      const col = this.dataFrame.col(this.pinnedRowColumnNames[i]);
      return col ? String(col.get(this.pinnedRowIndexes[i])) : value;
    });
  }

  /** Returns the row holding [value], or -1 when no row or more than one does. */
  findRowByValue(col: DG.Column, value: string): number {
    let found = -1;
    for (let i = 0; i < col.length; i++) {
      if (String(col.get(i)) !== value)
        continue;
      if (found !== -1)
        return -1;
      found = i;
    }
    return found;
  }
}
