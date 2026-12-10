import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {Control, ObservableLike, Scope, Signal, component, confirmDialog, signal} from '@datagrok-libraries/u2';
import {DEFAULT_CARD_WIDTH, DEFAULT_FONT, DEFAULT_LABEL_COLUMN_WIDTH, MAX_WIDTH, MIN_WIDTH, MODES, PROPS, Settings}
  from '../model';
import {packageSettings} from '../package-instance';
import {PropValues, readSettings} from '../settings/settings';
import {parseLines, renameColumn, serializeLines} from '../settings/column-lines';
import {CardState, cardState} from './card-state';
import {cardView} from './card-view';
import {SCAFFOLD_COLUMN_TAGS} from '../cards/structure';
import {orderCaption} from './card-rows';
import {addCardItems} from './menu';
import {orderByDialog} from './order-by-dialog';
import {cardsPerSlide, exportToPowerPoint} from '../export/pptx';

/** Past this many cards an export to PowerPoint asks first. */
const EXPORT_ASK_ABOVE = 1000;

/** A property's description, for one that a package setting of the same name stands in for while it is empty. */
const packaged = (description: string) => `${description}. Empty: the Datagrid package setting`;

/** Cards for the rows of a table: a structure, an ID and the chosen columns. Its settings are its properties; those
 * also set for the whole package apply where a viewer leaves them empty. */
export class DataGridViewer extends DG.JsViewer {
  structureColumnName: string | null;
  headerColumnName: string | null;
  columns: string;
  mode: string;
  autoScrollToCurrentRow: boolean;
  labelColumnWidth: number;
  cardWidth: number;
  headerFont: string;
  labelFont: string;
  valueFont: string;
  exportInBlackAndWhite: boolean;
  defaultColumns: string;
  columnGroupTag: string;
  freshnessTag: string;
  curveSemType: string;
  curveImageUrl: string;
  structureLink: string;

  private readonly _help: string;
  private readonly _settings: Signal<Settings | null> = signal(null);
  private _cards: (Control & {state: CardState, view: ReturnType<typeof cardView>}) | null = null;
  // what the viewer builds for its table, from attach to detach: see `attachment`
  private _attached: Scope | null = null;
  private readonly _rendered = new Set<() => void>();
  private _writing = false;
  private _menu: DG.Menu | null = null;

  /** `help` is the page the context panel shows while the viewer is the current object. */
  constructor(help: string) {
    super();
    this._help = help;
    this.structureColumnName = this.column('structure', {category: 'Data', semType: DG.SEMTYPE.MOLECULE,
      description: 'The molecules drawn at the top of the cards'});
    this.headerColumnName = this.column('header', {category: 'Data',
      description: 'The ID under each structure'});
    this.columns = this.string(PROPS.columns, '', {category: 'Data', editor: '_Datagrid:editColumns',
      description: 'The lines of the cards: columns, alone or side by side, their labels and what PowerPoint gets. ' +
        'Empty: the table\'s default columns'});
    this.mode = this.choices(PROPS.mode, MODES.cherryPick, [MODES.cherryPick, MODES.select], {category: 'Data',
      description: 'Cherry pick: the cards are the selected rows, clicks pick among them. ' +
        'Select: the cards are the filtered rows, clicks select them'});
    // the property grid shows a viewer property by its name, never its friendlyName
    this.autoScrollToCurrentRow = this.bool(PROPS.autoScrollToCurrentRow, false, {category: 'Data',
      description: 'Scrolls to the current row\'s card and marks it'});
    // data conventions an admin sets once in the package settings: kept out of the property grid, settable per
    // viewer by code or a layout
    this.defaultColumns = this.string(PROPS.defaultColumns, '', {category: 'Data', userEditable: false,
      description: packaged('JSON: a table name to the columns its cards show while Columns is empty, ' +
        'e.g. {"Compounds": ["IC50", "LogD"]}')});
    this.columnGroupTag = this.string(PROPS.columnGroupTag, '', {category: 'Data', userEditable: false,
      description: packaged('A column tag whose values group the columns in the column pickers')});
    this.freshnessTag = this.string(PROPS.freshnessTag, '', {category: 'Data', userEditable: false,
      description: packaged('A column tag a value column shares with the date column of its values: ' +
        'a value dated in the last 7 days gets a dot')});
    this.curveSemType = this.string(PROPS.curveSemType, '', {category: 'Data', userEditable: false,
      description: packaged('The semantic type of the columns holding curve ids')});
    this.curveImageUrl = this.string(PROPS.curveImageUrl, '', {category: 'Data', userEditable: false,
      description: packaged('The URL of a curve id\'s image, {id} standing for the id: the image shows in the ' +
        'value\'s tooltip')});
    this.labelColumnWidth = this.int(PROPS.labelColumnWidth, DEFAULT_LABEL_COLUMN_WIDTH,
      {category: 'Layout', min: MIN_WIDTH, max: MAX_WIDTH,
        description: 'Width of the labels at the start of each row, px'});
    this.cardWidth = this.int(PROPS.cardWidth, DEFAULT_CARD_WIDTH,
      {category: 'Layout', min: MIN_WIDTH, max: MAX_WIDTH, description: 'Width of a card, px'});
    this.headerFont = this.string(PROPS.headerFont, DEFAULT_FONT, {category: 'Format', description: 'The IDs\' font'});
    this.labelFont = this.string(PROPS.labelFont, DEFAULT_FONT, {category: 'Format', description: 'The labels\' font'});
    this.valueFont = this.string(PROPS.valueFont, DEFAULT_FONT, {category: 'Format', description: 'The values\' font'});
    this.exportInBlackAndWhite = this.bool(PROPS.exportInBlackAndWhite, false, {category: 'Export',
      description: 'PowerPoint gets black text and black-and-white structures'});
    this.structureLink = this.string(PROPS.structureLink, '', {category: 'Export',
      description: packaged('The link of the structure pictures in PowerPoint, {id} standing for the card\'s ID')});
  }

  onTableAttached(): void {
    // once hosted, as the platform resets a help URL set before
    this.helpUrl = this._help;
    this._readSettings();
    this._writeDefaultColumnNames();
    this._release();
    const df = this.dataFrame;
    const settings = this._settings as Signal<Settings>;
    const attached = this._attached = Scope.root('datagrid');
    this._cards = attached.build(() => component((self) => {
      const state = cardState(self, df, settings, () => this._ownGrid());
      self.subscribe(df.onColumnsAdded, () => this._readSettings());
      self.subscribe(df.onColumnsRemoved, () => this._readSettings());
      // the table's name picks its default columns
      self.subscribe(df.onNameChanged, () => this._readSettings());
      self.subscribe(df.onColumnNameChanged, (e: {args: {oldName: string, newName: string}}) =>
        this._followRename(e.args.oldName, e.args.newName));
      // the cards follow format and colour coding themselves; the settings read the molecules, the freshness tag and
      // the structures' scaffold column
      self.subscribe(df.onMetadataChanged, (e: DG.EventData<DG.MapChangeArgs<string, string>>) => {
        const key = e.args.key;
        const read = [DG.TAGS.SEMTYPE, this._settings.peek()?.freshnessTag, ...SCAFFOLD_COLUMN_TAGS];
        if (read.includes(key))
          this._readSettings();
      });
      // the viewer is in its view only once docked, after the table is attached
      self.subscribe(grok.events.onViewerAdded, (e: DG.EventData<DG.ViewerArgs>) => {
        if (e.args.viewer?.root.contains(this.root))
          state.followGrid();
      });
      state.followGrid();
      self.subscribe(this.onContextMenu, (menu: DG.Menu) => this._addCardItems(menu, state, attached));
      const view = cardView(state, () => this._menu?.hide(), () => this._rendered.forEach((next) => next()));
      return {root: view, state, view};
    }, {name: 'datagrid'}));
    this.root.replaceChildren(this._cards.root);
    const state = this._cards.state;
    this.addStatusProvider('cards', () => ({values: {'cards': state.cards.peek().length,
      'marked': state.marked.peek().size, 'order': orderCaption(state.order.peek()) ?? '',
      'message': state.message.peek()?.text ?? ''}}));
  }

  /** True while what the cards show is on its way to the page (their first layout, structures being drawn): what an
   * automated test waits on, with {@link onRendered}, instead of a timeout. */
  get isRenderPending(): boolean {
    return this._cards?.view.renderPending() ?? false;
  }

  /** Fires each time what the cards show has landed on the page. */
  get onRendered(): ObservableLike<void> {
    return {subscribe: (next: () => void) => {
      const listener = () => next();
      this._rendered.add(listener);
      return {unsubscribe: () => this._rendered.delete(listener)};
    }};
  }

  onPropertyChanged(property: DG.Property | null): void {
    super.onPropertyChanged(property);
    if (!this._writing && this.dataFrame != null)
      this._readSettings();
  }

  // the platform keeps a closed viewer (CLAUDE.md, Platform traps): let go of all it holds for its table
  detach(): void {
    this._release();
    this._settings.value = null;
    this._rendered.clear();
    this.removeStatusProvider('cards');
    this.root.replaceChildren();
    super.detach();
  }

  /** Owns what the viewer builds for its current table (the cards, the menu, Order by and Columns, an export in
   * flight) until it detaches; null while detached. */
  get attachment(): Scope | null {
    return this._attached;
  }

  /** The cards' state, for tests and automation. */
  get cards(): CardState | null {
    return this._cards?.state ?? null;
  }

  /** What the settings are now, resolved against the table. */
  get settings(): Settings | null {
    return this._settings.peek();
  }

  /** Saves the cards of `rows` (in card order) to PowerPoint, an export the viewer owns: closed, it stops at the next
   * card and downloads nothing. Past {@link EXPORT_ASK_ABOVE} cards the user is asked first, told the cards and
   * slides it makes; a no exports nothing. */
  async exportCards(rows: readonly number[]): Promise<void> {
    const state = this._cards!.state;
    const attached = this._attached!;
    if (rows.length > EXPORT_ASK_ABOVE) {
      const slides = Math.ceil(rows.length / cardsPerSlide(state.settings.peek()));
      const count = (n: number) => n.toLocaleString('en-US');
      const go = await confirmDialog({title: 'Export to PowerPoint', name: 'export-to-powerpoint', owner: attached,
        message: `Export ${count(rows.length)} cards to PowerPoint, on ${count(slides)} slides?`,
        detail: 'A deck this large takes a while to make.'});
      if (!go || attached !== this._attached)
        return;
    }
    attached.task((t) => exportToPowerPoint(state.df, rows, state.settings.peek(), t.signal));
  }

  private _ownGrid(): DG.Grid | null {
    const view = this.view;
    return view instanceof DG.TableView ? view.grid : null;
  }

  private _readSettings(): void {
    if (this.dataFrame != null)
      this._settings.value = readSettings(this._values(), this.dataFrame, packageSettings());
  }

  private _values(): Partial<PropValues> {
    return Object.fromEntries(Object.values(PROPS).map((name) => [name, this.props.get(name)])) as Partial<PropValues>;
  }

  // the structure and header the cards default to go into their unset properties, so the property grid shows them;
  // `columns` stays empty while the table's defaults apply, which follow the table's name and the default columns
  private _writeDefaultColumnNames(): void {
    const {structureColumn, headerColumn} = this._settings.peek()!;
    const values: Partial<PropValues> = {};
    if (!this.structureColumnName && structureColumn !== null)
      values.structureColumnName = structureColumn.name;
    if (!this.headerColumnName && headerColumn !== null)
      values.headerColumnName = headerColumn.name;
    if (Object.keys(values).length > 0)
      this._setValues(values);
  }

  private _setValues(values: Partial<PropValues>): void {
    // the settings are read once, after the last property
    this._writing = true;
    try {
      this.props.setAll(values);
    } finally {
      this._writing = false;
    }
    this._readSettings();
  }

  private _release(): void {
    this._menu?.hide();
    this._menu = null;
    const grid = this._cards?.view.grid.root;
    this._attached?.dispose();
    this._attached = null;
    this._cards = null;
    // the platform's dock keeps a scrolled element across a dock change and never lets go of a closed panel's: the
    // cards' grid, out of their DOM, empty and no control's (Control.forElement's key), reaches nothing of them
    if (grid !== undefined) {
      grid.remove();
      grid.replaceChildren();
      delete (grid as unknown as Record<symbol, unknown>)[Symbol.for('u2.control')];
    }
  }

  private _followRename(from: string, to: string): void {
    const lines = parseLines(this.columns);
    if (lines !== null && lines.some((line) => line.columns.includes(from)))
      this._setValues({columns: serializeLines(renameColumn(lines, from, to))});
    else
      this._readSettings();
  }

  // the platform's viewer menu (General, Pick Up / Apply, Properties...) gets the cards' items; the menu is kept so a
  // scroll of the cards or a drag closes it
  private _addCardItems(menu: DG.Menu, state: CardState, attached: Scope): void {
    this._menu = menu;
    addCardItems(menu, state, {
      orderBy: () => attached.build(() => orderByDialog(state, attached)),
      exportCards: (rows) => this.exportCards(rows),
    });
    // the Escape that closes the menu goes no further: the platform's own Escape (the window's) clears the
    // selection, which in Cherry pick is every card
    const stop = attached.listen(window, 'keydown', (e) => {
      if ((e as KeyboardEvent).key !== 'Escape')
        return;
      e.preventDefault();
      e.stopPropagation();
      menu.hide();
    }, {capture: true});
    const closed = attached.subscribe(menu.onClose, () => {
      stop();
      closed();
      if (this._menu === menu)
        this._menu = null;
    });
  }
}
