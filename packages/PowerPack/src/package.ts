/* eslint-disable max-len */
/* Do not change these import lines. Datagrok will import API library in exactly the same manner */
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {welcomeView} from './welcome-view';
import {compareColumns} from './compare-columns';
import {AddNewColumnDialog} from './dialogs/add-new-column';
import {DEFAULT_OPTIONS, EditorOptions} from './dialogs/formula-lines/types';
import {RecentProjectsWidget} from './widgets/recent-projects-widget';
import {CommunityWidget} from './widgets/community-widget';
import {WebWidget} from './widgets/web-widget';
import {appSearch, connectionsSearch, demosSearch,
  dockerSearch, entitySimilaritySearch, filesSearch, functionSearch, groupsSearch,
  helpSearch, jsSamplesSearch, modelsSearch, notebooksSearch, pdbSearch, pluginsSearch,
  pubChemSearch, querySearch, scriptsSearch, spacesSearch, usersSearch,
  wikiSearch} from './search/entity-search';
import {KpiWidget} from './widgets/kpi-widget';
import {CronInput} from './widgets/cron-input';
import {HtmlWidget} from './widgets/html-widget';
import {viewersDialog} from './viewers-gallery';
import {windowsManagerPanel} from './windows-manager';
import {initSearch, createFuncTableViewWidget} from './search/power-search';
import {newUsersSearch, registerDGUserHandler} from './dg-db';
import {HelpObjectHandler} from './search/help-entity';
import {SpotlightWidget} from './spotlight/spotlight-widget';
import {showFocusedPreview} from './spotlight/preview-host';
import {DBExplorerEditor} from '@datagrok-libraries/db-explorer/src/editor';
import {setupDBQueryCellHandler, setupGlobalDBExplorer} from './db-explorer';
import {runEnrichmentFromConfig} from './enrichment';
import {FilterBuilderFilter} from './filter/filter-builder-filter';
import {ChatInputWidget} from './widgets/chat-input';
import {domains} from '@datagrok-libraries/ems/src/dg';
import {spaceSaveRowFor} from '@datagrok-libraries/u2/dg';
// every sheet the domain stack paints with, in one import
import '@datagrok-libraries/ems/src/dg/styles.js';
export * from './package.g';
export const _package = new DG.Package();
export let _properties: { [propertyName: string]: any };


export class ExcelJSService {
  private _worker: Worker;
  private _isMainWorkerBusy = false;

  private createWorker(): Worker {
    return new Worker(new URL('./workers/exceljs-worker', import.meta.url));
  }

  protected constructor() {
    this._worker = this.createWorker();
  };

  private static _instance: ExcelJSService | null = null;
  public static getInstance() {
    return ExcelJSService._instance ?? (ExcelJSService._instance = new ExcelJSService());
  }

  public parse(bytes: Uint8Array, sheetName?: string): Promise<DG.DataFrame[]> {
    const worker = this._isMainWorkerBusy ? this.createWorker() : this._worker;
    const isUsingMainWorker = this._worker === worker;
    if (isUsingMainWorker)
      this._isMainWorkerBusy = true;
    return new Promise((resolve, reject) => {
      worker.postMessage({action: 'parse', data: bytes, sheetName});
      worker.onmessage = (e) => {
        try {
          if (e.data.error) {
            reject(e.data.error);
            return;
          }
          const results: (string | null)[][][] = e.data.result;
          const names: string[] = e.data.names;
          const dfResults = mapWithFor(results, (result, index) => {
            if (result.length === 0)
              return DG.DataFrame.fromCsv('');

            const namesUsed = new Set<string>();
            const headers = mapWithFor(result[0], (name, i) => {
              const base = name ?? `col${i + 1}`;
              let nameToUse = base;
              for (let n = 1; namesUsed.has(nameToUse.toLowerCase()); n++)
                nameToUse = `${base} (${n})`;
              namesUsed.add(nameToUse.toLowerCase());
              return nameToUse;
            });
            const columnCount = headers.length;
            const rowCount = result.length - 1;

            const columnData: string[][] = Array.from({length: columnCount}, () => new Array<string>(rowCount));

            for (let i = 1; i < result.length; i++) {
              const row = result[i];
              for (let j = 0; j < columnCount; j++)
                columnData[j][i - 1] = row[j] ?? '';
            }

            const columns: DG.Column[] = mapWithFor(headers, (name: string, i: number) =>
              DG.Column.fromStrings(name, columnData[i]));
            const df = DG.DataFrame.fromColumns(columns);
            df.name = names[index] || `Sheet ${index + 1}`;
            return df;
          });
          resolve(dfResults);
        } catch (e) {
          console.error(e);
          reject(e);
        } finally {
          if (!isUsingMainWorker)
            worker.terminate();
          else
            this._isMainWorkerBusy = false;
        }
      };
    });
  }

  public terminate(): void {
    this._worker.terminate();
  }
}

export function mapWithFor<T, K>(arr: ArrayLike<T>, mapFunc: (value: T, index: number) => K): K[] {
  const result: K[] = new Array<K>(arr.length);
  for (let i = 0; i < arr.length; i++)
    result[i] = mapFunc(arr[i], i);
  return result;
}

export class PackageFunctions {
  @grok.decorators.func({
    name: 'compareColumns',
    'top-menu': 'Data | Compare Columns...',
    'requiresTable': true,
  })
  static _compareColumns(): void {
    compareColumns();
  }

  @grok.decorators.func({
    meta: {'autostartImmediate': 'true'},
    name: 'welcomeView',
    outputs: [{name: 'home', type: 'view'}],
  })
  static _welcomeView(): DG.View | undefined {
    return welcomeView();
  }

  @grok.decorators.dashboard({
    meta: {
      'showName': 'false',
    },
    order: '-1',
    name: 'Spotlight',
  })
  static activityDashboardWidget(): DG.Widget {
    return new SpotlightWidget();
  }

  @grok.decorators.func({
    description: 'Shows a widget below the home page\'s Spotlight, hiding the other widgets until the tab changes. ' +
      'For Spotlight tabs that packages add (meta.role: spotlightTab).',
  })
  static showSpotlightPreview(
    @grok.decorators.param({type: 'widget'}) content: DG.Widget,
    @grok.decorators.param({options: {optional: true}}) title?: string,
  ): void {
    showFocusedPreview(content.root, title ?? undefined);
  }

  @grok.decorators.dashboard({
    order: '6',
    name: 'Community',
  })
  static communityWidget(): DG.Widget {
    return new CommunityWidget();
  }

  @grok.decorators.func()
  static webWidget(): DG.Widget {
    return new WebWidget();
  }

  @grok.decorators.func()
  static htmlWidget(): DG.Widget {
    return new HtmlWidget();
  }

  @grok.decorators.func()
  static kpiWidget(): DG.Widget {
    return new KpiWidget();
  }

  @grok.decorators.func({
    meta: {
      propertyType: 'string',
      semType: 'cron',
      role: 'valueEditor',
    },
    outputs: [{type: 'object', name: 'result'}],
  })
  static cronInput(): DG.InputBase {
    return new CronInput();
  }

  @grok.decorators.func({
    name: 'Filter Builder',
    description: 'Schema-driven query builder (u2)',
    meta: {role: 'filter', columnlessFilter: 'true'},
    outputs: [{name: 'result', type: 'filter'}],
  })
  static filterBuilder(): DG.Filter {
    return new FilterBuilderFilter();
  }

  @grok.decorators.func({
    name: 'domainRouteView',
    description: 'The u2 app behind a /domains/<schema>/<table>[/<keyOrId>] address',
    tags: ['domainRoutes'],
    outputs: [{name: 'result', type: 'view'}],
  })
  static async domainRouteView(address: string): Promise<DG.ViewBase | null> {
    return domains.route(address);
  }

  @grok.decorators.func({
    name: 'createDomainBinding',
    description: 'The "Create domain schema" dialog over an external database: Connection › Design › Review (u2)',
    tags: ['domainAuthoring'],
    meta: {mode: 'create'},
    outputs: [{name: 'result', type: 'string'}],
  })
  static async createDomainBinding(
    @grok.decorators.param({options: {optional: true}}) connection?: DG.DataConnection,
    @grok.decorators.param({options: {optional: true}}) schema?: string,
    @grok.decorators.param({options: {optional: true}}) table?: string,
    @grok.decorators.param({options: {optional: true}}) catalog?: string): Promise<string | null> {
    const result = await domains.authoring.createBinding({connection: connection ?? undefined,
      schema: schema ?? undefined, table: table ?? undefined, catalog: catalog ?? undefined});
    return result?.name ?? null;
  }

  @grok.decorators.func({
    name: 'editDomainBinding',
    description: 'The "Edit binding" dialog over a registered external binding: Design › Review › Saved (u2)',
    tags: ['domainAuthoring'],
    meta: {mode: 'edit'},
    outputs: [{name: 'result', type: 'bool'}],
  })
  static async editDomainBinding(schema: string): Promise<boolean> {
    return await domains.authoring.editBinding(schema) !== null;
  }

  @grok.decorators.func({
    name: 'chatMessageInput',
    description: 'The chat compose box with @-mentions of users (u2)',
    tags: ['chatInput'],
    outputs: [{name: 'result', type: 'widget'}],
  })
  static chatMessageInput(
    @grok.decorators.param({options: {optional: true}}) value?: string,
    @grok.decorators.param({options: {optional: true}}) placeholder?: string,
    @grok.decorators.param({options: {optional: true}}) sendOnEnter?: boolean,
    @grok.decorators.param({options: {optional: true}}) draftKey?: string): DG.Widget {
    return new ChatInputWidget(value, placeholder, sendOnEnter, draftKey);
  }

  @grok.decorators.func({
    name: 'conditionalColorEditor',
    description: 'The editor of conditional color coding rules, with formula completion (u2)',
    tags: ['conditionalColorEditor', 'ignorePanel'],
    outputs: [{name: 'result', type: 'widget'}],
  })
  static async conditionalColorEditor(@grok.decorators.param({type: 'column'}) column: DG.Column): Promise<DG.Widget> {
    const {ConditionalColorsWidget} = await import('./widgets/conditional-colors');
    return new ConditionalColorsWidget(column);
  }

  @grok.decorators.func({
    name: 'rowQuery',
    description: 'The rows of a table that match a query of the filter builder, given as the JSON of its condition tree',
    tags: ['rowQuery'],
    outputs: [{name: 'result', type: 'bitset'}],
  })
  static async rowQuery(table: DG.DataFrame, query: string): Promise<DG.BitSet> {
    const {queryRows} = await import('./widgets/query-rule');
    return queryRows(table, query);
  }

  @grok.decorators.func({
    name: 'formulaInput',
    description: 'A one-line formula field with completion (u2)',
    tags: ['formulaInput', 'ignorePanel'],
    outputs: [{name: 'result', type: 'widget'}],
  })
  static async formulaInput(
    @grok.decorators.param({type: 'dataframe', options: {optional: true}}) table?: DG.DataFrame): Promise<DG.Widget> {
    const {FormulaInputWidget} = await import('./widgets/formula-input-widget');
    return new FormulaInputWidget(table ?? null);
  }

  @grok.decorators.func({
    name: 'spaceSaveRow',
    description: 'The Space row of the Save project dialog (u2); the platform reaches it through ui.spaceSaveRow()',
    meta: {role: 'spaceSaveRow'},
    outputs: [{name: 'result', type: 'widget'}],
  })
  static async spaceSaveRow(
    @grok.decorators.param({options: {optional: true}}) homeId?: string,
    @grok.decorators.param({options: {optional: true}}) name?: string,
    @grok.decorators.param({options: {optional: true}}) projectId?: string,
    @grok.decorators.param({options: {optional: true}}) placeholder?: string,
    @grok.decorators.param({options: {optional: true}}) tooltip?: string): Promise<DG.Widget> {
    return spaceSaveRowFor(homeId, name, projectId, {placeholder, tooltip});
  }

  @grok.decorators.func({})
  static isFormulaColumn(
    col: DG.Column): boolean {
    return !!col.getTag(DG.Tags.Formula) && col.dataFrame != null;
  }

  @grok.decorators.panel({
    name: 'Formula',
    condition: 'PowerPack:isFormulaColumn(col)',
  })
  static formulaWidget(
    col: DG.Column): DG.Widget {
    const table = col.dataFrame;
    if (!table)
      return new DG.Widget(ui.divText('The column is not in a table'));
    const expression = col.getTag(DG.Tags.Formula);
    const f = DG.Func.byName('AddNewColumn');
    const fc = f.prepare({
      'table': table,
      'expression': expression,
      'name': col.name,
      'type': col.type,
    });
    fc.aux['addColumn'] = false;
    const widget = new DG.Widget(ui.div());
    new AddNewColumnDialog(fc, widget);
    return widget;
  }

  /** The formula editor as a plain *value* editor — the same CodeMirror field,
   *  column/function autocomplete and inline validation as the Add New Column
   *  dialog, with no column at the end of it.
   *
   *  Hosts prepare an `AddNewColumn` call carrying the table and the starting
   *  expression, flag it (`aux.expressionEditorOnly`, plus
   *  `aux.filterFormulaEditor` to constrain it to a boolean formula), and read
   *  edits back from `call.inputParams['expression'].onChanged` — the widget
   *  publishes the text there on a debounce. Used by Flow's row-condition
   *  nodes; the Dart viewer `filter` property editor is the same idea in
   *  dialog form. */
  @grok.decorators.func({
    name: 'expressionEditorWidget',
    description: 'Formula editor bound to a table, editing an expression as a value',
    meta: {includeInFlow: 'false'},
  })
  static expressionEditorWidget(
    @grok.decorators.param({type: 'funccall'}) call: DG.FuncCall): DG.Widget {
    const widget = new DG.Widget(ui.div());
    new AddNewColumnDialog(call, widget);
    return widget;
  }

  @grok.decorators.func({})
  static getFuncTableViewWidget(func: DG.Func, inputParams: Record<string, any>): DG.Widget {
    return DG.Widget.fromRoot(createFuncTableViewWidget(func, inputParams));
  }

  @grok.decorators.func({
    meta: {role: 'searchProvider'},
  })
  static powerPackSearchProvider(): DG.SearchProvider {
    const providers: DG.SearchProvider = {
      'home': [{
        name: 'Files', description: 'Files Search', options: {relatedViewName: 'files'},
        isApplicable: (s: string) => s.length > 2,
        search: (s: string) => filesSearch(s).then((r) => ({priority: 10, results: r})),
      }, {
        name: 'Functions', description: 'Functions Search', options: {relatedViewName: 'functions'},
        search: (s: string) => functionSearch(s).then((r) => ({priority: 10, results: r})),
      }, {
        name: 'Scripts', description: 'Scripts Search', options: {relatedViewName: 'scripts'},
        search: (s: string) => scriptsSearch(s).then((r) => ({priority: 10, results: r})),
      }, {
        name: 'Demos', description: 'Demos Search',
        search: (s: string) => demosSearch(s).then((r) => ({priority: 10, results: r})),
      },
      {
        name: 'Similarity Search', description: 'Entity Similarity Search',
        search: (s: string) => entitySimilaritySearch(s).then((r) => ({priority: 10, results: r})),
      },
      {
        name: 'Samples', description: 'API Samples Search',
        search: (s: string) => jsSamplesSearch(s).then((r) => ({priority: 9, results: r})),
      }, {
        name: 'Queries', description: 'Queries Search', options: {relatedViewName: 'queries'},
        search: (s: string) => querySearch(s).then((r) => ({priority: 8, results: r})),
      }, {
        name: 'Users', description: 'Users Search', options: {relatedViewName: 'users'},
        search: (s: string) => usersSearch(s).then((r) => ({priority: 11, results: r})),
      }, {
        name: 'Groups', description: 'Groups Search', options: {relatedViewName: 'groups'},
        search: (s: string) => groupsSearch(s).then((r) => ({priority: 12, results: r})),
      }, {
        name: 'Dockers', description: 'Dockers Search', options: {relatedViewName: 'dockers'},
        search: (s: string) => dockerSearch(s).then((r) => ({priority: 13, results: r})),
      }, {
        name: 'Help', description: 'Help Search',
        search: (s: string) => helpSearch(s).then((r) => ({priority: 7, results: r})),
      }, {
        name: 'PDB', description: 'Protein Data Bank Search',
        getSuggestions: (s) => s?.length < 4 && s?.trim().length > 1 && s.toUpperCase() === s ?
          [{priority: 5, suggestionText: 'PDB ID, e.g. 4AKZ', suggestionValue: '4AKZ'}] : null,
        search: (s: string) => pdbSearch(s).then((r) => ({priority: 10, results: r})),
      }, {
        name: 'PubChem', description: 'PubChem Search', options: {widgetHeight: 500},
        getSuggestions: (s) => s.length > 1 && 'aspirin'.includes(s) ?
          [{priority: 5, suggestionText: 'Aspirin', suggestionValue: 'aspirin'}] : null,
        search: (s: string) => pubChemSearch(s).then((r) => ({priority: 10, results: r})),
      }, {
        name: 'Wiki', description: 'Wikipedia Search', options: {widgetHeight: 500},
        getSuggestions: (s) => null,
        search: (s: string) => wikiSearch(s).then((r) => ({priority: 10, results: r})),
      }, {
        name: 'Apps', description: 'Apps Search', options: {relatedViewName: 'apps'},
        search: (s) => appSearch(s).then((r) => ({priority: 10, results: r})),
      }, {
        name: 'Connections', description: 'Connections Search', options: {relatedViewName: 'connections'},
        search:
          (s) => connectionsSearch(s).then((r) => ({priority: 10, results: r})),
      }, {
        name: 'New Users', description: 'New Users Search',
        getSuggestions: (s) => s?.toLowerCase().startsWith('new') && !s?.toLowerCase()?.startsWith('new users ') ?
          [{suggestionText: 'New Users Today', priority: 19},
            {suggestionText: 'New users This Month', priority: 20},
            {suggestionText: 'New users This Year', priority: 21},
            {suggestionText: 'New users last 3 months', priority: 22},
            {suggestionText: 'New users yesterday', priority: 24},
            {suggestionText: 'New user last 7 days', priority: 23}] : null,
        search: (s: string) => newUsersSearch(s).then((r) => ({priority: 10, results: r})),
      }, {
        name: 'Spaces', description: 'Spaces Search', options: {relatedViewName: 'spaces'},
        search: (s) => spacesSearch(s).then((r) => ({priority: 10, results: r})),
      }, {
        name: 'Plugins', description: 'Plugins Search', options: {relatedViewName: 'plugins'},
        search: (s) => pluginsSearch(s).then((r) => ({priority: 10, results: r})),
      }, {
        name: 'Notebooks', description: 'Notebooks Search', options: {relatedViewName: 'notebooks'},
        search: (s) => notebooksSearch(s).then((r) => ({priority: 10, results: r})),
      }, {
        name: 'Models', description: 'Models Search', options: {relatedViewName: 'models'},
        search: (s) => modelsSearch(s).then((r) => ({priority: 10, results: r})),
      },

      ],
    };
    return providers;
  }

  @grok.decorators.func({
    name: 'formulaLinesEditor',
    outputs: [],
  })
  static async formulaLinesDialog(
    @grok.decorators.param({type: 'dataframe', options: {optional: true}}) src: DG.DataFrame | DG.Viewer,
    @grok.decorators.param({type: 'int', options: {optional: true}}) currentIndexToSet?: number,
    @grok.decorators.param({type: 'bool', options: {optional: true}}) isDataFrameValue?: boolean,
    @grok.decorators.param({type: 'bool', options: {optional: true}}) isAnnotationArea?: boolean,
    @grok.decorators.param({type: 'string', options: {optional: true}}) newItem?: string,
  ): Promise<void> {
    const options = Object.keys(_properties)
      .filter((k) => k in DEFAULT_OPTIONS)
      .reduce((opts, k) => (opts[k] = _properties[k], opts), <EditorOptions>{});
    //TODO: use property's 'category' or 'tags' to distinguish relevant properties

    const {FormulaLinesDialog} = await import('./dialogs/formula-lines');
    new FormulaLinesDialog(src, options, {
      index: currentIndexToSet,
      isDataFrame: isDataFrameValue,
      isAnnotationArea: isAnnotationArea,
      newItem: newItem ? JSON.parse(newItem) : undefined,
    });
  }

  @grok.decorators.init()
  static async powerPackInit() {
    DG.ObjectHandler.register(new HelpObjectHandler());
    setupGlobalDBExplorer(); // lazy without await
    setupDBQueryCellHandler(); // db-explorer for any query result - lazy without await
    initSearch();

    _properties = _package.settings ?? {};
    registerDGUserHandler(); // lazy without await
  }

  @grok.decorators.autostart({description: 'Windows Manager'})
  static async windowsManager() {
    await windowsManagerPanel();
  }

  @grok.decorators.func({description: 'Open \'Viewer Gallery\' dialog'})
  static viewerDialog(
    tv: DG.TableView) {
    if (tv instanceof DG.TableView)
      return viewersDialog(tv, tv.table!);
  }

  @grok.decorators.autostart({description: 'ViewerGallery'})
  static viewerGallery(): void {
    grok.events.onViewAdded.subscribe((view) => configViewerGallery(view));
    // a table view opened before this autostart ran (a tutorial started right after login) is
    // configured too, or it keeps the core icon, which neither opens the gallery nor carries its name
    for (const view of grok.shell.views)
      configViewerGallery(view);
  }

  @grok.decorators.fileViewer({
    fileViewer: 'md,mdx',
  })
  static async markdownFileViewer(
    file: DG.FileInfo): Promise<DG.View> {
    const viewFile = DG.View.create();
    viewFile.name = file.name.slice(0, file.name.indexOf('.'));
    const mdText = await file.readAsString();
    const preview = await ui.input.markdownPreview(mdText);
    viewFile.append(preview);
    return viewFile;
  }

  @grok.decorators.fileHandler({
    ext: 'xlsx',
    description: 'Opens an Excel (.xlsx) file as one or more tables (one per sheet)',
  })
  static async xlsxFileHandler(
    @grok.decorators.param({'type': 'list', options: {description: 'Raw bytes of the .xlsx file'}}) bytes: Uint8Array,
    @grok.decorators.param({'options': {'optional': true, description: 'Name of a single sheet to open opens all sheets if omitted'}}) sheetName?: string): Promise<DG.DataFrame[]> {
    const XLSX_MAX_FILE_SIZE = 80 * 1024 * 1024; // 80 MB
    if (bytes.length > XLSX_MAX_FILE_SIZE)
      throw new Error('The file you are trying to open is too large. Excel max file size is 80MB.');
    const excelJSService = ExcelJSService.getInstance();
    return (await excelJSService.parse(bytes, sheetName));
  }

  @grok.decorators.func({
    meta: {role: 'transform'},
    name: 'Enrich Data',
    description: 'Enriches a table with values looked up from a database column via a linked key',
  })
  static async runEnrichment(
    @grok.decorators.param({options: {description: 'Data connection to the enrichment database'}}) conn: DG.DataConnection,
    @grok.decorators.param({options: {description: 'Database schema name'}}) schema: string,
    @grok.decorators.param({options: {description: 'Source table name in the database'}}) table: string,
    @grok.decorators.param({options: {description: 'Source column to pull enrichment values from'}}) column: string,
    @grok.decorators.param({options: {description: 'Name for the new enriched column'}}) name: string,
    @grok.decorators.param({options: {description: 'Table to enrich'}}) df: DG.DataFrame,
    @grok.decorators.param({options: {description: 'Database name'}}) db: string,
      @grok.decorators.param({'options': {'optional': true, description: 'Local column used as the join key (defaults to the matching column)'}}) localColumn?: string): Promise<void> {
    return runEnrichmentFromConfig(conn, schema, table, column, name, df, db, localColumn ?? null);
  }
}

//name: addNewColumn
//input: funccall call {optional: true}
//editor-for: AddNewColumn
export function addNewColumnDialog(call: DG.FuncCall | null = null): AddNewColumnDialog {
  return new AddNewColumnDialog(call as any);
}

grok.events.onContextMenu.subscribe((args) => {
  const src = args.args.context instanceof DG.Viewer ? args.args.context : null;
  if (!src)
    return;

  let menu: DG.Menu | null = null;
  const viewersToSetMenu = [DG.VIEWER.SCATTER_PLOT, DG.VIEWER.LINE_CHART];
  if (viewersToSetMenu.includes(src.type as DG.VIEWER))
    menu = args.args.menu.find('Tools');
  else if (src.type === DG.VIEWER.TRELLIS_PLOT) {
    const viewerType = src.getOptions().look['viewerType'];
    if (viewersToSetMenu.includes(viewerType as DG.VIEWER))
      menu = args.args.menu.find(viewerType)?.find('Tools');
  }

  menu?.item('Formula Lines...', () => PackageFunctions.formulaLinesDialog(src));
});

//name: configViewerGallery
//input: view view
export function configViewerGallery(view: DG.ViewBase): void {
  if (view?.type == 'TableView') {
    const panels = view.getRibbonPanels();
    for (const p of panels) {
      for (const d of p) {
        if (d instanceof HTMLDivElement) {
          if (d.querySelector('.svg-add-viewer')) {
            const icon = ui.iconFA('',
              () => {
                viewersDialog(view as DG.TableView, (view as DG.TableView).table!);
              }, 'Add viewer');
            icon.className = 'grok-icon svg-icon svg-add-viewer';
            const btn = ui.div([icon]);
            btn.className = 'd4-ribbon-item';
            p[p.indexOf(d)] = btn;
          }
        }
      }
    }
    view.setRibbonPanels(panels);
  }
}
