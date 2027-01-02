import {VIEW_TYPE, VIEWER, ViewerType, ViewType} from '../const';
import {Column, DataFrame} from '../dataframe.js';
import type * as uiType from '../../ui';
import {FilterGroup, ScatterPlotViewer, Viewer} from '../viewer';
import type {ViewerClass, HistogramViewer, BarChartViewer, BoxPlot, CalendarViewer, CorrelationPlot, DensityPlotViewer,
  LineChartViewer, MatrixPlot, NetworkDiagramViewer, PcPlot, PieChartViewer, TileViewer, TreeMap, TrellisPlotViewer} from '../viewer';
import type {FormViewer} from '../grid';
import {DockManager, DockNode} from '../docking';
import {Grid} from '../grid';
import {DartWidget, Menu, TabControl, ToolboxPage, TreeViewGroup, Widget} from '../widgets';
import {ColumnInfo, Entity, Script, TableInfo, ViewLayout, ViewInfo, Property, Func, DataQuery} from '../entities';
import {toDart, toJs} from '../wrappers';
import {_options} from '../utils';
import {MapProxy} from '../proxies';
import {Subscription} from "rxjs";
import {FuncCall} from "../functions";
import {IDartApi} from "../api/grok_api.g";
import {
  IBarChartSettings,
  IBoxPlotSettings,
  ICalendarSettings,
  ICorrelationPlotSettings,
  IDensityPlotSettings,
  IFiltersSettings,
  IFormSettings,
  IGridSettings,
  IHistogramSettings,
  ILineChartSettings,
  IMapViewerSettings,
  IMarkupViewerSettings,
  IMatrixPlotSettings,
  INetworkDiagramSettings,
  IPcPlotSettings,
  IPieChartSettings,
  IScatterPlot3dSettings,
  IScatterPlotSettings,
  IStatsViewerSettings, ITileViewerSettings, ITreeMapSettings, ITrellisPlotSettings
} from "../interfaces/d4";

type UiType = typeof uiType;

declare let ui: UiType;
const api: IDartApi = (typeof window !== 'undefined' ? window : global.window) as any;

/** What closing a view would lose; see {@link ViewBase.unsavedWork}. */
export interface UnsavedWork {
  /** What the user changed, as the question before the close says it: `['Edited the flow']`. */
  changes: string[];
  /** Saves the changes.
   * @returns whether they are saved; the view stays open otherwise. */
  save: () => Promise<boolean>;
  /** Text of the link that calls {@link save}; 'save the changes' by default. */
  saveLink?: string;
}

/**
 * Subclass ViewBase to implement a Datagrok view in JavaScript.
 * */
export class ViewBase extends Widget {
  declare dart: any;
  subs: Subscription[];
  private _helpUrl: string | null = null;
  private _closing: boolean;

  /**
   * @param params - URL parameters.
   * @param path - URL path.
   * @param createHost - Create JS host wrapper. */
  constructor(params: object | null = null, path: string = '', createHost: boolean = true) {
    super(ui.panel([], 'grok-view'))
    if (createHost)
      this.dart = api.grok_View_CreateJsViewHost(this);

    this.name = 'New view';
    this._root.tabIndex = 0;


    this.subs = [];  // stream subscriptions - will be canceled when the view is detached

    this._closing = false;
  }

  get root(): HTMLElement { return this._root; }
  set root(newRoot: HTMLElement) { this._root = newRoot }

  get box(): boolean { return this.root.classList.contains('ui-box'); }
  set box(b: boolean) {
    let r = this.root as HTMLDivElement;
    r.classList.remove('ui-panel');
    r.classList.remove('ui-box');
    r.classList.remove('ui-div');
    r.classList.add(b ? 'ui-box' : 'ui-panel');
  }

  /** View type */
  get type(): string {
    return 'js-view-base';
  }

  /** @returns View help URL. */
  get helpUrl(): string | null {
    return this._helpUrl;
  }

  set helpUrl(url: string | null) {
    this._helpUrl = url;
  }

  /**
   * Gets called automatically when this view gets pinned
   */
  protected afterPersist() {
  }

  // /** View name */
  // get name(): string { return api.grok_View_Get_Name(this.dart); }
  // set name(s: string) { api.grok_View_Set_Name(this.dart, s); }

  protected _name: string = 'New View';


  get name(): string {
    return this._name;
  }

  set name(s: string) {
    this._name = s;
    api.grok_View_Set_Name(this.dart, s);
  }

  get parentCall(): FuncCall | undefined { return toJs(api.grok_View_Get_ParentCall(this.dart)); }
  set parentCall(s: FuncCall | undefined) { api.grok_View_Set_ParentCall(this.dart, toDart(s)); }

  /** The view this one was opened from. While it is open, the ribbon shows it before this view's name as a link that
   * makes it current (a {@link TableView} only with {@link TableView.showParentCrumb}), and closing this view while it
   * is current makes the parent current. */
  get parentView(): ViewBase { return toJs(api.grok_View_Get_ParentView(this.dart)); }
  set parentView(s: ViewBase) { api.grok_View_Set_ParentView(this.dart, toDart(s)); }

  /** The view this one is currently surfacing, if it hosts another (such as a {@link MultiView}
   * tab). `grok.shell.t` resolves through it. */
  set innerView(v: ViewBase | null) { api.grok_View_Set_InnerView(this.dart, toDart(v)); }

  get description(): string { return ''; }
  set description(s: string) { }

  get entity(): object | null { return null; }
  set entity(_e: object | null) { }

  /** URL prefix of the view (an app's root, such as `/apps/Chem`); {@link path} is this prefix plus the
   * view's own relative path. */
  get basePath(): string { return api.grok_View_Get_BasePath(this.dart); }
  set basePath(s: string) { api.grok_View_Set_BasePath(this.dart, s); }

  /** Whether the view is saved with the project. Only views that can be reopened are saved: their type
   * restores them from {@link saveStateMap}, or they belong to an app. A new view is listed in the Save project
   * dialog but left out until the user includes it, unless {@link saveToProjectByDefault} is true; a view of a
   * saved project stays in it. */
  get saveToProject(): boolean { return api.grok_View_Get_SaveToProject(this.dart); }
  set saveToProject(x: boolean) { api.grok_View_Set_SaveToProject(this.dart, x); }

  /** Override to return true for a view type whose new views go into the project without the user including them. */
  get saveToProjectByDefault(): boolean { return false; }

  /** View toolbox.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/views/toolbox} */
  get toolbox(): HTMLElement { return api.grok_View_Get_Toolbox(this.dart); }
  set toolbox(x: HTMLElement) { api.grok_View_Set_Toolbox(this.dart, x); }

  /** View menu.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/views/ribbon} */
  get ribbonMenu(): Menu { return new Menu(api.grok_View_Get_RibbonMenu(this.dart)); }
  set ribbonMenu(menu: Menu) { api.grok_View_Set_RibbonMenu(this.dart, menu.dart); }

  /** Status bar panels to be shown on the bottom */
  get statusBarPanels(): HTMLDivElement[] { return api.grok_View_Get_StatusBarPanels(this.dart); }
  set statusBarPanels(panels: HTMLDivElement[]) { api.grok_View_Set_StatusBarPanels(this.dart, panels); }

  /** Override to name the changes that closing this view would lose, or null when there are none. A close the user
   * starts then asks first: CLOSE discards the changes, {@link UnsavedWork.saveLink} saves them and closes the view.
   * A close from code ({@link close}, `grok.shell.closeAll()`) never asks.
   * Sample: {@link https://public.datagrok.ai/js/samples/ui/views/unsaved-work} */
  get unsavedWork(): UnsavedWork | null { return null; }

  /** Whether the view is currently closing. */
  get closing(): boolean { return this._closing; }
  set closing(c: boolean) { this._closing = c; }

  /** Sets custom view panels on the ribbon.
   * @param clear - Clear all previous before setup
   * Sample: {@link https://public.datagrok.ai/js/samples/ui/views/ribbon}  */
  setRibbonPanels(panels: HTMLElement[][], clear: boolean = true): void {
    api.grok_View_SetRibbonPanels(this.dart, panels, clear);
  }

  getRibbonPanels(): HTMLElement[][] {
    return api.grok_View_GetRibbonPanels(this.dart);
  }

  /** @returns View icon. Override in subclasses. */
  getIcon(): HTMLElement | null { return null; }

  setIcon(icon: HTMLElement) {api.grok_View_SetIcon(this.dart, icon)};

  /** @returns Viewer state map. Override in subclasses. */
  saveStateMap(): object | null { return null; }

  /** Loads view state map. Override in subclasses. */
  loadStateMap(_stateMap: object): void { }

  /** View URI, relative to the view root */
  get path(): string { return api.grok_View_Get_Path(this.dart); }
  set path(s: string) { api.grok_View_Set_Path(this.dart, s); }

  /** Whether the view is pinned. Pinned views are not closed when a new view is opened. */
  get isPinned(): boolean { return api.grok_View_Get_IsPinned(this.dart); }
  set isPinned(value: boolean) { api.grok_View_Set_IsPinned(this.dart, value); }

  /** Pins the view. Pinned views are not closed when a new view is opened. */
  pin(): void { this.isPinned = true; }

  /** Handles URL path. Override in subclasses.
   *
   * [_urlPath] is the path WITHOUT the query string (see {@link acceptsPath});
   * the router has already updated the address bar, so read the parameters from
   * `window.location.search`.
   *
   * A handler may route elsewhere — set `grok.shell.v` to another view and the
   * router leaves it alone (it only falls back to this view when the handler
   * changed nothing). */
  handlePath(_urlPath: string): void { }

  /** Checks if URL path is acceptable. Override in subclasses.
   * [_urlPath] is the path WITHOUT the query string: a view claims a URL by its
   * path, and decides what the parameters mean in {@link handlePath}.
   * @returns "true" if path is acceptable, "false" otherwise. */
  acceptsPath(_urlPath: string): boolean { return false; }

  /**
   * Appends an item to this view. Use {@link appendAll} for appending multiple elements. */
  append(item: any): HTMLElement {
    return this.appendAll([ui.render(item)]);
  }

  /**
   * Appends multiple elements this view. Use {@link append} for appending a single element. */
  appendAll(items: HTMLElement[]): HTMLElement {
    return ui.appendAll(this.root, items.map(x => ui.render(x)));
  }

  /** Detaches this view. */
  detach(): void {
    this.subs.forEach((sub) => sub.unsubscribe());
  }

  /** Closes this view. */
  close(): void {
    this._closing = true;
    if (api.grok_View_Close(this.dart) === false)
      this._closing = false;
  }
}


/**
 * A view is typically docked in the main document area of the Grok platform.
 * See [TableView], [SketchView], etc
 */
export class View extends ViewBase {

  /** Contains auxiliary information */
  public temp: any;


  constructor(dart: any) {
    super(null, '', false);
    this.dart = dart;
    this.temp = new MapProxy(api.grok_Widget_Get_Temp(this.dart));
  }

  /** AI briefing of the underlying view (widget-level on the Dart side). For a JS-defined
   * view the Dart host forwards to the original {@link ViewBase} instance. */
  get aiDescription(): string | null {
    const f = (api as any).grok_Widget_Get_AIDescription;
    return f ? (f(this.dart) ?? null) : null;
  }

  set aiDescription(x: string | null) {
    const f = (api as any).grok_Widget_Set_AIDescription;
    if (f)
      f(this.dart, x);
  }

  /** The original JS {@link ViewBase} instance when this view hosts a JS-defined view
   * (e.g. a plugin app view), null for native Dart views. Lets callers reach the actual
   * view class (its methods, tools, state) from `grok.shell.v`. */
  get jsView(): ViewBase | null {
    const f = (api as any).grok_View_Get_JsView;
    return f ? (f(this.dart) ?? null) : null;
  }

  static fromDart(dart: any): View | TableView {
    let type = api.grok_View_Get_Type(dart);
    if (type === VIEW_TYPE.TABLE_VIEW)
      return new TableView(dart);
    else
      return new View(dart);
  }

  /** Creates a view for the specified object, if it is registered, or null otherwise. */
  static forObject(x: any): View | null {
    return api.grok_View_ForObject(toDart(x));
  }

  /** Creates and returns a view with the specified element inside. */
  static fromRoot(root: HTMLElement): View {
    let view = View.create();
    view.root.appendChild(root);
    return view;
  }

  /** Creates a new empty view. */
  static create(options?: string | {} | null): View {
    let v: View = api.grok_View == null ? new View(null) : toJs(api.grok_View());
    _options(v.root, 'ui-panel');
    _options(v.root, options);
    return v;
  }

  /** Creates one of the standard views based on the view type (such as 'functions').
   * Throws for a view type that is created asynchronously: use {@link createByTypeAsync}. */
  static createByType(viewType: ViewType | string, options?: any): View {
    return new View(api.grok_View_CreateByType(viewType, options));
  }

  /** Creates a view of any type, including one that is created asynchronously
   * (such as 'App', an application view, or a view a package registers). */
  static async createByTypeAsync(viewType: ViewType | string, options?: object): Promise<View> {
    return toJs(await api.grok_View_CreateByTypeAsync(viewType, options));
  }

  static fromViewAsync(getViewAsync: () => Promise<View>, ribbon: boolean = true) {
    return toJs(api.grok_View_FromViewAsync(getViewAsync, ribbon));
  }

  getProperties(): Property[] { return toJs(api.grok_PropMixin_GetProperties(this.dart)); }
  getFunctions(): Func[] { return toJs(api.grok_Widget_GetFunctions(this.dart)); }

  /** Returns the content (visual root) of this view. */
  get root(): HTMLElement {
    return api.grok_View_Get_Root(this.dart);
  }

  get type(): string {
    return api.grok_View_Get_Type(this.dart);
  }

  get id(): string {
    return api.grok_View_Get_Id(this.dart);
  }

  /** View description. Used in UI and AI. */
  get description(): string { return api.grok_View_Get_Description(this.dart); }
  set description(s: string) { api.grok_View_Set_Description(this.dart, s); }

  /** @returns View help URL. */
  get helpUrl(): string | null { return api.grok_View_Get_HelpUrl(this.dart); }
  set helpUrl(url: string | null) { api.grok_View_Set_HelpUrl(this.dart, url); }


  /**
   * Loads previously saved view layout. Only applicable to certain views, such as {@link TableView}.
   *  See also {@link saveLayout} */
  loadLayout(layout: ViewLayout, pickupColumnTags?: boolean): void {
    return api.grok_View_Load_Layout(this.dart, layout.dart, pickupColumnTags);
  }

  /**
   *  Saves view layout as a string. Only applicable to certain views, such as {@link TableView}.
   *  See also {@link loadLayout} */
  saveLayout(options?: { saveWithData?: boolean }): ViewLayout {
    return toJs(api.grok_View_Save_Layout(this.dart, options?.saveWithData ?? false));
  }

  /**
   *  Saves view as a ViewInfo. Only applicable to certain views, such as {@link TableView}. */
  getInfo(): ViewLayout {
    return toJs(api.grok_View_Get_Info(this.dart));
  }

  /** View name. It gets shown in the tab handle. */
  get name(): string {
    // @ts-ignore
    return api.grok_View_Get_Name == null ? this._name : api.grok_View_Get_Name(this.dart);
  }

  set name(s: string) {
    if (api.grok_View_Set_Name == null)
      // @ts-ignore
      this._name = s;
    else
      api.grok_View_Set_Name(this.dart, s);
  }

  _onAdded() {
    api.grok_View_OnAdded(this.dart);
  }

  // to be used in [createByType].
  static readonly APPS = 'apps';
  static readonly SETTINGS = 'settings';
  static readonly WELCOME = 'welcome';  // no any viewer like that
  static readonly SCRIPT = 'script'; // no any viewer like that
  static readonly SKETCH = 'sketch';
  static readonly FORUM = 'forum';
  static readonly PROJECTS = 'projects';
  static readonly NOTEBOOKS = 'notebooks';
  static readonly HELP = 'help';
  static readonly OPEN_TEXT = 'text';
  static readonly DATABASES = 'databases';
  static readonly WEB_SERVICES = 'webservices';
  static readonly VIEW_LAYOUTS = 'layouts';
  static readonly FUNCTIONS = 'functions';
  static readonly DATA_CONNECTIONS = 'connections';
  static readonly DATA_JOB_RUNS = 'jobs';
  static readonly FILES = 'files';
  static readonly DATA_QUERY_RUNS = 'queryruns'; // no any viewer like that
  static readonly EMAILS = 'emails';
  static readonly GROUPS = 'groups';
  static readonly MODELS = 'models';
  static readonly QUERIES = 'queries';
  static readonly SCRIPTS = 'scripts';
  static readonly USERS = 'users';
  static readonly PACKAGES = 'Plugins';
  static readonly PACKAGE_REPOSITORIES = 'repositories';
  static readonly JS_EDITOR = 'js';
  static readonly BROWSE = 'browse';
  static readonly DOCKERS = 'dockers';

  static readonly ALL_VIEW_TYPES = [View.APPS, View.SETTINGS, View.SKETCH,
    View.FORUM, View.PROJECTS, View.NOTEBOOKS, View.HELP, View.OPEN_TEXT, View.DATABASES,
    View.WEB_SERVICES, View.VIEW_LAYOUTS, View.FUNCTIONS, View.DATA_CONNECTIONS, View.DATA_JOB_RUNS,
    View.FILES, View.EMAILS, View.GROUPS, View.MODELS, View.QUERIES,
    View.SCRIPTS, View.USERS, View.PACKAGES, View.PACKAGE_REPOSITORIES, View.JS_EDITOR, View.DOCKERS];
}


/**
 * A {@link View} that is associated with a {@link DataFrame} and exposes
 * exploratory data analysis functionality. This view gets opened whenever
 * a new table is added to the workspace when a user drag-and-drops a CSV file,
 * or opens a table in any other way. */
export class TableView extends View {

  constructor(dart: any) {
    super(dart);
  }

  /** Creates a new table view, and adds it to the workspace if specified */
  static create(table: DataFrame, addToWorkspace: boolean = true): TableView {
    return toJs(api.grok_TableView(table.dart, addToWorkspace));
  }

  /** Associated table, if it exists (for TableView), or null. */
  get table(): DataFrame | null {
    return toJs(api.grok_View_Get_Table(this.dart));
  }

  set table(df: DataFrame | null) {
    toJs(api.grok_TableView_Set_DataFrame(this.dart, df ? df.dart : null));
  }

  /** Associated grid (spreadsheet). */
  get grid(): Grid { return toJs(api.grok_View_Get_Grid(this.dart)); }

  /** Returns existing, or creates a new filter group. */
  getFiltersGroup(options?: { createDefaultFilters?: boolean }): FilterGroup {
    return toJs(api.grok_TableView_GetFilters(this.dart, options?.createDefaultFilters ?? true));
  }

  get dataFrame(): DataFrame { return toJs(api.grok_View_Get_DataFrame(this.dart)); }
  set dataFrame(x: DataFrame) { api.grok_View_Set_DataFrame(this.dart, x.dart); }

  /** View toolbox that gets shown on the left, in the sidebar */
  get toolboxPage(): ToolboxPage {
    return new ToolboxPage(api.grok_View_Get_ToolboxPage(this.dart));
  }

  /** Adds a viewer of the specified type; a known {@link VIEWER} type returns that viewer's class
   * (see {@link Viewer.fromType}). The `histogram()`, `scatterPlot()`, ... shorthands are the typed forms. */
  addViewer<T extends ViewerType>(v: T, options?: any): ViewerClass<T>;
  addViewer(v: Viewer, options?: any): Viewer;
  addViewer(v: ViewerType | string | Viewer, options?: any): Viewer {
    if (typeof v === 'string')
      v = toJs(api.grok_View_AddViewerByName(this.dart, v)) as Viewer;
    else
      api.grok_View_AddViewer(this.dart, v.dart);
    if (options)
      v.setOptions(options);
    api.grok_TableView_ProcessNewViewer(this.dart, v.dart);
    return v;
  }

  /** Returns columns that are explicitly used as data columns in non-grid viewers
   * (falls back to grid columns when no custom viewers are present). */
  getViewerColumns(): Column[] { return (api.grok_TableView_GetViewerColumns(this.dart) as any[]).map((c) => toJs(c)); }

  /** Closes all viewers in this view, including minimized ones. */
  closeAllViewers(): void { api.grok_TableView_CloseAllViewers(this.dart); }

  /** Moves keyboard focus to the grid of this view. */
  focus(): void { api.grok_TableView_Focus(this.dart); }

  /** A dock node for this view.
   *  Use `grok.shell.dockManager` to manipulate it; {@link dockManager} is for controlling
   *  windows that reside inside this view. */
  get dockNode(): DockNode {
    return new DockNode(api.grok_View_Get_DockNode(this.dart));
  }

  /**
   * View's dock manager. Only defined for DockView descendants such as {@link TableView}, UsersView, etc. */
  get dockManager(): DockManager {
    return new DockManager(api.grok_View_Get_DockManager(this.dart));
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/histogram | histogram}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/histogram} */
  histogram(options?: Partial<IHistogramSettings>): HistogramViewer {
    return this.addViewer(VIEWER.HISTOGRAM, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/bar-chart | bar chart}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/bar-chart} */
  barChart(options?: Partial<IBarChartSettings>): BarChartViewer {
    return this.addViewer(VIEWER.BAR_CHART, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/box-plot | box plot}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/box-plot} */
  boxPlot(options?: Partial<IBoxPlotSettings>): BoxPlot {
    return this.addViewer(VIEWER.BOX_PLOT, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/calendar | calendar}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/calendar} */
  calendar(options?: Partial<ICalendarSettings>): CalendarViewer {
    return this.addViewer(VIEWER.CALENDAR, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/correlation-plot | correlation plot}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/corr-plot} */
  corrPlot(options?: Partial<ICorrelationPlotSettings>): CorrelationPlot {
    return this.addViewer(VIEWER.CORR_PLOT, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/density-plot | density plot}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/density-plot} */
  densityPlot(options?: Partial<IDensityPlotSettings>): DensityPlotViewer {
    return this.addViewer(VIEWER.DENSITY_PLOT, options);
  }

  /** Adds {@link https://datagrok.ai/help/visualize/viewers/filters | filters}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/filters} */
  filters(options?: Partial<IFiltersSettings>): FilterGroup {
    return this.addViewer(VIEWER.FILTERS, options);
  }

  /** Adds default {@link https://datagrok.ai/help/visualize/viewers/form | form}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/form} */
  form(options?: Partial<IFormSettings>): FormViewer {
    return this.addViewer(VIEWER.FORM, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/heat-map | heat map}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/heat-map} */
  heatMap(options?: Partial<IGridSettings>): Grid {
    return this.addViewer(VIEWER.HEAT_MAP, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/line-chart | line chart}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/line-chart}  */
  lineChart(options?: Partial<ILineChartSettings>): LineChartViewer {
    return this.addViewer(VIEWER.LINE_CHART, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/shape-map | shape map}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/shape-map}  */
  shapeMap(options?: Partial<IMapViewerSettings>): Viewer {
    return this.addViewer(VIEWER.SHAPE_MAP, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/markup | markup viewer}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/markup} */
  markup(options?: Partial<IMarkupViewerSettings>): Viewer {
    return this.addViewer(VIEWER.MARKUP, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/matrix-plot | matrix plot}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/matrix-plot} */
  matrixPlot(options?: Partial<IMatrixPlotSettings>): MatrixPlot {
    return this.addViewer(VIEWER.MATRIX_PLOT, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/network-diagram | network diagram}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/network-diagram} */
  networkDiagram(options?: Partial<INetworkDiagramSettings>): NetworkDiagramViewer {
    return this.addViewer(VIEWER.NETWORK_DIAGRAM, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/pc-plot | parallel coordinates plot}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/pc-plot} */
  pcPlot(options?: Partial<IPcPlotSettings>): PcPlot {
    return this.addViewer(VIEWER.PC_PLOT, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/pie-chart | pie chart}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/pie-chart} */
  pieChart(options?: Partial<IPieChartSettings>): PieChartViewer {
    return this.addViewer(VIEWER.PIE_CHART, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/scatter-plot | scatter plot}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/scatter-plot} */
  scatterPlot(options?: Partial<IScatterPlotSettings>): ScatterPlotViewer {
    return <ScatterPlotViewer>this.addViewer(VIEWER.SCATTER_PLOT, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/3d-scatter-plot | 3D scatter plot}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/scatter-plot-3d} */
  scatterPlot3d(options?: Partial<IScatterPlot3dSettings>): Viewer {
    return this.addViewer(VIEWER.SCATTER_PLOT_3D, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/statistics | statistics}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/statistics} */
  statistics(options?: Partial<IStatsViewerSettings>): Viewer {
    return this.addViewer(VIEWER.STATISTICS, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/tile-viewer | tile viewer}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/tile-viewer} */
  tileViewer(options?: Partial<ITileViewerSettings>): TileViewer {
    return this.addViewer(VIEWER.TILE_VIEWER, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/tree-map | tree map}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/tree-map} */
  treeMap(options?: Partial<ITreeMapSettings>): TreeMap {
    return this.addViewer(VIEWER.TREE_MAP, options);
  }

  /** Adds a {@link https://datagrok.ai/help/visualize/viewers/trellis-plot | trellis plot}.
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/trellis-plot} */
  trellisPlot(options?: Partial<ITrellisPlotSettings>): TrellisPlotViewer {
    return this.addViewer(VIEWER.TRELLIS_PLOT, options);
  }

  /** Resets view layout, leaving only grid visible. */
  resetLayout(): void {
    api.grok_View_ResetLayout(this.dart);
  }

  /** Detaches and closes the view. */
  detach(): void {
    api.grok_View_Detach(this.dart);
  }

  /** Detaches all viewers. */
  detachViewers(): void {
    api.grok_View_DetachViewers(this.dart);
  }

  /** Returns all viewers.
   * Resulting array is cloned, so cache the result and do not call repeatedly in inner loops. */
  get viewers(): Viewer[] {
    return api.grok_View_Get_Viewers(this.dart);
  }

  get syncCurrentObject(): boolean { return api.grok_TableView_Get_SyncCurrentObject(this.dart); }
  set syncCurrentObject(x: boolean) { api.grok_TableView_Set_SyncCurrentObject(this.dart, x); }

  /** Whether the ribbon shows {@link parentView} as a crumb before the table's name: "Parent › Table", the
   * parent a link as in {@link ui.breadcrumbs}, the table's name as the ribbon shows it, and a click on the parent
   * makes it current. Off by default, since a table opened from a view's tree inherits that view as its parent.
   * Takes effect at once, also on the current view.
   * @example
   * const home = grok.shell.newView('Home');
   * const tv = grok.shell.addTableView(grok.data.demo.demog());
   * tv.parentView = home;
   * tv.showParentCrumb = true;
   * @see {@link https://public.datagrok.ai/js/samples/ui/views/table-view-parent-crumb} */
  get showParentCrumb(): boolean { return api.grok_TableView_Get_ShowParentCrumb(this.dart); }
  set showParentCrumb(x: boolean) { api.grok_TableView_Set_ShowParentCrumb(this.dart, x); }

  /** Whether the ribbon shows the Save button, which saves the table's project (on by default). An app that
   * saves the data its own way turns it off; the rest of the ribbon, `getRibbonPanels()` /
   * `setRibbonPanels()` round-trips included, stays as it is.
   * @see {@link https://public.datagrok.ai/js/samples/ui/views/table-view-no-save} */
  get showSaveButton(): boolean { return api.grok_TableView_Get_ShowSaveButton(this.dart); }
  set showSaveButton(x: boolean) { api.grok_TableView_Set_ShowSaveButton(this.dart, x); }

  saveState(): string {
    return api.grok_TableView_SaveState(this.dart);
  }

  loadState(x: string, options?: IViewStateApplicationOptions): void {
    api.grok_TableView_LoadState(this.dart, x, options?.pickupColumnTags);
  }

  /** Re-runs the table creation script (for dynamic data), and executes post-processing if `enrich` is true. */
  reloadData(options?: {enrich?: boolean}): Promise<void> {
    return api.grok_TableView_ReloadData(this.dart, options?.enrich ?? true);
  }
}


export interface IViewStateApplicationOptions {
  pickupColumnTags?: boolean;
}


/** Script view */
export class ScriptView extends View {

  constructor(dart: any) {
    super(dart);
  }

  static create(script: Script): ScriptView {
    return new ScriptView(api.grok_ScriptView(script.dart));
  }

  public get code(): string {
    return api.grok_ScriptView_Get_Code(this.dart);
  }
  public set code(s: string) {
    api.grok_ScriptView_Set_Code(this.dart, s);
  }

  public get tabs(): TabControl {
    return new TabControl(api.grok_ScriptView_Get_TabControl(this.dart));
  }
}

export class DataQueryView extends View {
  constructor(dart: any) {
    super(dart);
  }

  static create(query: DataQuery): DataQueryView {
    return new DataQueryView(api.grok_DataQueryView(query.dart));
  }

  public get tabs(): TabControl {
    return new TabControl(api.grok_DataQueryView_Get_TabControl(this.dart));
  }
}

export class DockView extends View {
  constructor(dart: any) {
    super(dart);
  }

  initDock(): string {
    return api.grok_DockView_InitDock(this.dart);
  }

  _handleResize(): string {
    return api.grok_DockView_HandleResize(this.dart);
  }
}


export class BrowsePanel extends DartWidget {
  constructor(dart: any) {
    super(dart);
  }

  get localTree(): TreeViewGroup { return api.grok_BrowsePanel_Get_LocalTree(this.dart); }
  get mainTree(): TreeViewGroup { return api.grok_BrowsePanel_Get_MainTree(this.dart); }
  bindItemTooltip(content: string | Element | (() => string | Element), el: Element): void { api.grok_BrowsePanel_BindItemTooltip(this.dart, content, el); }
  /** Expands the groups along a slash-separated path of node texts (`Platform/Domains/northwind`) and selects the node at its end; a path the tree does not hold is ignored. */
  async expandPath(path: string): Promise<void> { await api.grok_BrowsePanel_ExpandPath(this.dart, path); }
}

/** Represents a virtual view, where visual elements are created only when user
 * scrolls them into view. */
export class VirtualView {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  static create(verticalScroll: boolean = true, maxCols: number = 100): VirtualView {
    return new VirtualView(api.grok_VirtualItemView(verticalScroll, maxCols));
  }

  /** Visual root. */
  get root(): HTMLElement {
    return api.grok_VirtualItemView_Get_Root(this.dart);
  }

  /** Sets the number of elements, and a function that renders i-th element. */
  setData(length: number, renderer: (index: number) => HTMLElement): void {
    api.grok_VirtualItemView_SetData(this.dart, length, renderer);
  }

  /** Refreshes i-th element without refreshing the whole view */
  refreshItem(i: number): void {
    api.grok_VirtualItemView_RefreshItem(this.dart, i);
  }
}
