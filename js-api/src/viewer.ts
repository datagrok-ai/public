/** A viewer that is typically docked inside a [TableView]. */
import {FILTER_TYPE, TYPE, VIEWER, ViewerPropertyType, ViewerType, Callback} from "./const";
import {BitSet, Column, DataFrame} from "./dataframe.js";
import {Func, Property, IProperty} from "./entities";
import {IRectBounds, Menu, ObjectPropertyBag, Widget, Filter, TypedEventArgs, RangeSlider} from "./widgets";
import {_toJson} from "./utils_convert";
import {MapProxy} from "./proxies";
import {toJs, toDart} from "./wrappers";
import {__obs, EventData, EventType, StreamSubscription} from "./events";
import * as rxjs from "rxjs";
import {Subscription} from 'rxjs';
import {filter, map} from 'rxjs/operators';
// Must stay type-only: grid.ts has `FormViewer extends Viewer`, so a runtime import closes a
// cycle and leaves Viewer in the TDZ whenever the bundler emits grid first. Use DG.* below.
import type {FormViewer, Grid, Point, Rect} from "./grid";
import {FormulaLinesHelper, AnnotationRegionsHelper} from "./helpers";
import * as interfaces from "./interfaces/d4";
import dayjs from "dayjs";
import {TableView, View} from "./views/view";
import {ViewerEvent} from './api/d4.api.g';
import {signal, dfBindings} from './u2core/index.js';
import type {Signal, DataFrameLike, BindProp, BindSource, ObservableLike, PropertyChange} from './u2core/index.js';

declare let DG: any;
declare let ui: any;
let api = (typeof window !== 'undefined' ? window : global.window) as any;

/** The platform ignores a non-finite viewport, which its own pan and zoom produce over a collapsed view box; a caller
 * passing one is told. */
function requireFiniteViewport(values: number[]): void {
  if (!values.every(Number.isFinite))
    throw new Error(`Viewport can't be infinite: (${values.join(', ')})`);
}

function setCanvasViewport(dart: any, viewport: Rect): void {
  requireFiniteViewport([viewport.x, viewport.y, viewport.width, viewport.height]);
  api.grok_CanvasViewportViewer_SetViewport(dart, viewport.x, viewport.y, viewport.width, viewport.height);
}

/** The walkable `table` step every viewer answers first: the DataFrame binding surface over
 * the viewer's frame, repointing with it. */
const TABLE_STEP: BindProp = Object.freeze({name: 'table', type: 'dataframe', walkable: true});


/**
 * Provides metadata about the widget (such as name, description, available events and properties)
 * without having to instantiate it.
 * Used for command palettes, AI, etc
 * */
export class WidgetDescriptor {
  dart: any;
  _props?: Property[];

  /** Creates a widget descriptors from the Dart instance. Do not call directly. */
  constructor(dart: any) {
    this.dart = dart;
  }

  /** Returns all registered widget descriptors. */
  static getDescriptors(): WidgetDescriptor[] { return api.grok_WidgetDescriptor_GetDescriptors(); }

  /** Returns the descriptor with the specified name. */
  static getByName(name: string): WidgetDescriptor | null { return api.grok_WidgetDescriptor_GetByName(name); }

  /** Widget name. Save as {@link Viewer.type} */
  get name(): string { return api.grok_WidgetDescriptor_Get_Name(this.dart); }

  /** Widget synonyms (mostly used for AI) */
  get synonyms(): string[] { return api.grok_WidgetDescriptor_Get_Synonyms(this.dart); }

  /** Widget description */
  get description(): string { return api.grok_WidgetDescriptor_Get_Description(this.dart); }

  /** Widget properties */
  get properties(): Property[] { return this._props ??= api.grok_WidgetDescriptor_Get_Properties(this.dart); }

  /** Events fired by this widget. */
  get events(): EventType[] { return (api.grok_WidgetDescriptor_Get_Events(this.dart) as any[]).map((e) => new EventType(e)); }

  /** Creates an icon for that widget. */
  createIcon(): Element { return api.grok_WidgetDescriptor_CreateIcon(this.dart); }
}


/**
 * Represents a {@link https://datagrok.ai/help/visualize/viewers | viewer}.
 * See also {@link https://datagrok.ai/help/develop/how-to/manipulate-viewers}
 *
 * @see Use Viewer to control the viewers. To develop a custom viewer, {@link JsViewer}.
 *
 * @example
 * const view = grok.shell.addTableView(grok.data.demo.demog());
 * view.addViewer(DG.Viewer.scatterPlot(view.dataFrame, {x: 'height', y: 'weight', size: 'age', color: 'race'}));
 **/
/** Viewer settings as {@link Viewer.setOptions} and {@link Viewer.getOptions} see them: the keys of the settings
 * interface (with their docs) for completion, any value, plus any legacy or package-specific key. */
export type ViewerOptions<TSettings> = {[K in keyof TSettings]?: any} & {[key: string]: any};

type ViewerClassByType = {
  [VIEWER.HISTOGRAM]: HistogramViewer;
  [VIEWER.BAR_CHART]: BarChartViewer;
  [VIEWER.BOX_PLOT]: BoxPlot;
  [VIEWER.CALENDAR]: CalendarViewer;
  [VIEWER.CORR_PLOT]: CorrelationPlot;
  [VIEWER.DENSITY_PLOT]: DensityPlotViewer;
  [VIEWER.FILTERS]: FilterGroup;
  [VIEWER.FORM]: FormViewer;
  [VIEWER.GRID]: Grid;
  [VIEWER.HEAT_MAP]: Grid;
  [VIEWER.LINE_CHART]: LineChartViewer;
  [VIEWER.MATRIX_PLOT]: MatrixPlot;
  [VIEWER.NETWORK_DIAGRAM]: NetworkDiagramViewer;
  [VIEWER.PC_PLOT]: PcPlot;
  [VIEWER.PIE_CHART]: PieChartViewer;
  [VIEWER.SCATTER_PLOT]: ScatterPlotViewer;
  [VIEWER.TILE_VIEWER]: TileViewer;
  [VIEWER.TREE_MAP]: TreeMap;
  [VIEWER.TRELLIS_PLOT]: TrellisPlotViewer;
  [VIEWER.PIVOT_TABLE]: PivotViewer;
  [VIEWER.CONFUSION_MATRIX]: ConfusionMatrix;
  [VIEWER.ROC_CURVE]: RocCurve;
};

/** Viewer class by {@link VIEWER} type (keyed by the type string, so `VIEWER.SCATTER_PLOT` and
 * `'Scatter plot'` both resolve), as the platform instantiates them. */
export type ViewerClasses = {[K in keyof ViewerClassByType as `${K}`]: ViewerClassByType[K]};

/** The class {@link Viewer.fromType} returns for a viewer type: the mapped class for a single known
 * type, {@link Viewer} for anything else (a runtime string, a union, a plugin viewer). */
export type ViewerClass<T extends ViewerType> = [T] extends [keyof ViewerClasses] ? ViewerClasses[T] : Viewer;

export class Viewer<TSettings = any> extends Widget<TSettings> {

  /** Viewer tags: a string map persisted with the layout. */
  public tags: any;
  private _meta: ViewerMetaHelper | undefined;


  constructor(dart: any, root?: HTMLElement) {
    super(root ?? api.grok_Viewer_Root(dart));
    this.initDartObject(dart);
  }
  // only for JsViewer
  private _filter: BitSet | null = null;
  /** combined filter of the viewer */
  get filter(): BitSet {
    return this._filter ?? (this.dart ? toJs(api.grok_Viewer_Get_Filter(this.dart)) : BitSet.create(0));
  }
  set filter(f: BitSet) {
    this._filter = f;
  }
  /** Descriptor of this widget. */
  get descriptor(): WidgetDescriptor { return api.grok_Viewer_Get_Descriptor(this.dart); }

  /** Functions applicable to the underlying Dart viewer. */
  getFunctions(): Func[] { return this.dart ? toJs(api.grok_Widget_GetFunctions(this.dart)) : super.getFunctions(); }

  /** AI briefing of the underlying Dart viewer. */
  get aiDescription(): string | null {
    const f = (api as any).grok_Widget_Get_AIDescription;
    return this.dart && f ? (f(this.dart) ?? null) : super.aiDescription;
  }

  set aiDescription(x: string | null) {
    const f = (api as any).grok_Widget_Set_AIDescription;
    if (this.dart && f)
      f(this.dart, x);
    else
      super.aiDescription = x;
  }

  /** All data events of this viewer (selection, row click, tooltip); filter by `e.type`. */
  get onDataEvent(): rxjs.Observable<ViewerEvent> { return this.onEvent('d4-data-event'); }
  /** Fires when the viewer shows a data tooltip. */
  get onTooltipCreated(): rxjs.Observable<ViewerEvent> { return this.onEvent('d4-data-event').pipe(filter((e) => e.type == 'd4-tooltip')); }
  /** Fires when the user selects data in the viewer. */
  get onDataSelected(): rxjs.Observable<ViewerEvent> { return this.onEvent('d4-data-event').pipe(filter((e) => e.type == 'd4-select')); }
  /** current row clicked */
  get onDataRowClicked(): rxjs.Observable<ViewerEvent> { return this.onEvent('d4-data-event').pipe(filter((e) => e.type == 'd4-row-click')); }
  /** Fires after any viewer property changes; `args.property` is the property. */
  get onPropertyValueChanged(): rxjs.Observable<EventData<Property>> { return this.onEvent('d4-property-value-changed'); }

  /** Fires when the viewer's underlying DataFrame is replaced (table attached). */
  get onDataFrameChanged(): rxjs.Observable<any> { return this.onEvent('d4-data-frame-changed'); }
  /** Fires when the viewer is resized. */
  get onResized(): rxjs.Observable<null> { return this.onEvent('d4-viewer-resized'); }
  /** Fires after the viewer completes a layout pass. */
  get onAfterLayout(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-after-layout'); }
  /** Fires before rendering of the main canvas. */
  get onBeforeDrawScene(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-before-draw-scene'); }
  /** Fires after rendering of the main canvas. */
  get onAfterDrawScene(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-after-draw-scene'); }
  /** Fires before rendering of the overlay canvas (interactive layer). */
  get onBeforeDrawOverlay(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-before-draw-overlay'); }
  /** Fires after rendering of the overlay canvas (interactive layer). */
  get onAfterDrawOverlay(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-after-draw-overlay'); }
  /** Fires after the viewer is rendered. */
  get onViewerRendered(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-viewer-rendered'); }

  initDartObject(dart: any) {
    this.dart = dart;

    if (dart != null) {

      // @ts-ignore
      this.props = new ObjectPropertyBag(this, api.grok_Viewer_Get_Look(this.dart));
      this.tags = new MapProxy(api.grok_Viewer_Get_Tags(this.dart), 'tags', 'string');
    }
  }

  /** Creates a new viewer of the specified type. A known {@link VIEWER} type (enum member or its literal)
   * returns that viewer's class; a type only known at runtime returns {@link Viewer}.
   * Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/create-viewers-dynamically} */
  static fromType<T extends ViewerType>(viewerType: T, table: DataFrame, options: object | null = null): ViewerClass<T> {
    return toJs(api.grok_Viewer_FromType(viewerType, table.dart, _toJson(options)));
  }

  /** Gets all available viewer types
   * Core means the viewer is already loaded and all methods and properties are available synchronously.
   * */
  static getViewerTypes(options?: {core?: boolean}): ViewerType[] {
    if (options?.core)
      return Viewer.CORE_VIEWER_TYPES;
    return api.grok_Viewer_GetViewerTypes();
  }

  /**
   *  Sets viewer options. See also {@link getOptions}
   *  Sample: {@link https://public.datagrok.ai/js/samples/ui/viewers/types/scatter-plot} */
  setOptions(map: ViewerOptions<TSettings> & {type?: ViewerType}): void {
    api.grok_Viewer_Options(this.dart, JSON.stringify(map));
  }

  /**
   * Gets the serialized viewer options. [includeDefaults] flag specifies whether the
   * properties with the default values should be returned. Not including default
   * properties makes it more clean and efficient for serialization purposes.
   *
   * See also {@link setOptions}
   *  Sample: https://public.datagrok.ai/js/samples/ui/viewers/types/scatter-plot */
  getOptions(includeDefaults: boolean = false): {id: string, type: ViewerType, look: ViewerOptions<TSettings>} {
    return JSON.parse(api.grok_Viewer_Serialize(this.dart, includeDefaults));
  }

  /**
   * Sets the opacity (0..100) of the markers: the alpha channel of the viewer's marker colors
   * (scatter plot: filtered, selected, filtered out, missing value and whisker colors; line chart: `markerColor`).
   * The box plot and the 3D scatter plot set their own `markerOpacity`; other viewers have no markers.
   * To set the alpha of any other color, use `DG.Color.setAlpha`.
   *  Sample: https://public.datagrok.ai/js/samples/ui/viewers/types/scatter-plot */
  setMarkerOpacity(opacity: number): void {
    api.grok_Viewer_SetMarkerOpacity(this.dart, opacity);
  }

  /** Viewer internals exposed for diagnostics and tests (canvas, overlay, and more), keyed by name. */
  getInfo(): { [index: string]: any } {
    return api.grok_Viewer_GetInfo(this.dart);
  }

  /** All properties of this viewer, including the data-bound ones. */
  getProperties(): Property[] {
    return api.grok_Viewer_Get_Properties(this.dart);
  }

  /** A viewer's property lives on its look, which the `props` bag is over. Read per call:
   * a viewer's look is settable. */
  get propertyTarget(): unknown { return api.grok_Viewer_Get_Look(this.dart); }

  protected propertyChanges(): ObservableLike<PropertyChange> {
    return {
      subscribe: (next: (x: PropertyChange) => void) => {
        const subscription = this.onPropertyValueChanged.subscribe((e: unknown) =>
          next((e as {args?: {property?: {name?: string}}})?.args?.property?.name ?? null));
        return {unsubscribe: () => subscription.unsubscribe()};
      },
    };
  }

  protected _wireLifecycle(): void {
    if (this instanceof JsViewer)
      this._wireJsLifecycle();
    else
      this._wireDartLifecycle();
  }

  bindStep(name: string): Signal<unknown> | BindSource | null {
    if (name !== 'table')
      return super.bindStep(name);
    const u2 = this._u2;
    if (u2.table === undefined) {
      const frame = signal(this._frameOf());
      const subscription = this.onDataFrameChanged.subscribe(() => frame.value = this._frameOf());
      this.scope.own(() => subscription.unsubscribe());
      u2.table = dfBindings(frame, this.scope);
    }
    return u2.table as BindSource;
  }

  bindProps(): BindProp[] {
    return [TABLE_STEP, ...super.bindProps()];
  }

  private _frameOf(): DataFrameLike | undefined {
    return (this.dataFrame ?? undefined) as unknown as DataFrameLike | undefined;
  }

  /** Closes and detaches the viewer. */
  close(): void {
    api.grok_Viewer_Close(this.dart);
  }

  /** Visual root. */
  get root(): HTMLElement {
    return api.grok_Viewer_Root(this.dart);
  }

  /** Formula lines and annotation regions of this viewer. */
  get meta(): ViewerMetaHelper {
    if (this._meta == undefined)
      this._meta = new ViewerMetaHelper(this);
    return this._meta;
  }

  /** Returns viewer type (see VIEWER constants) */
  get type(): ViewerType {
    return api.grok_Viewer_Get_Type(this.dart);
  }

  /** The DataFrame this viewer is attached to. Same as {@link dataFrame}. */
  get table(): DataFrame {
    return toJs(api.grok_Viewer_Get_DataFrame(this.dart));
  }

  /** Returns a view this viewer is associated with, or null */
  get view(): View | null {
    return toJs(api.grok_Viewer_Get_View(this.dart));
  }

  /** Returns a view this viewer is associated with, or null */
  get tableView(): TableView | null {
    return toJs(api.grok_Viewer_Get_View(this.dart));
  }


  get dataFrame(): DataFrame { return toJs(api.grok_Viewer_Get_DataFrame(this.dart)); }
  set dataFrame(t: DataFrame) { api.grok_Viewer_Set_DataFrame(this.dart, t == null ? null : t.dart); }

  /** Help URL */
  get helpUrl(): string { return api.grok_Viewer_Get_HelpUrl(this.dart); }
  set helpUrl(s: string) { api.grok_Viewer_Set_HelpUrl(this.dart, s); }

  /** Repaints as soon as the current task completes instead of on the next animation frame or
   * after the render delay; property sets within one task still coalesce into one repaint.
   * For automated tests: a property set is painted once the test yields one macrotask. */
  get immediateRendering(): boolean { return api.grok_Viewer_Get_ImmediateRendering(this.dart); }
  set immediateRendering(x: boolean) { api.grok_Viewer_Set_ImmediateRendering(this.dart, x); }

  /** True while a change is on its way to the canvas: a debounced refresh is armed, or a repaint
   * is requested and not yet done. A test waits on this instead of a timeout. */
  get isRenderPending(): boolean { return api.grok_Viewer_Get_IsRenderPending(this.dart); }

  /** Creates a {@link Grid} for the table. */
  static grid(t: DataFrame, options?: Partial<interfaces.IGridSettings>): Grid {
    return new DG.Grid(api.grok_Viewer_Grid(t.dart, _toJson(options)));
  }

  /** Creates a histogram. */
  static histogram(t: DataFrame, options?: Partial<interfaces.IHistogramSettings>): HistogramViewer {
    return new HistogramViewer(api.grok_Viewer_Histogram(t.dart, _toJson(options)));
  }

  /** Creates a bar chart. */
  static barChart(t: DataFrame, options?: Partial<interfaces.IBarChartSettings>): BarChartViewer {
    return <BarChartViewer>Viewer.fromType(VIEWER.BAR_CHART, t, options);
  }

  /** Creates a confusion matrix. */
  static confusionMatrix(t: DataFrame, options?: Partial<interfaces.IConfusionMatrixSettings>): ConfusionMatrix {
    return <ConfusionMatrix>Viewer.fromType(VIEWER.CONFUSION_MATRIX, t, options);
  }

  /** Creates a ROC curve. */
  static rocCurve(t: DataFrame, options?: Partial<interfaces.IRocCurveSettings>): RocCurve {
    return <RocCurve>Viewer.fromType(VIEWER.ROC_CURVE, t, options);
  }

  /** Creates a heat map (a {@link Grid} in heat-map mode). */
  static heatMap(t: DataFrame, options?: Partial<interfaces.IGridSettings>): Grid {
    return new DG.Grid(Viewer.fromType(VIEWER.HEAT_MAP, t, options).dart);
  }

  /** Creates a box plot. */
  static boxPlot(t: DataFrame, options?: Partial<interfaces.IBoxPlotSettings>): BoxPlot {
    return new BoxPlot(api.grok_Viewer_BoxPlot(t.dart, _toJson(options)));
  }

  /** Creates a filter panel. */
  static filters(t: DataFrame, options?: Partial<interfaces.IFiltersSettings>): Viewer<interfaces.IFiltersSettings> {
    return new Viewer(api.grok_Viewer_Filters(t.dart, _toJson(options)));
  }

  /** Creates a scatter plot. */
  static scatterPlot(t: DataFrame, options?: Partial<interfaces.IScatterPlotSettings>): ScatterPlotViewer {
    return new ScatterPlotViewer(api.grok_Viewer_ScatterPlot(t.dart, _toJson(options)));
  }

  /** Creates a line chart. */
  static lineChart(t: DataFrame, options?: Partial<interfaces.ILineChartSettings>): LineChartViewer {
    return new LineChartViewer(api.grok_Viewer_LineChart(t.dart, _toJson(options)));
  }

  /** Creates a network diagram. */
  static network(t: DataFrame, options?: Partial<interfaces.INetworkDiagramSettings>): NetworkDiagramViewer {
    return new NetworkDiagramViewer((Viewer.fromType(VIEWER.NETWORK_DIAGRAM, t, options) as Viewer).dart);
  }

  /** Creates a calendar. */
  static calendar(t: DataFrame, options?: Partial<interfaces.ICalendarSettings>): CalendarViewer {
    return new CalendarViewer(api.grok_Viewer_Calendar(t.dart, _toJson(options)));
  }

  /** Creates a correlation plot. */
  static correlationPlot(t: DataFrame, options?: Partial<interfaces.ICorrelationPlotSettings>): CorrelationPlot {
    return <CorrelationPlot>Viewer.fromType(VIEWER.CORR_PLOT, t, options);
  }

  /** Creates a density plot. */
  static densityPlot(t: DataFrame, options?: Partial<interfaces.IDensityPlotSettings>): DensityPlotViewer {
    return <DensityPlotViewer>Viewer.fromType(VIEWER.DENSITY_PLOT, t, options);
  }

  /** Creates a form viewer. */
  static form(t: DataFrame, options?: Partial<interfaces.IFormSettings>): FormViewer {
    return new DG.FormViewer(api.grok_Viewer_Form(t.dart, _toJson(options)));
  }

  /** Creates a markup viewer. */
  static markup(t: DataFrame, options?: Partial<interfaces.IMarkupViewerSettings>): Viewer<interfaces.IMarkupViewerSettings> {
    return <Viewer>Viewer.fromType(VIEWER.MARKUP, t, options);
  }

  /** Creates a matrix plot. */
  static matrixPlot(t: DataFrame, options?: Partial<interfaces.IMatrixPlotSettings>): MatrixPlot {
    return <MatrixPlot>Viewer.fromType(VIEWER.MATRIX_PLOT, t, options);
  }

  /** Creates a parallel-coordinates plot. */
  static pcPlot(t: DataFrame, options?: Partial<interfaces.IPcPlotSettings>): PcPlot {
    return <PcPlot>Viewer.fromType(VIEWER.PC_PLOT, t, options);
  }

  /** Creates a pie chart. */
  static pieChart(t: DataFrame, options?: Partial<interfaces.IPieChartSettings>): PieChartViewer {
    return <PieChartViewer>Viewer.fromType(VIEWER.PIE_CHART, t, options);
  }

  /** Creates a 3D scatter plot. */
  static scatterPlot3d(t: DataFrame, options?: Partial<interfaces.IScatterPlot3dSettings>): Viewer<interfaces.IScatterPlot3dSettings> {
    return <Viewer>Viewer.fromType(VIEWER.SCATTER_PLOT_3D, t, options);
  }

  /** Creates a statistics viewer. */
  static statistics(t: DataFrame, options?: Partial<interfaces.IStatsViewerSettings>): Viewer<interfaces.IStatsViewerSettings> {
    return <Viewer>Viewer.fromType(VIEWER.STATISTICS, t, options);
  }

  /** Creates a tile viewer. */
  static tile(t: DataFrame, options?: Partial<interfaces.ITileViewerSettings>): TileViewer {
    return <TileViewer>Viewer.fromType(VIEWER.TILE_VIEWER, t, options);
  }

  /** Creates a tree map. */
  static treeMap(t: DataFrame, options?: Partial<interfaces.ITreeMapSettings>): TreeMap {
    return <TreeMap>Viewer.fromType(VIEWER.TREE_MAP, t, options);
  }

  /** Creates a trellis plot. */
  static trellisPlot(t: DataFrame, options?: Partial<interfaces.ITrellisPlotSettings>): TrellisPlotViewer {
    return <TrellisPlotViewer>Viewer.fromType(VIEWER.TRELLIS_PLOT, t, options);
  }

  /** Creates a pivot table. */
  static pivotTable(t: DataFrame, options?: Partial<interfaces.IPivotViewerSettings>): PivotViewer {
    return <PivotViewer>Viewer.fromType(VIEWER.PIVOT_TABLE, t, options);
  }

  /** Fires when the viewer builds its context menu; add items to the emitted {@link Menu}. */
  get onContextMenu(): rxjs.Observable<Menu> {
    return this.onEvent('d4-context-menu').pipe(map(x => x.args.menu));
  }

  /** Observes platform events with the specified eventId. */
  onEvent(eventId: string | null = null): rxjs.Observable<any> {
    if (eventId !== null)
      return __obs(eventId, this.dart);

    let dartStream = api.grok_Viewer_Get_EventBus_Events(this.dart);
    return rxjs.fromEventPattern(
      function (handler) {
        return api.grok_Stream_Listen(dartStream, function (x: any) {
          handler(new TypedEventArgs(x));
        });
      },
      function (handler, dart) {
        new StreamSubscription(dart).cancel();
      }
    );
  }

  /** Switches the viewer to the compact look used inside a trellis plot. */
  toCompactLook() {
    api.grok_Viewer_To_Trellis_Look(this.dart);
  }

  /** Low-level stream of property changes on the Dart side; prefer {@link onPropertyValueChanged}. */
  get onDartPropertyChanged(): rxjs.Observable<null> {
    let dartStream = api.grok_Viewer_Get_PropertyChanged_Events(this.dart);
    return rxjs.fromEventPattern(
      function (handler) {
        return api.grok_Stream_Listen(dartStream, function (x: any) {
          handler(new TypedEventArgs(x));
        });
      },
      function (handler, dart) {
        new StreamSubscription(dart).cancel();
      }
    );
  }

  /** Occurs when viewer is detached. */
  get onDetached(): rxjs.Observable<any> { return api.grok_Viewer_OnDetached(this.dart); }

  /** Copies all settings (the look) from [other] into this viewer. */
  copyViewersLook(other: Viewer) {
    api.grok_Viewer_Copy_Viewers_Look(this.dart, other.dart);
  }

  /** Closes and detaches the viewer; same as {@link close}. */
  removeFromView() {
    return toJs(api.grok_Viewer_Remove_From_View(this.dart));
  }

  /** Returns null when a viewer of [viewerType] can show [dataFrame], or the reason it cannot. */
  static canVisualize(viewerType: string, dataFrame: DataFrame): string | null {
    return api.grok_Viewer_CanVisualize(viewerType, dataFrame.dart);
  }

  /** Viewer types that ship with the platform and are available synchronously. */
  static CORE_VIEWER_TYPES: string[] = [
    VIEWER.HISTOGRAM, VIEWER.BAR_CHART, VIEWER.BOX_PLOT, VIEWER.CALENDAR,
    VIEWER.CORR_PLOT, VIEWER.DENSITY_PLOT, VIEWER.FILTERS, VIEWER.FORM,
    VIEWER.GRID, VIEWER.GOOGLE_MAP, VIEWER.HEAT_MAP,
    VIEWER.LINE_CHART, VIEWER.SHAPE_MAP, VIEWER.MARKUP, VIEWER.MATRIX_PLOT,
    VIEWER.NETWORK_DIAGRAM, VIEWER.PC_PLOT, VIEWER.PIE_CHART, VIEWER.SCATTER_PLOT,
    VIEWER.SCATTER_PLOT_3D, VIEWER.STATISTICS, VIEWER.TILE_VIEWER, VIEWER.TREE_MAP,
    VIEWER.TRELLIS_PLOT, VIEWER.WORD_CLOUD,
    VIEWER.PIVOT_TABLE
  ];
}


/** The part of a trellis cell a {@link TrellisCellPainter} found under the pointer: a marker, a bin, a slice. */
export interface TrellisCellHit {
  /** Tells the part from the other parts of the cell. */
  part: number;
  /** Whether the row (its index in the table) is in the part; every row of the cell when omitted. A click on the part
   * selects these rows, and the tooltip counts them. */
  has?: (row: number) => boolean;
  /** Lines the tooltip adds under the cell's categories, by name. */
  info?: {[name: string]: string};
}


/** A cell of a trellis plot that a {@link TrellisCellPainter} paints. */
export interface TrellisCell {
  /** Where the cell is, in the canvas's css pixels. */
  rect: Rect;
  /** The indexes of the cell's rows in the table, shown or not. */
  rows: Int32Array;
  /** The rows the trellis shows. */
  shown: BitSet;
  /** The selected rows. */
  selected: BitSet;
}


/** Paints the cells of a trellis plot of a {@link JsViewer} right on the trellis's canvas, when the trellis shows
 * more cells, or smaller ones, than inner viewers fit (see {@link JsViewer.createTrellisCellPainter}). One painter
 * paints every cell of a frame. Points are in the canvas's css pixels, as {@link TrellisCell.rect} is.
 * @see {@link https://public.datagrok.ai/js/samples/ui/viewers/trellis-cell-painter} */
export interface TrellisCellPainter {
  /** Called before the cells are painted, with the shown rows of the cells in view, so the cells can share one scale. */
  prepare(df: DataFrame, shown: BitSet): void;

  /** Paints the `cell`. */
  paint(g: CanvasRenderingContext2D, cell: TrellisCell): void;

  /** Returns the part of the `cell`, as {@link paint} drew it, under `p`; `null` over none. */
  hitTest?(cell: TrellisCell, p: Point): TrellisCellHit | null;

  /** Marks `hit`, the part of the `cell` under the pointer, on the trellis's overlay canvas `g`. */
  paintHit?(g: CanvasRenderingContext2D, cell: TrellisCell, hit: TrellisCellHit): void;
}


/** Subclass JsViewer to implement a DataFrame-bound Datagrok viewer in JavaScript.
 *  See an example on github: {@link https://github.com/datagrok-ai/labs/tree/master/packages/Leaflet}
 *  */
export class JsViewer extends Viewer {
  public dart: any;

  subs: Subscription[];
  obs: rxjs.Observable<any>[];
  props: ObjectPropertyBag;
  rowSource: string | undefined;
  formulaFilter: string | undefined;


  constructor() {
    let _root = ui.box();
    super(null, _root);

    this.dart = api.grok_Viewer_FromJsViewer(this);
    this.initDartObject(this.dart);
    this._root = _root;


    this.subs = [];  // stream subscriptions - will be canceled when the viewer is detached

    this.obs = [];


    this.props = new ObjectPropertyBag(this);
  }

  addRowSourceAndFormula() {
    this.rowSource = this.string('rowSource', 'Filtered',
        { choices: ['All', 'Filtered', 'Selected', 'SelectedOrCurrent', 'FilteredSelected', 'MouseOverGroup', 'CurrentRow', 'MouseOverRow']});
    this.formulaFilter = this.string('filter', '', {fieldName: 'formulaFilter', category: 'Data'});
  }

  onFrameAttached(dataFrame: DataFrame): void {
    this.onTableAttached();
  }

  sourceRowsChanged(): void {
    this.filter = toJs(api.grok_Viewer_Get_Filter(this.dart));
    this.onSourceRowsChanged();
  }

  onSourceRowsChanged(): void {}

  get root(): HTMLElement { return this._root; }
  set root(r: HTMLElement) { this._root = r; }

  get propertyTarget(): unknown { return this; }

  protected propertyChanges(): ObservableLike<PropertyChange> {
    return this._ownPropertyChanges();
  }

  /** Gets called when a table is attached to the viewer. */
  onTableAttached(): void { }

  /** Gets called when this viewer is detached. It deliberately never unregisters —
   * the registration belongs to the Dart lifecycle. */
  detach(): void {
    this._u2.detaching = true;
    this.subs.forEach((sub) => sub.unsubscribe());
    this.isDetached = true;
    this._u2.scope?.dispose();
  }

  /** Gets property by name (case-sensitive). */
  getProperty(name: string): Property | undefined {
    return this.getProperties().find((p) => p.name === name);
  }

  /** Returns the painter of this viewer's cells in a trellis plot that shows more cells, or smaller ones, than inner
   * viewers fit; `null` (the default) shows them as a heat map of their row counts. The platform calls it on one
   * instance of the viewer made for painting, which gets the trellis's inner viewer settings but no table.
   * @example
   * createTrellisCellPainter() {
   *   return {prepare: () => {}, paint: (g, {rect: r, rows}) => g.fillRect(r.x, r.y, r.width * rows.length / 100, r.height)};
   * }
   * @see {@link https://public.datagrok.ai/js/samples/ui/viewers/trellis-cell-painter} */
  createTrellisCellPainter(): TrellisCellPainter | null {
    return null;
  }

  getProperties(): Property[] {
    return this._properties;
  }

  /** cleanup() will get called when the viewer is disposed */
  protected registerCleanup(cleanup: Callback): void {
    api.grok_Widget_RegisterCleanup(this.root, cleanup);
  }

  protected _obs(observable: rxjs.Observable<any>): rxjs.Observable<any> {
    this.obs.push(observable);
    return observable;
  }

  /** Returns the column bound to the specified data property.
   *  Note that "ColumnName" suffix (this determines whether this is a data property) should be omitted. */
  protected column(dataPropertyName: string, options: { [key: string]: any } & IProperty | null = null): string {
    return this.addProperty(`${dataPropertyName}ColumnName`, TYPE.STRING, null, options);
  }

  protected columnList(propertyName: ViewerPropertyType, defaultValue: string[] | null = null, options: { [key: string]: any } & IProperty | null = null): string[] {
    return this.addProperty(propertyName, DG.TYPE.COLUMN_LIST, defaultValue, options);
  }

  /** Registers an integer property with the specified name and defaultValue */
  protected int(propertyName: ViewerPropertyType, defaultValue: number | null = null, options: { [key: string]: any } & IProperty | null = null): number {
    return this.addProperty(propertyName, TYPE.INT, defaultValue, options);
  }

  /** Registers a floating point property with the specified name and defaultValue */
  protected float(propertyName: ViewerPropertyType, defaultValue: number | null = null, options: { [key: string]: any } & IProperty | null = null): number {
    return this.addProperty(propertyName, TYPE.FLOAT, defaultValue, options);
  }

  /** Registers a string property with the specified name and defaultValue */
  protected string(propertyName: ViewerPropertyType, defaultValue: string | null = null, options: { [key: string]: any } & IProperty | null = null): string {
    return this.addProperty(propertyName, TYPE.STRING, defaultValue, options);
  }

  protected choices<T extends string>(propertyname: string, defaultValue: T, choices: T[], options: { [key: string]: any } & IProperty | null = null): T {
    options = options ?? {};
    options['choices'] = choices;
    return this.addProperty(propertyname, TYPE.STRING, defaultValue, options);
  }

  /** Registers a string list property with the specified name and defaultValue */
  protected stringList(propertyName: ViewerPropertyType, defaultValue: string[] | null = null, options: { [key: string]: any } & IProperty | null = null): string[] {
    return this.addProperty(propertyName, TYPE.STRING_LIST, defaultValue, options);
  }

  /** Registers a boolean property with the specified name and defaultValue */
  protected bool(propertyName: ViewerPropertyType, defaultValue: boolean | null = null, options: { [key: string]: any } & IProperty | null = null): boolean {
    return this.addProperty(propertyName, TYPE.BOOL, defaultValue, options);
  }

  /** Registers a datetime property with the specified name and defaultValue */
  protected dateTime(propertyName: ViewerPropertyType, defaultValue: dayjs.Dayjs | null = null, options: { [key: string]: any } & IProperty | null = null): dayjs.Dayjs {
    return this.addProperty(propertyName, TYPE.DATE_TIME, defaultValue, options);
  }
}


export interface FilterState {
  type: FILTER_TYPE | string;
  column?: string;
}


/** Represents a group of filters that are located together. */
export class FilterGroup extends Viewer {
  declare dart: any;

  constructor(dart: any) {
    super(dart);
  }

  /** States of all filters of [filterType] on [columnName], as plain objects. */
  getStates(columnName: string, filterType: String): Array<Object> {
    return api.grok_FilterGroup_GetStates(this.dart, columnName, filterType);
  }

  /** Adds a filter described by [state]; see {@link FilterState}. */
  add<T extends FilterState>(state: T) {
    api.grok_FilterGroup_Add(this.dart, state);
  }

  /** Updates the filter matching [state] (same column and type) or adds it; [requestFilter] false defers filtering. */
  updateOrAdd<T extends FilterState>(state: T, requestFilter?: boolean) {
    api.grok_FilterGroup_UpdateOrAdd(this.dart, state, requestFilter);
  }

  /** A DOM element summarizing the active filters. */
  getFilterSummary(): Element {
    return api.grok_FilterGroup_GetFilterSummary(this.dart);
  }

  /** Returns array of filters in FilterGroup. Filter if js filter and dart object if dart filter */
  get filters(): Array<Filter | Widget> {
    return toJs(api.grok_FilterGroup_Get_Filters(this.dart));
  }

  /** Enables or disables one filter. */
  setEnabled(filter: Filter | Widget | FilterState, active: boolean) {
    api.grok_FilterGroup_SetEnabled(this.dart, filter, active);
  }

  /** Expands or collapses one filter. */
  setExpanded(filter: Filter | Widget, active: boolean) {
    api.grok_FilterGroup_SetExpanded(this.dart, filter, active);
  }

  /** Enables or disables the whole group. */
  setActive(active: boolean, notify = true) {
    api.grok_FilterGroup_SetActive(this.dart, active, notify);
  }

  /** Removes a filter from the group. */
  remove(filter: Filter | Widget) {
    api.grok_FilterGroup_Remove(this.dart, filter);
  }

  /** Fires after a filter is added to the group. */
  get onFilterAdded(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-filter-added'); }
  /** Fires after a filter is removed from the group. */
  get onFilterRemoved(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-filter-removed'); }
  /** Fires when any filter changes its criteria. */
  get onFilterCriteriaChanged(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-filter-criteria-changed'); }
  /** Fires when a filter is enabled or disabled. */
  get onFilterEnabledChanged(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-filter-enabled-changed'); }
  /** Fires when the group synchronizes its filters with the table state. */
  get onFilterSync(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-filter-sync'); }
  /** Fires when the formula (expression) filter changes. */
  get onFormulaFilterChanged(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-formula-filter-changed'); }
}

export type CategoryDataArgs = {
  matchCondition: {[key: string]: any},
  matchConditionStr: string,
  options: {[key: string]: any}
}

export type RowDataArgs = {
  rowId: number,
}

export type LineChartLineArgs = {
  chartIdx: number,
  yColumnNames: string[],
  yAggrTypes: string[],
}

export type CorrPlotCellArgs = {
  column1: string,
  column2: string,
  value: number,
}

export class LineChartViewer extends Viewer<interfaces.ILineChartSettings> {
  constructor(dart: any) {
    super(dart);
  }

  get activeFrame(): DataFrame {
    return api.grok_LineChartViewer_Get_ActiveFrame(this.dart);
  }

  resetView(): void{
    api.grok_LineChartViewer_ResetView(this.dart);
  }

  worldToScreen(x: number, y: number, chartIdx: number): Point {
    return DG.Point.fromXY(api.grok_LineChartViewer_WorldToScreen(this.dart, x, y, chartIdx));
  }

  /** Converts canvas coordinates to data coordinates. */
  screenToWorld(x: number, y: number): Point { return DG.Point.fromXY(api.grok_LineChartViewer_ScreenToWorld(this.dart, x, y));}

  /** Fires after the user zooms. */
  get onZoomed(): rxjs.Observable<null> { return this.onEvent('d4-linechart-zoomed'); }
  get onLineSelected(): rxjs.Observable<EventData<LineChartLineArgs>> { return this.onEvent('d4-linechart-line-selected'); }
  /** Fires when the view is reset to the full data range. */
  get onResetView(): rxjs.Observable<null> { return this.onEvent('d4-linechart-reset-view'); }

  /** Lets the user draw an annotation region (rectangle, or lasso when [lassoMode]); [onAfterDraw] receives the region. */
  enableAnnotationRegionDrawing(lassoMode?: boolean, onAfterDraw?: (region: { [key: string]: unknown }) => void): void {
    api.grok_LineChartViewer_EnableAnnotationRegionDrawing(this.dart, lassoMode ?? null,
      onAfterDraw ? (region: unknown) => onAfterDraw(DG.toJs(region)) : null);
  }

  /** Turns off annotation-region drawing. */
  disableAnnotationRegionDrawing(): void { api.grok_LineChartViewer_DisableAnnotationRegionDrawing(this.dart); }
}

/** 2D scatter plot */
export class ScatterPlotViewer extends Viewer<interfaces.IScatterPlotSettings> {
  constructor(dart: any) {
    super(dart);
  }

  /** The main canvas. */
  get canvas(): HTMLCanvasElement { return this.getInfo()['canvas']; }
  /** The overlay canvas (selection, hover). */
  get overlay(): HTMLCanvasElement { return this.getInfo()['overlay']; }

  /** Rerender plot */
  invalidateCanvas(): void{
    api.grok_ScatterPlotViewer_InvalidateCanvas(this.dart);
  }

  /** Row hit test using canvas coords */
  hitTest(x: number, y: number): number {
    return api.grok_ScatterPlotViewer_HitTest(this.dart, x, y);
  }

  /** Zoom using world coords. Throws when a coordinate is not finite. */
  zoom(x1: number, y1: number, x2: number, y2: number) {
    requireFiniteViewport([x1, y1, x2, y2]);
    api.grok_ScatterPlotViewer_Zoom(this.dart, x1, y1, x2, y2);
  }

  /** Plot area in canvas coordinates. */
  get viewBox(): Rect { return toJs(api.grok_ScatterPlotViewer_Get_ViewBox(this.dart)); }
  /** X-axis area in canvas coordinates. */
  get xAxisBox(): Rect { return toJs(api.grok_ScatterPlotViewer_Get_XAxisBox(this.dart)); }
  /** Y-axis area in canvas coordinates. */
  get yAxisBox(): Rect { return toJs(api.grok_ScatterPlotViewer_Get_YAxisBox(this.dart)); }

  /** Visible region in world (data) coordinates; set it to zoom programmatically. Setting it throws when a coordinate
   * is not finite. */
  get viewport(): Rect { return toJs(api.grok_CanvasViewportViewer_Get_Viewport(this.dart)); }
  set viewport(viewport: Rect) { setCanvasViewport(this.dart, viewport); }

  /** The horizontal (X) axis range slider. Its `isCustomRange` flips to true
   *  once the X range is narrowed; drives whether the slider auto-hides. */
  get xAxisSlider(): RangeSlider { return toJs(api.grok_ScatterPlotViewer_Get_XAxisSlider(this.dart)); }
  /** The vertical (Y) axis range slider. */
  get yAxisSlider(): RangeSlider { return toJs(api.grok_ScatterPlotViewer_Get_YAxisSlider(this.dart)); }

  /** Convert coords */
  worldToScreen(x: number, y: number): Point { return DG.Point.fromXY(api.grok_ScatterPlotViewer_WorldToScreen(this.dart, x, y)); }
  screenToWorld(x: number, y: number): Point { return DG.Point.fromXY(api.grok_ScatterPlotViewer_ScreenToWorld(this.dart, x, y)); }

  /** 32-bit integer with X in the hi 16 bits, and Y in the lo 16 bits */
  pointToScreen(index: number): Point { return DG.Point.fromXY(api.grok_ScatterPlotViewer_PointToScreen(this.dart, index)); }

  /** Renders the plot into [g]. */
  render(g: CanvasRenderingContext2D): void { api.grok_ScatterPlotViewer_Render(this.dart, g); }
  /** The tooltip element the plot shows for [rowIdx]. */
  getRowTooltip(rowIdx: number): HTMLDivElement { return api.grok_ScatterPlotViewer_GetRowTooltip(this.dart, rowIdx); }
  /** Marker size of [rowIdx], in pixels. */
  getMarkerSize(rowIdx: number): number { return api.grok_ScatterPlotViewer_GetMarkerSize(this.dart, rowIdx); }
  /** Marker sizes of all rows, in pixels. */
  getMarkerSizes(): Float32Array { return api.grok_ScatterPlotViewer_GetMarkerSizes(this.dart); }
  /** Marker type of [rowIdx] (see {@link MARKER_TYPE}). */
  getMarkerType(rowIdx: number): string { return api.grok_ScatterPlotViewer_GetMarkerType(this.dart, rowIdx); }
  /** Marker type indexes of all rows. */
  getMarkerTypes(): Uint32Array { return api.grok_ScatterPlotViewer_GetMarkerTypes(this.dart); }
  /** Marker color of [rowIdx] as ARGB. */
  getMarkerColor(rowIdx: number): number { return api.grok_ScatterPlotViewer_GetMarkerColor(this.dart, rowIdx); }
  /** Marker colors of all rows as ARGB. */
  getMarkerColors(): Uint32Array { return api.grok_ScatterPlotViewer_GetMarkerColors(this.dart); }
  enableAnnotationRegionDrawing(lassoMode?: boolean, onAfterDraw?: (region: { [key: string]: unknown }) => void): void {
    api.grok_ScatterPlotViewer_EnableAnnotationRegionDrawing(this.dart, lassoMode ?? null,
      onAfterDraw ? (region: unknown) => onAfterDraw(DG.toJs(region)) : null);
  }
  disableAnnotationRegionDrawing(): void { api.grok_ScatterPlotViewer_DisableAnnotationRegionDrawing(this.dart); }
  
  get onZoomed(): rxjs.Observable<Rect> { return this.onEvent('d4-scatterplot-zoomed'); }
  get onResetView(): rxjs.Observable<null> { return this.onEvent('d4-scatterplot-reset-view'); }
  /** Fires whenever the visible region changes (zoom, pan, reset). */
  get onViewportChanged(): rxjs.Observable<Rect> { return this.onEvent('d4-viewport-changed'); }
  /** Fires when a point is clicked; `args.rowId` is the row. */
  get onPointClicked(): rxjs.Observable<EventData<RowDataArgs>> { return this.onEvent('d4-scatterplot-point-click'); }
  /** Fires when a point is double-clicked. */
  get onPointDoubleClicked(): rxjs.Observable<EventData<RowDataArgs>> { return this.onEvent('d4-scatterplot-point-double-click'); }
  /** Fires after the user selects points (lasso or rectangle). */
  get onPointsSelected(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-scatterplot-points-selected'); }
}

export class DensityPlotViewer extends Viewer<interfaces.IDensityPlotSettings> {
  constructor(dart: any) {
    super(dart);
  }

  enableAnnotationRegionDrawing(lassoMode?: boolean, onAfterDraw?: (region: { [key: string]: unknown }) => void): void {
    api.grok_DensityPlotViewer_EnableAnnotationRegionDrawing(this.dart, lassoMode ?? null,
      onAfterDraw ? (region: unknown) => onAfterDraw(DG.toJs(region)) : null);
  }

  disableAnnotationRegionDrawing(): void { api.grok_DensityPlotViewer_DisableAnnotationRegionDrawing(this.dart); }

  /** X (horizontal) axis range slider. */
  get xAxisSlider(): RangeSlider { return toJs(api.grok_DensityPlotViewer_Get_XAxisSlider(this.dart)); }
  /** Y (vertical) axis range slider. */
  get yAxisSlider(): RangeSlider { return toJs(api.grok_DensityPlotViewer_Get_YAxisSlider(this.dart)); }

  get onZoomed(): rxjs.Observable<Rect> { return this.onEvent('d4-density-plot-zoomed'); }

  /** The world rectangle the plot currently shows. Setting it throws when a coordinate is not finite. */
  get viewport(): Rect { return toJs(api.grok_CanvasViewportViewer_Get_Viewport(this.dart)); }
  set viewport(viewport: Rect) { setCanvasViewport(this.dart, viewport); }

  /** Fires whenever the visible region changes (zoom, pan, reset). */
  get onViewportChanged(): rxjs.Observable<Rect> { return this.onEvent('d4-viewport-changed'); }
}

export class HistogramViewer extends Viewer<interfaces.IHistogramSettings> {
  constructor(dart: any) {
    super(dart);
  }

  enableAnnotationRegionDrawing(lassoMode?: boolean, onAfterDraw?: (region: { [key: string]: unknown }) => void): void {
    api.grok_HistogramViewer_EnableAnnotationRegionDrawing(this.dart, lassoMode ?? null,
      onAfterDraw ? (region: unknown) => onAfterDraw(DG.toJs(region)) : null);
  }

  disableAnnotationRegionDrawing(): void { api.grok_HistogramViewer_DisableAnnotationRegionDrawing(this.dart); }

  get onBinsSelected(): rxjs.Observable<EventData<CategoryDataArgs>> { return this.onEvent('d4-histogram-select-bins'); }
  get onLineSelected(): rxjs.Observable<EventData<CategoryDataArgs>> { return this.onEvent('d4-histogram-select-line'); }
  get onMouseOverBins(): rxjs.Observable<EventData<CategoryDataArgs>> { return this.onEvent('d4-histogram-mouse-over-bins'); }
  get onMouseOverLine(): rxjs.Observable<EventData<CategoryDataArgs>> { return this.onEvent('d4-histogram-mouse-over-line'); }
  get onMissingValuesFilteredOut(): rxjs.Observable<null> { return this.onEvent('d4-histogram-filter-out-missing-values'); }
  get onFilterValuesChanged(): rxjs.Observable<null> { return this.onEvent('d4-histogram-filter-values-changed'); }
  get onVisibilityToggled(): rxjs.Observable<null> { return this.onEvent('d4-histogram-visibility-toggled'); }
}

export class BarChartViewer extends Viewer<interfaces.IBarChartSettings> {
  constructor(dart: any) {
    super(dart);
  }

  resetView(): void{
    api.grok_BarChartViewer_ResetView(this.dart);
  }

  /** The aggregated value column the chart is currently rendering — i.e.
   *  `valueAggrType(valueColumnName)` grouped by `splitColumnName`. The bar
   *  chart computes this internally on each refresh; expose it so callers can
   *  read the displayed value-axis range without re-aggregating.
   *  Returns `null` when the chart has not refreshed yet. */
  getAggregatedValueColumn(): Column | null {
    return toJs(api.grok_BarChartViewer_GetAggregatedValueColumn(this.dart));
  }

  enableAnnotationRegionDrawing(lassoMode?: boolean, onAfterDraw?: (region: { [key: string]: unknown }) => void): void {
    api.grok_BarChartViewer_EnableAnnotationRegionDrawing(this.dart, lassoMode ?? null,
      onAfterDraw ? (region: unknown) => onAfterDraw(DG.toJs(region)) : null);
  }

  disableAnnotationRegionDrawing(): void { api.grok_BarChartViewer_DisableAnnotationRegionDrawing(this.dart); }

  get onCategoryClicked(): rxjs.Observable<EventData<CategoryDataArgs>> { return this.onEvent('d4-bar-chart-on-category-clicked'); }
  get onCategoryHovered(): rxjs.Observable<EventData<CategoryDataArgs>> { return this.onEvent('d4-bar-chart-on-category-hovered'); }
  get onResetView(): rxjs.Observable<null> { return this.onEvent('d4-bar-chart-reset-view'); }
}

export class PieChartViewer extends Viewer<interfaces.IPieChartSettings> {
  constructor(dart: any) {
    super(dart);
  }

  get onSegmentClicked(): rxjs.Observable<EventData<CategoryDataArgs>> { return this.onEvent('d4-pie-chart-on-segment-clicked'); }
}

export class PcPlot extends Viewer<interfaces.IPcPlotSettings> {
  constructor(dart: any) {
    super(dart);
  }

  /** Resets pan/zoom and per-axis filter sliders to their initial state. */
  resetView(): void { api.grok_PcPlotViewer_ResetView(this.dart); }

  /** Schedules a redraw of the main + overlay canvases. */
  invalidateCanvas(): void { api.grok_PcPlotViewer_InvalidateCanvas(this.dart); }

  /** Bounding rect of the plot area in canvas coords. `null` until the
   *  first layout pass — attach the viewer and `await wait()` first. */
  get chartBox(): Rect { return toJs(api.grok_PcPlotViewer_Get_ChartBox(this.dart)); }

  /** The DataFrame the chart is currently rendering — equals
   *  `dataFrame` unless a transformation (e.g. group-by) is applied. */
  get activeFrame(): DataFrame { return toJs(api.grok_PcPlotViewer_Get_ActiveFrame(this.dart)); }

  /** Canvas X coordinate of the i-th axis tick (0-based). */
  getColX(i: number): number { return api.grok_PcPlotViewer_GetColX(this.dart, i); }

  /** True when at least one per-axis filter slider is narrowed to a custom
   *  range — i.e. the plot is currently filtering rows. */
  get isFiltering(): boolean { return api.grok_PcPlotViewer_Get_IsFiltering(this.dart); }

  get canvas(): HTMLCanvasElement { return this.getInfo()['canvas']; }
  get overlay(): HTMLCanvasElement { return this.getInfo()['overlay']; }

  get onLineClicked(): rxjs.Observable<EventData<RowDataArgs>> { return this.onEvent('d4-pc-plot-on-line-clicked'); }
  get onLineHovered(): rxjs.Observable<EventData<RowDataArgs>> { return this.onEvent('d4-pc-plot-on-line-hovered'); }
  get onResetView(): rxjs.Observable<null> { return this.onEvent('d4-pc-plot-reset-view'); }
}

export class BoxPlot extends Viewer<interfaces.IBoxPlotSettings> {
  constructor(dart: any) {
    super(dart);
  }

  resetView(): void{
    api.grok_BoxPlotViewer_ResetView(this.dart);
  }

  /** The world rectangle the plot currently shows. Setting it throws when a coordinate is not finite. */
  get viewport(): Rect { return toJs(api.grok_CanvasViewportViewer_Get_Viewport(this.dart)); }
  set viewport(viewport: Rect) { setCanvasViewport(this.dart, viewport); }

  enableAnnotationRegionDrawing(lassoMode?: boolean, onAfterDraw?: (region: { [key: string]: unknown }) => void): void {
    api.grok_BoxPlotViewer_EnableAnnotationRegionDrawing(this.dart, lassoMode ?? null,
      onAfterDraw ? (region: unknown) => onAfterDraw(DG.toJs(region)) : null);
  }

  disableAnnotationRegionDrawing(): void { api.grok_BoxPlotViewer_DisableAnnotationRegionDrawing(this.dart); }

  get onResetView(): rxjs.Observable<null> { return this.onEvent('d4-boxplot-reset-view'); }
  get onPointClicked(): rxjs.Observable<EventData<RowDataArgs>> { return this.onEvent('d4-boxplot-point-click'); }
}


export class CorrelationPlot extends Viewer<interfaces.ICorrelationPlotSettings> {
  constructor(dart: any) {
    super(dart);
  }

  get onCorrCellClicked(): rxjs.Observable<EventData<CorrPlotCellArgs>> { return this.onEvent('d4-correlation-plot-corr-cell-click'); }

  /** Correlation coefficient between columns [c1] and [c2], honoring the viewer's
   *  correlationType (Pearson/Spearman) and combined row filter. */
  getCorrelation(c1: Column, c2: Column): number {
    return api.grok_CorrelationPlot_GetCorrelation(this.dart, toDart(c1), toDart(c2));
  }
}

export class TreeMap extends Viewer<interfaces.ITreeMapSettings> {
  constructor(dart: any) {
    super(dart);
  }
}

export class MatrixPlot extends Viewer<interfaces.IMatrixPlotSettings> {
  constructor(dart: any) {
    super(dart);
  }
}

export class TileViewer extends Viewer<interfaces.ITileViewerSettings> {
  constructor(dart: any) {
    super(dart);
  }
}

export class ConfusionMatrix extends Viewer<interfaces.IConfusionMatrixSettings> {
  constructor(dart: any) {
    super(dart);
  }

  /** Whether the matrix is binary (exactly two categories). */
  get isBinary(): boolean { return api.grok_ConfusionMatrix_Get_IsBinary(this.dart); }

  /** The list of class categories present in the matrix. */
  get categories(): string[] { return api.grok_ConfusionMatrix_Get_Categories(this.dart); }

  /** Overall accuracy: (sum of diagonal) / total. */
  get accuracy(): number { return api.grok_ConfusionMatrix_Get_Accuracy(this.dart); }

  /** Sensitivity (recall) — binary only; returns 0 when not binary. */
  get sensitivity(): number { return api.grok_ConfusionMatrix_Get_Sensitivity(this.dart); }

  /** Specificity — binary only; derived from getRowShare(1). */
  get specificity(): number | null { return this.getRowShare(1); }

  /** Precision — binary only; derived from getColumnShare(0). */
  get precision(): number | null { return this.getColumnShare(0); }

  /** Negative predicted value — binary only; derived from getColumnShare(1). */
  get negativePredictedValue(): number | null { return this.getColumnShare(1); }

  /** Share of correctly predicted objects within the actual class at [i] (row). Null when the row is empty. */
  getRowShare(i: number): number | null { return api.grok_ConfusionMatrix_GetRowShare(this.dart, i) ?? null; }

  /** Share of correct predictions within the predicted class at [i] (column). Null when the column is empty. */
  getColumnShare(i: number): number | null { return api.grok_ConfusionMatrix_GetColumnShare(this.dart, i) ?? null; }
}

export class RocCurve extends Viewer<interfaces.IRocCurveSettings> {
  constructor(dart: any) {
    super(dart);
  }

  /** Area under the ROC curve for [prediction] scores against the binary [target] column,
   * treating [positiveClass] as the positive label. May be NaN on degenerate (single-class) input. */
  auc(target: Column, prediction: Column, positiveClass: string): number {
    return api.grok_RocCurve_CalculateAuc(toDart(target), toDart(prediction), positiveClass);
  }
}


export class CalendarViewer extends Viewer<interfaces.ICalendarSettings> {
  constructor(dart: any) {
    super(dart);
  }

  /** Auto-detected DateTime column the viewer renders against (`null` if the
   *  DataFrame has no DateTime column). Populated on frame attach. */
  get dateColumn(): Column | null { return toJs(api.grok_CalendarViewer_Get_DateColumn(this.dart)) ?? null; }

  get onCalendarClicked(): rxjs.Observable<EventData<CategoryDataArgs>> { return this.onEvent('d4-calendar-clicked'); }
}

export class PivotViewer extends Viewer<interfaces.IPivotViewerSettings> {
  constructor(dart: any) {
    super(dart);
  }

  get onAggregationChanged(): rxjs.Observable<null> { return this.onEvent('d4-pivot-grid-aggr-changed'); }
}

export class NetworkDiagramViewer extends Viewer<interfaces.INetworkDiagramSettings> {
  constructor(dart: any) {
    super(dart);
  }

  get onNodeClicked(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-network-diagram-node-click'); }
  get onEdgeClicked(): rxjs.Observable<EventData<any>> { return this.onEvent('d4-network-diagram-edge-click'); }
}

export class ViewerMetaHelper {
  private readonly _viewer: Viewer;

  readonly formulaLines: ViewerFormulaLinesHelper;
  readonly annotationRegions: ViewerAnnotationRegionsHelper;

  constructor(viewer: Viewer) {
    this._viewer = viewer;
    this.formulaLines = new ViewerFormulaLinesHelper(this._viewer);
    this.annotationRegions = new ViewerAnnotationRegionsHelper(this._viewer);
  }
}

export class TrellisPlotViewer extends Viewer<interfaces.ITrellisPlotSettings> {
  constructor(dart: any) {
    super(dart);
  }

  get onInnerViewerClicked(): rxjs.Observable<number[]> { return this.onEvent('d4-trellis-plot-inner-viewer-clicked'); }
  get onTrellisCurrentCellChanged(): rxjs.Observable<CategoryDataArgs> { return this.onEvent('d4-trellis-plot-current-cell-changed'); }
  get onViewerTypeChanged(): rxjs.Observable<string> { return this.onEvent('d4-trellis-plot-viewer-type-changed'); }
  get onViewerPropertiesOpen(): rxjs.Observable<null> { return this.onEvent('d4-trellis-plot-viewer-properties-open'); }

  /** True when the trellis is driven by a single category column (one of X/Y). */
  get oneColumnOnly(): boolean { return api.grok_TrellisPlot_Get_OneColumnOnly(this.dart); }

  /** Number of trellis cells along the X axis — product of the category counts of
   *  all X columns. `null` until the viewer has resolved its columns (post-attach). */
  get xCategoriesCount(): number | null { return api.grok_TrellisPlot_Get_XCategoriesCount(this.dart) ?? null; }

  /** Number of trellis cells along the Y axis — product of the category counts of
   *  all Y columns. `null` until the viewer has resolved its columns (post-attach). */
  get yCategoriesCount(): number | null { return api.grok_TrellisPlot_Get_YCategoriesCount(this.dart) ?? null; }
}

export class ViewerFormulaLinesHelper extends FormulaLinesHelper {
  readonly viewer: Viewer;

  get storage(): string {
    if (this.viewer.getOptions()['type'] === DG.VIEWER.TRELLIS_PLOT) {
      let innerLook = this.viewer.props['innerViewerLook'];
      return api.grok_PropMixin_GetPropertyValue(innerLook, 'formulaLines');
    }
    return this.viewer.props['formulaLines'];
  }
  set storage(value: string) {
    if (this.viewer.getOptions()['type'] === DG.VIEWER.TRELLIS_PLOT) {
      let innerLook = this.viewer.props['innerViewerLook'];
      api.grok_PropMixin_SetPropertyValue(innerLook, 'formulaLines', value);
    } else
      this.viewer.props['formulaLines'] = value;
  }

  constructor(viewer: Viewer) {
    super();
    this.viewer = viewer;
  }
}

export class ViewerAnnotationRegionsHelper extends AnnotationRegionsHelper {
  readonly viewer: Viewer;

  get storage(): string {
    if (this.viewer.getOptions()['type'] === DG.VIEWER.TRELLIS_PLOT) {
      let innerLook = this.viewer.props['innerViewerLook'];
      return api.grok_PropMixin_GetPropertyValue(innerLook, 'annotationRegions');
    }
    return this.viewer.props['annotationRegions'];
  }
  set storage(value: string) {
    if (this.viewer.getOptions()['type'] === DG.VIEWER.TRELLIS_PLOT) {
      let innerLook = this.viewer.props['innerViewerLook'];
      api.grok_PropMixin_SetPropertyValue(innerLook, 'annotationRegions', value);
    } else
      this.viewer.props['annotationRegions'] = value;
  }

  constructor(viewer: Viewer) {
    super();
    this.viewer = viewer;
  }
}


// `*Viewer` aliases, so every viewer class follows one naming pattern; the instances are the same classes.
export const PcPlotViewer = PcPlot;
export type PcPlotViewer = PcPlot;
export const BoxPlotViewer = BoxPlot;
export type BoxPlotViewer = BoxPlot;
export const CorrelationPlotViewer = CorrelationPlot;
export type CorrelationPlotViewer = CorrelationPlot;
export const TreeMapViewer = TreeMap;
export type TreeMapViewer = TreeMap;
export const MatrixPlotViewer = MatrixPlot;
export type MatrixPlotViewer = MatrixPlot;
export const ConfusionMatrixViewer = ConfusionMatrix;
export type ConfusionMatrixViewer = ConfusionMatrix;
export const RocCurveViewer = RocCurve;
export type RocCurveViewer = RocCurve;
