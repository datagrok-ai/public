import * as rxjs from 'rxjs';
import {Observable} from 'rxjs';
import * as rxjsOperators from 'rxjs/operators';
import {filter} from 'rxjs/operators';
import {toJs} from './wrappers';
import {Entity, FileInfo, Package, Property} from './entities';
import {Accordion, Dialog, InputBase, TreeViewNode, Widget} from "./widgets";
import {View} from './views/view';
import {ViewInfo} from './entities';
import {Viewer} from "./viewer";
import {Cell, Column, DataFrame} from "./dataframe";
import {GridCell} from "./grid";
import {IDartApi} from "./api/grok_api.g";
import {LogMessage} from './logger';
import {EVENT_TYPE} from './const';

const api: IDartApi = (typeof window !== 'undefined' ? window : global.window) as any;

export function debounce<T>(observable: rxjs.Observable<T>, milliseconds: number = 100): rxjs.Observable<T> {
  return observable.pipe(rxjsOperators.debounceTime(milliseconds));
}

/**
 * Creates an RxJS Observable from a Dart event stream.
 *
 * **Note on double-underscore prefix**: This function uses `__` to indicate it is a
 * low-level internal utility. While exported for advanced use cases (e.g., custom event
 * handling in packages), prefer using the typed event getters on the {@link Events} class
 * (e.g., `grok.events.onTableAdded`) for type safety and discoverability.
 *
 * @typeParam T - Type of event data emitted
 * @param eventId - Event identifier (use {@link EVENT_TYPE} constants)
 * @param object - Optional object to scope events to (null for global events)
 * @returns RxJS Observable that emits event data
 *
 * @example
 * // Prefer typed getters:
 * grok.events.onTableAdded.subscribe(e => console.log(e.args.dataFrame));
 *
 * // Direct usage (advanced):
 * __obs(EVENT_TYPE.TABLE_ADDED).subscribe(e => console.log(e));
 *
 * @internal */
export function __obs<T = any>(eventId: string, object: any = null): Observable<T> {
  if (object == null) {
    return rxjs.fromEventPattern(
      function (handler) {
        return api.grok_OnEvent(eventId, function (x: any) {
          const jso = toJs(x);
          handler(jso);
        });
      },
      function (handler, dart) {
        new StreamSubscription(dart).cancel();
      }
    );
  }
  else {
    return rxjs.fromEventPattern(
      function (handler) {
        return api.grok_OnObjectEvent(object, eventId, function (x: any) {
          handler(toJs(x));
        });
      },
      function (handler, dart) {
        new StreamSubscription(dart).cancel();
      }
    );
  }
}

/**
 * Converts Dart stream to rxjs.Observable.
 * */
export function observeStream(dartStream: any): Observable<any> {
  return rxjs.fromEventPattern(
    function (handler) {
      return api.grok_Stream_Listen(dartStream, function (x: any) {
        handler(toJs(x));
      });
    },
    function (handler, dart) {
      new StreamSubscription(dart).cancel();
    }
  );
}


/** Global platform events. */
export class Events {
  private customEventBus: EventBus;

  constructor() {
    this.customEventBus = new EventBus();
  }

  /** Observes platform events with the specified eventId (such as 'd4-current-view-changed';
   * see {@link EVENT_TYPE}). To find an event's id, open the Inspector (Alt+I), go to the
   * "Client Log" tab, perform the action you want to intercept, and click the event to see its
   * parameters; the context panel also generates the JavaScript handler code for it.
   * Sample: {@link https://public.datagrok.ai/js/samples/ui/ui-events} */
  onEvent(eventId: string): rxjs.Observable<any> {
    return __obs(eventId);
  }

  /** Observes custom events with the specified eventId.
   * Sample: {@link https://public.datagrok.ai/js/samples/events/custom-events} */
  onCustomEvent(eventId: string): rxjs.Observable<any> {
    return this.customEventBus.onEvent(eventId);
  }

  /** Fires a custom event that {@link onCustomEvent} subscribers receive.
   * Sample: {@link https://public.datagrok.ai/js/samples/events/custom-events} */
  fireCustomEvent(eventId: string, args: any): void { this.customEventBus.fire(eventId, args); }

  /** Sample: {@link https://public.datagrok.ai/js/samples/events/viewer-events} */
  get onContextMenu(): rxjs.Observable<any> { return __obs(EVENT_TYPE.CONTEXT_MENU); }

  /** Fires when the user asks to abort the running AI generation (the stop control of the AI panel). */
  get onAIGenerationAbortRequest(): rxjs.Observable<any> { return __obs(EVENT_TYPE.AI_GENERATION_ABORT); }

  /** Fires when something asks the AI panel to open or close; emits the requesting widget. */
  get onAIPanelToggleRequest(): rxjs.Observable<Widget> { return __obs(EVENT_TYPE.AI_PANEL_TOGGLE); }

  /** Fires after a context menu closes. */
  get onContextMenuClosed(): rxjs.Observable<any> { return __obs(EVENT_TYPE.CONTEXT_MENU_CLOSED); }

  /** Fires once a Refresh or Find path of the Browse tree has ended: the tree rebuilt and the current path
   * re-resolved, or a step of it failed. */
  get onBrowseTreeRefreshed(): rxjs.Observable<EventData<BrowseTreeRefreshArgs>> { return __obs(EVENT_TYPE.BROWSE_TREE_REFRESHED); }

  /** Fires once every child a tree group's expansion asked for is in the DOM; emits that group.
   * Reaches this bus from trees whose root routes to it, which includes the Browse tree. */
  get onTreeNodeChildrenLoaded(): rxjs.Observable<any> { return __obs(EVENT_TYPE.TREE_NODE_CHILDREN_LOADED); }

  /** Fires once a context menu popup is in the DOM; {@link onContextMenu} fires before the popup is built. */
  get onContextMenuShown(): rxjs.Observable<any> { return __obs(EVENT_TYPE.CONTEXT_MENU_SHOWN); }

  /** Fires after the current view changes; `args.previous` and `args.current` are the two views. */
  get onCurrentViewChanged(): rxjs.Observable<EventData<ViewChangeArgs>> { return __obs(EVENT_TYPE.CURRENT_VIEW_CHANGED); }

  /** Fires before the current view changes; `preventDefault()` keeps the current one. */
  get onCurrentViewChanging(): rxjs.Observable<EventData<ViewArgs>> { return __obs(EVENT_TYPE.CURRENT_VIEW_CHANGING); }

  /** Fires when the current object (the one shown in the context panel) changes. */
  get onCurrentObjectChanged(): rxjs.Observable<EventData<EventArgs>> { return __obs(EVENT_TYPE.CURRENT_OBJECT_CHANGED); }

  /** Fires when the current cell of the current table changes. */
  get onCurrentCellChanged(): rxjs.Observable<any> { return __obs(EVENT_TYPE.CURRENT_CELL_CHANGED); }

  /** Fires when a platform input is created, before it is shown — the hook for decorating inputs globally. */
  get onInputCreated(): rxjs.Observable<InputBase> { return __obs(EVENT_TYPE.INPUT_CREATED); }

  /** Fires when a {@link Dialog} is shown. */
  get onDialogShown(): rxjs.Observable<Dialog> { return __obs(EVENT_TYPE.DIALOG_SHOWN); }

  /** Sample: {@link https://public.datagrok.ai/js/samples/events/global-events} */
  get onTableAdded(): rxjs.Observable<EventData<DataFrameArgs>> { return __obs(EVENT_TYPE.TABLE_ADDED); }

  /** Fires when a table is closed and leaves the workspace. */
  get onTableRemoved(): rxjs.Observable<EventData<DataFrameArgs>> { return __obs(EVENT_TYPE.TABLE_REMOVED); }

  /** Fires when a data query starts executing. */
  get onQueryStarted(): rxjs.Observable<any> { return __obs(EVENT_TYPE.QUERY_STARTED); }

  /** Fires when a data query finishes, whether it succeeded or failed. */
  get onQueryFinished(): rxjs.Observable<any> { return __obs(EVENT_TYPE.QUERY_FINISHED); }

  /** Fires after the set of views in the current project changes; see also {@link onCurrentViewChanged} for the active view. */
  get onViewChanged(): rxjs.Observable<any> { return __obs(EVENT_TYPE.VIEW_CHANGED); }

  /** Fires before the set of views in the current project changes. */
  get onViewChanging(): rxjs.Observable<any> { return __obs(EVENT_TYPE.VIEW_CHANGING); }

  /** Fires after a view is added to the workspace. */
  get onViewAdded(): rxjs.Observable<View> { return __obs(EVENT_TYPE.VIEW_ADDED); }

  /** Fires before a view is added to the workspace. */
  get onViewAdding(): rxjs.Observable<View> { return __obs(EVENT_TYPE.VIEW_ADDING); }

  /** Fires after a view is closed. */
  get onViewRemoved(): rxjs.Observable<View> { return __obs(EVENT_TYPE.VIEW_REMOVED); }

  /** Fires before a view is closed; `preventDefault()` keeps it open. */
  get onViewRemoving(): rxjs.Observable<EventData<ViewArgs>> { return __obs(EVENT_TYPE.VIEW_REMOVING); }

  /** Fires after a view is renamed. */
  get onViewRenamed(): rxjs.Observable<View> { return __obs(EVENT_TYPE.VIEW_RENAMED); }

  /** Fires when the user asks to reset all filters of the current table. */
  get onResetFilterRequest(): rxjs.Observable<any> { return __obs(EVENT_TYPE.RESET_FILTER_REQUEST); }

  /** Sample: {@link https://public.datagrok.ai/js/samples/events/layout-events} */
  get onViewLayoutGenerated(): rxjs.Observable<ViewInfo> { return __obs(EVENT_TYPE.VIEW_LAYOUT_GENERATED); }

  /** Sample: {@link https://public.datagrok.ai/js/samples/events/layout-events} */
  get onViewLayoutApplying(): rxjs.Observable<ViewInfo> { return __obs(EVENT_TYPE.VIEW_LAYOUT_APPLYING); }

  /** Sample: {@link https://public.datagrok.ai/js/samples/events/layout-events} */
  get onViewLayoutApplied(): rxjs.Observable<ViewInfo> { return __obs(EVENT_TYPE.VIEW_LAYOUT_APPLIED); }

  /** File in the file share has been edited and saved by the user. */
  get onFileEdited(): rxjs.Observable<FileInfo> { return __obs(EVENT_TYPE.FILE_EDITED); }

  /** Fires when the current project changes. */
  get onCurrentProjectChanged(): rxjs.Observable<any> { return __obs(EVENT_TYPE.CURRENT_PROJECT_CHANGED); }

  /** Same event as {@link onProjectSaved}: fires after a project is saved to the server. */
  get onProjectUploaded(): rxjs.Observable<any> { return __obs(EVENT_TYPE.PROJECT_SAVED); }

  /** Fires after a project is saved to the server. */
  get onProjectSaved(): rxjs.Observable<any> { return __obs(EVENT_TYPE.PROJECT_SAVED); }

  /** Fires before a project is saved to the server. */
  get onProjectSaving(): rxjs.Observable<any> { return __obs(EVENT_TYPE.PROJECT_SAVING); }

  /** Fires after a project is opened in the workspace. */
  get onProjectOpened(): rxjs.Observable<any> { return __obs(EVENT_TYPE.PROJECT_OPENED); }

  /** Fires before a project is closed. */
  get onProjectClosing(): rxjs.Observable<any> { return __obs(EVENT_TYPE.PROJECT_CLOSING); }

  /** Fires after a project is closed. */
  get onProjectClosed(): rxjs.Observable<any> { return __obs(EVENT_TYPE.PROJECT_CLOSED); }

  /** Fires when an open project becomes dirty (its tables or views changed). */
  get onProjectModified(): rxjs.Observable<any> { return __obs(EVENT_TYPE.PROJECT_MODIFIED); }

  /** Fires when a tooltip is about to be shown; handlers can `preventDefault()` to suppress it. */
  get onTooltipRequest(): rxjs.Observable<any> { return __obs(EVENT_TYPE.TOOLTIP_REQUEST); }

  /** Fires after a tooltip is shown. */
  get onTooltipShown(): rxjs.Observable<any> { return __obs(EVENT_TYPE.TOOLTIP_SHOWN); }

  /** Fires after a tooltip closes. */
  get onTooltipClosed(): rxjs.Observable<any> { return __obs(EVENT_TYPE.TOOLTIP_CLOSED); }

  /** Fires after a viewer is added to a view; `args.viewer` is the viewer. */
  get onViewerAdded(): rxjs.Observable<EventData<ViewerArgs>> { return __obs(EVENT_TYPE.VIEWER_ADDED); }

  /** Fires after a viewer is closed. */
  get onViewerClosed(): rxjs.Observable<EventData<ViewerArgs>> { return __obs(EVENT_TYPE.VIEWER_CLOSED); }

  /** Fires when a default form (form viewer, tile viewer, row tooltip) is being built; assign `columns` to control its fields. */
  get onFormCreating(): rxjs.Observable<ColumnsArgs> { return __obs(EVENT_TYPE.FORM_CREATING); }

  /** You can use it to dynamically add panes for the context panel */
  get onAccordionConstructed(): rxjs.Observable<Accordion> { return __obs(EVENT_TYPE.ACCORDION_CONSTRUCTED); }

  /** Occurs when a package is successfully loaded. */
  get onPackageLoaded(): rxjs.Observable<Package> { return __obs(EVENT_TYPE.PACKAGE_LOADED); }

  /** You can use it to override the default implementation of file import. */
  get onFileImportRequest(): rxjs.Observable<EventData<FileImportArgs>> { return __obs(EVENT_TYPE.FILE_IMPORT_REQUEST); }

  /** Occurs when files are dragged into the application window, before the platform shows its
   * drop overlay. Call {@link EventData.preventDefault} to suppress the overlay and handle the
   * drop yourself (attach your own DOM `dragover`/`drop` handlers to your view). */
  get onFileDragEnter(): rxjs.Observable<EventData> { return __obs(EVENT_TYPE.FILE_DRAG_ENTER); }

  /** Occurs when an entity is shared with users or groups via the share dialog. */
  get onEntityShared(): rxjs.Observable<Entity> { return __obs(EVENT_TYPE.ENTITY_SHARED); }

  /** Fires when a link inside any grid cell is clicked; `args.gridCell` and `args.link`. */
  get onGridCellLinkClicked(): rxjs.Observable<EventData<GridCellArgs>> {return __obs(EVENT_TYPE.GRID_CELL_LINK_CLICKED); }

  /** Fires when a node is added to the Browse tree — the hook for decorating or extending it. */
  get onBrowseNodeCreated(): rxjs.Observable<TreeViewNode> {
    return __obs<TreeViewNode>(EVENT_TYPE.TREE_VIEW_NODE_ADDED).pipe(filter(n => n.rootNode.tag == 'Browse' ));
  }

  /** Every log message the client produces (debug, info, warning, error, audit, usage). */
  get onLog(): Observable<LogMessage> { return api.grok_Logger_OnLog(); }

  /** Messages the server pushes over the web socket; `eventType` names the message kind, `message` carries the payload. */
  get onServerMessage(): Observable<IServerMessageEventArgs> { return __obs(EVENT_TYPE.SERVER_MESSAGE); }
}


/** Subscription to an event stream. Call [cancel] to stop listening. */
export class StreamSubscription {
  private dart: any;
  constructor(dart: any) {
    this.dart = dart;
  }

  unsubscribe(): void { this.cancel(); }

  cancel(): void { api.grok_Subscription_Cancel(this.dart); }
}

/** Descriptor for a named event that can be fired on an {@link EventBus}.
 * Wraps a Dart `EventType<T>` instance. */
export class EventType {
  public dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  /** Internal event identifier, e.g. `'d4-scatterplot-point-clicked'`. */
  get name(): string { return api.grok_EventType_Get_Name(this.dart); }

  /** UI-facing event name, e.g. `'OnPointClicked'`. */
  get eventName(): string { return api.grok_EventType_Get_EventName(this.dart); }

  /** Human-readable description of the event. */
  get description(): string { return api.grok_EventType_Get_Description(this.dart); }
}

/** @see Event arguments. {@link args} contains event details.
 *  Sample: {@link https://public.datagrok.ai/js/samples/events/global-events}*/
export class EventData<TArgs = any> {
  public dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }


  get causedBy(): UIEvent {
    return api.grok_EventData_Get_CausedBy(this.dart);
  }

  /** Sender - typically, but not always, an HTML Element */
  get sender(): any {
    return toJs(api.grok_EventData_Get_Sender(this.dart));
  }

  /** Whether the default event handling is prevented. See also {@link preventDefault} */
  get isDefaultPrevented(): boolean {
    return api.grok_EventData_Get_IsDefaultPrevented(this.dart);
  }

  /** Prevents default handling. See also {@link isDefaultPrevented}.
   * Sample: {@link https://public.datagrok.ai/js/samples/events/prevented-event} */
  preventDefault(): void {
    api.grok_EventData_PreventDefault(this.dart);
  }

  /** Event details. */
  get args(): TArgs {
    let x = api.grok_EventData_Get_Args(this.dart);
    let result: any = {};
    for (const property in x)
      if (x.hasOwnProperty(property))
        result[property] = toJs(x[property]);
    return result;
  }
}

/** Arguments passed to drag-and-drop callbacks (see {@link DG.ui.makeDroppable}).
 * Wraps the Dart `DragDropArgs` handle exposed via the {@link GrokJsObject} mixin. */
export class DragDropArgs<T = any> {
  public dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  /** The object being dragged (e.g. `DG.Column`, `DG.DataFrame`, or an `HTMLElement`). */
  get dragObject(): T { return toJs(api.grok_DragDropArgs_Get_DragObject(this.dart)); }

  /** Source context of the drag (e.g. parent DataFrame for a column drag). */
  get dragSource(): any { return toJs(api.grok_DragDropArgs_Get_DragSource(this.dart)); }

  /** Type tag supplied by the drag source (e.g. `'column'`, `'row'`, `'markup'`). */
  get dragObjectType(): string { return api.grok_DragDropArgs_Get_DragObjectType(this.dart); }

  /** True when the drop should copy rather than move (Ctrl / Cmd held). */
  get copying(): boolean { return !!api.grok_DragDropArgs_Get_Copying(this.dart); }

  /** True when the drop should create a link rather than copy/move (Alt held). */
  get link(): boolean { return !!api.grok_DragDropArgs_Get_Link(this.dart); }

  /** Original drag-start event. */
  get event(): Event { return api.grok_DragDropArgs_Get_Event(this.dart); }

  /** Mouse-up event on the drop zone (set when the drop actually happens). */
  get dropEvent(): MouseEvent { return api.grok_DragDropArgs_Get_DropEvent(this.dart); }

  /** Element the drag originated from. */
  get dragFromElement(): Element | null { return api.grok_DragDropArgs_Get_DragFromElement(this.dart); }

  /** When true, further handling of the drop is suppressed. */
  get handled(): boolean { return api.grok_DragDropArgs_Get_Handled(this.dart); }
  set handled(v: boolean) { api.grok_DragDropArgs_Set_Handled(this.dart, v); }
}

/** Central event hub. */
export class EventBus {
  private _streams: Map<any, any>;

  constructor() {
    this._streams = new Map();
  }

  onEvent(type: string): rxjs.Observable<any> {
    let subject = this._getSubject(type);

    return new rxjs.Observable(function subscribe(observer) {
      subject.subscribe({
        next: (v: any) => observer.next(v),
        error: (err: any) => observer.error(err),
        complete: () => observer.complete()
      });
    });
  }

  _getSubject(type: string): any {
    if (!this._streams.has(type)) {
      let s = new rxjs.Subject();
      this._streams.set(type, s);
      return s;
    }

    return this._streams.get(type);
  }

  fire(type: string, data: any): void {
    let subject = this._getSubject(type);
    subject.next(data);
  }
}

/**
 * Wraps a Dart stream subscription as a JavaScript StreamSubscription.
 * @param dart - Dart subscription handle
 * @returns StreamSubscription wrapper
 * @internal */
export function _sub(dart: any): StreamSubscription {
  return new StreamSubscription(dart);
}

export interface MapChangeArgs<K, V> {
  source: any;
  change: string;
  key: K;
  value: V;
}

export interface ViewerArgs {
  viewer: Viewer;
}

export type FileImportArgs = {
  file: File,
  tables: DataFrame[]
  preventDefault: () => void
}

export interface ViewArgs {
  view: View;
}

export interface ViewChangeArgs {
  previous: View;
  current: View;
}

export interface BrowseTreeRefreshArgs {
  /** Which ribbon button ran: `refresh` (Refresh tree) or `find-path` (Locate current object). */
  reason: 'refresh' | 'find-path';
}

export interface CellRangeArgs {
  column: Column;
  indexes: Int32Array | number[];
}

export interface RowChangeArgs {
  previousRow: number;
  currentRow: number;
}

export interface ColumnChangeArgs {
  previous: Column;
  current: Column;
}

export interface CellChangeArgs {
  previous: Cell;
  current: Cell;
}

export class ColumnsArgs extends EventData {
  get columns(): Column[] {
    return toJs(api.grok_ColumnsArgs_Get_Columns(this.dart));
  }

  set columns(list: Column[]) {
    api.grok_ColumnsArgs_Set_Columns(this.dart, list);
  }
}

export interface GridCellArgs {
  gridCell: GridCell;
  link: string;
}

export interface DataFrameArgs {
  dataFrame: DataFrame;
}

export interface InputArgs {
  input: InputBase;
}

export interface PropertyChangeArgs {
  property: Property;
  object: any;
  newValue: any;
  oldValue: any;
}

export interface EventArgs {
  value: any;
  trigger: HTMLElement;
  event: UIEvent;
}

export type JsonPrimitive = string | number | boolean | null;
export type JsonObject = { [key: string]: JsonValue };
export type JsonArray = JsonValue[];
export type JsonValue = JsonPrimitive | JsonObject | JsonArray;

export interface IServerMessageEventArgs {
  eventType: string;
  message: any;
}
