/**
 * Base widget classes: TypedEventArgs, ObjectPropertyBag, Widget, DartWidget, DartWrapper.
 * @module widgets/base
 */

import {toDart, toJs} from "../wrappers";
import * as rxjs from "rxjs";
import {Subscription} from "rxjs";
import {observeStream} from "../events";
import {Func, Property, IProperty} from "../entities";
import {DataFrame} from "../dataframe";
import {Type, Callback} from "../const";
import {MapProxy} from "../proxies";
import {IDartApi} from "../api/grok_api.g";
// The .js suffix keeps webpack on the same module instance the DG.U2 barrel loads —
// an extensionless import resolves to the .ts twin and bundles a second Control.
import {Control} from "../u2core/index.js";
import type {PropertyChange, Scope, ObservableLike, IWidgetStatus, IControlState} from "../u2core/index.js";

declare let DG: any;
const api: IDartApi = (typeof window !== 'undefined' ? window : global.window) as any;


export class TypedEventArgs<TData> {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  /** Event type id */
  get type(): string {
    return api.grok_TypedEventArgs_Get_Type(this.dart);
  }

  /** Event payload, wrapped for JS. */
  get data(): TData {
    let data = api.grok_TypedEventArgs_Get_Data(this.dart);
    return toJs(data);
  }

  /** Event arguments. Only applies when data is EventData */
  get args(): {[key: string]: any} | null {
    // @ts-ignore
    if (!this.data?.dart)
      return null;

    // @ts-ignore
    return api.grok_EventData_Get_Args(this.data.dart);
  }
}


/**
 * A dynamic property bag that provides convenient access to an object's properties.
 *
 * This class uses a JavaScript Proxy to allow accessing properties directly by name:
 * ```typescript
 * viewer.props.showAxes = true;  // Instead of: viewer.setOptions({showAxes: true})
 * console.log(viewer.props.color);
 * ```
 *
 * The Proxy intercepts property access and routes it through the underlying
 * property system, which handles type conversion and validation.
 *
 * **Note**: Due to the dynamic Proxy nature, TypeScript cannot provide
 * compile-time type checking for property access. Use `getProperties()` to
 * discover available properties at runtime.
 *
 * @example
 * // Access viewer properties
 * const scatter = view.scatterPlot();
 * scatter.props.xColumnName = 'age';
 * scatter.props.yColumnName = 'weight';
 *
 * // Enumerate available properties
 * for (const prop of scatter.props.getProperties()) {
 *   console.log(prop.name, prop.propertyType);
 * }
 */
export class ObjectPropertyBag {
  /** The source object whose properties are being wrapped */
  source: any;
  /** The object the properties read and write: the look for core viewers, else the source */
  _target: any;

  constructor(source: any, x: any = null) {


    this.source = source;

    if (x == null)
      x = source;
    this._target = x;

    let props = this;

    const handler = {
      ownKeys(target: any) {
        return props.getProperties().map((p: Property) => p.name);
      },
      has(target: any, name: string) {
        return props.getProperties().find((p: Property) => p.name === name) !== undefined;
      },
      getOwnPropertyDescriptor(target: any, key: any) {
        return {
          enumerable: true,
          configurable: true
        };
      },
      set(target: any, name: string, value: any) {
        if (<any>x instanceof DartWidget)
          x = toDart(x);
        target.getProperty(name).set(x, value);
        return true;
      },
      get(target: any, name: any) {
        const own = ['__proto__', 'hasProperty', 'getProperty', 'getProperties',
          'get', 'set', 'setAll', 'apply', 'setDefault', 'resetDefault'];
        if (own.includes(name) || props.hasOwnProperty(name))
          // @ts-ignore
          return props[name];
        if (<any>x instanceof DartWidget)
          x = toDart(x);
        return target.getProperty(name)?.get(x);
      }
    }

    return new Proxy(this, handler);
  }

  /**
   * Gets the value of the specified property */
  get(propertyName: string): object {
    return this.getProperty(propertyName).get(this._target);
  }

  /**
   * Sets the value of the specified property */
  set(propertyName: string, propertyValue: object) {
    this.getProperty(propertyName).set(this._target, propertyValue);
  }

  /** Sets all properties according to the passed object containing key-value pairs */
  setAll(params: object) {
    for (const [k, v] of Object.entries(params))
      this.set(k, v);
  }


  /** Properties of the source object. */
  getProperties(): Property[] {
    return this.source.getProperties();
  }

  /** Gets property by name (case-sensitive). */
  getProperty(name: string): Property {
    let property = this.getProperties().find((p) => p.name === name);
    if (typeof property == 'undefined')
      throw `Property not found: ${name}`;
    return property;
  }


  /** Whether the source object has a property with this name (case-sensitive). */
  hasProperty(name: string): boolean {
    return this.getProperties().findIndex((p) => p.name === name) !== -1;
  }

  /** Sets the current state of viewer properties as the default configuration used to create new viewer
  * instances of this type. Equivalent to the "Pick Up / Apply | Set as Default" context menu command.
  * Read more about viewer commands: https://datagrok.ai/help/visualize/viewers/#common-actions
  * @param data indicates if data settings should be copied.
  * @param style indicates if style (non-data) settings should be copied.  */
  setDefault(data: boolean = false, style: boolean = true) {
    if (this.source instanceof DG.Viewer)
      api.grok_Viewer_Props_SetDefault(this.source.dart, data, style);
    else
      throw 'Call failed: object is not Viewer instance';
  }

  /** Sets the default value of one property for viewers of the specified type created from now on;
   * the value must be JSON-serializable. */
  static setDefaultProperty(viewerType: string, propertyName: string, propertyValue: unknown) {
    api.grok_Viewer_Props_SetDefaultProperty(viewerType, propertyName, propertyValue);
  }

  /** Clears the previously remembered default settings for viewers of this type. See also: [setDefault] */
  resetDefault() {
    if (this.source instanceof DG.Viewer)
      api.grok_Viewer_Props_ResetDefault(this.source.dart);
    else
      throw 'Call failed: object is not Viewer instance';
  }
}


export type {IEventType, IRectBounds, IInputStatus, IWidgetStatus, IControlState} from "../u2core/index.js";

/** What {@link Widget.addStatusProvider} contributes on every status read; `state` is merged key-wise
 * over the DOM-derived one. */
export type StatusProvider = () => Partial<Pick<IWidgetStatus, 'parts' | 'hitAreas' | 'values'>> &
  {state?: Partial<IControlState>};

/** Base class for controls that have a visual root and a set of properties. */
export class Widget<TSettings = any> extends Control {

  /** Widget type name; subclasses override it. */
  public get type(): string { return 'Unknown'; }

  /** Contains auxiliary information */
  public temp: any;

  /** Constructor function. No parameters, returns [Widget]. */
  factory: Func | null = null;

  protected _properties: Property[] = [];
  protected _functions: Func[] = [];
  /** Property bag over this widget's properties; read and write them by name. */
  props: TSettings & ObjectPropertyBag; //ObjectPropertyBag;
  /** Subscriptions cancelled when the widget is detached. */
  subs: Subscription[];
  dart: any;
  /** Whether {@link detach} has been called. */
  isDetached: boolean = false;


  constructor(widgetRoot: HTMLElement) {
    super(widgetRoot);
    // @ts-ignore
    this.props = new ObjectPropertyBag(this);
    this.subs = [];
    this.getProperties = this.getProperties.bind(this);
    this.temp = {};
  }

  /** Returns all currently active widgets. */
  static getAll(): Widget[] {
    return api.grok_Widget_GetAll();
  }

  /** Finds existing widget from its visual root. */
  static find(root: Element): Widget | null {
    return api.grok_Widget_FromRoot(root);
  }

  /** Registers a cleanup function to run when [element] is killed — i.e. when its host
   * view or pane closes. Also marks the element so the kill-walk can find it. */
  static registerCleanup(element: Element, cleanup: Callback): void {
    api.grok_Widget_RegisterCleanup(element, cleanup);
  }

  /** The Dart handle of this widget, created on first use. */
  toDart() {
    if (this.dart == null)
      this.dart = api.grok_Widget_Wrap(this);
    return this.dart;
  }

  /** Registers a subscription to an external event. */
  sub(subscription: Subscription): void {
    this.subs.push(subscription);
  }


  /** Sets each key of `properties` as the property of that name; returns this widget. */
  apply(properties: object): Widget {
    for (let name of Object.keys(properties))
      if (typeof name !== 'undefined')
        // @ts-ignore
        this.props[name] = properties[name];

     //this.props.apply(properties);
    return this;
  }

  /** A widget wrapper minted inside somebody's effect scope must not be auto-disposed with it. */
  protected get ambientAdoption(): boolean { return false; }

  /** Every property {@link getProperties} declares is a bind step, read and written on
   * {@link propertyTarget}. */
  get propertyTier(): boolean { return true; }

  /** Returns all properties of this widget: the meta-generated ones plus {@link addProperty}'s. */
  getProperties(): Property[] { return (super.getProperties() as Property[]).concat(this._properties); }

  /** Functions that are applicable to this particular widget.
    Used in the UI to display context actions, and for the AI integrations. */
  getFunctions(): Func[] { return this._functions;  }

  /** Gets called when viewer's property is changed.
   * @param property - or null, if multiple properties were changed. */
  onPropertyChanged(property: Property | null): void { this._notifyPropertyChange(property); }

  /** Dart handles of the properties that have one. */
  getDartProperties(): any[] {
    return this.getProperties().filter((p) => p.dart != null).map((p) => p.dart);
  }

  /** Called when the rows the widget shows change; override to refresh. */
  sourceRowsChanged(): void {};

  /** Called when a DataFrame is attached; override to bind data. */
  onFrameAttached(dataFrame: DataFrame): void {
    if (this.props.hasProperty('dataFrame'))
      this.props.set('dataFrame', dataFrame);
  }

  /** Parent widget up the DOM tree, or null. */
  get parent(): Widget | null { return api.grok_Widget_Get_Parent(this.toDart()); }

  /** Parent widget up the DOM tree, or null. */
  get children(): Widget[] { return api.grok_Widget_Get_Children(this.toDart()); }

  /** Gets called when a widget is detached and will no longer be used. Typically used for unsubscribing from events.
   * Be sure to call super.detach() if this method is overridden.  */
  detach(): void {
    this._u2.detaching = true;
    this.subs.forEach((s) => s.unsubscribe());
    this.isDetached = true;
    this._u2.scope?.dispose();
    // A detached widget must stop showing up in Widget.getAll(): drop the Dart
    // wrapper {@link toDart} registered. Dart-owned widgets ({@link DartWidget})
    // keep their registration - it belongs to the Dart lifecycle - except a grid
    // or viewer no table view owns, which is killed.
    if (this.dart != null)
      api.grok_Widget_Unregister(this.dart);
  }

  protected _scopeMinted(_scope: Scope): void { this._wireLifecycle(); }

  protected _wireLifecycle(): void {
    this._wireJsLifecycle();
  }

  /** JS-owned lifecycle: disposing the scope detaches the widget, and vice versa. */
  protected _wireJsLifecycle(): void {
    this.scope.own(() => {
      if (!this.isDetached && !this._u2.detaching)
        this.detach();
    });
  }

  /** Dart-owned lifecycle: the platform kill disposes the scope, and disposing the scope
   * kills the widget through the kill-walk. */
  protected _wireDartLifecycle(): void {
    const root = this.root;
    api.grok_Widget_RegisterCleanup(root, () => {
      this._u2.platformKilled = true;
      this.scope.dispose();
    });
    this.scope.own(() => {
      if (!this._u2.platformKilled)
        api.grok_Widget_Kill(root);
    });
  }

  /** Notifies the property tier. Called from both the {@link addProperty} setter (overrides that skip
   * super would otherwise lose `props.x =` writes) and {@link onPropertyChanged} (direct calls);
   * the double notify collapses into one microtask refresh. */
  protected _notifyPropertyChange(p: Property | null): void {
    for (const next of this._u2.propertyChangeListeners ?? [])
      next(p?.name ?? null);
  }

  protected _ownPropertyChanges(): ObservableLike<PropertyChange> {
    return {
      subscribe: (next: (x: PropertyChange) => void) => {
        const listeners = this._u2.propertyChangeListeners ??= new Set();
        listeners.add(next);
        return {unsubscribe: () => listeners.delete(next)};
      },
    };
  }

  protected propertyChanges(): ObservableLike<PropertyChange> {
    return this._ownPropertyChanges();
  }

  /** Registers an property with the specified type, name, and defaultValue.
   *  @see Registered property gets added to {@link properties}.
   *  Returns default value, thus allowing to combine registering a property with the initialization
   *
   *  `options.get`/`options.set` override how the property reads/writes (instead of the default
   *  `fieldName` field access); the change notification ({@link onPropertyChanged}) always fires
   *  on write, and a `{get}`-only options yields a custom read with the default `fieldName` write.
   *
   * @param defaultValue */
  addProperty(propertyName: string, propertyType: Type, defaultValue: any = null, options: { [key: string]: any } & IProperty | null = null): any {
    const fieldName = options?.fieldName ?? propertyName;

    let obj = this;
    // @ts-ignore
    let p: Property = Property.create(propertyName, propertyType, (_) => obj[fieldName], function (_: any, x: any) {
      // @ts-ignore
      obj[fieldName] = x;
      obj._notifyPropertyChange(p);
      obj.onPropertyChanged(p);
    }, defaultValue);

    if (options !== null) {
      if (options.get)
        p.get = options.get;
      if (options.set) {
        const custom = options.set;
        p.set = function (t: any, x: any) {
          custom(t, x);
          obj._notifyPropertyChange(p);
          obj.onPropertyChanged(p);
        };
      }
      for (let key of Object.keys(options))
        if (key != 'fieldName' && key != 'get' && key != 'set')
          api.grok_PropMixin_SetPropertyValue(p.dart, key, options[key]);
    }

    this._properties.push(p);
    return p.defaultValue;
  }

  /** Observes events with the specified eventId: what {@link fireEvent} raises and, for an id, the DOM
   * events of that name on the root — as on every u2 `Control`. */
  onEvent(eventId: string | null = null): rxjs.Observable<any> {
    return new rxjs.Observable((subscriber) => {
      const subscription = Control.prototype.onEvent.call(this, eventId).subscribe((x) => subscriber.next(x));
      return () => subscription.unsubscribe();
    });
  }

  /** Returns the widget's runtime structure for automated testing and introspection; `state` is read off
   * the DOM (kind, label, enabled, visible, focused …), then merged with what providers contribute. */
  getWidgetStatus(): IWidgetStatus {
    const status: IWidgetStatus = this.dart == null ?
      {parts: {}, hitAreas: {}, shortcuts: {}, events: [], description: null, error: null} :
      api.grok_Widget_GetWidgetStatus(this.dart);
    let state: IControlState;
    try {
      state = {...this.getState(), kind: this.root.dataset.u2 ?? this.type};
    }
    catch (_) {
      state = {kind: this.type} as IControlState;
    }
    status.state = state;
    if (this.dart == null)
      return status;
    for (const provider of Object.values(api.grok_Widget_Get_StatusProviders(this.dart)) as StatusProvider[]) {
      const extra = provider();
      Object.assign(status.parts, extra.parts);
      Object.assign(status.hitAreas, extra.hitAreas);
      status.values = {...status.values, ...extra.values};
      if (extra.state !== undefined)
        status.state = {...status.state, ...extra.state};
    }
    return status;
  }

  /** Adds live parts, hit areas and readings to this widget's status. Providers run in registration
   * order on every read; an existing name is replaced in place, and later providers override earlier
   * entries. Coordinates use the widget's own hit-area system. Detaching the widget removes all
   * providers. A subclass that overrides {@link getWidgetStatus} composes with `super.getWidgetStatus()`.
   * @param name Stable name of the component contributing the status.
   * @param provider Computes the contribution each time the status is requested.
   * @example
   * widget.addStatusProvider('selection', () => ({values: {'selected rows': table.selection.trueCount}}));
   * console.log(widget.getWidgetStatus().values?.['selected rows']);
   * widget.removeStatusProvider('selection');
   * see samples/grid/custom-renderer-status*/
  addStatusProvider(name: string, provider: StatusProvider): void {
    api.grok_Widget_Get_StatusProviders(this.toDart())[name] = provider;
  }

  /** Removes the status contribution registered under name; an absent name is a no-op.
   * @param name The name passed to {@link addStatusProvider}.
   * @example
   * widget.removeStatusProvider('selection');
   * see samples/grid/custom-renderer-status */
  removeStatusProvider(name: string): void {
    if (this.dart != null)
      delete api.grok_Widget_Get_StatusProviders(this.dart)[name];
  }

  /** Creates a new widget from the root element. */
  static fromRoot(root: HTMLElement): Widget {
    return new Widget(root);
  }
}


/** JS wrapper for the widget implemented in Dart. */
export class DartWidget extends Widget {
  constructor(dart: any) {
    super(api.grok_Widget_Get_Root(dart));
    this.dart = dart;
    this.temp = new MapProxy(api.grok_Widget_Get_Temp(this.dart));
  }

  /** Type name the Dart widget reports. */
  get type(): string { return api.grok_Widget_Get_Type(this.dart); }
  /** Visual root of the Dart widget. */
  get root(): HTMLElement { return api.grok_Widget_Get_Root(this.dart); }
  /** The Dart handle: properties are read from and written to the Dart widget. */
  get propertyTarget(): unknown { return this.dart; }
  protected _wireLifecycle(): void { this._wireDartLifecycle(); }
  /** Properties of the Dart widget. */
  getProperties(): Property[] { return toJs(api.grok_PropMixin_GetProperties(this.dart)); }
  /** Functions applicable to the Dart widget, as the context menu and the AI assistant see them. */
  getFunctions(): Func[] { return toJs(api.grok_Widget_GetFunctions(this.dart)); }
  /** AI briefing of the underlying Dart widget. */
  get aiDescription(): string | null {
    const f = (api as any).grok_Widget_Get_AIDescription;
    return f ? (f(this.dart) ?? null) : null;
  }

  set aiDescription(x: string | null) {
    const f = (api as any).grok_Widget_Set_AIDescription;
    if (f)
      f(this.dart, x);
  }

  /** The platform's events of that id only: the u2 + DOM merge of {@link Widget.onEvent} would mint a
   * scope, and register a Dart cleanup, for every `toJs` wrapper subscribed through. */
  onEvent(eventId: string | null = null): rxjs.Observable<any> {
    if (eventId === null)
      return rxjs.EMPTY;
    return observeStream(api.grok_Widget_OnEvent(this.dart, eventId));
  }
}


export class DartWrapper {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }
}
