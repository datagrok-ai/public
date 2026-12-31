import {paramsToJs, toDart, toJs} from "./wrappers";
import {Type} from "./const";
import {Entity, Func, Property, User, ProgressIndicator} from "./entities";
import type { InputBase} from "./widgets";
import {_toIterable} from "./utils_convert";
import {MapProxy} from "./proxies";
import {Observable} from "rxjs";
import {__obs, StreamSubscription} from "./events";
import * as rxjs from "rxjs";
import dayjs from "dayjs";
import {IDartApi} from "./api/grok_api.g";
import {ViewBase} from "./views/view";
import {Logger} from "./logger";
import * as ui from '../ui';
declare let grok: any;
declare let DG: any;
const api: IDartApi = (typeof window !== 'undefined' ? window : global.window) as any;



const FuncCallParamMapProxy = new Proxy(class {
    dart: any;
    input: boolean;
    constructor(dart: any, input: boolean) {
      this.dart = dart;
      this.input = input;
    }
    keys(): Iterable<any> {
      return _toIterable(this.input ? api.grok_Func_InputParamMap_Keys(this.dart) : api.grok_Func_OutputParamMap_Keys(this.dart));
    }
    values() {
      return _toIterable(this.input ? api.grok_Func_InputParamMap_Values(this.dart) : api.grok_Func_OutputParamMap_Values(this.dart));
    }
    * [Symbol.iterator] () {
      for (let key of this.keys()) {
        const value = DG.toJs(this.input ? api.grok_Func_InputParamMap_Get(this.dart, key) : api.grok_Func_OutputParamMap_Get(this.dart, key));
        yield [key, value];
      }
    }
    entries() {
      return this;
    }
    forEach(callback: (key: string, value: any) => void) {
      for (const [key, value] of this) {
        callback(key, value);
      }
    }
    delete(key: string) {
      return DG.toJs(this.input ? api.grok_Func_InputParamMap_Delete(this.dart, key) : api.grok_Func_OutputParamMap_Delete(this.dart, key));
    }
    get(key: any) {
      return DG.toJs(this.input ? api.grok_Func_InputParamMap_Get(this.dart, key) : api.grok_Func_OutputParamMap_Get(this.dart, key));
    }
    has(key: string) {
      return this.input ? api.grok_Func_InputParamMap_Has(this.dart, key) : api.grok_Func_OutputParamMap_Has(this.dart, key);
    }
    set(key: string, value: any) {
      this.input ? api.grok_Func_InputParamMap_Set(this.dart, key, DG.toDart(value)) : api.grok_Func_OutputParamMap_Set(this.dart, key, DG.toDart(value));
      return this;
    }
    clear() {
      this.input ? api.grok_Func_InputParamMap_Clear(this.dart) : api.grok_Func_OutputParamMap_Clear(this.dart);
    }
    size() {
      return DG.toJs(this.input ? api.grok_Func_InputParamMap_Size(this.dart) : api.grok_Func_OutputParamMap_Size(this.dart));
    }
  }, {
    construct(target, args) {
      // @ts-ignore
      return new Proxy(new target(...args), {
        get: function (target: any, prop: string) {
          const val = target[prop];
          const isMethod = typeof val === 'function' &&
            (typeof prop !== 'string' || ['get', 'set', 'has', 'keys'].includes(prop) || !target.has(prop));
          if (isMethod) {
            return function (...args :string[]) {
              return val.apply(target, args);
            };
          } else {
            return DG.toJs(target.input ? api.grok_Func_InputParamMap_Get(target.dart, prop) : api.grok_Func_OutputParamMap_Get(target.dart, prop));
          }
        },
        set: function (target, prop: string, value) {
          target.input ? api.grok_Func_InputParamMap_Set(target.dart, prop, DG.toDart(value)) : api.grok_Func_OutputParamMap_Set(target.dart, prop, DG.toDart(value));
          return true;
        },
        deleteProperty: function (target, prop: string) {
          target.input ? api.grok_Func_InputParamMap_Delete(target.dart, DG.toDart(prop)) : api.grok_Func_OutputParamMap_Delete(target.dart, DG.toDart(prop));
          return true;
        },
        has: function (target, prop: string) {
          return target.input ? api.grok_Func_InputParamMap_Has(target.dart, DG.toDart(prop)) : api.grok_Func_OutputParamMap_Has(target.dart, DG.toDart(prop));
        },
        getOwnPropertyDescriptor(target, prop) {
          return {
            enumerable: true,
            configurable: true
          };
        },
        ownKeys: function (target) {
          return Array.from(target.keys());
        }
      });
    }
  }
);


export interface IFunctionRegistrationData {
  signature: string;    // int foo(string bar) or ({int x, int y}) foo(string bar) for multiple outputs
  run: (...args: any[]) => any;
  tags?: string;        // comma-separated tags
  isAsync?: boolean;    // whether is can be called synchronously
  namespace?: string;
  /** Function options (the meta annotations) as key-value pairs. */
  options?: {[key: string]: string};
}


export interface IFunctionCallOptions {
  /** Function call context. */
  context: Context;

  /** Specifies if this call could be cached, even if the parent function/connection is not. */
  cacheable?: boolean;

  /** Whether Func.beforeCommandExecuted and afterCommandExecuted events are fired. */
  reportable?: boolean;

  progress?: ProgressIndicator;
}


/** Grok functions */
export class Functions {

  /** Controls client caching. */
  get clientCache(): ClientCache { return new ClientCache(); }

  /** Registers a function globally. */
  register(func: IFunctionRegistrationData): Func {
    return new Func(api.grok_RegisterFunc(func));
  }

  /** Registers a function of one parameter of the specified [type]. It is offered for matching
   * objects in context menus and in the "Actions" pane; [check] is an optional applicability predicate. */
  registerParamFunc(name: string, type: Type | (string & {}), run: (x: any) => any, check: ((x: any) => boolean) | boolean | null = null, description: string | null = null): void {
    api.grok_RegisterParamFunc(name, type, run, check, description);
  }

  /** Calls the function [name] (namespace-qualified, such as `'Chem:SmilesToMw'`) with the named
   * [parameters], loading the owning package first if necessary.
   * The result depends on the number of declared outputs: exactly one output resolves to that value
   * (for instance a DataFrame); several outputs resolve to an object keyed by output name
   * (`res.result1`, `res.result2`); no outputs resolve to `undefined`.
   * An output declared with `action: join(table)` is joined into that input table, and the call returns it
   * emptied. To get the result and leave the input unchanged, prepare the call, set
   * `call.setAuxValue('addColumn', false)`, and read `call.getOutputParamValue()` after `await call.call()`.
   * With [showProgress], the call is shown in the task bar until it ends, unless [progress] is given.
   * @example
   * const mw = await grok.functions.call('Chem:SmilesToMw', {smiles: 'CCO'}); */
  async call(name: string, parameters: object = {}, showProgress: boolean = false, progress: ProgressIndicator | null = null): Promise<any> {
    const taskBar = showProgress && !progress ? DG.TaskBarProgressIndicator?.create(name) ?? null : null;
    try {
      return toJs(await api.grok_CallFunc(name, parameters, showProgress, toDart(progress ?? taskBar)));
    }
    finally {
      taskBar?.close();
    }
  }

  /** Evaluates a GrokScript expression (or a bare function name) in [context] and returns the result;
   * for a bare function name that is the {@link Func} itself (see {@link find}). */
  async eval(name: string, context?: Context): Promise<any> {
    return toJs(await api.grok_EvalFunc(name, context?.dart));
  }

  parse(command: string, safe: boolean = true): any {
    return toJs(api.grok_Parse_Command(command, safe));
  }

  handleOuterBracketsInColName(name: string, escape: boolean): string {
    return api.grok_ColumnName_HandleOuterBrackets(name, escape);
  }

 /** Returns a function with the specified name, or throws an error if
   * there is no such function. See also {@link find}. */
  async get(name: string): Promise<Func> {
    let f = await this.find(name);
    if (!f)
      throw `Function not found: "${name}"`;
    return f;
  }

  /** Returns a function with the specified name, or null if not found.
   * See also {@link find}. */
  async find(name: string): Promise<Func | null> {
    try {
      const f = await this.eval(name);
      return (f instanceof Func) ? f : null;
    }
    catch (e) {
      console.warn(`Function "${name}" is not found:`, e);
      return null;
    }
  }

  /** Synchronously evaluates a GrokScript expression.
   * When {@link variables} is provided, the expression is evaluated over a fresh context
   * built from that map only (shell variables are not visible); when omitted, it is
   * evaluated over the shell context, as before. */
  scriptSync(s: string, variables?: {[name: string]: any}): any {
    return toJs(api.grok_ScriptSync(s, variables));
  }

  getCurrentCall(): FuncCall {
    return toJs(api.grok_GetCurrentCall());
  }

  get onBeforeRunAction(): Observable<FuncCall> { return __obs('d4-before-run-action'); }
  get onAfterRunAction(): Observable<FuncCall> { return __obs('d4-after-run-action'); }
  get onParamsUpdated(): Observable<FuncCall> { return __obs('d4-func-call-output-params-updated'); }
}


/** Client caching service that caches results of function invocations and stores
 * them in the IndexedDb. */
export class ClientCache {

  /** Clears cache content. */
  clear(metaId?:string): Promise<void> { return api.grok_ClientCache_Clear(metaId); }

  /** Starts client function caching service. */
  start(): Promise<void> { return api.grok_ClientCache_Start(); }

  /** Stops client function caching service. */
  stop(): void { api.grok_ClientCache_Stop(); }

  /** Removes expired records. Normally, Datagrok does it automatically when needed. */
  cleanup(): Promise<void> { return api.grok_ClientCache_Cleanup(); }

  /** Returns the number of cached records. */
  getRecordCount(): Promise<number> { return api.grok_ClientCache_GetRecordCount(); }

  /** Indicates whether the caching service is running. */
  get isRunning() { return api.grok_ClientCache_Get_IsRunning(); }
}


/** Represents a parameter of a function. */
export class FuncCallParam {
  readonly dart: any;

  /** Auxiliary data used for storing additional information associated with this parameter (a {@link MapBag}: indexed access plus the map methods; typed `any` so it can be cast to a package's own shape). */
  public aux: any;

  constructor(dart: any) {
    this.dart = dart;
    this.aux = new MapProxy(api.grok_FuncCallParam_Get_Aux(this.dart));
  }

  get name(): string { return this.property.name; }

  get value(): any { return toJs(api.grok_FuncCallParam_Get_Value(this.dart)); }

  /** Property (metadata) of this parameter: name, type, options. */
  get property(): Property { return toJs(api.grok_FuncCallParam_Get_Param(this.dart)); }

  processOutput(): void {
    api.grok_FuncCallParam_ProcessOutput(this.dart);
  }

  get onChanged(): Observable<any> {
    let object = this.dart;
    return rxjs.fromEventPattern(
      function (handler) {
        return api.grok_FuncCallParam_OnChanged(object, function (x: any) {
          handler(toJs(x));
        });
      },
      function (handler, dart) {
        new StreamSubscription(dart).cancel();
      }
    );
  }
}


export class Context {
  readonly dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  static create(): Context {
    return toJs(api.grok_Context_Create());
  }

  static cloneDefault(): Context {
    return toJs(api.grok_Context_CloneDefault());
  }

  setVariable(name: string, value: any): void {
    api.grok_Context_Set_Variable(this.dart, name, toDart(value));
  }

  getVariable(name: string): any {
    return toJs(api.grok_Context_Get_Variable(this.dart, name));
  }
}

type FuncCallParams = {
  [name: string]: FuncCallParam;
} & { values(): FuncCallParam[]; }

/** Represents a function call
 * {@link https://datagrok.ai/help/datagrok/concepts/functions/function-call}
 * */
export class FuncCall extends Entity {
  declare readonly dart: any;

  /** Named input values. See {@link inputParams} for parameter metadata. */
  public inputs: {[name: string]: any};

  /** Named output values. See {@link outputParams} for parameter metadata. */
  public outputs: {[name: string]: any};

  /** Input parameter metadata. See {@link inputs} for parameter values. */
  public inputParams: FuncCallParams;

  /** Output parameter metadata. See {@link outputs} for parameter values. */
  public outputParams: FuncCallParams;

  /** Auxiliary data associated with this call, not part of the parameters (a {@link MapBag}: indexed access plus the map methods; typed `any` so it can be cast to a package's own shape). */
  public aux: any;
  /** Call options as key-value pairs (a {@link MapBag}: indexed access plus the map methods; typed `any` so it can be cast to a package's own shape). */
  public options: any;

  constructor(dart: any) {
    super(dart);
    // @ts-ignore
    this.inputs = new FuncCallParamMapProxy(this.dart, true);
    // @ts-ignore
    this.outputs = new FuncCallParamMapProxy(this.dart, false);
    // @ts-ignore
    this.inputParams = new MapProxy(api.grok_FuncCall_Get_Params(this.dart, true));
    // @ts-ignore
    this.outputParams = new MapProxy(api.grok_FuncCall_Get_Params(this.dart, false));

    this.aux = new MapProxy(api.grok_FuncCall_Get_Aux(this.dart));
    this.options = new MapProxy(api.grok_FuncCall_Get_Options(this.dart));
  }

  /** Function this call is associated with. */
  get func(): Func { return toJs(api.grok_FuncCall_Get_Func(this.dart)); }
  set func(func: Func) { api.grok_FuncCall_Set_Func(this.dart, func.dart); }

  /** The call this one was made from, or null for a top-level call. */
  get parentCall(): FuncCall { return toJs(api.grok_FuncCall_Get_ParentCall(this.dart)); }
  set parentCall(c: FuncCall) { api.grok_FuncCall_Set_ParentCall(this.dart, c.dart); }

  private static _toDayjs(ms: number | null): dayjs.Dayjs { return (ms == null ? null : dayjs(ms))!; }

  /** When the call started, or null when it has not. */
  get started(): dayjs.Dayjs { return FuncCall._toDayjs(api.grok_FuncCall_Get_Started(this.dart)); }

  set started(value: dayjs.Dayjs) {
    if (!(dayjs.isDayjs(value) || value == null))
      value = dayjs(value);
    api.grok_FuncCall_Set_Started(this.dart, value?.valueOf());
  }

  /** When the call finished, or null when it has not. */
  get finished(): dayjs.Dayjs { return FuncCall._toDayjs(api.grok_FuncCall_Get_Finished(this.dart)); }

  /** Execution status: `Created`, `Running`, `Completed`, `Error`, or `Canceled`. */
  get status(): string { return api.grok_FuncCall_Get_Status(this.dart); }
  set status(newStatus: string) { api.grok_FuncCall_Set_Status(this.dart, newStatus)}
  /** Whether the call was made ad hoc (not persisted in the history). */
  get adHoc(): boolean { return api.grok_FuncCall_Get_AdHoc(this.dart); }
  set adHoc(a: boolean) { api.grok_FuncCall_Set_AdHoc(this.dart, a); }

  /** The user who made the call. */
  override get author(): User { return toJs(api.grok_FuncCall_Get_Author(this.dart)); }

  /** Logger whose records are attached to this call. */
  get debugLogger(): Logger { return new Logger(undefined, {dartLogger: api.grok_FuncCall_Get_DebugLogger(this.dart)}); }

  /** Returns function call parameter value */
  getParamValue(name: string): any {
    return toJs(api.grok_FuncCall_Get_Param_Value(this.dart, name));
  }

  /** Function call execution context. */
  get context(): Context { return toJs(api.grok_FuncCall_Get_Context(this.dart)); }
  set context(context: Context) { api.grok_FuncCall_Set_Context(this.dart, context.dart); }

  /** Error message, if this call resulted in an exception, or null. */
  get errorMessage(): string | null { return api.grok_FuncCall_Get_ErrorMessage(this.dart); }

  /** Returns the first output parameter value, or null. */
  getOutputParamValue(): any {
    return toJs(api.grok_FuncCall_Get_Output_Param_Value(this.dart));
  }

  /** Sets an auxiliary value on this call (see {@link aux}). `addColumn` set to false before the call keeps an
   * output declared with `action: join(table)` in the call's result instead of moving it into that table. */
  setAuxValue(name: string, value: any): void {
    api.grok_FuncCall_Set_Aux_Value(this.dart, name, toDart(value));
  }

  /** Sets the input parameter value; same as `inputs[name] = value`. */
  setParamValue(name: string, value: any): void {
    api.grok_FuncCall_Set_Param_Value(this.dart, name, toDart(value));
  }

  /** Evaluates the parameter's `choices` source (GrokScript evaluation stays Dart-side).
   * Keys of `values` and `lookup` are stringified choice keys. `dependsOn` names the params
   * whose change should re-trigger the evaluation. `lookup` is null unless the parameter
   * has `propagateChoice: all`. */
  async evalParamChoices(name: string): Promise<{items: string[], values: {[key: string]: any},
      lookup: {[key: string]: {[column: string]: any}} | null, dependsOn: string[]}> {
    return toJs(await api.grok_FuncCall_EvalParamChoices(this.dart, name));
  }

  /** Evaluates the parameter's `suggestions` source for the typed text — both the Dart and
   * the u2 editors now receive what the user typed. Keys of `tooltips` are stringified. */
  async evalParamSuggestions(name: string, text: string): Promise<{items: string[], tooltips: {[key: string]: string}}> {
    return toJs(await api.grok_FuncCall_EvalParamSuggestions(this.dart, name, text));
  }

  /** Evaluates the parameter's computed `default` command and returns the value.
   * Evaluation failures reject the returned promise. */
  async evalParamDefault(name: string): Promise<any> {
    return toJs(await api.grok_FuncCall_EvalParamDefault(this.dart, name));
  }

  /** Runs the parameter's named `validators:` against its CURRENT value in the call
   * (resolution and evaluation stay Dart-side; passing validators are omitted). */
  async evalParamValidators(name: string): Promise<{message: string, isError: boolean,
      isHelper: boolean}[]> {
    return toJs(await api.grok_FuncCall_EvalParamValidators(this.dart, name));
  }

  /** Executes the function call. The promise rejects when the function fails; with [showProgress],
   * the error is also shown in a balloon. With `receiveOnly`, the dataframes a server call streams back are
   * received but not decoded: each output is a dataframe with their row count and no columns (d42 results; others
   * are decoded), and the call is not cached. For load generators, which need the server's work and the transfer,
   * not the tables. */
  async call(showProgress: boolean = false, progress?: ProgressIndicator,
      options?: {processed?: boolean, report?: boolean, receiveOnly?: boolean}): Promise<FuncCall> {
    if (!options?.receiveOnly) {
      await api.grok_FuncCall_Call(this.dart, showProgress, toDart(progress), options?.processed, options?.report);
      return this;
    }
    // Through the call, not this.aux: serializing the call replaces its aux map.
    this.setAuxValue('receiveOnly', true);
    try {
      await api.grok_FuncCall_Call(this.dart, showProgress, toDart(progress), options?.processed, options?.report);
    } finally {
      this.setAuxValue('receiveOnly', null);
    }
    return this;
  }

  /** Requests cancellation of a running call; does not wait for the server to stop it. */
  async cancel(): Promise<void> {
    api.grok_FuncCall_Cancel(this.dart);
  }

  /** Executes the function call synchronously*/
  callSync(options?: {processed?: boolean, report?: boolean}): FuncCall {
    return api.grok_FuncCall_Call_Sync(this.dart, options?.processed, options?.report);
  }

  /** Shows the corresponding dialog (or view). */
  edit() { api.grok_FuncCall_Edit(this.dart); }

  /** Builds the standard input editor for this call and returns its root; see also {@link buildEditor}. */
  getEditor(condensed?: boolean, showTableSelectors?: boolean): Promise<HTMLDivElement> {
    return api.grok_FuncCall_Get_Editor(this.dart, condensed, showTableSelectors);
  }

  /** Builds the standard input editor into [root] and returns the inputs it created. */
  buildEditor(root: HTMLDivElement, options?: {condensed?: boolean, showTableSelectors?: boolean}): Promise<InputBase[]> {
    return api.grok_FuncCall_Build_Editor(this.dart, root, options?.condensed, options?.showTableSelectors);
  }

  /** Returns views with result. Should be called on succeeded FuncCall **/
  getResultViews(): ViewBase[] {
    const views: ViewBase[] = toJs(api.grok_FuncCall_GetOutputViews(this.dart));
    for (const view of views)
      ui.tools.waitForElementInDom(view.root).then(() => api.grok_View_OnAdded(view.dart));
    return views;
  }

  /** Makes a shallow copy. */
  clone(): FuncCall { return api.grok_FuncCall_Clone(this.dart); }
}

export function callFuncWithDartParameters<T>(f: (...params: any[]) => T, params: object, dartResult: boolean): T {
  try {
    let jsParams = paramsToJs(params);
    if (dartResult)
      return toDart(f.apply(null, jsParams));
    return f.apply(null, jsParams);
  }
  catch (e) {
    if (e instanceof Error)
      console.error(e.stack);
    throw (e);
  }
}
