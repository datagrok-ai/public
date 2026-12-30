import { DataFrame } from "./dataframe";
import {
  Credentials,
  DataConnection,
  DataJob,
  DataQuery,
  DockerContainer,
  Entity,
  Group,
  Model,
  Notebook,
  Project,
  Script,
  ScriptEnvironment,
  TableInfo,
  User,
  LogEvent,
  LogEventType,
  Package,
  UserSession,
  Property,
  FileInfo, ProjectOpenOptions, Func, UserReport, UserReportsRule, ViewLayout, ViewInfo, UserNotification,
  DomainSchema, EntityType,
} from './entities';
import { DockerImage } from "./api/grok_shared.api.g";
import {toJs, toDart} from "./wrappers";
import {_propsToDart} from "./utils_convert";
import {FuncCall} from "./functions";
import {IDartApi} from "./api/grok_api.g";
import { StickyMeta } from "./sticky_meta";
import {CsvImportOptions} from "./const";
import dayjs from 'dayjs';
import {DbInfo} from "./data";
import {
  DOMAIN_SYSTEM_COLUMNS,
  DomainAggregateRow,
  DomainAggregateSpec,
  DomainApplied,
  DomainApplyBody,
  DomainApplyPlan,
  DomainAuditEntry,
  DomainBatchOptions,
  DomainBatchReport,
  DomainBatchValidation,
  DomainDatetimeColumns,
  DomainDeleteReport,
  DomainCreateSchemaOptions,
  DomainDraft,
  DomainDraftRequest,
  DomainError,
  DomainFacetKind,
  DomainFacetResultOf,
  DomainFacetsSpec,
  DomainFilter,
  DomainGrant,
  DomainInsertResult,
  DomainNotFoundError,
  DomainOpResult,
  DomainOpResultFor,
  DomainPermission,
  DomainQueryBuilder,
  DomainQuerySpec,
  DomainReadScope,
  DomainRegisteredManifest,
  DomainRestoreResult,
  DomainRestrictError,
  DomainRowInsert,
  DomainAccess,
  DomainSavedFilterInfo,
  DomainSchemaAccess,
  DomainSchemaCreated,
  DomainSchemaDryRun,
  DomainSchemaValidation,
  DomainTableClientOptions,
  DomainTableInfo,
  DomainTableVersion,
  DomainTransactionOp,
  DomainUpdateReport,
  DomainUpdateResult,
  DomainValidationError,
  DomainRowAccess,
  DomainVersionConflictError,
  DOMAIN_ACCESS_COLUMNS,
  domainCall,
  retryOnVersionConflict,
  splitDomainTable,
} from './domains';
// Referenced from TSDoc only ({@link} on the relation expand/write and scope docs below).
import type {DomainCondition, DomainRelationLink, DomainSupport} from './domains';

const api: IDartApi = (typeof window !== 'undefined' ? window : global.window) as any;

export class ComponentBuildInfo {
  branch: string = '';
  commit: string = '';
  date: string = '';
  version: string = '';
}

/** Options of {@link FilesDataSource.list}. */
export interface FileListOptions {
  /** Descend into subfolders. */
  recursive?: boolean;
  /** Part of a file name or an extension, such as "csv". */
  pattern?: string | null;
}

/**
 * Exposes Datagrok's server-side functionality.
 *
 * See examples: {@link https://public.datagrok.ai/js/samples/dapi/projects-list}
 * */
export class Dapi {
  constructor() {
  }

  /** HTTP root for DAPI */
  get root(): string { return api.grok_Dapi_Root();  }
  set root(root: string) { api.grok_Dapi_Set_Root(root); }

  /** Session token */
  get token(): string { return api.grok_Dapi_Get_Token(); }
  set token(token: string | undefined) { api.grok_Dapi_Set_Token(token); }

  /** Token of a user to act AS until this is cleared.
   *
   * A browser session authenticates with the HttpOnly `auth` cookie, which script can
   * neither read nor overwrite, so assigning {@link token} same-origin changes nothing.
   * Set this to a token you already hold — a signup response, a service token — and it
   * travels in the `Authorization` header, which the server prefers over the cookie.
   * Always clear it in a `finally`; while it is set, every call runs as that user, except {@link fetchProxy}
   * and {@link DockerContainersDataSource.fetchProxy}: their `Authorization` header is for the target. */
  get impersonationToken(): string | null { return api.grok_Dapi_Get_ImpersonationToken(); }
  set impersonationToken(token: string | null) { api.grok_Dapi_Set_ImpersonationToken(token); }

  /** Retrieves entities from server by list of IDs */
  getEntities(ids: string[]): Promise<Entity[]> {
    return api.grok_Dapi_Entities_GetEntities(ids);
  }

  /** Entities API */
  get entities(): EntitiesDataSource {
    return new EntitiesDataSource(api.grok_Dapi_Entities());
  }

  /** Entity types API (`/api/entities/types`) - the types a sticky meta schema is attached to. */
  get entityTypes(): HttpDataSource<EntityType> {
    return new HttpDataSource(api.grok_Dapi_EntityTypes());
  }

  /** Data Queries API */
  get queries(): HttpDataSource<DataQuery> {
    return new HttpDataSource(api.grok_Dapi_Queries(), 'Function');
  }

  /** Functions API (finding functions and historical function calls) */
  get functions(): FuncsDataSource {
    return new FuncsDataSource(api.grok_Dapi_Functions());
  }

  /** Data Connections API (finding, saving, sharing data connections
   * and folders, getting database schemas) */
  get connections(): DataConnectionsDataSource {
    return new DataConnectionsDataSource(api.grok_Dapi_Connections());
  }

  /** Credentials API (search, saving, deleting credentials)  */
  get credentials(): CredentialsDataSource {
    return new CredentialsDataSource(api.grok_Dapi_Credentials());
  }

  /** Data Jobs API */
  get jobs(): HttpDataSource<DataJob> {
    return new HttpDataSource(api.grok_Dapi_Jobs(), 'Function');
  }

  /** Jupyter Notebooks API */
  get notebooks(): HttpDataSource<Notebook> {
    return new HttpDataSource(api.grok_Dapi_Notebooks());
  }

  /** Predictive Models API endpoint */
  get models(): ModelsDataSource {
    return new ModelsDataSource(api.grok_Dapi_Models());
  }

  /** Packages API endpoint */
  get packages(): HttpDataSource<Package> {
    return new HttpDataSource(api.grok_Dapi_Packages());
  }

  /** View Layouts API (getting applicable view layouts for a dataframe) */
  get layouts(): LayoutsDataSource {
    return new LayoutsDataSource(api.grok_Dapi_Layouts());
  }

  /** View Views API endpoint */
  get views(): ViewsDataSource {
    return new ViewsDataSource(api.grok_Dapi_Views());
  }

  /** Data Table Infos API (finding, uploading, deleting tables) */
  get tables(): TablesDataSource {
    return new TablesDataSource(api.grok_Dapi_Tables());
  }

  /** Users API (finding, saving, deleting users, notifications).
   * Also, current user and current session. */
  /** Chats API: the discussions on entities and their comments. */
  get chats(): ChatsDataSource {
    return new ChatsDataSource();
  }

  get users(): UsersDataSource {
    return new UsersDataSource(api.grok_Dapi_Users());
  }

  /** Groups API (finding, saving, deleting groups, adding members, adding admins, including to parent groups, excluding from parent groups) */
  get groups(): GroupsDataSource {
    return new GroupsDataSource(api.grok_Dapi_Groups(), 'Group');
  }

  /** Permissions API (checking, granting, revoking permissions on entities) */
  get permissions(): PermissionsDataSource {
    return new PermissionsDataSource();
  }

  /** Scripts API (finding, saving, deleting scripts) */
  get scripts(): HttpDataSource<Script> {
    return new HttpDataSource(api.grok_Dapi_Scripts(), 'Function');
  }

  /** Projects API (finding, opening, and saving projects; recent projects). */
  get projects(): ProjectsDataSource {
    return new ProjectsDataSource(api.grok_Dapi_Projects(), 'Project');
  }

  /** Environments API endpoint */
  get environments(): HttpDataSource<ScriptEnvironment> {
    return new HttpDataSource(api.grok_Dapi_Environments());
  }

  get docker(): DockerDataSource {
    return new DockerDataSource();
  }

  get spaces(): SpacesDataSource {
    return new SpacesDataSource(api.grok_Dapi_Spaces());
  }

  /** Domain tables API: generic row CRUD over entity-mapped domain schemas
   * declared by plugin manifests (databases/&lt;schema&gt;/schema.json). */
  get domains(): DomainsDataSource {
    return new DomainsDataSource(api.grok_Dapi_Domains());
  }

  /**
   * @deprecated Use {@link UserSettingsStorage} (`grok.userSettings`). Removed in 1.30.
   */
  get userDataStorage(): UserDataStorage {
    return new UserDataStorage();
  }


  /** Users Files management API endpoint */
  get files(): FilesDataSource {
    return new FilesDataSource();
  }

  get reports(): UserReportsDataSource {
    return new UserReportsDataSource(api.grok_Dapi_User_Reports());
  }

  get rules(): HttpDataSource<UserReportsRule> {
    return new UserReportsRulesDataSource(api.grok_Dapi_User_Reports_Rules());
  }

  /** Proxies URL request via Datagrok server with same interface as "fetch".
   * Useful for circumventing CORS restrictions, and for caching results.
   * @see [sample](../../../../../packages/ApiSamples/scripts/dapi/fetch.js)
   * @param maxAge - forces server to send Cache-Control in response with configured max-age directive */
  async fetchProxy(url: string, params?: RequestInit, maxAge?: number): Promise<Response> {
    const method = (params?.method ?? 'GET').toUpperCase();
    const headers = new Headers(params?.headers);
    const request: RequestInit = {...params, headers, method: method === 'GET' ? 'GET' : 'POST'};
    headers.set('original-url', `${url}`);
    headers.set('original-method', method);
    if (params?.redirect === 'follow')
      headers.set('follow-redirects', 'true');
    let proxyUrl = `${this.root}/connectors/proxy`;
    if (method === 'GET' || method === 'HEAD') {
      if (maxAge) {
        headers.set('dg-cache-control', `max-age=${maxAge}`);
        request.cache = 'default';
      }
      proxyUrl = `${proxyUrl}?url=${encodeURI(url)}`;
    }
    return fetch(proxyUrl, request);
  }

  /** Administering API endpoint */
  get admin(): AdminDataSource {
    return new AdminDataSource(api.grok_Dapi_Admin());
  }

  /** Server info API endpoint */
  get info(): InfoDataSource {
    return new InfoDataSource(api.grok_Dapi_Info());
  }

  /** Logging API endpoint */
  get log(): LogDataSource {
    return new LogDataSource(api.grok_Dapi_Log());
  }

  /** Log event types API endpoint */
  get logTypes(): HttpDataSource<LogEventType> {
    return new HttpDataSource(api.grok_Dapi_LogTypes());
  }

  stickyMeta = new StickyMeta();
}


/** A `fetch` of [path] under the API root, as the impersonated user when {@link Dapi.impersonationToken} is set.
 * The server answers an error with 200 and the api-error-code header: it rejects with an Error whose `status` is that code. */
async function fetchApi(path: string, init: RequestInit = {}): Promise<Response> {
  const headers = new Headers(init.headers);
  const token = api.grok_Dapi_Get_ImpersonationToken();
  if (token)
    headers.set('Authorization', token);
  const r = await fetch(`${api.grok_Dapi_Root()}${path}`, {credentials: 'include', ...init, headers});
  const code = r.headers.get('api-error-code') ?? (r.ok ? null : `${r.status}`);
  if (code === null)
    return r;
  const text = await r.text();
  let message: string | undefined;
  try {
    message = JSON.parse(text)?.message;
  }
  catch {}
  throw Object.assign(new Error(message ?? (text || `HTTP ${code}`)), {status: Number(code)});
}


/** Anything the data-source writes accept: they only pass the Dart handle on. An {@link Entity}
 * qualifies, and so do the few server objects that are not entities, such as {@link EntityType}. */
export interface DartObject { dart: any }


/**
 * Common functionality for handling collections of entities stored on the server.
 * Works with Datagrok REST API, allows to get filtered and paginated lists of entities,
 * Can be extended with specific methods. (i.e. {@link UsersDataSource})
 *
 * The fluent methods ({@link filter}, {@link order}, {@link page}, {@link by}, {@link include}, ...) are
 * immutable: each returns a new source and leaves this one as it was, so a source can be kept in a variable
 * and reused as a starting point.
 * @example
 * const projects = grok.dapi.projects.order('createdOn', true);
 * const recent = await projects.filter('createdOn > -1w').list({pageSize: 20});
 * const all = await projects.list();   // still unfiltered
 */
export class HttpDataSource<T> {
  dart: any;
  clsName: string;
  private query: DataSourceQuery = {includes: []};


  constructor(s: any, clsName?: string | null) {
    this.dart = s;
    this.clsName = clsName ?? '';
  }

  /** A copy of this source whose query has [patch] applied. The Dart handle is shared; its state is
   * rebuilt from the query right before every request, so the copies never observe each other. */
  protected with(patch: Partial<DataSourceQuery>): this {
    const copy = Object.create(Object.getPrototypeOf(this));
    return Object.assign(copy, this, {query: {...this.query, ...patch}});
  }

  _prepare(q: DataSourceQuery = this.query): any {
    let d = api.grok_DataSource_ResetQuery(this.dart);
    if (q.allPackageVersions)
      d = api.grok_DataSource_AllPackageVersions(d);
    if (q.filter !== undefined)
      d = api.grok_DataSource_WhereSmart(d, q.filter);
    if (q.order !== undefined)
      d = api.grok_DataSource_Order(d, q.order.field, q.order.desc);
    if (q.pageSize !== undefined)
      d = api.grok_DataSource_By(d, q.pageSize);
    if (q.page !== undefined)
      d = api.grok_DataSource_Page(d, q.page);
    for (const include of q.includes)
      d = api.grok_DataSource_Include(d, include);
    return d;
  }

  /** Returns all entities that satisfy the filtering criteria (see {@link filter}).
   *  See examples: {@link https://public.datagrok.ai/js/samples/dapi/projects-list}
   *  Smart filter: {@link https://datagrok.ai/help/datagrok/smart-search} */
  list(options: {pageSize?: number, pageNumber?: number, filter?: string, order?: string} = {}): Promise<T[]> {
    let s: HttpDataSource<T> = this;
    if (options.pageSize !== undefined)
      s = s.by(options.pageSize);
    if (options.pageNumber !== undefined)
      s = s.page(options.pageNumber);
    if (options.filter !== undefined)
      s = s.filter(options.filter);
    if (options.order !== undefined)
      s = s.order(options.order);
    return api.grok_DataSource_List(s._prepare());
  }

  /** Counts entities that satisfy the filtering criteria (see {@link filter}).
   *  See examples: {@link https://public.datagrok.ai/js/samples/dapi/projects-list}
   *  Smart filter: {@link https://datagrok.ai/help/datagrok/smart-search} */
  count(): Promise<number> {
    return api.grok_DataSource_Count(this._prepare());
  }

  /** Returns the first entity that satisfies the filtering criteria (see {@link filter}). */
  first(): Promise<T> {
    return api.grok_DataSource_First(this._prepare());
  }

  /** Returns an entity with the specified id.
   *  Throws an exception if an entity does not exist, or is not accessible in the current context.
   *  Sample: {@link https://public.datagrok.ai/js/samples/data-access/save-and-load-df}
   *  @param id - GUID of the corresponding object
   *  @returns `{Promise<object>}` - entity.  */
  find(id: string): Promise<T> {
    return api.grok_DataSource_Find(this._prepare(), id);
  }

  /** Saves an entity; the saved copy comes back with this source's {@link include}s loaded. */
  save(e: DartObject): Promise<T> {
    return api.grok_DataSource_Save(this._prepare({includes: this.query.includes}), e.dart);
  }

  /** Deletes an entity. */
  delete(e: DartObject): Promise<void> {
    return api.grok_DataSource_Delete(api.grok_DataSource_ResetQuery(this.dart), e.dart);
  }

  /** A source without package version isolation: entities of all package versions, not only the current one. */
  allPackageVersions(): this {
    return this.with({allPackageVersions: true});
  }

  /** A source that returns at most [i] entities per page. See also {@link page}. */
  by(i: number): this {
    return this.with({pageSize: i});
  }

  /** A source restricted to page [i]. See also {@link nextPage}. */
  page(i: number): this {
    return this.with({page: i});
  }

  /** A source for the page after this one (the first call gives page 1). Reassign to advance:
   *  `source = source.nextPage()`.
   *  See examples: {@link https://public.datagrok.ai/js/samples/dapi/projects-list} */
  nextPage(): this {
    return this.with({page: (this.query.page ?? 0) + 1});
  }

  /** A source filtered by [w]; replaces the filter of this source, if any.
   *  Also can be set with {@link list} method "options" parameter
   *  See example: {@link https://public.datagrok.ai/js/samples/dapi/projects-list}
   *  Smart filter: {@link https://datagrok.ai/help/datagrok/concepts/objects#entity-search} */
  filter(w: string): this {
    return this.with({filter: w});
  }

  /** A source ordered by [fieldName]; replaces the order of this source, if any. */
  order(fieldName: string, desc: boolean = false): this {
    return this.with({order: {field: fieldName, desc}});
  }

  /** A source that also loads the [include]d properties of every entity (adds to this source's includes). */
  include(include: string): this {
    return this.with({includes: [...this.query.includes, _propsToDart(include, this.clsName)]});
  }
}

/** Request modifiers of an {@link HttpDataSource}; every fluent verb yields a source with a new one. */
interface DataSourceQuery {
  filter?: string;
  order?: {field: string, desc: boolean};
  pageSize?: number;
  page?: number;
  includes: string[];
  allPackageVersions?: boolean;
}


/**
 * Functionality for handling Users collection from server and working with Users remote endpoint
 * Allows to load current user and list of all Datagrok users with filtering and pagination
 * See example: {@link https://public.datagrok.ai/js/samples/dapi/who-am-i} */
export class UsersDataSource extends HttpDataSource<User> {

  constructor(s: any) {
    super(s);
  }

  /** Notifications API endpoint */
  get notifications(): NotificationsDataSource {
    return new NotificationsDataSource(api.grok_Dapi_Notifications());
  }

  /** Returns current user */
  current(): Promise<User> {
    return toJs(api.grok_UsersDataSource_Current(this.dart));
    //return new Promise((resolve, reject) => api.grok_UsersDataSource_Current(this.dart, (q: any) => resolve(s(q)), (e: any) => reject(e)));
  }

  /** Returns current session */
  currentSession(): Promise<UserSession> {
    return api.grok_UsersDataSource_CurrentSession(this.dart);
  }
}

export class AdminDataSource {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  /** Returns information about the services.
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/admin} */
  getServiceInfos(): Promise<ServiceInfo[]> {
    return api.grok_Dapi_Admin_GetServiceInfos(this.dart);
  }

  /** Server metrics for a time window: HTTP request latency per route, the errors, the function-call queue,
   *  and database statistics. Needs the `ViewTelemetry` permission: without it, rejects with an Error whose `status`
   *  is 403. Sample: {@link https://public.datagrok.ai/js/samples/dapi/admin} */
  async getMetrics(options?: ServerMetricsOptions): Promise<ServerMetrics> {
    const iso = (d: Date | string) => d instanceof Date ? d.toISOString() : d;
    const params = new URLSearchParams();
    if (options?.dateStart)
      params.set('date_start', iso(options.dateStart));
    if (options?.dateEnd)
      params.set('date_end', iso(options.dateEnd));
    if (options?.date)
      params.set('date', options.date);
    if (options?.limit != null)
      params.set('limit', `${options.limit}`);
    const errors = {errors_by: options?.errorsBy, package: options?.package, user: options?.user, source: options?.source};
    for (const [key, value] of Object.entries(errors))
      if (value)
        params.set(key, value);
    return AdminDataSource.getJson(`/admin/metrics?${params}`);
  }

  /** How the platform's data grows: per database table and category (events by source, entities by type, ...), per
   *  storage location and nature, per disk and per garbage collector key, the value now, its change over 1, 7 and 30
   *  days, a daily trend, what the garbage collector deleted and has pending, and the metric alerts that cover it.
   *  The server samples them on a schedule; a fresh server answers no rows until its first collection.
   *  Needs the `ViewTelemetry` permission: without it, rejects with an Error whose `status` is 403; a bad `area` or
   *  `days` rejects with `status` 400. An alert's `problemId` and `alertStatus` also need `ManageAlerts`, else they
   *  are null. Sample: {@link https://public.datagrok.ai/js/samples/dapi/admin} */
  async getGrowthMetrics(options?: GrowthMetricsOptions): Promise<GrowthMetrics> {
    const params = new URLSearchParams();
    if (options?.area)
      params.set('area', options.area);
    if (options?.days != null)
      params.set('days', `${options.days}`);
    return AdminDataSource.getJson(`/admin/metrics/growth?${params}`);
  }

  /** A problem the platform detected and its current alert, by id or `kind:key`; null when there is none.
   *  Needs the `ManageAlerts` permission: without it, rejects with an Error whose `status` is 403.
   *  Sample: {@link https://public.datagrok.ai/js/samples/dapi/problems} */
  async getProblem(id: string): Promise<Problem | null> {
    // A `:` cannot pass through a route parameter behind the proxy, so kind:key is looked up by the list's filters.
    const colon = id.indexOf(':');
    if (!id || colon === 0 || colon === id.length - 1)
      return null;
    if (colon < 0)
      return AdminDataSource.getJson(`/problems/${encodeURIComponent(id)}`, true);
    const found = await AdminDataSource.getJson(`/problems?kind=${encodeURIComponent(id.substring(0, colon))}` +
      `&key=${encodeURIComponent(id.substring(colon + 1))}&limit=1`);
    return found[0] ?? null;
  }

  /** GET of [path] under the API root; null for a 404 when [nullIfMissing]. */
  private static async getJson(path: string, nullIfMissing: boolean = false): Promise<any> {
    try {
      return await (await fetchApi(path)).json();
    }
    catch (e: any) {
      if (nullIfMissing && e?.status === 404)
        return null;
      throw e;
    }
  }

  /** Returns the configured report email address from admin settings.
   * Used as the default recipient for error reports and admin notifications. */
  async getReportEmail(): Promise<string> {
    return JSON.parse(await api.grok_Dapi_Admin_GetReportEmail(this.dart));
  }

  /**
   * Sends email; rejects when the server could not send it.
   * @param email - message that will be sent using configured SMTP service */
  async sendEmail(email: Email): Promise<void> {
    if (email.to.length === 0)
      throw new Error('Recipients list shouldn\'t be empty');
    const fd = new FormData();
    fd.append('subject', email.subject);
    fd.append('to', email.to.join(','));
    if (email.text)
      fd.append('text', email.text);
    if (email.html)
      fd.append('html', email.html);
    if (email.bcc && email.bcc.length)
      fd.append('bcc', email.bcc.join(','));
    const toBlob = (a: EmailAttachment) => a.data instanceof Blob ? a.data : new Blob([a.data as BlobPart], { type: a.contentType ?? 'application/octet-stream' });
    for (const a of email.attachments ?? [])
      fd.append('attachment', toBlob(a), a.name);
    await fetchApi('/admin/email', {method: 'POST', body: fd});
  }

  /** Sends a message to the specified browser client
   * See also {@link ServerMessageTypes} */
  pushMessage(messageType: string, message: object, sessionIds: string[]): Promise<any> {
    return api.grok_Dapi_Admin_PushMessage(this.dart, messageType, api.grok_JSON_decode(JSON.stringify(message)), toDart(sessionIds));
  }
}

export class InfoDataSource {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  /** Returns the latest storage usage snapshot, refreshed hourly on the server. */
  getStorageStats(): Promise<{[key: string]: any}> {
    return api.grok_Dapi_Info_GetStorageStats(this.dart);
  }
}

/** Attachment for an [Email]. */
export interface EmailAttachment {
  /** Filename shown in the recipient's mail client. */
  name: string,
  /** Attachment bytes. Blob is streamed natively; Uint8Array is wrapped in a Blob. */
  data: Blob | Uint8Array,
  /** Optional MIME type override; defaults to Blob.type or 'application/octet-stream'. */
  contentType?: string,
}

/** Email that can be sent using the configured SMTP service */
export interface Email {
  /** Message subject */
  subject: string,

  /** List of recipients */
  to: string [],

  /** Plaintext body */
  text?: string,

  /** HTML body (takes precedence over plain text) */
  html?: string,

  /** Blind carbon copy */
  bcc?: string [],

  /** Files attached to the message. */
  attachments?: EmailAttachment[],
}

export interface ServiceInfo {
  name: string,
  description: string,
  enabled: boolean,
  key: string,
  time: string,
  status: 'Running' | 'Failed' | 'Stopped',
  type: 'Service' | 'Plugin',
}

/** Options for {@link AdminDataSource.getMetrics}. */
export interface ServerMetricsOptions {
  /** Start of the window (UTC); defaults to 24 hours before `dateEnd`. */
  dateStart?: Date | string,
  /** End of the window (UTC); defaults to now. */
  dateEnd?: Date | string,
  /** Datagrok datetime pattern (`this week`, `last 30 days`, `yesterday`, ...) resolved on the server;
   *  ignored when `dateStart` is given. */
  date?: string,
  /** Rows per ranking (default 10, max 1000). */
  limit?: number,
  /** Groups `errors.top` by normalized message (the default) or by stack trace hash. */
  errorsBy?: 'message' | 'signature',
  /** Only the errors of this package. */
  package?: string,
  /** Only the errors of this login. */
  user?: string,
  /** Only the errors of this error source. */
  source?: string,
}

/** One row of {@link ServerMetrics.errors}`.top`. */
export interface ServerMetricsError {
  message: string,
  /** The stack trace hash, with `errorsBy: 'signature'`. */
  signature: string | null,
  source: string,
  severity: string,
  count: number,
  users: number,
  sessions: number,
  /** Distinct hours the error occurred in. */
  hours: number,
  /** ISO 8601. */
  firstSeen: string,
  lastSeen: string,
}

/** Request statistics of a window or of one route. */
export interface ServerMetricsRequests {
  /** Requests served. */
  count: number,
  /** Median response time, milliseconds. */
  p50: number,
  /** 95th-percentile response time, milliseconds. */
  p95: number,
  /** 99th-percentile response time, milliseconds. */
  p99: number,
  /** Percentage of responses with status ≥ 400. */
  errPct: number,
}

/** Request statistics of one route template. */
export interface ServerMetricsRoute extends ServerMetricsRequests {
  /** HTTP method (`GET`, `POST`, ...). */
  method: string,
  /** The server's route template (`/users/{id}/picture`), or `/{unmatched}` for requests no route handled. */
  route: string,
}

/** One `pg_stat_statements` row. */
export interface ServerMetricsStatement {
  /** Normalized statement text. */
  query: string,
  /** Times executed since the last stats reset. */
  calls: number,
  /** Total execution time, milliseconds. */
  totalMs: number,
  /** Mean execution time, milliseconds. */
  meanMs: number,
  /** Shared-buffer hit percentage; null when the statement read no blocks. */
  hitPct: number | null,
}

/** `pg_stat_activity` summary of the platform database. */
export interface ServerMetricsConnections {
  /** Client backends connected. */
  total: number,
  /** Running a query. */
  active: number,
  /** Idle outside a transaction. */
  idle: number,
  /** `idle in transaction` — holding locks without running anything. */
  idleInTransaction: number,
  /** Waiting on a lock held by another session. */
  waitingOnLock: number,
  /** Age of the oldest idle transaction, seconds (0 when none). */
  oldestIdleTransactionSeconds: number,
}

/** Result of {@link AdminDataSource.getProblem}. Times are ISO 8601. */
export interface Problem {
  id: string,
  kind: string,
  key: string,
  /** The alert name, e.g. `DatagrokErrorIncident`. */
  name: string,
  severity: 'info' | 'warning' | 'critical',
  audience: 'platform' | 'owner',
  status: 'active' | 'muted' | 'not-a-problem' | 'fixed',
  state: 'ongoing' | 'cleared',
  summary: string | null,
  url: string | null,
  details: {[key: string]: any} | null,
  lastSeen: string,
  startedAt: string,
  clearedAt: string | null,
  mutedUntil: string | null,
  mutedUntilVersion: string | null,
  statusReason: string | null,
  statusAt: string | null,
  alertId: string | null,
  alertStatus: 'open' | 'acknowledged' | 'resolved' | null,
  alertedAt: string | null,
}

/** Result of {@link AdminDataSource.getMetrics}. */
export interface ServerMetrics {
  /** ISO 8601; `previousStart` opens the window of the same length right before `start`. */
  window: {start: string, end: string, previousStart: string},
  /** Request statistics: the window, the previous window (for deltas), and the slowest routes. */
  http: {
    /** The requested window. */
    now: ServerMetricsRequests,
    /** The window of the same length right before `window.start`. */
    previous: {count: number, p95: number},
    /** Ordered by `p95` descending, at most `limit` rows. */
    routes: ServerMetricsRoute[],
  },
  /** The window's errors: totals, the previous window's count, counts per error source, and the top
   *  errors ranked by the users they hit, then the hours they recurred, `limit` per source. */
  errors: {
    now: {count: number, users: number},
    previous: {count: number},
    bySource: {[source: string]: number},
    top: ServerMetricsError[],
  },
  /** The messages of every RabbitMQ queue: `ready` are waiting for a worker, `unacknowledged` are taken and not
   *  finished yet. Null when the server runs without a queue or the broker does not answer. */
  queue: {messages: number, ready: number, unacknowledged: number} | null,
  /** Platform database statistics. */
  database: {
    /** `pg_database_size` of the platform database. */
    sizeBytes: number,
    /** Share of block reads served from `shared_buffers`, percent. */
    cacheHitPct: number,
    /** ISO 8601, or null when the statistics were never reset. */
    statsReset: string | null,
    /** `pg_stat_activity` summary. */
    connections: ServerMetricsConnections,
    /** `pg_stat_statements` rankings, `limit` rows each. */
    statements: {
      /** False (with `version` null and empty rankings) when `pg_stat_statements` is not installed. */
      available: boolean,
      /** Extension version, e.g. `1.10`. */
      version: string | null,
      /** By mean execution time, descending. */
      slowest: ServerMetricsStatement[],
      /** By call count, descending. */
      mostCalled: ServerMetricsStatement[],
      /** By shared-buffer hit percentage, ascending. */
      worstCacheHit: ServerMetricsStatement[],
    },
  },
}

/** Options for {@link AdminDataSource.getGrowthMetrics}. */
export interface GrowthMetricsOptions {
  /** The rows to answer: `database` (tables and their categories), `storage` (storage by location and nature, and the
   *  disks), `gc` (the garbage collector's keys), or `all` (the default). */
  area?: 'database' | 'storage' | 'gc' | 'all',
  /** Days of the daily trend, 1–400 (default 30). */
  days?: number,
}

/** One value of a {@link GrowthMetricsRow} over time: bytes, or a count of rows or objects. */
export interface GrowthMetricsSeries {
  /** The latest sample. */
  now: number,
  /** Change since the newest sample at or before a day ago; null when there is none that old. */
  d1: number | null,
  /** Change over 7 days; null when there is no sample that old. */
  d7: number | null,
  /** Change over 30 days; null when there is no sample that old. */
  d30: number | null,
  /** The first sample of each UTC day, oldest first, `days` long; null for a day without one. */
  trend: (number | null)[],
  /** True when the value is an estimate (table statistics, a sampled count, a storage listing that failed in part). */
  estimated: boolean,
}

/** What the garbage collector did to the data of a {@link GrowthMetricsRow}: rows, or directories and entries of
 *  storage. A table's row sums its categories. */
export interface GrowthMetricsGc {
  /** Deleted by the last run; null when the collector never deleted anything of it. */
  deletedLast: number | null,
  /** Deleted in the last 7 days. */
  deleted7d: number | null,
  /** Left to delete when last counted; null when it is not counted (or the count timed out). */
  pending: number | null,
}

/** A metric alert (the Alerts setting `metricAlerts`) that covers a {@link GrowthMetricsRow}. */
export interface GrowthMetricsAlert {
  /** The alert's name, e.g. `table-growth`. */
  name: string,
  /** Whether its conditions hold for the row now. */
  holding: boolean,
  /** The id of its `growth` problem for the row; null when there is none, or without `ManageAlerts`. */
  problemId: string | null,
  /** The state of that problem's alert; null when none was opened, or without `ManageAlerts`. */
  alertStatus: 'open' | 'acknowledged' | 'resolved' | null,
}

/** One row of {@link GrowthMetrics}: a database table or one of its categories, a storage location or nature, a disk,
 *  or a garbage collector key. */
export interface GrowthMetricsRow {
  /** `database`, `storage` (disks included) or `gc`. */
  area: 'database' | 'storage' | 'gc',
  /** The sample key: `events`, `events/source=usage`, `(total)`, `shared/packages/Chem`, `local@<host>`. */
  key: string,
  /** The table of a database or garbage collector row, or `(total)` for the whole database. */
  table: string | null,
  /** The category a row of a table counts by, e.g. `source`. */
  dimension: string | null,
  /** The category's value (`usage`), or the sub-breakdown of a storage nature (a package name). */
  value: string | null,
  /** `shared`, or `local@<host>` for a server's own disk and storage. */
  location: string | null,
  /** The kind of storage data (`packages`, `app-data`, `tables`, ...), or `disk`. */
  nature: string | null,
  /** Size, bytes (a disk's used bytes); null when not sampled. */
  bytes: GrowthMetricsSeries | null,
  /** Rows of a table or category, or objects in storage; null when not sampled. */
  count: GrowthMetricsSeries | null,
  /** A disk's free bytes. */
  freeBytes?: number | null,
  /** A disk's used percentage. */
  usedPct?: number | null,
  /** What the garbage collector deleted and has pending; null when it never touches the data. */
  gc: GrowthMetricsGc | null,
  /** The enabled metric alerts whose metric and key cover the row. */
  alerts: GrowthMetricsAlert[],
}

/** Result of {@link AdminDataSource.getGrowthMetrics}. Times are ISO 8601. */
export interface GrowthMetrics {
  /** The newest sample; null before the first collection. */
  collectedAt: string | null,
  /** The shared storage the `storage` rows list; null until it was listed once. */
  storage: {type: string, root: string, collectedAt: string, truncated: boolean} | null,
  /** The garbage collector: on or off (null when unknown), its last run, its next scheduled run, when pending was counted. */
  gc: {enabled: boolean | null, lastRun: string | null, nextRun: string | null, pendingAt: string | null},
  /** How often the server samples: sizes every `everyMinutes`, categories and pending every `breakdownHours`, the
   *  storage every `storageHours`. */
  schedule: {everyMinutes: number, breakdownHours: number, storageHours: number},
  /** One row per key of the requested area. */
  rows: GrowthMetricsRow[],
}

/**
 * Functionality for handling groups collection from server
 * Allows to manage {@link Group}.
 *
 * {@link find} and {@link first} load the members and memberships of a group; {@link list} does not. */
export class GroupsDataSource extends HttpDataSource<Group> {
  /** The last membership change: each saves all relations of a group, so they run one after another. */
  private static lastChange: Promise<void> = Promise.resolve();

  /** Returns the first group that satisfies the filtering criteria, with its members and memberships. */
  async first(): Promise<Group> {
    const g = await super.first();
    return g ? await this.find(g.id) ?? g : g;
  }

  private change(id: string, edit: (g: Group) => void): Promise<void> {
    const change = GroupsDataSource.lastChange.then(async () => {
      const g = await this.find(id);
      edit(g);
      await this.saveRelations(g);
    });
    GroupsDataSource.lastChange = change.catch(() => {});
    return change;
  }

  /** Creates a new group
   *  @returns Group. */
  createNew(name: string): Promise<Group> {
    let g = new Group(api.grok_Group(name));
    return this.save(g);
  }

  /** Returns the user behind a personal group. */
  getUser(group: Group): Promise<User> {
    return api.grok_Dapi_Get_GroupUser(group.dart);
  }

  /** Adds a member to the group */
  async addMember(g: Group, m: Group): Promise<void> {
    await this.change(g.id, (group) => group.addMember(m));
  }

  /** Adds an admin member to the group */
  async addAdminMember(g: Group, m: Group): Promise<void> {
    await this.change(g.id, (group) => group.addAdminMember(m));
  }

  /** Removes a member from the group */
  async removeMember(g: Group, m: Group): Promise<void> {
    await this.change(g.id, (group) => group.removeMember(m));
  }

  /** Adds the group to another one */
  async includeTo(g: Group, parent: Group): Promise<void> {
    await this.change(g.id, (group) => group.includeTo(parent));
  }


  /** Adds the group to another one as admin */
  async includeAdminTo(g: Group, parent: Group): Promise<void> {
    await this.change(g.id, (group) => group.includeAdminTo(parent));
  }

  /** Removes a membership from the group */
  async excludeFrom(g: Group, parent: Group): Promise<void> {
    await this.change(g.id, (group) => group.excludeFrom(parent));
  }

  /** Saves a group with its members and memberships. The ones on the server are kept when the group was read
   *  without them (from {@link list}); read it with {@link find} to remove some.
   *  @returns Group. */
  saveRelations(e: Group): Promise<Group> {
    return api.grok_GroupsDataSource_Save(this.dart, e.dart);
  }

  /** Looking for groups with similar name */
  async getGroupsLookup(name: string): Promise<Group[]> {
    return toJs(await api.grok_Dapi_Get_GroupsLookup(name));
  }

  /** Returns all groups the current user belongs to, including transitive parent groups. */
  async currentUserGroups(): Promise<Group[]> {
    return toJs(await api.grok_Dapi_Get_CurrentUserGroups());
  }

  /** Requests that `requester` be added as a member of `group`.
   *  An admin of `group` must approve before the membership takes effect. */
  async requestMembership(group: Group, requester: Group): Promise<void> {
    return api.grok_GroupsDataSource_RequestMembership(group.id, requester.id);
  }
}


/**
 * Functionality for handling entities collection from server
 * Allows to manage {@link Entity} */
export class EntitiesDataSource extends HttpDataSource<Entity> {
  constructor(s: any) {
    super(s);
  }

  /** Returns recent entities */
  getRecentEntities(): Promise<Entity[]> {
    return toJs(api.grok_EntitiesDataSource_GetRecent(this.dart));
  }

  /** Returns entities favorited by the specified group (or the current user's group if not specified) */
  getFavorites(group?: Group): Promise<Entity[]> {
    return toJs(api.grok_EntitiesDataSource_GetFavorites(this.dart, toDart(group)));
  }

  /** Returns favorites for multiple groups in a single round trip; object keyed by group id. */
  async getFavoritesForGroups(groups: Group[]): Promise<{[gid: string]: Entity[]}> {
    const obj: {[k: string]: any[]} = await api.grok_EntitiesDataSource_GetFavoritesForGroups(this.dart, groups.map((g) => toDart(g)));
    for (const gid of Object.keys(obj))
      obj[gid] = obj[gid].map((e) => toJs(e));
    return obj;
  }

  /** Allows to set properties for entities */
  saveProperties(props: Map<Property, any>): Promise<void> {
    return api.grok_EntitiesDataSource_SaveProperties(this.dart, props);
  }

  /** Returns entity properties
   * @returns props */
  getProperties(entity: Entity): Promise<Map<Property, any>> {
    return api.grok_EntitiesDataSource_GetProperties(this.dart, entity.dart);
  }

  /** Deletes entity properties */
  deleteProperties(props: Map<Property, any>): Promise<void> {
    return api.grok_EntitiesDataSource_DeleteProperties(this.dart, props);
  }
}

/**
 * Functionality for handling connections collection from server and working with credentials remote endpoint
 * Allows to manage {@link DataConnection}
 * See also: {@link https://datagrok.ai/help/datagrok/solutions/enterprise/security} */
export class DataConnectionsDataSource extends HttpDataSource<DataConnection> {
  constructor(s: any) {
    super(s);
  }

  /** Saves the Connections */
  async save(e: DataConnection, options?: {saveCredentials?: boolean}): Promise<DataConnection> {
    options ??= {};
    options.saveCredentials ??= true;
    return toJs(await api.grok_DataConnectionsDataSource_Save(this.dart, e.dart, options!.saveCredentials));
  }

  /** Creates connection to the subdirectory of connection */
  async shareFolder(e: DataConnection, path: string): Promise<DataConnection> {
    return toJs(await api.grok_DataConnectionsDataSource_SubDir(this.dart, e.dart, path));
  }

  /** Lists the catalogs (databases) of the connection's server, in one request.
   * Rejects, or resolves to an empty list, for a data source without catalogs: check
   * `DG.ConnectionDataSource.byType(c.dataSource)?.supportCatalogs` first.
   * @see {@link https://public.datagrok.ai/js/samples/data-access/db/catalogs} */
  async getCatalogs(c: DataConnection): Promise<string[]> {
    return toJs(await api.grok_DataConnectionsDataSource_Get_Catalogs(this.dart, c.dart));
  }

  async getSchemas(e: DataConnection, catalog: string | null = null): Promise<string[]> {
    return toJs(await api.grok_DataConnectionsDataSource_Get_Schemas(this.dart, e.dart, catalog));
  }

  async getSchema(e: DataConnection, schemaName: string | null = null, tableName: string | null = null, catalog: string | null = null): Promise<TableInfo[]> {
    return toJs(await api.grok_DataConnectionsDataSource_Get_Schema(this.dart, e.dart, schemaName, tableName, catalog));
  }

  async getUniqueColumnsNames(c: DataConnection, schema: string, table: string): Promise<string[]> {
    return toJs(await api.grok_DataConnectionsDataSource_Get_Unique_Columns(this.dart, c.dart, schema, table));
  }


  async getDatabaseInfo(c: DataConnection, catalog: string | null = null): Promise<DbInfo[]> {
    return toJs(await api.grok_DataConnectionsDataSource_Get_Db_Info(this.dart, c.dart, catalog))
  }

  /** Initiates the OAuth consent flow for a connection whose auth method is 'OAuth'. */
  async requestOAuthConsent(c: DataConnection): Promise<void> {
    await api.grok_DataConnectionsDataSource_RequestOAuthConsent(c.dart);
  }
}

/**
 * Functionality for handling functions collection from server
 * Allows managing {@link Func} */
export class FuncsDataSource extends HttpDataSource<Func> {
  constructor(s: any) {
    super(s);
  }

  public get calls() {
    return new HttpDataSource<FuncCall>(api.grok_Dapi_Function_Calls());
  }
}

/**
 * Functionality for handling credentials collection from server and working with credentials remote endpoint
 * Allows to manage {@link Credentials}
 * See also: {@link https://datagrok.ai/help/datagrok/solutions/enterprise/security#credentials} */
export class CredentialsDataSource extends HttpDataSource<Credentials> {
  constructor(s: any) {
    super(s);
  }

  /** Returns credentials for entity */
  forEntity(e: Entity): Promise<Credentials> {
    return api.grok_CredentialsDataSource_ForEntity(this.dart, e.dart);
  }

  /** Saves credentials.
   * Note, that in order to work correct, credentials should be connected
   * to other entity that owns them. So the best way to modify Credentials is load by {@link forEntity}, change
   * {@link Credentials.parameters} and after that call this method.
   */
  save(c: Credentials): Promise<Credentials> {
    return api.grok_CredentialsDataSource_Save(this.dart, c.dart);
  }
}

/**
 * Functionality for handling layouts collection from server
 * Allows to manage {@link ViewLayout} */
export class LayoutsDataSource extends HttpDataSource<ViewLayout> {

  constructor(s: any) {
    super(s);
  }

  /** Returns layouts that applicable to the table */
  getApplicable(t: DataFrame): Promise<ViewLayout[]> {
    return api.grok_LayoutsDataSource_Applicable(this.dart, t.dart);
  }
}

/**
 * Functionality for handling views information from server
 * Allows to manage {@link ViewInfo} */
export class ViewsDataSource extends HttpDataSource<ViewInfo> {

  constructor(s: any) {
    super(s);
  }
}

/** A request for a permission on an entity, for a global permission (no `entityId`), or, with neither, for help
 * with a denial that came with a message only. */
export interface AccessRequest {
  /** Id of the request. */
  id: string;
  /** `membership` for a request to join the group `groupId`; such a row comes from {@link PermissionsDataSource.myRequests} only. */
  kind?: 'permission' | 'membership';
  /** Set on the rows of {@link PermissionsDataSource.myRequests}; `withdrawn` is a request its author cancelled. */
  status?: 'pending' | 'approved' | 'denied' | 'withdrawn';
  /** The requester. */
  author?: {id: string};
  /** The requester's personal group. */
  from?: {id: string};
  /** The group or role a membership request asks to join. */
  groupId?: string;
  /** Name of that group or role. */
  groupName?: string;
  /** True when a membership request asks for a role, not a group. */
  groupIsRole?: boolean;
  /** Id of the entity the permission is asked on; absent for a global permission. */
  entityId?: string;
  /** Name and type of the entity, when the current user can view it. */
  entityName?: string;
  /** Type of that entity; absent when the reader cannot view it. */
  entityType?: string;
  /** The global permission asked for; for an entity, the first of `permissions`. */
  permission?: string;
  /** The permissions asked for on the entity. For a `fullAccess` request, what it stands for, when the current
   * user can view the entity. */
  permissions?: string[];
  /** The named set the request asks for instead of a list: `use` ("View and use") or `full` ("Full access"). */
  bundle?: 'use' | 'full';
  /** The request asks for every permission of the entity: `bundle` is `full`. */
  fullAccess?: boolean;
  /** The note the requester left for the approver. */
  message?: string;
  /** When the request was filed, as an ISO date. */
  createdOn?: string;
  /** Absent while the request is pending. */
  approved?: boolean;
  /** Who approved or denied the request. */
  resolvedBy?: {id: string, friendlyName?: string};
  /** When the request was resolved, as an ISO date. */
  resolutionDate?: string;
  /** What the approver granted. */
  granted?: AccessRequestApproval;
}

/** A request of a group (usually a user's personal one) for membership in a group or role. */
export interface MembershipRequest {
  /** Id of the request. */
  id: string;
  /** The requester. */
  author?: {id: string};
  /** The group that asks to be included. */
  from?: {id: string};
  /** The group or role to join. */
  to?: {id: string};
  /** When the request was filed, as an ISO date. */
  createdOn?: string;
  /** Absent while the request is pending. */
  approved?: boolean;
}

/** What the current user may ask for on an entity they view. */
export interface RequestablePermissions {
  /** The permissions that apply to the entity. */
  permissions: string[];
  /** The ones the user holds already. */
  held: string[];
  /** The named sets of them, `use` then `full`, as they apply to the entity. */
  bundles: {name: 'use' | 'full', friendlyName: string, permissions: string[]}[];
  /** The user's pending request for the entity, if there is one. */
  pending?: AccessRequest;
}

/** How to approve an {@link AccessRequest} other than by granting exactly what was asked. */
export interface AccessRequestApproval {
  /** Grant on a space that contains the requested entity instead of the entity. */
  entityId?: string;
  /** Grant these permissions instead of the requested one. */
  permissions?: string[];
  /** Grant to a group or role the requester belongs to instead of the requester. */
  groupId?: string;
  /** Add the requester to this group or role; nothing is granted directly unless another option is set. */
  addToGroupId?: string;
}

/** Permissions API: checking, granting and revoking permissions on entities, checking the
 * global ones, and requesting access (`grok.dapi.permissions`). */
export class PermissionsDataSource {
  constructor() {
  };

  /** Groups that can view the entity and groups that can edit it. */
  async get(e: Entity): Promise<{view: Group[], edit: Group[]}> {
    let data = await api.grok_Dapi_Get_Permissions(e.dart);
    data.view = toJs(data.view);
    data.edit = toJs(data.edit);
    return data;
  }

  /** Checks if current user has permission {permission} for entity {e}
   * @param e - Entity to check permission for
   * @param permission - Permission type, or a privilege of the entity's type (`DataQuery.Execute`)
   * @returns Result */
  check(e: Entity, permission: 'Edit' | 'View' | 'Share' | 'Delete' | (string & {})): Promise<boolean> {
    return api.grok_Dapi_Check_Permissions(e.dart, permission);
  }

  /** Checks if the current user holds a global permission — one granted on no entity, such as
   * `DG.Permission.CREATE_DOMAIN_SCHEMA`. Asks the server every time: a grant since login
   * counts, and an impersonated call answers for the impersonated user. */
  checkGlobal(permission: string): Promise<boolean> {
    return api.grok_Dapi_Check_Global_Permission(permission);
  }

  /** Grants permission on entity to the group
   * @param edit - allow to edit entity */
  grant(e: Entity, g: Group, edit: boolean): Promise<void> {
    return api.grok_Dapi_Set_Permission(e.dart, g.dart, edit);
  }

  /** Revokes the group's permission on the entity. */
  revoke(e: Entity, g: Group): Promise<void>;
  /** @deprecated Use `revoke(entity, group)`, matching {@link grant}. Removed in 1.30. */
  revoke(g: Group, e: Entity): Promise<void>;
  /** @hidden */
  revoke(a: Entity | Group, b: Group | Entity): Promise<void> {
    // Both orders reach here; when both arguments are groups the legacy (group, entity) reading wins.
    const [e, g] = b instanceof Group && !(a instanceof Group) ? [a, b] : [b, a];
    return api.grok_Dapi_Delete_Permission(e.dart, g.dart);
  }

  /** Asks those who can grant them for permissions the current user lacks. An entity has one pending request:
   * asking for more extends it, asking for the same returns it as it is. The call fails when the user already has
   * everything asked for.
   * @param entity - the entity to get access to; null for a global permission or a free-text request
   * @param permission - `View`, `Edit`, a privilege of the entity's type, or several of them; or one global permission
   * @param message - a note for the approver; the request itself when there is no permission
   * @param options - `bundle` asks for a named set of the entity's permissions, with no `permission`: `use` (view
   * and use it) or `full` (every permission; `full: true` is the same). Besides `View`, a bundle is the only request
   * for an entity the user cannot view */
  requestAccess(entity: Entity | null, permission?: string | string[], message?: string,
    options?: {bundle?: 'use' | 'full', full?: boolean}): Promise<AccessRequest> {
    return api.grok_Dapi_Permissions_RequestAccess(entity?.dart ?? null, {
      permission: typeof permission === 'string' ? permission : null,
      permissions: Array.isArray(permission) ? permission : null,
      message: message ?? null, bundle: options?.bundle ?? null, full: options?.full ? true : null});
  }

  /** What the current user may ask for on an entity: the permissions that apply to it, the ones held already, and
   * the user's pending request for it.
   * @returns null for an entity the user cannot view, or one that does not exist */
  getRequestable(entityId: string): Promise<RequestablePermissions | null> {
    return api.grok_Dapi_Permissions_GetRequestable(entityId);
  }

  /** The pending requests the current user can resolve: for permissions, and for memberships in the groups
   * the user administers. */
  async listRequests(): Promise<{permissionRequests: AccessRequest[], membershipRequests: MembershipRequest[]}> {
    const pending = await api.grok_Dapi_Permissions_ListRequests();
    return {permissionRequests: pending.permissionRequests ?? [], membershipRequests: pending.membershipRequests ?? []};
  }

  /** Approves a permission request: grants what was asked, or what `options` say. The server checks that the
   * current user may grant it.
   * @returns the resolved request, or null when it does not exist or is not the user's to resolve */
  approveRequest(id: string, options?: AccessRequestApproval): Promise<AccessRequest | null> {
    return api.grok_Dapi_Permissions_ApproveRequest(id, options ?? {});
  }

  /** Denies a permission request.
   * @returns the resolved request, or null when it does not exist or is not the user's to resolve */
  denyRequest(id: string): Promise<AccessRequest | null> {
    return api.grok_Dapi_Permissions_DenyRequest(id);
  }

  /** Every request the current user made, newest first: for permissions and for group memberships (`kind`),
   * pending or resolved (`status`). */
  myRequests(): Promise<AccessRequest[]> {
    return api.grok_Dapi_Permissions_MyRequests();
  }

  /** Withdraws a pending request the current user made, of either kind; fails when it is already resolved.
   * @returns the request, or null when it does not exist or is not the user's */
  cancelRequest(id: string): Promise<AccessRequest | null> {
    return api.grok_Dapi_Permissions_CancelRequest(id);
  }
}

/**
 * @deprecated Use {@link UserSettingsStorage} (`grok.userSettings`). Removed in 1.30.
 * Functionality for working with remote Users Data Storage
 * Remote storage allows to save key-value pairs on the Datagrok server for further use
 * */
export class UserDataStorage {
  constructor() {
  }

  /** Saves a single value to Users Data Storage
   * @param name - Storage name
   * @param currentUser - Value should be available only for current user. If false, shared storage is used. */
  postValue(name: string, key: string, value: string, currentUser: boolean = true): Promise<void> {
    return api.grok_Dapi_UserDataStorage_PostValue(name, key, value, currentUser);
  }

  /** Saves a map to Users Data Storage, will be appended to existing data
   * @param currentUser - Value should be available only for current user. If false, shared storage is used. */
  post(name: string, data: any, currentUser: boolean = true): Promise<void> {
    return api.grok_Dapi_UserDataStorage_Post(name, data, currentUser);
  }

  /** Saves a map to Users Data Storage, will replace existing data
   * @param currentUser - Value should be available only for current user. If false, shared storage is used. */
  put(name: string, data: any, currentUser: boolean = true): Promise<void> {
    return api.grok_Dapi_UserDataStorage_Put(name, data, currentUser);
  }

  /** Retrieves a map from Users Data Storage
   * @param currentUser - get a value from a current user storage. If false, shared storage is used. */
  get(name: string, currentUser: boolean = true): Promise<any> {
    return api.grok_Dapi_UserDataStorage_Get(name, currentUser);
  }

  /** Retrieves a single value from Users Data Storage
   * @param name - Storage name
   * @param key - Value key
   * @param currentUser - get a value from a current user storage. If false, shared storage is used. */
  getValue(name: string, key: string, currentUser: boolean = true): Promise<string> {
    return api.grok_Dapi_UserDataStorage_GetValue(name, key, currentUser);
  }

  /** Removes a single value from Users Data Storage
   * @param name - Storage name
   * @param key - Value key
   * @param currentUser - get a value from a current user storage. If false, shared storage is used. */
  remove(name: string, key: string, currentUser: boolean = true): Promise<void> {
    return api.grok_Dapi_UserDataStorage_Delete(name, key, currentUser);
  }
}


/**
 * Functionality for working with remote projects */
export class ProjectsDataSource extends HttpDataSource<Project> {
  /** Returns the first project that satisfies the filtering criteria, with its children; {@link list} does not load them. */
  first(): Promise<Project> {
    return super.first.call(this.include('children')) as Promise<Project>;
  }

  /** Gets recent projects datasource */
  get recent(): HttpDataSource<Project> {
     return new HttpDataSource<Project>(api.grok_Dapi_RecentProjects());
  }

  /** Opens the project named [name]. A project whose friendly name (the name shown in the UI) is exactly
   * [name] is preferred over the other matches of the free-text search; the projects that only wrap another
   * entity (a connection, a package, ...) cannot be opened and are never picked by this exact match. */
  async open(name: string, options?: ProjectOpenOptions): Promise<Project> {
    const p = await this.filter(`name = ${JSON.stringify(name)} and isEntity = false`).first() ??
      await this.filter(name).first();
    if (p)
      return p.open(options);
    return Promise.reject(`Project ${name} not found`);
  }

  /** Saves the Project */
  save(e: Entity, options?: {saveRelations?: boolean}): Promise<Project> {
    options ??= {};
    options.saveRelations ??= true;
    return toJs(api.grok_ProjectsDataSource_Save(this.dart, e.dart, options!.saveRelations));
  }
}

/**
 * Data source for working with Spaces - hierarchical containers for organizing entities and files.
 * Spaces support nested subspaces, file storage, and can contain various entities like scripts, queries, etc. */
export class SpacesDataSource extends HttpDataSource<Project> {
  constructor(s: any) {
    super(s, 'Project');
  }

  createRootSpace(name: string): Promise<Project> {
    return toJs(api.grok_Dapi_Spaces_CreateRootSpace(this.dart, name));
  }

  /**
   * Checks if a root space (top-level space) with the given name already exists.
   * Use this before creating a new root space to avoid naming conflicts. */
  rootSpaceExists(name: string): Promise<boolean> {
    return api.grok_Dapi_Spaces_RootSpaceExists(this.dart, name);
  }

  /**
   * Returns a SpaceClient for the space with the specified ID.
   * Use the returned client to manage subspaces, entities, and files within the space.
   * @param spaceId - The unique identifier of the space {@link Project.id}  */
  id(spaceId: string): SpaceClient {
    return new SpaceClient(api.grok_Dapi_Spaces_Id(this.dart, spaceId));
  }
}

/**
 * Client for working with a specific space.
 * Provides methods for managing subspaces, entities (scripts, queries, connections), and files. */
export class SpaceClient {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  /**
   * Adds a child space (subspace) under this space.
   * The subspace will have its own storage with a namespaced path derived from the parent hierarchy
   * (e.g., 'ParentSpace:ChildSpace:').
   * You can provide existing space, then based on the {@link link} parameter the subspace will be moved
   * or reference will be created.
   * @param childSpace - The subspace name or an existing space.
   * @param link - If true, creates a link reference instead of moving the subspace (default: false). When only the subspace name is provided,
   * this parameter is ignored.  */
  addSubspace(childSpace: Project | string, link: boolean = false): Promise<Project> {
    return toJs(api.grok_SpaceClient_AddSubspace(this.dart, childSpace instanceof Project ? childSpace.dart : childSpace, link));
  }

  /** Checks if a subspace with the given name exists in the current space. */
  subspaceExists(name: string): Promise<boolean> {
    return api.grok_SpaceClient_SubspaceExists(this.dart, name);
  }

  /**
   * Adds an entity (script, query, connection, or another space) to this space.
   * When link is false (default), the entity is moved from its current location to this space.
   * When link is true, creates a reference without moving - the entity can appear in multiple spaces.
   * Moving a space preserves all its files, nested subspaces, and contained entities.
   * @param entityId - The unique identifier of the entity to add
   * @param link - If true, creates a link reference instead of moving the entity (default: false)  */
  addEntity(entityId: string, link: boolean = false): Promise<void> {
    return api.grok_SpaceClient_AddEntity(this.dart, entityId, link);
  }

  /**
   * Removes an entity from this space.
   * Note: If the entity is linked, only reference will be deleted.
   * @param entityId - {@link Entity.id} */
  removeEntity(entityId: string): Promise<void> {
    return api.grok_SpaceClient_RemoveEntity(this.dart, entityId);
  }

  /** Returns a client for accessing children of this space */
  get children(): SpaceChildrenClient {
    return new SpaceChildrenClient(api.grok_SpaceClient_Children(this.dart));
  }

  /** Returns a client for accessing files in this space */
  get files(): SpaceFilesClient {
    return new SpaceFilesClient(api.grok_SpaceClient_Files(this.dart));
  }
}

/**
 * Client for querying and filtering children of a space.
 * Children can include subspaces (Projects), files (FileInfo), and various entities
 * like scripts, queries, and connections. */
export class SpaceChildrenClient extends HttpDataSource<Entity> {
  constructor(s: any) {
    super(s);
  }

  /**
   * Filters the children by entity types and whether to include linked items.
   * By default, only directly owned children are returned (not links).
   * @param types - Comma-separated list of entity types to include (e.g., 'Script,DataQuery')
   * @param includeLinked - If true, includes linked references in addition to owned children (default: false)
   * @returns A new SpaceChildrenClient with the filter applied */
  ofTypes(types: string, includeLinked: boolean = false): this {
    const copy = this.with({});
    copy.dart = api.grok_SpaceChildrenClient_Filter(this.dart, types, includeLinked);
    return copy;
  }

  /** @deprecated Use {@link ofTypes}: unlike {@link HttpDataSource.filter}, this takes entity types, not a smart filter. Removed in 1.29. */
  filter(types: string, includeLinked: boolean = false): this {
    return this.ofTypes(types, includeLinked);
  }
}

/**
 * Client for file operations within a space's storage.
 * Files in a space are stored in the space's dedicated storage connection.
 * Directory operations are synchronized with the space hierarchy - creating a directory
 * creates a corresponding subspace, and renaming a directory renames the subspace. */
export class SpaceFilesClient {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  /** Checks if a file exists */
  exists(file: FileInfo | string): Promise<boolean> {
    return api.grok_SpaceFilesClient_Exists(this.dart, file instanceof FileInfo ? file.dart : file);
  }

  /** Reads file content as bytes */
  readAsBytes(file: FileInfo | string): Promise<Uint8Array> {
    return api.grok_SpaceFilesClient_ReadAsBytes(this.dart, file instanceof FileInfo ? file.dart : file);
  }

  /** Reads file content as string */
  readAsString(file: FileInfo | string): Promise<string> {
    return api.grok_SpaceFilesClient_ReadAsString(this.dart, file instanceof FileInfo ? file.dart : file);
  }

  /** Uploads file content */
  write(file: FileInfo | string, bytes: Uint8Array | number[]): Promise<void> {
    return api.grok_SpaceFilesClient_Upload(this.dart, file instanceof FileInfo ? file.dart : file, bytes);
  }

  writeString(file: FileInfo | string, data: string): Promise<void> {
    return api.grok_SpaceFilesClient_UploadString(this.dart, file instanceof FileInfo ? file.dart : file, data);
  }

  /**
   * Creates a directory within this space's storage.
   * This automatically creates a corresponding subspace with the same name (normalized).
   * The subspace will have its own namespaced storage path. */
  createDirectory(file: FileInfo | string): Promise<void> {
    return api.grok_SpaceFilesClient_CreateDirectory(this.dart, file instanceof FileInfo ? file.dart : file);
  }

  /** Renames a file or directory. If renaming directory, underlying subspace will be renamed. */
  rename(file: FileInfo | string, newName: string): Promise<void> {
    return api.grok_SpaceFilesClient_Rename(this.dart, file instanceof FileInfo ? file.dart : file, newName);
  }

  /** Moves files to a new path */
  move(files: (FileInfo | string)[], newPath: FileInfo | string): Promise<void> {
    const filesArg = files.map(f => f instanceof FileInfo ? f.dart : f);
    const newPathArg = newPath instanceof FileInfo ? newPath.dart : newPath;
    return api.grok_SpaceFilesClient_Move(this.dart, filesArg, newPathArg);
  }

  /** Copies files to a destination path */
  copy(files: (FileInfo | string)[], destinationPath: string): Promise<void> {
    const filesArg = files.map(f => f instanceof FileInfo ? f.dart : f);
    return api.grok_SpaceFilesClient_Copy(this.dart, filesArg, destinationPath);
  }

  /** Deletes a file or directory */
  delete(file: FileInfo | string): Promise<void> {
    return api.grok_SpaceFilesClient_Delete(this.dart, file instanceof FileInfo ? file.dart : file);
  }
}

/**
 * Generic client for domain tables — entity-mapped PostgreSQL schemas that plugins
 * declare via `databases/<schema>/schema.json` manifests. Rows are plain JSON objects;
 * column metadata and security come from the server-side schema registry. */
export class DomainsDataSource {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  /** Registered domain schemas; use `.include('tables')` to populate their tables. */
  get schemas(): HttpDataSource<DomainSchema> {
    return new HttpDataSource(api.grok_Dapi_Domains_Schemas(this.dart));
  }

  /** Returns a client for the domain table addressed as `'<schema>.<table>'`, e.g. `'plates.plate'`.
   * Pass a row interface for a typed client: `grok.dapi.domains.table<PlateRow>('plates.plate')`;
   * pass an insert interface as the second generic to also gate {@link DomainTableClient.insert},
   * a column-name union as the third to compile-check filters/columns/sorts, an expand map
   * as the fourth to compile-check expand keys, and an update payload as the fifth when the
   * table declares relations (`grok api`-generated clients pass them all). */
  table<TRow = any, TInsert = DomainRowInsert<TRow>, TColumn extends string = string,
      TExpand extends {[key: string]: {}} = {[key: string]: {}}, TUpdate = Partial<TRow>>(
    name: string, options?: DomainTableClientOptions): DomainTableClient<TRow, TInsert, TColumn, TExpand, TUpdate> {
    const [schema, table] = splitDomainTable(name);
    return new DomainTableClient<TRow, TInsert, TColumn, TExpand, TUpdate>(this.dart, schema, table, options);
  }

  /** Executes ordered [ops] (≤1000) atomically within domain schema [schema]; any failure rolls the
   * whole transaction back (the error carries `opIndex`). Resolves to ordered per-op results
   * shaped like the corresponding single-op endpoints — a tuple ops literal gets per-op
   * result types (`[{op: 'update', ...}, {op: 'insert', ...}]` →
   * `[DomainUpdateResult, DomainInsertResult]`, no positional casts). */
  transaction<T extends DomainTransactionOp[]>(schema: string, ops: [...T]):
      Promise<{[K in keyof T]: DomainOpResultFor<T[K]>}> {
    return domainCall(api.grok_Dapi_Domains_Transaction(this.dart, schema, ops));
  }

  /** Drafts a manifest over an external database the caller may introspect and query
   * (requires CreateDomainSchema, and GetSchema + Query on the connection): the manifest as
   * a starting point — remote names kept, the primary key as the business key, one-column
   * foreign keys onto drafted tables as refs — with the inventory of what the warehouse has
   * and why a table or column stayed out ({@link DomainDraft}). Nothing is registered; hand
   * the (edited) manifest to {@link createSchema}. A malformed remote identifier rejects with a
   * {@link DomainManifestValidationError} addressed by path (`'schema'`, `'tables[i]'`); no
   * right on the connection with a {@link DomainForbiddenError} naming what is missing;
   * an unreachable warehouse with a DomainError code `'external-unreachable'` (503). */
  draft(body: DomainDraftRequest): Promise<DomainDraft> {
    return domainCall(api.grok_Dapi_Domains_DraftSchema(this.dart, body));
  }

  /** Creates a user-managed domain schema; requires the CreateDomainSchema privilege. Without
   * `manifest` the schema is empty and platform-stored ('usr_<name>'; add tables via
   * schema(name).apply()). With one (`storage.kind: 'external'` — a {@link draft}, edited) it is
   * an external binding ('ext_<name>'): the manifest is validated live against the warehouse
   * before anything is registered, and the answer carries the binding's verdict. `dryRun: true`
   * runs every check and registers nothing — `{status: 'ok', issues: []}`, or exactly the
   * refusal the create would give: a {@link DomainManifestValidationError} whose `errors` are
   * addressed by manifest path, a DomainError code `'schema-name-taken'` / `'invalid-storage'`
   * / `'external-unreachable'`. A literal `true` / `false` / omitted `dryRun` types the answer
   * precisely; a boolean variable answers the union. */
  createSchema(name: string, options: DomainCreateSchemaOptions & {dryRun: true}): Promise<DomainSchemaDryRun>;
  /** The create itself: the schema registered, with its binding's verdict where it is external. */
  createSchema(name: string, options?: DomainCreateSchemaOptions & {dryRun?: false}): Promise<DomainSchemaCreated>;
  /** `dryRun` decided at run time: the dry-run verdict or the created schema. */
  createSchema(name: string, options?: DomainCreateSchemaOptions): Promise<DomainSchemaDryRun | DomainSchemaCreated>;
  /** @hidden */
  createSchema(name: string, options?: DomainCreateSchemaOptions): Promise<DomainSchemaDryRun | DomainSchemaCreated> {
    return domainCall(api.grok_Dapi_Domains_CreateSchema(this.dart, name,
      options?.friendlyName ?? null, options?.description ?? null,
      {manifest: options?.manifest ?? null, dryRun: options?.dryRun ?? false}));
  }

  /** Lifecycle handle for a registered domain schema (mirrors table()). */
  schema(name: string): DomainSchemaClient {
    return new DomainSchemaClient(this.dart, name);
  }

  /** Reflection over the domain registry: the runtime {@link Property} metadata,
   * table info with FK-inverted child tables, and batched display-name resolution —
   * what reflective UI components consume to work on any table without codegen. */
  get registry(): DomainRegistryClient {
    return new DomainRegistryClient();
  }

  /** Drops the client-side domain UI caches (table access, resolved display names)
   * so the next read re-probes server
   * truth. Grant changes made through this client invalidate automatically; call
   * this after out-of-band grant changes (another session, `grok s`, server-side). */
  invalidateUiCaches(): void {
    DomainTableClient.clearDatetimeCache();
    api.grok_Domains_InvalidateUiCaches();
  }
}

/**
 * Reflection over the client-side domain registry (see {@link DomainsDataSource.registry}):
 * schemas → tables → columns → {@link Property} metadata, loaded once per session and
 * shared with the built-in domain UI. Tables are addressed as `'<schema>.<table>'`. */
export class DomainRegistryClient {
  /** {@link Property} objects describing the table's declared columns — the same
   * runtime metadata (type, semType, choices, min/max, nullable, defaultValue) that
   * drives the built-in row editor and server-side validation, get/set-bound to
   * {@link DomainRow} values. `friendlyName` carries the label the platform renders
   * ('Project' for a `project_id` reference), so reflective forms label fields like
   * the built-in surfaces do. Treat the objects as read-only — they are shared with
   * the client-side registry. Rejects with a {@link DomainValidationError} for
   * unknown tables. */
  async rowProperties(table: string): Promise<Property[]> {
    splitDomainTable(table);
    return toJs(await domainCall(api.grok_DomainRegistry_RowProperties(table)));
  }

  /** Registry metadata of one table: display identity (nameColumn, businessKey,
   * singular/plural names), the schema.json description, security mode, audit flag,
   * and the FK-inverted {@link DomainChildTableRef} list that drives detail-table
   * links. */
  tableInfo(table: string): Promise<DomainTableInfo> {
    const [schema, t] = splitDomainTable(table);
    return domainCall(api.grok_DomainRegistry_TableInfo(schema, t));
  }

  /** Batched display-name resolution for row [ids] of [table] (the standard display
   * identity: name-column value → dash-joined business key → id). Requests coalesce
   * client-side into one narrow fetch per table, and every id is cached afterwards —
   * cheap to call per cell/render. EVERY requested id is present as a key; the
   * unresolvable ones (invisible, unknown, nameless) map to `null` rather than being
   * omitted, so `ids.map((id) => names[id])` is always aligned. */
  resolveNames(table: string, ids: string[]): Promise<{[id: string]: string | null}> {
    const [schema, t] = splitDomainTable(table);
    return domainCall(api.grok_Domains_ResolveNames(schema, t, ids));
  }
}

/**
 * Lifecycle handle for one registered domain schema (see {@link DomainsDataSource.schema}):
 * manifest export, partial applies with dry-run change plans, whole-schema audit, and full
 * purge. Mutations apply to user-managed schemas only (package schemas deploy on publish).
 * A name the registry does not have (never registered, or deleted since) rejects every call
 * with a {@link DomainNotFoundError}. */
export class DomainSchemaClient {
  dart: any;

  constructor(dart: any, public readonly name: string) {
    this.dart = dart;
  }

  /** Full manifest reconstructed from the registry (feeds editors; doubles as export), with the
   * `version` and `incarnation` an {@link apply} sends back ({@link DomainRegisteredManifest}). */
  manifest(): Promise<DomainRegisteredManifest> {
    return domainCall(api.grok_Dapi_Domains_GetManifest(this.dart, this.name));
  }

  /** The lossless access snapshot of the schema for its editor ({@link DomainSchemaAccess}): per
   * table its direct grants and its core schema's, per relational column whether it is restricted
   * and to whom, plus the `version` and `incarnation` the snapshot was read at — all from one
   * transaction, so the tokens and the ACLs they stand for agree. What the caller may not Share
   * reads `null` (unknown), never empty. Requires View or Edit on the schema. The deltas an edit
   * derives from it travel in {@link apply} as {@link DomainApplyBody.access}. */
  access(): Promise<DomainSchemaAccess> {
    return domainCall(api.grok_Dapi_Domains_SchemaAccess(this.dart, this.name));
  }

  /** The live catalog of this EXTERNAL binding, shaped like {@link DomainsDataSource.draft}'s
   * answer ({@link DomainDraft}) over the binding's own connection and remote schema — what an
   * editor compares the registered manifest with (tables and columns to add, drift on what is
   * registered); `options.tables` narrows it to those remote tables. Needs Edit on the schema plus
   * GetSchema and Query on the connection — no CreateDomainSchema: an editor need not be able to
   * create. A platform-stored schema has no catalog to draft ({@link DomainUnsupportedError}). */
  draft(options?: {tables?: string[]}): Promise<DomainDraft> {
    return domainCall(api.grok_Dapi_Domains_DraftFor(this.dart, this.name, options?.tables ?? null));
  }

  /** Re-validates an external schema's binding against its warehouse and records the
   * outcome ({@link DomainSchemaValidation}: `status` `'ok'` or the issues by manifest path).
   * Requires Edit on the schema; a platform-stored schema is a {@link DomainUnsupportedError}. */
  validate(): Promise<DomainSchemaValidation> {
    return domainCall(api.grok_Dapi_Domains_ValidateSchema(this.dart, this.name));
  }

  /** Applies a partial manifest ({@link DomainApplyBody}); `dryRun` answers the change plan
   * ({@link DomainApplyPlan}) and moves nothing. Named tables replace their current definition
   * wholesale — everything omitted comes from the registry. A destructive plan requires
   * `confirmDestructive` (else DomainError code 'destructive-confirmation-required', the plan
   * riding in `error.body.plan`); a stale `ifVersion`, or an `ifIncarnation` from another life of
   * the name, rejects with a {@link DomainVersionConflictError}. A literal `true` / `false` /
   * omitted `dryRun` types the answer precisely; a boolean variable answers the union.
   *
   * On a USER-managed schema this requires Edit and `ifVersion` is REQUIRED: the `version` of
   * the manifest the edit was made against (missing → DomainError code 'version-required'); it is
   * checked again under the server's deploy lock, so of two concurrent applies exactly one commits.
   * Such an apply may also change the schema's `friendlyName` and `description`, and — on an
   * external binding — `storage.writable`; any other storage key must repeat the registered value
   * ('storage-immutable'; the kind cannot flip, 'storage-conversion'). Access changes travel in
   * the same apply ({@link DomainAccessDelta}) and are executed in the same transaction, after the
   * manifest change: the answer's `access` reports each op's effect. A dry run on a binding runs
   * the privilege proof and the live validation the commit runs, and answers with the same
   * refusals; its plan is `registrationOnly` (no row counts). A user-schema plan carries `lost`
   * ({@link DomainApplyLost}, counts): per dropped table its direct grants, core-schema grants,
   * restricted columns with their grants, promoted rows with their grants and saved filters — all
   * purged with it; per dropped column its restriction and the saved filters naming it (kept as
   * they are) — and `metadata`, the `{from, to}` of a renamed schema. Dropping a table requires
   * Delete on that table, dropping its columns Edit on it ('forbidden', naming the tables).
   * Bootstrap grants go only to what an apply creates — a retained table keeps its ACL, so a
   * custom permission newly declared on one is granted to nobody until someone with Share grants
   * it. On a PACKAGE-managed schema it is the user-extension path: it requires
   * 'Extend' on the schema entity, `ifVersion` tracks `ext_version` (the plan echoes it as
   * `extVersion`) while the plugin's own version stays frozen, and the writable surface is
   * limited to objects you own — your own tables through `tables` (needs the schema's
   * `extensible.tables` opt-in) and your own columns on plugin tables through `extend`
   * (needs that table's `extensible` opt-in). `extend` is full state for YOUR columns of
   * that table: omitting one you added proposes its drop. Plugin objects are immutable —
   * touching them is a 400 ('plugin-table-not-editable', 'not-extensible',
   * 'schema-not-extensible', 'invalid-extend', 'plugin-schema-not-editable'), and columns
   * you add to a plugin table must stay nullable, non-unique, non-display, and must not
   * cascade deletes. Physical names of extension columns are prefixed server-side; every
   * API surface — reads, writes, filters, and the audit trail — keeps using the logical name,
   * with the exception of raw PostgreSQL error text that quotes an identifier verbatim
   * (a constraint violation naming `fk_<table>_x_<column>`, say). */
  apply(body: DomainApplyBody, options: {dryRun: true}): Promise<DomainApplyPlan>;
  /** The apply itself: the plan with `applied: true` and the access effects as resolved under the lock;
   * an apply that changes nothing writes nothing and answers `applied: false`, `noop: true`. */
  apply(body: DomainApplyBody, options?: {dryRun?: false}): Promise<DomainApplied>;
  /** `dryRun` decided at run time: the plan, or the applied answer. */
  apply(body: DomainApplyBody, options?: {dryRun?: boolean}): Promise<DomainApplyPlan | DomainApplied>;
  /** @hidden */
  apply(body: DomainApplyBody, options?: {dryRun?: boolean}): Promise<DomainApplyPlan | DomainApplied> {
    return domainCall<DomainApplyPlan | DomainApplied>(
      api.grok_Dapi_Domains_ApplySchema(this.dart, this.name, body, options?.dryRun ?? false))
      .finally(() => DomainTableClient.clearDatetimeCache());
  }

  /** Whole-schema history: all tables' events + 'ddl' registry events, newest first. */
  audit(options?: {limit?: number}): Promise<DomainAuditEntry[]> {
    return domainCall(api.grok_Dapi_Domains_SchemaAudit(this.dart, this.name, options?.limit ?? null));
  }

  /** Fully purges a user-managed schema: data, audit partition, registry, entities, permissions.
   * Requires Delete on the schema. `ifIncarnation` (the `incarnation` of {@link manifest} or
   * {@link access}) pins the delete to the schema the caller reviewed: a name deleted and
   * re-created since rejects with a {@link DomainVersionConflictError} and the new schema is kept. */
  delete(options?: {ifIncarnation?: string}): Promise<void> {
    return domainCall<void>(api.grok_Dapi_Domains_DeleteSchema(this.dart, this.name, options?.ifIncarnation ?? null))
      .finally(() => DomainTableClient.clearDatetimeCache());
  }

  /** Direct permission rows on this schema's registry entity (schema-level operation
   * rights, not row-data access — see {@link grant}). Requires Share. */
  grants(): Promise<DomainGrant[]> {
    return domainCall(api.grok_Dapi_Domains_SchemaGrants(this.dart, this.name));
  }

  /** Idempotently grants [permission] on this schema's registry entity to [group] (a group
   * id). Schema grants gate schema-level operations (apply requires Edit, delete requires
   * Delete, sharing requires Share, extending a package schema requires Extend). They do
   * NOT grant access to row data — use `table('s.t').grant()` per table for that.
   * 'Extend' is meaningful on schema entities only: granting it on a table or column
   * schema is a 400. Requires Share. */
  async grant(group: string, permission: DomainPermission): Promise<void> {
    await domainCall(api.grok_Dapi_Domains_SchemaGrant(this.dart, this.name, group, permission));
    api.grok_Domains_InvalidateUiCaches();
  }

  /** Revokes [permission] (or every schema permission when omitted) from [group].
   * Requires Share. */
  async revoke(group: string, permission?: DomainPermission): Promise<void> {
    await domainCall(api.grok_Dapi_Domains_SchemaRevoke(this.dart, this.name, group, permission ?? null));
    api.grok_Domains_InvalidateUiCaches();
  }
}

/**
 * Row CRUD for one domain table. Reads return only rows and columns the current
 * user can see; writes are validated, permission-checked, and audited server-side.
 * Pass a row interface as `TRow` for typed reads/writes, and an insert interface
 * as `TInsert` so {@link insert} enforces required columns (`grok api`-generated
 * clients pass both; see {@link DomainsDataSource.table}). */
export class DomainTableClient<TRow = any, TInsert = DomainRowInsert<TRow>,
    TColumn extends string = string,
    TExpand extends {[key: string]: {}} = {[key: string]: {}},
    TUpdate = Partial<TRow>> {
  dart: any;
  private readonly _datetimeOverride: DomainDatetimeColumns | null;

  /** Registry-resolved datetime columns per `'<schema>.<table>'`, shared across client
   * instances (the generated client map creates a fresh client per property access).
   * Holds promises so concurrent resolutions coalesce; failures are not cached. */
  private static _datetimeCache = new Map<string, Promise<DomainDatetimeColumns>>();

  /** @hidden A schema change can add or drop datetime columns of any table that refers to it. */
  static clearDatetimeCache(): void { DomainTableClient._datetimeCache.clear(); }

  constructor(dart: any, public readonly schema: string, public readonly table: string,
              options?: DomainTableClientOptions) {
    this.dart = dart;
    this._datetimeOverride = options?.datetimeColumns != null || options?.detailDatetimeColumns != null
      ? {own: options.datetimeColumns ?? [], details: options.detailDatetimeColumns ?? {}} : null;
  }

  /**
   * Datetime columns of this table and of its `'details:'` child tables — what JSON
   * reads materialize as dayjs. Resolved from the domain registry (the same column
   * metadata that types them in the first place) and cached per table for the session;
   * explicit {@link DomainTableClientOptions} act as an override and skip the registry.
   * A failed resolution (unregistered table, no session) leaves that read unconverted
   * and is retried on the next one.
   */
  private _datetimes(): Promise<DomainDatetimeColumns> {
    if (this._datetimeOverride != null)
      return Promise.resolve(this._datetimeOverride);
    const address = `${this.schema}.${this.table}`;
    let cached = DomainTableClient._datetimeCache.get(address);
    if (cached == null) {
      cached = (async () => {
        const registry = new DomainRegistryClient();
        // The registry describes DECLARED columns only; the system datetimes exist
        // on every domain table and are prepended by hand.
        const system = ['created_on', 'updated_on'];
        const datetimeNames = (props: Property[]) =>
          props.filter((p) => p.propertyType === 'datetime').map((p) => p.name);
        const props = await registry.rowProperties(address);
        const own = [...system, ...datetimeNames(props)];
        // Master-expand fields ('<fk_column>.<column>') of declared datetime columns:
        // a ref column's semType is its target's '<schema>.<table>' address.
        for (const p of props)
          if (/^\w+\.\w+$/.test(p.semType ?? '')) {
            try {
              for (const c of datetimeNames(await registry.rowProperties(p.semType)))
                own.push(`${p.name}.${c}`);
            } catch (_) { /* an unreadable target leaves its fields unconverted */ }
          }
        const details: {[detailField: string]: string[]} = {};
        for (const child of (await registry.tableInfo(address)).childTables ?? []) {
          try {
            details[child.table] =
              [...system, ...datetimeNames(await registry.rowProperties(`${this.schema}.${child.table}`))];
          } catch (_) { /* an unreadable child leaves its rows unconverted */ }
        }
        return {own, details};
      })();
      DomainTableClient._datetimeCache.set(address, cached);
      cached.catch(() => DomainTableClient._datetimeCache.delete(address));
    }
    return cached.catch(() => ({own: [], details: {}}));
  }

  /** Materializes [datetimes] as dayjs on one JSON row, recursing into the
   * `'details:'` child arrays. */
  private _fromWire(row: any, datetimes: DomainDatetimeColumns): any {
    if (row == null)
      return row;
    for (const c of datetimes.own)
      if (typeof row[c] === 'string')
        row[c] = dayjs(row[c]);
    for (const field of Object.keys(datetimes.details)) {
      const children = row[field];
      if (Array.isArray(children))
        for (const child of children)
          for (const c of datetimes.details[field])
            if (child != null && typeof child[c] === 'string')
              child[c] = dayjs(child[c]);
    }
    return row;
  }

  /** Bare `query()` returns an awaitable {@link DomainQueryBuilder} (it used to resolve
   * all-defaults rows — `await table.query()` behaves identically, and everything chains:
   * `await table.query().where('sku', '=', key).orderBy('created_on', true).top(5)`).
   * Prefer the builder's condition forms and the `cond`/`and`/`or` helpers over
   * template-built filter strings — condition values are bound server-side, so any string
   * value is safe (apostrophes included). */
  query(): DomainQueryBuilder<TRow, TColumn, TExpand, TRow, DataFrame>;
  /** {@link query} with `withAccess`: every row also carries the {@link DomainRowAccess} keys. */
  query(spec: DomainQuerySpec<TColumn, keyof TExpand & string> & {withAccess: true}):
    Promise<(TRow & DomainRowAccess)[]>;
  /** Runs a filtered, sorted, paginated query; resolves to an array of row objects (10k row cap).
   * A declared many-to-many relation expands under its own name into a
   * {@link DomainRelationLink}`[]` (`expand: ['labels']` → `row.labels = [{id, name}, ...]`,
   * capped at 100, ordered by display name, `[]` when there are no visible links). */
  query(spec: DomainQuerySpec<TColumn, keyof TExpand & string>): Promise<TRow[]>;
  query(spec?: DomainQuerySpec<TColumn, keyof TExpand & string>): any {
    if (spec === undefined)
      return new DomainQueryBuilder<TRow, TColumn, TExpand, TRow, DataFrame>(this);
    const datetimes = this._datetimes();
    return domainCall(api.grok_Dapi_Domains_Query(this.dart, this.schema, this.table, spec))
      .then(async (rows: any) => {
        const dt = await datetimes;
        return rows.map((r: any) => this._fromWire(r, dt));
      });
  }

  /** Runs the same query as {@link query} but resolves to a typed DataFrame (d42 wire format,
   * 10M row cap). Columns carry the db property tags (`dbPropertySchema`/`dbPropertyName`),
   * `.choices`, and semantic types; system columns are untagged. `'details:'` expand is
   * JSON-only — use {@link query}; master expand yields flat `'<fk_column>.<name>'` columns.
   * A relation expand yields TWO columns: `'<relation>'` with the display names joined by
   * `', '` (tagged so the grid draws chips) and the hidden companion `'~<relation>.id'` with
   * the ids in the same order — the ids are the source of truth (see
   * {@link DomainRelationLink}). */
  async queryDf(spec: DomainQuerySpec<TColumn, keyof TExpand & string> = {}): Promise<DataFrame> {
    const df: DataFrame = await domainCall(api.grok_Dapi_Domains_QueryDf(this.dart, this.schema, this.table, spec));
    // The server tags only CSV export: a binary-export tag would drop the columns
    // from its own d42 response, so that one is stamped here, once.
    for (const name of df.columns.names())
      if (name.startsWith('~')) {
        const col = df.columns.byName(name)!;
        col.meta.includeInBinaryExport = false;
        col.meta.includeInCsvExport = false;
      }
    return df;
  }

  /** Grouped aggregation over the rows and columns visible to the caller (10k row cap);
   * resolves to result rows named by group column / measure alias. Alias measures with `as`
   * (and pass literal groupBy) to get typed result keys; without them, cast or use `aggregateDf`.
   * The spec carries a whole {@link DomainReadScope}: `search` and `deleted` narrow the
   * aggregated rows exactly as they narrow {@link query}, so a summary and a list agree. */
  aggregate<TGroup extends string = never, TAlias extends string = never>(
    spec: DomainAggregateSpec<TColumn, TGroup, TAlias>): Promise<DomainAggregateRow<TGroup | TAlias>[]> {
    return domainCall(api.grok_Dapi_Domains_Aggregate(this.dart, this.schema, this.table, spec));
  }

  /** Fetches one row by id; resolves to null if the row does not exist or is not visible
   * (typed `TRow` for backward compatibility — guard against null, or use `first`). */
  get(id: string): Promise<TRow>;
  /** {@link get} with the row's {@link DOMAIN_ACCESS_COLUMNS} (`~can_edit`, `~can_delete`,
   * `~can_share`) — the {@link DomainRowAccess} keys beside the row's own. */
  get(id: string, options: {withAccess: true; deleted: 'include' | 'only'}):
    Promise<TRow & DomainRowAccess & {'~is_deleted': boolean}>;
  get(id: string, options: {withAccess: true; deleted?: 'exclude'}): Promise<TRow & DomainRowAccess>;
  /** {@link get} scoped by `options.deleted` (see {@link DomainQuerySpec.deleted}): `'include'`
   * or `'only'` make a soft-deleted row addressable — it comes back carrying `~is_deleted` and
   * is read-only until {@link restore} brings it back. */
  get(id: string, options: {deleted: 'include' | 'only'; withAccess?: false}):
    Promise<TRow & {'~is_deleted': boolean}>;
  get(id: string, options?: {withAccess?: boolean; deleted?: DomainQuerySpec['deleted']}): Promise<TRow>;
  async get(id: string, options?: {withAccess?: boolean; deleted?: DomainQuerySpec['deleted']}): Promise<TRow> {
    const datetimes = this._datetimes();
    const row = await domainCall(api.grok_Dapi_Domains_GetRow(this.dart, this.schema, this.table, id,
      options?.withAccess ?? false, options?.deleted ?? 'exclude'));
    return this._fromWire(row, await datetimes);
  }

  /** Inserts a single row or a small array of rows; resolves to per-row reports
   * (`{id, created}`, or `{status: 'duplicate', existingId}` on a business-key match —
   * pass `options.errorOnDuplicate` to reject duplicates with a
   * {@link DomainValidationError} instead, its `isDuplicate` set).
   * For tables that declare `"idempotency": true`, pass an `idempotencyKey` (UUID) row field
   * to make retries safe: a replay returns the existing id with `status: 'idempotent-replay'`.
   *
   * A payload may carry declared many-to-many relations as lists of target row ids
   * (`{title: 'Crash', labels: [id1, id2]}`); the junction rows are written in the same
   * transaction as the row, so a target that is missing or invisible fails the WHOLE row
   * with `code: 'not-visible-or-missing'`. A row that dedups to an existing one
   * (`status: 'duplicate'` / `'idempotent-replay'`) IGNORES its relation values — a replay
   * never mutates the existing row's links. Creating the target and linking it in one shot
   * is a {@link DomainsDataSource.transaction} with `'$ref'` placeholders inside the list.
   * `batch` does NOT accept relation keys — use insert/update. */
  insert(rows: TInsert | TInsert[], options?: {errorOnDuplicate?: boolean}): Promise<DomainInsertResult[]> {
    return domainCall(api.grok_Dapi_Domains_Insert(this.dart, this.schema, this.table, rows,
      options?.errorOnDuplicate ?? false));
  }

  /** Partially updates a row; pass `options.version` (the version the client last read) for
   * optimistic concurrency — the update fails with a {@link DomainVersionConflictError} if the
   * row has changed since. Resolves to `{id, version}` (version increments on every update).
   *
   * `options.expected` is the guard for EXTERNAL tables (`support.concurrency === 'expected'`):
   * the values of some columns as last read, AND-ed to the row's key. A mismatch rejects with a
   * {@link DomainVersionConflictError} whose `body.expected` / `body.current` name what moved;
   * `{}` guards nothing. `version` is for platform-stored tables and `expected` for external
   * ones — the two never cross storages ({@link DomainValidationError}); a column the warehouse
   * cannot guard (float, datetime, null or empty text, a key) rejects with a
   * {@link DomainUnsupportedError} whose `op` is `'expected'`.
   *
   * `values` may also carry declared many-to-many relations as lists of target row ids, with
   * **SET-REPLACE semantics over the links you can SEE**: the list becomes the visible link
   * set, `[]` clears it, and an ABSENT relation key leaves the relation untouched. Links whose
   * junction row or target row the caller cannot view are never diffed and therefore never
   * removed — a replace can only destroy links its author knows about, so "the replace didn't
   * remove that label" is the design, not a bug. A relations-only update still bumps the row
   * version, so `options.version` covers the links too. `grok api`-generated clients name the
   * relations in their `<Table>Update` type and pass it as the client's fifth generic;
   * untyped callers keep `Partial<TRow>`. */
  update(id: string, values: TUpdate, options?: {version?: number; expected?: Partial<TRow>}): Promise<DomainUpdateResult> {
    return domainCall(api.grok_Dapi_Domains_Patch(this.dart, this.schema, this.table, id, values, options));
  }

  /** Judges the same payload and writes NOTHING (see {@link DomainBatchOptions.validateOnly}):
   * the server runs the whole commit path and rolls it back, so the per-row `predicted` verdicts
   * are the ones a real commit would produce. No row, no audit entry, no auto-number, no
   * notification — and no id, because the id of a rolled-back insert does not exist. The
   * verdicts are a prediction against the table as it is NOW; a concurrent write can change
   * them before the commit. Needs {@link DomainSupport.writes} like the commit does. */
  batch(data: DataFrame | string | object[] | Uint8Array,
        options: DomainBatchOptions & {validateOnly: true}): Promise<DomainBatchValidation>;
  /** Bulk upload: a DataFrame (sent as d42), a CSV string, an array of row objects, or raw
   * bytes (`options.format`: `'d42'` default, `'parquet'` converted via the Arrow package).
   * `options.mode: 'upsert'` merges by the table's business key. Resolves to the batch report;
   * a failure that carries the per-row report (e.g. an allOrNothing abort) resolves with
   * `error` set, report-less failures reject. Declared many-to-many relations are REJECTED
   * here (the set diff is per row and would defeat the set-based load) — link with
   * {@link insert} / {@link update}. */
  batch(data: DataFrame | string | object[] | Uint8Array,
        options?: DomainBatchOptions): Promise<DomainBatchReport>;
  batch(data: DataFrame | string | object[] | Uint8Array, options: DomainBatchOptions = {}): Promise<any> {
    const format = data instanceof DataFrame ? 'df' : typeof data === 'string' ? 'csv' :
      data instanceof Uint8Array ? (options.format ?? 'd42') : 'json';
    return domainCall(api.grok_Dapi_Domains_Batch(this.dart, this.schema, this.table,
      data instanceof DataFrame ? data.dart : data, format, options));
  }

  /** Deletes a row — softly unless the table declares `softDelete: false` (engine-enforced cascade/restrict/setnull for declared relations;
   * a restrict reference rejects with a {@link DomainRestrictError}). */
  delete(id: string): Promise<void> {
    return domainCall(api.grok_Dapi_Domains_Delete(this.dart, this.schema, this.table, id));
  }

  /** Brings a soft-deleted row back (the Delete right is what restores, and the audit trail
   * gets an `'undelete'` entry). A row whose reference points at a still-deleted parent is
   * refused with a {@link DomainRestrictError} naming that column — restore the parent first;
   * nothing deleted under that id rejects like a missing row. Find the candidates with
   * `query({deleted: 'only'})` ({@link DomainQuerySpec.deleted}). */
  restore(id: string): Promise<DomainRestoreResult> {
    return domainCall(api.grok_Dapi_Domains_Restore(this.dart, this.schema, this.table, id));
  }

  /** Soft-deletes up to `options.limit` (≤1000, default 1000) matching rows you may delete,
   * oldest first, in ONE transaction; referential actions apply per row and a restrict
   * reference rejects the whole call ({@link DomainRestrictError} — nothing is deleted).
   * The filter is required — an empty one rejects with a {@link DomainValidationError}.
   * Each row runs through the per-row engine (cascade fan-out, audit), so this is not a
   * free bulk sweep: prefer a narrow filter and a modest limit, and loop while `hasMore`
   * for larger sets. A row already gone by its turn (deleted concurrently, or eaten by an
   * earlier row's cascade) is skipped, not an error. */
  deleteWhere(filter: DomainFilter<TColumn>, options?: {limit?: number}): Promise<DomainDeleteReport> {
    return domainCall(api.grok_Dapi_Domains_DeleteWhere(this.dart, this.schema, this.table,
      filter, options?.limit ?? null));
  }

  /** Applies [values] to up to `options.limit` (≤1000, default 1000) matching rows you may edit,
   * oldest first, in ONE transaction — the bulk-edit primitive (`updateWhere('id in ("…","…")',
   * {status_id: closedId})` for a selection, a real filter for everything that matches).
   * The filter is required — an empty one rejects with a {@link DomainValidationError} — and
   * rows you may see but not edit are silently not selected. `values` is validated once, like
   * an {@link update} payload: an immutable, system or `~` column, a relation name, or a value
   * the column refuses rejects the WHOLE call ({@link DomainValidationError}); so does any row
   * that fails on its turn — nothing is written. A row gone by then (deleted concurrently) is
   * skipped, not an error. Each row runs through the per-row engine (validation, audit), so
   * prefer a narrow filter and a modest limit, and loop while `hasMore`. */
  updateWhere(filter: DomainFilter<TColumn>, values: TUpdate,
              options?: {limit?: number}): Promise<DomainUpdateReport> {
    return domainCall(api.grok_Dapi_Domains_UpdateWhere(this.dart, this.schema, this.table,
      filter, values, options?.limit ?? null));
  }

  /** Ancestors of [id] in a table that declares a hierarchy ({@link DomainTableInfo.hierarchy}),
   * root first — what a breadcrumb renders in front of the row. The row ITSELF is not in the
   * list, so a root resolves to `[]`. Every level passes the View predicate, so a chain through
   * an ancestor the caller cannot see is TRUNCATED (the visible tail, no hole and no leak), and
   * a non-hierarchy table rejects with a {@link DomainUnsupportedError}. Depth is capped at 64. */
  pathTo(id: string): Promise<{id: string; name: string}[]> {
    return domainCall(api.grok_Dapi_Domains_PathTo(this.dart, this.schema, this.table, id));
  }

  /** Creates the entities row for a domain row so it can be individually shared. */
  promote(id: string): Promise<{id: string; promoted: boolean}> {
    return domainCall(api.grok_Dapi_Domains_Promote(this.dart, this.schema, this.table, id));
  }

  /** Returns the row's audit trail (before/after diffs, in-transaction with each write), oldest
   * first: the newest `limit` events (default 100, at most 1000) whose `id` is below `before`.
   * A page shorter than `limit` reaches the row's first event. */
  audit(id: string, options?: {limit?: number; before?: number}): Promise<DomainAuditEntry[]> {
    return domainCall(api.grok_Dapi_Domains_RowAudit(this.dart, this.schema, this.table, id,
      options?.limit ?? null, options?.before ?? null));
  }

  /** Batched facet computation for filter panels: category counts, histograms, min/max, row count,
   * and column profiling in one round trip — counts under all other filters, bounds under the row
   * predicate only (the stable-axis exception; see {@link DomainFacetsSpec}). All results respect
   * the row predicate and column security. Resolves to `{facets: {<id>: <result>}}` —
   * `'categories'` results as `{categories: DomainFacetCategory[], hasMore}`, `'histogram'` as
   * `{min, max, buckets, totalBuckets, nulls}` — `buckets` counted under the other filters,
   * `totalBuckets` under the row predicate only (datetime bounds are ISO-8601 strings), `'minMax'` as
   * `{min, max}`, `'count'` as `{count}`, `'plan'` as `{columns: [{name, distinct, min?, max?}]}`. */
  facets<TId extends string = string, TKind extends DomainFacetKind = DomainFacetKind>(
    spec: DomainFacetsSpec<TColumn, TId, TKind>): Promise<{facets: {[K in TId]: DomainFacetResultOf<TKind>}}> {
    return domainCall(api.grok_Dapi_Domains_Facets(this.dart, this.schema, this.table, spec));
  }

  /** Rows matching one {@link DomainReadScope} — the same `{filter, search, deleted}` object
   * {@link query} takes, so a paged source's total (a trash list's included) can never disagree
   * with the rows it counts. Omit it for the whole table. */
  count(scope?: DomainReadScope<TColumn>): Promise<number>;
  /** @deprecated pass one scope: `count({filter, search, deleted})`. */
  count(filter?: DomainFilter<TColumn>,
        options?: {search?: string; deleted?: DomainQuerySpec['deleted']}): Promise<number>;
  async count(a?: any, b?: any): Promise<number> {
    const {filter, search, deleted} = DomainTableClient._scopeOf(a, b);
    if ((search == null || search === '') && (deleted == null || deleted === 'exclude'))
      return domainCall(api.grok_Dapi_Domains_Count(this.dart, this.schema, this.table, filter ?? null));
    const spec: any = {measures: [{fn: 'count'}]};
    if (search != null && search !== '')
      spec.search = search;
    if (deleted != null)
      spec.deleted = deleted;
    if (filter != null)
      spec.filter = filter;
    const rows = await this.aggregate(spec);
    return rows.length === 0 ? 0 : Number((rows[0] as any).count);
  }

  /** True when at least one row matches the scope. */
  exists(scope?: DomainReadScope<TColumn>): Promise<boolean>;
  /** @deprecated pass one scope: `exists({filter, search, deleted})`. */
  exists(filter?: DomainFilter<TColumn>,
         options?: {search?: string; deleted?: DomainQuerySpec['deleted']}): Promise<boolean>;
  async exists(a?: any, b?: any): Promise<boolean> {
    return (await this.count(DomainTableClient._scopeOf<TColumn>(a, b))) > 0;
  }

  /** Tells the scope object from the deprecated `(filter, options)` pair: a filter may itself be
   * an object (a {@link DomainCondition}), so the discriminator is spelled once, here. */
  private static _scopeOf<T extends string = string>(a: any, b?: any): DomainReadScope<T> {
    const isScope = a != null && typeof a === 'object' && !Array.isArray(a) && !('property' in a) &&
      !('operator' in a) && b === undefined;
    return isScope ? a : {filter: a ?? undefined, ...(b ?? {})};
  }

  /** First matching row or null; shorthand for query({...spec, limit: 1}). */
  async first(spec?: DomainQuerySpec<TColumn, keyof TExpand & string>): Promise<TRow | null> {
    const rows = await this.query({...spec, limit: 1});
    return rows.length === 0 ? null : rows[0];
  }

  /** Business-key (or any equality-set) lookup; ambiguous or absent → null. */
  async getByKey(keyValues: Partial<TRow>): Promise<TRow | null> {
    const datetimes = this._datetimes();
    const row = await domainCall(api.grok_Dapi_Domains_GetByKey(this.dart, this.schema, this.table, keyValues));
    return this._fromWire(row, await datetimes);
  }

  /** Rows for [ids] as a typed DataFrame: the 'id' column plus [fields] (default: all
   * visible columns). Chunked client-side at 100k ids; row predicate + column security
   * apply (missing/invisible ids are absent rows). An empty [ids] list short-circuits to
   * an empty ZERO-COLUMN frame — even when [fields] are requested. */
  fetchFields(ids: string[], fields?: TColumn[]): Promise<DataFrame> {
    return domainCall(api.grok_Dapi_Domains_FetchFields(this.dart, this.schema, this.table, ids, fields ?? null));
  }

  /** {@link aggregate} returning a typed d42 DataFrame (10k row cap, both formats). */
  aggregateDf(spec: DomainAggregateSpec<TColumn>): Promise<DataFrame> {
    return domainCall(api.grok_Dapi_Domains_AggregateDf(this.dart, this.schema, this.table, spec));
  }

  /** Inserts or merges ONE row by the table's business key (requires businessKey).
   * Rides the batch engine in upsert mode; failures (invalid values, missing
   * business-key column) reject with a {@link DomainValidationError}. */
  upsert(row: TInsert): Promise<{id: string; status: 'inserted' | 'updated'}> {
    return domainCall(api.grok_Dapi_Domains_Upsert(this.dart, this.schema, this.table, row));
  }

  /** Table-wide audit trail, newest first; limit clamps to [1, 1000]. */
  auditLog(options?: {limit?: number}): Promise<DomainAuditEntry[]> {
    return domainCall(api.grok_Dapi_Domains_TableAudit(this.dart, this.schema, this.table, options?.limit ?? null));
  }

  /** The table's change token — "did anything change?" as ONE indexed read instead of an
   * aggregate per open list. `seq` moves by exactly one per write TRANSACTION that touched this
   * table's rows (a 50-row batch and a 3-op transaction each move it once, a rolled-back or
   * validate-only write not at all), and `at` is when it last moved — null until the first
   * write. A poll compares `seq` with the one it held; anything else about the change
   * (which rows, by whom) comes from a re-read or {@link auditLog}.
   *
   * Needs View on the securing entity: a caller that reaches rows only through per-row grants
   * is refused with a {@link DomainForbiddenError} and has to fall back to counting. */
  version(): Promise<DomainTableVersion> {
    return domainCall(api.grok_Dapi_Domains_Version(this.dart, this.schema, this.table));
  }

  /** Subscribes the current user to change notifications for the table (or one row when
   * [id] is given; row watch requires the table's audit trail). Resolves to whether the
   * server confirmed the subscription. */
  watch(id?: string): Promise<boolean> {
    return domainCall(api.grok_Dapi_Domains_Watch(this.dart, this.schema, this.table, id ?? null));
  }

  /** Removes the table (or row, when [id] is given) subscription; resolves to whether the
   * server confirmed the removal. */
  unwatch(id?: string): Promise<boolean> {
    return domainCall(api.grok_Dapi_Domains_Unwatch(this.dart, this.schema, this.table, id ?? null));
  }

  /** Whether the current user watches the table (or row, when [id] is given). */
  isWatching(id?: string): Promise<boolean> {
    return domainCall(api.grok_Dapi_Domains_IsWatching(this.dart, this.schema, this.table, id ?? null));
  }

  /** Effective {@link DomainAccess} of the CURRENT user on this table,
   * composed by the server from the predicates its reads and writes apply
   * (`GET /domains/{schema}/{table}/access`). Cached per registry generation +
   * user; grant changes made through this client drop the cache automatically,
   * out-of-band changes require {@link DomainsDataSource.invalidateUiCaches}. Rejects
   * with a {@link DomainValidationError} for unknown tables. Also carries
   * {@link DomainAccess.support} — what the TABLE can do at all, which does not depend on the
   * caller and is what a client gates optional affordances on. */
  access(): Promise<DomainAccess> {
    return domainCall(api.grok_Domains_Access(this.schema, this.table));
  }

  /** Direct permission rows on this table's registry entity. Requires Share. */
  grants(): Promise<DomainGrant[]> {
    return domainCall(api.grok_Dapi_Domains_TableGrants(this.dart, this.schema, this.table));
  }

  /** Idempotently grants [permission] on this table to [group] (a group id). Requires Share. */
  async grant(group: string, permission: DomainPermission): Promise<void> {
    await domainCall(api.grok_Dapi_Domains_TableGrant(this.dart, this.schema, this.table, group, permission));
    api.grok_Domains_InvalidateUiCaches();
  }

  /** Revokes [permission] (or all four when omitted) from [group]. Requires Share. */
  async revoke(group: string, permission?: DomainPermission): Promise<void> {
    await domainCall(api.grok_Dapi_Domains_TableRevoke(this.dart, this.schema, this.table,
      group, permission ?? null));
    api.grok_Domains_InvalidateUiCaches();
  }

  /** Restricts [column] to its own single-column property schema and grants [group] View on
   * it — afterwards only grantees (and admins) see the column. Returns the per-column
   * schema {id, name} (a further grants target). Requires Share on the core schema;
   * jsonb columns are managed via their property schema (DomainError). Out of scope on
   * this surface: listing a per-column schema's own grants (keep the returned id), and
   * property-schema grants in general (server-supported; no JS surface yet). */
  async shareColumn(column: TColumn, group: string, permission?: DomainPermission): Promise<{id: string; name: string}> {
    const res = await domainCall(api.grok_Dapi_Domains_ShareColumn(this.dart, this.schema, this.table,
      column, group, permission ?? 'View'));
    api.grok_Domains_InvalidateUiCaches();
    return res;
  }

  /** Restricts [column] without granting anyone (inverse: {@link restoreColumnVisibility}). */
  async restrictColumn(column: TColumn): Promise<{id: string; name: string}> {
    const res = await domainCall(api.grok_Dapi_Domains_RestrictColumn(this.dart, this.schema, this.table, column));
    api.grok_Domains_InvalidateUiCaches();
    return res;
  }

  /** Deletes the per-column schema with its grants; the column rejoins the
   * everyone-visible core schema. */
  async restoreColumnVisibility(column: TColumn): Promise<void> {
    await domainCall(api.grok_Dapi_Domains_RestoreColumnVisibility(this.dart, this.schema, this.table, column));
    api.grok_Domains_InvalidateUiCaches();
  }

  /** Insert-or-update by row identity: no id → insert; id → version-checked partial update
   * (uses row.version when present). System columns other than the addressing id/version, the
   * `'~'` service columns and master-expand fields are stripped from the payload, so spreading a
   * read row is safe. Resolves to the row merged
   * with the new id/version — NB: re-saving an OLD object after a successful save carries its
   * stale version and rejects with a {@link DomainVersionConflictError}; keep the resolved
   * row. An id-less save whose business key matches an existing row is a TRUE
   * insert-or-update: the values are applied to the existing row as a versioned update
   * (retried on conflict), so save() never resolves a version-less row. An idempotency-key
   * replay applies nothing — the original insert already did — and resolves the existing
   * row's fresh version (rejects {@link DomainNotFoundError} when that row is no longer
   * visible). The unversioned
   * (last-write-wins) update remains available ONLY by deliberately constructing
   * `{id}` without a version — never as a side effect of a duplicate. */
  async save(row: Partial<TRow> & {id?: string; version?: number}): Promise<TRow> {
    const values: any = {};
    for (const k of Object.keys(row))
      if (!(DOMAIN_SYSTEM_COLUMNS as readonly string[]).includes(k) && !k.startsWith('~') && !k.includes('.'))
        values[k] = (row as any)[k];
    if (row.id == null) {
      const [res] = await this.insert(values);
      if (res.status === 'duplicate') {
        // The duplicate insert wrote NOTHING — land the caller's values on the
        // existing row under the optimistic check (fresh read + retry).
        const upd = await this.updateWithRetry(res.id, () => values);
        return {...(row as any), id: res.id, version: upd!.version};
      }
      if (res.status === 'idempotent-replay') {
        // The ORIGINAL insert already applied these values; report its state.
        const fresh = await this.get(res.id);
        if (fresh == null)
          throw new DomainNotFoundError(`Row "${res.id}" not found in ${this.schema}.${this.table}`,
            404, {error: 'not-found', id: res.id});
        return {...(row as any), id: res.id, version: (fresh as any).version};
      }
      return {...(row as any), id: res.id, version: res.version};
    }
    const res = await this.update(row.id, values, row.version != null ? {version: row.version} : undefined);
    return {...(row as any), id: res.id, version: res.version};
  }

  /** Read-modify-write with optimistic retry: fetches the fresh row, applies [mutate], writes
   * with the fresh version; retries on DomainVersionConflictError (`maxRetries` counts
   * retries after the initial attempt — default 5 retries = up to 6 attempts, no backoff).
   * [mutate] returning null skips the write (resolves null). Rejects
   * {@link DomainNotFoundError} when the row is invisible/absent, and {@link DomainError}
   * (code 'no-version') when the fresh row carries no version — the write never silently
   * degrades to an unversioned (last-write-wins) update. For multi-op flows
   * (e.g. a guarded transaction), use `DG.retryOnVersionConflict` directly with the fresh
   * read inside the action. */
  updateWithRetry(id: string, mutate: (fresh: TRow) => TUpdate | null,
      options?: {maxRetries?: number}): Promise<DomainUpdateResult | null> {
    return retryOnVersionConflict(async () => {
      const fresh = await this.get(id);
      if (fresh == null)
        throw new DomainNotFoundError(`Row "${id}" not found in ${this.schema}.${this.table}`,
          404, {error: 'not-found', id: id});
      const version = (fresh as any).version;
      if (version == null)
        throw new DomainError(`updateWithRetry: row "${id}" carries no version — cannot update optimistically`,
          0, {error: 'no-version'});
      const values = mutate(fresh);
      if (values == null)
        return null;
      return await this.update(id, values, {version});
    }, options);
  }

  /** Saved filter presets of this table — shareable entities carrying filter panel states. */
  get filters(): DomainSavedFiltersClient {
    return new DomainSavedFiltersClient(this.dart, this.schema, this.table);
  }
}

/**
 * Saved filter presets of one domain table (see {@link DomainTableClient.filters}): small
 * shareable entities carrying the filter panel's state maps. Sharing uses the standard entity
 * permission machinery ({@link Dapi.permissions}); the server scopes {@link list} to what the
 * caller can see. */
export class DomainSavedFiltersClient {
  dart: any;

  constructor(dart: any, public readonly schema: string, public readonly table: string) {
    this.dart = dart;
  }

  /** Presets of this table visible to the current user, ordered by name. */
  list(): Promise<DomainSavedFilterInfo[]> {
    return domainCall(api.grok_Dapi_Domains_ListFilters(this.dart, this.schema, this.table));
  }

  /** Saves a preset for the caller; pass `options.id` to update an existing preset in place
   * (the original author is preserved). Resolves to the saved preset. */
  save(name: string, states: {[column: string]: any}, options?: {id?: string}): Promise<DomainSavedFilterInfo> {
    return domainCall(api.grok_Dapi_Domains_SaveFilter(this.dart, this.schema, this.table, name, states, options?.id));
  }

  /** Deletes a preset (requires the entity Delete permission). */
  delete(id: string): Promise<void> {
    return domainCall(api.grok_Dapi_Domains_DeleteFilter(this.dart, id));
  }
}

/**
 * Functionality for working with remote tables */
export class TablesDataSource extends HttpDataSource<TableInfo> {
  constructor(s: any) {
    super(s);
  }

  /** Saves a dataframe remotely.
   * Sample: {@link https://public.datagrok.ai/js/samples/data-access/save-and-load-df} */
  uploadDataFrame(dataFrame: DataFrame): Promise<string> {
    return api.grok_Dapi_TablesDataSource_UploadDataFrame(this.dart, dataFrame.dart);
  }

  /** Loads a dataframe by id.
   * Sample: {@link https://public.datagrok.ai/js/samples/data-access/save-and-load-df}
   * @param id - dataframe id */
  getTable(id: string): Promise<DataFrame> {
    return api.grok_Dapi_TablesDataSource_GetTable(this.dart, id);
  }
}

export class DockerDataSource {
  /** DockerImages API endpoint */
  get dockerImages(): DockerImagesDataSource {
    return new DockerImagesDataSource(api.grok_Dapi_DockerImages());
  }

  /** Dockerfiles API endpoint */
  get dockerContainers(): DockerContainersDataSource {
    return new DockerContainersDataSource(api.grok_Dapi_DockerContainers());
  }

  getServiceLogs(serviceName: string, limit: number): Promise<string> {
    return api.grok_Dapi_DockersDataSource_GetServiceLogs(serviceName, limit);
  }

  getAvailableServices(): Promise<string[]> {
    return api.grok_Dapi_DockersDataSource_GetAvailableServices();
  }

  /** Whether the server can run containers: Grok Spawner is switched on (`enabled`) and its last poll found
   * no connection failure (`isActive`). Resolves `{enabled: false}`, with no `isActive`, when the status
   * could not be read. */
  getStatus(): Promise<DockerStatus> {
    return api.grok_Dapi_DockersDataSource_GetStatus();
  }
}

/** Grok Spawner status, see {@link DockerDataSource.getStatus}. */
export interface DockerStatus {
  /** Grok Spawner is switched on for this server. */
  enabled: boolean,
  /** No recent connection failure: the server's last poll of Grok Spawner succeeded. This is not a live probe.
   * Absent when the status could not be read. */
  isActive?: boolean,
}

/** Functionality to work with predictive models. */
export class ModelsDataSource extends HttpDataSource<Model> {

  constructor(s: any) {
    super(s);
  }

  /** Returns the file of the model. Rejects when the caller may not view the model,
   * or when the server has no file for it. */
  getBlob(modelId: string): Promise<Uint8Array> {
    return api.grok_Dapi_Models_GetBlob(modelId);
  }
}

/** Functionality to work with Docker images. See also {@link DockerContainersDataSource}. */
export class DockerImagesDataSource extends HttpDataSource<DockerImage> {

  constructor(s: any) {
    super(s);
  }

  /**
   * Revalidates Docker image (checks that image exists and is pullable).
   * @param imageId - ID of the {@link DockerImage} to revalidate.
   * @returns promise that resolves with void or throws Exception if something went wrong. */
  revalidate(imageId: string): Promise<void> {
    return api.grok_Dapi_DockerImagesDataSource_Rebuild(this.dart, imageId);
  }
}

/** Functionality to work with Docker containers.
 * See help: {@link https://datagrok.ai/help/develop/how-to/docker_containers}. */
export class DockerContainersDataSource extends HttpDataSource<DockerContainer> {
  constructor(s: any) {
    super(s);
  }

  /**
   * Runs container.
   * @param containerId - ID of the {@link DockerContainer} to be run.
   * @param awaitStart - if [true] promise will not be resolved until the container is started,
   * otherwise, it doesn't wait for start and resolves immediately after the container is queued for start.
   * @returns promise that resolves with void or throws Exception if something went wrong. */
  run(containerId: string, awaitStart: boolean = false): Promise<void> {
    return api.grok_Dapi_DockerContainersDataSource_Run(this.dart, containerId, awaitStart);
  }

  /**
   * Stops container.
   * @param containerId - ID of the {@link DockerContainer} to be stopped.
   * @param awaitStop - if [true] promise will not be resolved until the container is stopped,
   * otherwise, it doesn't wait for a stop and resolves immediately after the container is queued for a stop.
   * @returns or throws Exception if something went wrong. */
  stop(containerId: string, awaitStop: boolean = false): Promise<void> {
    return api.grok_Dapi_DockerContainersDataSource_Stop(this.dart, containerId, awaitStop);
  }

  /**
   * Proxies URL requests to Docker containers via Datagrok server with the same interface as [fetch](https://developer.mozilla.org/en-US/docs/Web/API/Fetch_API). Returns response
   * from the containers as it is. If an error occurs on the server side returns a response with "application/json"
   * Content-Type and JSON body with field "datagrok-error" that describes the cause. If container status is incorrect
   * for performing requests returns a response with a 400 status code. If something goes wrong in the server workflow,
   * it returns a response with a 500 status code. Any other cases are the result of direct requests to the container itself.
   * @param containerId - ID of the {@link DockerContainer} to which the http request should be sent.
   * @param path - URI without scheme and authority component.
   * @param params - parameters of the request.
   * @returns promise that resolves with [Response](https://developer.mozilla.org/en-US/docs/Web/API/Response). */
  async fetchProxy(containerId: string, path: string, params?: RequestInit): Promise<Response> {
    params ??= {};
    params.method ??= 'GET';
    params.credentials = 'include';
    if (!path.startsWith('/')) path = `/${path}`;
    return fetch(`${api.grok_Dapi_Root()}/docker/containers/proxy/${containerId}${path}`, params);
  }

  /**
   * Proxies WebSocket connection to Docker containers via Datagrok server. Returns ready WebSocket that is connected through the server to the
   * Docker container WebSocket endpoint. If container status is incorrect or there is error while establishing WebSocket connection to Docker container, caller will receive an error.
   * After the WebSocket is returned, caller can do anything with it and should take care of reconnection. After the caller closes the connection, server will close
   * proxied Docker WebSocket connection.
   * @param containerId - ID of the {@link DockerContainer} to which the WebSocket connection will be established.
   * @param path - URI without scheme and authority component that points to endpoint inside  the Docker container
   * @param timeout - Timeout in ms for initial connection establishment. Set it to higher values if you are using container with on_demand configuration set to `true`. */
  async webSocketProxy(containerId: string, path: string, timeout: number = 60000): Promise<WebSocket> {
    if (!path.startsWith('/')) path = `/${path}`;

    return new Promise<WebSocket>((resolve, reject) => {
      const socket = new WebSocket(`${api.grok_Dapi_WS_Root()}/docker/containers/proxy-ws/${containerId}${path}`);

      let timeoutTimer = setTimeout(() => {
        cleanup();
        socket.close(4001, "Timeout waiting for Docker container");
        reject(new Error("Timeout waiting for Docker container"));
      }, timeout);

      // Wait for the CONNECTED message from the server.
      // Message indicates that this and Docker container WebSockets are connected to each other.
      const onMessage = (event: MessageEvent) => {
        if (event.data === "CONNECTED") {
          clearTimeout(timeoutTimer);
          cleanup();
          resolve(socket);
        }
      };

      const onClose = (event: CloseEvent) => {
        clearTimeout(timeoutTimer);
        cleanup();
        reject(new Error(`Could not open WebSocket connection: ${event.reason}`));
      };

      // Unfortunately, event doesn't have error reference
      const onError = (_: Event) => {
        clearTimeout(timeoutTimer);
        cleanup();
        reject(new Error("WebSocket encountered an error"));
      };

      function cleanup() {
        socket.removeEventListener("message", onMessage);
        socket.removeEventListener("close", onClose);
        socket.removeEventListener("error", onError);
      }

      socket.addEventListener("message", onMessage);
      socket.addEventListener("close", onClose);
      socket.addEventListener("error", onError);
    });
  }

  /**
   * This is the synchronous version of the function {@link webSocketProxy}. Note that the container won't be
   * ready to accept messages immediately after this function returns. If your application logic requires sending
   * a message right away, consider using the asynchronous version.
   * @param containerId - ID of the {@link DockerContainer} to which the WebSocket connection will be established.
   * @param path - URI without scheme and authority component that points to endpoint inside  the Docker container
   * @param timeout - Timeout in ms for initial connection establishment. Set it to higher values if you are using container with on_demand configuration set to `true`. */
  webSocketProxySync(containerId: string, path: string, timeout: number = 60000): WebSocket {
    const socket = new WebSocket(`${api.grok_Dapi_WS_Root()}/docker/containers/proxy-ws/${containerId}${path}`);
    new Promise((resolve, reject) => {
      let timeoutTimer = setTimeout(() => {
        cleanup();
        socket.close(4001, "Timeout waiting for Docker container");
        reject(new Error("Timeout waiting for Docker container"));
      }, timeout);

      const onMessage = (event: MessageEvent) => {
        if (event.data === "CONNECTED") {
          clearTimeout(timeoutTimer);
          cleanup();
          resolve(socket);
        }
      };

      const onClose = (event: CloseEvent) => {
        clearTimeout(timeoutTimer);
        cleanup();
        reject(new Error(`Could not open WebSocket connection: ${event.reason}`));
      };

      const onError = (_: Event) => {
        clearTimeout(timeoutTimer);
        cleanup();
        socket.close(4001, "WebSocket encountered an error");
        reject(new Error("WebSocket encountered an error"));
      };

      function cleanup() {
        socket.removeEventListener("message", onMessage);
        socket.removeEventListener("close", onClose);
        socket.removeEventListener("error", onError);
      }

      socket.addEventListener("message", onMessage);
      socket.addEventListener("close", onClose);
      socket.addEventListener("error", onError);
    }).catch((e) => console.error(e));
    return socket;
  }

  /**
   * Returns container's logs or throws Exception with the cause.
   * @param containerId - ID of the {@link DockerContainer} whose logs is to be obtained.
   * @param limit - maximum line count of logs.
   * @returns string - container logs or null if there are no logs. */
  getContainerLogs(containerId: string, limit: number = 10000): Promise<string | null> {
    return api.grok_Dapi_DockerContainersDataSource_GetContainerLogs(this.dart, containerId, limit);
  }
}

export class UserReportsDataSource extends HttpDataSource<UserReport> {
  constructor(s: any) {
    super(s);
  }


  getReports(num?: number): Promise<DataFrame> {
    return api.grok_Reports_Get(num);
  }
}

export class UserReportsRulesDataSource extends HttpDataSource<UserReportsRule> {
  constructor(s: any) {
    super(s);
  }
}

export class NotificationsDataSource extends HttpDataSource<UserNotification> {
  constructor(s: any) {
    super(s);
  }

  forCurrentUser(): NotificationsDataSource {
    return new NotificationsDataSource(api.grok_Dapi_Notifications_ForCurrentUser());
  }

  async countUnread(): Promise<number> {
    return api.grok_Dapi_Notifications_CountUnread();
  }

  async markAllAsRead(): Promise<void> {
    return api.grok_Dapi_Notifications_MarkAllAsRead();
  }

  async markAsRead(notificationId: string): Promise<void> {
    return api.grok_Dapi_Notifications_MarkAsRead(notificationId);
  }

  /** Sends an in-platform notification to the user [userId], from the current user. Allowed for
   * the current user, the users that share a group with them (other than All users), and anybody
   * for a holder of the EditUser permission.
   * [text] may hold entity markup, such as `user.toMarkup()`; [options.data] is an opaque string
   * kept with the notification. */
  async send(userId: string, text: string, options?: {data?: string}): Promise<ChatNotification> {
    return api.grok_Dapi_Notifications_Send(userId, text, options?.data ?? null);
  }
}

/** A notification as {@link NotificationsDataSource.send} returns it. */
export interface ChatNotification {
  /** The notification's id. */
  id: string;
  /** Its text, entity markup included. */
  text: string;
  /** The opaque string sent with it. */
  data?: string;
  /** The id of the user who sent it. */
  sender?: string;
  /** When it was sent, ISO 8601. */
  createdAt?: string;
}

/** A user as a chat or a comment carries it. */
export interface ChatUser {
  /** The user's id. */
  id: string;
  /** The user's login. */
  login?: string;
  /** The user's display name. */
  friendlyName?: string;
}

/** A comment's typed pointer: to an entity ([entityId]), or to something that is not an entity,
 * such as a row of an unpromoted domain table ([ref], see {@link ChatsDataSource.domainRowRef}). */
export interface ChatCommentRef {
  /** The id of the entity it points to. */
  entityId?: string;
  /** The pointer to something that is not an entity. */
  ref?: string;
}

/** A comment in a chat. */
export interface ChatComment {
  /** The comment's id. */
  id: string;
  /** Its text, entity markup included. */
  text: string;
  /** When it was posted, ISO 8601. */
  posted?: string;
  /** When its author last edited it, ISO 8601; null if never. */
  edited?: string | null;
  /** The comment this one replies to. */
  parentId?: string | null;
  /** Its author. */
  user?: ChatUser;
  /** Its explicit references plus every entity marked up in its text that the author can view. */
  refs?: ChatCommentRef[];
  /** The number of up votes. */
  upVotes?: number;
  /** The number of down votes. */
  downVotes?: number;
}

/** A chat: a discussion attached to entities (visible to whoever can view one of them), or a
 * private conversation of a group. */
export interface ChatInfo {
  /** The chat's id. */
  id: string;
  /** Its name. */
  friendlyName?: string;
  /** Whether it is a private conversation of a group. */
  private?: boolean;
  /** The entities it is attached to. */
  entities?: {id: string}[];
  /** The user who started it. */
  author?: ChatUser;
  /** The users who have posted to it. */
  participants?: ChatUser[];
  /** The number of its comments. */
  commentsCount?: number;
  /** The number of its comments the current user has not read. */
  unreadCommentsCount?: number;
  /** When its first comment was posted, ISO 8601. */
  firstTimestamp?: string;
  /** When its last comment was posted, ISO 8601. */
  lastTimestamp?: string;
  /** Whether the current user watches it. */
  isWatched?: boolean;
}

/** Options of {@link ChatsDataSource.post}. */
export interface IChatPostOptions {
  /** The comment it replies to. */
  parentId?: string;
  /** References besides the entities marked up in the text. */
  refs?: ChatCommentRef[];
  /** Used when the post creates the chat: its name, and the entities it is attached to. */
  chat?: {friendlyName?: string, entityIds?: string[]};
}

/** Options of {@link ChatsDataSource.import}. */
export interface IChatImportOptions {
  /** The comment's id; a new one when omitted. Importing an existing id overwrites that comment. */
  id?: string;
  /** The author; the current user when omitted. */
  userId?: string;
  /** The original posted time; now when omitted. */
  posted?: Date | string;
  /** The comment it replies to. */
  parentId?: string;
  /** References besides the entities marked up in the text. */
  refs?: ChatCommentRef[];
}

/** Chats API (`grok.dapi.chats`). A chat on entities is visible to whoever can view one of them;
 * mentioning a user in a comment (`user.toMarkup()` in the text) notifies them, and makes them watch
 * the chat, if they can see it. */
export class ChatsDataSource {
  /** The reference to a row of a domain table, promoted or not, for {@link ChatCommentRef.ref}. */
  static domainRowRef(schema: string, table: string, rowId: string): string {
    return `domain:${schema}.${table}/${rowId}`;
  }

  /** The chats attached to the entity, and those whose comments reference it, most recently active first. */
  forEntity(entityId: string): Promise<ChatInfo[]> {
    return api.grok_Dapi_Chats_List(entityId, null);
  }

  /** The chats whose comments carry the reference [ref], most recently active first. */
  forRef(ref: string): Promise<ChatInfo[]> {
    return api.grok_Dapi_Chats_List(null, ref);
  }

  /** The chat, or null when it does not exist or the current user cannot see it. */
  find(chatId: string): Promise<ChatInfo | null> {
    return api.grok_Dapi_Chats_Find(chatId);
  }

  /** The comments of the chat, oldest first; empty when it does not exist or the current user cannot see it. */
  comments(chatId: string): Promise<ChatComment[]> {
    return api.grok_Dapi_Chats_Comments(chatId);
  }

  /** Posts a comment, creating the chat on its first one. */
  post(chatId: string, text: string, options?: IChatPostOptions): Promise<ChatComment> {
    const chat = options?.chat ? {friendlyName: options.chat.friendlyName,
      entities: (options.chat.entityIds ?? []).map((id) => ({id}))} : null;
    return api.grok_Dapi_Chats_Post(chatId,
      {text, parentId: options?.parentId ?? null, refs: options?.refs ?? []}, chat);
  }

  /** Replaces the text of a comment of the current user's, and its references when [options.refs]
   * is given (otherwise it keeps its non-entity references); the comment is marked edited. */
  edit(chatId: string, commentId: string, text: string, options?: {refs?: ChatCommentRef[]}): Promise<ChatComment> {
    return api.grok_Dapi_Chats_Post(chatId, {id: commentId, text, refs: options?.refs ?? []}, null);
  }

  /** Posts a comment with its original author and date, sending no notifications; requires the
   * ImportComments permission. */
  import(chatId: string, text: string, options?: IChatImportOptions): Promise<ChatComment> {
    const posted = options?.posted instanceof Date ? options.posted.toISOString() : options?.posted ?? null;
    return api.grok_Dapi_Chats_Import(chatId, {id: options?.id ?? null, text, posted,
      user: options?.userId ? {id: options.userId} : null, parentId: options?.parentId ?? null, refs: options?.refs ?? []});
  }

  /** Deletes a comment: the author's own, or any with the DeleteComments permission. */
  deleteComment(commentId: string): Promise<void> {
    return api.grok_Dapi_Chats_DeleteComment(commentId);
  }

  /** Subscribes the current user to the chat's new comments. */
  watch(chatId: string): Promise<void> {
    return api.grok_Dapi_Chats_Watch(chatId, true);
  }

  /** Unsubscribes the current user from the chat; a mention no longer subscribes them again. */
  unwatch(chatId: string): Promise<void> {
    return api.grok_Dapi_Chats_Watch(chatId, false);
  }

  /** Whether the current user watches the chat. */
  isWatched(chatId: string): Promise<boolean> {
    return api.grok_Dapi_Chats_IsWatched(chatId);
  }
}

export class LogDataSource extends HttpDataSource<LogEvent> {
  constructor(s: any) {
    super(s);
  }

  /** Activity API endpoint */
  get activity(): ActivityDataSource {
    return new ActivityDataSource(api.grok_Dapi_Activity());
  }

  where(options?: {entityId?: string, start?: dayjs.Dayjs, end?: dayjs.Dayjs, favoritesOnly?: boolean}): LogDataSource {
    const source = this.with({});
    source.dart = api.grok_Dapi_Log_Where(this.dart, options?.entityId ?? '', toDart(options?.start), toDart(options?.end), options?.favoritesOnly ?? false);
    return source;
  }

  /**
   * Names of the cloud log groups this instance can read.
   *
   * Needs the ViewTelemetry permission. Without a connection the server uses its own AWS role.
   *
   * @example
   * const groups = await grok.dapi.log.getCloudLogGroups({prefix: '/datagrok/'});
   */
  getCloudLogGroups(options?: {connection?: string, prefix?: string}): Promise<string[]> {
    return api.grok_Dapi_Log_CloudLogGroups(options?.connection ?? '', options?.prefix ?? '');
  }

  /**
   * Events from a cloud log group — the hot, queryable tier (30 days).
   *
   * `filter` is a CloudWatch *filter pattern*, not a regular expression: a bare
   * word matches a substring, `?a ?b` is OR, `-x` excludes.
   *
   * @example
   * const df = await grok.dapi.log.getCloudLogEvents('/datagrok/public',
   *   dayjs().subtract(1, 'hour'), dayjs(), {filter: 'error'});
   */
  getCloudLogEvents(group: string, start: dayjs.Dayjs, end: dayjs.Dayjs,
    options?: {connection?: string, filter?: string, limit?: number}): Promise<DataFrame> {
    return api.grok_Dapi_Log_CloudLogEvents(options?.connection ?? '', group,
      toDart(start), toDart(end), options?.filter ?? '', options?.limit ?? 1000);
  }

  /**
   * Objects in the write-once log archive under `prefix` — key, modified, size.
   *
   * Listing is the archive's only index; the keys carry the delivery date.
   * `connection` is an S3 data connection pointing at the archive bucket.
   */
  getArchiveObjects(connection: string, options?: {prefix?: string, limit?: number}): Promise<DataFrame> {
    return api.grok_Dapi_Log_ArchiveObjects(connection, options?.prefix ?? '', options?.limit ?? 1000);
  }

  /** Decodes one archived object into log events, same shape as {@link getCloudLogEvents}. */
  getArchiveEvents(connection: string, key: string): Promise<DataFrame> {
    return api.grok_Dapi_Log_ArchiveEvents(connection, key);
  }

  /**
   * The events and HTTP requests of a session from `from` to `to` (by default `from` + 10 minutes, at most 2 hours
   * later), in time order (`GET /log/timeline`); `limit` defaults to 500, at most 5000. Needs the `ViewTelemetry`
   * permission, except for the current session.
   *
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/log-timeline}
   *
   * @example
   * const session = (await grok.dapi.users.currentSession()).id;
   * const rows = await grok.dapi.log.getTimeline({session, from: new Date(Date.now() - 5 * 60000)});
   */
  async getTimeline(query: {session: string, from: Date | string, to?: Date | string, limit?: number}): Promise<TimelineRow[]> {
    return JSON.parse(await api.grok_Dapi_Log_Timeline(JSON.stringify(query)));
  }
}

/** A row of {@link LogDataSource.getTimeline}. */
export interface TimelineRow {
  /** ISO 8601. */
  time: string,
  source: 'client' | 'server',
  /** The event type, `error`, `warning` or `request`. */
  kind: string,
  summary: string,
  /** An HTTP status, or the `status` parameter of an event. */
  status: string | null,
  ms: number | null,
  /** A login. */
  user: string | null,
}

export class ActivityDataSource extends HttpDataSource<LogEvent> {
  constructor(s: any) {
    super(s);
  }

  where(options?: {userId?: string, start?: dayjs.Dayjs, end?: dayjs.Dayjs}): ActivityDataSource {
    const source = this.with({});
    source.dart = api.grok_Dapi_Activity_Where(this.dart, options?.userId ?? '', toDart(options?.start), toDart(options?.end));
    return source;
  }
}

/**
 * Provides access to file operations in the Datagrok file system.
 *
 * Allows reading, writing, listing, and managing files and directories
 * in user file shares and data connections.
 *
 * Access via `grok.dapi.files`.
 *
 * @example
 * // List files
 * const files = await grok.dapi.files.list('System:AppData/MyApp');
 *
 * // Read a file
 * const content = await grok.dapi.files.readAsText('System:AppData/MyApp/config.json');
 *
 * // Write a file
 * await grok.dapi.files.writeAsText('System:AppData/MyApp/output.txt', 'Hello, World!');
 */
export class FilesDataSource {
  private readonly root: string;
  constructor(root: string = '') {
    this.root = root;
  };

  /** Checks if a file exists.
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/files} */
  exists(file: FileInfo | string): Promise<boolean> {
    file = this.setRoot(file);
    return api.grok_Dapi_UserFiles_Exists(file);
  }

  private setRoot(file: FileInfo | string): string {
    if (typeof (file) == 'string') {
      file = `${this.root}${this.root != '' ? '/' : ''}${file}`;
      return <string>file;
    } else {
      return file.fullPath;
    }
  }

  /** [path] from the root of the connection, as the server takes the new path of a file. */
  private setNewRoot(path: string): string {
    const slash = this.root.indexOf('/');
    return slash < 0 ? path : `${this.root.substring(slash + 1)}/${path}`;
  }

  /** Deletes a file.
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/files} */
  delete(file: FileInfo | string): Promise<void> {
    file = this.setRoot(file);
    return api.grok_Dapi_UserFiles_Delete(file);
  }

  /** Moves files to the folder [newPath], a path from the root of the connection (of the package for `_package.files`).
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/files} */
  move(files: FileInfo[] | string[], newPath: string): Promise<void> {
    return api.grok_Dapi_UserFiles_Move(files.map((f) => this.setRoot(f)), this.setNewRoot(newPath));
  }

  /** Renames a file; it stays in its folder, only the last part of [newName] is used.
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/files} */
  rename(file: FileInfo | string, newName: string): Promise<void> {
    return api.grok_Dapi_UserFiles_Rename(this.setRoot(file), this.setNewRoot(newName));
  }

  /** Lists files according to a search pattern.
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/files}
   * @param file - folder
   * @param recursive - whether to search in folders recursively
   * @param searchPattern - search pattern, such as part of a filename or extension, e.g., "filename-prefix" and "csv" */
  list(file: FileInfo | string, options?: FileListOptions): Promise<FileInfo[]>;
  list(file: FileInfo | string, recursive?: boolean, searchPattern?: string | null): Promise<FileInfo[]>;
  async list(file: FileInfo | string, recursive: boolean | FileListOptions = false, searchPattern: string | null = null): Promise<FileInfo[]> {
    const o: FileListOptions = typeof recursive === 'boolean' ? {recursive, pattern: searchPattern} : recursive ?? {};
    file = this.setRoot(file);
    return toJs(await api.grok_Dapi_UserFiles_List(file, o.recursive ?? false, o.pattern ?? null, this.root));
  }

  /**
   * Reads the entire contents of a folder and returns an object.
   * The resulting object's keys are the file names relative to the folder path, and the corresponding values are of the Blob type.
   * @param recursive - whether to read files in folders recursively
   * @param ext - files extension */
  async readFilesAsBlobs(folder: FileInfo | string, recursive: boolean = false, ext: string | undefined = undefined): Promise<{[key: string]: Blob}> {
    const folderPath = this.setRoot(folder);
    const conn = folderPath.replace(":", ".").split('/')[0];
    const slash = folderPath.indexOf('/');
    const dir = slash < 0 ? '' : folderPath.substring(slash + 1).split('/').map(encodeURIComponent).join('/');
    let url = `/connectors/connections/${conn}/folder/${dir}?recursive=${recursive}`;
    if (ext) {
      if (!ext.startsWith('.'))
        ext = `.${ext}`;
      url += `&ext=${ext}`;
    }
    const response = await fetchApi(url);
    if (response.status == 204)
      return {};
    const formData: FormData = await response.formData();
    const files: {[key: string]: any} = {};

    formData.forEach((value: Blob | string, filename) => {
      if (value instanceof Blob)
        files[filename] = value;
    });

    return files;
  }

  /**
   * Reads the entire contents of a folder and returns an object.
   * The resulting object's keys are the file names relative to the folder path, and the corresponding values are JSON objects.
   * If conversion to a JSON fails, the file will be skipped.
   * @param recursive - whether to read files in folders recursively
   * @param ext - files extension */
  async readFilesAsJson(folder: FileInfo | string, recursive: boolean = false, ext: string | undefined = undefined): Promise<{[key: string]: any}> {
    const filesBlobs: {[key: string]: Blob} = await this.readFilesAsBlobs(folder, recursive, ext);
    const jsons: {[key: string]: any} = {};
    for (const [name, blob] of Object.entries(filesBlobs)) {
      try {
        jsons[name] = JSON.parse(await blob.text());
      } catch (_) {}
    }
    return jsons;
  }

  /**
   * Reads the entire contents of a folder and returns an object.
   * The resulting object's keys are the file names relative to the folder path, and the corresponding values are strings.
   * If conversion to a string fails, the file will be skipped.
   * @param recursive - whether to read files in folders recursively
   * @param ext - files extension */
  async readFilesAsString(folder: FileInfo | string, recursive: boolean = false, ext: string | undefined = undefined): Promise<{[key: string]: string}> {
    const filesBlobs: {[key: string]: Blob} = await this.readFilesAsBlobs(folder, recursive, ext);
    const files: {[key: string]: string} = {};
    for (const [name, blob] of Object.entries(filesBlobs)) {
      try {
        files[name] = await blob.text();
      } catch (_) {}
    }
    return files;
  }


  /** Reads a file as string.
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/files} */
  readAsText(file: FileInfo | string): Promise<string> {
    file = this.setRoot(file);
    return api.grok_Dapi_UserFiles_ReadAsText(file);
  }

  /** Reads CSV as DataFrame.
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/files} */
  async readCsv(file: FileInfo | string, options?: CsvImportOptions): Promise<DataFrame> {
    return DataFrame.fromCsv(await this.readAsText(file), options);
  }

  /** Reads a file as bytes.
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/files} */
  readAsBytes(file: FileInfo | string): Promise<Uint8Array> {
    file = this.setRoot(file);
    return api.grok_Dapi_UserFiles_ReadAsBytes(file);
  }

  /** Reads a d42 file as a list of dataframes. */
  async readBinaryDataFrames(file: FileInfo | string): Promise<DataFrame[]> {
    file = this.setRoot(file);
    return api.grok_Dapi_UserFiles_ReadBinaryDataFrames(file);
  }

  /** Writes a list of dataframes as a d42 file. */
  async writeBinaryDataFrames(file: FileInfo | string, dataFrames: DataFrame[]): Promise<void> {
    file = this.setRoot(file);
    return api.grok_Dapi_UserFiles_WriteBinaryDataFrames(file, dataFrames.map((df) => df.dart));
  }

  /** Creates directory
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/files} */
  async createDirectory(file: FileInfo | string): Promise<void> {
    file = this.setRoot(file);
    return api.grok_Dapi_UserFiles_CreateDirectory(file);
  }

  /** Writes a file.
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/files} */
  write(file: FileInfo | string, blob?: Uint8Array | number[]): Promise<void> {
    if (!blob && ((file instanceof FileInfo && !file.data) || typeof file === 'string'))
      throw new Error('blob parameter should be presented');
    // A full path or a file id is taken as it is, also by a source with a root.
    const target = typeof file !== 'string' || /^([^/]*:[^/]*\/|[\da-f]{8}-[\da-f-]{27}(\/|$))/i.test(file) ? toDart(file) : this.setRoot(file);
    return api.grok_Dapi_UserFiles_Write(target, blob ?? (file as FileInfo).data);
  }

  /** Writes a text file.
   * Sample: {@link https://public.datagrok.ai/js/samples/dapi/files} */
  writeAsText(file: FileInfo | string, data: string): Promise<void> {
    file = this.setRoot(file);

    return api.grok_Dapi_UserFiles_WriteAsText(file, data);
  }
}

/**
 * @deprecated Use {@link FilesDataSource}. Removed in 1.29.
 */
export const FileSource = FilesDataSource;
