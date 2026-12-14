// this file was generated automatically from grok_shared classes declarations
import { toDart } from "../wrappers";
let api = (typeof window !== 'undefined' ? window : global.window) as any;

export class ServerMessageTypes {
  /** Chat message sent. */
  static CHAT_MESSAGE_SENT = 'chat-message-sent';

  /** Notification sent to a user. */
  static NOTIFICATION_SENT = 'notification-sent';

  /** Notebook table updated. */
  static NOTEBOOK_TABLE_UPDATED = 'notebook-table-updated';

  /** Docker image built. */
  static DOCKER_IMAGE_BUILT = 'docker-image-built';

  /** Docker container updated. */
  static DOCKER_CONTAINER_UPDATED = 'docker-container-updated';

  /** Package repository error. */
  static PACKAGE_REPOSITORY_ERROR = 'package-repository-error';

  /** Logger settings changed. */
  static LOGGER_SETTINGS_CHANGED = 'logger-settings-changed';

  /** Package installed. */
  static PACKAGE_INSTALLED = 'package-installed';

  /** A step of a long-running server operation. Payload: [ServerTaskProgress]. */
  static TASK_PROGRESS = 'task-progress';

}
export class DataSourceType {
  static Access = 'Access';

  static Athena = 'Athena';

  static BigQuery = 'BigQuery';

  static Cassandra = 'Cassandra';

  static Databricks = 'Databricks';

  static Snowflake = 'Snowflake';

  static DB2 = 'DB2';

  static Excel = 'Excel';

  static Firebird = 'Firebird';

  static HBase = 'HBase';

  static Hive = 'Hive';

  static Hive2 = 'Hive2';

  static MariaDB = 'MariaDB';

  static MlFlow = 'MLFlow';

  static MongoDB = 'MongoDB';

  static MsSql = 'MS SQL';

  static MySql = 'MySQL';

  static Neo4j = 'Neo4j';

  static Odata = 'ODATA';

  static Odbc = 'ODBC';

  static Oracle = 'Oracle';

  static PostgresDart = 'PostgresDart';

  static Postgres = 'Postgres';

  /** Virtual, credential-less source over an entity-mapped domain schema.
   * Executed in-process by DomainDataProvider; never reaches grok_connect. */
  static Domain = 'Domain';

  static Redshift = 'Redshift';

  static SQLite = 'SQLite';

  static Socrata = 'Socrata';

  static Sparql = 'Sparql';

  static Teradata = 'Teradata';

  static Vertica = 'Vertica';

  static Web = 'Web';

  static AzureBlob = 'Azure Blob';

  static Dropbox = 'Dropbox';

  static GitHub = 'GitHub';

  static Ftp = 'FTP';

  static GoogleCloud = 'GoogleCloud';

  static S3 = 'S3';

  static EFS = 'Amazon EFS';

  static SharePoint = 'SharePoint';

  static Http = 'HTTP';

  static Files = 'Files';

  static Sftp = 'SFTP';

  static AWSSM = 'AWS';

  static CoreWeave = 'CoreWeave';

  static get GCP(): any { return api.grok_DataSourceType_Get_GCP(); };

  static Git = 'Git';

  static fileDataSources = ['Azure Blob', 'Dropbox', 'Files', 'GitHub', 'GoogleCloud', 'S3', 'CoreWeave', 'Git', 'SharePoint', 'Amazon EFS'];

  static systemDataSources = ['PostgresDart', 'Domain'];

  static secureSources = ['AWS', 'GCP'];

}
export class Permission {
  /** ===== Admin ===== */
  static CREATE_USER = 'CreateUser';

  static EDIT_USER = 'EditUser';

  static EDIT_GROUP = 'EditGroup';

  static EDIT_GLOBAL_PERMISSIONS = 'EditGlobalPermissions';

  static EDIT_SETTINGS = 'EditSettings';

  static START_ADMIN_SESSION = 'StartAdminSession';

  static EDIT_PLUGINS_SETTINGS = 'EditPluginsSettings';

  static PUBLISH_PACKAGE = 'PublishPackage';

  static DELETE_COMMENTS = 'DeleteComments';

  static IMPORT_COMMENTS = 'ImportComments';

  static ADMIN_SYSTEM_CONNECTIONS = 'AdminSystemConnections';

  static ADMIN_STICKY_META = 'AdminStickyMeta';

  static ADMIN_KEYS = 'AdminKeys';

  static ADMIN_SYNC = 'AdminSync';

  static ADMIN_URL_ALIASES = 'AdminUrlAliases';

  /** Read the feedback users submit. */
  static VIEW_FEEDBACK = 'ViewFeedback';

  /** Start the garbage collector and run SQL benchmarks on demand. */
  static RUN_SERVER_MAINTENANCE = 'RunServerMaintenance';

  /** Upload Docker image vulnerability scans as reports. */
  static POST_VULNERABILITY_REPORTS = 'PostVulnerabilityReports';

  /** Export every chat and its comments to server storage. */
  static EXPORT_CHATS = 'ExportChats';

  /** Request tickets for user reports. */
  static REQUEST_TICKETS = 'RequestTickets';

  /** @deprecated Use REQUEST_TICKETS. */
  static CREATE_JIRA_TICKETS = 'RequestTickets';

  /** View and manage cluster workloads, nodes, resources, scaling and placement. */
  static ADMIN_CLUSTER = 'AdminCluster';

  static MANAGE_ALERTS = 'ManageAlerts';

  static VIEW_TELEMETRY = 'ViewTelemetry';

  static EDIT_AUDIT_LOGGING = 'EditAuditLogging';

  static CREATE_REPOSITORY = 'CreateRepository';

  static CREATE_GROUP = 'CreateGroup';

  static CREATE_ROLE = 'CreateRole';

  /** Resolve permission requests, for what the holder could grant by hand. */
  static APPROVE_PERMISSIONS = 'ApprovePermissions';

  /** Resolve membership requests, for the groups the holder administers. */
  static APPROVE_GROUPS = 'ApproveGroups';

  /** ===== Edit =====
   * Edit an entity, granted by type, see [PermissionScope]. */
  static EDIT_ENTITY = 'EditEntity';

  /** ===== Create ===== */
  static SAVE_ENTITY_TYPE = 'SaveEntityType';

  static CREATE_ENTITY = 'CreateEntity';

  static CREATE_SCRIPT = 'CreateScript';

  static CREATE_SECURITY_CONNECTION = 'CreateSecurityConnection';

  static CREATE_DATABASE_CONNECTION = 'CreateDatabaseConnection';

  static CREATE_FILE_CONNECTION = 'CreateFileConnection';

  static CREATE_DATA_QUERY = 'CreateDataQuery';

  static CREATE_DASHBOARD = 'CreateDashboard';

  static CREATE_SPACE = 'CreateSpace';

  static CREATE_DOMAIN_SCHEMA = 'CreateDomainSchema';

  /** Connect a folder of your computer with `grok connect-folder`. */
  static CONNECT_LOCAL_FOLDERS = 'ConnectLocalFolders';

  /** ===== General ===== */
  static INVITE_USER = 'InviteUser';

  static SHARE_WITH_EVERYONE = 'ShareWithEveryone';

  /** Share entities, on top of Share on the entity; granted by entity type, see [PermissionScope]. */
  static SHARE_ENTITY = 'ShareEntity';

  /** Run functions on the server, on top of the function's own grants; granted by function type. */
  static EXECUTE_FUNCTION = 'ExecuteFunction';

  static SEND_EMAIL = 'SendEmail';

  static EDIT_ALL_USERS_FAVORITES = 'EditAllUsersFavorites';

  /** ===== Browse =====
   * See sections of the Browse tree, granted by tree node, see [PermissionScope]. */
  static BROWSE = 'Browse';

  /** See the Files node of the Browse tree; a tree node of [BROWSE]. */
  static BROWSE_FILE_CONNECTIONS = 'BrowseFileConnections';

  static BROWSE_DATABASE_CONNECTIONS = 'BrowseDatabaseConnections';

  static BROWSE_APPS = 'BrowseApps';

  static BROWSE_SPACES = 'BrowseSpaces';

  static BROWSE_DASHBOARDS = 'BrowseDashboards';

  static BROWSE_PLUGINS = 'BrowsePlugins';

  static BROWSE_FUNCTIONS = 'BrowseFunctions';

  static BROWSE_QUERIES = 'BrowseQueries';

  static BROWSE_SCRIPTS = 'BrowseScripts';

  static BROWSE_OPEN_API = 'BrowseOpenApi';

  static BROWSE_USERS = 'BrowseUsers';

  static BROWSE_GROUPS = 'BrowseGroups';

  static BROWSE_ROLES = 'BrowseRoles';

  static BROWSE_MODELS = 'BrowseModels';

  static BROWSE_DOCKERS = 'BrowseDockers';

  static BROWSE_LAYOUTS = 'BrowseLayouts';

  static BROWSE_SHARED_DATA = 'BrowseSharedData';

  /** ===== Entity: Common ===== */
  static VIEW = 'View';

  static EDIT = 'Edit';

  static DELETE = 'Delete';

  static SHARE = 'Share';

  /** ===== Entity: DataConnection ===== */
  static DATA_CONNECTION_QUERY = 'DataConnection.Query';

  static DATA_CONNECTION_GET_SCHEMA = 'DataConnection.GetSchema';

  static DATA_CONNECTION_LIST_FILES = 'DataConnection.ListFiles';

  /** Fine-grained structured-write privileges (UI group 'Write'). */
  static DATA_CONNECTION_ADD_ROWS = 'DataConnection.AddRows';

  static DATA_CONNECTION_CHANGE_VALUES = 'DataConnection.ChangeValues';

  static DATA_CONNECTION_REMOVE_ROWS = 'DataConnection.RemoveRows';

  static DATA_CONNECTION_TRUNCATE_TABLE = 'DataConnection.TruncateTable';

  /** Fine-grained schema-change privileges (UI group 'Ddl'). */
  static DATA_CONNECTION_CREATE_TABLE = 'DataConnection.CreateTable';

  static DATA_CONNECTION_ALTER_SCHEMA = 'DataConnection.AlterSchema';

  static DATA_CONNECTION_DROP_TABLE = 'DataConnection.DropTable';

  /** ===== Entity: DataQuery ===== */
  static DATA_QUERY_EXECUTE = 'DataQuery.Execute';

  /** ===== Entity: DataQuery ===== */
  static SCRIPT_EXECUTE = 'Script.Execute';

  /** ===== Entity: TableInfo ===== */
  static TABLE_READ_DATA = 'Table.ReadData';

  /** ===== Entity: DomainSchema ===== */
  static EXTEND = 'Extend';

}
export class ScriptLanguage {
  static Grok = 'grok';

  static Julia = 'julia';

  static Python = 'python';

  static Pyodide = 'pyodide';

  static R = 'r';

  static NodeJs = 'nodejs';

  static JavaScript = 'javascript';

  static Octave = 'octave';

  static PythonDocker = 'docker';

  static Flow = 'flow';

}
import {Entity} from '../entities'

export class DockerImage extends Entity {
  constructor(dart: any) { super(dart); };

  static fromJson(map: {[index: string]: any}): DockerImage { return new DockerImage(api.grok_DockerImage_fromJson(toDart(map)))};
  static STATUS_READY = 'ready';

  static STATUS_ERROR = 'error';

  static STATUS_PENDING_VALIDATION = 'pending validation';

  static STATUS_VALIDATING = 'validating';

  static STATUS_DELETED = 'deleted';

  static dbTableName = 'dockerfiles';

  get description(): string { return api.grok_DockerImage_Get_description(this.dart); };
  set description(x: string) {api.grok_DockerImage_Set_description(this.dart, toDart(x)); }
  get dockerfile(): string { return api.grok_DockerImage_Get_dockerfile(this.dart); };
  set dockerfile(x: string) {api.grok_DockerImage_Set_dockerfile(this.dart, toDart(x)); }
  get status(): string { return api.grok_DockerImage_Get_status(this.dart); };
  set status(x: string) {api.grok_DockerImage_Set_status(this.dart, toDart(x)); }
  get dockerName(): string { return api.grok_DockerImage_Get_dockerName(this.dart); };
  set dockerName(x: string) {api.grok_DockerImage_Set_dockerName(this.dart, toDart(x)); }
  get version(): string { return api.grok_DockerImage_Get_version(this.dart); };
  set version(x: string) {api.grok_DockerImage_Set_version(this.dart, toDart(x)); }
  get dockerfilePath(): string { return api.grok_DockerImage_Get_dockerfilePath(this.dart); };
  set dockerfilePath(x: string) {api.grok_DockerImage_Set_dockerfilePath(this.dart, toDart(x)); }
  get updatedBy(): string { return api.grok_DockerImage_Get_updatedBy(this.dart); };
  set updatedBy(x: string) {api.grok_DockerImage_Set_updatedBy(this.dart, toDart(x)); }
  get logs(): string { return api.grok_DockerImage_Get_logs(this.dart); };
  set logs(x: string) {api.grok_DockerImage_Set_logs(this.dart, toDart(x)); }
  /** Published image this entity points at, for packages that reference one instead of building it. */
  get imageRef(): string { return api.grok_DockerImage_Get_imageRef(this.dart); };
  set imageRef(x: string) {api.grok_DockerImage_Set_imageRef(this.dart, toDart(x)); }
  get completed(): boolean { return api.grok_DockerImage_Get_completed(this.dart); };

  get iconStatus(): string { return api.grok_DockerImage_Get_iconStatus(this.dart); };

  get dockerFullName(): string { return api.grok_DockerImage_Get_dockerFullName(this.dart); };

}
