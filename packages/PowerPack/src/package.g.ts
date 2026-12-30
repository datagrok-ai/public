import {PackageFunctions} from './package';
import * as DG from 'datagrok-api/dg';

//name: compareColumns
//top-menu: Data | Compare Columns...
//meta.requiresTable: true
export function _compareColumns() : void {
  PackageFunctions._compareColumns();
}

//name: welcomeView
//output: view home
//meta.autostartImmediate: true
export function _welcomeView() : any {
  return PackageFunctions._welcomeView();
}

//name: Spotlight
//output: widget result
//meta.showName: false
//meta.role: dashboard
//meta.order: -1
export function activityDashboardWidget() : any {
  return PackageFunctions.activityDashboardWidget();
}

//input: widget content 
//input: string title { optional: true }
export function showSpotlightPreview(content: DG.Widget, title?: string) : void {
  PackageFunctions.showSpotlightPreview(content, title);
}

//name: Community
//output: widget result
//meta.role: dashboard
//meta.order: 6
export function communityWidget() : any {
  return PackageFunctions.communityWidget();
}

//output: widget result
export function webWidget() : any {
  return PackageFunctions.webWidget();
}

//output: widget result
export function htmlWidget() : any {
  return PackageFunctions.htmlWidget();
}

//output: widget result
export function kpiWidget() : any {
  return PackageFunctions.kpiWidget();
}

//output: object result
//meta.propertyType: string
//meta.semType: cron
//meta.role: valueEditor
export function cronInput() : any {
  return PackageFunctions.cronInput();
}

//name: Filter Builder
//description: Schema-driven query builder (u2)
//output: filter result
//meta.role: filter
//meta.columnlessFilter: true
export function filterBuilder() : any {
  return PackageFunctions.filterBuilder();
}

//description: The u2 app behind a /domains/<schema>/<table>[/<keyOrId>] address
//tags: domainRoutes
//input: string address 
//output: view result
export async function domainRouteView(address: string) : Promise<any> {
  return await PackageFunctions.domainRouteView(address);
}

//description: The "Create domain schema" dialog over an external database: Connection › Design › Review (u2)
//tags: domainAuthoring
//input: dynamic connection { optional: true }
//input: string schema { optional: true }
//input: string table { optional: true }
//input: string catalog { optional: true }
//output: string result
//meta.mode: create
export async function createDomainBinding(connection?: any, schema?: string, table?: string, catalog?: string) : Promise<any> {
  return await PackageFunctions.createDomainBinding(connection, schema, table, catalog);
}

//description: The "Edit binding" dialog over a registered external binding: Design › Review › Saved (u2)
//tags: domainAuthoring
//input: string schema 
//output: bool result
//meta.mode: edit
export async function editDomainBinding(schema: string) : Promise<boolean> {
  return await PackageFunctions.editDomainBinding(schema);
}

//description: The chat compose box with @-mentions of users (u2)
//tags: chatInput
//input: string value { optional: true }
//input: string placeholder { optional: true }
//input: bool sendOnEnter { optional: true }
//input: string draftKey { optional: true }
//output: widget result
export function chatMessageInput(value?: string, placeholder?: string, sendOnEnter?: boolean, draftKey?: string) : any {
  return PackageFunctions.chatMessageInput(value, placeholder, sendOnEnter, draftKey);
}

//description: The editor of conditional color coding rules, with formula completion (u2)
//tags: conditionalColorEditor, ignorePanel
//input: column column 
//output: widget result
export async function conditionalColorEditor(column: DG.Column) : Promise<any> {
  return await PackageFunctions.conditionalColorEditor(column);
}

//description: The rows of a table that match a query of the filter builder, given as the JSON of its condition tree
//tags: rowQuery
//input: dataframe table 
//input: string query 
//output: bitset result
export async function rowQuery(table: DG.DataFrame, query: string) : Promise<any> {
  return await PackageFunctions.rowQuery(table, query);
}

//description: A one-line formula field with completion (u2)
//tags: formulaInput, ignorePanel
//input: dataframe table { optional: true }
//output: widget result
export async function formulaInput(table?: DG.DataFrame) : Promise<any> {
  return await PackageFunctions.formulaInput(table);
}

//description: The Space row of the Save project dialog (u2); the platform reaches it through ui.spaceSaveRow()
//input: string homeId { optional: true }
//input: string name { optional: true }
//input: string projectId { optional: true }
//input: string placeholder { optional: true }
//input: string tooltip { optional: true }
//output: widget result
//meta.role: spaceSaveRow
export async function spaceSaveRow(homeId?: string, name?: string, projectId?: string, placeholder?: string, tooltip?: string) : Promise<any> {
  return await PackageFunctions.spaceSaveRow(homeId, name, projectId, placeholder, tooltip);
}

//input: column col 
//output: bool result
export function isFormulaColumn(col: DG.Column) : boolean {
  return PackageFunctions.isFormulaColumn(col);
}

//name: Formula
//input: column col 
//output: widget result
//meta.role: panel
//condition: PowerPack:isFormulaColumn(col)
export function formulaWidget(col: DG.Column) : any {
  return PackageFunctions.formulaWidget(col);
}

//description: Formula editor bound to a table, editing an expression as a value
//input: funccall call 
//output: widget result
//meta.includeInFlow: false
export function expressionEditorWidget(call: DG.FuncCall) : any {
  return PackageFunctions.expressionEditorWidget(call);
}

//input: dynamic func 
//input: dynamic inputParams 
//output: widget result
export function getFuncTableViewWidget(func: any, inputParams: any) : any {
  return PackageFunctions.getFuncTableViewWidget(func, inputParams);
}

//output: dynamic result
//meta.role: searchProvider
export function powerPackSearchProvider() : any {
  return PackageFunctions.powerPackSearchProvider();
}

//name: formulaLinesEditor
//input: dataframe src { optional: true }
//input: int currentIndexToSet { optional: true }
//input: bool isDataFrameValue { optional: true }
//input: bool isAnnotationArea { optional: true }
//input: string newItem { optional: true }
export async function formulaLinesDialog(src: any, currentIndexToSet?: number, isDataFrameValue?: boolean, isAnnotationArea?: boolean, newItem?: string) : Promise<void> {
  await PackageFunctions.formulaLinesDialog(src, currentIndexToSet, isDataFrameValue, isAnnotationArea, newItem);
}

//meta.role: init
export async function powerPackInit() : Promise<void> {
  await PackageFunctions.powerPackInit();
}

//description: Windows Manager
//meta.role: autostart
export async function windowsManager() : Promise<void> {
  await PackageFunctions.windowsManager();
}

//description: Open 'Viewer Gallery' dialog
//input: dynamic tv 
export function viewerDialog(tv: any) : void {
  PackageFunctions.viewerDialog(tv);
}

//description: ViewerGallery
//meta.role: autostart
export function viewerGallery() : void {
  PackageFunctions.viewerGallery();
}

//input: file file 
//output: view result
//meta.role: fileViewer
//meta.fileViewer: md,mdx
export async function markdownFileViewer(file: DG.FileInfo) : Promise<any> {
  return await PackageFunctions.markdownFileViewer(file);
}

//description: Opens an Excel (.xlsx) file as one or more tables (one per sheet)
//input: list bytes { description: Raw bytes of the .xlsx file }
//input: string sheetName { optional: true; description: Name of a single sheet to open opens all sheets if omitted }
//output: list<dataframe> result
//meta.role: fileHandler
//meta.ext: xlsx
export async function xlsxFileHandler(bytes: Uint8Array, sheetName?: string) : Promise<any> {
  return await PackageFunctions.xlsxFileHandler(bytes, sheetName);
}

//name: Enrich Data
//description: Enriches a table with values looked up from a database column via a linked key
//input: dynamic conn { description: Data connection to the enrichment database }
//input: string schema { description: Database schema name }
//input: string table { description: Source table name in the database }
//input: string column { description: Source column to pull enrichment values from }
//input: string name { description: Name for the new enriched column }
//input: dataframe df { description: Table to enrich }
//input: string db { description: Database name }
//input: string localColumn { optional: true; description: Local column used as the join key (defaults to the matching column) }
//meta.role: transform
export async function runEnrichment(conn: any, schema: string, table: string, column: string, name: string, df: DG.DataFrame, db: string, localColumn?: string) : Promise<void> {
  await PackageFunctions.runEnrichment(conn, schema, table, column, name, df, db, localColumn);
}
