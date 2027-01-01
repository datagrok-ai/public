// A dynamic dashboard and the work around it: a query on Northwind orders, a CSV of customers from a file share,
// joined, saved with data sync so that opening it runs the query and reads the file again. Then what people do with
// one: open it, change the query's parameter, save it again, and find things (Browse, search, a database schema, an
// ad-hoc query). The calls are the browser's (core/docs/DYNAMIC_DASHBOARDS_FLOW.md); the join and the viewers are the
// browser's work and cost the server nothing.
import type * as _grok from 'datagrok-api/grok';
import type * as _DG from 'datagrok-api/dg';
declare let grok: typeof _grok, DG: typeof _DG;

import type {Leftover, Operation, PerfContext} from './operations';

type Op = <S, B = undefined>(o: Omit<Operation<S, B>, 'source'>) => void;
type Check = (ok: boolean, what: string) => void;

const QUERY = 'DbTests:PostgresByStringChoices';      // orders of one ship country, through grok_connect
const COUNTRIES = ['France', 'Germany', 'USA', 'Finland'];
const CUSTOMERS = 'System:DemoFiles/northwind/customers.csv';
const CUSTOMER_COLUMNS = ['CompanyName', 'ContactName', 'City', 'Country'];

const pick = <T>(ctx: PerfContext, xs: T[]): T => xs[Math.floor(ctx.random() * xs.length)];

/** The creation script of the joined table: what the browser records for query, file and join. */
const script = (country: string): string => [
  `orders = ${QUERY}("${country}")`,
  `customers = OpenFile("${CUSTOMERS}")`,
  `JoinTables("orders", "customers", ["customerid"], ["CustomerID"], null, ${JSON.stringify(CUSTOMER_COLUMNS)}, "left", false)`,
].join('\n');

/** A grid, a scatter plot and a bar chart, as a saved table view keeps them. */
const viewState = (tableId: string): Record<string, unknown> => {
  const panel = (type: string, look: Record<string, unknown>) =>
    ({containerType: 'panel', state: {element: {id: crypto.randomUUID(), type, look: {'#type': `${type.replace(/ /g, '')}Look`, ...look}}}});
  return {
    containerType: 'horizontal', state: {width: 1496, height: 988}, tableId,
    children: [
      {containerType: 'fill', state: {documentManager: true}, children: [panel('Grid', {})]},
      {containerType: 'vertical', children: [
        panel('Scatter plot', {xColumnName: 'orderdate', yColumnName: 'freight', colorColumnName: 'City'}),
        panel('Bar chart', {splitColumnName: 'CompanyName', valueColumnName: 'freight', valueAggrType: 'sum'}),
      ]},
    ],
  };
};

interface Sources { query: _DG.DataQuery, files: _DG.DataConnection, db: _DG.DataConnection }

async function sources(): Promise<Sources> {
  // As the other query operations find theirs: `name = "..."` finds neither the query nor DemoFiles here.
  const query: _DG.DataQuery = await grok.functions.eval(QUERY);
  const db: _DG.DataConnection = await grok.functions.eval('DbTests:PostgresTest');
  const files = (await grok.dapi.connections.filter('DemoFiles').list()).find((c) => c.name === 'DemoFiles');
  if (!query || !files || !db)
    throw new Error(`missing: ${[!query && QUERY, !db && 'DbTests:PostgresTest', !files && 'DemoFiles'].filter(Boolean).join(', ')}`);
  return {query, files, db};
}

/** The data of the dashboard: the steps of its creation script, one after another, as the browser runs them. */
async function data(country: string, check: Check, customers?: _DG.DataFrame): Promise<_DG.DataFrame> {
  const orders: _DG.DataFrame = await grok.functions.call(QUERY, {shipCountry: country});
  check(orders.rowCount > 0, `no orders for ${country}`);
  customers ??= (await grok.dapi.files.readBinaryDataFrames(CUSTOMERS))[0];
  check(customers.rowCount === 91, `${customers.rowCount} customers, not 91`);
  return grok.data.joinTables(orders, customers, ['customerid'], ['CustomerID'], null, CUSTOMER_COLUMNS, DG.JOIN_TYPE.LEFT, false);
}

interface Dashboard { project: _DG.Project, table: _DG.TableInfo, view: _DG.ViewInfo }

/** Saves [df] as a dashboard the way the browser's upload does: the table without its data (data sync), the view,
 * then the project with its children and links to the query and the file share. A new dashboard unless [into]. */
async function save(ctx: PerfContext, df: _DG.DataFrame, country: string, src: Sources, into?: Dashboard): Promise<Dashboard> {
  df.id = into?.table.id ?? crypto.randomUUID();
  df.name = 'orders';
  const info = df.getTableInfo();
  info.tags['.data-sync'] = 'sync';
  info.tags['.script'] = script(country);
  const table = await grok.dapi.tables.save(info);
  const view = await grok.dapi.views.save(DG.ViewInfo.fromJson(JSON.stringify({
    id: into?.view.id ?? crypto.randomUUID(), friendlyName: 'orders', type: 'TableView',
    table: {'#type': 'TableInfo', id: table.id}, viewStateMap: viewState(table.id),
  })));
  let project = into?.project;
  if (!project) {
    project = DG.Project.create();
    project.name = ctx.uid('perf_dashboard');
    project.addChild(table);
    project.addChild(view);
    project.addLink(src.query);
    project.addLink(src.db);
    project.addLink(src.files);
  }
  project = await grok.dapi.projects.save(project);
  return {project, table, view};
}

async function remove(d: Dashboard): Promise<void> {
  await grok.dapi.projects.delete(d.project);
  await grok.dapi.views.delete(d.view).catch(() => {});
  await grok.dapi.tables.delete(d.table).catch(() => {});
}

export function dashboardOperations(op: Op, check: Check): void {
  op<{src: Sources, df: _DG.DataFrame}>({name: 'dashboard.save',
    description: 'Save a new dashboard: a table with data sync (query, file, join), its view, links to the query and the files',
    needs: ['DBTests'], socket: true,
    async setup() { return {src: await sources(), df: await data('France', check)}; },
    async run(ctx, s): Promise<Leftover> {
      const d = await save(ctx, s.df, 'France', s.src);
      check(!!d.project.id, 'the project was not saved');
      return () => remove(d);
    }});

  op<{dashboard: Dashboard}>({name: 'dashboard.open',
    description: 'Open a dashboard with data sync: the project, then its script again (run the query, read the file, join)',
    needs: ['DBTests'], socket: true,
    async setup(ctx) {
      const src = await sources(), country = pick(ctx, COUNTRIES);
      const dashboard = await save(ctx, await data(country, check), country, src);
      await grok.dapi.permissions.grant(dashboard.project, await grok.dapi.groups.filter('name = "All users"').first(), false);
      return {dashboard};
    },
    async run(_, s) {
      const p = await grok.dapi.projects.find(s.dashboard.project.id);
      const table = p.children.find((c) => c instanceof DG.TableInfo) as _DG.TableInfo;
      check(table?.tags['.data-sync'] === 'sync', 'the table has no data sync');
      const country = /\("([^"]+)"\)/.exec(table.tags['.script'] ?? '')?.[1];
      check(!!country, 'no query parameter in the creation script');
      check((await data(country!, check)).rowCount > 0, 'the dashboard is empty');
    },
    async cleanup(_, s) { await remove(s.dashboard); }});

  op<{customers: _DG.DataFrame}>({name: 'dashboard.refresh',
    description: 'Change the query parameter of an open dashboard: the query again with the new value, joined with the customers it has',
    needs: ['DBTests'], socket: true,
    async setup() { return {customers: (await grok.dapi.files.readBinaryDataFrames(CUSTOMERS))[0]}; },
    async run(ctx, s) { check((await data(pick(ctx, COUNTRIES), check, s.customers)).rowCount > 0, 'no rows'); }});

  op<{src: Sources, dashboard: Dashboard, df: _DG.DataFrame}>({name: 'dashboard.resave',
    description: 'Save a changed dashboard again: its table with the new script, its view, the project',
    needs: ['DBTests'], socket: true,
    async setup(ctx) {
      const src = await sources(), df = await data('France', check);
      return {src, df, dashboard: await save(ctx, df, 'France', src)};
    },
    async run(ctx, s) {
      s.dashboard = await save(ctx, s.df, pick(ctx, COUNTRIES), s.src, s.dashboard);
      check(!!s.dashboard.project.id, 'the project was not saved');
    },
    async cleanup(_, s) { await remove(s.dashboard); }});

  op({name: 'files.openCsv', description: 'Open a CSV of 91 rows from a file share: the server parses it into a table',
    async run() { check((await grok.dapi.files.readBinaryDataFrames(CUSTOMERS))[0].rowCount === 91, 'wrong row count'); }});

  op({name: 'files.openCsv.large', description: 'Open a CSV of 5,850 rows (460 KB) from a file share: the server parses it',
    async run() { check((await grok.dapi.files.readBinaryDataFrames('System:DemoFiles/demog.csv'))[0].rowCount === 5850, 'wrong row count'); }});

  op<{db: _DG.DataConnection}>({name: 'db.schema',
    description: 'Expand a database in Browse: its schemas, then the tables and columns of one, through grok_connect',
    needs: ['DBTests'],
    async setup() { return {db: (await sources()).db}; },
    async run(_, s) {
      check((await grok.dapi.connections.getSchemas(s.db)).includes('public'), 'no public schema');
      check((await grok.dapi.connections.getSchema(s.db, 'public')).length > 5, 'too few tables');
    }});

  op<{db: _DG.DataConnection}>({name: 'query.adhoc',
    description: 'Run SQL typed into the query editor: no saved query, no call history, through grok_connect',
    needs: ['DBTests'], socket: true,
    async setup() { return {db: (await sources()).db}; },
    async run(ctx, s) {
      const sql = `select o.*, c.companyname from orders o join customers c on c.customerid = o.customerid where o.shipcountry = '${pick(ctx, COUNTRIES)}'`;
      check((await s.db.query('adhoc', sql).executeTable()).rowCount > 0, 'no rows');
    }});

  op({name: 'browse.dashboards', description: 'The Dashboards gallery of Browse: newest first with their authors, through the domain engine',
    async run(ctx) {
      const bytes = await ctx.api('POST', '/domains/Core/dashboards/query', {format: 'd42', expand: ['author'], sort: '!updatedOn', limit: 50});
      // An empty gallery is an answer too: a server with no dashboards has one.
      check(bytes instanceof Uint8Array && DG.DataFrame.fromByteArray(bytes).rowCount >= 0, 'not a table of dashboards');
    }});

  op({name: 'search.global', description: 'A word typed into the search box: projects, connections, users, groups and packages at once',
    async run(ctx) {
      const s = pick(ctx, ['orders', 'perf', 'demo', 'user', 'chem']);
      const like = `name like "%${s}%"`;
      await Promise.all([
        grok.dapi.projects.filter(like).list({pageSize: 5}),
        grok.dapi.connections.filter(like).list({pageSize: 5}),
        grok.dapi.users.filter(s).list({pageSize: 5}),
        grok.dapi.groups.filter(like).list({pageSize: 5}),
        grok.dapi.packages.filter(s).list({pageSize: 5}),
      ]);
    }});
}
