/* ---
sub_features_covered: [samples.queries.run, queries.patterns, connectors.postgres, connectors.mysql, connectors.mariadb, connectors.mssql, connectors.oracle, connectors.access, connectors.clickhouse, connectors.neo4j, connectors.web]
--- */
// Runs every query the Samples package ships with the input values its run dialog offers (the
// header defaults, the first choice, as FuncCall.getEditor sets them), or the values in INPUTS where
// those return nothing, and checks the size of the result. The Northwind databases are static, so
// rows and columns are exact; a web API's rows change, so only its columns are exact there.
import {test, expect, Page} from '@playwright/test';
import {loginToDatagrok, specTestOptions} from '@datagrok-libraries/test/src/playwright/spec-login';

test.use(specTestOptions);

// rows x columns of the result, measured on release 2026-12-01
const QUERIES: {[name: string]: string} = {
  AccessOrders: '1x14', AccessProducts: '77x10',
  ClickHouseCountries: '21x1', ClickHouseCustomers: '91x11', ClickHouseCustomersInCountry: '11x11',
  ClickHouseEmployees: '9x18', ClickHouseOrderDetailsByQuantityProductNameCountry: '2x7', ClickHouseProducts: '77x10',
  ClickHouseStates: '51x1',
  MariaDBOrders: '1x14', MariaDBProducts: '77x10',
  MSSQLAll: '830x14', MSSQLByDatetime: '522x14', MSSQLByDouble: '187x14', MSSQLByInt: '1x14',
  MSSQLByStringChoices: '77x14', MSSQLByStringPatternDatetime: '830x14', MSSQLByStringPatternInt: '255x14',
  MSSQLByStringPatternString: '33x14', MSSQLOrders: '1x14', MSSQLProducts: '1x10',
  MySQLOrders: '1x14', MySQLProducts: '77x10',
  OracleOrders: '1x14', OracleProducts: '77x10',
  Categories: '29x2', Purchases: '63x2', Suppliers: '5x1',
  OrdersByEmployee: '96x32', PostgresCountries: '21x1', PostgresCustomers: '91x11', PostgresCustomersInCountry: '11x11',
  PostgresEmployees: '9x18', PostgresOrderDetailsByQuantityProductNameCountry: '2x6', PostgresProductDetails: '1x10',
  PostgresProductLookup: '2x1', PostgresProducts: '77x10', PostgresStates: '51x1',
  StoresInState: '645x12', StoresInStateWithSalesGreaterThanSales: '208x12',
  DomainUsage: '0x4',
  FindByQueryTerm: 'web x38', SearchInventory: 'web x6',
  GetAGeneRecordByRGDID: 'web x21', GetAListOfGeneTypesAvialableInRGD: 'web x1', GetAllActiveStrainsInRGD: 'web x32',
  GetTheListOfAssemblies: 'web x17',
  FilteringBasedOnAgencies: 'credentials', QueryingReports: 'credentials',
};

// Where the dialog's values return no rows.
const INPUTS: {[name: string]: {[input: string]: any}} = {
  ClickHouseCustomersInCountry: {country: 'France'},
  ClickHouseOrderDetailsByQuantityProductNameCountry: {quantity: 9, productName: 'Tofu', country: 'Germany'},
  PostgresProductDetails: {productName: 'Tofu'},
  OrdersByEmployee: {employee: 'Fuller'},
};

async function runQuery(page: Page, name: string, given: {[k: string]: any}): Promise<{error?: string, size?: string, bound?: string}> {
  return page.evaluate(async ({name, given}) => {
    const grok = (window as any).grok;
    const found = (await grok.dapi.queries.list({pageSize: 3000})).filter((q: any) => q.name === name && q.nqName.startsWith('Samples:'));
    if (found.length !== 1)
      return {error: `expected one Samples query ${name} on the server, found ${found.length}`};
    const query = await grok.dapi.queries.find(found[0].id);
    const call = query.prepare();
    await call.getEditor();
    for (const [k, v] of Object.entries(given))
      call.inputs[k] = v;
    const bound = query.inputs.map((p: any) => `${p.name}=${JSON.stringify(call.inputs[p.name])}`).join(', ');
    try {
      await call.call();
    }
    catch (e: any) {
      return {error: String(e?.message ?? e).slice(0, 800), bound};
    }
    const df = call.getOutputParamValue();
    return {size: `${df.rowCount}x${df.columns.length}`, bound};
  }, {name, given});
}

test('Samples / Queries: the server holds exactly the sample queries this spec runs', async ({page}) => {
  await loginToDatagrok(page);
  const names: string[] = await page.evaluate(async () =>
    (await (window as any).grok.dapi.queries.list({pageSize: 3000}))
      .filter((q: any) => (q.nqName ?? '').startsWith('Samples:')).map((q: any) => q.name).sort());
  expect(names, 'a new or removed sample query needs a line in QUERIES').toEqual(Object.keys(QUERIES).sort());
});

for (const [name, expected] of Object.entries(QUERIES)) {
  test(`Samples / Queries: ${name} returns ${expected}`, async ({page}) => {
    test.skip(expected === 'credentials', 'the analytics.usa.gov API key is not configured on test stands');
    test.setTimeout(120_000);
    await loginToDatagrok(page);
    const result = await runQuery(page, name, INPUTS[name] ?? {});
    expect(result.error, `${name} with ${result.bound}`).toBeUndefined();
    if (expected.startsWith('web x')) {
      const [rows, cols] = result.size!.split('x').map(Number);
      expect(cols, `${name}: columns`).toBe(Number(expected.slice(5)));
      expect(rows, `${name}: rows from the web API`).toBeGreaterThan(0);
    }
    else
      expect(result.size, `${name} with ${result.bound}`).toBe(expected);
  });
}
