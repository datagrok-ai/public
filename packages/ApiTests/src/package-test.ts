import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import './dataframe/dataframe';
import './dataframe/detector';
import './dataframe/string-column';
import './dataframe/calculated-columns';
import './dataframe/calculated-columns-bench';
import './dataframe/events';
import './dataframe/datetime-columns-join';
import './dataframe/dataframe-join';
import './dataframe/dataframe-link';
// import './dataframe/add-new-column';
import './functions/functions';
import './functions/conversion-functions';
import './functions/date-functions';
import './functions/logical-functions';
import './functions/math-functions';
import './functions/stats-functions';
import './functions/text-functions';
import './functions/cache';
import './functions/param-eval';
import './shell/shell';
import './shell/docking';
import './shell/undo';
import './shell/ml';
import './shell/settings';
import './shell/table-view-ribbon';
import './shell/view-save-to-project';
import './shell/view-unsaved-work';
import './shell/view-layout';
import './dapi/files';
import './dapi/files-list';
import './dapi/functions';
import './dapi/fetch';
import './dapi/groups';
import './dapi/chats';
import './dapi/dapi';
import './dapi/cloud-logs';
import './dapi/log-timeline';
import './dapi/problems';
import './dapi/domains';
import './dapi/domains-batch';
import './dapi/domain-errors';
import './dapi/domain-filters';
import './dapi/domain-relations';
import './dapi/domain-cross-schema-refs';
import './dapi/domain-lifecycle';
import './dapi/domain-access';
import './dapi/domain-parity';
import './dapi/domain-handlers';
import './dapi/domain-frame-editor';
import './dapi/domain-session';
import './dapi/domain-trash';
import './dapi/domain-bulk';
import './dapi/domain-hierarchy';
import './dapi/domain-live';
import './dapi/domain-search';
import './dapi/domain-visual-queries';
import './dapi/domain-external-write';
import './dapi/domain-external';
import './dapi/domain-authoring';
import './dapi/domain-editing';
import './dapi/entity-properties';
import './dapi/connector-writes';
import './dapi/connector-ddl';
import './dapi/connection';
import './dapi/entities';
import './dapi/entities-save';
import './dapi/layouts';
import './dapi/models';
import './dapi/packages';
import './dapi/permissions';
import './dapi/projects';
import './dapi/tables';
import './dapi/sticky_meta';
import './dapi/users';
import './dapi/benchmarks';
import './dapi/functions-annotations';
import './dapi/vector-functions-and-scripts';
import './widgets/files-widget';
import './widgets/legend';
import './widgets/pickers';
import './widgets/space-save-row';
import './widgets/viewer-rendering';
import './widgets/widget-status-providers';
import './widgets/widget-release';
import './widgets/tree-view';
import './widgets/containers';
import './utils/color';
import './utils/string-utils';
import './utils/logger';
import './db/db-browser-tests';
// import './package/upload';
import './packages/properties';
import './packages/docker';
import './packages/user-settings-storage';
import './packages/upload-migrations';
import './packages/upload-project-isolation';
import './grid/grid';
import './grid/filterGroup';
import './shell/events';
import './shell/default-action';
import './grid/color-coding';
import './grid/viewer-set-property';
import './grid/category-order';
import './grid/multi-value-column';
import './stats/stats';
import './stats/window-functions';
import './bitset/bitset';
import './bitset/bit-array';
import './valuematcher/valuematcher';
import './property/property';
import './widgets/input-form';
import './u2/u2';
import './utils/progressIndicator';
import './utils/audit-fixes';
import './utils/api-additions';
import './ai/ai-tests';
import './perf/operations-tests';

import { runTests, tests, TestContext, initAutoTests as initTests } from '@datagrok-libraries/test/src/test';
import { setTestPackage } from './test-package';

export const _package = new DG.Package();
setTestPackage(_package);
export { tests };

//name: test
//input: string category {optional: true}
//input: string test {optional: true}
//input: object testContext {optional: true}
//input: bool stressTest {optional: true}
//input: string skipToCategory {optional: true}
//input: string skipToTest {optional: true}
//input: bool returnOnFail {optional: true}
//input: list<string> exclude {optional: true}
//output: dataframe result
export async function test(category: string, test: string, testContext: TestContext, stressTest?: boolean,
                           skipToCategory?: string, skipToTest?: string, returnOnFail?: boolean, exclude?: string[]): Promise<DG.DataFrame> {
    console.log(category, test, testContext, stressTest, skipToCategory, skipToTest, returnOnFail, exclude);
  const data = await runTests({ category, test, testContext, stressTest, skipToCategory, skipToTest, returnOnFail, exclude });
  return DG.DataFrame.fromObjects(data)!;
}

//name: testPlatform
//output: dataframe result
//top-menu: Tools | Dev | Test | Platform
export async function testPlatform(): Promise<DG.DataFrame> {
  const skip = ['Benchmarks', 'Packages: Docker', 'Functions: Client-side cache'];
  const data = await runTests({ exclude: skip });
  return DG.DataFrame.fromObjects(data)!;
}

//name: testPackages
//output: dataframe result
//top-menu: Tools | Dev | Test | Packages
export async function testPackages(): Promise<DG.DataFrame> {
  const funcs = DG.Func.find({ name: 'test' });
  const dfs: DG.DataFrame[] = [];
  for (const f of funcs) {
    if (f.package?.name != null) {
      grok.shell.closeAll();
      grok.shell.info(`Testing ${f.package.name}`);
      const df = await f.apply();
      if (df == null) {
        grok.shell.error(`Failed to fetch test results from ${f.package.name}`);
        continue;
      }
      const packageColumn = DG.Column.string('package', df.rowCount);
      packageColumn.init((n: any) => f.package.name);
      df.columns.insert(packageColumn, 0);
      dfs.push(df);
      grok.shell.closeAll();
    }
  }

  let result: DG.DataFrame | null = null;
  for (const df of dfs) {
    if (result == null)
      result = df;
    else result.append(df, true);
  }

  return result!;
}

//name: initAutoTests
export async function initAutoTests() {
  await initTests(_package, _package.getModule('package-test.js'));
} 
