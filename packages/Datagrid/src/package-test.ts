import * as DG from 'datagrok-api/dg';
import {runTests, tests, TestContext, initAutoTests as initTests} from '@datagrok-libraries/test/src/test';
import {_package} from './package-instance';
import './tests/curves-tests';
import './tests/freshness-tests';
import './tests/export-tests';
import './tests/sorting-tests';
import './tests/card-rows-tests';
import './tests/picks-tests';
import './tests/viewer-tests';
import './tests/viewer-gestures-tests';
import './tests/drag-tests';
import './tests/viewer-reactions-tests';
import './tests/viewer-rows-tests';
import './tests/viewer-render-tests';
import './tests/lifecycle-tests';
import './tests/menu-tests';
import './tests/order-by-tests';
import './tests/settings-tests';
import './tests/columns-dialog-tests';
import './tests/settings-viewer-tests';
import './tests/demo-tests';
import './tests/values-tests';

// the instance the package's modules read their settings through, so the platform sets up this bundle's one too
export {_package} from './package-instance';
export {tests};

//name: test
//input: string category {optional: true}
//input: string test {optional: true}
//input: object testContext {optional: true}
//output: dataframe result
export async function test(category: string, test: string, testContext: TestContext): Promise<DG.DataFrame> {
  const data = await runTests({category, test, testContext});
  return DG.DataFrame.fromObjects(data)!;
}

//name: initAutoTests
export async function initAutoTests() {
  await initTests(_package, _package.getModule('package-test.js'));
}
