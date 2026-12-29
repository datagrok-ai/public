import {runTests, tests, TestContext, initAutoTests as initTests} from '@datagrok-libraries/test/src/test';
import * as DG from 'datagrok-api/dg';

import {setBindingPackage} from './crux/binding-service';

export const _package = new DG.Package();
setBindingPackage(_package);

// Register test categories
import './tests/x100-parser-test';
import './tests/t200-parser-test';
import './tests/blr-parser-test';
import './tests/layout-reader-test';
import './tests/kinetics-test';
import './tests/layout-attach-test';
export {tests};

//name: test
//input: string category {optional: true}
//input: string test {optional: true}
//input: object testContext {optional: true}
//output: dataframe result
export async function test(categoryName: string, testName: string, testContext: TestContext): Promise<DG.DataFrame> {
  const data = await runTests({category: categoryName, test: testName, testContext});
  return DG.DataFrame.fromObjects(data)!;
}

//name: initAutoTests
export async function initAutoTests() {
  await initTests(_package, _package.getModule('package-test.js'));
}
