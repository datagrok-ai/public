import * as DG from 'datagrok-api/dg';
import {runTests, tests, TestContext, initAutoTests as initTests } from '@datagrok-libraries/test/src/test';
import './tests/widgets';
import './tests/search';
import './tests/dialogs';
import './tests/add-new-column';
import './tests/utils';
import './tests/excel';
import './tests/filter';
import './tests/enrichment';
import './tests/chat-input';
import './tests/conditional-colors';
import './tests/formula-builder';
import './tests/space-save-row';
import './tests/db-explorer';

export const _package = new DG.Package();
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
