import * as DG from 'datagrok-api/dg';
import {runTests, tests, TestContext, initAutoTests as initTests} from '@datagrok-libraries/test/src/test';
import './tests/dim-reduction-tests';
import './tests/linear-methods-tests';
import './tests/classifiers-tests';
import './tests/mis-vals-imputation-tests';
import './tests/anova-tests';
import './tests/ttest-tests';
import './tests/control-comparisons-tests';
import './tests/pmpo-tests';
import './tests/pareto-tests';
import './tests/model-serialization-tests';
import './tests/mva-project-tests';
import './tests/mva-predict-tests';
import './tests/legacy-models-tests';
import './tests/crux-bridge-tests';
import './tests/crux-pool-tests';
import './tests/crux-space-tests';
import './tests/crux-thresholds-tests';
import './tests/crux-methods-tests';
import './tests/crux-metrics-tests';
import './tests/mcl-tests';
import './tests/activity-cliffs-tests';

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
