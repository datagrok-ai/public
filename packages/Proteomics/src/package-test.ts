import * as DG from 'datagrok-api/dg';
import {runTests, TestContext, tests, initAutoTests as initTests} from '@datagrok-libraries/test/src/test';

import './tests/parsers';
import './tests/analysis';
import './tests/generic-parser';
import './tests/qc-dashboard';
import './tests/enrichment';
import './tests/enrichment-export';
import './tests/enrichment-visualization';
import './tests/spectronaut-parser';
import './tests/spectronaut-candidates-parser';
import './tests/spectronaut-candidates-e2e';
import './tests/hye-ground-truth';
import './tests/rank-abundance';
import './tests/abundance-correlation';
import './tests/fragpipe-parser';
import './tests/fragpipe-e2e';
import './tests/subcellular-location';
import './tests/organisms';
import './tests/log2-scale';
import './tests/volcano';
import './tests/gene-label-resolver';
import './tests/smart-pathway-filter';
import './tests/uniprot-panel';
import './tests/publish-roundtrip';
import './tests/project-vocabulary';
import './tests/spc';
import './tests/spc-parity';
import './tests/audit-regressions';
import './tests/fdr';
import './tests/spectronaut-ttest';
import './tests/u2-dialog';
import './tests/all-comparisons';
import './tests/de-performance';
import './tests/batch-correction';
import './tests/directlfq-parser';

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
