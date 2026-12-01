import * as DG from 'datagrok-api/dg';
import {runTests, TestContext, tests, initAutoTests as initTests} from '@datagrok-libraries/test/src/test';

// import './tests/calculate';
// import './tests/menu-tests-chem-space';
// import './tests/menu-tests-cliffs';
// import './tests/menu-tests-similarity-diversity';
// import './tests/similarity-diversity-row-source-tests';
// import './tests/menu-tests-rgroups';
// import './tests/menu-tests-script-based';

// import './tests/col-panel-tests';
// import './tests/cell-panel-tests';

// import './tests/substructure-search-tests';
// import './tests/crux-substructure-search-tests';
// import './tests/crux-search-types-tests';
// import './tests/chemical-engine-tests';
// import './tests/edge-cases-tests';
// import './tests/crux-column-jobs-tests';
// import './tests/crux-cx-query-tests';
// import './tests/crux-sketcher-tests';
// import './tests/rendering-tests';
// import './tests/rendering-scatter-plot-tooltip-tests';
// import './tests/sketcher-tests';

// import './tests/detector-tests';
// import './tests/api-based-tests';
// import './tests/notation-converter-tests';
// import './tests/screening-tools';
// import './tests/pharmacophore-features-tests';

// import './tests/save-as-sdf-tests';
// import './tests/save-as-csv-tests';
// import './tests/substructure-filter-tests';
// import './tests/query-roundtrip-tests';
// import './tests/query-roundtrip-more-tests';

// import './tests/mol2-importer-tests';
// import './tests/mpo-tests';
// import './tests/chemical-table-parsing';
// import './tests/is-smarts-tests';
// import './tests/fingerprints';
// import './tests/scaffold-tree-tests';
// import './tests/projects-tests';
// import './tests/clone-layout-tests';
// import './tests/mmpa-tests';
// import './tests/sar-matrix-tests';
// import './tests/sar-matrix-tour-tests';
// import './tests/crux-analyses-tests';
// import './tests/crux-biopolymer-tests';
// import './tests/crux-trap-tests';
// import './tests/crux-biopolymer-limits-tests';
// import './tests/python-free-tests';
// import './tests/editor-loop-tests';
// import './tests/chemprop-tests';
// import './tests/vector-funcs-tests';
// import './tests/synthon-search-tests';

// import './tests/atom-index-mapper-tests';
// import './tests/atom-picker-tests';
// import './tests/reaction-enumeration-tests';
// import './tests/reaction-rendering-tests';
// import './tests/reactions-tests';
// import './tests/reactions-crux-tests';
// import './tests/reaction-centre-tests';
// import './tests/reaction-export-tests';
// import './tests/reactions-app-tests';
// import './tests/sketcher-app-tests';
// import './tests/reaction-cell-editor-tests';
// import './tests/reaction-cdxml-tests';
// import './tests/reaction-add-panel-tests';
// import './tests/footgun-tests';
// import './tests/leak-tests';
// // import './tests/atom-picker-3d-hover-tests';
// import './tests/atom-picker-escape-tests';
// import './tests/renderer-hover-tests';

// import './tests/viewers';
// import './tests/chem-speed-benchmarks';

export const _package = new DG.Package();
export {tests};

//name: test
//input: string category {optional: true}
//input: string test {optional: true}
//input: object testContext {optional: true}
//input: bool stressTest {optional: true}
//output: dataframe result
export async function test(category: string, test: string, testContext: TestContext, stressTest?: boolean): Promise<DG.DataFrame> {
  const data = await runTests({category, test, testContext, stressTest});
  return DG.DataFrame.fromObjects(data)!;
}

//name: initAutoTests
export async function initAutoTests() {
  await initTests(_package, _package.getModule('package-test.js'));
}
