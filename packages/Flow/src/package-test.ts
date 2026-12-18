import { runTests, tests, TestContext , initAutoTests as initTests } from '@datagrok-libraries/utils/src/test';
import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';

import './tests/type-map-tests';
import './tests/node-factory-tests';
import './tests/compiler-tests';
import './tests/serializer-tests';
import './tests/creation-script-import-tests';
import './tests/panel-tests';
import './tests/chem-phase-tests';
import './tests/bio-curves-phase-tests';
import './tests/data-ops-tests';
import './tests/layout-tests';
import './tests/order-edge-tests';
import './tests/minimap-tests';
import './tests/creation-script-emit-tests';
import './tests/function-browser-tests';
import './tests/inspect-tests';
import './tests/test-ids-tests';
import './tests/guide-tests';
import './tests/summary-tests';
import './tests/files-tree-tests';
import './tests/execution-preview-tests';
import './tests/inline-preview-tests';
import './tests/render-molecule-tests';
import './tests/start-template-tests';
import './tests/viewer-tests';
import './tests/column-picker-tests';
import './tests/connect-interaction-tests';
import './tests/string-list-tests';
import './tests/rerun-node-tests';
import './tests/func-editor-tests';
import './tests/entity-tests';
import './tests/editor-bridge-tests';
import './tests/invalidation-tests';
import './tests/selection-tests';
import './tests/clipboard-tests';
import './tests/annotation-tests';
import './tests/group-tests';
import './tests/suggestion-tests';
import './tests/output-strip-tests';
import './tests/output-views-tests';
import './tests/uploaded-file-tests';
import './tests/toolbox-tabs-tests';
import './tests/input-value-tests';
import './tests/property-input-tests';
import './tests/choices-tests';
import './tests/link-tests';
import './tests/annotated-editor-tests';
import './tests/slot-visibility-tests';
import './tests/unsaved-changes-tests';
import './tests/dependent-inputs-tests';
import './tests/run-failure-tests';
import './tests/node-icon-tests';

export let _package = new DG.Package();
export { tests };

//name: test
//input: string category {optional: true}
//input: string test {optional: true}
//input: object testContext {optional: true}
//output: dataframe result
export async function test(category: string, test: string, testContext: TestContext): Promise<DG.DataFrame> {
  const data = await runTests({ category, test, testContext });
  return DG.DataFrame.fromObjects(data)!;
}

//name: initAutoTests
export async function initAutoTests() {
  await initTests(_package, _package.getModule('package-test.js'));
}

// Test fixtures for options that read other parameters by name (tests/dependent-inputs-tests.ts).

//name: ffTestChoices
//description: Test fixture - a fixed list of choices, the same on every server
//output: list<string> result
//meta.includeInFlow: false
export function ffTestChoices(): string[] {
  return ['Alpha', 'Beta', 'Gamma'];
}

//name: ffTestPickerEditor
//description: Test fixture - a multi-choice of the comma-separated items in source
//input: string source {nullable: false}
//output: object input
//meta.includeInFlow: false
export function ffTestPickerEditor(source: string): DG.InputBase {
  const items = String(source ?? '').split(',').map((s) => s.trim()).filter(Boolean);
  return ui.input.multiChoice('Picks', {items, value: [], nullable: true});
}

//name: ffTestColumnsEditor
//description: Test fixture - a multi-choice of the column names of table
//input: dataframe table {nullable: false}
//output: object input
//meta.includeInFlow: false
export function ffTestColumnsEditor(table: DG.DataFrame): DG.InputBase {
  return ui.input.multiChoice('Columns', {items: table ? table.columns.names() : [], value: [], nullable: true});
}

//name: ffTestSuggestions
//description: Test fixture - suggestions for the text typed, each prefixed with prefix when it is set
//input: string text
//input: string prefix {optional: true}
//output: dataframe result
//meta.includeInFlow: false
export function ffTestSuggestions(text: string, prefix?: string): DG.DataFrame {
  const items = ['alpha', 'alpine', 'beta'].filter((s) => s.startsWith(String(text ?? '').toLowerCase()))
    .map((s) => `${prefix ?? ''}${s}`);
  return DG.DataFrame.fromColumns([DG.Column.fromStrings('suggestion', items)]);
}

// Test fixtures for runs with a failing or a long step (tests/run-failure-tests.ts).

//name: ffTestFail
//description: Test fixture - fails with the reason as a plain string, the way platform failures arrive
//input: string reason
//output: int result
//meta.includeInFlow: false
export async function ffTestFail(reason: string): Promise<number> {
  throw reason;
}

//name: ffTestSlow
//description: Test fixture - waits ms milliseconds, then returns them
//input: int ms
//output: int result
//meta.includeInFlow: false
export async function ffTestSlow(ms: number): Promise<number> {
  await new Promise((resolve) => setTimeout(resolve, ms));
  return ms;
}
