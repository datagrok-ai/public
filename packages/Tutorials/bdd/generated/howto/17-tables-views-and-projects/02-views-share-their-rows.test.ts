/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/howto/17-tables-views-and-projects/02-views-share-their-rows.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../../bindings/elements.js';
import '../../../bindings/howto-basics.js';
import '../../../bindings/howto-compute.js';
import '../../../bindings/howto-curves.js';
import '../../../bindings/howto-data-2.js';
import '../../../bindings/howto-data.js';
import '../../../bindings/howto-databases.js';
import '../../../bindings/howto-filters.js';
import '../../../bindings/howto-ml.js';
import '../../../bindings/howto-molecules.js';
import '../../../bindings/howto-more-viewers.js';
import '../../../bindings/howto-scripting.js';
import '../../../bindings/howto-sequences.js';
import '../../../bindings/howto-viewers.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, hoverOver, hoverText, shouldBe, videoSays} from '@datagrok-libraries/bdd/bindings/common/steps';
import {pickFromTopMenu} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {filterPasses, selectedRowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {browsePanelClosed, clickViewTab, contextPanelClosed, openDataset, simpleModeOff, toolboxPaneHidden, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewerWith, clickArea, clickAreaHolding, noErrors, someHighlight} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("How-to · Tables, views and projects", () => {
  const session = feature(test, "features/howto/17-tables-views-and-projects/02-views-share-their-rows.feature", import.meta.url);
  test("Views of one table share their rows", {tag: ["@guide", "@tutorial"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(15, "Given user is logged in", () => loggedIn(page));
    await session.step(16, "And simple mode is off", () => simpleModeOff(page));
    await session.step(17, "And user opens demog dataset", () => openDataset(page, ds("demog")));
    await session.step(18, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["xColumnName","AGE"],["yColumnName","WEIGHT"]]), [["xColumnName","AGE"],["yColumnName","WEIGHT"]]);
    await session.step(21, "And user picks \"View > Layout > Clone View\" from the top menu", () => pickFromTopMenu(page, "View > Layout > Clone View"));
    await session.step(22, "And the \"demog copy\" view should be current", () => viewIsCurrent(page, "demog copy"));
    await session.step(23, "And user adds a histogram viewer with:", () => addViewerWith(page, "histogram", [["valueColumnName","AGE"]]), [["valueColumnName","AGE"]]);
    await session.step(25, "And user clicks on the tab of the \"demog\" view", () => clickViewTab(page, "demog"));
    await session.step(26, "And the \"demog\" view should be current", () => viewIsCurrent(page, "demog"));
    await session.step(27, "And the toolbox pane is hidden", () => toolboxPaneHidden(page));
    await session.step(28, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(29, "And the browse panel is closed", () => browsePanelClosed(page));
    await session.step(31, "When user hovers over \"demog copy\" view tab", () => hoverOver(page, el("\"demog copy\" view tab")), undefined, "Two views of the demog table, a tab each");
    await session.step(33, "When user clicks on the \"row header 1\" area of grid", () => clickArea(page, "row header 1", el("grid")), undefined, "Select rows in this view");
    await session.step(34, "And user clicks on the \"row header 10\" area of grid holding Shift", () => clickAreaHolding(page, "row header 10", el("grid"), "Shift"));
    await session.step(35, "Then 10 rows should be selected", () => selectedRowCount(page, 10));
    await session.step(37, "When user clicks on the tab of the \"demog copy\" view", () => clickViewTab(page, "demog copy"), undefined, "The other view shows the same rows selected");
    await session.step(38, "Then the \"demog copy\" view should be current", () => viewIsCurrent(page, "demog copy"));
    await session.step(39, "And 10 rows should be selected", () => selectedRowCount(page, 10));
    await session.step(40, "And histogram viewer should show a selection highlight", () => someHighlight(page, el("histogram viewer")));
    await session.step(42, "When user clicks on filter icon in toolbar", () => clickOn(page, el("filter icon in toolbar")), undefined, "Filter in this view: keep only women");
    await session.step(43, "Then filter panel should be visible", () => shouldBe(page, el("filter panel"), "visible"));
    await session.step(44, "When user clicks on the \"category F of SEX\" area of filter panel", () => clickArea(page, "category F of SEX", el("filter panel")));
    await session.step(45, "Then 3243 rows should pass the filter", () => filterPasses(page, 3243));
    await session.step(47, "When user clicks on the tab of the \"demog\" view", () => clickViewTab(page, "demog"), undefined, "The first view shows only those rows too");
    await session.step(48, "Then the \"demog\" view should be current", () => viewIsCurrent(page, "demog"));
    await session.step(49, "And 3243 rows should pass the filter", () => filterPasses(page, 3243));
    await session.step(50, "When user hovers over the text \"Filtered\" in status bar", () => hoverText(page, "Filtered", el("status bar")));
    await session.step(51, "When the video says \"Each view keeps its viewers. Selection and filter are shared\"", () => videoSays(page, "Each view keeps its viewers. Selection and filter are shared"));
    await session.step(52, "And user hovers over \"demog copy\" view tab", () => hoverOver(page, el("\"demog copy\" view tab")));
    await session.step(53, "Then no errors should have been logged", () => noErrors(page));
  });
});
