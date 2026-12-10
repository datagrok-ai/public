/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/howto/17-tables-views-and-projects/03-see-and-close-open-tables-and-views.feature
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
import {clickOn, close, expand, hoverOver, shouldBe, videoSays, videoSaysAt} from '@datagrok-libraries/bdd/bindings/common/steps';
import {pickFromTopMenu} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {browsePanelClosed, clickViewTab, contextPanelClosed, openDataset, simpleModeOff, toolboxPaneHidden, tooltipHidden, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noTableLeft, openTableViewsExactly} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {addViewerWith, hoverArea, noErrors, pickFromContextMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("How-to · Tables, views and projects", () => {
  const session = feature(test, "features/howto/17-tables-views-and-projects/03-see-and-close-open-tables-and-views.feature", import.meta.url);
  test("See and close your open tables and views", {tag: ["@guide", "@tutorial"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(18, "Given user is logged in", () => loggedIn(page));
    await session.step(19, "And simple mode is off", () => simpleModeOff(page));
    await session.step(20, "And user opens northwind-products dataset", () => openDataset(page, ds("northwind-products")));
    await session.step(21, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["xColumnName","UnitPrice"],["yColumnName","UnitsInStock"]]), [["xColumnName","UnitPrice"],["yColumnName","UnitsInStock"]]);
    await session.step(24, "And user picks \"View > Layout > Clone View\" from the top menu", () => pickFromTopMenu(page, "View > Layout > Clone View"));
    await session.step(25, "And the \"products copy\" view should be current", () => viewIsCurrent(page, "products copy"));
    await session.step(26, "And user adds a bar chart viewer with:", () => addViewerWith(page, "bar chart", [["splitColumnName","CategoryID"]]), [["splitColumnName","CategoryID"]]);
    await session.step(28, "And user opens northwind-order-details dataset", () => openDataset(page, ds("northwind-order-details")));
    await session.step(29, "And user picks \"View > Layout > Clone View\" from the top menu", () => pickFromTopMenu(page, "View > Layout > Clone View"));
    await session.step(30, "And the \"order-details copy\" view should be current", () => viewIsCurrent(page, "order-details copy"));
    await session.step(31, "And the toolbox pane is hidden", () => toolboxPaneHidden(page));
    await session.step(32, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(33, "And the browse panel is closed", () => browsePanelClosed(page));
    await session.step(35, "When user clicks on \"Dashboards\" tab", () => clickOn(page, el("\"Dashboards\" tab")), undefined, "Dashboards: your open tables, under New Dashboard until saved");
    await session.step(36, "Then \"New Dashboard\" tree node should be visible", () => shouldBe(page, el("\"New Dashboard\" tree node"), "visible"));
    await session.step(38, "When user expands \"products\" tree node", () => expand(page, el("\"products\" tree node")), undefined, "A table with several views lists each of them");
    await session.step(39, "Then \"products copy\" tree node should be visible", () => shouldBe(page, el("\"products copy\" tree node"), "visible"));
    await session.step(41, "When user clicks on \"products copy\" tree node", () => clickOn(page, el("\"products copy\" tree node")), undefined, "Click a view to go to it");
    await session.step(42, "Then the \"products copy\" view should be current", () => viewIsCurrent(page, "products copy"));
    await session.step(43, "When user hovers over the \"cell 3 of ProductName\" area of grid", () => hoverArea(page, "cell 3 of ProductName", el("grid")));
    await session.step(44, "When the video says \"Close a view: its table stays open in its other view\" at the bottom", () => videoSaysAt(page, "Close a view: its table stays open in its other view", "bottom"));
    await session.step(45, "And user hovers over \"products copy\" view tab", () => hoverOver(page, el("\"products copy\" view tab")));
    await session.step(46, "And user closes \"products copy\" view tab", () => close(page, el("\"products copy\" view tab")));
    await session.step(47, "Then the open table views should be exactly \"products, order-details, order-details\"", () => openTableViewsExactly(page, "products, order-details, order-details"));
    await session.step(48, "And \"products copy\" tree node should be absent", () => shouldBe(page, el("\"products copy\" tree node"), "absent"));
    await session.step(49, "When user clicks on the tab of the \"products\" view", () => clickViewTab(page, "products"));
    await session.step(50, "Then the \"products\" view should be current", () => viewIsCurrent(page, "products"));
    await session.step(51, "When the video says \"Close a table: all its views close with it\" at the bottom", () => videoSaysAt(page, "Close a table: all its views close with it", "bottom"));
    await session.step(52, "And user picks \"Close\" from the context menu of \"order-details\" tree node", () => pickFromContextMenu(page, "Close", el("\"order-details\" tree node")));
    await session.step(53, "Then the open table views should be exactly \"products\"", () => openTableViewsExactly(page, "products"));
    await session.step(54, "And \"order-details\" tree node should be absent", () => shouldBe(page, el("\"order-details\" tree node"), "absent"));
    await session.step(55, "When the video says \"Close a table's last view, and the table closes too\" at the bottom", () => videoSaysAt(page, "Close a table's last view, and the table closes too", "bottom"));
    await session.step(56, "And user hovers over \"products\" view tab", () => hoverOver(page, el("\"products\" view tab")));
    await session.step(57, "And user closes \"products\" view tab", () => close(page, el("\"products\" view tab")));
    await session.step(58, "Then no table should be left in the workspace", () => noTableLeft(page));
    await session.step(59, "And \"products\" tree node should be absent", () => shouldBe(page, el("\"products\" tree node"), "absent"));
    await session.step(60, "And browse panel should be visible", () => shouldBe(page, el("browse panel"), "visible"));
    await session.step(62, "Given the tooltip is hidden", () => tooltipHidden(page));
    await session.step(63, "When the video says \"Nothing is open now, so Datagrok shows Browse\"", () => videoSays(page, "Nothing is open now, so Datagrok shows Browse"));
    await session.step(64, "And user hovers over Files tree node inside browse tree", () => hoverOver(page, el("Files tree node inside browse tree")));
    await session.step(65, "Then no errors should have been logged", () => noErrors(page));
  });
});
