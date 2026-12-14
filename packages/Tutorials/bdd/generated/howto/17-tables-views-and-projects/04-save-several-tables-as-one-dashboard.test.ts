/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/howto/17-tables-views-and-projects/04-save-several-tables-as-one-dashboard.feature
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
import {clickOn, enterInto, expand, hoverOver, shouldBe} from '@datagrok-libraries/bdd/bindings/common/steps';
import {pickFromTopMenu} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {browsePanelClosed, contextPanelClosed, dialogCloses, doubleClickOpensProject, noProjectOnServer, openDataset, projectsOnServer, simpleModeOff, toolboxPaneHidden, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noTableLeft, openTableViewsExactly} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {addViewerWith, noErrors, pickFromContextMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("How-to · Tables, views and projects", () => {
  const session = feature(test, "features/howto/17-tables-views-and-projects/04-save-several-tables-as-one-dashboard.feature", import.meta.url);
  test("Save several tables as one dashboard", {tag: ["@guide", "@tutorial"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(18, "Given user is logged in", () => loggedIn(page));
    await session.step(19, "And simple mode is off", () => simpleModeOff(page));
    await session.step(20, "And no project named \"Northwind sales\" is on the server", () => noProjectOnServer(page, "Northwind sales"));
    await session.step(21, "And user opens northwind-products dataset", () => openDataset(page, ds("northwind-products")));
    await session.step(22, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["xColumnName","UnitPrice"],["yColumnName","UnitsInStock"]]), [["xColumnName","UnitPrice"],["yColumnName","UnitsInStock"]]);
    await session.step(25, "And user picks \"View > Layout > Clone View\" from the top menu", () => pickFromTopMenu(page, "View > Layout > Clone View"));
    await session.step(26, "And the \"products copy\" view should be current", () => viewIsCurrent(page, "products copy"));
    await session.step(27, "And user adds a bar chart viewer with:", () => addViewerWith(page, "bar chart", [["splitColumnName","CategoryID"]]), [["splitColumnName","CategoryID"]]);
    await session.step(29, "And user opens northwind-order-details dataset", () => openDataset(page, ds("northwind-order-details")));
    await session.step(30, "And user adds a histogram viewer with:", () => addViewerWith(page, "histogram", [["valueColumnName","Quantity"]]), [["valueColumnName","Quantity"]]);
    await session.step(32, "And the toolbox pane is hidden", () => toolboxPaneHidden(page));
    await session.step(33, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(34, "And the browse panel is closed", () => browsePanelClosed(page));
    await session.step(36, "When user clicks on Save ribbon item", () => clickOn(page, el("Save ribbon item")), undefined, "Two tables are open. SAVE puts both in one dashboard");
    await session.step(37, "Then \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Save project\" dialog"), "visible"));
    await session.step(39, "When user hovers over \"products\" text in \"Save project\" dialog", () => hoverOver(page, el("\"products\" text in \"Save project\" dialog")), undefined, "The dialog lists every open table. Their views go with them");
    await session.step(40, "Then \"order-details\" text in \"Save project\" dialog should be visible", () => shouldBe(page, el("\"order-details\" text in \"Save project\" dialog"), "visible"));
    await session.step(42, "When user enters \"Northwind sales\" into Name text input in \"Save project\" dialog", () => enterInto(page, "Northwind sales", el("Name text input in \"Save project\" dialog")), undefined, "One name for the whole dashboard");
    await session.step(43, "And user clicks on OK button in \"Save project\" dialog", () => clickOn(page, el("OK button in \"Save project\" dialog")));
    await session.step(44, "Then the \"Save project\" dialog should close", () => dialogCloses(page, "Save project"));
    await session.step(45, "And 1 project named \"Northwind sales\" should be on the server", () => projectsOnServer(page, 1, "Northwind sales"));
    await session.step(46, "And \"Share Northwind sales\" dialog should be visible", () => shouldBe(page, el("\"Share Northwind sales\" dialog"), "visible"));
    await session.step(48, "When user clicks on CANCEL button in \"Share Northwind sales\" dialog", () => clickOn(page, el("CANCEL button in \"Share Northwind sales\" dialog")), undefined, "Not sharing it yet: only you can see it");
    await session.step(49, "Then the \"Share Northwind sales\" dialog should close", () => dialogCloses(page, "Share Northwind sales"));
    await session.step(51, "When user clicks on \"Dashboards\" tab", () => clickOn(page, el("\"Dashboards\" tab")), undefined, "The Dashboards panel shows it by name, with both tables");
    await session.step(52, "Then \"Northwind sales\" tree node should be visible", () => shouldBe(page, el("\"Northwind sales\" tree node"), "visible"));
    await session.step(53, "When user expands \"Northwind sales\" tree node", () => expand(page, el("\"Northwind sales\" tree node")));
    await session.step(54, "Then \"order-details\" tree node should be visible", () => shouldBe(page, el("\"order-details\" tree node"), "visible"));
    await session.step(55, "When user hovers over \"order-details\" tree node", () => hoverOver(page, el("\"order-details\" tree node")));
    await session.step(57, "When user picks \"Close\" from the context menu of \"Northwind sales\" tree node", () => pickFromContextMenu(page, "Close", el("\"Northwind sales\" tree node")), undefined, "Close it: both tables and all their views close");
    await session.step(58, "Then no table should be left in the workspace", () => noTableLeft(page));
    await session.step(59, "And browse panel should be visible", () => shouldBe(page, el("browse panel"), "visible"));
    await session.step(61, "When user clicks on Dashboards tree node inside browse tree", () => clickOn(page, el("Dashboards tree node inside browse tree")), undefined, "Later, find it in Browse > Dashboards");
    await session.step(62, "And user enters \"Northwind sales\" into gallery search", () => enterInto(page, "Northwind sales", el("gallery search")));
    await session.step(63, "Then \"Northwind sales\" gallery card should be visible", () => shouldBe(page, el("\"Northwind sales\" gallery card"), "visible"));
    await session.step(65, "When user double-clicks on \"Northwind sales\" gallery card and the project opens", () => doubleClickOpensProject(page, el("\"Northwind sales\" gallery card")), undefined, "Open it: both tables come back, with all their views");
    await session.step(66, "Then the open table views should be exactly \"products, products, order-details\"", () => openTableViewsExactly(page, "products, products, order-details"));
    await session.step(68, "When user clicks on \"Dashboards\" tab", () => clickOn(page, el("\"Dashboards\" tab")), undefined, "Look in the Dashboards panel again");
    await session.step(69, "And user expands \"Northwind sales\" tree node", () => expand(page, el("\"Northwind sales\" tree node")));
    await session.step(70, "And user expands \"products\" tree node", () => expand(page, el("\"products\" tree node")));
    await session.step(71, "Then \"products copy\" tree node should be visible", () => shouldBe(page, el("\"products copy\" tree node"), "visible"));
    await session.step(73, "When user hovers over \"order-details\" tree node", () => hoverOver(page, el("\"order-details\" tree node")), undefined, "One dashboard, two tables, three views");
    await session.step(74, "Then no errors should have been logged", () => noErrors(page));
  });
});
