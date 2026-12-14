/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/queries/visual-query-parameter.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [views.queries]
--- */
import {test} from '@playwright/test';
import '../../bindings/biostructure.js';
import '../../bindings/connections.js';
import '../../bindings/file-formats.js';
import '../../bindings/flow.js';
import '../../bindings/function-view.js';
import '../../bindings/grid.js';
import '../../bindings/tile-viewer.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {addToBuilderRow, builderPreviewRows, builderRowHidden, builderRowHolds, builderRowOffers, builderRowShown, clickBuilderPlus, pickJoinedColumn, removeFromBuilderRow} from '../../bindings/queries.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {appendToEditor, check, clickOn, enterInto, isExpanded, pressKey, shouldBe, shouldHaveValue, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnsExactly, valueInRow} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {clickRunsQuery} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {rowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {browsePanelOpen, closeAllViews, currentViewType, entityHasLayout, layoutsDeleted, noQueryOnServer, queriesOnServer, queryPostProcess, refreshBrowse, toolboxPaneHidden, toolboxPaneShown} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {clickAreaHolding, closeContextMenu, infoBalloonText, menuLists, noBalloons, noErrors, pickFromContextMenu, pickFromOpenMenu, viewerCount} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("A visual query with a parameter, from the builder to the saved query", () => {
  const session = feature(test, "features/queries/visual-query-parameter.feature", import.meta.url);
  test("A visual query with a parameter, from the builder to the saved query", {tag: ["@journey", "@serial", "@realizes:views.queries"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 7, page);
    await session.step(33, "Given user is logged in", () => loggedIn(page));
    await session.step(34, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(35, "And no query named \"BDD-VQ-{time}\" is on the server", () => noQueryOnServer(page, session.text("BDD-VQ-{time}")));
    await session.step(36, "And the layouts named \"BDD-VQ-{time}\" are deleted when the feature ends", () => layoutsDeleted(page, session.text("BDD-VQ-{time}")));
    await run.scenario("The Where condition is exposed as a function parameter", async () => {
      await session.step(39, "Given Databases tree node inside browse tree is expanded", () => isExpanded(page, el("Databases tree node inside browse tree")));
      await session.step(40, "And Databases---Postgres tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres tree node inside browse tree")));
      await session.step(41, "And Databases---Postgres---Datagrok tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---Datagrok tree node inside browse tree")));
      await session.step(42, "And Databases---Postgres---Datagrok---Schemas tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---Datagrok---Schemas tree node inside browse tree")));
      await session.step(43, "And Databases---Postgres---Datagrok---Schemas---public tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---Datagrok---Schemas---public tree node inside browse tree")));
      await session.step(44, "When user picks \"New Visual Query...\" from the context menu of Databases---Postgres---Datagrok---Schemas---public---entity_types tree node inside browse tree", () => pickFromContextMenu(page, "New Visual Query...", el("Databases---Postgres---Datagrok---Schemas---public---entity_types tree node inside browse tree")));
      await session.step(45, "Then the current view should be a DataQueryView view", () => currentViewType(page, "DataQueryView"));
      await session.step(46, "When user adds \"name\" to the \"Where\" row of the visual query", () => addToBuilderRow(page, "name", "Where"));
      await session.step(47, "Then the \"Where\" row of the visual query should hold \"name\"", () => builderRowHolds(page, "Where", "name"));
      await session.step(48, "When user enters \"User\" into \"name\" where condition", () => enterInto(page, "User", el("\"name\" where condition")));
      await session.step(49, "Then the visual query should preview 1 row", () => builderPreviewRows(page, 1));
      await session.step(50, "When user checks \"name\" where parameter checkbox", () => check(page, el("\"name\" where parameter checkbox")));
      await session.step(51, "Then no errors should have been logged", () => noErrors(page));
      await session.step(52, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    await run.scenario("An aggregation brings up Pivot and Having, and Order by offers only the groups", async () => {
      await session.step(55, "Then the \"Pivot\" row of the visual query should be hidden", () => builderRowHidden(page, "Pivot"));
      await session.step(56, "And the \"Having\" row of the visual query should be hidden", () => builderRowHidden(page, "Having"));
      await session.step(57, "When user adds \"name\" to the \"Group by\" row of the visual query", () => addToBuilderRow(page, "name", "Group by"));
      await session.step(58, "And user adds \"id\" to the \"Aggregate\" row of the visual query", () => addToBuilderRow(page, "id", "Aggregate"));
      await session.step(59, "Then the \"Aggregate\" row of the visual query should hold \"values(id)\"", () => builderRowHolds(page, "Aggregate", "values(id)"));
      await session.step(60, "And the \"Pivot\" row of the visual query should be shown", () => builderRowShown(page, "Pivot"));
      await session.step(61, "And the \"Having\" row of the visual query should be shown", () => builderRowShown(page, "Having"));
      await session.step(62, "And the \"Order by\" row of the visual query should offer the columns \"name\"", () => builderRowOffers(page, "Order by", "name"));
      await session.step(63, "When user adds \"is_package_entity\" to the \"Pivot\" row of the visual query", () => addToBuilderRow(page, "is_package_entity", "Pivot"));
      await session.step(64, "Then the \"Pivot\" row of the visual query should hold \"is_package_entity\"", () => builderRowHolds(page, "Pivot", "is_package_entity"));
      await session.step(65, "When user adds \"id\" to the \"Having\" row of the visual query", () => addToBuilderRow(page, "id", "Having"));
      await session.step(66, "And user enters \"> 1\" into \"values-id\" having condition", () => enterInto(page, "> 1", el("\"values-id\" having condition")));
      await session.step(67, "Then the visual query should preview 0 rows", () => builderPreviewRows(page, 0));
      await session.step(68, "When user enters \"1\" into \"values-id\" having condition", () => enterInto(page, "1", el("\"values-id\" having condition")));
      await session.step(69, "Then the visual query should preview 1 row", () => builderPreviewRows(page, 1));
      await session.step(70, "When user adds \"name\" to the \"Order by\" row of the visual query", () => addToBuilderRow(page, "name", "Order by"));
      await session.step(71, "Then the \"Order by\" row of the visual query should hold \"name\"", () => builderRowHolds(page, "Order by", "name"));
      await session.step(72, "And no errors should have been logged", () => noErrors(page));
      await session.step(73, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    await run.scenario("The saved query asks for its parameter, and REFRESH runs it with another", async () => {
      await session.step(76, "When user enters \"BDD-VQ-{time}\" into Name input", () => enterInto(page, session.text("BDD-VQ-{time}"), el("Name input")));
      await session.step(77, "And user clicks on Save button", () => clickOn(page, el("Save button")));
      await session.step(78, "Then 1 query named \"BDD-VQ-{time}\" should be on the server", () => queriesOnServer(page, 1, session.text("BDD-VQ-{time}")));
      await session.step(79, "When user closes all views", () => closeAllViews(page));
      await session.step(80, "Given the browse panel is open", () => browsePanelOpen(page));
      await session.step(81, "And Databases---Postgres---Datagrok tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---Datagrok tree node inside browse tree")));
      await session.step(82, "When user refreshes the browse tree", () => refreshBrowse(page));
      await session.step(83, "And user picks \"Run\" from the context menu of Databases---Postgres---Datagrok---BDD-VQ-{time} tree node inside browse tree", () => pickFromContextMenu(page, "Run", el(session.text("Databases---Postgres---Datagrok---BDD-VQ-{time} tree node inside browse tree"))));
      await session.step(84, "Then \"BDD-VQ-{time}\" dialog should be visible", () => shouldBe(page, el(session.text("\"BDD-VQ-{time}\" dialog")), "visible"));
      await session.step(85, "And Name input in \"BDD-VQ-{time}\" dialog should have value \"User\"", () => shouldHaveValue(page, el(session.text("Name input in \"BDD-VQ-{time}\" dialog")), "User"));
      await session.step(86, "When user clicks on OK button in \"BDD-VQ-{time}\" dialog", () => clickOn(page, el(session.text("OK button in \"BDD-VQ-{time}\" dialog"))));
      await session.step(87, "Then the current view should be a TableView view", () => currentViewType(page, "TableView"));
      await session.step(88, "And the table should have 1 row", () => rowCount(page, 1));
      await session.step(89, "And the table should have the columns \"name, false\"", () => columnsExactly(page, "name, false"));
      await session.step(90, "And the value of \"name\" column in row 1 should be \"User\"", () => valueInRow(page, "name", 1, "User"));
      await session.step(91, "Given the toolbox pane is shown", () => toolboxPaneShown(page));
      await session.step(92, "When user types \"UserGroup\" into Name input in toolbox", () => typeInto(page, "UserGroup", el("Name input in toolbox")));
      await session.step(93, "And user clicks on REFRESH button in toolbox and the query it runs completes", () => clickRunsQuery(page, el("REFRESH button in toolbox")));
      await session.step(94, "Then the value of \"name\" column in row 1 should be \"UserGroup\"", () => valueInRow(page, "name", 1, "UserGroup"));
      await session.step(95, "And no errors should have been logged", () => noErrors(page));
      await session.step(96, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    await run.scenario("Edit changes the query, and adds a post-process and a layout", async () => {
      await session.step(99, "When user closes all views", () => closeAllViews(page));
      await session.step(100, "Given the toolbox pane is hidden", () => toolboxPaneHidden(page));
      await session.step(101, "And the browse panel is open", () => browsePanelOpen(page));
      await session.step(102, "And Databases---Postgres---Datagrok tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---Datagrok tree node inside browse tree")));
      await session.step(103, "When user picks \"Edit...\" from the context menu of Databases---Postgres---Datagrok---BDD-VQ-{time} tree node inside browse tree", () => pickFromContextMenu(page, "Edit...", el(session.text("Databases---Postgres---Datagrok---BDD-VQ-{time} tree node inside browse tree"))));
      await session.step(104, "Then the current view should be a DataQueryView view", () => currentViewType(page, "DataQueryView"));
      await session.step(105, "And the \"Where\" row of the visual query should hold \"name\"", () => builderRowHolds(page, "Where", "name"));
      await session.step(106, "And \"name\" where condition should have value \"User\"", () => shouldHaveValue(page, el("\"name\" where condition"), "User"));
      await session.step(107, "And \"name\" where parameter checkbox should be checked", () => shouldBe(page, el("\"name\" where parameter checkbox"), "checked"));
      await session.step(108, "And the \"Pivot\" row of the visual query should hold \"is_package_entity\"", () => builderRowHolds(page, "Pivot", "is_package_entity"));
      await session.step(109, "When user removes \"is_package_entity\" from the \"Pivot\" row of the visual query", () => removeFromBuilderRow(page, "is_package_entity", "Pivot"));
      await session.step(110, "Then the \"Pivot\" row of the visual query should hold \"\"", () => builderRowHolds(page, "Pivot", ""));
      await session.step(111, "When user clicks on Post-Process tab", () => clickOn(page, el("Post-Process tab")));
      await session.step(112, "And user appends \"grok.shell.info('VQ' + result.rowCount);\" to code editor", () => appendToEditor(page, "grok.shell.info('VQ' + result.rowCount);", el("code editor")));
      await session.step(115, "And user clicks on Layout tab", () => clickOn(page, el("Layout tab")));
      await session.step(116, "Then grid should be visible", () => shouldBe(page, el("grid"), "visible"));
      await session.step(117, "Given the toolbox pane is shown", () => toolboxPaneShown(page));
      await session.step(118, "When user clicks on bar chart icon in toolbox", () => clickOn(page, el("bar chart icon in toolbox")));
      await session.step(119, "Then bar chart viewer should be visible", () => shouldBe(page, el("bar chart viewer"), "visible"));
      await session.step(120, "When user clicks on Save button", () => clickOn(page, el("Save button")));
      await session.step(121, "Then the query \"BDD-VQ-{time}\" on the server should have a layout", () => entityHasLayout(page, "query", session.text("BDD-VQ-{time}")));
      await session.step(122, "And the query \"BDD-VQ-{time}\" on the server should have a post-process containing \"grok.shell.info('VQ' + result.rowCount);\"", () => queryPostProcess(page, session.text("BDD-VQ-{time}"), "grok.shell.info('VQ' + result.rowCount);"));
      await session.step(123, "And no errors should have been logged", () => noErrors(page));
      await session.step(124, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    await run.scenario("A click on the saved query previews the edited query with its layout and runs its post-process", async () => {
      await session.step(127, "When user closes all views", () => closeAllViews(page));
      await session.step(128, "Given the toolbox pane is hidden", () => toolboxPaneHidden(page));
      await session.step(129, "And the browse panel is open", () => browsePanelOpen(page));
      await session.step(130, "And Databases---Postgres---Datagrok tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---Datagrok tree node inside browse tree")));
      await session.step(131, "When user clicks on Databases---Postgres---Datagrok---BDD-VQ-{time} tree node inside browse tree", () => clickOn(page, el(session.text("Databases---Postgres---Datagrok---BDD-VQ-{time} tree node inside browse tree"))));
      await session.step(132, "Then the current view should be a TableView view", () => currentViewType(page, "TableView"));
      await session.step(133, "And the table should have the columns \"name, values(id)\"", () => columnsExactly(page, "name, values(id)"));
      await session.step(134, "And the open tableview should have 1 bar chart viewer", () => viewerCount(page, 1, "bar chart"));
      await session.step(135, "And an info balloon containing \"VQ1\" should have been shown", () => infoBalloonText(page, "VQ1"));
      await session.step(136, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("REFRESH keeps the viewers and brings back deleted rows", async () => {
      await session.step(139, "When user closes all views", () => closeAllViews(page));
      await session.step(140, "Given the browse panel is open", () => browsePanelOpen(page));
      await session.step(141, "And Databases---Postgres---Datagrok tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---Datagrok tree node inside browse tree")));
      await session.step(142, "When user picks \"Run\" from the context menu of Databases---Postgres---Datagrok---BDD-VQ-{time} tree node inside browse tree", () => pickFromContextMenu(page, "Run", el(session.text("Databases---Postgres---Datagrok---BDD-VQ-{time} tree node inside browse tree"))));
      await session.step(143, "Then \"BDD-VQ-{time}\" dialog should be visible", () => shouldBe(page, el(session.text("\"BDD-VQ-{time}\" dialog")), "visible"));
      await session.step(144, "When user clicks on OK button in \"BDD-VQ-{time}\" dialog", () => clickOn(page, el(session.text("OK button in \"BDD-VQ-{time}\" dialog"))));
      await session.step(145, "Then the current view should be a TableView view", () => currentViewType(page, "TableView"));
      await session.step(146, "And the table should have 1 row", () => rowCount(page, 1));
      await session.step(147, "And the table should have the columns \"name, values(id)\"", () => columnsExactly(page, "name, values(id)"));
      await session.step(148, "And the open tableview should have 1 bar chart viewer", () => viewerCount(page, 1, "bar chart"));
      await session.step(149, "Given the toolbox pane is shown", () => toolboxPaneShown(page));
      await session.step(150, "When user clicks on scatter plot icon in toolbox", () => clickOn(page, el("scatter plot icon in toolbox")));
      await session.step(151, "Then the open tableview should have 1 scatter plot viewer", () => viewerCount(page, 1, "scatter plot"));
      await session.step(152, "When user clicks on the \"row header 1\" area of grid holding Shift", () => clickAreaHolding(page, "row header 1", el("grid"), "Shift"));
      await session.step(153, "And user presses Shift+Delete", () => pressKey(page, "Shift+Delete"));
      await session.step(154, "Then the table should have 0 rows", () => rowCount(page, 0));
      await session.step(155, "When user clicks on REFRESH button in toolbox and the query it runs completes", () => clickRunsQuery(page, el("REFRESH button in toolbox")));
      await session.step(156, "Then the table should have 1 row", () => rowCount(page, 1));
      await session.step(157, "And the table should have the columns \"name, values(id)\"", () => columnsExactly(page, "name, values(id)"));
      await session.step(158, "And the open tableview should have 1 bar chart viewer", () => viewerCount(page, 1, "bar chart"));
      await session.step(159, "And the open tableview should have 1 scatter plot viewer", () => viewerCount(page, 1, "scatter plot"));
      await session.step(160, "And no errors should have been logged", () => noErrors(page));
      await session.step(161, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    await run.scenario("With a table joined, the + of a row offers the columns table by table", async () => {
      await session.step(164, "When user closes all views", () => closeAllViews(page));
      await session.step(165, "Given the toolbox pane is hidden", () => toolboxPaneHidden(page));
      await session.step(166, "And the browse panel is open", () => browsePanelOpen(page));
      await session.step(167, "And Databases tree node inside browse tree is expanded", () => isExpanded(page, el("Databases tree node inside browse tree")));
      await session.step(168, "And Databases---Postgres tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres tree node inside browse tree")));
      await session.step(169, "And Databases---Postgres---Datagrok tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---Datagrok tree node inside browse tree")));
      await session.step(170, "And Databases---Postgres---Datagrok---Schemas tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---Datagrok---Schemas tree node inside browse tree")));
      await session.step(171, "And Databases---Postgres---Datagrok---Schemas---public tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---Datagrok---Schemas---public tree node inside browse tree")));
      await session.step(172, "When user picks \"New Visual Query...\" from the context menu of Databases---Postgres---Datagrok---Schemas---public---entity_types tree node inside browse tree", () => pickFromContextMenu(page, "New Visual Query...", el("Databases---Postgres---Datagrok---Schemas---public---entity_types tree node inside browse tree")));
      await session.step(173, "Then the current view should be a DataQueryView view", () => currentViewType(page, "DataQueryView"));
      await session.step(174, "When user clicks on the + of the \"Data\" row of the visual query", () => clickBuilderPlus(page, "Data"));
      await session.step(175, "And user picks \"datagrok > public > entity_types_permissions\" from the open menu", () => pickFromOpenMenu(page, "datagrok > public > entity_types_permissions"));
      await session.step(176, "And user closes the context menu", () => closeContextMenu(page));
      await session.step(177, "And user clicks on the + of the \"Group by\" row of the visual query", () => clickBuilderPlus(page, "Group by"));
      await session.step(178, "Then the open menu should list \"datagrok.public.entity_types\"", () => menuLists(page, "datagrok.public.entity_types"));
      await session.step(179, "And the open menu should list \"datagrok.public.entity_types_permissions\"", () => menuLists(page, "datagrok.public.entity_types_permissions"));
      await session.step(180, "When user picks the \"entity_type_id\" column of the \"datagrok.public.entity_types_permissions\" table from the open menu", () => pickJoinedColumn(page, "entity_type_id", "datagrok.public.entity_types_permissions"));
      await session.step(181, "Then the \"Group by\" row of the visual query should hold \"datagrok.public.entity_types_permissions.entity_type_id\"", () => builderRowHolds(page, "Group by", "datagrok.public.entity_types_permissions.entity_type_id"));
      await session.step(182, "And no errors should have been logged", () => noErrors(page));
      await session.step(183, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(184, "When user closes all views", () => closeAllViews(page));
    });
    run.finish();
  });
});
