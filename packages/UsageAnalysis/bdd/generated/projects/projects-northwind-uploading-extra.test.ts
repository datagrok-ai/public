/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/projects/projects-northwind-uploading-extra.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [views.projects, file.menu.save.tables-as-project]
--- */
import {test} from '@playwright/test';
import '../../bindings/biostructure.js';
import '../../bindings/connections.js';
import '../../bindings/file-formats.js';
import '../../bindings/flow.js';
import '../../bindings/function-view.js';
import '../../bindings/grid.js';
import '../../bindings/queries.js';
import '../../bindings/tile-viewer.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {check, clickOn, enterInto, isExpanded, shouldBe, textAreaContains} from '@datagrok-libraries/bdd/bindings/common/steps';
import {rowCount, tableRows} from '@datagrok-libraries/bdd/bindings/platform/data';
import {browsePanelOpen, dialogCloses, doubleClickOpensProject, noProjectOnServer, projectsOnServer, reloadedByDataSync, savedWithDataSync, standHasReachableConnection, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {infoBalloonText, noBalloons, noErrors, pickFromContextMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Projects uploaded from a Get Top 100 result of the NorthwindTest orders table", () => {
  const session = feature(test, "features/projects/projects-northwind-uploading-extra.feature", import.meta.url);
  test("A Get Top 100 result of the NorthwindTest orders is saved with Data sync and re-run on reopen", {tag: ["@realizes:views.projects", "@realizes:file.menu.save.tables-as-project"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(28, "Given user is logged in", () => loggedIn(page));
    await session.step(29, "And the stand has a reachable \"PostgresTest\" connection", () => standHasReachableConnection(page, "PostgresTest"));
    await session.step(30, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(33, "Given no project named \"BDDNwUpXTopSync{time}\" is on the server", () => noProjectOnServer(page, session.text("BDDNwUpXTopSync{time}")));
    await session.step(34, "And Databases tree node inside browse tree is expanded", () => isExpanded(page, el("Databases tree node inside browse tree")));
    await session.step(35, "And Databases---Postgres tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres tree node inside browse tree")));
    await session.step(36, "And Databases---Postgres---NorthwindTest tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---NorthwindTest tree node inside browse tree")));
    await session.step(37, "And Databases---Postgres---NorthwindTest---Schemas tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---NorthwindTest---Schemas tree node inside browse tree")));
    await session.step(38, "And Databases---Postgres---NorthwindTest---Schemas---public tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---NorthwindTest---Schemas---public tree node inside browse tree")));
    await session.step(39, "When user picks \"Get Top 100\" from the context menu of Databases---Postgres---NorthwindTest---Schemas---public---orders tree node inside browse tree", () => pickFromContextMenu(page, "Get Top 100", el("Databases---Postgres---NorthwindTest---Schemas---public---orders tree node inside browse tree")));
    await session.step(40, "Then the \"orders\" view should be current", () => viewIsCurrent(page, "orders"));
    await session.step(41, "And table \"orders\" should have 100 rows", () => tableRows(page, "orders", 100));
    await session.step(42, "When user clicks on Save ribbon item", () => clickOn(page, el("Save ribbon item")));
    await session.step(43, "Then \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Save project\" dialog"), "visible"));
    await session.step(44, "When user clicks on \"Creation script\" button in \"orders\" project table in \"Save project\" dialog", () => clickOn(page, el("\"Creation script\" button in \"orders\" project table in \"Save project\" dialog")));
    await session.step(45, "Then the text area of \"orders\" project table in \"Save project\" dialog should contain \"limit = 100\"", () => textAreaContains(page, el("\"orders\" project table in \"Save project\" dialog"), "limit = 100"));
    await session.step(46, "When user enters \"BDDNwUpXTopSync{time}\" into Name text input in \"Save project\" dialog", () => enterInto(page, session.text("BDDNwUpXTopSync{time}"), el("Name text input in \"Save project\" dialog")));
    await session.step(47, "And user checks Data sync switch in \"orders\" project table in \"Save project\" dialog", () => check(page, el("Data sync switch in \"orders\" project table in \"Save project\" dialog")));
    await session.step(48, "Then \"Creation script\" button in \"orders\" project table in \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Creation script\" button in \"orders\" project table in \"Save project\" dialog"), "visible"));
    await session.step(49, "When user clicks on OK button in \"Save project\" dialog", () => clickOn(page, el("OK button in \"Save project\" dialog")));
    await session.step(50, "Then the \"Save project\" dialog should close", () => dialogCloses(page, "Save project"));
    await session.step(51, "And an info balloon containing 'Project \"BDDNwUpXTopSync{time}\" uploaded' should have been shown", () => infoBalloonText(page, session.text("Project \"BDDNwUpXTopSync{time}\" uploaded")));
    await session.step(52, "And 1 project named \"BDDNwUpXTopSync{time}\" should be on the server", () => projectsOnServer(page, 1, session.text("BDDNwUpXTopSync{time}")));
    await session.step(53, "And the \"orders\" table of the \"BDDNwUpXTopSync{time}\" project should be saved with data sync", () => savedWithDataSync(page, "orders", session.text("BDDNwUpXTopSync{time}")));
    await session.step(54, "And \"Share BDDNwUpXTopSync{time}\" dialog should be visible", () => shouldBe(page, el(session.text("\"Share BDDNwUpXTopSync{time}\" dialog")), "visible"));
    await session.step(55, "When user clicks on CANCEL button in \"Share BDDNwUpXTopSync{time}\" dialog", () => clickOn(page, el(session.text("CANCEL button in \"Share BDDNwUpXTopSync{time}\" dialog"))));
    await session.step(56, "Then the \"Share BDDNwUpXTopSync{time}\" dialog should close", () => dialogCloses(page, session.text("Share BDDNwUpXTopSync{time}")));
    await session.step(57, "And no errors should have been logged", () => noErrors(page));
    await session.step(58, "When user picks \"Close All\" from the context menu of browse tab", () => pickFromContextMenu(page, "Close All", el("browse tab")));
    await session.step(59, "Then the \"Home\" view should be current", () => viewIsCurrent(page, "Home"));
    await session.step(60, "Given the browse panel is open", () => browsePanelOpen(page));
    await session.step(61, "When user clicks on Dashboards tree node inside browse tree", () => clickOn(page, el("Dashboards tree node inside browse tree")));
    await session.step(62, "And user enters \"BDDNwUpXTopSync{time}\" into gallery search", () => enterInto(page, session.text("BDDNwUpXTopSync{time}"), el("gallery search")));
    await session.step(63, "And user clicks on \"Refresh\" icon inside gallery toolbar", () => clickOn(page, el("\"Refresh\" icon inside gallery toolbar")));
    await session.step(64, "And user double-clicks on BDDNwUpXTopSync{time} gallery card and the project opens", () => doubleClickOpensProject(page, el(session.text("BDDNwUpXTopSync{time} gallery card"))));
    await session.step(65, "Then the \"orders\" view should be current", () => viewIsCurrent(page, "orders"));
    await session.step(66, "And the table should have 100 rows", () => rowCount(page, 100));
    await session.step(67, "And the table should have been reloaded by data sync", () => reloadedByDataSync(page));
    await session.step(68, "And no errors should have been logged", () => noErrors(page));
    await session.step(69, "And no error or warning balloon should have been shown", () => noBalloons(page));
  });
});
