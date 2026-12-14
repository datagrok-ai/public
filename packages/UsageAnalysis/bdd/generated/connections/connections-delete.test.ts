/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/connections/connections-delete.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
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
import {clickOn, isExpanded, shouldBe, shouldContainText, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {browsePanelOpen, connectionOnServer, connectionsOnServer, dialogCloses, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noBalloons, noErrors, pickFromContextMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Deleting a database connection", () => {
  const session = feature(test, "features/connections/connections-delete.feature", import.meta.url);
  test("DELETE removes the connection from the server and the tree", {tag: ["@connections"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(14, "Given user is logged in", () => loggedIn(page));
    await session.step(15, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(16, "And Databases tree node inside browse tree is expanded", () => isExpanded(page, el("Databases tree node inside browse tree")));
    await session.step(19, "Given a \"Postgres\" connection named \"BDD-Conn-Delete-{run}\" is on the server", () => connectionOnServer(page, "Postgres", session.text("BDD-Conn-Delete-{run}")));
    await session.step(20, "And Databases---Postgres tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres tree node inside browse tree")));
    await session.step(21, "When user picks \"Delete...\" from the context menu of Databases---Postgres---BDD-Conn-Delete-{run} tree node inside browse tree", () => pickFromContextMenu(page, "Delete...", el(session.text("Databases---Postgres---BDD-Conn-Delete-{run} tree node inside browse tree"))));
    await session.step(22, "Then \"Are you sure?\" dialog should be visible", () => shouldBe(page, el("\"Are you sure?\" dialog"), "visible"));
    await session.step(23, "And \"Are you sure?\" dialog should contain text \"Delete connection \\\"BDD-Conn-Delete-{run}\\\"?\"", () => shouldContainText(page, el("\"Are you sure?\" dialog"), session.text("Delete connection \"BDD-Conn-Delete-{run}\"?")));
    await session.step(24, "When user clicks on DELETE button in \"Are you sure?\" dialog", () => clickOn(page, el("DELETE button in \"Are you sure?\" dialog")));
    await session.step(25, "Then the \"Are you sure?\" dialog should close", () => dialogCloses(page, "Are you sure?"));
    await session.step(26, "And 0 connections named \"BDD-Conn-Delete-{run}\" should be on the server", () => connectionsOnServer(page, 0, session.text("BDD-Conn-Delete-{run}")));
    await session.step(27, "And Databases---Postgres---BDD-Conn-Delete-{run} tree node inside browse tree should be absent", () => shouldBe(page, el(session.text("Databases---Postgres---BDD-Conn-Delete-{run} tree node inside browse tree")), "absent"));
    await session.step(28, "And no error or warning balloon should have been shown", () => noBalloons(page));
    await session.step(29, "And no errors should have been logged", () => noErrors(page));
  });
  test("A connection is deleted from the connections gallery", {tag: ["@connections"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(14, "Given user is logged in", () => loggedIn(page));
    await session.step(15, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(16, "And Databases tree node inside browse tree is expanded", () => isExpanded(page, el("Databases tree node inside browse tree")));
    await session.step(32, "Given a \"Postgres\" connection named \"BDD-Conn-Gallery-{run}\" is on the server", () => connectionOnServer(page, "Postgres", session.text("BDD-Conn-Gallery-{run}")));
    await session.step(33, "When user picks \"Browse connections\" from the context menu of Databases---Postgres tree node inside browse tree", () => pickFromContextMenu(page, "Browse connections", el("Databases---Postgres tree node inside browse tree")));
    await session.step(34, "Then the \"Postgres\" view should be current", () => viewIsCurrent(page, "Postgres"));
    await session.step(35, "When user types \"BDD-Conn-Gallery-{run}\" into gallery search", () => typeInto(page, session.text("BDD-Conn-Gallery-{run}"), el("gallery search")));
    await session.step(36, "Then \"BDD-Conn-Gallery-{run}\" link in gallery should be visible", () => shouldBe(page, el(session.text("\"BDD-Conn-Gallery-{run}\" link in gallery")), "visible"));
    await session.step(37, "When user picks \"Delete...\" from the context menu of \"BDD-Conn-Gallery-{run}\" link in gallery", () => pickFromContextMenu(page, "Delete...", el(session.text("\"BDD-Conn-Gallery-{run}\" link in gallery"))));
    await session.step(38, "Then \"Are you sure?\" dialog should be visible", () => shouldBe(page, el("\"Are you sure?\" dialog"), "visible"));
    await session.step(39, "When user clicks on DELETE button in \"Are you sure?\" dialog", () => clickOn(page, el("DELETE button in \"Are you sure?\" dialog")));
    await session.step(40, "Then the \"Are you sure?\" dialog should close", () => dialogCloses(page, "Are you sure?"));
    await session.step(41, "And 0 connections named \"BDD-Conn-Gallery-{run}\" should be on the server", () => connectionsOnServer(page, 0, session.text("BDD-Conn-Gallery-{run}")));
    await session.step(42, "And \"BDD-Conn-Gallery-{run}\" link in gallery should be absent", () => shouldBe(page, el(session.text("\"BDD-Conn-Gallery-{run}\" link in gallery")), "absent"));
    await session.step(43, "And no error or warning balloon should have been shown", () => noBalloons(page));
  });
});
