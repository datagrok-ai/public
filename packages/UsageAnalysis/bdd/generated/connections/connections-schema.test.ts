/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/connections/connections-schema.feature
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
import {followingShouldBe, isExpanded, shouldBe} from '@datagrok-libraries/bdd/bindings/common/steps';
import {hasColumn} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {rowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {browsePanelOpen, standHasReachableConnection, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {closeContextMenu, menuLists, noBalloons, noErrors, openContextMenu, pickFromContextMenu, pickFromOpenMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("The schemas of a connection and the schema view", () => {
  const session = feature(test, "features/connections/connections-schema.feature", import.meta.url);
  test("The schemas of a connection and the schema view", {tag: ["@connections", "@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 4, page);
    await session.step(18, "Given user is logged in", () => loggedIn(page));
    await session.step(19, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(20, "And Databases tree node inside browse tree is expanded", () => isExpanded(page, el("Databases tree node inside browse tree")));
    await session.step(21, "And Databases---Postgres tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres tree node inside browse tree")));
    await session.step(24, "And the stand has a reachable \"CHEMBL\" connection", () => standHasReachableConnection(page, "CHEMBL"));
    await session.step(25, "And Databases---Postgres---CHEMBL tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---CHEMBL tree node inside browse tree")));
    await run.scenario("The Schemas group lists the connection's schemas", async () => {
      await session.step(28, "Given Databases---Postgres---CHEMBL---Schemas tree node inside browse tree is expanded", () => isExpanded(page, el("Databases---Postgres---CHEMBL---Schemas tree node inside browse tree")));
      await session.step(29, "Then the following elements should be visible:", () => followingShouldBe(page, "visible", [["Databases---Postgres---CHEMBL---Schemas---public tree node inside browse tree"],["Databases---Postgres---CHEMBL---Schemas---information-schema tree node inside browse tree"]]), [["Databases---Postgres---CHEMBL---Schemas---public tree node inside browse tree"],["Databases---Postgres---CHEMBL---Schemas---information-schema tree node inside browse tree"]]);
      await session.step(32, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A schema's menu offers the schema view and the table actions", async () => {
      await session.step(35, "When user opens the context menu of Databases---Postgres---CHEMBL---Schemas---public tree node inside browse tree", () => openContextMenu(page, el("Databases---Postgres---CHEMBL---Schemas---public tree node inside browse tree")));
      await session.step(36, "Then the open menu should list \"Browse\"", () => menuLists(page, "Browse"));
      await session.step(37, "And the open menu should list \"Open as table\"", () => menuLists(page, "Open as table"));
      await session.step(38, "And the open menu should list \"New Table...\"", () => menuLists(page, "New Table..."));
      await session.step(39, "And the open menu should list \"Import Table...\"", () => menuLists(page, "Import Table..."));
      await session.step(40, "When user closes the context menu", () => closeContextMenu(page));
      await session.step(41, "Then no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Browse opens the schema view with a box per table", async () => {
      await session.step(44, "When user picks \"Browse\" from the context menu of Databases---Postgres---CHEMBL---Schemas---public tree node inside browse tree", () => pickFromContextMenu(page, "Browse", el("Databases---Postgres---CHEMBL---Schemas---public tree node inside browse tree")));
      await session.step(45, "Then the \"Schema: public\" view should be current", () => viewIsCurrent(page, "Schema: public"));
      await session.step(46, "And \"activities\" schema table should be visible", () => shouldBe(page, el("\"activities\" schema table"), "visible"));
      await session.step(47, "And \"molecule_dictionary\" schema table should be visible", () => shouldBe(page, el("\"molecule_dictionary\" schema table"), "visible"));
      await session.step(48, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(49, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A table box's menu is the table's menu, and Get Top 100 reads the table", async () => {
      await session.step(52, "When user opens the context menu of \"activities\" schema table", () => openContextMenu(page, el("\"activities\" schema table")));
      await session.step(53, "Then the open menu should list \"Get All\"", () => menuLists(page, "Get All"));
      await session.step(54, "And the open menu should list \"Get Top 100\"", () => menuLists(page, "Get Top 100"));
      await session.step(55, "And the open menu should list \"New SQL Query...\"", () => menuLists(page, "New SQL Query..."));
      await session.step(56, "And the open menu should list \"New Visual Query...\"", () => menuLists(page, "New Visual Query..."));
      await session.step(57, "When user picks \"Get Top 100\" from the open menu", () => pickFromOpenMenu(page, "Get Top 100"));
      await session.step(58, "Then the \"activities\" view should be current", () => viewIsCurrent(page, "activities"));
      await session.step(59, "And the table should have 100 rows", () => rowCount(page, 100));
      await session.step(60, "And the table should have a column \"activity_id\"", () => hasColumn(page, "activity_id"));
      await session.step(61, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    run.finish();
  });
});
