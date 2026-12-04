/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/samples-in-browse.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clearField, clickOn, doubleClickOn, isExpanded, shouldBe, shouldContainText, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {rowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {browsePanelOpen, closeAllViews, closeCurrentView, currentViewType, doubleClickOpensProject, standReachesConnection, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noBalloons, noErrors, readingIs} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Samples in Browse", () => {
  const session = feature(test, "features/samples-in-browse.feature", import.meta.url);
  test("Samples in Browse", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 3, page);
    await session.step(17, "Given user is logged in", () => loggedIn(page));
    await session.step(18, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(19, "And Platform tree node inside browse tree is expanded", () => isExpanded(page, el("Platform tree node inside browse tree")));
    await session.step(20, "And Platform---Functions tree node inside browse tree is expanded", () => isExpanded(page, el("Platform---Functions tree node inside browse tree")));
    await run.scenario("A sample script opens from the Scripts gallery in the script editor", async () => {
      await session.step(23, "When user clicks on Platform---Functions---Scripts tree node inside browse tree", () => clickOn(page, el("Platform---Functions---Scripts tree node inside browse tree")));
      await session.step(24, "Then the \"Scripts\" view should be current", () => viewIsCurrent(page, "Scripts"));
      await session.step(25, "When user types \"cars\" into gallery search", () => typeInto(page, "cars", el("gallery search")));
      await session.step(26, "And user double-clicks on \"cars\" gallery card", () => doubleClickOn(page, el("\"cars\" gallery card")));
      await session.step(27, "Then the current view should be a ScriptView view", () => currentViewType(page, "ScriptView"));
      await session.step(28, "And the \"cars\" view should be current", () => viewIsCurrent(page, "cars"));
      await session.step(29, "And code editor should contain the text \"//language: javascript\"", () => shouldContainText(page, el("code editor"), "//language: javascript"));
      await session.step(30, "And code editor should contain the text \"mpgPerCylinder = mpg / cyl;\"", () => shouldContainText(page, el("code editor"), "mpgPerCylinder = mpg / cyl;"));
      await session.step(31, "When user closes the current view", () => closeCurrentView(page));
      await session.step(32, "Then the \"Scripts\" view should be current", () => viewIsCurrent(page, "Scripts"));
      await session.step(33, "When user clears gallery search", () => clearField(page, el("gallery search")));
      await session.step(34, "Then no errors should have been logged", () => noErrors(page));
      await session.step(35, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    await run.scenario("A sample project opens from the Dashboards gallery into its table view", async () => {
      await session.step(38, "When user clicks on Dashboards tree node inside browse tree", () => clickOn(page, el("Dashboards tree node inside browse tree")));
      await session.step(39, "Then the \"Projects\" view should be current", () => viewIsCurrent(page, "Projects"));
      await session.step(40, "When user types \"it-network\" into gallery search", () => typeInto(page, "it-network", el("gallery search")));
      await session.step(41, "And user double-clicks on \"it-network\" gallery card and the project opens", () => doubleClickOpensProject(page, el("\"it-network\" gallery card")));
      await session.step(42, "Then the \"corp_net\" view should be current", () => viewIsCurrent(page, "corp_net"));
      await session.step(43, "And the current view should be a TableView view", () => currentViewType(page, "TableView"));
      await session.step(44, "And the table should have 64 rows", () => rowCount(page, 64));
      await session.step(45, "And the \"rows\" reading of grid should be 64", () => readingIs(page, "rows", el("grid"), 64));
      await session.step(46, "And network diagram viewer should be visible", () => shouldBe(page, el("network diagram viewer"), "visible"));
      await session.step(47, "And no errors should have been logged", () => noErrors(page));
      await session.step(48, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(49, "When user closes all views", () => closeAllViews(page));
      await session.step(50, "And user clicks on Dashboards tree node inside browse tree", () => clickOn(page, el("Dashboards tree node inside browse tree")));
      await session.step(51, "Then the \"Projects\" view should be current", () => viewIsCurrent(page, "Projects"));
      await session.step(52, "When user clears gallery search", () => clearField(page, el("gallery search")));
      await session.step(53, "Then no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A sample query opens from the Queries gallery in the query editor and runs there", async () => {
      await session.step(56, "When user clicks on Platform---Functions---Queries tree node inside browse tree", () => clickOn(page, el("Platform---Functions---Queries tree node inside browse tree")));
      await session.step(57, "Then the \"Queries\" view should be current", () => viewIsCurrent(page, "Queries"));
      await session.step(58, "When user types \"postgres employees\" into gallery search", () => typeInto(page, "postgres employees", el("gallery search")));
      await session.step(59, "And user double-clicks on \"postgres employees\" gallery card", () => doubleClickOn(page, el("\"postgres employees\" gallery card")));
      await session.step(60, "Then the current view should be a DataQueryView view", () => currentViewType(page, "DataQueryView"));
      await session.step(61, "And the \"postgres employees\" view should be current", () => viewIsCurrent(page, "postgres employees"));
      await session.step(62, "And code editor should contain the text \"--connection: PostgresNorthwind\"", () => shouldContainText(page, el("code editor"), "--connection: PostgresNorthwind"));
      await session.step(63, "And code editor should contain the text \"select * from employees\"", () => shouldContainText(page, el("code editor"), "select * from employees"));
      await session.step(64, "Given the stand can reach the database of the \"Samples:PostgresNorthwind\" connection", () => standReachesConnection(page, "Samples:PostgresNorthwind"));
      await session.step(65, "When user clicks on play icon", () => clickOn(page, el("play icon")));
      await session.step(66, "Then grid should be visible", () => shouldBe(page, el("grid"), "visible"));
      await session.step(67, "And the \"rows\" reading of grid should be 9", () => readingIs(page, "rows", el("grid"), 9));
      await session.step(68, "When user closes the current view", () => closeCurrentView(page));
      await session.step(69, "Then the \"Queries\" view should be current", () => viewIsCurrent(page, "Queries"));
      await session.step(70, "When user clears gallery search", () => clearField(page, el("gallery search")));
      await session.step(71, "Then no errors should have been logged", () => noErrors(page));
      await session.step(72, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    run.finish();
  });
});
