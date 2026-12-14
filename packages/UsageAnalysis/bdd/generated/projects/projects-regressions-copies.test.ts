/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/projects/projects-regressions-copies.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [views.projects, GROK-19792]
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
import {clickOn, enterInto, selectIn, shouldBe, shouldHaveValue, visibleCount} from '@datagrok-libraries/bdd/bindings/common/steps';
import {rowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {browsePanelOpen, closeAllViews, dialogCloses, doubleClickOpensProject, noProjectOnServer, openDataset, toolboxPaneShown, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {infoBalloonText} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Projects regressions: two copies of a project saved without renaming", () => {
  const session = feature(test, "features/projects/projects-regressions-copies.feature", import.meta.url);
  test("Projects regressions: two copies of a project saved without renaming", {tag: ["@journey", "@realizes:views.projects", "@known-failure:80", "@realizes:GROK-19792"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 2, page);
    await session.step(26, "Given user is logged in", () => loggedIn(page));
    await session.step(27, "And the browse panel is open", () => browsePanelOpen(page));
    await run.scenario("A project is saved and copied twice without renaming", async () => {
      await session.step(30, "Given no project named \"BDDRegCopy{time}\" is on the server", () => noProjectOnServer(page, session.text("BDDRegCopy{time}")));
      await session.step(31, "And no project named \"Copy of BDDRegCopy{time}\" is on the server", () => noProjectOnServer(page, session.text("Copy of BDDRegCopy{time}")));
      await session.step(32, "And no project named \"Copy of BDDRegCopy{time} (2)\" is on the server", () => noProjectOnServer(page, session.text("Copy of BDDRegCopy{time} (2)")));
      await session.step(33, "And user opens cars dataset", () => openDataset(page, ds("cars")));
      await session.step(34, "When user clicks on Save ribbon item", () => clickOn(page, el("Save ribbon item")));
      await session.step(35, "Then \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Save project\" dialog"), "visible"));
      await session.step(36, "When user enters \"BDDRegCopy{time}\" into Name text input in \"Save project\" dialog", () => enterInto(page, session.text("BDDRegCopy{time}"), el("Name text input in \"Save project\" dialog")));
      await session.step(37, "And user clicks on OK button in \"Save project\" dialog", () => clickOn(page, el("OK button in \"Save project\" dialog")));
      await session.step(38, "Then the \"Save project\" dialog should close", () => dialogCloses(page, "Save project"));
      await session.step(39, "And \"Share BDDRegCopy{time}\" dialog should be visible", () => shouldBe(page, el(session.text("\"Share BDDRegCopy{time}\" dialog")), "visible"));
      await session.step(40, "When user clicks on CANCEL button in \"Share BDDRegCopy{time}\" dialog", () => clickOn(page, el(session.text("CANCEL button in \"Share BDDRegCopy{time}\" dialog"))));
      await session.step(41, "Then the \"Share BDDRegCopy{time}\" dialog should close", () => dialogCloses(page, session.text("Share BDDRegCopy{time}")));
      await session.step(42, "When user clicks on Save ribbon item", () => clickOn(page, el("Save ribbon item")));
      await session.step(43, "Then \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Save project\" dialog"), "visible"));
      await session.step(44, "When user selects \"Save a copy\" in radio input in \"Save project\" dialog", () => selectIn(page, "Save a copy", el("radio input in \"Save project\" dialog")));
      await session.step(45, "Then Name text input in \"Save project\" dialog should have value \"Copy of BDDRegCopy{time}\"", () => shouldHaveValue(page, el("Name text input in \"Save project\" dialog"), session.text("Copy of BDDRegCopy{time}")));
      await session.step(46, "When user clicks on OK button in \"Save project\" dialog", () => clickOn(page, el("OK button in \"Save project\" dialog")));
      await session.step(47, "Then the \"Save project\" dialog should close", () => dialogCloses(page, "Save project"));
      await session.step(48, "And an info balloon containing 'Project \"Copy of BDDRegCopy{time}\" uploaded' should have been shown", () => infoBalloonText(page, session.text("Project \"Copy of BDDRegCopy{time}\" uploaded")));
      await session.step(49, "When user closes all views", () => closeAllViews(page));
      await session.step(50, "And user clicks on Dashboards tree node inside browse tree", () => clickOn(page, el("Dashboards tree node inside browse tree")));
      await session.step(51, "And user enters \"BDDRegCopy{time}\" into gallery search", () => enterInto(page, session.text("BDDRegCopy{time}"), el("gallery search")));
      await session.step(52, "And user clicks on \"Refresh\" icon inside gallery toolbar", () => clickOn(page, el("\"Refresh\" icon inside gallery toolbar")));
      await session.step(53, "And user double-clicks on BDDRegCopy{time} gallery card and the project opens", () => doubleClickOpensProject(page, el(session.text("BDDRegCopy{time} gallery card"))));
      await session.step(54, "Then the \"cars\" view should be current", () => viewIsCurrent(page, "cars"));
      await session.step(55, "And the table should have 30 rows", () => rowCount(page, 30));
      await session.step(56, "Given the toolbox pane is shown", () => toolboxPaneShown(page));
      await session.step(57, "When user clicks on \"scatter plot\" icon in toolbox", () => clickOn(page, el("\"scatter plot\" icon in toolbox")));
      await session.step(58, "Then scatter plot viewer should be visible", () => shouldBe(page, el("scatter plot viewer"), "visible"));
      await session.step(59, "When user clicks on Save ribbon item", () => clickOn(page, el("Save ribbon item")));
      await session.step(60, "Then \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Save project\" dialog"), "visible"));
      await session.step(61, "When user clicks on OK button in \"Save project\" dialog", () => clickOn(page, el("OK button in \"Save project\" dialog")));
      await session.step(62, "Then the \"Save project\" dialog should close", () => dialogCloses(page, "Save project"));
      await session.step(63, "And an info balloon containing 'Project \"BDDRegCopy{time}\" uploaded' should have been shown", () => infoBalloonText(page, session.text("Project \"BDDRegCopy{time}\" uploaded")));
      await session.step(64, "When user clicks on Save ribbon item", () => clickOn(page, el("Save ribbon item")));
      await session.step(65, "Then \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Save project\" dialog"), "visible"));
      await session.step(66, "When user selects \"Save a copy\" in radio input in \"Save project\" dialog", () => selectIn(page, "Save a copy", el("radio input in \"Save project\" dialog")));
      await session.step(67, "And user clicks on OK button in \"Save project\" dialog", () => clickOn(page, el("OK button in \"Save project\" dialog")));
      await session.step(68, "Then the \"Save project\" dialog should close", () => dialogCloses(page, "Save project"));
      await session.step(69, "And an info balloon containing 'Project \"Copy of BDDRegCopy' should have been shown", () => infoBalloonText(page, "Project \"Copy of BDDRegCopy"));
      await session.step(70, "When user closes all views", () => closeAllViews(page));
      await session.step(71, "And user clicks on Dashboards tree node inside browse tree", () => clickOn(page, el("Dashboards tree node inside browse tree")));
      await session.step(72, "And user enters \"BDDRegCopy{time}\" into gallery search", () => enterInto(page, session.text("BDDRegCopy{time}"), el("gallery search")));
      await session.step(73, "And user clicks on \"Refresh\" icon inside gallery toolbar", () => clickOn(page, el("\"Refresh\" icon inside gallery toolbar")));
      await session.step(74, "Then there should be 3 visible gallery card", () => visibleCount(page, 3, el("gallery card")));
    });
    await run.scenario("The second copy saved without renaming gets a name of its own", async () => {
      await session.step(79, "Then \"Copy of BDDRegCopy{time}\" gallery card should be visible", () => shouldBe(page, el(session.text("\"Copy of BDDRegCopy{time}\" gallery card")), "visible"));
      await session.step(80, "And \"Copy of BDDRegCopy{time} (2)\" gallery card should be visible", () => shouldBe(page, el(session.text("\"Copy of BDDRegCopy{time} (2)\" gallery card")), "visible"));
    }, {knownFailure: true, line: 80});
    run.finish();
  });
});
