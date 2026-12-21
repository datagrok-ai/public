/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/projects/projects-regressions-derived.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [views.projects, GROK-19580]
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
import {clickOn, doubleClickOn, enterInto, fileDownloaded, isExpanded, shouldBe, textAreaContains, watchDownloads} from '@datagrok-libraries/bdd/bindings/common/steps';
import {browsePanelOpen, closeAllViews, dialogCloses, noProjectOnServer, savedWithDataSync, toolboxPaneShown, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {clearSavedParameters} from '@datagrok-libraries/bdd/bindings/tiers/viewers/pivot-table';
import {clickArea, noBalloons, pickFromContextMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Projects regressions: a data-sync project with a published pivot saved as a zip", () => {
  const session = feature(test, "features/projects/projects-regressions-derived.feature", import.meta.url);
  test("A data-sync project with a published pivot is saved as a zip from the gallery", {tag: ["@realizes:views.projects", "@realizes:GROK-19580"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(25, "Given user is logged in", () => loggedIn(page));
    await session.step(26, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(30, "Given no project named \"BDDRegZip{time}\" is on the server", () => noProjectOnServer(page, session.text("BDDRegZip{time}")));
    await session.step(31, "And user clears the saved pivot table parameters", () => clearSavedParameters(page));
    await session.step(32, "Given the browse panel is open", () => browsePanelOpen(page));
    await session.step(33, "Given Files tree node inside browse tree is expanded", () => isExpanded(page, el("Files tree node inside browse tree")));
    await session.step(34, "And Files---Demo tree node inside browse tree is expanded", () => isExpanded(page, el("Files---Demo tree node inside browse tree")));
    await session.step(35, "When user double-clicks Files---Demo---demog-1000.csv tree node inside browse tree", () => doubleClickOn(page, el("Files---Demo---demog-1000.csv tree node inside browse tree")));
    await session.step(36, "Then the \"demog-1000\" view should be current", () => viewIsCurrent(page, "demog-1000"));
    await session.step(37, "Given the toolbox pane is shown", () => toolboxPaneShown(page));
    await session.step(38, "When user clicks on \"pivot table\" icon in toolbox", () => clickOn(page, el("\"pivot table\" icon in toolbox")));
    await session.step(39, "Then pivot table viewer should be visible", () => shouldBe(page, el("pivot table viewer"), "visible"));
    await session.step(40, "When user clicks on the \"add to workspace\" area of pivot table viewer", () => clickArea(page, "add to workspace", el("pivot table viewer")));
    await session.step(41, "Then the \"demog-1000 aggregation\" view should be current", () => viewIsCurrent(page, "demog-1000 aggregation"));
    await session.step(42, "When user clicks on Save ribbon item", () => clickOn(page, el("Save ribbon item")));
    await session.step(43, "Then \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Save project\" dialog"), "visible"));
    await session.step(44, "And \"Creation script\" button in \"demog-1000\" project table in \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Creation script\" button in \"demog-1000\" project table in \"Save project\" dialog"), "visible"));
    await session.step(45, "And Data sync switch in \"demog-1000\" project table in \"Save project\" dialog should be checked", () => shouldBe(page, el("Data sync switch in \"demog-1000\" project table in \"Save project\" dialog"), "checked"));
    await session.step(46, "And Data sync switch in \"demog-1000 aggregation\" project table in \"Save project\" dialog should be checked", () => shouldBe(page, el("Data sync switch in \"demog-1000 aggregation\" project table in \"Save project\" dialog"), "checked"));
    await session.step(47, "When user clicks on \"Creation script\" button in \"demog-1000 aggregation\" project table in \"Save project\" dialog", () => clickOn(page, el("\"Creation script\" button in \"demog-1000 aggregation\" project table in \"Save project\" dialog")));
    await session.step(48, "Then the text area of \"demog-1000 aggregation\" project table in \"Save project\" dialog should contain \"Aggregate(\"", () => textAreaContains(page, el("\"demog-1000 aggregation\" project table in \"Save project\" dialog"), "Aggregate("));
    await session.step(49, "When user enters \"BDDRegZip{time}\" into Name text input in \"Save project\" dialog", () => enterInto(page, session.text("BDDRegZip{time}"), el("Name text input in \"Save project\" dialog")));
    await session.step(50, "And user clicks on OK button in \"Save project\" dialog", () => clickOn(page, el("OK button in \"Save project\" dialog")));
    await session.step(51, "Then the \"Save project\" dialog should close", () => dialogCloses(page, "Save project"));
    await session.step(52, "And \"Share BDDRegZip{time}\" dialog should be visible", () => shouldBe(page, el(session.text("\"Share BDDRegZip{time}\" dialog")), "visible"));
    await session.step(53, "And the \"demog-1000 aggregation\" table of the \"BDDRegZip{time}\" project should be saved with data sync", () => savedWithDataSync(page, "demog-1000 aggregation", session.text("BDDRegZip{time}")));
    await session.step(54, "When user clicks on CANCEL button in \"Share BDDRegZip{time}\" dialog", () => clickOn(page, el(session.text("CANCEL button in \"Share BDDRegZip{time}\" dialog"))));
    await session.step(55, "Then the \"Share BDDRegZip{time}\" dialog should close", () => dialogCloses(page, session.text("Share BDDRegZip{time}")));
    await session.step(56, "When user closes all views", () => closeAllViews(page));
    await session.step(57, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(58, "And user clicks on Dashboards tree node inside browse tree", () => clickOn(page, el("Dashboards tree node inside browse tree")));
    await session.step(59, "And user enters \"BDDRegZip{time}\" into gallery search", () => enterInto(page, session.text("BDDRegZip{time}"), el("gallery search")));
    await session.step(60, "And user clicks on \"Refresh\" icon inside gallery toolbar", () => clickOn(page, el("\"Refresh\" icon inside gallery toolbar")));
    await session.step(61, "Given user watches downloads", () => watchDownloads(page));
    await session.step(62, "When user picks \"Save as Zip\" from the context menu of BDDRegZip{time} gallery card", () => pickFromContextMenu(page, "Save as Zip", el(session.text("BDDRegZip{time} gallery card"))));
    await session.step(63, "Then a file \"BDDRegZip{time}.zip\" should have been downloaded", () => fileDownloaded(page, session.text("BDDRegZip{time}.zip")));
    await session.step(64, "And no error or warning balloon should have been shown", () => noBalloons(page));
  });
});
