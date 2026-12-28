/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/import-from-share.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../bindings/elements.js';
import '../bindings/import-elements.js';
import '../bindings/kinetics-elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {filesInShareFolder, sensorgramColoring} from '../bindings/import-steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {doubleClickOn, isExpanded, shouldBe, shouldContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnIsCurrentObject} from '@datagrok-libraries/bdd/bindings/platform/data';
import {autostartsCompleted, browsePanelOpen, closeAllViews, contextPanelOpen, contextPanelShows, currentViewShows, refreshBrowse, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noTableLeft, openTableViewsExactly} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Which files of a share open as a sensorgram", () => {
  const session = feature(test, "features/import-from-share.feature", import.meta.url);
  test("Which files of a share open as a sensorgram", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 3, page);
    await run.scenario("A T200 export opens from the share as its sensorgram", async () => {
      await session.step(9, "Given user is logged in", () => loggedIn(page));
      await session.step(10, "And the package autostarts have completed", () => autostartsCompleted(page));
      await session.step(11, "And the files \"fixtures/import-plain-text.txt\" of the project are in the \"bdd-plain-text-{time}\" folder of the SPR share", () => filesInShareFolder(page, "fixtures/import-plain-text.txt", session.text("bdd-plain-text-{time}")));
      await session.step(12, "And the browse panel is open", () => browsePanelOpen(page));
      await session.step(13, "And user refreshes the browse tree", () => refreshBrowse(page));
      await session.step(14, "And Files tree node inside browse tree is expanded", () => isExpanded(page, el("Files tree node inside browse tree")));
      await session.step(15, "And Files---App-Data tree node inside browse tree is expanded", () => isExpanded(page, el("Files---App-Data tree node inside browse tree")));
      await session.step(16, "And SPR app data folder is expanded", () => isExpanded(page, el("SPR app data folder")));
      await session.step(17, "And Files---App-Data---Spr---demo-data tree node inside browse tree is expanded", () => isExpanded(page, el("Files---App-Data---Spr---demo-data tree node inside browse tree")));
      await session.step(18, "And Files---App-Data---Spr---demo-data---biacore-t200 tree node inside browse tree is expanded", () => isExpanded(page, el("Files---App-Data---Spr---demo-data---biacore-t200 tree node inside browse tree")));
      await session.step(19, "When user double-clicks on Files---App-Data---Spr---demo-data---biacore-t200---Example_T200_Chip1_Channel2.txt tree node inside browse tree", () => doubleClickOn(page, el("Files---App-Data---Spr---demo-data---biacore-t200---Example_T200_Chip1_Channel2.txt tree node inside browse tree")));
      await session.step(20, "Then the \"Example_T200_Chip1_Channel2 — Sensorgram\" view should be current", () => viewIsCurrent(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(21, "And the sensorgram should be colored by \"Concentration\" on a logarithmic scale", () => sensorgramColoring(page, "Concentration", "logarithmic"));
      await session.step(22, "And kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"));
      await session.step(23, "And layout ribbon should be absent", () => shouldBe(page, el("layout ribbon"), "absent"));
      await session.step(24, "And the open table views should be exactly \"Example_T200_Chip1_Channel2 Sensorgram, Example_T200_Chip1_Channel2 Wide, Example_T200_Chip1_Channel2 Kinetics\"", () => openTableViewsExactly(page, "Example_T200_Chip1_Channel2 Sensorgram, Example_T200_Chip1_Channel2 Wide, Example_T200_Chip1_Channel2 Kinetics"));
    });
    await run.scenario("A CSV that is no Biacore export opens as a plain table", async () => {
      await session.step(27, "When user closes all views", () => closeAllViews(page));
      await session.step(28, "And the browse panel is open", () => browsePanelOpen(page));
      await session.step(29, "Given Files---App-Data---Spr---demo-data---synthetic tree node inside browse tree is expanded", () => isExpanded(page, el("Files---App-Data---Spr---demo-data---synthetic tree node inside browse tree")));
      await session.step(30, "When user double-clicks on Files---App-Data---Spr---demo-data---synthetic---synthetic-clean-1to1.csv tree node inside browse tree", () => doubleClickOn(page, el("Files---App-Data---Spr---demo-data---synthetic---synthetic-clean-1to1.csv tree node inside browse tree")));
      await session.step(31, "Then the open table views should be exactly \"synthetic-clean-1to1\"", () => openTableViewsExactly(page, "synthetic-clean-1to1"));
      await session.step(32, "And kinetics state should be absent", () => shouldBe(page, el("kinetics state"), "absent"));
      await session.step(33, "And layout ribbon should be absent", () => shouldBe(page, el("layout ribbon"), "absent"));
      await session.step(34, "Given the context panel is open", () => contextPanelOpen(page));
      await session.step(35, "And the \"Response\" column is the current object", () => columnIsCurrentObject(page, "Response"));
      await session.step(36, "Then the context panel should show \"Response\"", () => contextPanelShows(page, "Response"));
      await session.step(37, "And \"Stats\" pane in context panel should be visible", () => shouldBe(page, el("\"Stats\" pane in context panel"), "visible"));
      await session.step(38, "And \"SPR Layout\" pane in context panel should be absent", () => shouldBe(page, el("\"SPR Layout\" pane in context panel"), "absent"));
    });
    await run.scenario("A TXT that is no Biacore export opens as text", async () => {
      await session.step(41, "When user closes all views", () => closeAllViews(page));
      await session.step(42, "And the browse panel is open", () => browsePanelOpen(page));
      await session.step(43, "Given Files---App-Data---Spr---bdd-plain-text-{time} tree node inside browse tree is expanded", () => isExpanded(page, el(session.text("Files---App-Data---Spr---bdd-plain-text-{time} tree node inside browse tree"))));
      await session.step(44, "When user double-clicks on Files---App-Data---Spr---bdd-plain-text-{time}---import-plain-text.txt tree node inside browse tree", () => doubleClickOn(page, el(session.text("Files---App-Data---Spr---bdd-plain-text-{time}---import-plain-text.txt tree node inside browse tree"))));
      await session.step(45, "Then the \"import-plain-text.txt\" view should be current", () => viewIsCurrent(page, "import-plain-text.txt"));
      await session.step(46, "And the current view should show the text \"Assay notes\"", () => currentViewShows(page, "Assay notes"));
      await session.step(47, "And no table should be left in the workspace", () => noTableLeft(page));
      await session.step(48, "And kinetics state should be absent", () => shouldBe(page, el("kinetics state"), "absent"));
    });
    run.finish();
  });
});
