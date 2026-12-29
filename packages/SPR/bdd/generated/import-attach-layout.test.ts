/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/import-attach-layout.feature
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
import {filesInShareFolder, importWarned, sensorgramColoring} from '../bindings/import-steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, doubleClickOn, expand, isExpanded, shouldBe, shouldContainText, shouldHaveText, uploadThrough} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnIsCurrentObject} from '@datagrok-libraries/bdd/bindings/platform/data';
import {autostartsCompleted, browsePanelOpen, contextPanelOpen, refreshBrowse, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {openTableViewsExactly} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Attach a layout to a Biacore X100 export", () => {
  const session = feature(test, "features/import-attach-layout.feature", import.meta.url);
  test("Attach a layout to a Biacore X100 export", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 4, page);
    await run.scenario("An export with no layout beside it opens and says what is missing", async () => {
      await session.step(10, "Given user is logged in", () => loggedIn(page));
      await session.step(11, "And the package autostarts have completed", () => autostartsCompleted(page));
      await session.step(12, "And the files \"../files/demo-data/biacore-x100/FC2-1_MCK.csv\" of the project are in the \"bdd-no-layout-{time}\" folder of the SPR share", () => filesInShareFolder(page, "../files/demo-data/biacore-x100/FC2-1_MCK.csv", session.text("bdd-no-layout-{time}")));
      await session.step(13, "And the browse panel is open", () => browsePanelOpen(page));
      await session.step(14, "And user refreshes the browse tree", () => refreshBrowse(page));
      await session.step(15, "And Files tree node inside browse tree is expanded", () => isExpanded(page, el("Files tree node inside browse tree")));
      await session.step(16, "And Files---App-Data tree node inside browse tree is expanded", () => isExpanded(page, el("Files---App-Data tree node inside browse tree")));
      await session.step(17, "And SPR app data folder is expanded", () => isExpanded(page, el("SPR app data folder")));
      await session.step(18, "And Files---App-Data---Spr---bdd-no-layout-{time} tree node inside browse tree is expanded", () => isExpanded(page, el(session.text("Files---App-Data---Spr---bdd-no-layout-{time} tree node inside browse tree"))));
      await session.step(19, "When user double-clicks on Files---App-Data---Spr---bdd-no-layout-{time}---FC2-1_MCK.csv tree node inside browse tree", () => doubleClickOn(page, el(session.text("Files---App-Data---Spr---bdd-no-layout-{time}---FC2-1_MCK.csv tree node inside browse tree"))));
      await session.step(20, "Then the \"FC2-1_MCK — Sensorgram\" view should be current", () => viewIsCurrent(page, "FC2-1_MCK — Sensorgram"));
      await session.step(21, "And the SPR import should have warned \"No XLSX files found in\"", () => importWarned(page, "No XLSX files found in"));
      await session.step(22, "And layout ribbon should contain the text \"No layout attached\"", () => shouldContainText(page, el("layout ribbon"), "No layout attached"));
      await session.step(23, "And kinetics state should contain the text \"No cycle has a concentration: attach a layout first\"", () => shouldContainText(page, el("kinetics state"), "No cycle has a concentration: attach a layout first"));
      await session.step(24, "And the SPR import should have warned \"kinetics not fitted\"", () => importWarned(page, "kinetics not fitted"));
      await session.step(25, "And the open table views should be exactly \"FC2-1_MCK Sensorgram, FC2-1_MCK Wide\"", () => openTableViewsExactly(page, "FC2-1_MCK Sensorgram, FC2-1_MCK Wide"));
    });
    await run.scenario("Without concentrations the sensorgram is colored by cycle", async () => {
      await session.step(28, "Then the sensorgram should be colored by \"Cycle\" on a linear scale", () => sensorgramColoring(page, "Cycle", "linear"));
    });
    await run.scenario("The SPR Layout pane of a sensorgram column says that no layout is attached", async () => {
      await session.step(31, "Given the context panel is open", () => contextPanelOpen(page));
      await session.step(32, "And the \"Response\" column is the current object", () => columnIsCurrentObject(page, "Response"));
      await session.step(33, "When user expands \"SPR Layout\" pane in context panel", () => expand(page, el("\"SPR Layout\" pane in context panel")));
      await session.step(34, "Then \"SPR Layout\" pane in context panel should contain the text \"No layout attached\"", () => shouldContainText(page, el("\"SPR Layout\" pane in context panel"), "No layout attached"));
      await session.step(35, "And \"Attach layout...\" button in \"SPR Layout\" pane in context panel should be visible", () => shouldBe(page, el("\"Attach layout...\" button in \"SPR Layout\" pane in context panel"), "visible"));
    });
    await run.scenario("Attaching the layout fills the concentrations and offers the re-fit", async () => {
      await session.step(38, "When user uploads \"../files/demo-data/biacore-x100/MCK_layout.xlsx\" through \"Attach layout...\" button in layout ribbon", () => uploadThrough(page, "../files/demo-data/biacore-x100/MCK_layout.xlsx", el("\"Attach layout...\" button in layout ribbon")));
      await session.step(39, "Then layout ribbon should contain the text \"Layout: MCK_layout.xlsx — 3 analytes, 26/27 cycles\"", () => shouldContainText(page, el("layout ribbon"), "Layout: MCK_layout.xlsx — 3 analytes, 26/27 cycles"));
      await session.step(40, "And \"SPR Layout\" pane in context panel should contain the text \"Layout: MCK_layout.xlsx — 3 analytes, 26/27 cycles\"", () => shouldContainText(page, el("\"SPR Layout\" pane in context panel"), "Layout: MCK_layout.xlsx — 3 analytes, 26/27 cycles"));
      await session.step(41, "And the sensorgram should be colored by \"Concentration\" on a linear scale", () => sensorgramColoring(page, "Concentration", "linear"));
      await session.step(42, "And kinetics state should contain the text \"the layout changed, re-fit needed\"", () => shouldContainText(page, el("kinetics state"), "the layout changed, re-fit needed"));
      await session.step(43, "And Fit Kinetics button should have the text \"Re-fit\"", () => shouldHaveText(page, el("Fit Kinetics button"), "Re-fit"));
      await session.step(44, "When user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(45, "Then kinetics state should contain the text \"3 of 3 analytes fitted\"", () => shouldContainText(page, el("kinetics state"), "3 of 3 analytes fitted"));
      await session.step(46, "And the open table views should be exactly \"FC2-1_MCK Sensorgram, FC2-1_MCK Wide, FC2-1_MCK Kinetics\"", () => openTableViewsExactly(page, "FC2-1_MCK Sensorgram, FC2-1_MCK Wide, FC2-1_MCK Kinetics"));
    });
    run.finish();
  });
});
