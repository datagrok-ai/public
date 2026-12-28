/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/02-correct-the-fit.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../bindings/elements.js';
import '../../bindings/import-elements.js';
import '../../bindings/kinetics-elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {analyteStatus, demoRows} from '../../bindings/demo-steps.js';
import {emptyWorkspace, homeBack} from '../../bindings/steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, shouldBe, shouldContainText, uncheck, videoSaysAt} from '@datagrok-libraries/bdd/bindings/common/steps';
import {filterTo} from '@datagrok-libraries/bdd/bindings/platform/data';
import {autostartsCompleted, balloonsClosed, browsePanelClosed, clickViewTab, contextPanelClosed, dockViewBeside, simpleModeOff, toolboxPaneHidden} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {dropFile} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("2 · SPR in Datagrok", () => {
  const session = feature(test, "features/demos/02-correct-the-fit.feature", import.meta.url);
  test("Correct the fit", {tag: ["@guide", "@demo", "@viewport:1920x1080"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And simple mode is off", () => simpleModeOff(page));
    await session.step(12, "And the package autostarts have completed", () => autostartsCompleted(page));
    await session.step(13, "And the workspace is empty", () => emptyWorkspace(page));
    await session.step(14, "And the notification balloons are closed", () => balloonsClosed(page));
    await session.step(15, "And user drops the \"../files/demo-data/antibody-panel/Antibody_Panel_T200.txt\" file of the project onto empty workspace", () => dropFile(page, "../files/demo-data/antibody-panel/Antibody_Panel_T200.txt", el("empty workspace")));
    await session.step(16, "And kinetics state should contain the text \"5 of 5 analytes fitted, 3 with QC flags\"", () => shouldContainText(page, el("kinetics state"), "5 of 5 analytes fitted, 3 with QC flags"));
    await session.step(17, "And the toolbox pane is hidden", () => toolboxPaneHidden(page));
    await session.step(18, "And the browse panel is closed", () => browsePanelClosed(page));
    await session.step(19, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(20, "And user drags the tab of the \"Antibody_Panel_T200 — Kinetics\" view to the right side of the \"Antibody_Panel_T200 — Sensorgram\" view", () => dockViewBeside(page, "Antibody_Panel_T200 — Kinetics", "right", "Antibody_Panel_T200 — Sensorgram"));
    await session.step(21, "And user clicks on the tab of the \"Antibody_Panel_T200 — Sensorgram\" view", () => clickViewTab(page, "Antibody_Panel_T200 — Sensorgram"));
    await session.step(22, "And user filters rows where \"Analyte\" is \"mAb-03\"", () => filterTo(page, "Analyte", "mAb-03"));
    await session.step(23, "And the Kinetics view shows every analyte, and its Cycles table starts at cycle 15", () => demoRows(page, 15));
    await session.step(24, "Then the Kinetics table should give \"mAb-03\" the status \"poor_fit\" and a KD of \"3.64\" nM", () => analyteStatus(page, "mAb-03", "poor_fit", "3.64"));
    await session.step(25, "When the video says \"Cycle 17: the measured curve (blue) leaves the fit (black)\" at the bottom", () => videoSaysAt(page, "Cycle 17: the measured curve (blue) leaves the fit (black)", "bottom"));
    await session.step(26, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
    await session.step(27, "Then Fit Kinetics dialog should be visible", () => shouldBe(page, el("Fit Kinetics dialog"), "visible"));
    await session.step(28, "When user unchecks \"17\" checkbox in Cycles input in Fit Kinetics dialog", () => uncheck(page, el("\"17\" checkbox in Cycles input in Fit Kinetics dialog")));
    await session.step(29, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
    await session.step(30, "Then kinetics state should contain the text \"5 of 5 analytes fitted, 2 with QC flags, 24/30 cycles\"", () => shouldContainText(page, el("kinetics state"), "5 of 5 analytes fitted, 2 with QC flags, 24/30 cycles"));
    await session.step(31, "When user drags the tab of the \"Antibody_Panel_T200 — Kinetics\" view to the right side of the \"Antibody_Panel_T200 — Sensorgram\" view", () => dockViewBeside(page, "Antibody_Panel_T200 — Kinetics", "right", "Antibody_Panel_T200 — Sensorgram"));
    await session.step(32, "Given the Kinetics view shows every analyte, and its Cycles table starts at cycle 15", () => demoRows(page, 15));
    await session.step(33, "Then the Kinetics table should give \"mAb-03\" the status \"ok\" and a KD of \"3.10\" nM", () => analyteStatus(page, "mAb-03", "ok", "3.10"));
    await session.step(34, "When the video says \"mAb-03 is now ok: KD goes from 3.64 to 3.10 nM\" at the bottom", () => videoSaysAt(page, "mAb-03 is now ok: KD goes from 3.64 to 3.10 nM", "bottom"));
    await session.step(35, "And the Home view is open again", () => homeBack(page));
  });
});
