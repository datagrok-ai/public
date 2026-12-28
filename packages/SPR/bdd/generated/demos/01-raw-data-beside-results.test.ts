/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/01-raw-data-beside-results.feature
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
import {demoRows} from '../../bindings/demo-steps.js';
import {emptyWorkspace, homeBack} from '../../bindings/steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {shouldContainText, videoSaysAt} from '@datagrok-libraries/bdd/bindings/common/steps';
import {filterPasses, filterTo} from '@datagrok-libraries/bdd/bindings/platform/data';
import {autostartsCompleted, balloonsClosed, browsePanelClosed, clickViewTab, contextPanelClosed, dockViewBeside, simpleModeOff, toolboxPaneHidden, viewDockedBeside, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {dropFile} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("1 · SPR in Datagrok", () => {
  const session = feature(test, "features/demos/01-raw-data-beside-results.feature", import.meta.url);
  test("Raw sensorgrams beside the results", {tag: ["@guide", "@demo", "@viewport:1920x1080"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And simple mode is off", () => simpleModeOff(page));
    await session.step(12, "And the package autostarts have completed", () => autostartsCompleted(page));
    await session.step(13, "And the workspace is empty", () => emptyWorkspace(page));
    await session.step(14, "And the notification balloons are closed", () => balloonsClosed(page));
    await session.step(15, "When user drops the \"../files/demo-data/antibody-panel/Antibody_Panel_T200.txt\" file of the project onto empty workspace", () => dropFile(page, "../files/demo-data/antibody-panel/Antibody_Panel_T200.txt", el("empty workspace")));
    await session.step(16, "Then the \"Antibody_Panel_T200 — Sensorgram\" view should be current", () => viewIsCurrent(page, "Antibody_Panel_T200 — Sensorgram"));
    await session.step(17, "And kinetics state should contain the text \"5 of 5 analytes fitted, 3 with QC flags\"", () => shouldContainText(page, el("kinetics state"), "5 of 5 analytes fitted, 3 with QC flags"));
    await session.step(18, "Given the toolbox pane is hidden", () => toolboxPaneHidden(page));
    await session.step(19, "And the browse panel is closed", () => browsePanelClosed(page));
    await session.step(20, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(21, "And the Kinetics view shows every analyte, and its Cycles table starts at cycle 15", () => demoRows(page, 15));
    await session.step(22, "When the video says \"Five antibodies, thirty cycles, all the raw data\" at the bottom", () => videoSaysAt(page, "Five antibodies, thirty cycles, all the raw data", "bottom"));
    await session.step(23, "And user drags the tab of the \"Antibody_Panel_T200 — Kinetics\" view to the right side of the \"Antibody_Panel_T200 — Sensorgram\" view", () => dockViewBeside(page, "Antibody_Panel_T200 — Kinetics", "right", "Antibody_Panel_T200 — Sensorgram"));
    await session.step(24, "Then the \"Antibody_Panel_T200 — Kinetics\" view should be docked right-of the \"Antibody_Panel_T200 — Sensorgram\" view", () => viewDockedBeside(page, "Antibody_Panel_T200 — Kinetics", "right-of", "Antibody_Panel_T200 — Sensorgram"));
    await session.step(25, "Given the Kinetics view shows every analyte, and its Cycles table starts at cycle 15", () => demoRows(page, 15));
    await session.step(26, "When the video says \"Raw data and fitted ka, kd and KD, side by side\" at the bottom", () => videoSaysAt(page, "Raw data and fitted ka, kd and KD, side by side", "bottom"));
    await session.step(27, "And user clicks on the tab of the \"Antibody_Panel_T200 — Sensorgram\" view", () => clickViewTab(page, "Antibody_Panel_T200 — Sensorgram"));
    await session.step(28, "And user filters rows where \"Analyte\" is \"mAb-03\"", () => filterTo(page, "Analyte", "mAb-03"));
    await session.step(29, "Then 5046 rows should pass the filter", () => filterPasses(page, 5046));
    await session.step(30, "When the video says \"mAb-03 is flagged poor_fit. The raw data shows why: one curve collapses\" at the bottom", () => videoSaysAt(page, "mAb-03 is flagged poor_fit. The raw data shows why: one curve collapses", "bottom"));
    await session.step(31, "And the Home view is open again", () => homeBack(page));
  });
});
