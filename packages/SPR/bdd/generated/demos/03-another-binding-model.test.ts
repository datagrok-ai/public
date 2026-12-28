/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/03-another-binding-model.feature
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
import {clickOn, selectIn, shouldContainText, uncheck, videoSaysAt} from '@datagrok-libraries/bdd/bindings/common/steps';
import {valueInRow} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {filterTo} from '@datagrok-libraries/bdd/bindings/platform/data';
import {autostartsCompleted, balloonsClosed, browsePanelClosed, clickViewTab, contextPanelClosed, simpleModeOff, toolboxPaneHidden} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {dropFile} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("3 · SPR in Datagrok", () => {
  const session = feature(test, "features/demos/03-another-binding-model.feature", import.meta.url);
  test("Try another binding model", {tag: ["@guide", "@demo", "@viewport:1920x1080"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And simple mode is off", () => simpleModeOff(page));
    await session.step(12, "And the package autostarts have completed", () => autostartsCompleted(page));
    await session.step(13, "And the workspace is empty", () => emptyWorkspace(page));
    await session.step(14, "And the notification balloons are closed", () => balloonsClosed(page));
    await session.step(15, "And user drops the \"../files/demo-data/antibody-panel/Antibody_Panel_T200.txt\" file of the project onto empty workspace", () => dropFile(page, "../files/demo-data/antibody-panel/Antibody_Panel_T200.txt", el("empty workspace")));
    await session.step(16, "And kinetics state should contain the text \"5 of 5 analytes fitted, 3 with QC flags\"", () => shouldContainText(page, el("kinetics state"), "5 of 5 analytes fitted, 3 with QC flags"));
    await session.step(17, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
    await session.step(18, "And user unchecks \"17\" checkbox in Cycles input in Fit Kinetics dialog", () => uncheck(page, el("\"17\" checkbox in Cycles input in Fit Kinetics dialog")));
    await session.step(19, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
    await session.step(20, "And kinetics state should contain the text \"24/30 cycles\"", () => shouldContainText(page, el("kinetics state"), "24/30 cycles"));
    await session.step(21, "And the toolbox pane is hidden", () => toolboxPaneHidden(page));
    await session.step(22, "And the browse panel is closed", () => browsePanelClosed(page));
    await session.step(23, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(24, "And user filters rows where \"Analyte\" is \"mAb-04\"", () => filterTo(page, "Analyte", "mAb-04"));
    await session.step(25, "When the video says \"mAb-04: a fast and a slow dissociation in the raw data\" at the bottom", () => videoSaysAt(page, "mAb-04: a fast and a slow dissociation in the raw data", "bottom"));
    await session.step(26, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
    await session.step(27, "And user selects \"Heterogeneous ligand\" in Model input in Fit Kinetics dialog", () => selectIn(page, "Heterogeneous ligand", el("Model input in Fit Kinetics dialog")));
    await session.step(28, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
    await session.step(29, "Then kinetics state should contain the text \"2 of 5 analytes fitted\"", () => shouldContainText(page, el("kinetics state"), "2 of 5 analytes fitted"));
    await session.step(30, "When user clicks on the tab of the \"Antibody_Panel_T200 — Kinetics\" view", () => clickViewTab(page, "Antibody_Panel_T200 — Kinetics"));
    await session.step(31, "Given the Kinetics view shows every analyte, and its Cycles table starts at cycle 20", () => demoRows(page, 20));
    await session.step(32, "Then the value of \"Status\" column in row 4 should be \"ok\"", () => valueInRow(page, "Status", 4, "ok"));
    await session.step(33, "When the video says \"mAb-04 now fits two sites. The model applies to the whole run, so judge the other antibodies by their 1:1 fits\" at the bottom", () => videoSaysAt(page, "mAb-04 now fits two sites. The model applies to the whole run, so judge the other antibodies by their 1:1 fits", "bottom"));
    await session.step(34, "And the Home view is open again", () => homeBack(page));
  });
});
