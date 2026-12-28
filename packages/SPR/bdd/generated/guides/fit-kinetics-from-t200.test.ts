/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/guides/fit-kinetics-from-t200.feature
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
import {emptyWorkspace, homeBack} from '../../bindings/steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, shouldBe, shouldContainText, uncheck} from '@datagrok-libraries/bdd/bindings/common/steps';
import {hasColumn, valueInRow} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {autostartsCompleted, clickViewTab, simpleModeOff, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {dropFile} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Fit SPR kinetics from a Biacore export", () => {
  const session = feature(test, "features/guides/fit-kinetics-from-t200.feature", import.meta.url);
  test("Drop a T200 export, read its kinetics, and re-fit without its noisiest cycle", {tag: ["@guide"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And simple mode is off", () => simpleModeOff(page));
    await session.step(12, "And the package autostarts have completed", () => autostartsCompleted(page));
    await session.step(13, "And the workspace is empty", () => emptyWorkspace(page));
    await session.step(15, "When user drops the \"../files/demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt\" file of the project onto empty workspace", () => dropFile(page, "../files/demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt", el("empty workspace")), undefined, "Drop the T200 export onto Datagrok");
    await session.step(16, "Then the \"Example_T200_Chip1_Channel2 — Sensorgram\" view should be current", () => viewIsCurrent(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
    await session.step(18, "And kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"), undefined, "Crux fits the kinetics in the background");
    await session.step(20, "When user clicks on the tab of the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => clickViewTab(page, "Example_T200_Chip1_Channel2 — Kinetics"), undefined, "Open the Kinetics view");
    await session.step(22, "Then the value of \"Model\" column in row 1 should be \"1:1 Langmuir\"", () => valueInRow(page, "Model", 1, "1:1 Langmuir"), undefined, "One row per analyte, fitted 1:1 Langmuir");
    await session.step(24, "And the table should have a column \"KD (µg/mL)\"", () => hasColumn(page, "KD (µg/mL)"), undefined, "ka, kd, KD and Rmax, with the measured and fitted curves in the Sensorgram cell");
    await session.step(26, "And Cycles grid should be visible", () => shouldBe(page, el("Cycles grid"), "visible"), undefined, "Below it, the Cycles table: every injection and its fit");
    await session.step(28, "When user clicks on the tab of the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => clickViewTab(page, "Example_T200_Chip1_Channel2 — Sensorgram"), undefined, "Back to the sensorgram");
    await session.step(29, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
    await session.step(30, "Then Fit Kinetics dialog should be visible", () => shouldBe(page, el("Fit Kinetics dialog"), "visible"));
    await session.step(32, "When user unchecks \"15\" checkbox in Cycles input in Fit Kinetics dialog", () => uncheck(page, el("\"15\" checkbox in Cycles input in Fit Kinetics dialog")), undefined, "Leave out cycle 15, the lowest-concentration and noisiest one");
    await session.step(33, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
    await session.step(35, "Then kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"), undefined, "The fit runs again without it");
    await session.step(37, "When user clicks on the tab of the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => clickViewTab(page, "Example_T200_Chip1_Channel2 — Kinetics"), undefined, "Open the re-fitted Kinetics view");
    await session.step(39, "Then the value of \"Cycles\" column in row 1 should be \"7\"", () => valueInRow(page, "Cycles", 1, "7"), undefined, "The analyte is now fitted over 7 cycles");
    await session.step(40, "And the Home view is open again", () => homeBack(page));
  });
});
