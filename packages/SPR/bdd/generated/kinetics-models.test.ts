/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/kinetics-models.feature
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
import {fitDone} from '../bindings/kinetics-steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, selectIn, shouldContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnComplete, hasNoColumn, valueInRow} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {autostartsCompleted, switchView} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {dropFile} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Kinetic models beyond 1:1", () => {
  const session = feature(test, "features/kinetics-models.feature", import.meta.url);
  test("Kinetic models beyond 1:1", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 4, page);
    await run.scenario("The 1:1 fit an import starts with has no other model's parameters", async () => {
      await session.step(8, "Given user is logged in", () => loggedIn(page));
      await session.step(9, "And the package autostarts have completed", () => autostartsCompleted(page));
      await session.step(10, "When user drops the \"../files/demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt\" file of the project onto workspace view", () => dropFile(page, "../files/demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt", el("workspace view")));
      await session.step(11, "Then kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"));
      await session.step(12, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(13, "Then the value of \"Model\" column in row 1 should be \"1:1 Langmuir\"", () => valueInRow(page, "Model", 1, "1:1 Langmuir"));
      await session.step(14, "And the table should not have a column \"kc\"", () => hasNoColumn(page, "kc"));
      await session.step(15, "And the table should not have a column \"Rmax bridged\"", () => hasNoColumn(page, "Rmax bridged"));
      await session.step(16, "And the table should not have a column \"KD1 (µg/mL)\"", () => hasNoColumn(page, "KD1 (µg/mL)"));
    });
    await run.scenario("Induced fit adds the rates of the conformational change", async () => {
      await session.step(19, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(20, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(21, "And user selects \"Induced fit\" in Model input in Fit Kinetics dialog", () => selectIn(page, "Induced fit", el("Model input in Fit Kinetics dialog")));
      await session.step(22, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
      await session.step(23, "Then kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"));
      await session.step(24, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(25, "Then the value of \"Model\" column in row 1 should be \"Induced fit\"", () => valueInRow(page, "Model", 1, "Induced fit"));
      await session.step(26, "And \"kc\" column should have no missing values", () => columnComplete(page, "kc"));
      await session.step(27, "And \"krev\" column should have no missing values", () => columnComplete(page, "krev"));
    });
    await run.scenario("Bivalent analyte adds the Rmax of the bridged complex", async () => {
      await session.step(30, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(31, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(32, "And user selects \"Bivalent analyte\" in Model input in Fit Kinetics dialog", () => selectIn(page, "Bivalent analyte", el("Model input in Fit Kinetics dialog")));
      await session.step(33, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
      await session.step(34, "Then kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"));
      await session.step(35, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(36, "Then the value of \"Model\" column in row 1 should be \"Bivalent analyte\"", () => valueInRow(page, "Model", 1, "Bivalent analyte"));
      await session.step(37, "And \"Rmax bridged\" column should have no missing values", () => columnComplete(page, "Rmax bridged"));
      await session.step(38, "And the table should not have a column \"kc\"", () => hasNoColumn(page, "kc"));
    });
    await run.scenario("Heterogeneous ligand reports each site's own constants", async () => {
      await session.step(41, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(42, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(43, "And user selects \"Heterogeneous ligand\" in Model input in Fit Kinetics dialog", () => selectIn(page, "Heterogeneous ligand", el("Model input in Fit Kinetics dialog")));
      await session.step(44, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
      await session.step(45, "Then the kinetics fit should be done within 60 seconds", () => fitDone(page, 60));
      await session.step(46, "And kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"));
      await session.step(47, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(48, "Then the value of \"Model\" column in row 1 should be \"Heterogeneous ligand\"", () => valueInRow(page, "Model", 1, "Heterogeneous ligand"));
      await session.step(49, "And \"KD1 (µg/mL)\" column should have no missing values", () => columnComplete(page, "KD1 (µg/mL)"));
      await session.step(50, "And \"KD2 (µg/mL)\" column should have no missing values", () => columnComplete(page, "KD2 (µg/mL)"));
      await session.step(51, "And \"Site 1 fraction\" column should have no missing values", () => columnComplete(page, "Site 1 fraction"));
    });
    run.finish();
  });
});
