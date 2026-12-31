/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/kinetics.feature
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
import {sensorgramColoring} from '../bindings/import-steps.js';
import {cyclesShow} from '../bindings/kinetics-steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, enterInto, selectIn, shouldBe, shouldContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {shouldBeDisabledBecause} from '@datagrok-libraries/bdd/bindings/common/u2-steps';
import {columnSemType, valueInRow} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {rowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {autostartsCompleted, switchView, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {dropFile, openTableViewsExactly} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Kinetics after import", () => {
  const session = feature(test, "features/kinetics.feature", import.meta.url);
  test("Kinetics after import", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 4, page);
    await run.scenario("Dropping a T200 export fits its kinetics without blocking the sensorgram", async () => {
      await session.step(11, "Given user is logged in", () => loggedIn(page));
      await session.step(12, "And the package autostarts have completed", () => autostartsCompleted(page));
      await session.step(13, "When user drops the \"../files/demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt\" file of the project onto workspace view", () => dropFile(page, "../files/demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt", el("workspace view")));
      await session.step(14, "Then the \"Example_T200_Chip1_Channel2 — Sensorgram\" view should be current", () => viewIsCurrent(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(15, "And the sensorgram should be colored by \"Concentration\" on a logarithmic scale", () => sensorgramColoring(page, "Concentration", "logarithmic"));
      await session.step(16, "And kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"));
      await session.step(17, "And the open table views should be exactly \"Example_T200_Chip1_Channel2 Sensorgram, Example_T200_Chip1_Channel2 Wide, Example_T200_Chip1_Channel2 Kinetics\"", () => openTableViewsExactly(page, "Example_T200_Chip1_Channel2 Sensorgram, Example_T200_Chip1_Channel2 Wide, Example_T200_Chip1_Channel2 Kinetics"));
      await session.step(18, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(19, "Then the table should have 1 row", () => rowCount(page, 1));
      await session.step(20, "And the value of \"Analyte\" column in row 1 should be \"AE.A244\"", () => valueInRow(page, "Analyte", 1, "AE.A244"));
      await session.step(21, "And the value of \"Cycles\" column in row 1 should be \"8\"", () => valueInRow(page, "Cycles", 1, "8"));
      await session.step(22, "And \"Sensorgram\" column should have semantic type \"fit\"", () => columnSemType(page, "Sensorgram", "fit"));
      await session.step(23, "And the \"Status\" column of the Cycles table should be \"fitted\" for cycles \"15, 16, 17, 18, 19, 20, 21, 22\"", () => cyclesShow(page, "Status", "fitted", "15, 16, 17, 18, 19, 20, 21, 22"));
    });
    await run.scenario("The Fit Kinetics dialog re-fits with another model", async () => {
      await session.step(26, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(27, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(28, "Then Fit Kinetics dialog should be visible", () => shouldBe(page, el("Fit Kinetics dialog"), "visible"));
      await session.step(29, "When user selects \"1:1 with mass transport\" in Model input in Fit Kinetics dialog", () => selectIn(page, "1:1 with mass transport", el("Model input in Fit Kinetics dialog")));
      await session.step(30, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
      await session.step(31, "Then kinetics state should contain the text \"analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "analyte fitted"));
      await session.step(32, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(33, "Then the value of \"Model\" column in row 1 should be \"1:1 with mass transport\"", () => valueInRow(page, "Model", 1, "1:1 with mass transport"));
    });
    await run.scenario("The dialog keeps OK off while the injection ends before it starts", async () => {
      await session.step(36, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(37, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(38, "And user enters \"-5\" into \"Injection end\" input in Fit Kinetics dialog", () => enterInto(page, "-5", el("\"Injection end\" input in Fit Kinetics dialog")));
      await session.step(39, "Then OK button in Fit Kinetics dialog should be disabled", () => shouldBe(page, el("OK button in Fit Kinetics dialog"), "disabled"));
      await session.step(40, "And Fit Kinetics dialog should contain the text \"The injection must end after it starts\"", () => shouldContainText(page, el("Fit Kinetics dialog"), "The injection must end after it starts"));
      await session.step(41, "When user enters \"180\" into \"Injection end\" input in Fit Kinetics dialog", () => enterInto(page, "180", el("\"Injection end\" input in Fit Kinetics dialog")));
      await session.step(42, "Then OK button in Fit Kinetics dialog should be enabled", () => shouldBe(page, el("OK button in Fit Kinetics dialog"), "enabled"));
      await session.step(43, "When user clicks on CANCEL button in Fit Kinetics dialog", () => clickOn(page, el("CANCEL button in Fit Kinetics dialog")));
      await session.step(44, "Then Fit Kinetics dialog should be absent", () => shouldBe(page, el("Fit Kinetics dialog"), "absent"));
    });
    await run.scenario("The disabled OK button says why it is off", async () => {
      await session.step(47, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(48, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(49, "And user enters \"-5\" into \"Injection end\" input in Fit Kinetics dialog", () => enterInto(page, "-5", el("\"Injection end\" input in Fit Kinetics dialog")));
      await session.step(50, "Then OK button in Fit Kinetics dialog should be disabled because \"The injection must end after it starts\"", () => shouldBeDisabledBecause(page, el("OK button in Fit Kinetics dialog"), "The injection must end after it starts"));
    });
    run.finish();
  });
});
