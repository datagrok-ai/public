/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/kinetics-fit-options.feature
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
import {cyclesShareRmax, cyclesShow} from '../bindings/kinetics-steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {check, clearField, clickOn, enterInto, selectIn, shouldBe, shouldContainText, shouldHaveValue, shouldNotContainText, uncheck} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnComplete, columnIncomplete, displayedInRowOfTable, valueInRow} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {autostartsCompleted, switchView} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {dropFile, openTableViewsExactly} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Options of the Fit Kinetics dialog", () => {
  const session = feature(test, "features/kinetics-fit-options.feature", import.meta.url);
  test("Options of the Fit Kinetics dialog", {tag: ["@journey", "@known-failure:127"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 11, page);
    await run.scenario("The dialog opens with the options the import fitted with", async () => {
      await session.step(9, "Given user is logged in", () => loggedIn(page));
      await session.step(10, "And the package autostarts have completed", () => autostartsCompleted(page));
      await session.step(11, "When user drops the \"../files/demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt\" file of the project onto workspace view", () => dropFile(page, "../files/demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt", el("workspace view")));
      await session.step(12, "Then kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"));
      await session.step(13, "When user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(14, "Then Model input in Fit Kinetics dialog should have the value \"1:1 Langmuir\"", () => shouldHaveValue(page, el("Model input in Fit Kinetics dialog"), "1:1 Langmuir"));
      await session.step(15, "And Fit input in Fit Kinetics dialog should have the value \"Association and dissociation\"", () => shouldHaveValue(page, el("Fit input in Fit Kinetics dialog"), "Association and dissociation"));
      await session.step(16, "And \"Shared Rmax\" input in Fit Kinetics dialog should be unchecked", () => shouldBe(page, el("\"Shared Rmax\" input in Fit Kinetics dialog"), "unchecked"));
      await session.step(17, "And \"95% intervals\" input in Fit Kinetics dialog should be checked", () => shouldBe(page, el("\"95% intervals\" input in Fit Kinetics dialog"), "checked"));
      await session.step(18, "And \"Subtract blanks\" input in Fit Kinetics dialog should be checked", () => shouldBe(page, el("\"Subtract blanks\" input in Fit Kinetics dialog"), "checked"));
      await session.step(19, "And \"Injection start\" input in Fit Kinetics dialog should have the value \"0\"", () => shouldHaveValue(page, el("\"Injection start\" input in Fit Kinetics dialog"), "0"));
      await session.step(20, "And \"Data end\" input in Fit Kinetics dialog should have the value \"\"", () => shouldHaveValue(page, el("\"Data end\" input in Fit Kinetics dialog"), ""));
      await session.step(21, "And Cycles input in Fit Kinetics dialog should contain the text \"8 of 8\"", () => shouldContainText(page, el("Cycles input in Fit Kinetics dialog"), "8 of 8"));
      await session.step(22, "When user clicks on CANCEL button in Fit Kinetics dialog", () => clickOn(page, el("CANCEL button in Fit Kinetics dialog")));
      await session.step(23, "Then Fit Kinetics dialog should be absent", () => shouldBe(page, el("Fit Kinetics dialog"), "absent"));
    });
    await run.scenario("The injection end reads as the export gives it", async () => {
      await session.step(26, "When user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(27, "Then \"Injection end\" input in Fit Kinetics dialog should have the value \"180.14\"", () => shouldHaveValue(page, el("\"Injection end\" input in Fit Kinetics dialog"), "180.14"));
      await session.step(28, "When user clicks on CANCEL button in Fit Kinetics dialog", () => clickOn(page, el("CANCEL button in Fit Kinetics dialog")));
      await session.step(29, "Then Fit Kinetics dialog should be absent", () => shouldBe(page, el("Fit Kinetics dialog"), "absent"));
    });
    await run.scenario("No cycle selected keeps OK off and says so", async () => {
      await session.step(32, "When user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(33, "And user unchecks all cycles checkbox", () => uncheck(page, el("all cycles checkbox")));
      await session.step(34, "Then OK button in Fit Kinetics dialog should be disabled", () => shouldBe(page, el("OK button in Fit Kinetics dialog"), "disabled"));
      await session.step(35, "And Fit Kinetics dialog should contain the text \"Choose at least one cycle\"", () => shouldContainText(page, el("Fit Kinetics dialog"), "Choose at least one cycle"));
      await session.step(36, "When user checks \"15\" checkbox in Cycles input in Fit Kinetics dialog", () => check(page, el("\"15\" checkbox in Cycles input in Fit Kinetics dialog")));
      await session.step(37, "Then OK button in Fit Kinetics dialog should be enabled", () => shouldBe(page, el("OK button in Fit Kinetics dialog"), "enabled"));
      await session.step(38, "And Fit Kinetics dialog should not contain the text \"Choose at least one cycle\"", () => shouldNotContainText(page, el("Fit Kinetics dialog"), "Choose at least one cycle"));
      await session.step(39, "When user clicks on CANCEL button in Fit Kinetics dialog", () => clickOn(page, el("CANCEL button in Fit Kinetics dialog")));
      await session.step(40, "Then Fit Kinetics dialog should be absent", () => shouldBe(page, el("Fit Kinetics dialog"), "absent"));
    });
    await run.scenario("Turning the 95% intervals off leaves them out of the table", async () => {
      await session.step(43, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(44, "Then \"KD (µg/mL) 95% low\" column should have no missing values", () => columnComplete(page, "KD (µg/mL) 95% low"));
      await session.step(45, "And \"KD (µg/mL) 95% high\" column should have no missing values", () => columnComplete(page, "KD (µg/mL) 95% high"));
      await session.step(46, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(47, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(48, "And user unchecks \"95% intervals\" input in Fit Kinetics dialog", () => uncheck(page, el("\"95% intervals\" input in Fit Kinetics dialog")));
      await session.step(49, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
      await session.step(50, "Then kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"));
      await session.step(51, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(52, "Then \"KD (µg/mL) 95% low\" column should have missing values", () => columnIncomplete(page, "KD (µg/mL) 95% low"));
      await session.step(53, "And \"KD (µg/mL) 95% high\" column should have missing values", () => columnIncomplete(page, "KD (µg/mL) 95% high"));
      await session.step(54, "And \"KD (µg/mL)\" column should have no missing values", () => columnComplete(page, "KD (µg/mL)"));
    });
    await run.scenario("Shared Rmax fits one Rmax for all the cycles of an analyte", async () => {
      await session.step(57, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(58, "Then the fitted cycles of the Cycles table should have different Rmax", () => cyclesShareRmax(page, "different"));
      await session.step(59, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(60, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(61, "And user checks \"Shared Rmax\" input in Fit Kinetics dialog", () => check(page, el("\"Shared Rmax\" input in Fit Kinetics dialog")));
      await session.step(62, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
      await session.step(63, "Then kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"));
      await session.step(64, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(65, "Then the fitted cycles of the Cycles table should have one Rmax", () => cyclesShareRmax(page, "one"));
    });
    await run.scenario("An excluded cycle stays in the Cycles table, marked excluded", async () => {
      await session.step(68, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(69, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(70, "And user unchecks \"21\" checkbox in Cycles input in Fit Kinetics dialog", () => uncheck(page, el("\"21\" checkbox in Cycles input in Fit Kinetics dialog")));
      await session.step(71, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
      await session.step(72, "Then kinetics state should contain the text \"7/8 cycles\"", () => shouldContainText(page, el("kinetics state"), "7/8 cycles"));
      await session.step(73, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(74, "Then the \"Status\" column of the Cycles table should be \"excluded\" for cycles \"21\"", () => cyclesShow(page, "Status", "excluded", "21"));
      await session.step(75, "And the \"Status\" column of the Cycles table should be \"fitted\" for cycles \"15, 16, 17, 18, 19, 20, 22\"", () => cyclesShow(page, "Status", "fitted", "15, 16, 17, 18, 19, 20, 22"));
    });
    await run.scenario("The re-fits replaced the Kinetics view, and the dialog reopens with what the last one used", async () => {
      await session.step(78, "Then the open table views should be exactly \"Example_T200_Chip1_Channel2 Sensorgram, Example_T200_Chip1_Channel2 Wide, Example_T200_Chip1_Channel2 Kinetics\"", () => openTableViewsExactly(page, "Example_T200_Chip1_Channel2 Sensorgram, Example_T200_Chip1_Channel2 Wide, Example_T200_Chip1_Channel2 Kinetics"));
      await session.step(79, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(80, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(81, "Then \"95% intervals\" input in Fit Kinetics dialog should be unchecked", () => shouldBe(page, el("\"95% intervals\" input in Fit Kinetics dialog"), "unchecked"));
      await session.step(82, "And \"Shared Rmax\" input in Fit Kinetics dialog should be checked", () => shouldBe(page, el("\"Shared Rmax\" input in Fit Kinetics dialog"), "checked"));
      await session.step(83, "And \"21\" checkbox in Cycles input in Fit Kinetics dialog should be unchecked", () => shouldBe(page, el("\"21\" checkbox in Cycles input in Fit Kinetics dialog"), "unchecked"));
      await session.step(84, "And Cycles input in Fit Kinetics dialog should contain the text \"7 of 8\"", () => shouldContainText(page, el("Cycles input in Fit Kinetics dialog"), "7 of 8"));
      await session.step(85, "When user clicks on CANCEL button in Fit Kinetics dialog", () => clickOn(page, el("CANCEL button in Fit Kinetics dialog")));
      await session.step(86, "Then Fit Kinetics dialog should be absent", () => shouldBe(page, el("Fit Kinetics dialog"), "absent"));
    });
    await run.scenario("A later injection start leaves the earlier rise out of the fit", async () => {
      await session.step(89, "Then the \"Rmax observed\" cell of row 1 of table \"Example_T200_Chip1_Channel2 Kinetics\" should be displayed as \"91.2\"", () => displayedInRowOfTable(page, "Rmax observed", 1, "Example_T200_Chip1_Channel2 Kinetics", "91.2"));
      await session.step(90, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(91, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(92, "And user enters \"60\" into \"Injection start\" input in Fit Kinetics dialog", () => enterInto(page, "60", el("\"Injection start\" input in Fit Kinetics dialog")));
      await session.step(93, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
      await session.step(94, "Then kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"));
      await session.step(95, "And the \"Rmax observed\" cell of row 1 of table \"Example_T200_Chip1_Channel2 Kinetics\" should be displayed as \"51.7\"", () => displayedInRowOfTable(page, "Rmax observed", 1, "Example_T200_Chip1_Channel2 Kinetics", "51.7"));
    });
    await run.scenario("A data end soon after the injection leaves the off-rate undetermined", async () => {
      await session.step(98, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(99, "Then the value of \"Status\" column in row 1 should be \"qc_warning\"", () => valueInRow(page, "Status", 1, "qc_warning"));
      await session.step(100, "And \"kd\" column should have no missing values", () => columnComplete(page, "kd"));
      await session.step(101, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(102, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(103, "And user enters \"0\" into \"Injection start\" input in Fit Kinetics dialog", () => enterInto(page, "0", el("\"Injection start\" input in Fit Kinetics dialog")));
      await session.step(104, "And user enters \"190\" into \"Data end\" input in Fit Kinetics dialog", () => enterInto(page, "190", el("\"Data end\" input in Fit Kinetics dialog")));
      await session.step(105, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
      await session.step(106, "Then kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"));
      await session.step(107, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(108, "Then the value of \"Status\" column in row 1 should be \"koff_unidentifiable\"", () => valueInRow(page, "Status", 1, "koff_unidentifiable"));
      await session.step(109, "And \"kd\" column should have missing values", () => columnIncomplete(page, "kd"));
      await session.step(110, "And \"KD (µg/mL)\" column should have missing values", () => columnIncomplete(page, "KD (µg/mL)"));
    });
    await run.scenario("Fitting the dissociation alone gives no association rate", async () => {
      await session.step(113, "When user switches to the \"Example_T200_Chip1_Channel2 — Sensorgram\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Sensorgram"));
      await session.step(114, "And user clicks on Fit Kinetics button", () => clickOn(page, el("Fit Kinetics button")));
      await session.step(115, "And user clears \"Data end\" input in Fit Kinetics dialog", () => clearField(page, el("\"Data end\" input in Fit Kinetics dialog")));
      await session.step(116, "And user selects \"Dissociation only\" in Fit input in Fit Kinetics dialog", () => selectIn(page, "Dissociation only", el("Fit input in Fit Kinetics dialog")));
      await session.step(117, "And user clicks on OK button in Fit Kinetics dialog", () => clickOn(page, el("OK button in Fit Kinetics dialog")));
      await session.step(118, "Then kinetics state should contain the text \"1 of 1 analyte fitted\"", () => shouldContainText(page, el("kinetics state"), "1 of 1 analyte fitted"));
      await session.step(119, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(120, "Then \"ka\" column should have missing values", () => columnIncomplete(page, "ka"));
    });
    await run.scenario("Fitting the dissociation alone reports its off-rate as kd", async () => {
      await session.step(126, "When user switches to the \"Example_T200_Chip1_Channel2 — Kinetics\" view", () => switchView(page, "Example_T200_Chip1_Channel2 — Kinetics"));
      await session.step(127, "Then \"kd\" column should have no missing values", () => columnComplete(page, "kd"));
    }, {knownFailure: true, line: 127});
    run.finish();
  });
});
