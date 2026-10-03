/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/differential-expression.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../bindings/elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {reportImported, tableTag} from '../bindings/steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, selectIn, shouldBe, shouldContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {pickFromTopMenu} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {infoBalloonText} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Differential Expression dialog", () => {
  const session = feature(test, "features/differential-expression.feature", import.meta.url);
  test("Storey q-value is applied and recorded", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And the \"../files/demo/spectronaut-hye-demo.tsv\" file of the project is imported as a Spectronaut Report", () => reportImported(page, "../files/demo/spectronaut-hye-demo.tsv"));
    await session.step(12, "Then the current table should have the \"proteomics.source\" tag equal to \"spectronaut\"", () => tableTag(page, "proteomics.source", "spectronaut"));
    await session.step(15, "When user picks \"Proteomics > Analyze > Differential Expression...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Analyze > Differential Expression..."));
    await session.step(16, "And user selects \"t-test\" in \"Method\" input", () => selectIn(page, "t-test", el("\"Method\" input")));
    await session.step(17, "And user selects \"Storey q-value\" in \"FDR method\" input", () => selectIn(page, "Storey q-value", el("\"FDR method\" input")));
    await session.step(18, "And user clicks on \"OK\" button in \"Differential Expression\" dialog", () => clickOn(page, el("\"OK\" button in \"Differential Expression\" dialog")));
    await session.step(19, "Then the current table should have the \"proteomics.fdr_method\" tag equal to \"Storey\"", () => tableTag(page, "proteomics.fdr_method", "Storey"));
    await session.step(20, "And an info balloon containing \"Adjusted p-values are Storey q-values\" should have been shown", () => infoBalloonText(page, "Adjusted p-values are Storey q-values"));
  });
  test("Benjamini–Hochberg stays the default", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And the \"../files/demo/spectronaut-hye-demo.tsv\" file of the project is imported as a Spectronaut Report", () => reportImported(page, "../files/demo/spectronaut-hye-demo.tsv"));
    await session.step(12, "Then the current table should have the \"proteomics.source\" tag equal to \"spectronaut\"", () => tableTag(page, "proteomics.source", "spectronaut"));
    await session.step(23, "When user picks \"Proteomics > Analyze > Differential Expression...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Analyze > Differential Expression..."));
    await session.step(24, "And user selects \"t-test\" in \"Method\" input", () => selectIn(page, "t-test", el("\"Method\" input")));
    await session.step(25, "And user clicks on \"OK\" button in \"Differential Expression\" dialog", () => clickOn(page, el("\"OK\" button in \"Differential Expression\" dialog")));
    await session.step(26, "Then the current table should have the \"proteomics.fdr_method\" tag equal to \"BH\"", () => tableTag(page, "proteomics.fdr_method", "BH"));
  });
  test("The peptide count picker shows only for DEqMS", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And the \"../files/demo/spectronaut-hye-demo.tsv\" file of the project is imported as a Spectronaut Report", () => reportImported(page, "../files/demo/spectronaut-hye-demo.tsv"));
    await session.step(12, "Then the current table should have the \"proteomics.source\" tag equal to \"spectronaut\"", () => tableTag(page, "proteomics.source", "spectronaut"));
    await session.step(29, "When user picks \"Proteomics > Analyze > Differential Expression...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Analyze > Differential Expression..."));
    await session.step(30, "Then \"Peptide count column\" input should be hidden", () => shouldBe(page, el("\"Peptide count column\" input"), "hidden"));
    await session.step(31, "When user selects \"DEqMS\" in \"Method\" input", () => selectIn(page, "DEqMS", el("\"Method\" input")));
    await session.step(32, "Then \"Peptide count column\" input should be visible", () => shouldBe(page, el("\"Peptide count column\" input"), "visible"));
    await session.step(33, "When user selects \"limma\" in \"Method\" input", () => selectIn(page, "limma", el("\"Method\" input")));
    await session.step(34, "Then \"Peptide count column\" input should be hidden", () => shouldBe(page, el("\"Peptide count column\" input"), "hidden"));
  });
  test("The fold-change hint follows the comparison", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And the \"../files/demo/spectronaut-hye-demo.tsv\" file of the project is imported as a Spectronaut Report", () => reportImported(page, "../files/demo/spectronaut-hye-demo.tsv"));
    await session.step(12, "Then the current table should have the \"proteomics.source\" tag equal to \"spectronaut\"", () => tableTag(page, "proteomics.source", "spectronaut"));
    await session.step(37, "When user picks \"Proteomics > Analyze > Differential Expression...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Analyze > Differential Expression..."));
    await session.step(38, "Then \"Differential Expression\" dialog should contain text \"Positive log2FC = higher in HYE mix A\"", () => shouldContainText(page, el("\"Differential Expression\" dialog"), "Positive log2FC = higher in HYE mix A"));
    await session.step(39, "When user selects \"HYE mix B vs HYE mix A\" in \"Comparison\" input", () => selectIn(page, "HYE mix B vs HYE mix A", el("\"Comparison\" input")));
    await session.step(40, "Then \"Differential Expression\" dialog should contain text \"Positive log2FC = higher in HYE mix B\"", () => shouldContainText(page, el("\"Differential Expression\" dialog"), "Positive log2FC = higher in HYE mix B"));
  });
});
