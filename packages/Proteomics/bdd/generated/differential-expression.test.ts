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
import {clickOn, selectIn} from '@datagrok-libraries/bdd/bindings/common/steps';
import {pickFromTopMenu} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {infoBalloonText} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Differential expression with Storey q-values", () => {
  const session = feature(test, "features/differential-expression.feature", import.meta.url);
  test("Storey q-value is applied and recorded", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And the \"../files/demo/spectronaut-hye-demo.tsv\" file of the project is imported as a Spectronaut Report", () => reportImported(page, "../files/demo/spectronaut-hye-demo.tsv"));
    await session.step(11, "Then the current table should have the \"proteomics.source\" tag equal to \"spectronaut\"", () => tableTag(page, "proteomics.source", "spectronaut"));
    await session.step(14, "When user picks \"Proteomics > Analyze > Differential Expression...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Analyze > Differential Expression..."));
    await session.step(15, "And user selects \"t-test\" in \"Method\" input", () => selectIn(page, "t-test", el("\"Method\" input")));
    await session.step(16, "And user selects \"Storey q-value\" in \"FDR method\" input", () => selectIn(page, "Storey q-value", el("\"FDR method\" input")));
    await session.step(17, "And user clicks on \"OK\" button in \"Differential Expression\" dialog", () => clickOn(page, el("\"OK\" button in \"Differential Expression\" dialog")));
    await session.step(18, "Then the current table should have the \"proteomics.fdr_method\" tag equal to \"Storey\"", () => tableTag(page, "proteomics.fdr_method", "Storey"));
    await session.step(19, "And an info balloon containing \"Adjusted p-values are Storey q-values\" should have been shown", () => infoBalloonText(page, "Adjusted p-values are Storey q-values"));
  });
  test("Benjamini–Hochberg stays the default", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And the \"../files/demo/spectronaut-hye-demo.tsv\" file of the project is imported as a Spectronaut Report", () => reportImported(page, "../files/demo/spectronaut-hye-demo.tsv"));
    await session.step(11, "Then the current table should have the \"proteomics.source\" tag equal to \"spectronaut\"", () => tableTag(page, "proteomics.source", "spectronaut"));
    await session.step(22, "When user picks \"Proteomics > Analyze > Differential Expression...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Analyze > Differential Expression..."));
    await session.step(23, "And user selects \"t-test\" in \"Method\" input", () => selectIn(page, "t-test", el("\"Method\" input")));
    await session.step(24, "And user clicks on \"OK\" button in \"Differential Expression\" dialog", () => clickOn(page, el("\"OK\" button in \"Differential Expression\" dialog")));
    await session.step(25, "Then the current table should have the \"proteomics.fdr_method\" tag equal to \"BH\"", () => tableTag(page, "proteomics.fdr_method", "BH"));
  });
});
