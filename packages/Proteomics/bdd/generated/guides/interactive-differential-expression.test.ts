/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/guides/interactive-differential-expression.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../bindings/elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {reportImported, tableTag} from '../../bindings/steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, selectIn, shouldBecomeVisibleWithin, shouldContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {pickFromTopMenu} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {simpleModeOff} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {legendItemColor} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Interactive differential expression", () => {
  const session = feature(test, "features/guides/interactive-differential-expression.feature", import.meta.url);
  test("Run differential expression and re-gate the volcano", {tag: ["@guide"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(11, "Given user is logged in", () => loggedIn(page));
    await session.step(12, "And simple mode is off", () => simpleModeOff(page));
    await session.step(13, "And the \"../files/demo/spectronaut-hye-demo.tsv\" file of the project is imported as a Spectronaut Report", () => reportImported(page, "../files/demo/spectronaut-hye-demo.tsv"));
    await session.step(14, "Then the current table should have the \"proteomics.source\" tag equal to \"spectronaut\"", () => tableTag(page, "proteomics.source", "spectronaut"));
    await session.step(15, "When user picks \"Proteomics > Analyze > Differential Expression...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Analyze > Differential Expression..."));
    await session.step(16, "And user selects \"limma\" in \"Method\" input", () => selectIn(page, "limma", el("\"Method\" input")));
    await session.step(17, "And user clicks on \"OK\" button in \"Differential Expression\" dialog", () => clickOn(page, el("\"OK\" button in \"Differential Expression\" dialog")));
    await session.step(18, "Then volcano viewer should become visible within 30 seconds", () => shouldBecomeVisibleWithin(page, el("volcano viewer"), 30));
    await session.step(19, "And the current table should have the \"proteomics.de_method\" tag equal to \"limma\"", () => tableTag(page, "proteomics.de_method", "limma"));
    await session.step(20, "And the \"Enriched in HYE mix A\" item in the legend of volcano viewer should be colored \"#ff00ff\"", () => legendItemColor(page, "Enriched in HYE mix A", el("volcano viewer"), "#ff00ff"));
    await session.step(21, "And volcano viewer should contain text \"-Log10(Q-value)\"", () => shouldContainText(page, el("volcano viewer"), "-Log10(Q-value)"));
    await session.step(22, "When user picks \"Proteomics > Visualize > Volcano Plot...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Visualize > Volcano Plot..."));
    await session.step(23, "And user selects \"P-value (raw)\" in \"Significance metric\" input", () => selectIn(page, "P-value (raw)", el("\"Significance metric\" input")));
    await session.step(24, "And user clicks on \"OK\" button in \"Volcano Options\" dialog", () => clickOn(page, el("\"OK\" button in \"Volcano Options\" dialog")));
    await session.step(25, "Then the current table should have the \"proteomics.volcano_metric\" tag equal to \"p-value\"", () => tableTag(page, "proteomics.volcano_metric", "p-value"));
    await session.step(26, "And volcano viewer should contain text \"-Log10(p-value)\"", () => shouldContainText(page, el("volcano viewer"), "-Log10(p-value)"));
  });
});
