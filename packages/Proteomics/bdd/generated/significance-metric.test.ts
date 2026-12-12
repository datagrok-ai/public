/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/significance-metric.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../bindings/elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {candidatesImported, tableTag} from '../bindings/steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, selectIn, shouldContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {pickFromTopMenu} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {addCategoricalFilter} from '@datagrok-libraries/bdd/bindings/platform/data';
import {readingIs} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Significance metric", () => {
  const session = feature(test, "features/significance-metric.feature", import.meta.url);
  test("The q-value is the default", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And the \"fixtures/candidates-3-comparisons.tsv\" file of the project is imported as Spectronaut Candidates", () => candidatesImported(page, "fixtures/candidates-3-comparisons.tsv"));
    await session.step(12, "Then the \"rows shown\" reading of volcano viewer should be 120", () => readingIs(page, "rows shown", el("volcano viewer"), 120));
    await session.step(13, "When user adds a categorical filter on \"Comparison (group1/group2)\" keeping \"Drug B / Vehicle\"", () => addCategoricalFilter(page, "Comparison (group1/group2)", "Drug B / Vehicle"));
    await session.step(14, "Then the \"visible proteins\" reading of volcano viewer should be 40", () => readingIs(page, "visible proteins", el("volcano viewer"), 40));
    await session.step(15, "And the \"visible proteins: Enriched in Drug B\" reading of volcano viewer should be 2", () => readingIs(page, "visible proteins: Enriched in Drug B", el("volcano viewer"), 2));
    await session.step(18, "When user picks \"Proteomics > Analyze > Enrichment Analysis...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Analyze > Enrichment Analysis..."));
    await session.step(19, "Then \"Enrichment Analysis\" dialog should contain text \"Q-value threshold\"", () => shouldContainText(page, el("\"Enrichment Analysis\" dialog"), "Q-value threshold"));
    await session.step(20, "And \"Enrichment Analysis\" dialog should contain text \"11 of 40 proteins are significant\"", () => shouldContainText(page, el("\"Enrichment Analysis\" dialog"), "11 of 40 proteins are significant"));
  });
  test("Switching to the raw p-value moves enrichment onto it", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And the \"fixtures/candidates-3-comparisons.tsv\" file of the project is imported as Spectronaut Candidates", () => candidatesImported(page, "fixtures/candidates-3-comparisons.tsv"));
    await session.step(12, "Then the \"rows shown\" reading of volcano viewer should be 120", () => readingIs(page, "rows shown", el("volcano viewer"), 120));
    await session.step(13, "When user adds a categorical filter on \"Comparison (group1/group2)\" keeping \"Drug B / Vehicle\"", () => addCategoricalFilter(page, "Comparison (group1/group2)", "Drug B / Vehicle"));
    await session.step(14, "Then the \"visible proteins\" reading of volcano viewer should be 40", () => readingIs(page, "visible proteins", el("volcano viewer"), 40));
    await session.step(15, "And the \"visible proteins: Enriched in Drug B\" reading of volcano viewer should be 2", () => readingIs(page, "visible proteins: Enriched in Drug B", el("volcano viewer"), 2));
    await session.step(23, "When user picks \"Proteomics > Analyze > Significance Metric...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Analyze > Significance Metric..."));
    await session.step(24, "And user selects \"P-value (raw)\" in \"Significance metric\" input", () => selectIn(page, "P-value (raw)", el("\"Significance metric\" input")));
    await session.step(25, "And user clicks on \"OK\" button in \"Significance Metric\" dialog", () => clickOn(page, el("\"OK\" button in \"Significance Metric\" dialog")));
    await session.step(26, "Then the current table should have the \"proteomics.volcano_metric\" tag equal to \"p-value\"", () => tableTag(page, "proteomics.volcano_metric", "p-value"));
    await session.step(27, "And the \"visible proteins: Enriched in Drug B\" reading of volcano viewer should be 9", () => readingIs(page, "visible proteins: Enriched in Drug B", el("volcano viewer"), 9));
    await session.step(28, "When user picks \"Proteomics > Analyze > Enrichment Analysis...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Analyze > Enrichment Analysis..."));
    await session.step(29, "Then \"Enrichment Analysis\" dialog should contain text \"P-value threshold\"", () => shouldContainText(page, el("\"Enrichment Analysis\" dialog"), "P-value threshold"));
    await session.step(30, "And \"Enrichment Analysis\" dialog should contain text \"18 of 40 proteins are significant\"", () => shouldContainText(page, el("\"Enrichment Analysis\" dialog"), "18 of 40 proteins are significant"));
  });
});
