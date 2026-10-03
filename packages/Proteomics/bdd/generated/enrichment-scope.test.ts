/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/enrichment-scope.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../bindings/elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {candidatesImported} from '../bindings/steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {shouldContainText, shouldNotContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {pickFromTopMenu} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {addCategoricalFilter} from '@datagrok-libraries/bdd/bindings/platform/data';
import {readingIs} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Enrichment follows the filtered comparison", () => {
  const session = feature(test, "features/enrichment-scope.feature", import.meta.url);
  test("One comparison filtered in: the dialog queries its rows only", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And the \"fixtures/candidates-3-comparisons.tsv\" file of the project is imported as Spectronaut Candidates", () => candidatesImported(page, "fixtures/candidates-3-comparisons.tsv"));
    await session.step(12, "Then the \"rows shown\" reading of volcano viewer should be 120", () => readingIs(page, "rows shown", el("volcano viewer"), 120));
    await session.step(15, "When user adds a categorical filter on \"Comparison (group1/group2)\" keeping \"Drug B / Vehicle\"", () => addCategoricalFilter(page, "Comparison (group1/group2)", "Drug B / Vehicle"));
    await session.step(16, "And user picks \"Proteomics > Analyze > Enrichment Analysis...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Analyze > Enrichment Analysis..."));
    await session.step(17, "Then \"Enrichment Analysis\" dialog should contain text \"Querying the 40 filtered rows (Drug B / Vehicle)\"", () => shouldContainText(page, el("\"Enrichment Analysis\" dialog"), "Querying the 40 filtered rows (Drug B / Vehicle)"));
    await session.step(18, "And \"Enrichment Analysis\" dialog should contain text \"11 of 40 proteins are significant\"", () => shouldContainText(page, el("\"Enrichment Analysis\" dialog"), "11 of 40 proteins are significant"));
    await session.step(19, "And \"Enrichment Analysis\" dialog should not contain text \"pooled\"", () => shouldNotContainText(page, el("\"Enrichment Analysis\" dialog"), "pooled"));
  });
  test("Several comparisons in the query: the dialog warns that their genes are pooled", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And the \"fixtures/candidates-3-comparisons.tsv\" file of the project is imported as Spectronaut Candidates", () => candidatesImported(page, "fixtures/candidates-3-comparisons.tsv"));
    await session.step(12, "Then the \"rows shown\" reading of volcano viewer should be 120", () => readingIs(page, "rows shown", el("volcano viewer"), 120));
    await session.step(22, "When user adds a categorical filter on \"Comparison (group1/group2)\" keeping \"Drug A / Vehicle, Drug C / Vehicle\"", () => addCategoricalFilter(page, "Comparison (group1/group2)", "Drug A / Vehicle, Drug C / Vehicle"));
    await session.step(23, "And user picks \"Proteomics > Analyze > Enrichment Analysis...\" from the top menu", () => pickFromTopMenu(page, "Proteomics > Analyze > Enrichment Analysis..."));
    await session.step(24, "Then \"Enrichment Analysis\" dialog should contain text \"Querying the 80 filtered rows\"", () => shouldContainText(page, el("\"Enrichment Analysis\" dialog"), "Querying the 80 filtered rows"));
    await session.step(25, "And \"Enrichment Analysis\" dialog should contain text \"2 comparisons are in the query and their genes are pooled\"", () => shouldContainText(page, el("\"Enrichment Analysis\" dialog"), "2 comparisons are in the query and their genes are pooled"));
    await session.step(26, "And \"Enrichment Analysis\" dialog should contain text \"22 of 80 proteins are significant\"", () => shouldContainText(page, el("\"Enrichment Analysis\" dialog"), "22 of 80 proteins are significant"));
  });
});
