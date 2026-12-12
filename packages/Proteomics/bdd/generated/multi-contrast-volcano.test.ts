/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/multi-contrast-volcano.feature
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
import {addCategoricalFilter, filterPanelHas} from '@datagrok-libraries/bdd/bindings/platform/data';
import {legendItemColor, noBalloons, propertyShouldBe, readingIs} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Multi-comparison Candidates volcano", () => {
  const session = feature(test, "features/multi-contrast-volcano.feature", import.meta.url);
  test("Importing a multi-comparison file opens the volcano on every comparison", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(12, "Given user is logged in", () => loggedIn(page));
    await session.step(13, "And the \"fixtures/candidates-3-comparisons.tsv\" file of the project is imported as Spectronaut Candidates", () => candidatesImported(page, "fixtures/candidates-3-comparisons.tsv"));
    await session.step(14, "Then the \"rows shown\" reading of volcano viewer should be 120", () => readingIs(page, "rows shown", el("volcano viewer"), 120));
    await session.step(17, "Then \"Title\" property of volcano viewer should be \"Volcano Plot: 3 comparisons\"", () => propertyShouldBe(page, "Title", el("volcano viewer"), "Volcano Plot: 3 comparisons"));
    await session.step(18, "And the \"visible proteins\" reading of volcano viewer should be 120", () => readingIs(page, "visible proteins", el("volcano viewer"), 120));
    await session.step(19, "And the \"Enriched in Drug A, Drug B, Drug C\" item in the legend of volcano viewer should be colored \"#ff00ff\"", () => legendItemColor(page, "Enriched in Drug A, Drug B, Drug C", el("volcano viewer"), "#ff00ff"));
    await session.step(20, "And the \"Enriched in Vehicle\" item in the legend of volcano viewer should be colored \"#00ffff\"", () => legendItemColor(page, "Enriched in Vehicle", el("volcano viewer"), "#00ffff"));
    await session.step(21, "And the \"visible proteins: Enriched in Drug A, Drug B, Drug C\" reading of volcano viewer should be 15", () => readingIs(page, "visible proteins: Enriched in Drug A, Drug B, Drug C", el("volcano viewer"), 15));
    await session.step(22, "And the \"visible proteins: Enriched in Vehicle\" reading of volcano viewer should be 18", () => readingIs(page, "visible proteins: Enriched in Vehicle", el("volcano viewer"), 18));
    await session.step(23, "And the filter panel should have a filter on \"Comparison (group1/group2)\" column", () => filterPanelHas(page, "Comparison (group1/group2)"));
    await session.step(24, "And no error or warning balloon should have been shown", () => noBalloons(page));
  });
  test("Filtering to one comparison names it in the title, the legend and the counter", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(12, "Given user is logged in", () => loggedIn(page));
    await session.step(13, "And the \"fixtures/candidates-3-comparisons.tsv\" file of the project is imported as Spectronaut Candidates", () => candidatesImported(page, "fixtures/candidates-3-comparisons.tsv"));
    await session.step(14, "Then the \"rows shown\" reading of volcano viewer should be 120", () => readingIs(page, "rows shown", el("volcano viewer"), 120));
    await session.step(27, "When user adds a categorical filter on \"Comparison (group1/group2)\" keeping \"Drug B / Vehicle\"", () => addCategoricalFilter(page, "Comparison (group1/group2)", "Drug B / Vehicle"));
    await session.step(28, "Then \"Title\" property of volcano viewer should be \"Volcano Plot: Drug B vs Vehicle\"", () => propertyShouldBe(page, "Title", el("volcano viewer"), "Volcano Plot: Drug B vs Vehicle"));
    await session.step(29, "And the \"rows shown\" reading of volcano viewer should be 40", () => readingIs(page, "rows shown", el("volcano viewer"), 40));
    await session.step(30, "And the \"Enriched in Drug B\" item in the legend of volcano viewer should be colored \"#ff00ff\"", () => legendItemColor(page, "Enriched in Drug B", el("volcano viewer"), "#ff00ff"));
    await session.step(31, "And the \"Enriched in Vehicle\" item in the legend of volcano viewer should be colored \"#00ffff\"", () => legendItemColor(page, "Enriched in Vehicle", el("volcano viewer"), "#00ffff"));
    await session.step(32, "And the \"visible proteins: Enriched in Drug B\" reading of volcano viewer should be 2", () => readingIs(page, "visible proteins: Enriched in Drug B", el("volcano viewer"), 2));
    await session.step(33, "And the \"visible proteins: Enriched in Vehicle\" reading of volcano viewer should be 9", () => readingIs(page, "visible proteins: Enriched in Vehicle", el("volcano viewer"), 9));
    await session.step(34, "And the \"visible proteins: Not significant\" reading of volcano viewer should be 29", () => readingIs(page, "visible proteins: Not significant", el("volcano viewer"), 29));
  });
  test("Switching to another comparison moves the title and the counts with it", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(12, "Given user is logged in", () => loggedIn(page));
    await session.step(13, "And the \"fixtures/candidates-3-comparisons.tsv\" file of the project is imported as Spectronaut Candidates", () => candidatesImported(page, "fixtures/candidates-3-comparisons.tsv"));
    await session.step(14, "Then the \"rows shown\" reading of volcano viewer should be 120", () => readingIs(page, "rows shown", el("volcano viewer"), 120));
    await session.step(37, "When user adds a categorical filter on \"Comparison (group1/group2)\" keeping \"Drug B / Vehicle\"", () => addCategoricalFilter(page, "Comparison (group1/group2)", "Drug B / Vehicle"));
    await session.step(38, "And user adds a categorical filter on \"Comparison (group1/group2)\" keeping \"Drug C / Vehicle\"", () => addCategoricalFilter(page, "Comparison (group1/group2)", "Drug C / Vehicle"));
    await session.step(39, "Then \"Title\" property of volcano viewer should be \"Volcano Plot: Drug C vs Vehicle\"", () => propertyShouldBe(page, "Title", el("volcano viewer"), "Volcano Plot: Drug C vs Vehicle"));
    await session.step(40, "And the \"visible proteins: Enriched in Drug C\" reading of volcano viewer should be 5", () => readingIs(page, "visible proteins: Enriched in Drug C", el("volcano viewer"), 5));
    await session.step(41, "And the \"visible proteins: Enriched in Vehicle\" reading of volcano viewer should be 5", () => readingIs(page, "visible proteins: Enriched in Vehicle", el("volcano viewer"), 5));
  });
  test("With two comparisons left the title counts the two and the legend names both", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(12, "Given user is logged in", () => loggedIn(page));
    await session.step(13, "And the \"fixtures/candidates-3-comparisons.tsv\" file of the project is imported as Spectronaut Candidates", () => candidatesImported(page, "fixtures/candidates-3-comparisons.tsv"));
    await session.step(14, "Then the \"rows shown\" reading of volcano viewer should be 120", () => readingIs(page, "rows shown", el("volcano viewer"), 120));
    await session.step(44, "When user adds a categorical filter on \"Comparison (group1/group2)\" keeping \"Drug A / Vehicle, Drug B / Vehicle\"", () => addCategoricalFilter(page, "Comparison (group1/group2)", "Drug A / Vehicle, Drug B / Vehicle"));
    await session.step(45, "Then the \"rows shown\" reading of volcano viewer should be 80", () => readingIs(page, "rows shown", el("volcano viewer"), 80));
    await session.step(46, "And \"Title\" property of volcano viewer should be \"Volcano Plot: 2 comparisons\"", () => propertyShouldBe(page, "Title", el("volcano viewer"), "Volcano Plot: 2 comparisons"));
    await session.step(47, "And the \"Enriched in Drug A, Drug B\" item in the legend of volcano viewer should be colored \"#ff00ff\"", () => legendItemColor(page, "Enriched in Drug A, Drug B", el("volcano viewer"), "#ff00ff"));
    await session.step(48, "And the \"visible proteins: Enriched in Drug A, Drug B\" reading of volcano viewer should be 10", () => readingIs(page, "visible proteins: Enriched in Drug A, Drug B", el("volcano viewer"), 10));
    await session.step(49, "And the \"visible proteins: Enriched in Vehicle\" reading of volcano viewer should be 13", () => readingIs(page, "visible proteins: Enriched in Vehicle", el("volcano viewer"), 13));
    await session.step(50, "And the \"visible proteins: Not significant\" reading of volcano viewer should be 57", () => readingIs(page, "visible proteins: Not significant", el("volcano viewer"), 57));
  });
  test("Back to one comparison after a mix restores its own labels", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(12, "Given user is logged in", () => loggedIn(page));
    await session.step(13, "And the \"fixtures/candidates-3-comparisons.tsv\" file of the project is imported as Spectronaut Candidates", () => candidatesImported(page, "fixtures/candidates-3-comparisons.tsv"));
    await session.step(14, "Then the \"rows shown\" reading of volcano viewer should be 120", () => readingIs(page, "rows shown", el("volcano viewer"), 120));
    await session.step(53, "When user adds a categorical filter on \"Comparison (group1/group2)\" keeping \"Drug A / Vehicle, Drug B / Vehicle\"", () => addCategoricalFilter(page, "Comparison (group1/group2)", "Drug A / Vehicle, Drug B / Vehicle"));
    await session.step(54, "And user adds a categorical filter on \"Comparison (group1/group2)\" keeping \"Drug A / Vehicle\"", () => addCategoricalFilter(page, "Comparison (group1/group2)", "Drug A / Vehicle"));
    await session.step(55, "Then \"Title\" property of volcano viewer should be \"Volcano Plot: Drug A vs Vehicle\"", () => propertyShouldBe(page, "Title", el("volcano viewer"), "Volcano Plot: Drug A vs Vehicle"));
    await session.step(56, "And the \"visible proteins: Enriched in Drug A\" reading of volcano viewer should be 8", () => readingIs(page, "visible proteins: Enriched in Drug A", el("volcano viewer"), 8));
    await session.step(57, "And the \"visible proteins: Enriched in Vehicle\" reading of volcano viewer should be 4", () => readingIs(page, "visible proteins: Enriched in Vehicle", el("volcano viewer"), 4));
  });
});
