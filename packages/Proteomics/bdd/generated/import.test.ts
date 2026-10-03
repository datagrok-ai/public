/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/import.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../bindings/elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, shouldBe} from '@datagrok-libraries/bdd/bindings/common/steps';
import {filterPanelHas} from '@datagrok-libraries/bdd/bindings/platform/data';
import {autostartsCompleted} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {menuFileChooser} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {noBalloons, readingIs} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Importing from the main menu", () => {
  const session = feature(test, "features/import.feature", import.meta.url);
  test("Spectronaut Candidates from the main menu opens the volcano and the Comparison filter", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(7, "Given user is logged in", () => loggedIn(page));
    await session.step(8, "And the package autostarts have completed", () => autostartsCompleted(page));
    await session.step(9, "When user clicks on main menu icon", () => clickOn(page, el("main menu icon")));
    await session.step(10, "Then Proteomics group of the main menu should be visible", () => shouldBe(page, el("Proteomics group of the main menu"), "visible"));
    await session.step(11, "When user picks \"Proteomics > Import > Spectronaut Candidates...\" from the open menu and chooses the \"fixtures/candidates-3-comparisons.tsv\" file of the project", () => menuFileChooser(page, "Proteomics > Import > Spectronaut Candidates...", "fixtures/candidates-3-comparisons.tsv"));
    await session.step(12, "Then the \"rows shown\" reading of volcano viewer should be 120", () => readingIs(page, "rows shown", el("volcano viewer"), 120));
    await session.step(13, "And the filter panel should have a filter on \"Comparison (group1/group2)\" column", () => filterPanelHas(page, "Comparison (group1/group2)"));
    await session.step(14, "And no error or warning balloon should have been shown", () => noBalloons(page));
  });
});
