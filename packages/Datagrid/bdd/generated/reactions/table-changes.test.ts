/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/reactions/table-changes.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardCount, cardsShown, firstRowOnScreen, labelsAre, labelsStart, lineColored, lineReads, lineUncolored, messageShown, openDemo, scrollToCard, setColumnFormat} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {colorCategorical, colorOff, deleteSelected, removeColumn, renameColumn, rowCount, selectWhereOneOf, setCell} from '@datagrok-libraries/bdd/bindings/platform/data';
import {openDataset, switchView} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {propertyShouldContain, resizeWidth, restoreSize} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("The cards follow the table", () => {
  const session = feature(test, "features/reactions/table-changes.feature", import.meta.url);
  test("The cards follow the table", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 7, page);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(11, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await run.scenario("An edited value shows on its card", async () => {
      await session.step(15, "When user sets \"pIC50\" column in row 7 to \"7.5\"", () => setCell(page, "pIC50", 7, "7.5"));
      await session.step(16, "Then the \"pIC50\" line of card \"CPD-106879\" in Datagrid viewer should read \"7.50\"", () => lineReads(page, "pIC50", "CPD-106879", el("Datagrid viewer"), "7.50"));
      await session.step(17, "When user sets \"pIC50\" column in row 7 to \"7.87\"", () => setCell(page, "pIC50", 7, "7.87"));
      await session.step(18, "Then the \"pIC50\" line of card \"CPD-106879\" in Datagrid viewer should read \"7.87\"", () => lineReads(page, "pIC50", "CPD-106879", el("Datagrid viewer"), "7.87"));
    });
    await run.scenario("A column's format shows on its cards", async () => {
      await session.step(21, "When user sets the format of the \"pIC50\" column to \"0.0\"", () => setColumnFormat(page, "pIC50", "0.0"));
      await session.step(22, "Then the \"pIC50\" line of card \"CPD-104065\" in Datagrid viewer should read \"7.0\"", () => lineReads(page, "pIC50", "CPD-104065", el("Datagrid viewer"), "7.0"));
      await session.step(23, "And the \"pIC50\" line of card \"CPD-106429\" in Datagrid viewer should read \"8.9\"", () => lineReads(page, "pIC50", "CPD-106429", el("Datagrid viewer"), "8.9"));
      await session.step(24, "When user sets the format of the \"pIC50\" column to \"0.00\"", () => setColumnFormat(page, "pIC50", "0.00"));
      await session.step(25, "Then the \"pIC50\" line of card \"CPD-104065\" in Datagrid viewer should read \"7.02\"", () => lineReads(page, "pIC50", "CPD-104065", el("Datagrid viewer"), "7.02"));
    });
    await run.scenario("A colour coding added and removed shows at once", async () => {
      await session.step(28, "When user colors \"Series\" column categorically:", () => colorCategorical(page, "Series", [["Triazoles","#1f77b4"],["Hydroxypiperidines","#d62728"],["Diazabicyclooctanes","#9467bd"]]), [["Triazoles","#1f77b4"],["Hydroxypiperidines","#d62728"],["Diazabicyclooctanes","#9467bd"]]);
      await session.step(32, "Then the \"Series\" line of card \"CPD-104065\" in Datagrid viewer should be colored \"#1f77b4\"", () => lineColored(page, "Series", "CPD-104065", el("Datagrid viewer"), "#1f77b4"));
      await session.step(33, "And the \"Series\" line of card \"CPD-103304\" in Datagrid viewer should be colored \"#d62728\"", () => lineColored(page, "Series", "CPD-103304", el("Datagrid viewer"), "#d62728"));
      await session.step(34, "When user removes the coloring of \"Series\" column", () => colorOff(page, "Series"));
      await session.step(35, "Then the \"Series\" line of card \"CPD-104065\" in Datagrid viewer should be in the default text color", () => lineUncolored(page, "Series", "CPD-104065", el("Datagrid viewer")));
    });
    await run.scenario("A renamed column keeps its line, under its new name", async () => {
      await session.step(38, "When user renames \"pIC50\" column to \"pIC50 HTS\"", () => renameColumn(page, "pIC50", "pIC50 HTS"));
      await session.step(39, "Then the labels of Datagrid viewer should start with \"Id, IC50 [nM], pIC50 HTS, Cell IC50 ± SD\"", () => labelsStart(page, el("Datagrid viewer"), "Id, IC50 [nM], pIC50 HTS, Cell IC50 ± SD"));
      await session.step(40, "And the \"pIC50 HTS\" line of card \"CPD-104065\" in Datagrid viewer should read \"7.02\"", () => lineReads(page, "pIC50 HTS", "CPD-104065", el("Datagrid viewer"), "7.02"));
      await session.step(41, "And \"Columns\" property of Datagrid viewer should contain \"pIC50 HTS\"", () => propertyShouldContain(page, "Columns", el("Datagrid viewer"), "pIC50 HTS"));
      await session.step(42, "When user renames \"Cell IC50 Std Dev\" column to \"Cell SD\"", () => renameColumn(page, "Cell IC50 Std Dev", "Cell SD"));
      await session.step(43, "Then the \"Cell IC50 ± SD\" line of card \"CPD-104065\" in Datagrid viewer should read \"312/50\"", () => lineReads(page, "Cell IC50 ± SD", "CPD-104065", el("Datagrid viewer"), "312/50"));
      await session.step(44, "When user renames \"pIC50 HTS\" column to \"pIC50\"", () => renameColumn(page, "pIC50 HTS", "pIC50"));
      await session.step(45, "And user renames \"Cell SD\" column to \"Cell IC50 Std Dev\"", () => renameColumn(page, "Cell SD", "Cell IC50 Std Dev"));
      await session.step(46, "Then the labels of Datagrid viewer should start with \"Id, IC50 [nM], pIC50, Cell IC50 ± SD\"", () => labelsStart(page, el("Datagrid viewer"), "Id, IC50 [nM], pIC50, Cell IC50 ± SD"));
    });
    await run.scenario("Another view and back: the cards are where they were", async () => {
      await session.step(49, "Given user resizes Datagrid viewer to 430 wide", () => resizeWidth(page, el("Datagrid viewer"), 430));
      await session.step(50, "And user scrolls Datagrid viewer to the card \"CPD-103207\"", () => scrollToCard(page, el("Datagrid viewer"), "CPD-103207"));
      await session.step(51, "When user opens cars dataset", () => openDataset(page, ds("cars")));
      await session.step(52, "And user switches to the \"Compounds\" view", () => switchView(page, "Compounds"));
      await session.step(53, "Then the first row of cards on screen in Datagrid viewer should hold the card \"CPD-103207\"", () => firstRowOnScreen(page, el("Datagrid viewer"), "CPD-103207"));
      await session.step(54, "And Datagrid viewer should show 12 cards", () => cardCount(page, el("Datagrid viewer"), 12));
      await session.step(55, "And user restores the size of Datagrid viewer", () => restoreSize(page, el("Datagrid viewer")));
    });
    await run.scenario("A removed column takes its line; a joined line keeps its other part", async () => {
      await session.step(58, "When user removes \"LogD\" column", () => removeColumn(page, "LogD"));
      await session.step(59, "Then the labels of Datagrid viewer should be \"Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series\"", () => labelsAre(page, el("Datagrid viewer"), "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"));
      await session.step(60, "When user removes \"Cell IC50 Std Dev\" column", () => removeColumn(page, "Cell IC50 Std Dev"));
      await session.step(61, "Then the \"Cell IC50 ± SD\" line of card \"CPD-104065\" in Datagrid viewer should read \"312\"", () => lineReads(page, "Cell IC50 ± SD", "CPD-104065", el("Datagrid viewer"), "312"));
      await session.step(62, "And the \"Cell IC50 ± SD\" line of card \"CPD-103304\" in Datagrid viewer should read \"\"", () => lineReads(page, "Cell IC50 ± SD", "CPD-103304", el("Datagrid viewer"), ""));
    });
    await run.scenario("Deleted rows leave the cards", async () => {
      await session.step(65, "When user selects rows where \"Id\" is one of \"CPD-106868, CPD-102709\"", () => selectWhereOneOf(page, "Id", "CPD-106868, CPD-102709"));
      await session.step(66, "Then Datagrid viewer should show the cards \"CPD-106868, CPD-102709\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106868, CPD-102709"));
      await session.step(67, "When user deletes the selected rows", () => deleteSelected(page));
      await session.step(68, "Then the table should have 358 rows", () => rowCount(page, 358));
      await session.step(69, "And Datagrid viewer should show the message \"Select rows to show them here.\"", () => messageShown(page, el("Datagrid viewer"), "Select rows to show them here."));
    });
    run.finish();
  });
});
