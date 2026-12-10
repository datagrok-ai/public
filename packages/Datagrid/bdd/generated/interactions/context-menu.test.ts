/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/interactions/context-menu.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardCount, cardsShown, clickOnCard, clickOnCardHolding, currentTable, dblclickLabel, extractedColumn, openDemo, pickedCards, rightClickCard, sameColumns} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, fileDownloaded, pressKey, watchDownloads} from '@datagrok-libraries/bdd/bindings/common/steps';
import {selectWhereOneOf, selectedRowCount, tableRows} from '@datagrok-libraries/bdd/bindings/platform/data';
import {taskBarFinished, watchTaskBar} from '@datagrok-libraries/bdd/bindings/platform/events';
import {switchTableView} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {menuLists, menuListsAbove, menuListsDisabled, menuListsEnabled, pickFromOpenMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("The cards' context menu: counts, PowerPoint, Extract to new table, Deselect picked rows", () => {
  const session = feature(test, "features/interactions/context-menu.feature", import.meta.url);
  test("The cards' context menu: counts, PowerPoint, Extract to new table, Deselect picked rows", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 5, page);
    await session.step(14, "Given user is logged in", () => loggedIn(page));
    await session.step(15, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(16, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await run.scenario("The menu counts the cards and the picked ones", async () => {
      await session.step(19, "When user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(20, "Then the open menu should list \"Export all to PowerPoint (12)\" as enabled", () => menuListsEnabled(page, "Export all to PowerPoint (12)"));
      await session.step(21, "And the open menu should list \"Extract all to new table (12)\" as enabled", () => menuListsEnabled(page, "Extract all to new table (12)"));
      await session.step(22, "And the open menu should list \"Export picked to PowerPoint\" as disabled", () => menuListsDisabled(page, "Export picked to PowerPoint"));
      await session.step(23, "And the open menu should list \"Extract picked to new table\" as disabled", () => menuListsDisabled(page, "Extract picked to new table"));
      await session.step(24, "And the open menu should list \"Deselect picked rows\" as disabled", () => menuListsDisabled(page, "Deselect picked rows"));
      await session.step(25, "And the open menu should list \"Deselect picked rows\" above \"Pick Up / Apply\"", () => menuListsAbove(page, "Deselect picked rows", "Pick Up / Apply"));
      await session.step(26, "And the open menu should list \"Properties...\"", () => menuLists(page, "Properties..."));
      await session.step(27, "When user presses Escape", () => pressKey(page, "Escape"));
      await session.step(28, "Then Datagrid viewer should show 12 cards", () => cardCount(page, el("Datagrid viewer"), 12));
      await session.step(29, "When user clicks the card \"CPD-102709\" in Datagrid viewer", () => clickOnCard(page, "CPD-102709", el("Datagrid viewer")));
      await session.step(30, "And user clicks the card \"CPD-106868\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-106868", el("Datagrid viewer"), "Control"));
      await session.step(31, "And user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(32, "Then the open menu should list \"Export picked to PowerPoint (2)\" as enabled", () => menuListsEnabled(page, "Export picked to PowerPoint (2)"));
      await session.step(33, "And the open menu should list \"Extract picked to new table (2)\" as enabled", () => menuListsEnabled(page, "Extract picked to new table (2)"));
      await session.step(34, "And the open menu should list \"Deselect picked rows (2)\" as enabled", () => menuListsEnabled(page, "Deselect picked rows (2)"));
      await session.step(35, "And the open menu should list \"Move to top\" as enabled", () => menuListsEnabled(page, "Move to top"));
      await session.step(36, "When user presses Escape", () => pressKey(page, "Escape"));
      await session.step(37, "Then 12 rows should be selected", () => selectedRowCount(page, 12));
    });
    await run.scenario("Extract opens the picked cards as a new table in a view of its own, in card order, every column kept", async () => {
      await session.step(41, "When user double-clicks the \"IC50 [nM]\" label of Datagrid viewer", () => dblclickLabel(page, "IC50 [nM]", el("Datagrid viewer")));
      await session.step(42, "And user double-clicks the \"IC50 [nM]\" label of Datagrid viewer", () => dblclickLabel(page, "IC50 [nM]", el("Datagrid viewer")));
      await session.step(43, "And user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(44, "And user picks \"Extract picked to new table (2)\" from the open menu", () => pickFromOpenMenu(page, "Extract picked to new table (2)"));
      await session.step(45, "Then the current view should show table \"Compounds (picked)\"", () => currentTable(page, "Compounds (picked)"));
      await session.step(46, "And the \"Id\" column of table \"Compounds (picked)\" should read \"CPD-102709, CPD-106868\"", () => extractedColumn(page, "Id", "Compounds (picked)", "CPD-102709, CPD-106868"));
      await session.step(47, "And table \"Compounds (picked)\" should have the columns of table \"Compounds\"", () => sameColumns(page, "Compounds (picked)", "Compounds"));
      await session.step(48, "When user switches to the \"Compounds\" table view", () => switchTableView(page, "Compounds"));
    });
    await run.scenario("Extract all opens every card as a new table, in card order", async () => {
      await session.step(51, "Given user switches to the \"Compounds\" table view", () => switchTableView(page, "Compounds"));
      await session.step(52, "When user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(53, "And user picks \"Extract all to new table (12)\" from the open menu", () => pickFromOpenMenu(page, "Extract all to new table (12)"));
      await session.step(54, "Then the current view should show table \"Compounds (cards)\"", () => currentTable(page, "Compounds (cards)"));
      await session.step(55, "And table \"Compounds (cards)\" should have 12 rows", () => tableRows(page, "Compounds (cards)", 12));
      await session.step(56, "And the \"Id\" column of table \"Compounds (cards)\" should read \"CPD-104037, CPD-102709, CPD-102458, CPD-103304, CPD-103207, CPD-103170, CPD-104025, CPD-104065, CPD-106879, CPD-106868, CPD-106717, CPD-106429\"", () => extractedColumn(page, "Id", "Compounds (cards)", "CPD-104037, CPD-102709, CPD-102458, CPD-103304, CPD-103207, CPD-103170, CPD-104025, CPD-104065, CPD-106879, CPD-106868, CPD-106717, CPD-106429"));
      await session.step(57, "And table \"Compounds (cards)\" should have the columns of table \"Compounds\"", () => sameColumns(page, "Compounds (cards)", "Compounds"));
      await session.step(58, "When user switches to the \"Compounds\" table view", () => switchTableView(page, "Compounds"));
      await session.step(59, "And user clicks on reset order button of Datagrid viewer", () => clickOn(page, el("reset order button of Datagrid viewer")));
    });
    await run.scenario("Export to PowerPoint downloads Datagrid.pptx, all the cards or the picked ones", async () => {
      await session.step(62, "Given user switches to the \"Compounds\" table view", () => switchTableView(page, "Compounds"));
      await session.step(63, "And user watches downloads", () => watchDownloads(page));
      await session.step(64, "And user watches the task bar", () => watchTaskBar(page));
      await session.step(65, "When user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(66, "And user picks \"Export all to PowerPoint (12)\" from the open menu", () => pickFromOpenMenu(page, "Export all to PowerPoint (12)"));
      await session.step(67, "Then a file \"Datagrid.pptx\" should have been downloaded", () => fileDownloaded(page, "Datagrid.pptx"));
      await session.step(68, "And the task bar should have finished \"Exporting to PowerPoint\"", () => taskBarFinished(page, "Exporting to PowerPoint"));
      await session.step(69, "When user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(70, "And user picks \"Export picked to PowerPoint (2)\" from the open menu", () => pickFromOpenMenu(page, "Export picked to PowerPoint (2)"));
      await session.step(71, "Then a file \"Datagrid.pptx\" should have been downloaded", () => fileDownloaded(page, "Datagrid.pptx"));
    });
    await run.scenario("Deselect picked rows deselects them, so their cards go", async () => {
      await session.step(74, "Given user switches to the \"Compounds\" table view", () => switchTableView(page, "Compounds"));
      await session.step(75, "When user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(76, "And user picks \"Deselect picked rows (2)\" from the open menu", () => pickFromOpenMenu(page, "Deselect picked rows (2)"));
      await session.step(77, "Then 10 rows should be selected", () => selectedRowCount(page, 10));
      await session.step(78, "And Datagrid viewer should show the cards \"CPD-106879, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102458\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106879, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102458"));
      await session.step(79, "And the picked cards of Datagrid viewer should be \"\"", () => pickedCards(page, el("Datagrid viewer"), ""));
      await session.step(80, "When user right-clicks the card \"CPD-106879\" in Datagrid viewer", () => rightClickCard(page, "CPD-106879", el("Datagrid viewer")));
      await session.step(81, "Then the open menu should list \"Deselect picked rows\" as disabled", () => menuListsDisabled(page, "Deselect picked rows"));
      await session.step(82, "When user presses Escape", () => pressKey(page, "Escape"));
    });
    run.finish();
  });
});
