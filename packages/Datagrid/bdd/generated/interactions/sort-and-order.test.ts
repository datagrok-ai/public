/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/interactions/sort-and-order.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardsShown, clickOnCard, clickOnCardHolding, dblclickLabel, firstCards, noSortArrow, openDemo, pickedCards, rightClickCard, sortArrow, statusLine} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, hoverOver, pressKey, selectIn, shouldBe, shouldContainText, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {shouldBeDisabledBecause} from '@datagrok-libraries/bdd/bindings/common/u2-steps';
import {selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {menuListsDisabled, menuListsEnabled, pickFromOpenMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("The order of the cards: a label's sort, moves, Order by, and back", () => {
  const session = feature(test, "features/interactions/sort-and-order.feature", import.meta.url);
  test("The order of the cards: a label's sort, moves, Order by, and back", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 7, page);
    await session.step(11, "Given user is logged in", () => loggedIn(page));
    await session.step(12, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(13, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await run.scenario("A double-click on a label sorts by it: ascending, descending, then the rows' own order", async () => {
      await session.step(16, "When user double-clicks the \"IC50 [nM]\" label of Datagrid viewer", () => dblclickLabel(page, "IC50 [nM]", el("Datagrid viewer")));
      await session.step(17, "Then Datagrid viewer should show the cards \"CPD-106429, CPD-106717, CPD-106868, CPD-106879, CPD-104065, CPD-104025, CPD-103170, CPD-103207, CPD-103304, CPD-102458, CPD-104037, CPD-102709\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106429, CPD-106717, CPD-106868, CPD-106879, CPD-104065, CPD-104025, CPD-103170, CPD-103207, CPD-103304, CPD-102458, CPD-104037, CPD-102709"));
      await session.step(18, "And the \"IC50 [nM]\" label of Datagrid viewer should show the sort arrow \"↑\"", () => sortArrow(page, "IC50 [nM]", el("Datagrid viewer"), "↑"));
      await session.step(19, "And the status line of Datagrid viewer should read \"12 cards, Sorted by IC50 [nM]\"", () => statusLine(page, el("Datagrid viewer"), "12 cards, Sorted by IC50 [nM]"));
      await session.step(20, "When user double-clicks the \"IC50 [nM]\" label of Datagrid viewer", () => dblclickLabel(page, "IC50 [nM]", el("Datagrid viewer")));
      await session.step(21, "Then Datagrid viewer should show the cards \"CPD-104037, CPD-102709, CPD-102458, CPD-103304, CPD-103207, CPD-103170, CPD-104025, CPD-104065, CPD-106879, CPD-106868, CPD-106717, CPD-106429\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-104037, CPD-102709, CPD-102458, CPD-103304, CPD-103207, CPD-103170, CPD-104025, CPD-104065, CPD-106879, CPD-106868, CPD-106717, CPD-106429"));
      await session.step(22, "And the \"IC50 [nM]\" label of Datagrid viewer should show the sort arrow \"↓\"", () => sortArrow(page, "IC50 [nM]", el("Datagrid viewer"), "↓"));
      await session.step(23, "When user double-clicks the \"IC50 [nM]\" label of Datagrid viewer", () => dblclickLabel(page, "IC50 [nM]", el("Datagrid viewer")));
      await session.step(24, "Then Datagrid viewer should show the cards \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
      await session.step(25, "And the \"IC50 [nM]\" label of Datagrid viewer should show no sort arrow", () => noSortArrow(page, "IC50 [nM]", el("Datagrid viewer")));
      await session.step(26, "And the status line of Datagrid viewer should read \"12 cards\"", () => statusLine(page, el("Datagrid viewer"), "12 cards"));
    });
    await run.scenario("Qualified values sort next to their number and empty values last, either way; the status line's ✕ resets", async () => {
      await session.step(29, "When user double-clicks the \"hERG IC50 [µM]\" label of Datagrid viewer", () => dblclickLabel(page, "hERG IC50 [µM]", el("Datagrid viewer")));
      await session.step(30, "Then Datagrid viewer should show the cards \"CPD-106868, CPD-104025, CPD-104065, CPD-102458, CPD-103207, CPD-103304, CPD-106879, CPD-103170, CPD-102709, CPD-106717, CPD-106429, CPD-104037\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106868, CPD-104025, CPD-104065, CPD-102458, CPD-103207, CPD-103304, CPD-106879, CPD-103170, CPD-102709, CPD-106717, CPD-106429, CPD-104037"));
      await session.step(31, "When user double-clicks the \"hERG IC50 [µM]\" label of Datagrid viewer", () => dblclickLabel(page, "hERG IC50 [µM]", el("Datagrid viewer")));
      await session.step(32, "Then Datagrid viewer should show the cards \"CPD-106879, CPD-103170, CPD-102709, CPD-103304, CPD-103207, CPD-102458, CPD-104065, CPD-104025, CPD-106868, CPD-106717, CPD-106429, CPD-104037\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106879, CPD-103170, CPD-102709, CPD-103304, CPD-103207, CPD-102458, CPD-104065, CPD-104025, CPD-106868, CPD-106717, CPD-106429, CPD-104037"));
      await session.step(33, "And the \"IC50 [nM]\" label of Datagrid viewer should show no sort arrow", () => noSortArrow(page, "IC50 [nM]", el("Datagrid viewer")));
      await session.step(34, "When user clicks on reset order button of Datagrid viewer", () => clickOn(page, el("reset order button of Datagrid viewer")));
      await session.step(35, "Then the first cards of Datagrid viewer should be \"CPD-106879, CPD-106868, CPD-106717\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106717"));
      await session.step(36, "And the \"hERG IC50 [µM]\" label of Datagrid viewer should show no sort arrow", () => noSortArrow(page, "hERG IC50 [µM]", el("Datagrid viewer")));
    });
    await run.scenario("The picked cards move to the top, down, to the bottom and up", async () => {
      await session.step(39, "When user clicks the card \"CPD-106429\" in Datagrid viewer", () => clickOnCard(page, "CPD-106429", el("Datagrid viewer")));
      await session.step(40, "And user right-clicks the card \"CPD-106429\" in Datagrid viewer", () => rightClickCard(page, "CPD-106429", el("Datagrid viewer")));
      await session.step(41, "And user picks \"Move to top\" from the open menu", () => pickFromOpenMenu(page, "Move to top"));
      await session.step(42, "Then the first cards of Datagrid viewer should be \"CPD-106429, CPD-106879, CPD-106868, CPD-106717\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106429, CPD-106879, CPD-106868, CPD-106717"));
      await session.step(43, "And the status line of Datagrid viewer should read \"12 cards, Custom order\"", () => statusLine(page, el("Datagrid viewer"), "12 cards, Custom order"));
      await session.step(44, "When user right-clicks the card \"CPD-106429\" in Datagrid viewer", () => rightClickCard(page, "CPD-106429", el("Datagrid viewer")));
      await session.step(45, "And user picks \"Move down\" from the open menu", () => pickFromOpenMenu(page, "Move down"));
      await session.step(46, "And user right-clicks the card \"CPD-106429\" in Datagrid viewer", () => rightClickCard(page, "CPD-106429", el("Datagrid viewer")));
      await session.step(47, "And user picks \"Move down\" from the open menu", () => pickFromOpenMenu(page, "Move down"));
      await session.step(48, "Then the first cards of Datagrid viewer should be \"CPD-106879, CPD-106868, CPD-106429, CPD-106717\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106429, CPD-106717"));
      await session.step(49, "When user right-clicks the card \"CPD-106429\" in Datagrid viewer", () => rightClickCard(page, "CPD-106429", el("Datagrid viewer")));
      await session.step(50, "And user picks \"Move to bottom\" from the open menu", () => pickFromOpenMenu(page, "Move to bottom"));
      await session.step(51, "And user right-clicks the card \"CPD-106429\" in Datagrid viewer", () => rightClickCard(page, "CPD-106429", el("Datagrid viewer")));
      await session.step(52, "And user picks \"Move up\" from the open menu", () => pickFromOpenMenu(page, "Move up"));
      await session.step(53, "Then Datagrid viewer should show the cards \"CPD-106879, CPD-106868, CPD-106717, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-106429, CPD-102458\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106717, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-106429, CPD-102458"));
      await session.step(54, "And the picked cards of Datagrid viewer should be \"CPD-106429\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106429"));
      await session.step(55, "When user clicks the card \"CPD-103170\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-103170", el("Datagrid viewer"), "Control"));
      await session.step(56, "And user right-clicks the card \"CPD-103170\" in Datagrid viewer", () => rightClickCard(page, "CPD-103170", el("Datagrid viewer")));
      await session.step(57, "And user picks \"Move to top\" from the open menu", () => pickFromOpenMenu(page, "Move to top"));
      await session.step(58, "Then the first cards of Datagrid viewer should be \"CPD-103170, CPD-106429, CPD-106879\"", () => firstCards(page, el("Datagrid viewer"), "CPD-103170, CPD-106429, CPD-106879"));
      await session.step(59, "When user right-clicks the card \"CPD-106879\" in Datagrid viewer", () => rightClickCard(page, "CPD-106879", el("Datagrid viewer")));
      await session.step(60, "And user picks \"Reset order\" from the open menu", () => pickFromOpenMenu(page, "Reset order"));
      await session.step(61, "Then the first cards of Datagrid viewer should be \"CPD-106879, CPD-106868, CPD-106717\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106717"));
      await session.step(62, "And the status line of Datagrid viewer should read \"12 cards\"", () => statusLine(page, el("Datagrid viewer"), "12 cards"));
      await session.step(63, "And the picked cards of Datagrid viewer should be \"CPD-106429, CPD-103170\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106429, CPD-103170"));
      await session.step(64, "When user clicks the card \"CPD-106429\" in Datagrid viewer", () => clickOnCard(page, "CPD-106429", el("Datagrid viewer")));
      await session.step(65, "And user clicks the card \"CPD-106429\" in Datagrid viewer", () => clickOnCard(page, "CPD-106429", el("Datagrid viewer")));
    });
    await run.scenario("With nothing picked the moves are off and say why; Reset order is off while the order is the rows'", async () => {
      await session.step(68, "When user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(69, "Then the open menu should list \"Move to top\" as disabled", () => menuListsDisabled(page, "Move to top"));
      await session.step(70, "When user hovers over \"Move to top\" menu item", () => hoverOver(page, el("\"Move to top\" menu item")));
      await session.step(71, "Then tooltip should contain text \"Click a card to pick it first\"", () => shouldContainText(page, el("tooltip"), "Click a card to pick it first"));
      await session.step(72, "And the open menu should list \"Move down\" as disabled", () => menuListsDisabled(page, "Move down"));
      await session.step(73, "And the open menu should list \"Reset order\" as disabled", () => menuListsDisabled(page, "Reset order"));
      await session.step(74, "When user hovers over \"Reset order\" menu item", () => hoverOver(page, el("\"Reset order\" menu item")));
      await session.step(75, "Then tooltip should contain text \"The cards are in their usual order\"", () => shouldContainText(page, el("tooltip"), "The cards are in their usual order"));
      await session.step(76, "And the open menu should list \"Order by...\" as enabled", () => menuListsEnabled(page, "Order by..."));
      await session.step(77, "When user presses Escape", () => pressKey(page, "Escape"));
      await session.step(78, "Then the picked cards of Datagrid viewer should be \"\"", () => pickedCards(page, el("Datagrid viewer"), ""));
    });
    await run.scenario("Order by a column, descending", async () => {
      await session.step(81, "When user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(82, "And user picks \"Order by...\" from the open menu", () => pickFromOpenMenu(page, "Order by..."));
      await session.step(83, "Then Order by dialog should be visible", () => shouldBe(page, el("Order by dialog"), "visible"));
      await session.step(84, "When user selects \"LogD\" in Column input", () => selectIn(page, "LogD", el("Column input")));
      await session.step(85, "And user selects \"Descending\" in Direction input", () => selectIn(page, "Descending", el("Direction input")));
      await session.step(86, "And user clicks on ORDER button", () => clickOn(page, el("ORDER button")));
      await session.step(87, "Then Datagrid viewer should show the cards \"CPD-104065, CPD-102458, CPD-106717, CPD-104037, CPD-106868, CPD-106429, CPD-103304, CPD-106879, CPD-103170, CPD-102709, CPD-104025, CPD-103207\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-104065, CPD-102458, CPD-106717, CPD-104037, CPD-106868, CPD-106429, CPD-103304, CPD-106879, CPD-103170, CPD-102709, CPD-104025, CPD-103207"));
      await session.step(88, "And the status line of Datagrid viewer should read \"12 cards, Sorted by LogD\"", () => statusLine(page, el("Datagrid viewer"), "12 cards, Sorted by LogD"));
      await session.step(89, "And the \"LogD\" label of Datagrid viewer should show the sort arrow \"↓\"", () => sortArrow(page, "LogD", el("Datagrid viewer"), "↓"));
      await session.step(90, "When user clicks on reset order button of Datagrid viewer", () => clickOn(page, el("reset order button of Datagrid viewer")));
    });
    await run.scenario("Order by IDs puts the typed IDs first, in the order typed, and names the ones no card has", async () => {
      await session.step(93, "When user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(94, "And user picks \"Order by...\" from the open menu", () => pickFromOpenMenu(page, "Order by..."));
      await session.step(95, "And user selects \"By IDs\" in Order input", () => selectIn(page, "By IDs", el("Order input")));
      await session.step(96, "And user types \"XYZ-1\" into IDs text area", () => typeInto(page, "XYZ-1", el("IDs text area")));
      await session.step(97, "Then ORDER button should be disabled because \"No card has these IDs\"", () => shouldBeDisabledBecause(page, el("ORDER button"), "No card has these IDs"));
      await session.step(98, "When user types \"cpd-103304; CPD-102458,XYZ-1\" into IDs text area", () => typeInto(page, "cpd-103304; CPD-102458,XYZ-1", el("IDs text area")));
      await session.step(99, "Then Order by dialog should contain text \"Not found: XYZ-1\"", () => shouldContainText(page, el("Order by dialog"), "Not found: XYZ-1"));
      await session.step(100, "When user clicks on ORDER button", () => clickOn(page, el("ORDER button")));
      await session.step(101, "Then the first cards of Datagrid viewer should be \"CPD-103304, CPD-102458, CPD-106879, CPD-106868\"", () => firstCards(page, el("Datagrid viewer"), "CPD-103304, CPD-102458, CPD-106879, CPD-106868"));
      await session.step(102, "And the status line of Datagrid viewer should read \"12 cards, Custom order\"", () => statusLine(page, el("Datagrid viewer"), "12 cards, Custom order"));
      await session.step(103, "When user clicks on reset order button of Datagrid viewer", () => clickOn(page, el("reset order button of Datagrid viewer")));
    });
    await run.scenario("Escape closes Order by and changes nothing", async () => {
      await session.step(106, "When user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(107, "And user picks \"Order by...\" from the open menu", () => pickFromOpenMenu(page, "Order by..."));
      await session.step(108, "And user selects \"LogD\" in Column input", () => selectIn(page, "LogD", el("Column input")));
      await session.step(109, "And user presses Escape", () => pressKey(page, "Escape"));
      await session.step(110, "Then Order by dialog should be absent", () => shouldBe(page, el("Order by dialog"), "absent"));
      await session.step(111, "And the first cards of Datagrid viewer should be \"CPD-106879, CPD-106868, CPD-106717\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106717"));
      await session.step(112, "And the status line of Datagrid viewer should read \"12 cards\"", () => statusLine(page, el("Datagrid viewer"), "12 cards"));
    });
    run.finish();
  });
});
