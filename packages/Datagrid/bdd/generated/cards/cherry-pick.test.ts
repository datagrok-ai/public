/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/cards/cherry-pick.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardCount, cardsShown, clickOnCard, clickOnCardHolding, firstCards, insertCopy, openDemo, pickedCards, rightClickCard} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {filterTo, resetFilter, rowCount, selectWhereOneOf, selectedRowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {pickFromOpenMenu, setProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Cherry pick: the cards are the selected rows, clicks pick among them", () => {
  const session = feature(test, "features/cards/cherry-pick.feature", import.meta.url);
  test("Cherry pick: the cards are the selected rows, clicks pick among them", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 6, page);
    await session.step(13, "Given user is logged in", () => loggedIn(page));
    await session.step(14, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(15, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await run.scenario("The cards are the selected rows that pass the filter, in table order", async () => {
      await session.step(18, "Then Datagrid viewer should show the cards \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
      await session.step(19, "When user filters rows where \"Series\" is \"Diazabicyclooctanes\"", () => filterTo(page, "Series", "Diazabicyclooctanes"));
      await session.step(20, "Then Datagrid viewer should show the cards \"CPD-106879, CPD-106868, CPD-106717, CPD-106429\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106717, CPD-106429"));
      await session.step(21, "When user selects rows where \"Id\" is one of \"CPD-106717, CPD-104065, CPD-106879\"", () => selectWhereOneOf(page, "Id", "CPD-106717, CPD-104065, CPD-106879"));
      await session.step(22, "Then Datagrid viewer should show the cards \"CPD-106879, CPD-106717\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106879, CPD-106717"));
      await session.step(23, "When user resets the filter", () => resetFilter(page));
      await session.step(24, "Then Datagrid viewer should show the cards \"CPD-106879, CPD-106717, CPD-104065\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106879, CPD-106717, CPD-104065"));
      await session.step(25, "When user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
      await session.step(26, "Then Datagrid viewer should show 12 cards", () => cardCount(page, el("Datagrid viewer"), 12));
    });
    await run.scenario("Shift with no card clicked picks just that one, after a clearing click runs from it; Shift with Control toggles", async () => {
      await session.step(30, "When user clicks the card \"CPD-104037\" in Datagrid viewer holding Shift", () => clickOnCardHolding(page, "CPD-104037", el("Datagrid viewer"), "Shift"));
      await session.step(31, "Then the picked cards of Datagrid viewer should be \"CPD-104037\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-104037"));
      await session.step(32, "When user clicks the card \"CPD-104037\" in Datagrid viewer", () => clickOnCard(page, "CPD-104037", el("Datagrid viewer")));
      await session.step(33, "Then the picked cards of Datagrid viewer should be \"\"", () => pickedCards(page, el("Datagrid viewer"), ""));
      await session.step(34, "When user clicks the card \"CPD-103207\" in Datagrid viewer holding Shift", () => clickOnCardHolding(page, "CPD-103207", el("Datagrid viewer"), "Shift"));
      await session.step(35, "Then the picked cards of Datagrid viewer should be \"CPD-104037, CPD-104025, CPD-103304, CPD-103207\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-104037, CPD-104025, CPD-103304, CPD-103207"));
      await session.step(36, "When user clicks the card \"CPD-106717\" in Datagrid viewer holding Control+Shift", () => clickOnCardHolding(page, "CPD-106717", el("Datagrid viewer"), "Control+Shift"));
      await session.step(37, "Then the picked cards of Datagrid viewer should be \"CPD-106717, CPD-104037, CPD-104025, CPD-103304, CPD-103207\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106717, CPD-104037, CPD-104025, CPD-103304, CPD-103207"));
      await session.step(38, "When user clicks the card \"CPD-104025\" in Datagrid viewer holding Control+Shift", () => clickOnCardHolding(page, "CPD-104025", el("Datagrid viewer"), "Control+Shift"));
      await session.step(39, "Then the picked cards of Datagrid viewer should be \"CPD-106717, CPD-104037, CPD-103304, CPD-103207\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106717, CPD-104037, CPD-103304, CPD-103207"));
      await session.step(40, "And 12 rows should be selected", () => selectedRowCount(page, 12));
      await session.step(41, "When user clicks the card \"CPD-106717\" in Datagrid viewer", () => clickOnCard(page, "CPD-106717", el("Datagrid viewer")));
      await session.step(42, "And user clicks the card \"CPD-106717\" in Datagrid viewer", () => clickOnCard(page, "CPD-106717", el("Datagrid viewer")));
      await session.step(43, "Then the picked cards of Datagrid viewer should be \"\"", () => pickedCards(page, el("Datagrid viewer"), ""));
    });
    await run.scenario("A click picks only that card; a click on the only picked card clears it", async () => {
      await session.step(46, "When user clicks the card \"CPD-106717\" in Datagrid viewer", () => clickOnCard(page, "CPD-106717", el("Datagrid viewer")));
      await session.step(47, "Then the picked cards of Datagrid viewer should be \"CPD-106717\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106717"));
      await session.step(48, "When user clicks the card \"CPD-103170\" in Datagrid viewer", () => clickOnCard(page, "CPD-103170", el("Datagrid viewer")));
      await session.step(49, "Then the picked cards of Datagrid viewer should be \"CPD-103170\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-103170"));
      await session.step(50, "And 12 rows should be selected", () => selectedRowCount(page, 12));
      await session.step(51, "When user clicks the card \"CPD-103170\" in Datagrid viewer", () => clickOnCard(page, "CPD-103170", el("Datagrid viewer")));
      await session.step(52, "Then the picked cards of Datagrid viewer should be \"\"", () => pickedCards(page, el("Datagrid viewer"), ""));
    });
    await run.scenario("Control adds or drops a card; Shift picks the run from the card clicked last, one just dropped too", async () => {
      await session.step(55, "When user clicks the card \"CPD-106868\" in Datagrid viewer", () => clickOnCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(56, "And user clicks the card \"CPD-104065\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-104065", el("Datagrid viewer"), "Control"));
      await session.step(57, "Then the picked cards of Datagrid viewer should be \"CPD-106868, CPD-104065\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106868, CPD-104065"));
      await session.step(58, "When user clicks the card \"CPD-106868\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-106868", el("Datagrid viewer"), "Control"));
      await session.step(59, "Then the picked cards of Datagrid viewer should be \"CPD-104065\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-104065"));
      await session.step(60, "When user clicks the card \"CPD-106429\" in Datagrid viewer holding Shift", () => clickOnCardHolding(page, "CPD-106429", el("Datagrid viewer"), "Shift"));
      await session.step(61, "Then the picked cards of Datagrid viewer should be \"CPD-106868, CPD-106717, CPD-106429\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106868, CPD-106717, CPD-106429"));
      await session.step(62, "When user clicks the card \"CPD-104037\" in Datagrid viewer holding Shift", () => clickOnCardHolding(page, "CPD-104037", el("Datagrid viewer"), "Shift"));
      await session.step(63, "Then the picked cards of Datagrid viewer should be \"CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037"));
      await session.step(64, "When user clicks the card \"CPD-103304\" in Datagrid viewer", () => clickOnCard(page, "CPD-103304", el("Datagrid viewer")));
      await session.step(65, "And user clicks the card \"CPD-104065\" in Datagrid viewer holding Shift", () => clickOnCardHolding(page, "CPD-104065", el("Datagrid viewer"), "Shift"));
      await session.step(66, "Then the picked cards of Datagrid viewer should be \"CPD-104065, CPD-104037, CPD-104025, CPD-103304\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-104065, CPD-104037, CPD-104025, CPD-103304"));
      await session.step(67, "And 12 rows should be selected", () => selectedRowCount(page, 12));
      await session.step(68, "When user clicks the card \"CPD-104065\" in Datagrid viewer", () => clickOnCard(page, "CPD-104065", el("Datagrid viewer")));
      await session.step(69, "And user clicks the card \"CPD-104065\" in Datagrid viewer", () => clickOnCard(page, "CPD-104065", el("Datagrid viewer")));
      await session.step(70, "Then the picked cards of Datagrid viewer should be \"\"", () => pickedCards(page, el("Datagrid viewer"), ""));
    });
    await run.scenario("Picks survive a change of the cards; a card filtered out comes back picked", async () => {
      await session.step(73, "When user clicks the card \"CPD-104065\" in Datagrid viewer", () => clickOnCard(page, "CPD-104065", el("Datagrid viewer")));
      await session.step(74, "And user clicks the card \"CPD-106717\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-106717", el("Datagrid viewer"), "Control"));
      await session.step(75, "And user filters rows where \"Series\" is \"Diazabicyclooctanes\"", () => filterTo(page, "Series", "Diazabicyclooctanes"));
      await session.step(76, "Then Datagrid viewer should show the cards \"CPD-106879, CPD-106868, CPD-106717, CPD-106429\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106717, CPD-106429"));
      await session.step(77, "And the picked cards of Datagrid viewer should be \"CPD-106717\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106717"));
      await session.step(78, "When user resets the filter", () => resetFilter(page));
      await session.step(79, "Then Datagrid viewer should show 12 cards", () => cardCount(page, el("Datagrid viewer"), 12));
      await session.step(80, "And the picked cards of Datagrid viewer should be \"CPD-106717, CPD-104065\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106717, CPD-104065"));
      await session.step(81, "When user sets \"Card Width\" property of Datagrid viewer to \"180\"", () => setProperty(page, "Card Width", el("Datagrid viewer"), "180"));
      await session.step(82, "Then the picked cards of Datagrid viewer should be \"CPD-106717, CPD-104065\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106717, CPD-104065"));
      await session.step(83, "When user sets \"Card Width\" property of Datagrid viewer to \"160\"", () => setProperty(page, "Card Width", el("Datagrid viewer"), "160"));
      await session.step(84, "And user clicks the card \"CPD-106717\" in Datagrid viewer", () => clickOnCard(page, "CPD-106717", el("Datagrid viewer")));
      await session.step(85, "Then the picked cards of Datagrid viewer should be \"CPD-106717\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106717"));
      await session.step(86, "When user clicks the card \"CPD-106717\" in Datagrid viewer", () => clickOnCard(page, "CPD-106717", el("Datagrid viewer")));
      await session.step(87, "Then the picked cards of Datagrid viewer should be \"\"", () => pickedCards(page, el("Datagrid viewer"), ""));
    });
    await run.scenario("A row of a picked compound inserted among the rows leaves the picks and the order on their compounds", async () => {
      await session.step(90, "When user clicks the card \"CPD-104065\" in Datagrid viewer", () => clickOnCard(page, "CPD-104065", el("Datagrid viewer")));
      await session.step(91, "And user clicks the card \"CPD-103170\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-103170", el("Datagrid viewer"), "Control"));
      await session.step(92, "And user right-clicks the card \"CPD-103170\" in Datagrid viewer", () => rightClickCard(page, "CPD-103170", el("Datagrid viewer")));
      await session.step(93, "And user picks \"Move to top\" from the open menu", () => pickFromOpenMenu(page, "Move to top"));
      await session.step(94, "Then the first cards of Datagrid viewer should be \"CPD-104065, CPD-103170, CPD-106879\"", () => firstCards(page, el("Datagrid viewer"), "CPD-104065, CPD-103170, CPD-106879"));
      await session.step(95, "When user inserts a selected copy of the row of card \"CPD-104065\" above it", () => insertCopy(page, "CPD-104065"));
      await session.step(96, "Then the table should have 361 rows", () => rowCount(page, 361));
      await session.step(97, "And Datagrid viewer should show 13 cards", () => cardCount(page, el("Datagrid viewer"), 13));
      await session.step(98, "And the first cards of Datagrid viewer should be \"CPD-104065, CPD-103170, CPD-106879\"", () => firstCards(page, el("Datagrid viewer"), "CPD-104065, CPD-103170, CPD-106879"));
      await session.step(99, "And the picked cards of Datagrid viewer should be \"CPD-104065, CPD-103170\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-104065, CPD-103170"));
      await session.step(100, "When user right-clicks the card \"CPD-106879\" in Datagrid viewer", () => rightClickCard(page, "CPD-106879", el("Datagrid viewer")));
      await session.step(101, "And user picks \"Reset order\" from the open menu", () => pickFromOpenMenu(page, "Reset order"));
      await session.step(102, "Then Datagrid viewer should show the cards \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
      await session.step(103, "And the picked cards of Datagrid viewer should be \"CPD-104065, CPD-103170\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-104065, CPD-103170"));
    });
    run.finish();
  });
});
