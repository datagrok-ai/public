/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/cards/select-mode.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardCount, clickOnCard, clickOnCardHolding, firstCards, messageShown, openDemo, selectedCards, sortGrid} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {filterBetween, filterTo, noneSelected, onlyOfAnySelected, onlyOfSelected, resetFilter, selectWhereOneOf, selectedRowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {setProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Select mode: the cards are the filtered rows, clicks select them", () => {
  const session = feature(test, "features/cards/select-mode.feature", import.meta.url);
  test("Select mode: the cards are the filtered rows, clicks select them", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 5, page);
    await session.step(11, "Given user is logged in", () => loggedIn(page));
    await session.step(12, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(13, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await session.step(14, "And user sets \"Mode\" property of Datagrid viewer to \"Select\"", () => setProperty(page, "Mode", el("Datagrid viewer"), "Select"));
    await run.scenario("The cards are the filtered rows, the selected ones marked", async () => {
      await session.step(17, "When user filters rows where \"Series\" is \"Hydroxypiperidines\"", () => filterTo(page, "Series", "Hydroxypiperidines"));
      await session.step(18, "Then Datagrid viewer should show 45 cards", () => cardCount(page, el("Datagrid viewer"), 45));
      await session.step(19, "And the first cards of Datagrid viewer should be \"CPD-103304, CPD-103207, CPD-103177, CPD-103170, CPD-103075\"", () => firstCards(page, el("Datagrid viewer"), "CPD-103304, CPD-103207, CPD-103177, CPD-103170, CPD-103075"));
      await session.step(20, "And the cards marked as selected in Datagrid viewer should be \"CPD-103304, CPD-103207, CPD-103170, CPD-102709\"", () => selectedCards(page, el("Datagrid viewer"), "CPD-103304, CPD-103207, CPD-103170, CPD-102709"));
      await session.step(21, "When user resets the filter", () => resetFilter(page));
      await session.step(22, "Then Datagrid viewer should show 360 cards", () => cardCount(page, el("Datagrid viewer"), 360));
    });
    await run.scenario("The cards follow the order of the grid", async () => {
      await session.step(25, "Given user filters rows where \"Series\" is \"Hydroxypiperidines\"", () => filterTo(page, "Series", "Hydroxypiperidines"));
      await session.step(26, "When user sorts the grid by \"pIC50\" descending", () => sortGrid(page, "pIC50", "descending"));
      await session.step(27, "Then the first cards of Datagrid viewer should be \"CPD-102704, CPD-102495, CPD-101977, CPD-103170\"", () => firstCards(page, el("Datagrid viewer"), "CPD-102704, CPD-102495, CPD-101977, CPD-103170"));
      await session.step(28, "When user sorts the grid by \"Id\" ascending", () => sortGrid(page, "Id", "ascending"));
      await session.step(29, "Then the first cards of Datagrid viewer should be \"CPD-100303, CPD-100347, CPD-100378, CPD-100408, CPD-100538\"", () => firstCards(page, el("Datagrid viewer"), "CPD-100303, CPD-100347, CPD-100378, CPD-100408, CPD-100538"));
      await session.step(31, "When user sorts the grid by \"Id\" descending", () => sortGrid(page, "Id", "descending"));
      await session.step(32, "Then the first cards of Datagrid viewer should be \"CPD-103304, CPD-103207, CPD-103177, CPD-103170, CPD-103075\"", () => firstCards(page, el("Datagrid viewer"), "CPD-103304, CPD-103207, CPD-103177, CPD-103170, CPD-103075"));
      await session.step(33, "And user resets the filter", () => resetFilter(page));
    });
    await run.scenario("Clicks write the table's selection", async () => {
      await session.step(36, "Given user filters rows where \"Series\" is \"Hydroxypiperidines\"", () => filterTo(page, "Series", "Hydroxypiperidines"));
      await session.step(37, "When user clicks the card \"CPD-103177\" in Datagrid viewer", () => clickOnCard(page, "CPD-103177", el("Datagrid viewer")));
      await session.step(38, "Then only rows where \"Id\" is \"CPD-103177\" should be selected", () => onlyOfSelected(page, "Id", "CPD-103177"));
      await session.step(39, "And the cards marked as selected in Datagrid viewer should be \"CPD-103177\"", () => selectedCards(page, el("Datagrid viewer"), "CPD-103177"));
      await session.step(40, "When user clicks the card \"CPD-103075\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-103075", el("Datagrid viewer"), "Control"));
      await session.step(41, "Then 2 rows should be selected", () => selectedRowCount(page, 2));
      await session.step(42, "And the cards marked as selected in Datagrid viewer should be \"CPD-103177, CPD-103075\"", () => selectedCards(page, el("Datagrid viewer"), "CPD-103177, CPD-103075"));
      await session.step(43, "When user clicks the card \"CPD-103304\" in Datagrid viewer holding Shift", () => clickOnCardHolding(page, "CPD-103304", el("Datagrid viewer"), "Shift"));
      await session.step(44, "Then the cards marked as selected in Datagrid viewer should be \"CPD-103304, CPD-103207, CPD-103177, CPD-103170, CPD-103075\"", () => selectedCards(page, el("Datagrid viewer"), "CPD-103304, CPD-103207, CPD-103177, CPD-103170, CPD-103075"));
      await session.step(45, "And 5 rows should be selected", () => selectedRowCount(page, 5));
      await session.step(46, "When user clicks the card \"CPD-103207\" in Datagrid viewer", () => clickOnCard(page, "CPD-103207", el("Datagrid viewer")));
      await session.step(47, "And user clicks the card \"CPD-103207\" in Datagrid viewer", () => clickOnCard(page, "CPD-103207", el("Datagrid viewer")));
      await session.step(48, "Then no rows should be selected", () => noneSelected(page));
      await session.step(49, "And user resets the filter", () => resetFilter(page));
    });
    await run.scenario("A selection changed elsewhere moves Shift's start to the first selected card", async () => {
      await session.step(52, "Given user filters rows where \"Series\" is \"Hydroxypiperidines\"", () => filterTo(page, "Series", "Hydroxypiperidines"));
      await session.step(53, "When user clicks the card \"CPD-103177\" in Datagrid viewer", () => clickOnCard(page, "CPD-103177", el("Datagrid viewer")));
      await session.step(54, "And user selects rows where \"Id\" is one of \"CPD-103207, CPD-103075\"", () => selectWhereOneOf(page, "Id", "CPD-103207, CPD-103075"));
      await session.step(55, "Then the cards marked as selected in Datagrid viewer should be \"CPD-103207, CPD-103075\"", () => selectedCards(page, el("Datagrid viewer"), "CPD-103207, CPD-103075"));
      await session.step(56, "When user clicks the card \"CPD-103170\" in Datagrid viewer holding Shift", () => clickOnCardHolding(page, "CPD-103170", el("Datagrid viewer"), "Shift"));
      await session.step(57, "Then the cards marked as selected in Datagrid viewer should be \"CPD-103207, CPD-103177, CPD-103170\"", () => selectedCards(page, el("Datagrid viewer"), "CPD-103207, CPD-103177, CPD-103170"));
      await session.step(58, "And only rows where \"Id\" is one of \"CPD-103207, CPD-103177, CPD-103170\" should be selected", () => onlyOfAnySelected(page, "Id", "CPD-103207, CPD-103177, CPD-103170"));
      await session.step(59, "When user clicks the card \"CPD-103075\" in Datagrid viewer holding Shift", () => clickOnCardHolding(page, "CPD-103075", el("Datagrid viewer"), "Shift"));
      await session.step(60, "Then the cards marked as selected in Datagrid viewer should be \"CPD-103207, CPD-103177, CPD-103170, CPD-103075\"", () => selectedCards(page, el("Datagrid viewer"), "CPD-103207, CPD-103177, CPD-103170, CPD-103075"));
      await session.step(61, "And user resets the filter", () => resetFilter(page));
    });
    await run.scenario("No row passing the filter leaves a line saying so", async () => {
      await session.step(64, "When user filters rows where \"pIC50\" is between 20 and 30", () => filterBetween(page, "pIC50", 20, 30));
      await session.step(65, "Then Datagrid viewer should show the message \"No rows pass the filter.\"", () => messageShown(page, el("Datagrid viewer"), "No rows pass the filter."));
      await session.step(66, "When user resets the filter", () => resetFilter(page));
      await session.step(67, "Then Datagrid viewer should show 360 cards", () => cardCount(page, el("Datagrid viewer"), 360));
    });
    run.finish();
  });
});
