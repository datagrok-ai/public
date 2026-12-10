/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/interactions/drag-and-drop.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {clickOnCard, clickOnCardHolding, dragCardHeld, dragCardTo, firstCards, letGo, openDemo, pickedCards, statusLine, trembleClick} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, pressKey} from '@datagrok-libraries/bdd/bindings/common/steps';
import {selectWhereOneOf, selectedRowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {contextPanelClosed} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Drag and drop: cards into a new order", () => {
  const session = feature(test, "features/interactions/drag-and-drop.feature", import.meta.url);
  test("A card dragged onto another row lands there, in a custom order that Reset order undoes", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await session.step(13, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(16, "When user drags the card \"CPD-106879\" after the card \"CPD-104065\" in Datagrid viewer", () => dragCardTo(page, "CPD-106879", "after", "CPD-104065", el("Datagrid viewer")));
    await session.step(17, "Then the first cards of Datagrid viewer should be \"CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-106879, CPD-104037\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-106879, CPD-104037"));
    await session.step(18, "And the status line of Datagrid viewer should read \"12 cards, Custom order\"", () => statusLine(page, el("Datagrid viewer"), "12 cards, Custom order"));
    await session.step(19, "And the picked cards of Datagrid viewer should be \"\"", () => pickedCards(page, el("Datagrid viewer"), ""));
    await session.step(20, "When user clicks on reset order button of Datagrid viewer", () => clickOn(page, el("reset order button of Datagrid viewer")));
    await session.step(21, "Then the first cards of Datagrid viewer should be \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037"));
    await session.step(22, "And the status line of Datagrid viewer should read \"12 cards\"", () => statusLine(page, el("Datagrid viewer"), "12 cards"));
  });
  test("Three picked cards move together, in their order, and stay picked", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await session.step(13, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(25, "When user clicks the card \"CPD-106868\" in Datagrid viewer", () => clickOnCard(page, "CPD-106868", el("Datagrid viewer")));
    await session.step(26, "And user clicks the card \"CPD-106429\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-106429", el("Datagrid viewer"), "Control"));
    await session.step(27, "And user clicks the card \"CPD-104037\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-104037", el("Datagrid viewer"), "Control"));
    await session.step(28, "And user drags the card \"CPD-104037\" before the card \"CPD-106879\" in Datagrid viewer", () => dragCardTo(page, "CPD-104037", "before", "CPD-106879", el("Datagrid viewer")));
    await session.step(29, "Then the first cards of Datagrid viewer should be \"CPD-106868, CPD-106429, CPD-104037, CPD-106879, CPD-106717, CPD-104065, CPD-104025\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106868, CPD-106429, CPD-104037, CPD-106879, CPD-106717, CPD-104065, CPD-104025"));
    await session.step(30, "And the picked cards of Datagrid viewer should be \"CPD-106868, CPD-106429, CPD-104037\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106868, CPD-106429, CPD-104037"));
    await session.step(31, "And the status line of Datagrid viewer should read \"12 cards, Custom order\"", () => statusLine(page, el("Datagrid viewer"), "12 cards, Custom order"));
    await session.step(32, "And 12 rows should be selected", () => selectedRowCount(page, 12));
  });
  test("Escape cancels a drag: the order stays, and letting go is no click", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await session.step(13, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(35, "When user drags the card \"CPD-106879\" after the card \"CPD-104065\" in Datagrid viewer and holds it", () => dragCardHeld(page, "CPD-106879", "after", "CPD-104065", el("Datagrid viewer")));
    await session.step(36, "And user presses Escape", () => pressKey(page, "Escape"));
    await session.step(37, "And user lets go of the mouse button", () => letGo(page));
    await session.step(38, "And user presses Escape", () => pressKey(page, "Escape"));
    await session.step(39, "Then the first cards of Datagrid viewer should be \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037"));
    await session.step(40, "And the status line of Datagrid viewer should read \"12 cards\"", () => statusLine(page, el("Datagrid viewer"), "12 cards"));
    await session.step(41, "And the picked cards of Datagrid viewer should be \"\"", () => pickedCards(page, el("Datagrid viewer"), ""));
    await session.step(42, "And 12 rows should be selected", () => selectedRowCount(page, 12));
  });
  test("A press that trembles a few pixels is a click, not a drag", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await session.step(13, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(45, "When user presses the card \"CPD-104065\" in Datagrid viewer with a 3 px tremor and lets go", () => trembleClick(page, "CPD-104065", el("Datagrid viewer"), 3));
    await session.step(46, "Then the picked cards of Datagrid viewer should be \"CPD-104065\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-104065"));
    await session.step(47, "And the first cards of Datagrid viewer should be \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037"));
    await session.step(48, "And the status line of Datagrid viewer should read \"12 cards\"", () => statusLine(page, el("Datagrid viewer"), "12 cards"));
  });
});
