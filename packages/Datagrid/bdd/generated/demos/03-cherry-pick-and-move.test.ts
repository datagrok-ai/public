/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/03-cherry-pick-and-move.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {clickOnCard, clickOnCardHolding, firstCards, openDemo, pickedCards, rightClickCard, statusLine} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, videoSays} from '@datagrok-libraries/bdd/bindings/common/steps';
import {selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {contextPanelClosed, simpleModeOff} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {pickFromOpenMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Datagrid · Cherry picking", () => {
  const session = feature(test, "features/demos/03-cherry-pick-and-move.feature", import.meta.url);
  test("Pick cards and move them to the top", {tag: ["@guide", "@demo"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And simple mode is off", () => simpleModeOff(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207"));
    await session.step(13, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(14, "When the video says \"Click a card to pick it, Cmd+click to add another\"", () => videoSays(page, "Click a card to pick it, Cmd+click to add another"));
    await session.step(15, "And user clicks the card \"CPD-104065\" in Datagrid viewer", () => clickOnCard(page, "CPD-104065", el("Datagrid viewer")));
    await session.step(16, "And user clicks the card \"CPD-103207\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-103207", el("Datagrid viewer"), "Control"));
    await session.step(17, "Then the picked cards of Datagrid viewer should be \"CPD-104065, CPD-103207\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-104065, CPD-103207"));
    await session.step(18, "When the video says \"Move the picked cards to the top\"", () => videoSays(page, "Move the picked cards to the top"));
    await session.step(19, "And user right-clicks the card \"CPD-103207\" in Datagrid viewer", () => rightClickCard(page, "CPD-103207", el("Datagrid viewer")));
    await session.step(20, "And user picks \"Move to top\" from the open menu", () => pickFromOpenMenu(page, "Move to top"));
    await session.step(22, "Then the first cards of Datagrid viewer should be \"CPD-104065, CPD-103207, CPD-106879\"", () => firstCards(page, el("Datagrid viewer"), "CPD-104065, CPD-103207, CPD-106879"), undefined, "The picked cards lead; the status line names the order");
    await session.step(23, "And the status line of Datagrid viewer should read \"6 cards, Custom order\"", () => statusLine(page, el("Datagrid viewer"), "6 cards, Custom order"));
    await session.step(24, "When the video says \"Reset order puts the cards back in table order\"", () => videoSays(page, "Reset order puts the cards back in table order"));
    await session.step(25, "And user clicks on reset order button of Datagrid viewer", () => clickOn(page, el("reset order button of Datagrid viewer")));
    await session.step(26, "Then the first cards of Datagrid viewer should be \"CPD-106879, CPD-106868, CPD-106429\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106429"));
  });
});
