/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/08-drag-cards.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {clickOnCard, clickOnCardHolding, dragCardTo, firstCards, openDemo, pickedCards, statusLine} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {videoSays} from '@datagrok-libraries/bdd/bindings/common/steps';
import {selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {contextPanelClosed, simpleModeOff} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Datagrid · Drag and drop", () => {
  const session = feature(test, "features/demos/08-drag-cards.feature", import.meta.url);
  test("Drag cards into a new order", {tag: ["@guide", "@demo"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And simple mode is off", () => simpleModeOff(page));
    await session.step(12, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(13, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207"));
    await session.step(14, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(15, "When the video says \"Drag a card to where it belongs\"", () => videoSays(page, "Drag a card to where it belongs"));
    await session.step(16, "And user drags the card \"CPD-106879\" after the card \"CPD-104065\" in Datagrid viewer", () => dragCardTo(page, "CPD-106879", "after", "CPD-104065", el("Datagrid viewer")));
    await session.step(18, "Then the first cards of Datagrid viewer should be \"CPD-106868, CPD-106429, CPD-104065, CPD-106879, CPD-103304, CPD-103207\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106868, CPD-106429, CPD-104065, CPD-106879, CPD-103304, CPD-103207"), undefined, "The card goes where it was dropped");
    await session.step(19, "And the status line of Datagrid viewer should read \"6 cards, Custom order\"", () => statusLine(page, el("Datagrid viewer"), "6 cards, Custom order"));
    await session.step(20, "When the video says \"Pick cards, then drag one: the picked ones go together\"", () => videoSays(page, "Pick cards, then drag one: the picked ones go together"));
    await session.step(21, "And user clicks the card \"CPD-103304\" in Datagrid viewer", () => clickOnCard(page, "CPD-103304", el("Datagrid viewer")));
    await session.step(22, "And user clicks the card \"CPD-103207\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-103207", el("Datagrid viewer"), "Control"));
    await session.step(23, "And user drags the card \"CPD-103207\" before the card \"CPD-106868\" in Datagrid viewer", () => dragCardTo(page, "CPD-103207", "before", "CPD-106868", el("Datagrid viewer")));
    await session.step(25, "Then the first cards of Datagrid viewer should be \"CPD-103304, CPD-103207, CPD-106868, CPD-106429, CPD-104065, CPD-106879\"", () => firstCards(page, el("Datagrid viewer"), "CPD-103304, CPD-103207, CPD-106868, CPD-106429, CPD-104065, CPD-106879"), undefined, "Both picked cards lead, still picked");
    await session.step(26, "And the picked cards of Datagrid viewer should be \"CPD-103304, CPD-103207\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-103304, CPD-103207"));
  });
});
