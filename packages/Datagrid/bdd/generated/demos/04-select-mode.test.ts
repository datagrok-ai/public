/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/04-select-mode.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardCount, clickOnCard, firstCards, openDemo, selectedCards} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, hoverOver, selectIn, videoSays} from '@datagrok-libraries/bdd/bindings/common/steps';
import {filterTo, onlyOfSelected} from '@datagrok-libraries/bdd/bindings/platform/data';
import {contextPanelClosed, simpleModeOff} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {doubleClickArea} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {gridShowsColumns} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Datagrid · Select mode", () => {
  const session = feature(test, "features/demos/04-select-mode.feature", import.meta.url);
  test("Select mode follows the grid", {tag: ["@guide", "@demo"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And simple mode is off", () => simpleModeOff(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user filters rows where \"Series\" is \"Hydroxypiperidines\"", () => filterTo(page, "Series", "Hydroxypiperidines"));
    await session.step(13, "And the grid shows only the columns \"Id, Structure, pIC50\"", () => gridShowsColumns(page, "Id, Structure, pIC50"));
    await session.step(14, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(15, "When the video says \"Select mode: every filtered row is a card\"", () => videoSays(page, "Select mode: every filtered row is a card"));
    await session.step(16, "And user hovers over Datagrid viewer", () => hoverOver(page, el("Datagrid viewer")));
    await session.step(17, "And user clicks on settings icon of Datagrid viewer", () => clickOn(page, el("settings icon of Datagrid viewer")));
    await session.step(18, "And user selects \"Select\" in Mode property", () => selectIn(page, "Select", el("Mode property")));
    await session.step(19, "Then Datagrid viewer should show 45 cards", () => cardCount(page, el("Datagrid viewer"), 45));
    await session.step(20, "When the video says \"Sort the grid: the cards follow\"", () => videoSays(page, "Sort the grid: the cards follow"));
    await session.step(21, "And user double-clicks on the \"header pIC50\" area of grid", () => doubleClickArea(page, "header pIC50", el("grid")));
    await session.step(23, "Then the first cards of Datagrid viewer should be \"CPD-102704, CPD-102495, CPD-101977\"", () => firstCards(page, el("Datagrid viewer"), "CPD-102704, CPD-102495, CPD-101977"), undefined, "The most potent compounds lead");
    await session.step(24, "When the video says \"A click on a card selects its row\"", () => videoSays(page, "A click on a card selects its row"));
    await session.step(25, "And user clicks the card \"CPD-102495\" in Datagrid viewer", () => clickOnCard(page, "CPD-102495", el("Datagrid viewer")));
    await session.step(26, "Then only rows where \"Id\" is \"CPD-102495\" should be selected", () => onlyOfSelected(page, "Id", "CPD-102495"));
    await session.step(27, "And the cards marked as selected in Datagrid viewer should be \"CPD-102495\"", () => selectedCards(page, el("Datagrid viewer"), "CPD-102495"));
  });
});
