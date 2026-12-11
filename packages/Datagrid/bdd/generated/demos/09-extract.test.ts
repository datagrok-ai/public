/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/09-extract.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {clickOnCard, clickOnCardHolding, currentTable, extractedColumn, openDemo, rightClickCard, sameColumns} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {videoSays} from '@datagrok-libraries/bdd/bindings/common/steps';
import {selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {contextPanelClosed, simpleModeOff} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {menuListsEnabled, pickFromOpenMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Datagrid · Extract to a new table", () => {
  const session = feature(test, "features/demos/09-extract.feature", import.meta.url);
  test("Extract the picked cards into a new table", {tag: ["@guide", "@demo"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And simple mode is off", () => simpleModeOff(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207"));
    await session.step(13, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(14, "When the video says \"Pick the cards to keep\"", () => videoSays(page, "Pick the cards to keep"));
    await session.step(15, "And user clicks the card \"CPD-104065\" in Datagrid viewer", () => clickOnCard(page, "CPD-104065", el("Datagrid viewer")));
    await session.step(16, "And user clicks the card \"CPD-106868\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-106868", el("Datagrid viewer"), "Control"));
    await session.step(17, "And user right-clicks the card \"CPD-104065\" in Datagrid viewer", () => rightClickCard(page, "CPD-104065", el("Datagrid viewer")));
    await session.step(18, "Then the open menu should list \"Extract picked to new table (2)\" as enabled", () => menuListsEnabled(page, "Extract picked to new table (2)"));
    await session.step(19, "When the video says \"Extract them into a new table\"", () => videoSays(page, "Extract them into a new table"));
    await session.step(20, "And user picks \"Extract picked to new table (2)\" from the open menu", () => pickFromOpenMenu(page, "Extract picked to new table (2)"));
    await session.step(22, "Then the current view should show table \"Compounds (picked)\"", () => currentTable(page, "Compounds (picked)"), undefined, "A new table: the picked rows in card order, every column kept");
    await session.step(23, "And the \"Id\" column of table \"Compounds (picked)\" should read \"CPD-106868, CPD-104065\"", () => extractedColumn(page, "Id", "Compounds (picked)", "CPD-106868, CPD-104065"));
    await session.step(24, "And table \"Compounds (picked)\" should have the columns of table \"Compounds\"", () => sameColumns(page, "Compounds (picked)", "Compounds"));
  });
});
