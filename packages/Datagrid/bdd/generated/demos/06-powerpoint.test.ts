/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/06-powerpoint.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {clickOnCard, clickOnCardHolding, openDemo, rightClickCard} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {fileDownloaded, videoSays, watchDownloads} from '@datagrok-libraries/bdd/bindings/common/steps';
import {selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {contextPanelClosed, simpleModeOff} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {menuListsEnabled, pickFromOpenMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Datagrid · PowerPoint", () => {
  const session = feature(test, "features/demos/06-powerpoint.feature", import.meta.url);
  test("Export the picked cards to PowerPoint", {tag: ["@guide", "@demo"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And simple mode is off", () => simpleModeOff(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207"));
    await session.step(13, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(14, "And user watches downloads", () => watchDownloads(page));
    await session.step(15, "When the video says \"Pick the cards to present\"", () => videoSays(page, "Pick the cards to present"));
    await session.step(16, "And user clicks the card \"CPD-106868\" in Datagrid viewer", () => clickOnCard(page, "CPD-106868", el("Datagrid viewer")));
    await session.step(17, "And user clicks the card \"CPD-103304\" in Datagrid viewer holding Control", () => clickOnCardHolding(page, "CPD-103304", el("Datagrid viewer"), "Control"));
    await session.step(18, "And user right-clicks the card \"CPD-103304\" in Datagrid viewer", () => rightClickCard(page, "CPD-103304", el("Datagrid viewer")));
    await session.step(19, "Then the open menu should list \"Export picked to PowerPoint (2)\" as enabled", () => menuListsEnabled(page, "Export picked to PowerPoint (2)"));
    await session.step(20, "When user picks \"Export picked to PowerPoint (2)\" from the open menu", () => pickFromOpenMenu(page, "Export picked to PowerPoint (2)"));
    await session.step(22, "Then a file \"Datagrid.pptx\" should have been downloaded", () => fileDownloaded(page, "Datagrid.pptx"), undefined, "Datagrid.pptx is downloaded");
  });
});
