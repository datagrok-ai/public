/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/05-order-by-ids.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {firstCards, openDemo, rightClickCard, statusLine} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, selectIn, shouldContainText, typeInto, videoSays} from '@datagrok-libraries/bdd/bindings/common/steps';
import {selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {contextPanelClosed, simpleModeOff} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {pickFromOpenMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Datagrid · Order by", () => {
  const session = feature(test, "features/demos/05-order-by-ids.feature", import.meta.url);
  test("Put a list of IDs first", {tag: ["@guide", "@demo"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And simple mode is off", () => simpleModeOff(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207"));
    await session.step(13, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(14, "When the video says \"Order by: the IDs you care about first\"", () => videoSays(page, "Order by: the IDs you care about first"));
    await session.step(15, "And user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
    await session.step(16, "And user picks \"Order by...\" from the open menu", () => pickFromOpenMenu(page, "Order by..."));
    await session.step(17, "And user selects \"By IDs\" in Order input", () => selectIn(page, "By IDs", el("Order input")));
    await session.step(18, "And user types \"cpd-103207; CPD-104065, CPD-999999\" into IDs text area", () => typeInto(page, "cpd-103207; CPD-104065, CPD-999999", el("IDs text area")));
    await session.step(20, "Then Order by dialog should contain text \"Not found: CPD-999999\"", () => shouldContainText(page, el("Order by dialog"), "Not found: CPD-999999"), undefined, "An ID no card has is named");
    await session.step(21, "When user clicks on ORDER button", () => clickOn(page, el("ORDER button")));
    await session.step(23, "Then the first cards of Datagrid viewer should be \"CPD-103207, CPD-104065, CPD-106879\"", () => firstCards(page, el("Datagrid viewer"), "CPD-103207, CPD-104065, CPD-106879"), undefined, "The typed IDs lead, in the order typed");
    await session.step(24, "And the status line of Datagrid viewer should read \"6 cards, Custom order\"", () => statusLine(page, el("Datagrid viewer"), "6 cards, Custom order"));
  });
});
