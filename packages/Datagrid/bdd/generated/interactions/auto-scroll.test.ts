/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/interactions/auto-scroll.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {clickOnCard, currentCard, firstRowOnScreen, noCurrentCard, openDemo, scrollToCard} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {check, clickOn, uncheck} from '@datagrok-libraries/bdd/bindings/common/steps';
import {makeRowCurrent} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {filterTo, resetFilter} from '@datagrok-libraries/bdd/bindings/platform/data';
import {contextPanelClosed} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {setProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Auto scroll to the current row", () => {
  const session = feature(test, "features/interactions/auto-scroll.feature", import.meta.url);
  test("Auto scroll to the current row", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 4, page);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user sets \"Mode\" property of Datagrid viewer to \"Select\"", () => setProperty(page, "Mode", el("Datagrid viewer"), "Select"));
    await session.step(13, "And the context panel is closed", () => contextPanelClosed(page));
    await run.scenario("On, the current row's card is scrolled to and marked", async () => {
      await session.step(16, "Given user clicks on settings icon of Datagrid viewer", () => clickOn(page, el("settings icon of Datagrid viewer")));
      await session.step(17, "When user checks Auto Scroll To Current Row property", () => check(page, el("Auto Scroll To Current Row property")));
      await session.step(18, "And user makes row 300 current", () => makeRowCurrent(page, 300));
      await session.step(19, "Then the card \"CPD-101325\" in Datagrid viewer should be marked as the current row", () => currentCard(page, "CPD-101325", el("Datagrid viewer")));
      await session.step(20, "When user makes row 2 current", () => makeRowCurrent(page, 2));
      await session.step(21, "Then the card \"CPD-106944\" in Datagrid viewer should be marked as the current row", () => currentCard(page, "CPD-106944", el("Datagrid viewer")));
    });
    await run.scenario("On, a current row that becomes a card is scrolled to", async () => {
      await session.step(24, "Given user filters rows where \"Series\" is \"Triazoles\"", () => filterTo(page, "Series", "Triazoles"));
      await session.step(25, "When user makes row 300 current", () => makeRowCurrent(page, 300));
      await session.step(26, "Then no card of Datagrid viewer should be marked as the current row", () => noCurrentCard(page, el("Datagrid viewer")));
      await session.step(27, "When user resets the filter", () => resetFilter(page));
      await session.step(28, "Then the card \"CPD-101325\" in Datagrid viewer should be marked as the current row", () => currentCard(page, "CPD-101325", el("Datagrid viewer")));
    });
    await run.scenario("On, a plain click on a card makes its row current, as a click in the grid does", async () => {
      await session.step(31, "When user clicks the card \"CPD-106944\" in Datagrid viewer", () => clickOnCard(page, "CPD-106944", el("Datagrid viewer")));
      await session.step(32, "Then the card \"CPD-106944\" in Datagrid viewer should be marked as the current row", () => currentCard(page, "CPD-106944", el("Datagrid viewer")));
    });
    await run.scenario("Off, the current row moves nothing and marks nothing", async () => {
      await session.step(35, "Given the context panel is closed", () => contextPanelClosed(page));
      await session.step(36, "And user clicks on settings icon of Datagrid viewer", () => clickOn(page, el("settings icon of Datagrid viewer")));
      await session.step(37, "When user unchecks Auto Scroll To Current Row property", () => uncheck(page, el("Auto Scroll To Current Row property")));
      await session.step(38, "Then no card of Datagrid viewer should be marked as the current row", () => noCurrentCard(page, el("Datagrid viewer")));
      await session.step(39, "When user scrolls Datagrid viewer to the card \"CPD-104157\"", () => scrollToCard(page, el("Datagrid viewer"), "CPD-104157"));
      await session.step(40, "And user makes row 300 current", () => makeRowCurrent(page, 300));
      await session.step(41, "Then the first row of cards on screen in Datagrid viewer should hold the card \"CPD-104157\"", () => firstRowOnScreen(page, el("Datagrid viewer"), "CPD-104157"));
      await session.step(42, "And no card of Datagrid viewer should be marked as the current row", () => noCurrentCard(page, el("Datagrid viewer")));
    });
    run.finish();
  });
});
