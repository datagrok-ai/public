/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/cards/layout.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardCount, cardSize, everyRowLabelled, firstCardWhole, firstRowOnScreen, labelNarrower, labelWidth, openDemo, perRow, scrollToCard} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {resizeWidth, restoreSize, setProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Cards laid out by the width of the viewer", () => {
  const session = feature(test, "features/cards/layout.feature", import.meta.url);
  test("Cards laid out by the width of the viewer", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 3, page);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(11, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await run.scenario("As many cards per row as fit beside the labels, the labels on every row", async () => {
      await session.step(14, "When user resizes Datagrid viewer to 600 wide", () => resizeWidth(page, el("Datagrid viewer"), 600));
      await session.step(15, "Then Datagrid viewer should lay out 2 cards per row", () => perRow(page, el("Datagrid viewer"), 2));
      await session.step(16, "And every row of cards of Datagrid viewer should start with the labels", () => everyRowLabelled(page, el("Datagrid viewer")));
      await session.step(17, "And the label column of Datagrid viewer should be 260 px wide", () => labelWidth(page, el("Datagrid viewer"), 260));
      await session.step(18, "When user resizes Datagrid viewer to 430 wide", () => resizeWidth(page, el("Datagrid viewer"), 430));
      await session.step(19, "Then Datagrid viewer should lay out 1 card per row", () => perRow(page, el("Datagrid viewer"), 1));
      await session.step(20, "And every row of cards of Datagrid viewer should start with the labels", () => everyRowLabelled(page, el("Datagrid viewer")));
      await session.step(21, "And Datagrid viewer should show 12 cards", () => cardCount(page, el("Datagrid viewer"), 12));
      await session.step(22, "When user restores the size of Datagrid viewer", () => restoreSize(page, el("Datagrid viewer")));
    });
    await run.scenario("Narrower than the labels and a card, the labels give way", async () => {
      await session.step(25, "When user resizes Datagrid viewer to 300 wide", () => resizeWidth(page, el("Datagrid viewer"), 300));
      await session.step(26, "Then Datagrid viewer should lay out 1 card per row", () => perRow(page, el("Datagrid viewer"), 1));
      await session.step(27, "And the label column of Datagrid viewer should be narrower than 260 px", () => labelNarrower(page, el("Datagrid viewer"), 260));
      await session.step(28, "And the first card of Datagrid viewer should be whole in view", () => firstCardWhole(page, el("Datagrid viewer")));
      await session.step(29, "When user resizes Datagrid viewer to 200 wide", () => resizeWidth(page, el("Datagrid viewer"), 200));
      await session.step(30, "Then the label column of Datagrid viewer should be 80 px wide", () => labelWidth(page, el("Datagrid viewer"), 80));
      await session.step(31, "And the cards of Datagrid viewer should be 160 px wide and 408 px tall", () => cardSize(page, el("Datagrid viewer"), 160, 408));
      await session.step(32, "When user restores the size of Datagrid viewer", () => restoreSize(page, el("Datagrid viewer")));
      await session.step(33, "Then the label column of Datagrid viewer should be 260 px wide", () => labelWidth(page, el("Datagrid viewer"), 260));
    });
    await run.scenario("Scrolled down, the cards keep their place through a change of the settings", async () => {
      await session.step(36, "Given user resizes Datagrid viewer to 430 wide", () => resizeWidth(page, el("Datagrid viewer"), 430));
      await session.step(37, "When user scrolls Datagrid viewer to the card \"CPD-103304\"", () => scrollToCard(page, el("Datagrid viewer"), "CPD-103304"));
      await session.step(38, "Then the first row of cards on screen in Datagrid viewer should hold the card \"CPD-103304\"", () => firstRowOnScreen(page, el("Datagrid viewer"), "CPD-103304"));
      await session.step(39, "When user sets \"Card Width\" property of Datagrid viewer to \"170\"", () => setProperty(page, "Card Width", el("Datagrid viewer"), "170"));
      await session.step(40, "Then the first row of cards on screen in Datagrid viewer should hold the card \"CPD-103304\"", () => firstRowOnScreen(page, el("Datagrid viewer"), "CPD-103304"));
      await session.step(41, "When user sets \"Card Width\" property of Datagrid viewer to \"160\"", () => setProperty(page, "Card Width", el("Datagrid viewer"), "160"));
      await session.step(42, "And user restores the size of Datagrid viewer", () => restoreSize(page, el("Datagrid viewer")));
    });
    run.finish();
  });
});
