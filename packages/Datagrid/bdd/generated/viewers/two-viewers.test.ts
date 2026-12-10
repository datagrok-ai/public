/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/two-viewers.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardCount, cardsShown, clickOnCard, labelsAre, lineReads, openDemo, pickedCards, rightClickCard} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, hoverOver, shouldContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {contextPanelClosed} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewer, noErrors, pickFromOpenMenu, propertyShouldBe, viewerCount} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Two Datagrid viewers on one table, and a configuration passed from one to the other", () => {
  const session = feature(test, "features/viewers/two-viewers.feature", import.meta.url);
  test("Two Datagrid viewers on one table, and a configuration passed from one to the other", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 4, page);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await session.step(13, "And user adds a Datagrid viewer", () => addViewer(page, "Datagrid"));
    await run.scenario("A Datagrid viewer added with nothing configured writes its default columns, which its properties show", async () => {
      await session.step(16, "Then \"Structure\" property of second Datagrid viewer should be \"Structure\"", () => propertyShouldBe(page, "Structure", el("second Datagrid viewer"), "Structure"));
      await session.step(17, "And \"Header\" property of second Datagrid viewer should be \"Id\"", () => propertyShouldBe(page, "Header", el("second Datagrid viewer"), "Id"));
      await session.step(18, "Given the context panel is closed", () => contextPanelClosed(page));
      await session.step(19, "When user hovers over second Datagrid viewer", () => hoverOver(page, el("second Datagrid viewer")));
      await session.step(20, "And user clicks on settings icon of second Datagrid viewer", () => clickOn(page, el("settings icon of second Datagrid viewer")));
      await session.step(21, "Then value of Structure property should contain text \"Structure\"", () => shouldContainText(page, el("value of Structure property"), "Structure"));
      await session.step(22, "And value of Header property should contain text \"Id\"", () => shouldContainText(page, el("value of Header property"), "Id"));
      await session.step(23, "And the context panel is closed", () => contextPanelClosed(page));
    });
    await run.scenario("Both show the selected rows; each keeps its own picks", async () => {
      await session.step(26, "Then the open tableview should have 2 Datagrid viewers", () => viewerCount(page, 2, "Datagrid"));
      await session.step(27, "And the labels of second Datagrid viewer should be \"Id, IC50 [nM], pIC50, Cell IC50 [nM], Solubility [µM], hERG IC50 [µM]\"", () => labelsAre(page, el("second Datagrid viewer"), "Id, IC50 [nM], pIC50, Cell IC50 [nM], Solubility [µM], hERG IC50 [µM]"));
      await session.step(28, "And second Datagrid viewer should show 12 cards", () => cardCount(page, el("second Datagrid viewer"), 12));
      await session.step(29, "When user clicks the card \"CPD-106868\" in first Datagrid viewer", () => clickOnCard(page, "CPD-106868", el("first Datagrid viewer")));
      await session.step(30, "Then the picked cards of first Datagrid viewer should be \"CPD-106868\"", () => pickedCards(page, el("first Datagrid viewer"), "CPD-106868"));
      await session.step(31, "And the picked cards of second Datagrid viewer should be \"\"", () => pickedCards(page, el("second Datagrid viewer"), ""));
      await session.step(32, "When user clicks the card \"CPD-102709\" in second Datagrid viewer", () => clickOnCard(page, "CPD-102709", el("second Datagrid viewer")));
      await session.step(33, "Then the picked cards of second Datagrid viewer should be \"CPD-102709\"", () => pickedCards(page, el("second Datagrid viewer"), "CPD-102709"));
      await session.step(34, "And the picked cards of first Datagrid viewer should be \"CPD-106868\"", () => pickedCards(page, el("first Datagrid viewer"), "CPD-106868"));
      await session.step(35, "When user selects rows where \"Id\" is one of \"CPD-106868, CPD-106717\"", () => selectWhereOneOf(page, "Id", "CPD-106868, CPD-106717"));
      await session.step(36, "Then first Datagrid viewer should show the cards \"CPD-106868, CPD-106717\"", () => cardsShown(page, el("first Datagrid viewer"), "CPD-106868, CPD-106717"));
      await session.step(37, "And second Datagrid viewer should show the cards \"CPD-106868, CPD-106717\"", () => cardsShown(page, el("second Datagrid viewer"), "CPD-106868, CPD-106717"));
      await session.step(38, "And the picked cards of first Datagrid viewer should be \"CPD-106868\"", () => pickedCards(page, el("first Datagrid viewer"), "CPD-106868"));
      await session.step(39, "And the picked cards of second Datagrid viewer should be \"\"", () => pickedCards(page, el("second Datagrid viewer"), ""));
    });
    await run.scenario("A configuration picked up in one viewer applies to the other", async () => {
      await session.step(42, "When user right-clicks the card \"CPD-106868\" in first Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("first Datagrid viewer")));
      await session.step(43, "And user picks \"Pick Up / Apply > Pick Up\" from the open menu", () => pickFromOpenMenu(page, "Pick Up / Apply > Pick Up"));
      await session.step(44, "And user right-clicks the card \"CPD-106868\" in second Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("second Datagrid viewer")));
      await session.step(45, "And user picks \"Pick Up / Apply > Apply\" from the open menu", () => pickFromOpenMenu(page, "Pick Up / Apply > Apply"));
      await session.step(46, "Then the labels of second Datagrid viewer should be \"Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series\"", () => labelsAre(page, el("second Datagrid viewer"), "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"));
      await session.step(47, "And the \"IC50 [nM]\" line of card \"CPD-106868\" in second Datagrid viewer should read \"10.3\"", () => lineReads(page, "IC50 [nM]", "CPD-106868", el("second Datagrid viewer"), "10.3"));
      await session.step(48, "And the labels of first Datagrid viewer should be \"Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series\"", () => labelsAre(page, el("first Datagrid viewer"), "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"));
    });
    await run.scenario("Closing one viewer leaves the other as it was", async () => {
      await session.step(51, "When user hovers over second Datagrid viewer", () => hoverOver(page, el("second Datagrid viewer")));
      await session.step(52, "And user clicks on close icon of second Datagrid viewer", () => clickOn(page, el("close icon of second Datagrid viewer")));
      await session.step(53, "Then the open tableview should have 1 Datagrid viewer", () => viewerCount(page, 1, "Datagrid"));
      await session.step(54, "And Datagrid viewer should show the cards \"CPD-106868, CPD-106717\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106868, CPD-106717"));
      await session.step(55, "And the picked cards of Datagrid viewer should be \"CPD-106868\"", () => pickedCards(page, el("Datagrid viewer"), "CPD-106868"));
      await session.step(56, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
