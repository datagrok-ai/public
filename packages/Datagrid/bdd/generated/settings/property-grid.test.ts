/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/settings/property-grid.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardCount, cardSize, cardsShown, firstCards, fontOf, labelWidth, labelsStart, noStructure, openDemo, pickedCards, rightClickCard, selectedCards, structureDrawn} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, enterInto, expand, followingShouldBe, selectIn, shouldBe, shouldContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {filterTo, resetFilter, selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {contextPanelClosed, contextPanelShows} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {pickFromOpenMenu, setProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {offersColumns} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Datagrid settings in the property grid", () => {
  const session = feature(test, "features/settings/property-grid.feature", import.meta.url);
  test("Datagrid settings in the property grid", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 7, page);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await session.step(13, "And the context panel is closed", () => contextPanelClosed(page));
    await run.scenario("The gear opens the viewer's properties, grouped as Data, Layout, Format and Export", async () => {
      await session.step(16, "When user clicks on settings icon of Datagrid viewer", () => clickOn(page, el("settings icon of Datagrid viewer")));
      await session.step(17, "Then the context panel should show \"Datagrid\"", () => contextPanelShows(page, "Datagrid"));
      await session.step(18, "And the following elements should be visible:", () => followingShouldBe(page, "visible", [["Data category"],["Layout category"],["Format category"],["Export category"],["Structure property"],["Header property"],["Columns property"],["Mode property"],["Auto Scroll To Current Row property"]]), [["Data category"],["Layout category"],["Format category"],["Export category"],["Structure property"],["Header property"],["Columns property"],["Mode property"],["Auto Scroll To Current Row property"]]);
      await session.step(28, "And Mode property should contain text \"Cherry pick\"", () => shouldContainText(page, el("Mode property"), "Cherry pick"));
    });
    await run.scenario("Mode \"Select\" turns every filtered row into a card, the selected ones marked", async () => {
      await session.step(31, "Given user filters rows where \"Series\" is \"Hydroxypiperidines\"", () => filterTo(page, "Series", "Hydroxypiperidines"));
      await session.step(32, "And the context panel is closed", () => contextPanelClosed(page));
      await session.step(33, "And user clicks on settings icon of Datagrid viewer", () => clickOn(page, el("settings icon of Datagrid viewer")));
      await session.step(34, "When user selects \"Select\" in Mode property", () => selectIn(page, "Select", el("Mode property")));
      await session.step(35, "Then Datagrid viewer should show 45 cards", () => cardCount(page, el("Datagrid viewer"), 45));
      await session.step(36, "And the cards marked as selected in Datagrid viewer should be \"CPD-103304, CPD-103207, CPD-103170, CPD-102709\"", () => selectedCards(page, el("Datagrid viewer"), "CPD-103304, CPD-103207, CPD-103170, CPD-102709"));
      await session.step(37, "When user selects \"Cherry pick\" in Mode property", () => selectIn(page, "Cherry pick", el("Mode property")));
      await session.step(38, "Then Datagrid viewer should show the cards \"CPD-103304, CPD-103207, CPD-103170, CPD-102709\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-103304, CPD-103207, CPD-103170, CPD-102709"));
      await session.step(39, "And the picked cards of Datagrid viewer should be \"\"", () => pickedCards(page, el("Datagrid viewer"), ""));
      await session.step(40, "When user resets the filter", () => resetFilter(page));
      await session.step(41, "Then Datagrid viewer should show 12 cards", () => cardCount(page, el("Datagrid viewer"), 12));
    });
    await run.scenario("The widths of the cards and of the label column apply at once", async () => {
      await session.step(44, "Given the context panel is closed", () => contextPanelClosed(page));
      await session.step(45, "And user clicks on settings icon of Datagrid viewer", () => clickOn(page, el("settings icon of Datagrid viewer")));
      await session.step(46, "And user expands Layout category", () => expand(page, el("Layout category")));
      await session.step(47, "When user enters \"200\" into Card Width property", () => enterInto(page, "200", el("Card Width property")));
      await session.step(48, "Then the cards of Datagrid viewer should be 200 px wide and 408 px tall", () => cardSize(page, el("Datagrid viewer"), 200, 408));
      await session.step(49, "When user enters \"120\" into Label Column Width property", () => enterInto(page, "120", el("Label Column Width property")));
      await session.step(50, "Then the label column of Datagrid viewer should be 120 px wide", () => labelWidth(page, el("Datagrid viewer"), 120));
      await session.step(51, "When user enters \"160\" into Card Width property", () => enterInto(page, "160", el("Card Width property")));
      await session.step(52, "And user enters \"260\" into Label Column Width property", () => enterInto(page, "260", el("Label Column Width property")));
      await session.step(53, "Then the cards of Datagrid viewer should be 160 px wide and 408 px tall", () => cardSize(page, el("Datagrid viewer"), 160, 408));
      await session.step(54, "And the label column of Datagrid viewer should be 260 px wide", () => labelWidth(page, el("Datagrid viewer"), 260));
    });
    await run.scenario("The fonts of the IDs, the labels and the values are set apart", async () => {
      await session.step(57, "Given the context panel is closed", () => contextPanelClosed(page));
      await session.step(58, "And user clicks on settings icon of Datagrid viewer", () => clickOn(page, el("settings icon of Datagrid viewer")));
      await session.step(59, "And user expands Format category", () => expand(page, el("Format category")));
      await session.step(60, "Then the IDs of Datagrid viewer should be drawn in \"bold 12px Roboto\"", () => fontOf(page, "IDs", el("Datagrid viewer"), "bold 12px Roboto"));
      await session.step(61, "When user clicks on \"Increase font size\" icon in Header Font property", () => clickOn(page, el("\"Increase font size\" icon in Header Font property")));
      await session.step(62, "And user clicks on \"Increase font size\" icon in Header Font property", () => clickOn(page, el("\"Increase font size\" icon in Header Font property")));
      await session.step(63, "Then the IDs of Datagrid viewer should be drawn in \"bold 14px Roboto\"", () => fontOf(page, "IDs", el("Datagrid viewer"), "bold 14px Roboto"));
      await session.step(64, "And the labels of Datagrid viewer should be drawn in \"bold 12px Roboto\"", () => fontOf(page, "labels", el("Datagrid viewer"), "bold 12px Roboto"));
      await session.step(65, "And the values of Datagrid viewer should be drawn in \"bold 12px Roboto\"", () => fontOf(page, "values", el("Datagrid viewer"), "bold 12px Roboto"));
      await session.step(66, "When user sets \"Header Font\" property of Datagrid viewer to \"bold 12px Roboto\"", () => setProperty(page, "Header Font", el("Datagrid viewer"), "bold 12px Roboto"));
      await session.step(67, "Then the IDs of Datagrid viewer should be drawn in \"bold 12px Roboto\"", () => fontOf(page, "IDs", el("Datagrid viewer"), "bold 12px Roboto"));
      await session.step(68, "When user sets \"Value Font\" property of Datagrid viewer to \"bold 30pt Roboto\"", () => setProperty(page, "Value Font", el("Datagrid viewer"), "bold 30pt Roboto"));
      await session.step(69, "Then the values of Datagrid viewer should be drawn in \"bold 40px Roboto\"", () => fontOf(page, "values", el("Datagrid viewer"), "bold 40px Roboto"));
      await session.step(70, "And the cards of Datagrid viewer should be 160 px wide and 694 px tall", () => cardSize(page, el("Datagrid viewer"), 160, 694));
      await session.step(71, "When user sets \"Value Font\" property of Datagrid viewer to \"bold 4px Roboto\"", () => setProperty(page, "Value Font", el("Datagrid viewer"), "bold 4px Roboto"));
      await session.step(72, "Then the values of Datagrid viewer should be drawn in \"bold 12px Roboto\"", () => fontOf(page, "values", el("Datagrid viewer"), "bold 12px Roboto"));
      await session.step(73, "And the cards of Datagrid viewer should be 160 px wide and 408 px tall", () => cardSize(page, el("Datagrid viewer"), 160, 408));
      await session.step(74, "When user sets \"Value Font\" property of Datagrid viewer to \"bold 12px Roboto\"", () => setProperty(page, "Value Font", el("Datagrid viewer"), "bold 12px Roboto"));
    });
    await run.scenario("The structure column offers only molecule columns; the scaffold draws where a compound has no structure", async () => {
      await session.step(77, "Given the context panel is closed", () => contextPanelClosed(page));
      await session.step(78, "And user clicks on settings icon of Datagrid viewer", () => clickOn(page, el("settings icon of Datagrid viewer")));
      await session.step(79, "Then card \"CPD-102458\" in Datagrid viewer should show no structure drawing", () => noStructure(page, "CPD-102458", el("Datagrid viewer")));
      await session.step(80, "And Structure property should offer the columns \"Structure, Primary Scaffold\"", () => offersColumns(page, el("Structure property"), "Structure, Primary Scaffold"));
      await session.step(81, "When user selects \"Primary Scaffold\" in Structure property", () => selectIn(page, "Primary Scaffold", el("Structure property")));
      await session.step(82, "Then card \"CPD-102458\" in Datagrid viewer should show a structure drawing", () => structureDrawn(page, "CPD-102458", el("Datagrid viewer")));
      await session.step(83, "When user selects \"Structure\" in Structure property", () => selectIn(page, "Structure", el("Structure property")));
      await session.step(84, "Then card \"CPD-102458\" in Datagrid viewer should show no structure drawing", () => noStructure(page, "CPD-102458", el("Datagrid viewer")));
    });
    await run.scenario("The header column names the cards and gives the label column its first label", async () => {
      await session.step(87, "Given the context panel is closed", () => contextPanelClosed(page));
      await session.step(88, "And user clicks on settings icon of Datagrid viewer", () => clickOn(page, el("settings icon of Datagrid viewer")));
      await session.step(89, "When user selects \"Chemist\" in Header property", () => selectIn(page, "Chemist", el("Header property")));
      await session.step(90, "Then the labels of Datagrid viewer should start with \"Chemist, IC50 [nM]\"", () => labelsStart(page, el("Datagrid viewer"), "Chemist, IC50 [nM]"));
      await session.step(91, "When user selects \"Id\" in Header property", () => selectIn(page, "Id", el("Header property")));
      await session.step(92, "Then the labels of Datagrid viewer should start with \"Id, IC50 [nM]\"", () => labelsStart(page, el("Datagrid viewer"), "Id, IC50 [nM]"));
      await session.step(93, "And the first cards of Datagrid viewer should be \"CPD-106879, CPD-106868\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106879, CPD-106868"));
    });
    await run.scenario("Properties... in the viewer menu makes it the context panel's object", async () => {
      await session.step(96, "Given the context panel is closed", () => contextPanelClosed(page));
      await session.step(97, "When user right-clicks the card \"CPD-106868\" in Datagrid viewer", () => rightClickCard(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(98, "And user picks \"Properties...\" from the open menu", () => pickFromOpenMenu(page, "Properties..."));
      await session.step(99, "Then the context panel should show \"Datagrid\"", () => contextPanelShows(page, "Datagrid"));
      await session.step(100, "And Mode property should be visible", () => shouldBe(page, el("Mode property"), "visible"));
    });
    run.finish();
  });
});
