/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/cards/card-content.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardSize, clickCopy, freshDot, hoverFreshDot, hoverId, hoverLabel, hoverLine, hoverOutline, lineColored, lineReads, lineUncolored, noFreshDot, noStructure, noTooltip, openDemo, pickedCards, structureDrawn, tooltipDrawing} from '../../bindings/datagrid.js';
import {clearOf} from '@datagrok-libraries/bdd/bindings/common/geometry';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clipboardHas, shouldBe, shouldContainText, shouldHaveText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {colorOff, selectAllRows, selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {setProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("What a card shows", () => {
  const session = feature(test, "features/cards/card-content.feature", import.meta.url);
  test("What a card shows", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 9, page);
    await session.step(13, "Given user is logged in", () => loggedIn(page));
    await session.step(14, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(15, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await run.scenario("A card is its structure, its ID and a line per configured line", async () => {
      await session.step(18, "Then the cards of Datagrid viewer should be 160 px wide and 408 px tall", () => cardSize(page, el("Datagrid viewer"), 160, 408));
      await session.step(19, "And card \"CPD-104065\" in Datagrid viewer should show a structure drawing", () => structureDrawn(page, "CPD-104065", el("Datagrid viewer")));
      await session.step(20, "And card \"CPD-102458\" in Datagrid viewer should show no structure drawing", () => noStructure(page, "CPD-102458", el("Datagrid viewer")));
      await session.step(21, "And the \"IC50 [nM]\" line of card \"CPD-104065\" in Datagrid viewer should read \"94.6\"", () => lineReads(page, "IC50 [nM]", "CPD-104065", el("Datagrid viewer"), "94.6"));
      await session.step(22, "And the \"pIC50\" line of card \"CPD-104065\" in Datagrid viewer should read \"7.02\"", () => lineReads(page, "pIC50", "CPD-104065", el("Datagrid viewer"), "7.02"));
      await session.step(23, "And the \"Cell IC50 ± SD\" line of card \"CPD-104065\" in Datagrid viewer should read \"312/50\"", () => lineReads(page, "Cell IC50 ± SD", "CPD-104065", el("Datagrid viewer"), "312/50"));
      await session.step(24, "And the \"Clint [µL/min/mg]\" line of card \"CPD-104065\" in Datagrid viewer should read \"81.0\"", () => lineReads(page, "Clint [µL/min/mg]", "CPD-104065", el("Datagrid viewer"), "81.0"));
      await session.step(25, "And the \"IC50 curve\" line of card \"CPD-104065\" in Datagrid viewer should read \"432379414\"", () => lineReads(page, "IC50 curve", "CPD-104065", el("Datagrid viewer"), "432379414"));
      await session.step(26, "And the \"Series\" line of card \"CPD-104065\" in Datagrid viewer should read \"Triazoles\"", () => lineReads(page, "Series", "CPD-104065", el("Datagrid viewer"), "Triazoles"));
    });
    await run.scenario("Qualified values keep their qualifier; empty values and empty parts of a joined line", async () => {
      await session.step(29, "Then the \"IC50 [nM]\" line of card \"CPD-102709\" in Datagrid viewer should read \">10000\"", () => lineReads(page, "IC50 [nM]", "CPD-102709", el("Datagrid viewer"), ">10000"));
      await session.step(30, "And the \"Solubility [µM]\" line of card \"CPD-102709\" in Datagrid viewer should read \">200\"", () => lineReads(page, "Solubility [µM]", "CPD-102709", el("Datagrid viewer"), ">200"));
      await session.step(31, "And the \"hERG IC50 [µM]\" line of card \"CPD-102709\" in Datagrid viewer should read \">30\"", () => lineReads(page, "hERG IC50 [µM]", "CPD-102709", el("Datagrid viewer"), ">30"));
      await session.step(32, "And the \"Species / Route\" line of card \"CPD-103207\" in Datagrid viewer should read \"Dog/IV\"", () => lineReads(page, "Species / Route", "CPD-103207", el("Datagrid viewer"), "Dog/IV"));
      await session.step(33, "And the \"Cell IC50 ± SD\" line of card \"CPD-106879\" in Datagrid viewer should read \"205/-\"", () => lineReads(page, "Cell IC50 ± SD", "CPD-106879", el("Datagrid viewer"), "205/-"));
      await session.step(34, "And the \"Species / Route\" line of card \"CPD-104065\" in Datagrid viewer should read \"-/-\"", () => lineReads(page, "Species / Route", "CPD-104065", el("Datagrid viewer"), "-/-"));
      await session.step(35, "And the \"hERG IC50 [µM]\" line of card \"CPD-106717\" in Datagrid viewer should read \"\"", () => lineReads(page, "hERG IC50 [µM]", "CPD-106717", el("Datagrid viewer"), ""));
      await session.step(36, "And the \"Clint [µL/min/mg]\" line of card \"CPD-106868\" in Datagrid viewer should read \"\"", () => lineReads(page, "Clint [µL/min/mg]", "CPD-106868", el("Datagrid viewer"), ""));
    });
    await run.scenario("Values take the colours of their columns' colour coding", async () => {
      await session.step(39, "Then the \"Permeability\" line of card \"CPD-106879\" in Datagrid viewer should be colored \"#d62728\"", () => lineColored(page, "Permeability", "CPD-106879", el("Datagrid viewer"), "#d62728"));
      await session.step(40, "And the \"Permeability\" line of card \"CPD-106868\" in Datagrid viewer should be colored \"#238123\"", () => lineColored(page, "Permeability", "CPD-106868", el("Datagrid viewer"), "#238123"));
      await session.step(41, "And the \"LogD\" line of card \"CPD-104037\" in Datagrid viewer should be colored \"#238123\"", () => lineColored(page, "LogD", "CPD-104037", el("Datagrid viewer"), "#238123"));
      await session.step(42, "And the \"LogD\" line of card \"CPD-104065\" in Datagrid viewer should be colored \"#d62728\"", () => lineColored(page, "LogD", "CPD-104065", el("Datagrid viewer"), "#d62728"));
      await session.step(43, "And the \"LogD\" line of card \"CPD-102709\" in Datagrid viewer should be colored \"#1f77b4\"", () => lineColored(page, "LogD", "CPD-102709", el("Datagrid viewer"), "#1f77b4"));
      await session.step(44, "And the \"IC50 [nM]\" line of card \"CPD-104065\" in Datagrid viewer should be in the default text color", () => lineUncolored(page, "IC50 [nM]", "CPD-104065", el("Datagrid viewer")));
      await session.step(45, "When user removes the coloring of \"LogD\" column", () => colorOff(page, "LogD"));
      await session.step(46, "Then the \"LogD\" line of card \"CPD-104037\" in Datagrid viewer should be in the default text color", () => lineUncolored(page, "LogD", "CPD-104037", el("Datagrid viewer")));
    });
    await run.scenario("A value shows its text in a tooltip only while its line cuts it; a cut ID too", async () => {
      await session.step(49, "When user hovers over the \"Cell IC50 ± SD\" line of card \"CPD-104065\" in Datagrid viewer", () => hoverLine(page, "Cell IC50 ± SD", "CPD-104065", el("Datagrid viewer")));
      await session.step(50, "Then no tooltip should show", () => noTooltip(page));
      await session.step(51, "When user hovers over the \"IC50 [nM]\" line of card \"CPD-102709\" in Datagrid viewer", () => hoverLine(page, "IC50 [nM]", "CPD-102709", el("Datagrid viewer")));
      await session.step(52, "Then no tooltip should show", () => noTooltip(page));
      await session.step(53, "When user hovers over the ID of card \"CPD-102709\" in Datagrid viewer", () => hoverId(page, "CPD-102709", el("Datagrid viewer")));
      await session.step(54, "Then no tooltip should show", () => noTooltip(page));
      await session.step(55, "Given user sets \"Card Width\" property of Datagrid viewer to \"40\"", () => setProperty(page, "Card Width", el("Datagrid viewer"), "40"));
      await session.step(56, "When user hovers over the \"IC50 [nM]\" line of card \"CPD-102709\" in Datagrid viewer", () => hoverLine(page, "IC50 [nM]", "CPD-102709", el("Datagrid viewer")));
      await session.step(57, "Then tooltip should have text \">10000\"", () => shouldHaveText(page, el("tooltip"), ">10000"));
      await session.step(58, "When user hovers over the ID of card \"CPD-102709\" in Datagrid viewer", () => hoverId(page, "CPD-102709", el("Datagrid viewer")));
      await session.step(59, "Then tooltip should have text \"CPD-102709\"", () => shouldHaveText(page, el("tooltip"), "CPD-102709"));
      await session.step(60, "And user sets \"Card Width\" property of Datagrid viewer to \"160\"", () => setProperty(page, "Card Width", el("Datagrid viewer"), "160"));
    });
    await run.scenario("The ID copies on a click of its icon", async () => {
      await session.step(63, "When user hovers over the ID of card \"CPD-106868\" in Datagrid viewer", () => hoverId(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(64, "Then the card \"CPD-106868\" in Datagrid viewer should be outlined under the pointer", () => hoverOutline(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(65, "And copy icon of \"CPD-106868\" Datagrid card should be visible", () => shouldBe(page, el("copy icon of \"CPD-106868\" Datagrid card"), "visible"));
      await session.step(66, "When user clicks the copy icon of card \"CPD-106868\" in Datagrid viewer", () => clickCopy(page, "CPD-106868", el("Datagrid viewer")));
      await session.step(67, "Then the clipboard should have text \"CPD-106868\"", () => clipboardHas(page, "CPD-106868"));
      await session.step(68, "And the picked cards of Datagrid viewer should be \"\"", () => pickedCards(page, el("Datagrid viewer"), ""));
    });
    await run.scenario("A result dated in the last seven days has a dot that says its date column and when", async () => {
      await session.step(71, "Given user selects rows where \"Id\" is one of \"CPD-104065, CPD-106642\"", () => selectWhereOneOf(page, "Id", "CPD-104065, CPD-106642"));
      await session.step(72, "Then the \"IC50 [nM]\" line of card \"CPD-106642\" in Datagrid viewer should show a freshness dot", () => freshDot(page, "IC50 [nM]", "CPD-106642", el("Datagrid viewer")));
      await session.step(73, "And the \"IC50 [nM]\" line of card \"CPD-104065\" in Datagrid viewer should show no freshness dot", () => noFreshDot(page, "IC50 [nM]", "CPD-104065", el("Datagrid viewer")));
      await session.step(74, "And the \"pIC50\" line of card \"CPD-106642\" in Datagrid viewer should show no freshness dot", () => noFreshDot(page, "pIC50", "CPD-106642", el("Datagrid viewer")));
      await session.step(75, "When user hovers over the freshness dot of the \"IC50 [nM]\" line of card \"CPD-106642\" in Datagrid viewer", () => hoverFreshDot(page, "IC50 [nM]", "CPD-106642", el("Datagrid viewer")));
      await session.step(76, "Then tooltip should contain text \"IC50 Date:\"", () => shouldContainText(page, el("tooltip"), "IC50 Date:"));
      await session.step(77, "And tooltip should contain text \"days ago\"", () => shouldContainText(page, el("tooltip"), "days ago"));
    });
    await run.scenario("A card with no ID shows \"-\", which says there is no data", async () => {
      await session.step(80, "Given user selects all rows", () => selectAllRows(page));
      await session.step(81, "When user hovers over the ID of card \"-\" in Datagrid viewer", () => hoverId(page, "-", el("Datagrid viewer")));
      await session.step(82, "Then tooltip should have text \"No data available\"", () => shouldHaveText(page, el("tooltip"), "No data available"));
      await session.step(83, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    });
    await run.scenario("A label cut short shows its full text on hover, clear of the label under it", async () => {
      await session.step(86, "Given user sets \"Label Column Width\" property of Datagrid viewer to \"100\"", () => setProperty(page, "Label Column Width", el("Datagrid viewer"), "100"));
      await session.step(87, "When user hovers over the \"Clint [µL/min/mg]\" label of Datagrid viewer", () => hoverLabel(page, "Clint [µL/min/mg]", el("Datagrid viewer")));
      await session.step(88, "Then tooltip should have text \"Clint [µL/min/mg]\"", () => shouldHaveText(page, el("tooltip"), "Clint [µL/min/mg]"));
      await session.step(89, "And tooltip should not overlap first \"hERG IC50 [µM]\" card label", () => clearOf(page, el("tooltip"), el("first \"hERG IC50 [µM]\" card label")));
      await session.step(90, "When user hovers over the \"LogD\" label of Datagrid viewer", () => hoverLabel(page, "LogD", el("Datagrid viewer")));
      await session.step(91, "Then tooltip should be hidden", () => shouldBe(page, el("tooltip"), "hidden"));
      await session.step(92, "And user sets \"Label Column Width\" property of Datagrid viewer to \"260\"", () => setProperty(page, "Label Column Width", el("Datagrid viewer"), "260"));
    });
    await run.scenario("A molecule on a line is drawn in its tooltip", async () => {
      await session.step(95, "Given user sets \"Columns\" property of Datagrid viewer to '[{\"columns\":[\"Primary Scaffold\"]},{\"columns\":[\"IC50 [nM]\"]}]'", () => setProperty(page, "Columns", el("Datagrid viewer"), "[{\"columns\":[\"Primary Scaffold\"]},{\"columns\":[\"IC50 [nM]\"]}]"));
      await session.step(96, "When user hovers over the \"Primary Scaffold\" line of card \"CPD-104065\" in Datagrid viewer", () => hoverLine(page, "Primary Scaffold", "CPD-104065", el("Datagrid viewer")));
      await session.step(97, "Then the tooltip should show a structure drawing", () => tooltipDrawing(page));
    });
    run.finish();
  });
});
