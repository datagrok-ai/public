/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/apps/flow-dependent-inputs.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../bindings/biostructure.js';
import '../../bindings/connections.js';
import '../../bindings/file-formats.js';
import '../../bindings/flow.js';
import '../../bindings/function-view.js';
import '../../bindings/grid.js';
import '../../bindings/queries.js';
import '../../bindings/tile-viewer.js';
import '../../bindings/trellis-plot.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, selectIn, shouldBe, shouldContainText, shouldHaveText, shouldHaveValue, shouldOffer, typeInto, visibleCount} from '@datagrok-libraries/bdd/bindings/common/steps';
import {openApp, packageInstalled, scriptOnServer, simpleModeOff, standHasReachableConnection} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {readingIs} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Flow inputs suggest and offer the choices their function's parameters do", () => {
  const session = feature(test, "features/apps/flow-dependent-inputs.feature", import.meta.url);
  test("Flow inputs suggest and offer the choices their function's parameters do", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 5, page);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And simple mode is off", () => simpleModeOff(page));
    await session.step(18, "And the \"Chembl\" package is installed", () => packageInstalled(page, "Chembl"));
    await session.step(19, "And the stand has a reachable \"Chembl\" connection", () => standHasReachableConnection(page, "Chembl"));
    await session.step(20, "And a script \"BDDFlowOptions{time}\" is on the server:", () => scriptOnServer(page, session.text("BDDFlowOptions{time}"), session.text("//language: flow\n//tags: flow\n{\"version\":\"2.0\",\"name\":\"BDDFlowOptions{time}\",\"description\":\"\",\"author\":\"\",\"created\":\"\",\"modified\":\"\",\"nodes\":[{\"id\":\"o\",\"typeName\":\"Inputs/Property Input\",\"label\":\"Organism\",\"description\":\"\",\"pos\":{\"x\":40,\"y\":40},\"properties\":{},\"inputValues\":{}},{\"id\":\"a\",\"typeName\":\"DG Functions/Uncategorized/BioactivityDataForBacterialTargetsForOrganism\",\"label\":\"Bioactivity A\",\"description\":\"\",\"pos\":{\"x\":400,\"y\":40},\"properties\":{},\"inputValues\":{\"organism\":\"Shigella\"}},{\"id\":\"b\",\"typeName\":\"DG Functions/Uncategorized/BioactivityDataForBacterialTargetsForOrganism\",\"label\":\"Bioactivity B\",\"description\":\"\",\"pos\":{\"x\":400,\"y\":200},\"properties\":{},\"inputValues\":{\"organism\":\"Shigella\"}},{\"id\":\"l1\",\"typeName\":\"Inputs/Property Input\",\"label\":\"Level 1\",\"description\":\"\",\"pos\":{\"x\":40,\"y\":360},\"properties\":{},\"inputValues\":{}},{\"id\":\"l2\",\"typeName\":\"Inputs/Property Input\",\"label\":\"Level 2\",\"description\":\"\",\"pos\":{\"x\":40,\"y\":520},\"properties\":{},\"inputValues\":{}},{\"id\":\"t\",\"typeName\":\"DG Functions/Uncategorized/AtcClassification\",\"label\":\"ATC\",\"description\":\"\",\"pos\":{\"x\":400,\"y\":400},\"properties\":{},\"inputValues\":{\"level1\":\"NERVOUS SYSTEM\",\"level2\":\"\",\"level3\":\"\",\"level4\":\"\"}}],\"connections\":[{\"id\":\"c1\",\"source\":\"o\",\"sourceOutput\":\"value\",\"target\":\"a\",\"targetInput\":\"organism\"},{\"id\":\"c2\",\"source\":\"l1\",\"sourceOutput\":\"value\",\"target\":\"t\",\"targetInput\":\"level1\"},{\"id\":\"c3\",\"source\":\"l2\",\"sourceOutput\":\"value\",\"target\":\"t\",\"targetInput\":\"level2\"}],\"annotations\":[],\"groups\":[],\"metadata\":{\"settings\":{\"scriptName\":\"BDDFlowOptions{time}\",\"scriptDescription\":\"\",\"tags\":[\"flow\"]}}}")));
    await session.step(26, "And user opens the \"Flow\" app", () => openApp(page, "Flow"));
    await run.scenario("The organism input suggests organisms on its card as the user types", async () => {
      await session.step(29, "When user clicks on \"BDDFlowOptions{time}\" recent flow", () => clickOn(page, el(session.text("\"BDDFlowOptions{time}\" recent flow"))));
      await session.step(30, "Then the \"nodes\" reading of flow editor widget should be 6", () => readingIs(page, "nodes", el("flow editor widget"), 6));
      await session.step(31, "And Value input in \"Organism\" flow node should have value \"Shigella\"", () => shouldHaveValue(page, el("Value input in \"Organism\" flow node"), "Shigella"));
      await session.step(32, "When user types \"Shig\" into Value input in \"Organism\" flow node", () => typeInto(page, "Shig", el("Value input in \"Organism\" flow node")));
      await session.step(33, "Then there should be 7 visible typeahead suggestion in \"Organism\" flow node", () => visibleCount(page, 7, el("typeahead suggestion in \"Organism\" flow node")));
      await session.step(34, "And \"Shigella flexneri\" typeahead suggestion in \"Organism\" flow node should be visible", () => shouldBe(page, el("\"Shigella flexneri\" typeahead suggestion in \"Organism\" flow node"), "visible"));
      await session.step(35, "And \"Plesiomonas shigelloides\" typeahead suggestion in \"Organism\" flow node should be visible", () => shouldBe(page, el("\"Plesiomonas shigelloides\" typeahead suggestion in \"Organism\" flow node"), "visible"));
      await session.step(36, "When user clicks on \"Shigella flexneri\" typeahead suggestion in \"Organism\" flow node", () => clickOn(page, el("\"Shigella flexneri\" typeahead suggestion in \"Organism\" flow node")));
      await session.step(37, "Then Value input in \"Organism\" flow node should have value \"Shigella flexneri\"", () => shouldHaveValue(page, el("Value input in \"Organism\" flow node"), "Shigella flexneri"));
      await session.step(38, "And there should be 0 visible typeahead suggestion in \"Organism\" flow node", () => visibleCount(page, 0, el("typeahead suggestion in \"Organism\" flow node")));
      await session.step(39, "When user clicks on title of \"Organism\" flow node", () => clickOn(page, el("title of \"Organism\" flow node")));
      await session.step(40, "Then Value input in context panel should have value \"Shigella flexneri\"", () => shouldHaveValue(page, el("Value input in context panel"), "Shigella flexneri"));
    });
    await run.scenario("Its Value row in the context panel suggests too, and a pick there reaches the card", async () => {
      await session.step(43, "When user types \"sonn\" into Value input in context panel", () => typeInto(page, "sonn", el("Value input in context panel")));
      await session.step(44, "Then there should be 1 visible typeahead suggestion in context panel", () => visibleCount(page, 1, el("typeahead suggestion in context panel")));
      await session.step(45, "When user clicks on \"Shigella sonnei\" typeahead suggestion in context panel", () => clickOn(page, el("\"Shigella sonnei\" typeahead suggestion in context panel")));
      await session.step(46, "Then Value input in context panel should have value \"Shigella sonnei\"", () => shouldHaveValue(page, el("Value input in context panel"), "Shigella sonnei"));
      await session.step(47, "And Value input in \"Organism\" flow node should have value \"Shigella sonnei\"", () => shouldHaveValue(page, el("Value input in \"Organism\" flow node"), "Shigella sonnei"));
    });
    await run.scenario("The query node's own panel suggests for an organism nothing is wired into", async () => {
      await session.step(50, "When user clicks on title of \"Bioactivity B\" flow node", () => clickOn(page, el("title of \"Bioactivity B\" flow node")));
      await session.step(51, "Then Organism input in context panel should have value \"Shigella\"", () => shouldHaveValue(page, el("Organism input in context panel"), "Shigella"));
      await session.step(52, "When user types \"Shig\" into Organism input in context panel", () => typeInto(page, "Shig", el("Organism input in context panel")));
      await session.step(53, "Then there should be 7 visible typeahead suggestion in context panel", () => visibleCount(page, 7, el("typeahead suggestion in context panel")));
      await session.step(54, "When user clicks on \"Shigella boydii\" typeahead suggestion in context panel", () => clickOn(page, el("\"Shigella boydii\" typeahead suggestion in context panel")));
      await session.step(55, "Then Organism input in context panel should have value \"Shigella boydii\"", () => shouldHaveValue(page, el("Organism input in context panel"), "Shigella boydii"));
    });
    await run.scenario("Level 2 lists the subgroups of the level 1 picked, and nothing runs", async () => {
      await session.step(58, "Then Value input in \"Level 1\" flow node should have value \"NERVOUS SYSTEM\"", () => shouldHaveValue(page, el("Value input in \"Level 1\" flow node"), "NERVOUS SYSTEM"));
      await session.step(59, "And Value input in \"Level 2\" flow node should offer \"ANALGESICS, ANESTHETICS, ANTI-PARKINSON DRUGS, ANTIEPILEPTICS, OTHER NERVOUS SYSTEM DRUGS, PSYCHOANALEPTICS, PSYCHOLEPTICS\"", () => shouldOffer(page, el("Value input in \"Level 2\" flow node"), "ANALGESICS, ANESTHETICS, ANTI-PARKINSON DRUGS, ANTIEPILEPTICS, OTHER NERVOUS SYSTEM DRUGS, PSYCHOANALEPTICS, PSYCHOLEPTICS"));
      await session.step(60, "When user selects \"ANTIINFECTIVES FOR SYSTEMIC USE\" in Value input in \"Level 1\" flow node", () => selectIn(page, "ANTIINFECTIVES FOR SYSTEMIC USE", el("Value input in \"Level 1\" flow node")));
      await session.step(61, "Then Value input in \"Level 2\" flow node should offer \"ANTIBACTERIALS FOR SYSTEMIC USE, ANTIMYCOBACTERIALS, ANTIMYCOTICS FOR SYSTEMIC USE, ANTIVIRALS FOR SYSTEMIC USE, IMMUNE SERA AND IMMUNOGLOBULINS, VACCINES\"", () => shouldOffer(page, el("Value input in \"Level 2\" flow node"), "ANTIBACTERIALS FOR SYSTEMIC USE, ANTIMYCOBACTERIALS, ANTIMYCOTICS FOR SYSTEMIC USE, ANTIVIRALS FOR SYSTEMIC USE, IMMUNE SERA AND IMMUNOGLOBULINS, VACCINES"));
      await session.step(62, "And info line of \"ATC\" flow node should contain text \"Searches compound structures\"", () => shouldContainText(page, el("info line of \"ATC\" flow node"), "Searches compound structures"));
    });
    await run.scenario("The flow runs with what was picked", async () => {
      await session.step(65, "When user selects \"ANTIMYCOBACTERIALS\" in Value input in \"Level 2\" flow node", () => selectIn(page, "ANTIMYCOBACTERIALS", el("Value input in \"Level 2\" flow node")));
      await session.step(66, "And user clicks on flow run button", () => clickOn(page, el("flow run button")));
      await session.step(67, "Then info line of \"ATC\" flow node should have text \"Done · 26 × 5\"", () => shouldHaveText(page, el("info line of \"ATC\" flow node"), "Done · 26 × 5"));
      await session.step(68, "And info line of \"Bioactivity A\" flow node should have text \"Done · 651 × 8\"", () => shouldHaveText(page, el("info line of \"Bioactivity A\" flow node"), "Done · 651 × 8"));
      await session.step(69, "And info line of \"Bioactivity B\" flow node should have text \"Done · 326 × 8\"", () => shouldHaveText(page, el("info line of \"Bioactivity B\" flow node"), "Done · 326 × 8"));
    });
    run.finish();
  });
});
