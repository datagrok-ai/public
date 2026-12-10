/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/app/app-and-menus.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../bindings/elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {openViewsNamed, topMenuGroupExactly} from '../../bindings/catalog.js';
import {noRunsOf} from '../../bindings/server.js';
import {newTrainingShown, noBalloonAtAll, openDemoFile, rememberShownTraining} from '../../bindings/train.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, expand, hoverOver, placeholderStarts, shouldBe, shouldContainText, shouldHaveValue, shouldNotContainText, visibleCount} from '@datagrok-libraries/bdd/bindings/common/steps';
import {pickFromTopMenu, topMenuLists} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {call} from '@datagrok-libraries/bdd/bindings/platform/functions';
import {browsePanelOpen, closeCurrentView, dialogCloses, switchTableView, switchView, urlShouldContain, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noBalloons, noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("The Models view, the platform's entry points that open it", () => {
  const session = feature(test, "features/app/app-and-menus.feature", import.meta.url);
  test("The Models view, the platform's entry points that open it", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 3, page);
    await session.step(28, "Given user is logged in", () => loggedIn(page));
    await session.step(29, "And no Forge training runs of the table \"forge-test-iris-{time}\" are on the server", () => noRunsOf(page, session.text("forge-test-iris-{time}")));
    await session.step(30, "And user opens the demo file \"iris.csv\" as \"forge-test-iris-{time}\"", () => openDemoFile(page, "iris.csv", session.text("forge-test-iris-{time}")));
    await session.step(31, "Then no balloon of any colour should have been shown", () => noBalloonAtAll(page));
    await session.step(32, "And no errors should have been logged", () => noErrors(page));
    await run.scenario("The Models view opens from Browse > Platform > Predictive models and from Forge:forgeModels (1.1, 1.2, 6.4, 4.13)", async () => {
      await session.step(35, "Then the top menu should list:", () => topMenuLists(page, [["ML > Models > Train Model..."],["ML > Models > Apply Model..."]]), [["ML > Models > Train Model..."],["ML > Models > Apply Model..."]]);
      await session.step(38, "And the \"ML > Models\" top menu group should list exactly \"Train Model..., Apply Model...\"", () => topMenuGroupExactly(page, "ML > Models", "Train Model..., Apply Model..."));
      await session.step(39, "Given the browse panel is open", () => browsePanelOpen(page));
      await session.step(40, "When user expands \"Platform\" tree node inside browse tree", () => expand(page, el("\"Platform\" tree node inside browse tree")));
      await session.step(41, "And user clicks on \"Predictive models\" tree node inside browse tree", () => clickOn(page, el("\"Predictive models\" tree node inside browse tree")));
      await session.step(42, "Then the \"Models\" view should be current", () => viewIsCurrent(page, "Models"));
      await session.step(43, "And model catalog should be visible", () => shouldBe(page, el("model catalog"), "visible"));
      await session.step(44, "And the page address should contain \"/models\"", () => urlShouldContain(page, "/models"));
      await session.step(45, "When user switches to the \"forge-test-iris-{time}\" table view", () => switchTableView(page, session.text("forge-test-iris-{time}")));
      await session.step(46, "And user calls \"Forge:forgeModels\" function", () => call(page, "Forge:forgeModels"));
      await session.step(47, "Then the \"Models\" view should be current", () => viewIsCurrent(page, "Models"));
      await session.step(48, "And there should be 1 open view named \"Models\"", () => openViewsNamed(page, 1, "Models"));
      await session.step(49, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(50, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The catalog's toolbar: Refresh, the view modes, the sort, the search and Applicable to; Engine appears nowhere (1.3, 1.4)", async () => {
      await session.step(53, "Given user switches to the \"Models\" view", () => switchView(page, "Models"));
      await session.step(54, "Then \"Refresh\" icon in model catalog should be enabled", () => shouldBe(page, el("\"Refresh\" icon in model catalog"), "enabled"));
      await session.step(55, "And \"Show as a list\" icon in model catalog should be visible", () => shouldBe(page, el("\"Show as a list\" icon in model catalog"), "visible"));
      await session.step(56, "And \"Show as cards\" icon in model catalog should be visible", () => shouldBe(page, el("\"Show as cards\" icon in model catalog"), "visible"));
      await session.step(57, "And \"Show as a table\" icon in model catalog should be visible", () => shouldBe(page, el("\"Show as a table\" icon in model catalog"), "visible"));
      await session.step(58, "And \"Sort\" icon in model catalog should be visible", () => shouldBe(page, el("\"Sort\" icon in model catalog"), "visible"));
      await session.step(59, "And catalog search should be visible", () => shouldBe(page, el("catalog search"), "visible"));
      await session.step(60, "And the placeholder of catalog search should start with \"Search models by name, target, method or #tag\"", () => placeholderStarts(page, el("catalog search"), "Search models by name, target, method or #tag"));
      await session.step(61, "And \"Applicable to\" input in model catalog should be visible", () => shouldBe(page, el("\"Applicable to\" input in model catalog"), "visible"));
      await session.step(62, "And \"Applicable to\" input in model catalog should have value \"\"", () => shouldHaveValue(page, el("\"Applicable to\" input in model catalog"), ""));
      await session.step(63, "And model catalog should not contain text \"Engine\"", () => shouldNotContainText(page, el("model catalog"), "Engine"));
      await session.step(64, "When user hovers over \"Refresh\" icon in model catalog", () => hoverOver(page, el("\"Refresh\" icon in model catalog")));
      await session.step(65, "Then tooltip should contain text \"Refresh\"", () => shouldContainText(page, el("tooltip"), "Refresh"));
      await session.step(66, "When user closes the current view", () => closeCurrentView(page));
      await session.step(67, "Then model catalog should be absent", () => shouldBe(page, el("model catalog"), "absent"));
      await session.step(68, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(69, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("ML | Models opens Forge's Train view and Apply dialog, not the old tool's (1.6, 2.9)", async () => {
      await session.step(72, "Given user switches to the \"forge-test-iris-{time}\" table view", () => switchTableView(page, session.text("forge-test-iris-{time}")));
      await session.step(73, "And user remembers the shown training", () => rememberShownTraining(page));
      await session.step(74, "When user picks \"ML > Models > Train Model...\" from the top menu", () => pickFromTopMenu(page, "ML > Models > Train Model..."));
      await session.step(75, "Then the \"Predictive model\" view should be current", () => viewIsCurrent(page, "Predictive model"));
      await session.step(76, "And a new training's result should be shown", () => newTrainingShown(page));
      await session.step(77, "And train form should be visible", () => shouldBe(page, el("train form"), "visible"));
      await session.step(78, "And model preview should be absent", () => shouldBe(page, el("model preview"), "absent"));
      await session.step(79, "When user closes the current view", () => closeCurrentView(page));
      await session.step(80, "And user switches to the \"forge-test-iris-{time}\" table view", () => switchTableView(page, session.text("forge-test-iris-{time}")));
      await session.step(81, "And user picks \"ML > Models > Apply Model...\" from the top menu", () => pickFromTopMenu(page, "ML > Models > Apply Model..."));
      await session.step(82, "Then there should be 1 visible \"Apply predictive model\" dialog", () => visibleCount(page, 1, el("\"Apply predictive model\" dialog")));
      await session.step(83, "And Inputs input in \"Apply predictive model\" dialog should be absent", () => shouldBe(page, el("Inputs input in \"Apply predictive model\" dialog"), "absent"));
      await session.step(84, "When user clicks on CANCEL button in \"Apply predictive model\" dialog", () => clickOn(page, el("CANCEL button in \"Apply predictive model\" dialog")));
      await session.step(85, "Then the \"Apply predictive model\" dialog should close", () => dialogCloses(page, "Apply predictive model"));
      await session.step(86, "When user calls \"Forge:forgeModels\" function", () => call(page, "Forge:forgeModels"));
      await session.step(87, "Then the \"Models\" view should be current", () => viewIsCurrent(page, "Models"));
      await session.step(88, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(89, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
