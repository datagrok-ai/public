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
import {gridShowsColumns, gridShowsNoText, openViewsNamed, topMenuGroupExactly} from '../../bindings/catalog.js';
import {handMadeRow, noModelsNamed, noRunsOf} from '../../bindings/server.js';
import {catalogLists, newTrainingShown, noBalloonAtAll, openDemoFile, rememberShownTraining} from '../../bindings/train.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, expand, hoverOver, shouldBe, shouldContainText, shouldHaveValue, shouldNotContainText, visibleCount} from '@datagrok-libraries/bdd/bindings/common/steps';
import {pickFromTopMenu, topMenuLists} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {call} from '@datagrok-libraries/bdd/bindings/platform/functions';
import {browsePanelOpen, closeCurrentView, dialogCloses, switchTableView, switchView, userSettingsPutBack, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noBalloons, noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("The Models view, and the platform's entry points that open it", () => {
  const session = feature(test, "features/app/app-and-menus.feature", import.meta.url);
  test("The Models view, and the platform's entry points that open it", {tag: ["@journey", "@serial"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 3, page);
    await session.step(34, "Given user is logged in", () => loggedIn(page));
    await session.step(35, "And the \"Forge view\" user settings are put back at feature end", () => userSettingsPutBack(page, "Forge view"));
    await session.step(36, "And no Forge models named \"forge-test-app-hand-{time}\" are on the server", () => noModelsNamed(page, session.text("forge-test-app-hand-{time}")));
    await session.step(37, "And no Forge training runs of the table \"forge-test-iris-{time}\" are on the server", () => noRunsOf(page, session.text("forge-test-iris-{time}")));
    await session.step(38, "And user opens the demo file \"iris.csv\" as \"forge-test-iris-{time}\"", () => openDemoFile(page, "iris.csv", session.text("forge-test-iris-{time}")));
    await session.step(39, "And a Forge model row \"forge-test-app-hand-{time}\" without a model file is on the server", () => handMadeRow(page, session.text("forge-test-app-hand-{time}")));
    await session.step(40, "Then no balloon of any colour should have been shown", () => noBalloonAtAll(page));
    await session.step(41, "And no errors should have been logged", () => noErrors(page));
    await run.scenario("The Models view opens from Browse > Platform > Predictive models and from Forge:forgeModels (1.2, 6.4, 4.13)", async () => {
      await session.step(44, "Then the top menu should list:", () => topMenuLists(page, [["ML > Models > Train Model..."],["ML > Models > Apply Model..."]]), [["ML > Models > Train Model..."],["ML > Models > Apply Model..."]]);
      await session.step(47, "And the \"ML > Models\" top menu group should list exactly \"Train Model..., Apply Model...\"", () => topMenuGroupExactly(page, "ML > Models", "Train Model..., Apply Model..."));
      await session.step(48, "Given the browse panel is open", () => browsePanelOpen(page));
      await session.step(49, "When user expands \"Platform\" tree node inside browse tree", () => expand(page, el("\"Platform\" tree node inside browse tree")));
      await session.step(50, "And user clicks on \"Predictive models\" tree node inside browse tree", () => clickOn(page, el("\"Predictive models\" tree node inside browse tree")));
      await session.step(51, "Then the \"Models\" view should be current", () => viewIsCurrent(page, "Models"));
      await session.step(52, "And forge app should be visible", () => shouldBe(page, el("forge app"), "visible"));
      await session.step(53, "When user switches to the \"forge-test-iris-{time}\" table view", () => switchTableView(page, session.text("forge-test-iris-{time}")));
      await session.step(54, "And user calls \"Forge:forgeModels\" function", () => call(page, "Forge:forgeModels"));
      await session.step(55, "Then the \"Models\" view should be current", () => viewIsCurrent(page, "Models"));
      await session.step(56, "And there should be 1 open view named \"Models\"", () => openViewsNamed(page, 1, "Models"));
      await session.step(57, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(58, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The catalog shows its captions, its Refresh icon and Applicable to; Engine appears nowhere (1.3, 1.4)", async () => {
      await session.step(61, "Given user switches to the \"Models\" view", () => switchView(page, "Models"));
      await session.step(62, "When user clicks on \"Show as a table\" icon in forge app", () => clickOn(page, el("\"Show as a table\" icon in forge app")));
      await session.step(63, "Then grid viewer in forge app should show the columns \"Name, Method, Task, Target, Data storage, Training rows, Tags, Created\"", () => gridShowsColumns(page, el("grid viewer in forge app"), "Name, Method, Task, Target, Data storage, Training rows, Tags, Created"));
      await session.step(64, "And grid viewer in forge app should list the Forge model \"forge-test-app-hand-{time}\"", () => catalogLists(page, el("grid viewer in forge app"), session.text("forge-test-app-hand-{time}")));
      await session.step(65, "And \"Refresh\" icon in forge app should be enabled", () => shouldBe(page, el("\"Refresh\" icon in forge app"), "enabled"));
      await session.step(66, "And \"Applicable to\" input in forge app should be visible", () => shouldBe(page, el("\"Applicable to\" input in forge app"), "visible"));
      await session.step(67, "And \"Applicable to\" input in forge app should have value \"\"", () => shouldHaveValue(page, el("\"Applicable to\" input in forge app"), ""));
      await session.step(68, "And forge app should not contain text \"Engine\"", () => shouldNotContainText(page, el("forge app"), "Engine"));
      await session.step(69, "And no drawn cell or header of grid viewer in forge app should contain \"Engine\"", () => gridShowsNoText(page, el("grid viewer in forge app"), "Engine"));
      await session.step(70, "When user hovers over \"Refresh\" icon in forge app", () => hoverOver(page, el("\"Refresh\" icon in forge app")));
      await session.step(71, "Then tooltip should contain text \"Refresh\"", () => shouldContainText(page, el("tooltip"), "Refresh"));
      await session.step(72, "When user closes the current view", () => closeCurrentView(page));
      await session.step(73, "Then forge app should be absent", () => shouldBe(page, el("forge app"), "absent"));
      await session.step(74, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(75, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("ML | Models opens Forge's Train view and Apply dialog, not the old tool's (1.6, 2.9)", async () => {
      await session.step(78, "Given user switches to the \"forge-test-iris-{time}\" table view", () => switchTableView(page, session.text("forge-test-iris-{time}")));
      await session.step(79, "And user remembers the shown training", () => rememberShownTraining(page));
      await session.step(80, "When user picks \"ML > Models > Train Model...\" from the top menu", () => pickFromTopMenu(page, "ML > Models > Train Model..."));
      await session.step(81, "Then the \"Predictive model\" view should be current", () => viewIsCurrent(page, "Predictive model"));
      await session.step(82, "And a new training's result should be shown", () => newTrainingShown(page));
      await session.step(83, "And train form should be visible", () => shouldBe(page, el("train form"), "visible"));
      await session.step(84, "And model preview should be absent", () => shouldBe(page, el("model preview"), "absent"));
      await session.step(85, "When user closes the current view", () => closeCurrentView(page));
      await session.step(86, "And user switches to the \"forge-test-iris-{time}\" table view", () => switchTableView(page, session.text("forge-test-iris-{time}")));
      await session.step(87, "And user picks \"ML > Models > Apply Model...\" from the top menu", () => pickFromTopMenu(page, "ML > Models > Apply Model..."));
      await session.step(88, "Then there should be 1 visible \"Apply predictive model\" dialog", () => visibleCount(page, 1, el("\"Apply predictive model\" dialog")));
      await session.step(89, "And Inputs input in \"Apply predictive model\" dialog should be absent", () => shouldBe(page, el("Inputs input in \"Apply predictive model\" dialog"), "absent"));
      await session.step(90, "When user clicks on CANCEL button in \"Apply predictive model\" dialog", () => clickOn(page, el("CANCEL button in \"Apply predictive model\" dialog")));
      await session.step(91, "Then the \"Apply predictive model\" dialog should close", () => dialogCloses(page, "Apply predictive model"));
      await session.step(92, "When user calls \"Forge:forgeModels\" function", () => call(page, "Forge:forgeModels"));
      await session.step(93, "Then the \"Models\" view should be current", () => viewIsCurrent(page, "Models"));
      await session.step(94, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(95, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
