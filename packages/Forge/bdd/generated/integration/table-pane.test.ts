/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/integration/table-pane.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../bindings/elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {applicationsCount, newestApplicationShouldHave, noModelsNamed, noRunsOf, shownIsNewestRun} from '../../bindings/server.js';
import {modelLinesList, paneComesAfter, tableIsCurrentObject} from '../../bindings/table-pane.js';
import {countTaskBarEntries, newTrainingShown, noBalloonAtAll, openDemoFile, panelShowsModel, rememberShownTraining, taskBarEntryEnded, trainThroughApiWith} from '../../bindings/train.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, expand, hoverOver, pressKey, rightClickOn, shouldBe, shouldContainText, shouldHaveText, shouldHaveValue, visibleCount} from '@datagrok-libraries/bdd/bindings/common/steps';
import {hasColumn} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {closeCurrentView, contextPanelOpen, dialogCloses, switchTableView, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {infoBalloonText, menuLists, noBalloons, noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("The table pane Models: the models that fit a table, their tooltip, menu and run icon, and Train", () => {
  const session = feature(test, "features/integration/table-pane.feature", import.meta.url);
  test("The table pane Models: the models that fit a table, their tooltip, menu and run icon, and Train", {tag: ["@journey", "@serial"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 6, page);
    await session.step(34, "Given user is logged in", () => loggedIn(page));
    await session.step(35, "And no Forge models named \"forge-test-pane-iris-{time}, forge-test-pane-flower-{time}, forge-test-pane-quality-{time}, forge-test-pane-demog-{time}\" are on the server", () => noModelsNamed(page, session.text("forge-test-pane-iris-{time}, forge-test-pane-flower-{time}, forge-test-pane-quality-{time}, forge-test-pane-demog-{time}")));
    await session.step(36, "And no Forge training runs of the tables \"forge-test-iris-{time}, forge-test-wine-{time}, forge-test-demog-{time}\" are on the server", () => noRunsOf(page, session.text("forge-test-iris-{time}, forge-test-wine-{time}, forge-test-demog-{time}")));
    await session.step(37, "And user opens the demo file \"winequality.csv\" as \"forge-test-wine-{time}\"", () => openDemoFile(page, "winequality.csv", session.text("forge-test-wine-{time}")));
    await session.step(38, "And a Forge model \"forge-test-pane-quality-{time}\" is trained on the current table through the API with:", () => trainThroughApiWith(page, session.text("forge-test-pane-quality-{time}"), [["target","quality"],["method","Linear Regression"]]), [["target","quality"],["method","Linear Regression"]]);
    await session.step(41, "And user opens the demo file \"demog.csv\" as \"forge-test-demog-{time}\"", () => openDemoFile(page, "demog.csv", session.text("forge-test-demog-{time}")));
    await session.step(42, "And a Forge model \"forge-test-pane-demog-{time}\" is trained on the current table through the API with:", () => trainThroughApiWith(page, session.text("forge-test-pane-demog-{time}"), [["target","AGE"],["features","HEIGHT, WEIGHT"],["method","Linear Regression"]]), [["target","AGE"],["features","HEIGHT, WEIGHT"],["method","Linear Regression"]]);
    await session.step(46, "And user opens the demo file \"iris.csv\" as \"forge-test-iris-{time}\"", () => openDemoFile(page, "iris.csv", session.text("forge-test-iris-{time}")));
    await session.step(47, "And a Forge model \"forge-test-pane-iris-{time}\" is trained on the current table through the API with:", () => trainThroughApiWith(page, session.text("forge-test-pane-iris-{time}"), [["target","Species"],["method","XGBoost"]]), [["target","Species"],["method","XGBoost"]]);
    await session.step(50, "And a Forge model \"forge-test-pane-flower-{time}\" is trained on the current table through the API with:", () => trainThroughApiWith(page, session.text("forge-test-pane-flower-{time}"), [["target","Species"],["method","XGBoost"]]), [["target","Species"],["method","XGBoost"]]);
    await session.step(53, "And the context panel is open", () => contextPanelOpen(page));
    await session.step(54, "Then no balloon of any colour should have been shown", () => noBalloonAtAll(page));
    await session.step(55, "And no errors should have been logged", () => noErrors(page));
    await run.scenario("A table's context panel lists the models that fit it, newest first, after the built-in panes (6.1, 4.13)", async () => {
      await session.step(58, "Given the table \"forge-test-iris-{time}\" is the current object", () => tableIsCurrentObject(page, session.text("forge-test-iris-{time}")));
      await session.step(59, "Then the \"Models\" pane in context panel should come after the \"Script\" pane", () => paneComesAfter(page, "Models", "Script"));
      await session.step(60, "When user expands \"Models\" pane in context panel", () => expand(page, el("\"Models\" pane in context panel")));
      await session.step(61, "Then the model lines of \"Models\" pane in context panel should list exactly \"forge-test-pane-flower-{time}, forge-test-pane-iris-{time}\" among those ending in \"-{time}\"", () => modelLinesList(page, el("\"Models\" pane in context panel"), session.text("forge-test-pane-flower-{time}, forge-test-pane-iris-{time}"), session.text("-{time}")));
      await session.step(62, "And \"forge-test-pane-quality-{time}\" model line in \"Models\" pane in context panel should be absent", () => shouldBe(page, el(session.text("\"forge-test-pane-quality-{time}\" model line in \"Models\" pane in context panel")), "absent"));
      await session.step(63, "And \"forge-test-pane-demog-{time}\" model line in \"Models\" pane in context panel should be absent", () => shouldBe(page, el(session.text("\"forge-test-pane-demog-{time}\" model line in \"Models\" pane in context panel")), "absent"));
      await session.step(64, "And menu arrow of \"forge-test-pane-iris-{time}\" model line in \"Models\" pane in context panel should be visible", () => shouldBe(page, el(session.text("menu arrow of \"forge-test-pane-iris-{time}\" model line in \"Models\" pane in context panel")), "visible"));
      await session.step(65, "And \"Train\" button in \"Models\" pane in context panel should be visible", () => shouldBe(page, el("\"Train\" button in \"Models\" pane in context panel"), "visible"));
      await session.step(66, "When user hovers over run icon of \"forge-test-pane-iris-{time}\" model line in \"Models\" pane in context panel", () => hoverOver(page, el(session.text("run icon of \"forge-test-pane-iris-{time}\" model line in \"Models\" pane in context panel"))));
      await session.step(67, "Then tooltip should contain text \"Run prediction\"", () => shouldContainText(page, el("tooltip"), "Run prediction"));
      await session.step(68, "When user hovers over \"Train\" button in \"Models\" pane in context panel", () => hoverOver(page, el("\"Train\" button in \"Models\" pane in context panel")));
      await session.step(69, "Then tooltip should contain text \"Train a new model on this table.\"", () => shouldContainText(page, el("tooltip"), "Train a new model on this table."));
      await session.step(70, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(71, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A line's name shows the model's tooltip and the row's menu (6.1)", async () => {
      await session.step(74, "When user hovers over name of \"forge-test-pane-iris-{time}\" model line in \"Models\" pane in context panel", () => hoverOver(page, el(session.text("name of \"forge-test-pane-iris-{time}\" model line in \"Models\" pane in context panel"))));
      await session.step(75, "Then tooltip should contain text \"forge-test-pane-iris-{time}\"", () => shouldContainText(page, el("tooltip"), session.text("forge-test-pane-iris-{time}")));
      await session.step(76, "And tooltip should contain text \"Predicts Species with XGBoost from Sepal.Length, Sepal.Width, Petal.Length\"", () => shouldContainText(page, el("tooltip"), "Predicts Species with XGBoost from Sepal.Length, Sepal.Width, Petal.Length"));
      await session.step(77, "And tooltip should contain text \"by admin\"", () => shouldContainText(page, el("tooltip"), "by admin"));
      await session.step(78, "When user right-clicks on name of \"forge-test-pane-iris-{time}\" model line in \"Models\" pane in context panel", () => rightClickOn(page, el(session.text("name of \"forge-test-pane-iris-{time}\" model line in \"Models\" pane in context panel"))));
      await session.step(79, "Then the open menu should list \"Open\"", () => menuLists(page, "Open"));
      await session.step(80, "And the open menu should list \"Share...\"", () => menuLists(page, "Share..."));
      await session.step(81, "And the open menu should list \"History\"", () => menuLists(page, "History"));
      await session.step(82, "And the open menu should list \"Copy link\"", () => menuLists(page, "Copy link"));
      await session.step(83, "And the open menu should list \"Apply...\"", () => menuLists(page, "Apply..."));
      await session.step(84, "And the open menu should list \"Download\"", () => menuLists(page, "Download"));
      await session.step(85, "When user presses Escape", () => pressKey(page, "Escape"));
      await session.step(86, "Then context menu should be absent", () => shouldBe(page, el("context menu"), "absent"));
      await session.step(87, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(88, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The name opens the model in the context panel (6.1)", async () => {
      await session.step(91, "When user clicks on name of \"forge-test-pane-iris-{time}\" model line in \"Models\" pane in context panel", () => clickOn(page, el(session.text("name of \"forge-test-pane-iris-{time}\" model line in \"Models\" pane in context panel"))));
      await session.step(92, "Then the context panel should show the Forge model \"forge-test-pane-iris-{time}\"", () => panelShowsModel(page, session.text("forge-test-pane-iris-{time}")));
      await session.step(93, "And \"Details\" pane in context panel should be visible", () => shouldBe(page, el("\"Details\" pane in context panel"), "visible"));
      await session.step(94, "Given the table \"forge-test-iris-{time}\" is the current object", () => tableIsCurrentObject(page, session.text("forge-test-iris-{time}")));
      await session.step(95, "Then \"Models\" pane in context panel should be visible", () => shouldBe(page, el("\"Models\" pane in context panel"), "visible"));
      await session.step(96, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(97, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The run icon applies the model to the table (6.1)", async () => {
      await session.step(100, "Given user counts the task bar entries", () => countTaskBarEntries(page));
      await session.step(101, "When user expands \"Models\" pane in context panel", () => expand(page, el("\"Models\" pane in context panel")));
      await session.step(102, "And user clicks on run icon of \"forge-test-pane-iris-{time}\" model line in \"Models\" pane in context panel", () => clickOn(page, el(session.text("run icon of \"forge-test-pane-iris-{time}\" model line in \"Models\" pane in context panel"))));
      await session.step(103, "Then there should be 1 visible \"Apply predictive model\" dialog", () => visibleCount(page, 1, el("\"Apply predictive model\" dialog")));
      await session.step(104, "And Table input in \"Apply predictive model\" dialog should have value \"forge-test-iris-{time}\"", () => shouldHaveValue(page, el("Table input in \"Apply predictive model\" dialog"), session.text("forge-test-iris-{time}")));
      await session.step(105, "And Model input in \"Apply predictive model\" dialog should have value \"forge-test-pane-iris-{time}\"", () => shouldHaveValue(page, el("Model input in \"Apply predictive model\" dialog"), session.text("forge-test-pane-iris-{time}")));
      await session.step(106, "And summary of \"Columns\" group should have the text \"4 of 4 matched\"", () => shouldHaveText(page, el("summary of \"Columns\" group"), "4 of 4 matched"));
      await session.step(107, "When user clicks on OK button in \"Apply predictive model\" dialog", () => clickOn(page, el("OK button in \"Apply predictive model\" dialog")));
      await session.step(108, "Then the \"Apply predictive model\" dialog should close", () => dialogCloses(page, "Apply predictive model"));
      await session.step(109, "And the task bar entry that showed \"Predicting Species\" should have ended", () => taskBarEntryEnded(page, "Predicting Species"));
      await session.step(110, "And the table should have a column \"Species (predicted)\"", () => hasColumn(page, "Species (predicted)"));
      await session.step(111, "And an info balloon containing 'Added the column \"Species (predicted)\" to forge-test-iris-{time}.' should have been shown", () => infoBalloonText(page, session.text("Added the column \"Species (predicted)\" to forge-test-iris-{time}.")));
      await session.step(112, "And the model \"forge-test-pane-iris-{time}\" should have 1 application on the server", () => applicationsCount(page, session.text("forge-test-pane-iris-{time}"), 1));
      await session.step(113, "And the newest application of the model \"forge-test-pane-iris-{time}\" should have:", () => newestApplicationShouldHave(page, session.text("forge-test-pane-iris-{time}"), [["source","ui"],["status","completed"],["column_name","Species (predicted)"]]), [["source","ui"],["status","completed"],["column_name","Species (predicted)"]]);
      await session.step(117, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(118, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Each table lists only the models that fit it; a table no model fits says so (6.1)", async () => {
      await session.step(121, "When user switches to the \"forge-test-wine-{time}\" table view", () => switchTableView(page, session.text("forge-test-wine-{time}")));
      await session.step(122, "Given the table \"forge-test-wine-{time}\" is the current object", () => tableIsCurrentObject(page, session.text("forge-test-wine-{time}")));
      await session.step(123, "When user expands \"Models\" pane in context panel", () => expand(page, el("\"Models\" pane in context panel")));
      await session.step(124, "Then the model lines of \"Models\" pane in context panel should list exactly \"forge-test-pane-quality-{time}\" among those ending in \"-{time}\"", () => modelLinesList(page, el("\"Models\" pane in context panel"), session.text("forge-test-pane-quality-{time}"), session.text("-{time}")));
      await session.step(125, "When user switches to the \"forge-test-demog-{time}\" table view", () => switchTableView(page, session.text("forge-test-demog-{time}")));
      await session.step(126, "Given the table \"forge-test-demog-{time}\" is the current object", () => tableIsCurrentObject(page, session.text("forge-test-demog-{time}")));
      await session.step(127, "When user expands \"Models\" pane in context panel", () => expand(page, el("\"Models\" pane in context panel")));
      await session.step(128, "Then the model lines of \"Models\" pane in context panel should list exactly \"forge-test-pane-demog-{time}\" among those ending in \"-{time}\"", () => modelLinesList(page, el("\"Models\" pane in context panel"), session.text("forge-test-pane-demog-{time}"), session.text("-{time}")));
      await session.step(129, "Given user opens the demo file \"cars.csv\" as \"forge-test-cars-{time}\"", () => openDemoFile(page, "cars.csv", session.text("forge-test-cars-{time}")));
      await session.step(130, "And the table \"forge-test-cars-{time}\" is the current object", () => tableIsCurrentObject(page, session.text("forge-test-cars-{time}")));
      await session.step(131, "When user expands \"Models\" pane in context panel", () => expand(page, el("\"Models\" pane in context panel")));
      await session.step(132, "Then the model lines of \"Models\" pane in context panel should list exactly \"forge-test-pane-demog-{time}\" among those ending in \"-{time}\"", () => modelLinesList(page, el("\"Models\" pane in context panel"), session.text("forge-test-pane-demog-{time}"), session.text("-{time}")));
      await session.step(133, "Given user opens the demo file \"country-languages.csv\" as \"forge-test-langs-{time}\"", () => openDemoFile(page, "country-languages.csv", session.text("forge-test-langs-{time}")));
      await session.step(134, "And the table \"forge-test-langs-{time}\" is the current object", () => tableIsCurrentObject(page, session.text("forge-test-langs-{time}")));
      await session.step(135, "When user expands \"Models\" pane in context panel", () => expand(page, el("\"Models\" pane in context panel")));
      await session.step(136, "Then \"Models\" pane in context panel should contain text \"No model fits this table.\"", () => shouldContainText(page, el("\"Models\" pane in context panel"), "No model fits this table."));
      await session.step(137, "And the model lines of \"Models\" pane in context panel should list exactly \"\" among those ending in \"-{time}\"", () => modelLinesList(page, el("\"Models\" pane in context panel"), "", session.text("-{time}")));
      await session.step(138, "And \"Train\" button in \"Models\" pane in context panel should be visible", () => shouldBe(page, el("\"Train\" button in \"Models\" pane in context panel"), "visible"));
      await session.step(139, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(140, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Train in the pane opens the Train view on the pane's table, not the current view's (6.1)", async () => {
      await session.step(143, "When user switches to the \"forge-test-iris-{time}\" table view", () => switchTableView(page, session.text("forge-test-iris-{time}")));
      await session.step(144, "Given the table \"forge-test-demog-{time}\" is the current object", () => tableIsCurrentObject(page, session.text("forge-test-demog-{time}")));
      await session.step(145, "And user remembers the shown training", () => rememberShownTraining(page));
      await session.step(146, "When user expands \"Models\" pane in context panel", () => expand(page, el("\"Models\" pane in context panel")));
      await session.step(147, "And user clicks on \"Train\" button in \"Models\" pane in context panel", () => clickOn(page, el("\"Train\" button in \"Models\" pane in context panel")));
      await session.step(148, "Then the \"Predictive model\" view should be current", () => viewIsCurrent(page, "Predictive model"));
      await session.step(149, "And Table input should have value \"forge-test-demog-{time}\"", () => shouldHaveValue(page, el("Table input"), session.text("forge-test-demog-{time}")));
      await session.step(150, "And a new training's result should be shown", () => newTrainingShown(page));
      await session.step(151, "And the shown training should be the newest training run of the table \"forge-test-demog-{time}\", with:", () => shownIsNewestRun(page, session.text("forge-test-demog-{time}"), [["status","completed"],["engine_name","XGBoost"],["target_name","SEVERITY"],["source","ui"]]), [["status","completed"],["engine_name","XGBoost"],["target_name","SEVERITY"],["source","ui"]]);
      await session.step(156, "When user closes the current view", () => closeCurrentView(page));
      await session.step(157, "Then no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(158, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
