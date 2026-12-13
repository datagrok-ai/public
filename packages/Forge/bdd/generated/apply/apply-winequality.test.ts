/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/apply/apply-winequality.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../bindings/elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {namedTableNoColumnMatching} from '../../bindings/apply.js';
import {catalogDefaults, scrollGridToColumn} from '../../bindings/catalog.js';
import {noModelsNamed, noRunsOf, startsWithNewestApplication} from '../../bindings/server.js';
import {cancelTaskBarEntry, countTaskBarEntries, noBalloonAtAll, openDemoFile, panelShowsModel, taskBarEntryCount, taskBarEntryEnded, taskBarEntryNotShowedText, taskBarEntryShowedText, trainThroughApiWith} from '../../bindings/train.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, enterInto, expand, shouldBe, shouldContainText, shouldHaveText, shouldHaveValue, visibleCount} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnComplete, columnType} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {newColumnNamed, pickFromTopMenu} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {call} from '@datagrok-libraries/bdd/bindings/platform/functions';
import {contextPanelOpen, dialogCloses, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {infoBalloonText, noBalloons, noErrors, readingReads, warningBalloonText} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Applying the quality regressor to winequality, and cancelling an application", () => {
  const session = feature(test, "features/apply/apply-winequality.feature", import.meta.url);
  test("Applying the quality regressor to winequality, and cancelling an application", {tag: ["@journey", "@serial"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 2, page);
    await session.step(20, "Given user is logged in", () => loggedIn(page));
    await session.step(21, "And no Forge models named \"forge-test-apply-quality-{time}\" are on the server", () => noModelsNamed(page, session.text("forge-test-apply-quality-{time}")));
    await session.step(22, "And no Forge training runs of the table \"forge-test-wine-{time}\" are on the server", () => noRunsOf(page, session.text("forge-test-wine-{time}")));
    await session.step(23, "And user opens the demo file \"winequality.csv\" as \"forge-test-wine-{time}\"", () => openDemoFile(page, "winequality.csv", session.text("forge-test-wine-{time}")));
    await session.step(24, "And a Forge model \"forge-test-apply-quality-{time}\" is trained on the current table through the API with:", () => trainThroughApiWith(page, session.text("forge-test-apply-quality-{time}"), [["target","quality"],["method","XGBoost"]]), [["target","quality"],["method","XGBoost"]]);
    await session.step(27, "Then no balloon of any colour should have been shown", () => noBalloonAtAll(page));
    await session.step(28, "And no errors should have been logged", () => noErrors(page));
    await run.scenario("The quality model is preset and matches every column; its predictions are decimal numbers (3.2)", async () => {
      await session.step(31, "Given user counts the task bar entries", () => countTaskBarEntries(page));
      await session.step(32, "When user picks \"ML > Models > Apply Model...\" from the top menu", () => pickFromTopMenu(page, "ML > Models > Apply Model..."));
      await session.step(33, "Then there should be 1 visible \"Apply predictive model\" dialog", () => visibleCount(page, 1, el("\"Apply predictive model\" dialog")));
      await session.step(34, "And Table input in \"Apply predictive model\" dialog should have value \"forge-test-wine-{time}\"", () => shouldHaveValue(page, el("Table input in \"Apply predictive model\" dialog"), session.text("forge-test-wine-{time}")));
      await session.step(35, "And Model input in \"Apply predictive model\" dialog should have value \"forge-test-apply-quality-{time}\"", () => shouldHaveValue(page, el("Model input in \"Apply predictive model\" dialog"), session.text("forge-test-apply-quality-{time}")));
      await session.step(36, "And summary of \"Columns\" group should have the text \"11 of 11 matched\"", () => shouldHaveText(page, el("summary of \"Columns\" group"), "11 of 11 matched"));
      await session.step(37, "And summary of \"Columns\" group should be valid", () => shouldBe(page, el("summary of \"Columns\" group"), "valid"));
      await session.step(38, "And \"Columns\" group should be collapsed", () => shouldBe(page, el("\"Columns\" group"), "collapsed"));
      await session.step(39, "And \"Missing values\" input in \"Apply predictive model\" dialog should be hidden", () => shouldBe(page, el("\"Missing values\" input in \"Apply predictive model\" dialog"), "hidden"));
      await session.step(40, "And \"More options\" group should be collapsed", () => shouldBe(page, el("\"More options\" group"), "collapsed"));
      await session.step(41, "And OK button in \"Apply predictive model\" dialog should be enabled", () => shouldBe(page, el("OK button in \"Apply predictive model\" dialog"), "enabled"));
      await session.step(42, "When user expands \"Columns\" group", () => expand(page, el("\"Columns\" group")));
      await session.step(43, "Then editor of \"fixed.acidity\" input in \"Apply predictive model\" dialog should have text \"fixed.acidity\"", () => shouldHaveText(page, el("editor of \"fixed.acidity\" input in \"Apply predictive model\" dialog"), "fixed.acidity"));
      await session.step(44, "And editor of \"alcohol\" input in \"Apply predictive model\" dialog should have text \"alcohol\"", () => shouldHaveText(page, el("editor of \"alcohol\" input in \"Apply predictive model\" dialog"), "alcohol"));
      await session.step(45, "When user expands \"More options\" group", () => expand(page, el("\"More options\" group")));
      await session.step(46, "Then \"Batch size\" input in \"Apply predictive model\" dialog should have value \"10000\"", () => shouldHaveValue(page, el("\"Batch size\" input in \"Apply predictive model\" dialog"), "10000"));
      await session.step(47, "When user clicks on OK button in \"Apply predictive model\" dialog", () => clickOn(page, el("OK button in \"Apply predictive model\" dialog")));
      await session.step(48, "Then the \"Apply predictive model\" dialog should close", () => dialogCloses(page, "Apply predictive model"));
      await session.step(49, "And the task bar entry that showed \"Predicting quality\" should have ended", () => taskBarEntryEnded(page, "Predicting quality"));
      await session.step(50, "And the task bar should have shown 1 entry \"Predicting quality\"", () => taskBarEntryCount(page, 1, "Predicting quality"));
      await session.step(51, "And a new column \"quality (predicted)\" should have been added", () => newColumnNamed(page, "quality (predicted)"));
      await session.step(52, "And \"quality (predicted)\" column should have no missing values", () => columnComplete(page, "quality (predicted)"));
      await session.step(53, "And an info balloon containing 'Added the column \"quality (predicted)\" to forge-test-wine-{time}.' should have been shown", () => infoBalloonText(page, session.text("Added the column \"quality (predicted)\" to forge-test-wine-{time}.")));
      await session.step(54, "And \"quality (predicted)\" column should have type \"double\"", () => columnType(page, "quality (predicted)", "double"));
      await session.step(55, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(56, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A cancelled application adds no column; the model's Activity and Last run show it (3.6, 4.4)", async () => {
      await session.step(59, "Given user counts the task bar entries", () => countTaskBarEntries(page));
      await session.step(60, "When user picks \"ML > Models > Apply Model...\" from the top menu", () => pickFromTopMenu(page, "ML > Models > Apply Model..."));
      await session.step(61, "Then there should be 1 visible \"Apply predictive model\" dialog", () => visibleCount(page, 1, el("\"Apply predictive model\" dialog")));
      await session.step(62, "And Model input in \"Apply predictive model\" dialog should have value \"forge-test-apply-quality-{time}\"", () => shouldHaveValue(page, el("Model input in \"Apply predictive model\" dialog"), session.text("forge-test-apply-quality-{time}")));
      await session.step(63, "When user expands \"More options\" group", () => expand(page, el("\"More options\" group")));
      await session.step(64, "And user enters \"1\" into \"Batch size\" input in \"Apply predictive model\" dialog", () => enterInto(page, "1", el("\"Batch size\" input in \"Apply predictive model\" dialog")));
      await session.step(65, "And user clicks on OK button in \"Apply predictive model\" dialog", () => clickOn(page, el("OK button in \"Apply predictive model\" dialog")));
      await session.step(66, "Then the \"Apply predictive model\" dialog should close", () => dialogCloses(page, "Apply predictive model"));
      await session.step(67, "When user cancels the \"Predicting quality\" task bar entry", () => cancelTaskBarEntry(page, "Predicting quality"));
      await session.step(68, "Then a warning balloon containing \"Application was cancelled.\" should have been shown", () => warningBalloonText(page, "Application was cancelled."));
      await session.step(69, "And the task bar entry that showed \"Predicting quality\" should have ended", () => taskBarEntryEnded(page, "Predicting quality"));
      await session.step(70, "And the task bar should have shown 1 entry \"Predicting quality\"", () => taskBarEntryCount(page, 1, "Predicting quality"));
      await session.step(71, "And the task bar entry that showed \"Predicting quality\" should have shown \"Rows 1-1 of 6497\"", () => taskBarEntryShowedText(page, "Predicting quality", "Rows 1-1 of 6497"));
      await session.step(72, "And the task bar entry that showed \"Predicting quality\" should not have shown \"Rows 6497-6497 of 6497\"", () => taskBarEntryNotShowedText(page, "Predicting quality", "Rows 6497-6497 of 6497"));
      await session.step(73, "And the table \"forge-test-wine-{time}\" should have no column matching \"^quality \\(predicted \\d+\\)$\"", () => namedTableNoColumnMatching(page, session.text("forge-test-wine-{time}"), "^quality \\(predicted \\d+\\)$"));
      await session.step(74, "Given the Models view starts with cards sorted by Created, newest first", () => catalogDefaults(page));
      await session.step(75, "When user calls \"Forge:forgeModels\" function", () => call(page, "Forge:forgeModels"));
      await session.step(76, "Then the \"Models\" view should be current", () => viewIsCurrent(page, "Models"));
      await session.step(77, "Given the context panel is open", () => contextPanelOpen(page));
      await session.step(78, "When user clicks on \"forge-test-apply-quality-{time}\" catalog card", () => clickOn(page, el(session.text("\"forge-test-apply-quality-{time}\" catalog card"))));
      await session.step(79, "Then the context panel should show the Forge model \"forge-test-apply-quality-{time}\"", () => panelShowsModel(page, session.text("forge-test-apply-quality-{time}")));
      await session.step(80, "And value of \"Applications\" detail in context panel should have the text \"2\"", () => shouldHaveText(page, el("value of \"Applications\" detail in context panel"), "2"));
      await session.step(81, "And value of \"Last run\" detail in context panel should contain text \"(cancelled)\"", () => shouldContainText(page, el("value of \"Last run\" detail in context panel"), "(cancelled)"));
      await session.step(82, "And value of \"Last run\" detail in context panel should start with the time of the newest application of the model \"forge-test-apply-quality-{time}\"", () => startsWithNewestApplication(page, el("value of \"Last run\" detail in context panel"), session.text("forge-test-apply-quality-{time}")));
      await session.step(83, "When user expands \"Activity\" pane in context panel", () => expand(page, el("\"Activity\" pane in context panel")));
      await session.step(84, "Then \"Activity\" pane in context panel should contain text \"2 applications\"", () => shouldContainText(page, el("\"Activity\" pane in context panel"), "2 applications"));
      await session.step(85, "When user scrolls grid viewer in \"Activity\" pane in context panel to the \"Prediction column\" column", () => scrollGridToColumn(page, el("grid viewer in \"Activity\" pane in context panel"), "Prediction column"));
      await session.step(86, "Then the \"text of cell 1 of Prediction column\" reading of grid viewer in \"Activity\" pane in context panel should be \"\"", () => readingReads(page, "text of cell 1 of Prediction column", el("grid viewer in \"Activity\" pane in context panel"), ""));
      await session.step(87, "And the \"text of cell 2 of Prediction column\" reading of grid viewer in \"Activity\" pane in context panel should be \"quality (predicted)\"", () => readingReads(page, "text of cell 2 of Prediction column", el("grid viewer in \"Activity\" pane in context panel"), "quality (predicted)"));
      await session.step(88, "When user scrolls grid viewer in \"Activity\" pane in context panel to the \"Status\" column", () => scrollGridToColumn(page, el("grid viewer in \"Activity\" pane in context panel"), "Status"));
      await session.step(89, "Then the \"text of cell 1 of Status\" reading of grid viewer in \"Activity\" pane in context panel should be \"cancelled\"", () => readingReads(page, "text of cell 1 of Status", el("grid viewer in \"Activity\" pane in context panel"), "cancelled"));
      await session.step(90, "And the \"text of cell 2 of Status\" reading of grid viewer in \"Activity\" pane in context panel should be \"completed\"", () => readingReads(page, "text of cell 2 of Status", el("grid viewer in \"Activity\" pane in context panel"), "completed"));
      await session.step(91, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(92, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
