/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/projects/projects-augment.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [views.projects, file.menu.save.tables-as-project]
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
import {check, clickOn, collapse, doubleClickOn, dragTo, enterInto, hoverOver, isExpanded, shouldBe, shouldContainText, shouldNotContainText, textAreaContains, uncheck} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnCount} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {rowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {taskBarFinished, watchTaskBar} from '@datagrok-libraries/bdd/bindings/platform/events';
import {browsePanelOpen, contextPanelOpen, contextPanelShows, dialogCloses, doubleClickOpensProject, noProjectOnServer, saveDialogDataSync, savedWithDataSync, simpleModeOff, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {tableViewOpened} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {infoBalloonText, noBalloons, noErrors, pickFromContextMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("A project saved with a table left out, then augmented by dropping the table onto it", () => {
  const session = feature(test, "features/projects/projects-augment.feature", import.meta.url);
  test("A project saved with a table left out, then augmented by dropping the table onto it", {tag: ["@journey", "@realizes:views.projects", "@realizes:file.menu.save.tables-as-project"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 6, page);
    await session.step(20, "Given user is logged in", () => loggedIn(page));
    await session.step(21, "And the context panel is open", () => contextPanelOpen(page));
    await session.step(22, "And simple mode is off", () => simpleModeOff(page));
    await session.step(23, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(24, "And no project named \"BDDAugment{time}\" is on the server", () => noProjectOnServer(page, session.text("BDDAugment{time}")));
    await run.scenario("The Include checkbox of the Save dialog leaves iris out", async () => {
      await session.step(27, "Given Files tree node inside browse tree is expanded", () => isExpanded(page, el("Files tree node inside browse tree")));
      await session.step(28, "And Files---Demo tree node inside browse tree is expanded", () => isExpanded(page, el("Files---Demo tree node inside browse tree")));
      await session.step(29, "When user double-clicks Files---Demo---cars.csv tree node inside browse tree", () => doubleClickOn(page, el("Files---Demo---cars.csv tree node inside browse tree")));
      await session.step(30, "Then the \"cars\" view should be current", () => viewIsCurrent(page, "cars"));
      await session.step(31, "When user clicks on browse tab", () => clickOn(page, el("browse tab")));
      await session.step(32, "And user double-clicks Files---Demo---iris.csv tree node inside browse tree", () => doubleClickOn(page, el("Files---Demo---iris.csv tree node inside browse tree")));
      await session.step(33, "Then the \"iris\" view should be current", () => viewIsCurrent(page, "iris"));
      await session.step(34, "When user clicks on Save ribbon item", () => clickOn(page, el("Save ribbon item")));
      await session.step(35, "Then \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Save project\" dialog"), "visible"));
      await session.step(36, "And \"cars\" project table in \"Save project\" dialog should be visible", () => shouldBe(page, el("\"cars\" project table in \"Save project\" dialog"), "visible"));
      await session.step(37, "And \"iris\" project table in \"Save project\" dialog should be visible", () => shouldBe(page, el("\"iris\" project table in \"Save project\" dialog"), "visible"));
      await session.step(38, "And \"Include cars\" checkbox in \"Save project\" dialog should be checked", () => shouldBe(page, el("\"Include cars\" checkbox in \"Save project\" dialog"), "checked"));
      await session.step(39, "And \"Include iris\" checkbox in \"Save project\" dialog should be checked", () => shouldBe(page, el("\"Include iris\" checkbox in \"Save project\" dialog"), "checked"));
      await session.step(40, "When user hovers over \"Include iris\" checkbox in \"Save project\" dialog", () => hoverOver(page, el("\"Include iris\" checkbox in \"Save project\" dialog")));
      await session.step(41, "Then tooltip should contain text \"Include table to the project.\"", () => shouldContainText(page, el("tooltip"), "Include table to the project."));
      await session.step(42, "When user unchecks \"Include iris\" checkbox in \"Save project\" dialog", () => uncheck(page, el("\"Include iris\" checkbox in \"Save project\" dialog")));
      await session.step(43, "Then \"Include iris\" checkbox in \"Save project\" dialog should be unchecked", () => shouldBe(page, el("\"Include iris\" checkbox in \"Save project\" dialog"), "unchecked"));
    });
    await run.scenario("The checkbox brings iris back, unchecked again it leaves iris out, and the project is saved", async () => {
      await session.step(46, "When user checks \"Include iris\" checkbox in \"Save project\" dialog", () => check(page, el("\"Include iris\" checkbox in \"Save project\" dialog")));
      await session.step(47, "Then \"Include iris\" checkbox in \"Save project\" dialog should be checked", () => shouldBe(page, el("\"Include iris\" checkbox in \"Save project\" dialog"), "checked"));
      await session.step(48, "When user unchecks \"Include iris\" checkbox in \"Save project\" dialog", () => uncheck(page, el("\"Include iris\" checkbox in \"Save project\" dialog")));
      await session.step(49, "Then \"Include iris\" checkbox in \"Save project\" dialog should be unchecked", () => shouldBe(page, el("\"Include iris\" checkbox in \"Save project\" dialog"), "unchecked"));
      await session.step(50, "When user enters \"BDDAugment{time}\" into Name text input in \"Save project\" dialog", () => enterInto(page, session.text("BDDAugment{time}"), el("Name text input in \"Save project\" dialog")));
      await session.step(51, "Then \"Creation script\" button in \"cars\" project table in \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Creation script\" button in \"cars\" project table in \"Save project\" dialog"), "visible"));
      await session.step(52, "And Data sync switch in \"cars\" project table in \"Save project\" dialog should be checked", () => shouldBe(page, el("Data sync switch in \"cars\" project table in \"Save project\" dialog"), "checked"));
      await session.step(53, "When user clicks on OK button in \"Save project\" dialog", () => clickOn(page, el("OK button in \"Save project\" dialog")));
      await session.step(54, "Then the \"Save project\" dialog should close", () => dialogCloses(page, "Save project"));
      await session.step(55, "And an info balloon containing 'Project \"BDDAugment{time}\" uploaded' should have been shown", () => infoBalloonText(page, session.text("Project \"BDDAugment{time}\" uploaded")));
      await session.step(56, "And \"Share BDDAugment{time}\" dialog should be visible", () => shouldBe(page, el(session.text("\"Share BDDAugment{time}\" dialog")), "visible"));
      await session.step(57, "When user clicks on CANCEL button in \"Share BDDAugment{time}\" dialog", () => clickOn(page, el(session.text("CANCEL button in \"Share BDDAugment{time}\" dialog"))));
      await session.step(58, "Then the \"Share BDDAugment{time}\" dialog should close", () => dialogCloses(page, session.text("Share BDDAugment{time}")));
      await session.step(59, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The project holds cars only", async () => {
      await session.step(62, "When user picks \"Close All\" from the context menu of browse tab", () => pickFromContextMenu(page, "Close All", el("browse tab")));
      await session.step(63, "Then the \"Home\" view should be current", () => viewIsCurrent(page, "Home"));
      await session.step(64, "Given the browse panel is open", () => browsePanelOpen(page));
      await session.step(65, "When user clicks on Dashboards tree node inside browse tree", () => clickOn(page, el("Dashboards tree node inside browse tree")));
      await session.step(66, "And user enters \"BDDAugment{time}\" into gallery search", () => enterInto(page, session.text("BDDAugment{time}"), el("gallery search")));
      await session.step(67, "And user clicks on \"Refresh\" icon inside gallery toolbar", () => clickOn(page, el("\"Refresh\" icon inside gallery toolbar")));
      await session.step(68, "And user clicks on BDDAugment{time} gallery card", () => clickOn(page, el(session.text("BDDAugment{time} gallery card"))));
      await session.step(69, "Then the context panel should show \"BDDAugment{time}\"", () => contextPanelShows(page, session.text("BDDAugment{time}")));
      await session.step(70, "Given Content pane in context panel is expanded", () => isExpanded(page, el("Content pane in context panel")));
      await session.step(71, "Then Content pane in context panel should contain text \"cars\"", () => shouldContainText(page, el("Content pane in context panel"), "cars"));
      await session.step(72, "And Content pane in context panel should not contain text \"iris\"", () => shouldNotContainText(page, el("Content pane in context panel"), "iris"));
      await session.step(73, "Given user watches the task bar", () => watchTaskBar(page));
      await session.step(74, "When user double-clicks on BDDAugment{time} gallery card and the project opens", () => doubleClickOpensProject(page, el(session.text("BDDAugment{time} gallery card"))));
      await session.step(75, "Then the task bar should have finished \"Opening project\"", () => taskBarFinished(page, "Opening project"));
      await session.step(76, "And the \"cars\" view should be current", () => viewIsCurrent(page, "cars"));
      await session.step(77, "And the table should have 30 rows", () => rowCount(page, 30));
      await session.step(78, "And iris view should be absent", () => shouldBe(page, el("iris view"), "absent"));
    });
    await run.scenario("iris dragged onto the project's node in the Dashboards panel moves into the project", async () => {
      await session.step(81, "Given the browse panel is open", () => browsePanelOpen(page));
      await session.step(82, "And Files tree node inside browse tree is expanded", () => isExpanded(page, el("Files tree node inside browse tree")));
      await session.step(83, "And Files---Demo tree node inside browse tree is expanded", () => isExpanded(page, el("Files---Demo tree node inside browse tree")));
      await session.step(84, "When user double-clicks Files---Demo---iris.csv tree node inside browse tree", () => doubleClickOn(page, el("Files---Demo---iris.csv tree node inside browse tree")));
      await session.step(85, "Then the \"iris\" view should be current", () => viewIsCurrent(page, "iris"));
      await session.step(86, "When user clicks on Dashboards tab", () => clickOn(page, el("Dashboards tab")));
      await session.step(87, "Then \"New Dashboard > iris\" tree node inside browse tree should be visible", () => shouldBe(page, el("\"New Dashboard > iris\" tree node inside browse tree"), "visible"));
      await session.step(88, "Given BDDAugment{time} tree node inside browse tree is expanded", () => isExpanded(page, el(session.text("BDDAugment{time} tree node inside browse tree"))));
      await session.step(89, "Then \"BDDAugment{time} > cars\" tree node inside browse tree should be visible", () => shouldBe(page, el(session.text("\"BDDAugment{time} > cars\" tree node inside browse tree")), "visible"));
      await session.step(90, "When user collapses BDDAugment{time} tree node inside browse tree", () => collapse(page, el(session.text("BDDAugment{time} tree node inside browse tree"))));
      await session.step(91, "And user drags \"New Dashboard > iris\" tree node inside browse tree to BDDAugment{time} tree node inside browse tree", () => dragTo(page, el("\"New Dashboard > iris\" tree node inside browse tree"), el(session.text("BDDAugment{time} tree node inside browse tree"))));
      await session.step(92, "Then Move entity dialog should be visible", () => shouldBe(page, el("Move entity dialog"), "visible"));
      await session.step(93, "And Move entity dialog should contain text \"BDDAugment{time} project\"", () => shouldContainText(page, el("Move entity dialog"), session.text("BDDAugment{time} project")));
      await session.step(94, "And Move entity dialog should contain text \"iris\"", () => shouldContainText(page, el("Move entity dialog"), "iris"));
      await session.step(95, "When user clicks on YES button in Move entity dialog", () => clickOn(page, el("YES button in Move entity dialog")));
      await session.step(96, "Then Move entity dialog should be hidden", () => shouldBe(page, el("Move entity dialog"), "hidden"));
      await session.step(97, "Given BDDAugment{time} tree node inside browse tree is expanded", () => isExpanded(page, el(session.text("BDDAugment{time} tree node inside browse tree"))));
      await session.step(98, "Then \"BDDAugment{time} > iris\" tree node inside browse tree should be visible", () => shouldBe(page, el(session.text("\"BDDAugment{time} > iris\" tree node inside browse tree")), "visible"));
    });
    await run.scenario("The node's SAVE saves the project with iris, its Data sync switched on", async () => {
      await session.step(101, "When user clicks on Save button in BDDAugment{time} tree node inside browse tree", () => clickOn(page, el(session.text("Save button in BDDAugment{time} tree node inside browse tree"))));
      await session.step(102, "Then \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Save project\" dialog"), "visible"));
      await session.step(103, "And \"iris\" project table in \"Save project\" dialog should be visible", () => shouldBe(page, el("\"iris\" project table in \"Save project\" dialog"), "visible"));
      await session.step(104, "And \"cars\" project table in \"Save project\" dialog should be visible", () => shouldBe(page, el("\"cars\" project table in \"Save project\" dialog"), "visible"));
      await session.step(105, "And \"Creation script\" button in \"cars\" project table in \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Creation script\" button in \"cars\" project table in \"Save project\" dialog"), "visible"));
      await session.step(106, "And Data sync switch in \"cars\" project table in \"Save project\" dialog should be checked", () => shouldBe(page, el("Data sync switch in \"cars\" project table in \"Save project\" dialog"), "checked"));
      await session.step(107, "And Data sync switch in \"iris\" project table in \"Save project\" dialog should be unchecked", () => shouldBe(page, el("Data sync switch in \"iris\" project table in \"Save project\" dialog"), "unchecked"));
      await session.step(108, "When user checks Data sync switch in \"iris\" project table in \"Save project\" dialog", () => check(page, el("Data sync switch in \"iris\" project table in \"Save project\" dialog")));
      await session.step(109, "And user clicks on \"Creation script\" button in \"iris\" project table in \"Save project\" dialog", () => clickOn(page, el("\"Creation script\" button in \"iris\" project table in \"Save project\" dialog")));
      await session.step(110, "Then the text area of \"iris\" project table in \"Save project\" dialog should contain 'OpenFile(\"System:DemoFiles/iris.csv\")'", () => textAreaContains(page, el("\"iris\" project table in \"Save project\" dialog"), "OpenFile(\"System:DemoFiles/iris.csv\")"));
      await session.step(111, "When user clicks on OK button in \"Save project\" dialog", () => clickOn(page, el("OK button in \"Save project\" dialog")));
      await session.step(112, "Then the \"Save project\" dialog should close", () => dialogCloses(page, "Save project"));
      await session.step(113, "And the \"iris\" table of the \"BDDAugment{time}\" project should be saved with data sync", () => savedWithDataSync(page, "iris", session.text("BDDAugment{time}")));
      await session.step(114, "And the \"cars\" table of the \"BDDAugment{time}\" project should be saved with data sync", () => savedWithDataSync(page, "cars", session.text("BDDAugment{time}")));
      await session.step(116, "When user clicks on Dashboards tab", () => clickOn(page, el("Dashboards tab")));
      await session.step(117, "Then \"New Dashboard\" tree node inside browse tree should be hidden", () => shouldBe(page, el("\"New Dashboard\" tree node inside browse tree"), "hidden"));
    });
    await run.scenario("Reopened from Dashboards, the project holds and opens both tables", async () => {
      await session.step(120, "When user picks \"Close All\" from the context menu of browse tab", () => pickFromContextMenu(page, "Close All", el("browse tab")));
      await session.step(121, "Then the \"Home\" view should be current", () => viewIsCurrent(page, "Home"));
      await session.step(122, "Given the browse panel is open", () => browsePanelOpen(page));
      await session.step(123, "When user clicks on Dashboards tree node inside browse tree", () => clickOn(page, el("Dashboards tree node inside browse tree")));
      await session.step(124, "And user enters \"BDDAugment{time}\" into gallery search", () => enterInto(page, session.text("BDDAugment{time}"), el("gallery search")));
      await session.step(125, "And user clicks on \"Refresh\" icon inside gallery toolbar", () => clickOn(page, el("\"Refresh\" icon inside gallery toolbar")));
      await session.step(126, "And user clicks on BDDAugment{time} gallery card", () => clickOn(page, el(session.text("BDDAugment{time} gallery card"))));
      await session.step(127, "Then the context panel should show \"BDDAugment{time}\"", () => contextPanelShows(page, session.text("BDDAugment{time}")));
      await session.step(128, "Given Content pane in context panel is expanded", () => isExpanded(page, el("Content pane in context panel")));
      await session.step(129, "Then Content pane in context panel should contain text \"cars\"", () => shouldContainText(page, el("Content pane in context panel"), "cars"));
      await session.step(130, "And Content pane in context panel should contain text \"iris\"", () => shouldContainText(page, el("Content pane in context panel"), "iris"));
      await session.step(131, "When user double-clicks on BDDAugment{time} gallery card and the project opens", () => doubleClickOpensProject(page, el(session.text("BDDAugment{time} gallery card"))));
      await session.step(132, "Then the \"cars\" table view should open with 30 rows", () => tableViewOpened(page, "cars", 30));
      await session.step(133, "And the \"iris\" table view should open with 150 rows", () => tableViewOpened(page, "iris", 150));
      await session.step(134, "When user clicks on iris view", () => clickOn(page, el("iris view")));
      await session.step(135, "Then the \"iris\" view should be current", () => viewIsCurrent(page, "iris"));
      await session.step(136, "And status bar should contain text \"Rows: 150\"", () => shouldContainText(page, el("status bar"), "Rows: 150"));
      await session.step(137, "And the table should have 5 columns", () => columnCount(page, 5));
      await session.step(138, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(139, "When user clicks on Save ribbon item", () => clickOn(page, el("Save ribbon item")));
      await session.step(140, "Then \"Save project\" dialog should be visible", () => shouldBe(page, el("\"Save project\" dialog"), "visible"));
      await session.step(141, "And the Save project dialog should save the tables \"cars, iris\" with data sync", () => saveDialogDataSync(page, "cars, iris"));
      await session.step(142, "When user clicks on CANCEL button in \"Save project\" dialog", () => clickOn(page, el("CANCEL button in \"Save project\" dialog")));
      await session.step(143, "Then the \"Save project\" dialog should close", () => dialogCloses(page, "Save project"));
    });
    run.finish();
  });
});
