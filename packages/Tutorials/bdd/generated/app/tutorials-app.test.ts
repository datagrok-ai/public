/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/app/tutorials-app.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [apps.tutorials]
--- */
import {test} from '@playwright/test';
import '../../bindings/elements.js';
import '../../bindings/howto-basics.js';
import '../../bindings/howto-compute.js';
import '../../bindings/howto-curves.js';
import '../../bindings/howto-data-2.js';
import '../../bindings/howto-data.js';
import '../../bindings/howto-databases.js';
import '../../bindings/howto-filters.js';
import '../../bindings/howto-ml.js';
import '../../bindings/howto-molecules.js';
import '../../bindings/howto-more-viewers.js';
import '../../bindings/howto-scripting.js';
import '../../bindings/howto-sequences.js';
import '../../bindings/howto-viewers.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {cardDone, cardsShown, closeTutorial, startTutorial, stepCurrent, stepNotDone, tracksShown, tutorialCompleted, tutorialNotCompleted, tutorialProgress, tutorialsClosed, tutorialsOpen} from '../../bindings/steps.js';
import {above} from '@datagrok-libraries/bdd/bindings/common/geometry';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, doubleClickOn, isExpanded, pressKeyIn, shouldBe, shouldContainText, visibleCount} from '@datagrok-libraries/bdd/bindings/common/steps';
import {autostartsCompleted, userSettingsPutBack} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {clickArea, dragSelectionOverArea, dragZoomOverArea, noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {doubleClickEmptySpace, pickInColumnSelector} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("The Tutorials application", () => {
  const session = feature(test, "features/app/tutorials-app.feature", import.meta.url);
  test("Browse > Apps > Tutorials lists every track and tutorial", {tag: ["@tutorials", "@serial", "@realizes:apps.tutorials"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And the package autostarts have completed", () => autostartsCompleted(page));
    await session.step(18, "And the \"tutorials\" user settings are put back at feature end", () => userSettingsPutBack(page, "tutorials"));
    await session.step(19, "And the \"achievement-badges\" user settings are put back at feature end", () => userSettingsPutBack(page, "achievement-badges"));
    await session.step(20, "And the \"recentViewerSettings\" user settings are put back at feature end", () => userSettingsPutBack(page, "recentViewerSettings"));
    await session.step(23, "Given the Tutorials app is closed", () => tutorialsClosed(page));
    await session.step(24, "When user clicks on Apps tree node inside browse tree", () => clickOn(page, el("Apps tree node inside browse tree")));
    await session.step(25, "And user double-clicks on Tutorials gallery card", () => doubleClickOn(page, el("Tutorials gallery card")));
    await session.step(26, "Then Tutorials view should be visible", () => shouldBe(page, el("Tutorials view"), "visible"));
    await session.step(27, "And Tutorials panel should be absent", () => shouldBe(page, el("Tutorials panel"), "absent"));
    await session.step(30, "And the Tutorials view should show the tracks \"Exploratory Data Analysis, Machine Learning, Cheminformatics, Bioinformatics, Data Access, Data transformation, Scientific computing\" and every track another package registers", () => tracksShown(page, "Exploratory Data Analysis, Machine Learning, Cheminformatics, Bioinformatics, Data Access, Data transformation, Scientific computing"));
    await session.step(31, "And the Tutorials view should show 20 built-in tutorial cards and a card for every tutorial another package registers", () => cardsShown(page, 20));
    await session.step(32, "And \"Exploratory data analysis\" tutorial track should be visible", () => shouldBe(page, el("\"Exploratory data analysis\" tutorial track"), "visible"));
    await session.step(33, "And \"Scatter Plot\" tutorial card should be visible", () => shouldBe(page, el("\"Scatter Plot\" tutorial card"), "visible"));
    await session.step(34, "And no errors should have been logged", () => noErrors(page));
  });
  test("A running tutorial shows its current step in a bar", {tag: ["@tutorials", "@serial", "@realizes:apps.tutorials"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And the package autostarts have completed", () => autostartsCompleted(page));
    await session.step(18, "And the \"tutorials\" user settings are put back at feature end", () => userSettingsPutBack(page, "tutorials"));
    await session.step(19, "And the \"achievement-badges\" user settings are put back at feature end", () => userSettingsPutBack(page, "achievement-badges"));
    await session.step(20, "And the \"recentViewerSettings\" user settings are put back at feature end", () => userSettingsPutBack(page, "recentViewerSettings"));
    await session.step(37, "Given the \"Scatter Plot\" tutorial is not completed yet", () => tutorialNotCompleted(page, "Scatter Plot"));
    await session.step(38, "And the Tutorials app is open", () => tutorialsOpen(page));
    await session.step(39, "When user clicks on \"Scatter Plot\" tutorial card", () => clickOn(page, el("\"Scatter Plot\" tutorial card")));
    await session.step(40, "Then tutorial bar should contain text \"Open scatter plot\"", () => shouldContainText(page, el("tutorial bar"), "Open scatter plot"));
    await session.step(41, "And Tutorials panel should be absent", () => shouldBe(page, el("Tutorials panel"), "absent"));
    await session.step(42, "And the tutorial progress should be 1 of 10", () => tutorialProgress(page, 1, 10));
    await session.step(43, "When user clicks on all steps icon", () => clickOn(page, el("all steps icon")));
    await session.step(44, "Then Tutorials panel should be visible", () => shouldBe(page, el("Tutorials panel"), "visible"));
    await session.step(45, "And tutorial bar should be above Tutorials panel", () => above(page, el("tutorial bar"), el("Tutorials panel")));
    await session.step(46, "When user clicks on all steps icon", () => clickOn(page, el("all steps icon")));
    await session.step(47, "Then Tutorials panel should be absent", () => shouldBe(page, el("Tutorials panel"), "absent"));
    await session.step(48, "And the tutorial step \"Open scatter plot\" should be current", () => stepCurrent(page, "Open scatter plot"));
    await session.step(49, "When user closes the tutorial", () => closeTutorial(page));
    await session.step(50, "Then tutorial bar should be absent", () => shouldBe(page, el("tutorial bar"), "absent"));
    await session.step(51, "And Tutorials panel should be absent", () => shouldBe(page, el("Tutorials panel"), "absent"));
    await session.step(52, "And Tutorials view should be visible", () => shouldBe(page, el("Tutorials view"), "visible"));
    await session.step(53, "And no errors should have been logged", () => noErrors(page));
  });
  test("A finished tutorial offers the next one of its track, which starts", {tag: ["@tutorials", "@serial", "@realizes:apps.tutorials"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And the package autostarts have completed", () => autostartsCompleted(page));
    await session.step(18, "And the \"tutorials\" user settings are put back at feature end", () => userSettingsPutBack(page, "tutorials"));
    await session.step(19, "And the \"achievement-badges\" user settings are put back at feature end", () => userSettingsPutBack(page, "achievement-badges"));
    await session.step(20, "And the \"recentViewerSettings\" user settings are put back at feature end", () => userSettingsPutBack(page, "recentViewerSettings"));
    await session.step(56, "Given the \"Scatter Plot\" tutorial is not completed yet", () => tutorialNotCompleted(page, "Scatter Plot"));
    await session.step(57, "And the \"Embedded Viewers\" tutorial is not completed yet", () => tutorialNotCompleted(page, "Embedded Viewers"));
    await session.step(58, "And the Tutorials app is open", () => tutorialsOpen(page));
    await session.step(59, "When user starts the \"Scatter Plot\" tutorial", () => startTutorial(page, "Scatter Plot"));
    await session.step(60, "And user clicks on scatter-plot icon in toolbox", () => clickOn(page, el("scatter-plot icon in toolbox")));
    await session.step(61, "And user picks \"HEIGHT\" in the \"x\" column selector of scatter plot viewer", () => pickInColumnSelector(page, "HEIGHT", "x", el("scatter plot viewer")));
    await session.step(62, "And user picks \"WEIGHT\" in the \"y\" column selector of scatter plot viewer", () => pickInColumnSelector(page, "WEIGHT", "y", el("scatter plot viewer")));
    await session.step(63, "And user picks \"AGE\" in the \"size\" column selector of scatter plot viewer", () => pickInColumnSelector(page, "AGE", "size", el("scatter plot viewer")));
    await session.step(64, "And user picks \"SEX\" in the \"color\" column selector of scatter plot viewer", () => pickInColumnSelector(page, "SEX", "color", el("scatter plot viewer")));
    await session.step(65, "And user drags a zoom box over the \"view\" area of scatter plot viewer", () => dragZoomOverArea(page, "view", el("scatter plot viewer")));
    await session.step(66, "And user double-clicks on empty plot space of scatter plot viewer", () => doubleClickEmptySpace(page, el("scatter plot viewer")));
    await session.step(67, "And user clicks on the \"marker of row 11\" area of scatter plot viewer", () => clickArea(page, "marker of row 11", el("scatter plot viewer")));
    await session.step(68, "And user drags a selection box over the \"view\" area of scatter plot viewer", () => dragSelectionOverArea(page, "view", el("scatter plot viewer")));
    await session.step(69, "And user presses Escape in scatter plot viewer", () => pressKeyIn(page, "Escape", el("scatter plot viewer")));
    await session.step(70, "Then the \"Scatter Plot\" tutorial should be completed", () => tutorialCompleted(page, "Scatter Plot"));
    await session.step(71, "And tutorial bar should contain text \"Next \\\"Embedded Viewers\\\"\"", () => shouldContainText(page, el("tutorial bar"), "Next \"Embedded Viewers\""));
    await session.step(73, "When user clicks on Start button in tutorial bar", () => clickOn(page, el("Start button in tutorial bar")));
    await session.step(74, "Then tutorial title should contain text \"Embedded Viewers\"", () => shouldContainText(page, el("tutorial title"), "Embedded Viewers"));
    await session.step(75, "And the tutorial progress should be 1 of 9", () => tutorialProgress(page, 1, 9));
    await session.step(76, "And the tutorial step \"Open scatter plot\" should not be done yet", () => stepNotDone(page, "Open scatter plot"));
    await session.step(77, "When user closes the tutorial", () => closeTutorial(page));
    await session.step(78, "Then the \"Scatter Plot\" tutorial card should show it is done", () => cardDone(page, "Scatter Plot"));
    await session.step(79, "And no errors should have been logged", () => noErrors(page));
  });
  test("Selecting a tutorial in the Browse tree previews it and starts nothing", {tag: ["@tutorials", "@serial", "@realizes:apps.tutorials"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And the package autostarts have completed", () => autostartsCompleted(page));
    await session.step(18, "And the \"tutorials\" user settings are put back at feature end", () => userSettingsPutBack(page, "tutorials"));
    await session.step(19, "And the \"achievement-badges\" user settings are put back at feature end", () => userSettingsPutBack(page, "achievement-badges"));
    await session.step(20, "And the \"recentViewerSettings\" user settings are put back at feature end", () => userSettingsPutBack(page, "recentViewerSettings"));
    await session.step(82, "Given the Tutorials app is closed", () => tutorialsClosed(page));
    await session.step(83, "And Apps tree node inside browse tree is expanded", () => isExpanded(page, el("Apps tree node inside browse tree")));
    await session.step(84, "And Apps---Tutorials tree node inside browse tree is expanded", () => isExpanded(page, el("Apps---Tutorials tree node inside browse tree")));
    await session.step(85, "And Apps---Tutorials---Exploratory-Data-Analysis tree node inside browse tree is expanded", () => isExpanded(page, el("Apps---Tutorials---Exploratory-Data-Analysis tree node inside browse tree")));
    await session.step(86, "When user clicks on Apps---Tutorials---Exploratory-Data-Analysis---Scatter-Plot tree node inside browse tree", () => clickOn(page, el("Apps---Tutorials---Exploratory-Data-Analysis---Scatter-Plot tree node inside browse tree")));
    await session.step(87, "Then \"Start\" button should be visible", () => shouldBe(page, el("\"Start\" button"), "visible"));
    await session.step(88, "And tutorial bar should be absent", () => shouldBe(page, el("tutorial bar"), "absent"));
    await session.step(89, "When user clicks on Apps---Tutorials---Exploratory-Data-Analysis tree node inside browse tree", () => clickOn(page, el("Apps---Tutorials---Exploratory-Data-Analysis tree node inside browse tree")));
    await session.step(90, "Then Tutorials view should be visible", () => shouldBe(page, el("Tutorials view"), "visible"));
    await session.step(91, "And there should be 1 visible tutorial tracks", () => visibleCount(page, 1, el("tutorial tracks")));
    await session.step(92, "And tutorial bar should be absent", () => shouldBe(page, el("tutorial bar"), "absent"));
    await session.step(93, "And no errors should have been logged", () => noErrors(page));
  });
});
