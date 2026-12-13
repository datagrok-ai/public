/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/sample-notebooks-in-browse.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, expand, followingShouldBe, isExpanded, shouldContainText, shouldNotContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {browsePanelOpen, contextPanelOpen, contextPanelShows, packageInstalled, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noBalloons, noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Sample notebooks in Browse", () => {
  const session = feature(test, "features/sample-notebooks-in-browse.feature", import.meta.url);
  test("The sample notebooks are cards, and the context panel follows the card clicked", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(11, "Given user is logged in", () => loggedIn(page));
    await session.step(12, "And the \"Samples\" package is installed", () => packageInstalled(page, "Samples"));
    await session.step(13, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(14, "And the context panel is open", () => contextPanelOpen(page));
    await session.step(17, "Given Platform tree node inside browse tree is expanded", () => isExpanded(page, el("Platform tree node inside browse tree")));
    await session.step(18, "When user clicks on Platform---Notebooks tree node inside browse tree", () => clickOn(page, el("Platform---Notebooks tree node inside browse tree")));
    await session.step(19, "Then the \"Notebooks\" view should be current", () => viewIsCurrent(page, "Notebooks"));
    await session.step(20, "And the following elements should be visible:", () => followingShouldBe(page, "visible", [["\"Chemical Space Using tSNE\" gallery card"],["\"Logistic models of well switching in Bangladesh\" gallery card"],["\"Datagrok API\" gallery card"],["\"Reactions\" gallery card"]]), [["\"Chemical Space Using tSNE\" gallery card"],["\"Logistic models of well switching in Bangladesh\" gallery card"],["\"Datagrok API\" gallery card"],["\"Reactions\" gallery card"]]);
    await session.step(25, "When user clicks on \"Chemical Space Using tSNE\" gallery card", () => clickOn(page, el("\"Chemical Space Using tSNE\" gallery card")));
    await session.step(26, "Then the context panel should show \"Chemical Space Using tSNE\"", () => contextPanelShows(page, "Chemical Space Using tSNE"));
    await session.step(27, "When user expands \"Details\" accordion header in context panel", () => expand(page, el("\"Details\" accordion header in context panel")));
    await session.step(28, "Then context panel should contain text \"Plots Spanning Tree, Linkage Tree and Chemical Space\"", () => shouldContainText(page, el("context panel"), "Plots Spanning Tree, Linkage Tree and Chemical Space"));
    await session.step(29, "And context panel should contain text \"#tsne\"", () => shouldContainText(page, el("context panel"), "#tsne"));
    await session.step(30, "When user expands \"Actions\" accordion header in context panel", () => expand(page, el("\"Actions\" accordion header in context panel")));
    await session.step(31, "Then context panel should contain text \"Save As JSON\"", () => shouldContainText(page, el("context panel"), "Save As JSON"));
    await session.step(32, "When user clicks on \"Logistic models of well switching in Bangladesh\" gallery card", () => clickOn(page, el("\"Logistic models of well switching in Bangladesh\" gallery card")));
    await session.step(33, "Then the context panel should show \"Logistic models of well switching in Bangladesh\"", () => contextPanelShows(page, "Logistic models of well switching in Bangladesh"));
    await session.step(34, "And context panel should contain text \"with wells having an unsafe amount of arsenic\"", () => shouldContainText(page, el("context panel"), "with wells having an unsafe amount of arsenic"));
    await session.step(35, "And context panel should not contain text \"Plots Spanning Tree, Linkage Tree and Chemical Space\"", () => shouldNotContainText(page, el("context panel"), "Plots Spanning Tree, Linkage Tree and Chemical Space"));
    await session.step(36, "And no errors should have been logged", () => noErrors(page));
    await session.step(37, "And no error or warning balloon should have been shown", () => noBalloons(page));
  });
});
