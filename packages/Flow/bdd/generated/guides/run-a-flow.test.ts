/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/guides/run-a-flow.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../bindings/elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {canvasZoomedClearOfTutorials, flowAppOpen, flowLoaded} from '../../bindings/steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, shouldContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {balloonsClosed, simpleModeOff, toolboxPaneHidden} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {el, enter, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Run a flow", () => {
  const session = feature(test, "features/guides/run-a-flow.feature", import.meta.url);
  test("Run the flow and look at a step's result", {tag: ["@guide", "@help:transform"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And simple mode is off", () => simpleModeOff(page));
    await session.step(12, "And the Flow app is open", () => flowAppOpen(page));
    enter(page, "Flow app");
    await session.step(13, "And the toolbox pane is hidden", () => toolboxPaneHidden(page));
    await session.step(14, "And the flow \"filter-and-compute.flow\" is loaded", () => flowLoaded(page, "filter-and-compute.flow"));
    await session.step(15, "And the canvas is zoomed to 70%, clear of the tutorials button", () => canvasZoomedClearOfTutorials(page, 70));
    await session.step(16, "And the notification balloons are closed", () => balloonsClosed(page));
    await session.step(17, "When user clicks on Run button", () => clickOn(page, el("Run button")));
    await session.step(18, "Then status line of \"Filter Rows\" flow node should contain text \"Done\"", () => shouldContainText(page, el("status line of \"Filter Rows\" flow node"), "Done"));
    await session.step(19, "And status line of \"Add New Column\" flow node should contain text \"Done\"", () => shouldContainText(page, el("status line of \"Add New Column\" flow node"), "Done"));
    await session.step(20, "When user clicks on title of \"Add New Column\" flow node", () => clickOn(page, el("title of \"Add New Column\" flow node")));
    await session.step(21, "Then preview panel should contain text \"Add New Column\"", () => shouldContainText(page, el("preview panel"), "Add New Column"));
  });
});
