/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/guides/chart-preview-on-a-node.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../bindings/elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {canvasZoomed, flowAppOpen, flowLoaded} from '../../bindings/steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, dragBy, shouldBe} from '@datagrok-libraries/bdd/bindings/common/steps';
import {balloonsClosed, simpleModeOff, toolboxPaneHidden} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {el, enter, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Show, hide and resize a step's chart", () => {
  const session = feature(test, "features/guides/chart-preview-on-a-node.feature", import.meta.url);
  test("Hide, show and resize the chart on a step", {tag: ["@guide", "@help:transform"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And simple mode is off", () => simpleModeOff(page));
    await session.step(11, "And the Flow app is open", () => flowAppOpen(page));
    enter(page, "Flow app");
    await session.step(12, "And the toolbox pane is hidden", () => toolboxPaneHidden(page));
    await session.step(13, "And the flow \"scatter-on-node.flow\" is loaded", () => flowLoaded(page, "scatter-on-node.flow"));
    await session.step(14, "And the canvas is zoomed to 70%", () => canvasZoomed(page, 70));
    await session.step(15, "And the notification balloons are closed", () => balloonsClosed(page));
    await session.step(16, "When user clicks on preview toggle of \"Scatter Plot\" flow node", () => clickOn(page, el("preview toggle of \"Scatter Plot\" flow node")));
    await session.step(17, "Then \"Scatter Plot\" step chart should be absent", () => shouldBe(page, el("\"Scatter Plot\" step chart"), "absent"));
    await session.step(18, "When user clicks on preview toggle of \"Scatter Plot\" flow node", () => clickOn(page, el("preview toggle of \"Scatter Plot\" flow node")));
    await session.step(19, "Then \"Scatter Plot\" step chart should be visible", () => shouldBe(page, el("\"Scatter Plot\" step chart"), "visible"));
    await session.step(20, "When user drags grip of \"Scatter Plot\" step chart by -100 and -80 pixels", () => dragBy(page, el("grip of \"Scatter Plot\" step chart"), -100, -80));
    await session.step(21, "And user drags grip of \"Scatter Plot\" step chart by 100 and 80 pixels", () => dragBy(page, el("grip of \"Scatter Plot\" step chart"), 100, 80));
    await session.step(22, "Then \"Scatter Plot\" step chart should be visible", () => shouldBe(page, el("\"Scatter Plot\" step chart"), "visible"));
  });
});
