/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/guides/chart-on-a-node.feature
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
import {clickOn, doubleClickOn, dragTo, shouldBe, shouldContainText, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {balloonsClosed, simpleModeOff, toolboxPaneShown} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {el, enter, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Chart on a step", () => {
  const session = feature(test, "features/guides/chart-on-a-node.feature", import.meta.url);
  test("Add a scatter plot step fed by a file", {tag: ["@guide", "@help:transform"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And simple mode is off", () => simpleModeOff(page));
    await session.step(11, "And the Flow app is open", () => flowAppOpen(page));
    enter(page, "Flow app");
    await session.step(12, "And the toolbox pane is shown", () => toolboxPaneShown(page));
    await session.step(13, "And the flow \"demog.flow\" is loaded", () => flowLoaded(page, "demog.flow"));
    await session.step(14, "And the canvas is zoomed to 70%", () => canvasZoomed(page, 70));
    await session.step(15, "And the notification balloons are closed", () => balloonsClosed(page));
    await session.step(16, "When user clicks on catalog search", () => clickOn(page, el("catalog search")));
    await session.step(17, "And user types \"scatter\" into catalog search", () => typeInto(page, "scatter", el("catalog search")));
    await session.step(18, "And user double-clicks on \"Scatter Plot\" catalog item", () => doubleClickOn(page, el("\"Scatter Plot\" catalog item")));
    await session.step(19, "Then \"Scatter Plot\" flow node should be visible", () => shouldBe(page, el("\"Scatter Plot\" flow node"), "visible"));
    await session.step(20, "When user drags dot of \"Result\" flow output in \"demog.csv\" flow node to dot of \"Table\" flow input in \"Scatter Plot\" flow node", () => dragTo(page, el("dot of \"Result\" flow output in \"demog.csv\" flow node"), el("dot of \"Table\" flow input in \"Scatter Plot\" flow node")));
    await session.step(21, "Then status line of \"Scatter Plot\" flow node should contain text \"Done\"", () => shouldContainText(page, el("status line of \"Scatter Plot\" flow node"), "Done"));
    await session.step(22, "And \"Scatter Plot\" step chart should be visible", () => shouldBe(page, el("\"Scatter Plot\" step chart"), "visible"));
  });
});
