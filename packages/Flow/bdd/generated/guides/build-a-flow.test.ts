/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/guides/build-a-flow.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../bindings/elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {canvasZoomed, filesTabShows, flowAppOpen} from '../../bindings/steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, doubleClickOn, dragTo, shouldBe, typeInto, visibleCount} from '@datagrok-libraries/bdd/bindings/common/steps';
import {balloonsClosed, simpleModeOff, toolboxPaneShown} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {el, enter, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Build a flow", () => {
  const session = feature(test, "features/guides/build-a-flow.feature", import.meta.url);
  test("Add two steps and connect them", {tag: ["@guide", "@help:transform"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And simple mode is off", () => simpleModeOff(page));
    await session.step(11, "And the Flow app is open", () => flowAppOpen(page));
    enter(page, "Flow app");
    await session.step(12, "And the toolbox pane is shown", () => toolboxPaneShown(page));
    await session.step(13, "And the canvas is zoomed to 70%", () => canvasZoomed(page, 70));
    await session.step(14, "And the Files tab shows \"demog.csv\" of the \"Demo\" connection", () => filesTabShows(page, "demog.csv", "Demo"));
    await session.step(15, "And the notification balloons are closed", () => balloonsClosed(page));
    await session.step(16, "When user double-clicks on \"demog.csv\" tree node", () => doubleClickOn(page, el("\"demog.csv\" tree node")));
    await session.step(17, "Then \"demog.csv\" flow node should be visible", () => shouldBe(page, el("\"demog.csv\" flow node"), "visible"));
    await session.step(18, "And start panel should be hidden", () => shouldBe(page, el("start panel"), "hidden"));
    await session.step(19, "When user clicks on catalog search", () => clickOn(page, el("catalog search")));
    await session.step(20, "And user types \"add new column\" into catalog search", () => typeInto(page, "add new column", el("catalog search")));
    await session.step(21, "And user double-clicks on \"Add New Column\" catalog item", () => doubleClickOn(page, el("\"Add New Column\" catalog item")));
    await session.step(22, "Then \"Add New Column\" flow node should be visible", () => shouldBe(page, el("\"Add New Column\" flow node"), "visible"));
    await session.step(23, "When user drags dot of \"Result\" flow output in \"demog.csv\" flow node to dot of \"Table\" flow input in \"Add New Column\" flow node", () => dragTo(page, el("dot of \"Result\" flow output in \"demog.csv\" flow node"), el("dot of \"Table\" flow input in \"Add New Column\" flow node")));
    await session.step(24, "Then there should be 1 visible wire", () => visibleCount(page, 1, el("wire")));
  });
});
