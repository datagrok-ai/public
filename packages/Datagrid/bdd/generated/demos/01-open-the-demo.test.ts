/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/01-open-the-demo.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardCount, hoverFreshDot} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, expand, isExpanded, shouldContainText, videoSays} from '@datagrok-libraries/bdd/bindings/common/steps';
import {customFiredWith, listenCustom} from '@datagrok-libraries/bdd/bindings/platform/events';
import {browsePanelOpen, packageInstalled, simpleModeOff} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Datagrid · The demo", () => {
  const session = feature(test, "features/demos/01-open-the-demo.feature", import.meta.url);
  test("Open the Compound cards demo", {tag: ["@guide", "@demo"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And simple mode is off", () => simpleModeOff(page));
    await session.step(12, "And the \"Tutorials\" package is installed", () => packageInstalled(page, "Tutorials"));
    await session.step(13, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(14, "And Apps tree node inside browse tree is expanded", () => isExpanded(page, el("Apps tree node inside browse tree")));
    await session.step(15, "And Apps---Demo tree node inside browse tree is expanded", () => isExpanded(page, el("Apps---Demo tree node inside browse tree")));
    await session.step(16, "And user listens for \"demo-loaded\" custom event", () => listenCustom(page, "demo-loaded"));
    await session.step(17, "When user expands Apps---Demo---Cheminformatics tree node inside browse tree", () => expand(page, el("Apps---Demo---Cheminformatics tree node inside browse tree")));
    await session.step(18, "And user clicks on Apps---Demo---Cheminformatics---Compound-cards tree node inside browse tree", () => clickOn(page, el("Apps---Demo---Cheminformatics---Compound-cards tree node inside browse tree")));
    await session.step(19, "Then the \"demo-loaded\" custom event should have fired with path \"Cheminformatics | Compound cards\"", () => customFiredWith(page, "demo-loaded", "path", "Cheminformatics | Compound cards"));
    await session.step(20, "And Datagrid viewer should show 12 cards", () => cardCount(page, el("Datagrid viewer"), 12));
    await session.step(21, "When the video says \"The selected compounds become cards beside the grid\"", () => videoSays(page, "The selected compounds become cards beside the grid"));
    await session.step(22, "And user hovers over the freshness dot of the \"IC50 [nM]\" line of card \"CPD-106836\" in Datagrid viewer", () => hoverFreshDot(page, "IC50 [nM]", "CPD-106836", el("Datagrid viewer")));
    await session.step(24, "Then tooltip should contain text \"IC50 Date:\"", () => shouldContainText(page, el("tooltip"), "IC50 Date:"), undefined, "A result from the last seven days has a dot that says when");
    await session.step(25, "And no errors should have been logged", () => noErrors(page));
  });
});
