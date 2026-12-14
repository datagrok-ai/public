/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/color-coding/color-coding-text-extract-and-grid-all.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.grid]
--- */
import {test} from '@playwright/test';
import '../../../bindings/biostructure.js';
import '../../../bindings/connections.js';
import '../../../bindings/file-formats.js';
import '../../../bindings/flow.js';
import '../../../bindings/function-view.js';
import '../../../bindings/grid.js';
import '../../../bindings/queries.js';
import '../../../bindings/tile-viewer.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, selectIn, shouldBe} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnsExactly} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {colorCodedAs, noColorCoding, textColorCoded} from '@datagrok-libraries/bdd/bindings/platform/data';
import {closeCurrentView, openDataset, switchTableView} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {openTableViewsExactly} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {noErrors, pickFromAreaContextMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("A coloring applied to the text survives Extract", () => {
  const session = feature(test, "features/viewers/color-coding/color-coding-text-extract-and-grid-all.feature", import.meta.url);
  test("A coloring applied to the text survives Extract", {tag: ["@journey", "@viewers", "@realizes:viewers.grid"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 1, page);
    await session.step(13, "Given user is logged in", () => loggedIn(page));
    await session.step(14, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(15, "Then \"AGE\" column should have no color coding", () => noColorCoding(page, "AGE"));
    await run.scenario("Extract keeps the coloring on the text", async () => {
      await session.step(18, "When user picks \"Color Coding > Linear\" from the context menu of the \"header AGE\" area of grid", () => pickFromAreaContextMenu(page, "Color Coding > Linear", "header AGE", el("grid")));
      await session.step(19, "And user picks \"Color Coding > Edit...\" from the context menu of the \"header AGE\" area of grid", () => pickFromAreaContextMenu(page, "Color Coding > Edit...", "header AGE", el("grid")));
      await session.step(20, "And user selects \"text\" in Apply to input in \"Color-coding: AGE\" dialog", () => selectIn(page, "text", el("Apply to input in \"Color-coding: AGE\" dialog")));
      await session.step(21, "And user clicks on CLOSE button in \"Color-coding: AGE\" dialog", () => clickOn(page, el("CLOSE button in \"Color-coding: AGE\" dialog")));
      await session.step(22, "Then \"Color-coding: AGE\" dialog should be hidden", () => shouldBe(page, el("\"Color-coding: AGE\" dialog"), "hidden"));
      await session.step(23, "And the text of \"AGE\" column should be color-coded", () => textColorCoded(page, "AGE"));
      await session.step(24, "When user picks \"Extract\" from the context menu of the \"header AGE\" area of grid", () => pickFromAreaContextMenu(page, "Extract", "header AGE", el("grid")));
      await session.step(25, "Then the open table views should be exactly \"demog-1000, result\"", () => openTableViewsExactly(page, "demog-1000, result"));
      await session.step(26, "When user switches to the \"result\" table view", () => switchTableView(page, "result"));
      await session.step(27, "Then the table should have the columns \"AGE\"", () => columnsExactly(page, "AGE"));
      await session.step(28, "And \"AGE\" column should be color-coded linearly", () => colorCodedAs(page, "AGE", "linearly"));
      await session.step(29, "And the text of \"AGE\" column should be color-coded", () => textColorCoded(page, "AGE"));
      await session.step(30, "When user closes the current view", () => closeCurrentView(page));
      await session.step(31, "And user switches to the \"demog-1000\" table view", () => switchTableView(page, "demog-1000"));
      await session.step(32, "Then the open table views should be exactly \"demog-1000\"", () => openTableViewsExactly(page, "demog-1000"));
      await session.step(33, "When user picks \"Color Coding > Edit...\" from the context menu of the \"header AGE\" area of grid", () => pickFromAreaContextMenu(page, "Color Coding > Edit...", "header AGE", el("grid")));
      await session.step(34, "And user selects \"background\" in Apply to input in \"Color-coding: AGE\" dialog", () => selectIn(page, "background", el("Apply to input in \"Color-coding: AGE\" dialog")));
      await session.step(35, "And user clicks on CLOSE button in \"Color-coding: AGE\" dialog", () => clickOn(page, el("CLOSE button in \"Color-coding: AGE\" dialog")));
      await session.step(36, "And user picks \"Color Coding > Off\" from the context menu of the \"header AGE\" area of grid", () => pickFromAreaContextMenu(page, "Color Coding > Off", "header AGE", el("grid")));
      await session.step(37, "Then \"AGE\" column should have no color coding", () => noColorCoding(page, "AGE"));
      await session.step(38, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
