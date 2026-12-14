/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/catalog.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [diffstudio.app.diff-studio]
--- */
import {test} from '@playwright/test';
import '../bindings/elements.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {hubListsSavedModel, openLibraryModel, openModelHub, saveToLibrary} from '../bindings/diff-studio.js';
import {openApp} from '../bindings/steps.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, doubleClickOn, enterInto, shouldBe} from '@datagrok-libraries/bdd/bindings/common/steps';
import {customFired, listenCustom} from '@datagrok-libraries/bdd/bindings/platform/events';
import {viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noErrors, readingReads, repainted, takeSnapshot} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("A model saved to the library", () => {
  const session = feature(test, "features/catalog.feature", import.meta.url);
  test("A model saved to the library", {tag: ["@journey", "@diffstudio", "@realizes:diffstudio.app.diff-studio"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 5, page);
    await session.step(23, "Given user is logged in", () => loggedIn(page));
    await session.step(24, "And user opens the \"PK-PD\" model of the Diff Studio library", () => openLibraryModel(page, "PK-PD"));
    await run.scenario("The model is the one the library serves", async () => {
      await session.step(27, "Then the \"PK-PD\" view should be current", () => viewIsCurrent(page, "PK-PD"));
      await session.step(28, "And dose input should be visible", () => shouldBe(page, el("dose input"), "visible"));
    });
    await run.scenario("The model answers to its inputs", async () => {
      await session.step(31, "When user clicks on Multiaxis tab", () => clickOn(page, el("Multiaxis tab")));
      await session.step(32, "And user takes a snapshot of line chart viewer", () => takeSnapshot(page, el("line chart viewer")));
      await session.step(33, "And user enters \"5000\" into dose input", () => enterInto(page, "5000", el("dose input")));
      await session.step(34, "Then line chart viewer should have repainted", () => repainted(page, el("line chart viewer")));
    });
    await run.scenario("Saving it to the library is announced", async () => {
      await session.step(37, "Given user listens for \"diff-studio:library-changed\" custom event", () => listenCustom(page, "diff-studio:library-changed"));
      await session.step(38, "When user saves the model to the Diff Studio library", () => saveToLibrary(page));
      await session.step(39, "Then the \"diff-studio:library-changed\" custom event should have fired", () => customFired(page, "diff-studio:library-changed"));
    });
    await run.scenario("The Diff Studio hub lists the saved model beside the built-in one", async () => {
      await session.step(42, "Given user opens the Diff Studio app", () => openApp(page));
      await session.step(43, "Then the Diff Studio hub should list the model the feature saved, as \"PK-PD\"", () => hubListsSavedModel(page, "PK-PD"));
    });
    await run.scenario("The model runs from the Model Hub, its grid holding the solution", async () => {
      await session.step(46, "Given user opens the Model Hub", () => openModelHub(page));
      await session.step(47, "When user double-clicks on PK-PD link in gallery", () => doubleClickOn(page, el("PK-PD link in gallery")));
      await session.step(48, "Then dose input should be visible", () => shouldBe(page, el("dose input"), "visible"));
      await session.step(49, "And \"PK-PD / DiffStudio Facet\" tab should be selected", () => shouldBe(page, el("\"PK-PD / DiffStudio Facet\" tab"), "selected"));
      await session.step(50, "When user clicks on \"PK-PD / Grid\" tab", () => clickOn(page, el("\"PK-PD / Grid\" tab")));
      await session.step(51, "Then \"PK-PD / Grid\" tab should be selected", () => shouldBe(page, el("\"PK-PD / Grid\" tab"), "selected"));
      await session.step(52, "And the \"rows\" reading of grid viewer should be \"610\"", () => readingReads(page, "rows", el("grid viewer"), "610"));
      await session.step(53, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
