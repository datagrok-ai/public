/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/spaces/spaces-search.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [views.space]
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
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clearField, clickOn, enterInto, isExpanded, shouldBe} from '@datagrok-libraries/bdd/bindings/common/steps';
import {browsePanelOpen, spaceOnServer} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Searching spaces", () => {
  const session = feature(test, "features/spaces/spaces-search.feature", import.meta.url);
  test("Searching spaces", {tag: ["@journey", "@spaces", "@realizes:views.space"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 3, page);
    await session.step(13, "Given user is logged in", () => loggedIn(page));
    await session.step(14, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(15, "And a space named \"BDD-Find\" is on the server", () => spaceOnServer(page, "BDD-Find"));
    await session.step(16, "And a space named \"BDD-Miss\" is on the server", () => spaceOnServer(page, "BDD-Miss"));
    await session.step(17, "And Spaces tree node inside browse tree is expanded", () => isExpanded(page, el("Spaces tree node inside browse tree")));
    await run.scenario("The Spaces list shows both", async () => {
      await session.step(20, "When user clicks on Spaces tree node inside browse tree", () => clickOn(page, el("Spaces tree node inside browse tree")));
      await session.step(21, "And user clicks on \"Refresh\" icon", () => clickOn(page, el("\"Refresh\" icon")));
      await session.step(22, "Then BDD-Find link in gallery should be visible", () => shouldBe(page, el("BDD-Find link in gallery"), "visible"));
      await session.step(23, "And BDD-Miss link in gallery should be visible", () => shouldBe(page, el("BDD-Miss link in gallery"), "visible"));
    });
    await run.scenario("A whole name keeps only that space", async () => {
      await session.step(26, "When user enters \"BDD-Find\" into gallery search", () => enterInto(page, "BDD-Find", el("gallery search")));
      await session.step(27, "Then BDD-Find link in gallery should be visible", () => shouldBe(page, el("BDD-Find link in gallery"), "visible"));
      await session.step(28, "And BDD-Miss link in gallery should be absent", () => shouldBe(page, el("BDD-Miss link in gallery"), "absent"));
    });
    await run.scenario("Clearing the search brings both back", async () => {
      await session.step(31, "When user clears gallery search", () => clearField(page, el("gallery search")));
      await session.step(32, "Then BDD-Find link in gallery should be visible", () => shouldBe(page, el("BDD-Find link in gallery"), "visible"));
      await session.step(33, "And BDD-Miss link in gallery should be visible", () => shouldBe(page, el("BDD-Miss link in gallery"), "visible"));
    });
    run.finish();
  });
});
