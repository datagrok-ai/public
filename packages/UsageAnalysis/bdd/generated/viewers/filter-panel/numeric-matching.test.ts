/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/filter-panel/numeric-matching.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.filters]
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
import {clearField, pressKeyIn, shouldBe, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {filterPasses, filterPassesAll} from '@datagrok-libraries/bdd/bindings/platform/data';
import {openTableOf, toolboxPaneShown} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Numeric matching in the search box", () => {
  const session = feature(test, "features/viewers/filter-panel/numeric-matching.feature", import.meta.url);
  test("Numeric matching in the search box", {tag: ["@journey", "@viewers", "@realizes:viewers.filters"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 1, page);
    await session.step(13, "Given user is logged in", () => loggedIn(page));
    await session.step(14, "And the toolbox pane is shown", () => toolboxPaneShown(page));
    await session.step(15, "And user opens a table \"scores\" with:", () => openTableOf(page, "scores", [["Score","Prediction"],["0.47","Medium"],["0.5","Low"],["0.47","High"],["0.83","Medium"],["1.25","Low"]]), [["Score","Prediction"],["0.47","Medium"],["0.5","Low"],["0.47","High"],["0.83","Medium"],["1.25","Low"]]);
    await session.step(22, "Then all rows should pass the filter", () => filterPassesAll(page));
    await run.scenario("Ctrl+F, a float typed as the cell shows it, Enter — the search box filters the rows", async () => {
      await session.step(25, "When user presses Control+f in grid overlay", () => pressKeyIn(page, "Control+f", el("grid overlay")));
      await session.step(26, "Then table search should be visible", () => shouldBe(page, el("table search"), "visible"));
      await session.step(27, "When user types \"0.47\" into table search", () => typeInto(page, "0.47", el("table search")));
      await session.step(28, "And user presses Enter in table search", () => pressKeyIn(page, "Enter", el("table search")));
      await session.step(29, "Then 2 rows should pass the filter", () => filterPasses(page, 2));
      await session.step(30, "When user types \">= 0.83\" into table search", () => typeInto(page, ">= 0.83", el("table search")));
      await session.step(31, "And user presses Enter in table search", () => pressKeyIn(page, "Enter", el("table search")));
      await session.step(32, "Then 2 rows should pass the filter", () => filterPasses(page, 2));
      await session.step(33, "When user types \"< 0.47\" into table search", () => typeInto(page, "< 0.47", el("table search")));
      await session.step(34, "And user presses Enter in table search", () => pressKeyIn(page, "Enter", el("table search")));
      await session.step(35, "Then 0 rows should pass the filter", () => filterPasses(page, 0));
      await session.step(36, "When user types \"0.47-0.5\" into table search", () => typeInto(page, "0.47-0.5", el("table search")));
      await session.step(37, "And user presses Enter in table search", () => pressKeyIn(page, "Enter", el("table search")));
      await session.step(38, "Then 3 rows should pass the filter", () => filterPasses(page, 3));
      await session.step(39, "When user clears table search", () => clearField(page, el("table search")));
      await session.step(40, "And user presses Enter in table search", () => pressKeyIn(page, "Enter", el("table search")));
      await session.step(41, "Then all rows should pass the filter", () => filterPassesAll(page));
      await session.step(42, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
