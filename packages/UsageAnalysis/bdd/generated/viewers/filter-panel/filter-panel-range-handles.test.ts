/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/filter-panel/filter-panel-range-handles.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.filters, public#1343]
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
import {filterPasses, filterPassesAll, openEmptyFilterPanel} from '@datagrok-libraries/bdd/bindings/platform/data';
import {openDataset} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addCardFor} from '@datagrok-libraries/bdd/bindings/tiers/viewers/filter-panel';
import {dragAreaBy, dragAreaToArea, hoverArea, noErrors, readingHigher, readingHigherThanRemembered, readingIs, readingLowerThanRemembered, readingReads, rememberReading} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("The range handles of a numeric filter card", () => {
  const session = feature(test, "features/viewers/filter-panel/filter-panel-range-handles.feature", import.meta.url);
  test("The min and max handles narrow the range, and dragged back past the ends they keep every row (public#1343)", {tag: ["@viewers", "@realizes:viewers.filters", "@realizes:public#1343"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(15, "Given user is logged in", () => loggedIn(page));
    await session.step(16, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(17, "And user opens an empty filter panel", () => openEmptyFilterPanel(page));
    await session.step(18, "And user adds a card for \"AGE\" to the filter panel", () => addCardFor(page, "AGE"));
    await session.step(19, "Then all rows should pass the filter", () => filterPassesAll(page));
    await session.step(20, "And the \"type of AGE\" reading of filter panel should be \"histogram\"", () => readingReads(page, "type of AGE", el("filter panel"), "histogram"));
    await session.step(24, "When user remembers the \"min of AGE\" reading of filter panel", () => rememberReading(page, "min of AGE", el("filter panel")));
    await session.step(25, "And user hovers over the \"view\" area of histogram viewer in filter panel", () => hoverArea(page, "view", el("histogram viewer in filter panel")));
    await session.step(26, "And user drags the \"range min handle\" area of histogram viewer in filter panel to the \"bin 5\" area", () => dragAreaToArea(page, "range min handle", el("histogram viewer in filter panel"), "bin 5"));
    await session.step(27, "Then the \"min of AGE\" reading of filter panel should be higher than remembered", () => readingHigherThanRemembered(page, "min of AGE", el("filter panel")));
    await session.step(28, "And the \"range min\" reading of histogram viewer in filter panel should be higher than before", () => readingHigher(page, "range min", el("histogram viewer in filter panel")));
    await session.step(29, "And 776 rows should pass the filter", () => filterPasses(page, 776));
    await session.step(30, "When user remembers the \"max of AGE\" reading of filter panel", () => rememberReading(page, "max of AGE", el("filter panel")));
    await session.step(31, "And user hovers over the \"view\" area of histogram viewer in filter panel", () => hoverArea(page, "view", el("histogram viewer in filter panel")));
    await session.step(32, "And user drags the \"range max handle\" area of histogram viewer in filter panel to the \"bin 15\" area", () => dragAreaToArea(page, "range max handle", el("histogram viewer in filter panel"), "bin 15"));
    await session.step(33, "Then the \"max of AGE\" reading of filter panel should be lower than remembered", () => readingLowerThanRemembered(page, "max of AGE", el("filter panel")));
    await session.step(34, "And 730 rows should pass the filter", () => filterPasses(page, 730));
    await session.step(35, "And the \"filtering of AGE\" reading of filter panel should be \"true\"", () => readingReads(page, "filtering of AGE", el("filter panel"), "true"));
    await session.step(36, "When user hovers over the \"view\" area of histogram viewer in filter panel", () => hoverArea(page, "view", el("histogram viewer in filter panel")));
    await session.step(37, "And user drags the \"range min handle\" area of histogram viewer in filter panel by 400 pixels to the left", () => dragAreaBy(page, "range min handle", el("histogram viewer in filter panel"), 400, "left"));
    await session.step(38, "And user hovers over the \"view\" area of histogram viewer in filter panel", () => hoverArea(page, "view", el("histogram viewer in filter panel")));
    await session.step(39, "And user drags the \"range max handle\" area of histogram viewer in filter panel by 400 pixels to the right", () => dragAreaBy(page, "range max handle", el("histogram viewer in filter panel"), 400, "right"));
    await session.step(40, "Then all rows should pass the filter", () => filterPassesAll(page));
    await session.step(41, "And the \"min of AGE\" reading of filter panel should be 18", () => readingIs(page, "min of AGE", el("filter panel"), 18));
    await session.step(42, "And the \"max of AGE\" reading of filter panel should be 89", () => readingIs(page, "max of AGE", el("filter panel"), 89));
    await session.step(43, "And no errors should have been logged", () => noErrors(page));
  });
});
