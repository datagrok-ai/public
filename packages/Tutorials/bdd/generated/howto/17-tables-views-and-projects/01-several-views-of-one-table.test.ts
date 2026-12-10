/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/howto/17-tables-views-and-projects/01-several-views-of-one-table.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../../bindings/elements.js';
import '../../../bindings/howto-basics.js';
import '../../../bindings/howto-compute.js';
import '../../../bindings/howto-curves.js';
import '../../../bindings/howto-data-2.js';
import '../../../bindings/howto-data.js';
import '../../../bindings/howto-databases.js';
import '../../../bindings/howto-filters.js';
import '../../../bindings/howto-ml.js';
import '../../../bindings/howto-molecules.js';
import '../../../bindings/howto-more-viewers.js';
import '../../../bindings/howto-scripting.js';
import '../../../bindings/howto-sequences.js';
import '../../../bindings/howto-viewers.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, enterInto, hoverOver, shouldBe, videoSaysAt} from '@datagrok-libraries/bdd/bindings/common/steps';
import {pickFromTopMenu} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {browsePanelClosed, clickViewTab, contextPanelClosed, dialogCloses, openDataset, pickViewTabMenu, simpleModeOff, toolboxPaneShown, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {openTableViewsExactly} from '@datagrok-libraries/bdd/bindings/platform/workspace';
import {addViewerWith, noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("How-to · Tables, views and projects", () => {
  const session = feature(test, "features/howto/17-tables-views-and-projects/01-several-views-of-one-table.feature", import.meta.url);
  test("Open several views of one table", {tag: ["@guide", "@tutorial"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(14, "Given user is logged in", () => loggedIn(page));
    await session.step(15, "And simple mode is off", () => simpleModeOff(page));
    await session.step(16, "And user opens demog dataset", () => openDataset(page, ds("demog")));
    await session.step(17, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["xColumnName","AGE"],["yColumnName","WEIGHT"],["colorColumnName","SEX"]]), [["xColumnName","AGE"],["yColumnName","WEIGHT"],["colorColumnName","SEX"]]);
    await session.step(21, "And the toolbox pane is shown", () => toolboxPaneShown(page));
    await session.step(22, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(23, "And the browse panel is closed", () => browsePanelClosed(page));
    await session.step(25, "When user hovers over \"demog\" view tab", () => hoverOver(page, el("\"demog\" view tab")), undefined, "A view shows a table: here its grid and a scatter plot");
    await session.step(27, "And user picks \"View > Layout > Clone View\" from the top menu", () => pickFromTopMenu(page, "View > Layout > Clone View"), undefined, "Clone View: a second view of the same table");
    await session.step(28, "Then the \"demog copy\" view should be current", () => viewIsCurrent(page, "demog copy"));
    await session.step(29, "And scatter plot viewer should be visible", () => shouldBe(page, el("scatter plot viewer"), "visible"));
    await session.step(31, "When user clicks on \"histogram\" icon in toolbox", () => clickOn(page, el("\"histogram\" icon in toolbox")), undefined, "Same viewers to start with. Change this view freely");
    await session.step(32, "Then histogram viewer should be visible", () => shouldBe(page, el("histogram viewer"), "visible"));
    await session.step(34, "When user clicks on the tab of the \"demog\" view", () => clickViewTab(page, "demog"), undefined, "The first view keeps its own viewers");
    await session.step(35, "Then the \"demog\" view should be current", () => viewIsCurrent(page, "demog"));
    await session.step(36, "And scatter plot viewer should be visible", () => shouldBe(page, el("scatter plot viewer"), "visible"));
    await session.step(37, "And histogram viewer should be absent", () => shouldBe(page, el("histogram viewer"), "absent"));
    await session.step(39, "When user picks \"Table > Add View\" from the context menu of the current view tab", () => pickViewTabMenu(page, "Table > Add View"), undefined, "Add View: a new view of the table with only the grid");
    await session.step(40, "Then the open table views should be exactly \"demog, demog, demog\"", () => openTableViewsExactly(page, "demog, demog, demog"));
    await session.step(41, "And scatter plot viewer should be absent", () => shouldBe(page, el("scatter plot viewer"), "absent"));
    await session.step(43, "When user picks \"View > Rename...\" from the context menu of the current view tab", () => pickViewTabMenu(page, "View > Rename..."), undefined, "Give each view a name that says what it is for");
    await session.step(44, "Then \"Rename view\" dialog should be visible", () => shouldBe(page, el("\"Rename view\" dialog"), "visible"));
    await session.step(45, "When user enters \"Raw data\" into \"New name:\" text input in \"Rename view\" dialog", () => enterInto(page, "Raw data", el("\"New name:\" text input in \"Rename view\" dialog")));
    await session.step(46, "And user clicks on OK button in \"Rename view\" dialog", () => clickOn(page, el("OK button in \"Rename view\" dialog")));
    await session.step(47, "Then the \"Rename view\" dialog should close", () => dialogCloses(page, "Rename view"));
    await session.step(48, "And the \"Raw data\" view should be current", () => viewIsCurrent(page, "Raw data"));
    await session.step(49, "When the video says \"Three views, one demog table under them all\" at the bottom", () => videoSaysAt(page, "Three views, one demog table under them all", "bottom"));
    await session.step(50, "And user hovers over \"Raw data\" view tab", () => hoverOver(page, el("\"Raw data\" view tab")));
    await session.step(51, "Then no errors should have been logged", () => noErrors(page));
  });
});
