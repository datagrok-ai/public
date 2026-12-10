/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/howto/14-files/05-search-files.feature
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
import {clickOn, doubleClickOn, expand, hoverOver, shouldBe, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {rowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {browsePanelClosed, contextPanelClosed, packageInstalled, simpleModeOff, toolboxPaneHidden, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("How-to · Files", () => {
  const session = feature(test, "features/howto/14-files/05-search-files.feature", import.meta.url);
  test("Search files", {tag: ["@guide", "@tutorial"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(14, "Given user is logged in", () => loggedIn(page));
    await session.step(15, "And simple mode is off", () => simpleModeOff(page));
    await session.step(16, "And the \"Chem\" package is installed", () => packageInstalled(page, "Chem"));
    await session.step(17, "And the toolbox pane is hidden", () => toolboxPaneHidden(page));
    await session.step(18, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(19, "And the browse panel is closed", () => browsePanelClosed(page));
    await session.step(21, "When user clicks on browse tab", () => clickOn(page, el("browse tab")), undefined, "Browse > Files > Demo opens the folder's view");
    await session.step(22, "And user expands Files tree node inside browse tree", () => expand(page, el("Files tree node inside browse tree")));
    await session.step(23, "And user clicks on Files---Demo tree node inside browse tree", () => clickOn(page, el("Files---Demo tree node inside browse tree")));
    await session.step(24, "Then the \"Demo\" view should be current", () => viewIsCurrent(page, "Demo"));
    await session.step(26, "When user types \"aspirin\" into gallery search", () => typeInto(page, "aspirin", el("gallery search")), undefined, "A folder has a search box: type part of a name");
    await session.step(27, "Then aspirin-2d.sdf link in gallery should be visible", () => shouldBe(page, el("aspirin-2d.sdf link in gallery"), "visible"));
    await session.step(28, "And aspirin-3d.sdf link in gallery should be visible", () => shouldBe(page, el("aspirin-3d.sdf link in gallery"), "visible"));
    await session.step(29, "And aspirin.mol link in gallery should be visible", () => shouldBe(page, el("aspirin.mol link in gallery"), "visible"));
    await session.step(31, "When user hovers over \"Search in subfolders\" icon inside gallery toolbar", () => hoverOver(page, el("\"Search in subfolders\" icon inside gallery toolbar")), undefined, "It finds files in the folders inside it too");
    await session.step(33, "And user clicks on \"Search in subfolders\" icon inside gallery toolbar", () => clickOn(page, el("\"Search in subfolders\" icon inside gallery toolbar")), undefined, "Switched off, it looks in this folder only");
    await session.step(34, "Then aspirin-2d.sdf link in gallery should be absent", () => shouldBe(page, el("aspirin-2d.sdf link in gallery"), "absent"));
    await session.step(36, "When user clicks on \"Search in subfolders\" icon inside gallery toolbar", () => clickOn(page, el("\"Search in subfolders\" icon inside gallery toolbar")), undefined, "Switched on again, the subfolders' files are back");
    await session.step(37, "Then aspirin-2d.sdf link in gallery should be visible", () => shouldBe(page, el("aspirin-2d.sdf link in gallery"), "visible"));
    await session.step(39, "When user double-clicks on aspirin-2d.sdf link in gallery", () => doubleClickOn(page, el("aspirin-2d.sdf link in gallery")), undefined, "Double-click a file to open it");
    await session.step(40, "Then the table should have 1 row", () => rowCount(page, 1));
    await session.step(41, "When user hovers over grid", () => hoverOver(page, el("grid")));
    await session.step(42, "Then no errors should have been logged", () => noErrors(page));
  });
});
