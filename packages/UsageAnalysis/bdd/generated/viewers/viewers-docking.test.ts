/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/viewers-docking.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.chrome]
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
import {fileMatchingDownloaded, shouldBe, watchDownloads} from '@datagrok-libraries/bdd/bindings/common/steps';
import {pickFromTopMenu} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {closeAllViews, openDataset, viewHoldsViewers} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewer, loadLayout, noErrors, saveLayoutToServer} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {dockBesideViewer, dockToViewEdge, dockedAtViewEdge, dockedBeside, dockedInCorner, notDockedAtViewEdge, notDockedBeside} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Docking viewers by their title bars", () => {
  const session = feature(test, "features/viewers/viewers-docking.feature", import.meta.url);
  test("A viewer dropped at the left edge of the view docks along the whole edge", {tag: ["@viewers", "@realizes:viewers.chrome"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(26, "Given user is logged in", () => loggedIn(page));
    await session.step(27, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(28, "And user adds a scatter plot viewer", () => addViewer(page, "scatter plot"));
    await session.step(29, "And user adds a histogram viewer", () => addViewer(page, "histogram"));
    await session.step(30, "And user adds a bar chart viewer", () => addViewer(page, "bar chart"));
    await session.step(31, "Then the current view should hold at least 3 viewers", () => viewHoldsViewers(page, 3));
    await session.step(34, "Then bar chart viewer should not be docked along the left edge of the view", () => notDockedAtViewEdge(page, el("bar chart viewer"), "left"));
    await session.step(35, "When user docks bar chart viewer to the left edge of the view", () => dockToViewEdge(page, el("bar chart viewer"), "left"));
    await session.step(36, "Then bar chart viewer should be docked along the left edge of the view", () => dockedAtViewEdge(page, el("bar chart viewer"), "left"));
    await session.step(37, "And histogram viewer should be visible", () => shouldBe(page, el("histogram viewer"), "visible"));
    await session.step(38, "And scatter plot viewer should be visible", () => shouldBe(page, el("scatter plot viewer"), "visible"));
    await session.step(39, "And no errors should have been logged", () => noErrors(page));
  });
  test("A viewer dropped at the bottom edge after the right edge was taken runs under all of them, and the arrangement downloads as a .layout file", {tag: ["@viewers", "@realizes:viewers.chrome"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(26, "Given user is logged in", () => loggedIn(page));
    await session.step(27, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(28, "And user adds a scatter plot viewer", () => addViewer(page, "scatter plot"));
    await session.step(29, "And user adds a histogram viewer", () => addViewer(page, "histogram"));
    await session.step(30, "And user adds a bar chart viewer", () => addViewer(page, "bar chart"));
    await session.step(31, "Then the current view should hold at least 3 viewers", () => viewHoldsViewers(page, 3));
    await session.step(42, "Then histogram viewer should not be docked along the right edge of the view", () => notDockedAtViewEdge(page, el("histogram viewer"), "right"));
    await session.step(43, "When user docks histogram viewer to the right edge of the view", () => dockToViewEdge(page, el("histogram viewer"), "right"));
    await session.step(44, "Then histogram viewer should be docked along the right edge of the view", () => dockedAtViewEdge(page, el("histogram viewer"), "right"));
    await session.step(45, "And bar chart viewer should not be docked along the bottom edge of the view", () => notDockedAtViewEdge(page, el("bar chart viewer"), "bottom"));
    await session.step(46, "When user docks bar chart viewer to the bottom edge of the view", () => dockToViewEdge(page, el("bar chart viewer"), "bottom"));
    await session.step(47, "Then bar chart viewer should be docked along the bottom edge of the view", () => dockedAtViewEdge(page, el("bar chart viewer"), "bottom"));
    await session.step(48, "And histogram viewer should not be docked along the right edge of the view", () => notDockedAtViewEdge(page, el("histogram viewer"), "right"));
    await session.step(49, "And histogram viewer should be docked in the top right corner of the view", () => dockedInCorner(page, el("histogram viewer"), "top", "right"));
    await session.step(50, "And scatter plot viewer should be visible", () => shouldBe(page, el("scatter plot viewer"), "visible"));
    await session.step(51, "Given user watches downloads", () => watchDownloads(page));
    await session.step(52, "When user picks \"View > Layout > Download\" from the top menu", () => pickFromTopMenu(page, "View > Layout > Download"));
    await session.step(53, "Then a file matching \"\\.layout$\" should have been downloaded", () => fileMatchingDownloaded(page, "\\.layout$"));
    await session.step(54, "And no errors should have been logged", () => noErrors(page));
  });
  test("A viewer dropped on a side of another viewer docks next to that viewer only", {tag: ["@viewers", "@realizes:viewers.chrome"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(26, "Given user is logged in", () => loggedIn(page));
    await session.step(27, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(28, "And user adds a scatter plot viewer", () => addViewer(page, "scatter plot"));
    await session.step(29, "And user adds a histogram viewer", () => addViewer(page, "histogram"));
    await session.step(30, "And user adds a bar chart viewer", () => addViewer(page, "bar chart"));
    await session.step(31, "Then the current view should hold at least 3 viewers", () => viewHoldsViewers(page, 3));
    await session.step(57, "Then histogram viewer should not be docked above scatter plot viewer", () => notDockedBeside(page, el("histogram viewer"), "above", el("scatter plot viewer")));
    await session.step(58, "When user docks histogram viewer to the top side of scatter plot viewer", () => dockBesideViewer(page, el("histogram viewer"), "top", el("scatter plot viewer")));
    await session.step(59, "Then histogram viewer should be docked above scatter plot viewer", () => dockedBeside(page, el("histogram viewer"), "above", el("scatter plot viewer")));
    await session.step(60, "And bar chart viewer should not be docked left-of scatter plot viewer", () => notDockedBeside(page, el("bar chart viewer"), "left-of", el("scatter plot viewer")));
    await session.step(61, "When user docks bar chart viewer to the left side of scatter plot viewer", () => dockBesideViewer(page, el("bar chart viewer"), "left", el("scatter plot viewer")));
    await session.step(62, "Then bar chart viewer should be docked left-of scatter plot viewer", () => dockedBeside(page, el("bar chart viewer"), "left-of", el("scatter plot viewer")));
    await session.step(63, "And no errors should have been logged", () => noErrors(page));
  });
  test("A docking arrangement comes back from a layout applied to the table opened anew", {tag: ["@viewers", "@realizes:viewers.chrome"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(26, "Given user is logged in", () => loggedIn(page));
    await session.step(27, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(28, "And user adds a scatter plot viewer", () => addViewer(page, "scatter plot"));
    await session.step(29, "And user adds a histogram viewer", () => addViewer(page, "histogram"));
    await session.step(30, "And user adds a bar chart viewer", () => addViewer(page, "bar chart"));
    await session.step(31, "Then the current view should hold at least 3 viewers", () => viewHoldsViewers(page, 3));
    await session.step(66, "When user docks histogram viewer to the right edge of the view", () => dockToViewEdge(page, el("histogram viewer"), "right"));
    await session.step(67, "Then bar chart viewer should not be docked below histogram viewer", () => notDockedBeside(page, el("bar chart viewer"), "below", el("histogram viewer")));
    await session.step(68, "When user docks bar chart viewer to the bottom side of histogram viewer", () => dockBesideViewer(page, el("bar chart viewer"), "bottom", el("histogram viewer")));
    await session.step(69, "Then bar chart viewer should be docked below histogram viewer", () => dockedBeside(page, el("bar chart viewer"), "below", el("histogram viewer")));
    await session.step(70, "When user saves the layout of the current table view to the server", () => saveLayoutToServer(page));
    await session.step(71, "And user closes all views", () => closeAllViews(page));
    await session.step(72, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(73, "And user loads the saved layout", () => loadLayout(page));
    await session.step(74, "Then scatter plot viewer should be visible", () => shouldBe(page, el("scatter plot viewer"), "visible"));
    await session.step(75, "And bar chart viewer should be docked below histogram viewer", () => dockedBeside(page, el("bar chart viewer"), "below", el("histogram viewer")));
    await session.step(76, "And no errors should have been logged", () => noErrors(page));
  });
});
