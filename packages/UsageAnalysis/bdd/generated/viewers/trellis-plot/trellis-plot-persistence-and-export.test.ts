/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/trellis-plot/trellis-plot-persistence-and-export.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.trellis-plot]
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
import {clickOn, clipboardImage, fileMatchingDownloaded, pressKey, pressKeyIn, selectIn, shouldBe, shouldHaveText, watchDownloads} from '@datagrok-libraries/bdd/bindings/common/steps';
import {clearSelection, noneSelected, selectAllRows, selectedRowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {closeAllViews, noProjectOnServer, openDataset, openProject, packageInstalled, saveAsProject} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewer, addViewerWith, boundTable, clickArea, dragAreaBy, hasArea, hasNoArea, loadLayout, noBalloons, noErrors, pickFromAreaContextMenu, propertiesShouldBe, propertyShouldBe, readingIs, readingReads, saveLayoutToServer, setProperties, setProperty, showsRows, viewerCount} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {cellsWideTall, pickFromViewerMenu, pickInnerViewer} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {ds, el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Trellis plot persistence, undo, Pick Up / Apply, another table and export", () => {
  const session = feature(test, "features/viewers/trellis-plot/trellis-plot-persistence-and-export.feature", import.meta.url);
  test("Trellis plot persistence, undo, Pick Up / Apply, another table and export", {tag: ["@journey", "@viewers", "@realizes:viewers.trellis-plot"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 7, page);
    await session.step(8, "Given user is logged in", () => loggedIn(page));
    await session.step(9, "And no project named \"bdd-trellis-plot, bdd-trellis-selected, bdd-trellis-empty\" is on the server", () => noProjectOnServer(page, "bdd-trellis-plot, bdd-trellis-selected, bdd-trellis-empty"));
    await run.scenario("Two trellises keep their own settings through one layout", async () => {
      await session.step(12, "Given user closes all views", () => closeAllViews(page));
      await session.step(13, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
      await session.step(14, "And user adds a trellis plot viewer with:", () => addViewerWith(page, "trellis plot", [["X Column Names","SEX, CONTROL"],["Y Column Names","RACE"],["Viewer Type","Pie chart"]]), [["X Column Names","SEX, CONTROL"],["Y Column Names","RACE"],["Viewer Type","Pie chart"]]);
      await session.step(18, "And user adds a trellis plot viewer", () => addViewer(page, "trellis plot"));
      await session.step(19, "When user sets properties of second trellis plot viewer:", () => setProperties(page, el("second trellis plot viewer"), [["X Column Names","RACE"],["Y Column Names","SEX"],["Viewer Type","Bar chart"]]), [["X Column Names","RACE"],["Y Column Names","SEX"],["Viewer Type","Bar chart"]]);
      await session.step(23, "And user saves the layout of the current table view to the server", () => saveLayoutToServer(page));
      await session.step(24, "And user adds a scatter plot viewer", () => addViewer(page, "scatter plot"));
      await session.step(25, "And user loads the saved layout", () => loadLayout(page));
      await session.step(26, "Then scatter plot viewer should be absent", () => shouldBe(page, el("scatter plot viewer"), "absent"));
      await session.step(27, "And the open tableview should have 2 trellis plot viewers", () => viewerCount(page, 2, "trellis plot"));
      await session.step(28, "And properties of first trellis plot viewer should be:", () => propertiesShouldBe(page, el("first trellis plot viewer"), [["X Column Names","SEX, CONTROL"],["Y Column Names","RACE"],["Viewer Type","Pie chart"]]), [["X Column Names","SEX, CONTROL"],["Y Column Names","RACE"],["Viewer Type","Pie chart"]]);
      await session.step(32, "And properties of second trellis plot viewer should be:", () => propertiesShouldBe(page, el("second trellis plot viewer"), [["X Column Names","RACE"],["Y Column Names","SEX"],["Viewer Type","Bar chart"]]), [["X Column Names","RACE"],["Y Column Names","SEX"],["Viewer Type","Bar chart"]]);
      await session.step(36, "And the \"cells drawn\" reading of second trellis plot viewer should be 8", () => readingIs(page, "cells drawn", el("second trellis plot viewer"), 8));
      await session.step(37, "When user sets \"Viewer Type\" property of first trellis plot viewer to \"Histogram\"", () => setProperty(page, "Viewer Type", el("first trellis plot viewer"), "Histogram"));
      await session.step(38, "Then the \"inner viewer type\" reading of first trellis plot viewer should be \"Histogram\"", () => readingReads(page, "inner viewer type", el("first trellis plot viewer"), "Histogram"));
      await session.step(39, "And the \"inner viewer type\" reading of second trellis plot viewer should be \"Bar chart\"", () => readingReads(page, "inner viewer type", el("second trellis plot viewer"), "Bar chart"));
      await session.step(40, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A project brings back the split, the inner type, the row source and the window the user scrolled to", async () => {
      await session.step(43, "Given user closes all views", () => closeAllViews(page));
      await session.step(44, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
      await session.step(45, "And user adds a trellis plot viewer with:", () => addViewerWith(page, "trellis plot", [["X Column Names","SEX, DIS_POP"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"],["Row Source","All"]]), [["X Column Names","SEX, DIS_POP"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"],["Row Source","All"]]);
      await session.step(50, "When user drags the \"x scroll handle\" area of trellis plot viewer by 200 pixels to the right", () => dragAreaBy(page, "x scroll handle", el("trellis plot viewer"), 200, "right"));
      await session.step(51, "Then trellis plot viewer should have an \"x label M\" area", () => hasArea(page, el("trellis plot viewer"), "x label M"));
      await session.step(52, "When user saves the current view as project \"bdd-trellis-plot\"", () => saveAsProject(page, "bdd-trellis-plot"));
      await session.step(53, "And user closes all views", () => closeAllViews(page));
      await session.step(54, "And user opens the \"bdd-trellis-plot\" project", () => openProject(page, "bdd-trellis-plot"));
      await session.step(55, "Then the open tableview should have 1 trellis plot viewer", () => viewerCount(page, 1, "trellis plot"));
      await session.step(56, "And properties of trellis plot viewer should be:", () => propertiesShouldBe(page, el("trellis plot viewer"), [["X Column Names","SEX, DIS_POP"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"],["Row Source","All"]]), [["X Column Names","SEX, DIS_POP"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"],["Row Source","All"]]);
      await session.step(61, "And the cells of trellis plot viewer should be 5 wide and 4 tall", () => cellsWideTall(page, el("trellis plot viewer"), 5, 4));
      await session.step(62, "And trellis plot viewer should have an \"x label M\" area", () => hasArea(page, el("trellis plot viewer"), "x label M"));
      await session.step(63, "And trellis plot viewer should show 1000 rows", () => showsRows(page, el("trellis plot viewer"), 1000));
      await session.step(64, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A trellis on Row Source Selected comes back from a project alive, its selection not restored, and so does one saved with nothing selected", async () => {
      await session.step(67, "Given user closes all views", () => closeAllViews(page));
      await session.step(68, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
      await session.step(69, "And user adds a trellis plot viewer with:", () => addViewerWith(page, "trellis plot", [["X Column Names","SEX, CONTROL"],["Y Column Names","RACE"],["Viewer Type","Pie chart"],["On Click","Select"]]), [["X Column Names","SEX, CONTROL"],["Y Column Names","RACE"],["Viewer Type","Pie chart"],["On Click","Select"]]);
      await session.step(74, "When user clicks on the \"cell F, false | Caucasian\" area of trellis plot viewer", () => clickArea(page, "cell F, false | Caucasian", el("trellis plot viewer")));
      await session.step(75, "And user sets \"Row Source\" property of trellis plot viewer to \"Selected\"", () => setProperty(page, "Row Source", el("trellis plot viewer"), "Selected"));
      await session.step(76, "Then 475 rows should be selected", () => selectedRowCount(page, 475));
      await session.step(77, "And trellis plot viewer should show 475 rows", () => showsRows(page, el("trellis plot viewer"), 475));
      await session.step(78, "When user saves the current view as project \"bdd-trellis-selected\"", () => saveAsProject(page, "bdd-trellis-selected"));
      await session.step(79, "And user closes all views", () => closeAllViews(page));
      await session.step(80, "And user opens the \"bdd-trellis-selected\" project", () => openProject(page, "bdd-trellis-selected"));
      await session.step(81, "Then properties of trellis plot viewer should be:", () => propertiesShouldBe(page, el("trellis plot viewer"), [["On Click","Select"],["Row Source","Selected"]]), [["On Click","Select"],["Row Source","Selected"]]);
      await session.step(84, "And no rows should be selected", () => noneSelected(page));
      await session.step(85, "And trellis plot viewer should show 0 rows", () => showsRows(page, el("trellis plot viewer"), 0));
      await session.step(86, "When user saves the current view as project \"bdd-trellis-empty\"", () => saveAsProject(page, "bdd-trellis-empty"));
      await session.step(87, "And user closes all views", () => closeAllViews(page));
      await session.step(88, "And user opens the \"bdd-trellis-empty\" project", () => openProject(page, "bdd-trellis-empty"));
      await session.step(89, "Then \"Row Source\" property of trellis plot viewer should be \"Selected\"", () => propertyShouldBe(page, "Row Source", el("trellis plot viewer"), "Selected"));
      await session.step(90, "And trellis plot viewer should show 0 rows", () => showsRows(page, el("trellis plot viewer"), 0));
      await session.step(91, "When user selects all rows", () => selectAllRows(page));
      await session.step(92, "Then trellis plot viewer should show 1000 rows", () => showsRows(page, el("trellis plot viewer"), 1000));
      await session.step(93, "And the \"cells\" reading of trellis plot viewer should be 16", () => readingIs(page, "cells", el("trellis plot viewer"), 16));
      await session.step(94, "When user clears the row selection", () => clearSelection(page));
      await session.step(95, "And user sets \"Row Source\" property of trellis plot viewer to \"All\"", () => setProperty(page, "Row Source", el("trellis plot viewer"), "All"));
      await session.step(96, "Then trellis plot viewer should show 1000 rows", () => showsRows(page, el("trellis plot viewer"), 1000));
      await session.step(97, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(98, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Undo brings the closed trellis back and redo closes it again, twice in a row", async () => {
      await session.step(101, "Given user closes all views", () => closeAllViews(page));
      await session.step(102, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
      await session.step(103, "And user adds a trellis plot viewer with:", () => addViewerWith(page, "trellis plot", [["X Column Names","SEX"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"]]), [["X Column Names","SEX"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"]]);
      await session.step(107, "When user clicks on close icon of trellis plot viewer", () => clickOn(page, el("close icon of trellis plot viewer")));
      await session.step(108, "Then the open tableview should have 0 trellis plot viewers", () => viewerCount(page, 0, "trellis plot"));
      await session.step(109, "When user presses Control+Z", () => pressKey(page, "Control+Z"));
      await session.step(110, "Then the open tableview should have 1 trellis plot viewer", () => viewerCount(page, 1, "trellis plot"));
      await session.step(111, "And the \"cells drawn\" reading of trellis plot viewer should be 8", () => readingIs(page, "cells drawn", el("trellis plot viewer"), 8));
      await session.step(112, "When user presses Control+Shift+Z", () => pressKey(page, "Control+Shift+Z"));
      await session.step(113, "Then the open tableview should have 0 trellis plot viewers", () => viewerCount(page, 0, "trellis plot"));
      await session.step(114, "When user presses Control+Z", () => pressKey(page, "Control+Z"));
      await session.step(115, "Then the \"cells drawn\" reading of trellis plot viewer should be 8", () => readingIs(page, "cells drawn", el("trellis plot viewer"), 8));
      await session.step(116, "When user presses Control+Shift+Z", () => pressKey(page, "Control+Shift+Z"));
      await session.step(117, "Then the open tableview should have 0 trellis plot viewers", () => viewerCount(page, 0, "trellis plot"));
      await session.step(118, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(119, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Pick Up / Apply carries the Y split, the inner viewer, the legend and the title, and later changes stay apart", async () => {
      await session.step(122, "Given user closes all views", () => closeAllViews(page));
      await session.step(123, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
      await session.step(124, "And user adds a trellis plot viewer", () => addViewer(page, "trellis plot"));
      await session.step(125, "And user adds a trellis plot viewer", () => addViewer(page, "trellis plot"));
      await session.step(126, "When user sets properties of first trellis plot viewer:", () => setProperties(page, el("first trellis plot viewer"), [["Y Column Names","DIS_POP"],["Viewer Type","Bar chart"],["Legend Visibility","Always"],["Legend Position","Left"],["Show Title","true"],["Title","First"]]), [["Y Column Names","DIS_POP"],["Viewer Type","Bar chart"],["Legend Visibility","Always"],["Legend Position","Left"],["Show Title","true"],["Title","First"]]);
      await session.step(133, "Then second trellis plot viewer should not have a \"y label RA\" area", () => hasNoArea(page, el("second trellis plot viewer"), "y label RA"));
      await session.step(134, "When user picks \"Pick Up / Apply > Pick Up\" from the viewer menu of first trellis plot viewer", () => pickFromViewerMenu(page, "Pick Up / Apply > Pick Up", el("first trellis plot viewer")));
      await session.step(135, "And user picks \"Pick Up / Apply > Apply\" from the viewer menu of second trellis plot viewer", () => pickFromViewerMenu(page, "Pick Up / Apply > Apply", el("second trellis plot viewer")));
      await session.step(136, "Then properties of second trellis plot viewer should be:", () => propertiesShouldBe(page, el("second trellis plot viewer"), [["Y Column Names","DIS_POP"],["Viewer Type","Bar chart"],["Legend Position","Left"]]), [["Y Column Names","DIS_POP"],["Viewer Type","Bar chart"],["Legend Position","Left"]]);
      await session.step(140, "And second trellis plot viewer should have a \"y label RA\" area", () => hasArea(page, el("second trellis plot viewer"), "y label RA"));
      await session.step(141, "And title of second trellis plot viewer should have text \"First\"", () => shouldHaveText(page, el("title of second trellis plot viewer"), "First"));
      await session.step(142, "When user sets \"Y Column Names\" property of first trellis plot viewer to \"RACE\"", () => setProperty(page, "Y Column Names", el("first trellis plot viewer"), "RACE"));
      await session.step(143, "Then the \"y categories\" reading of first trellis plot viewer should be 4", () => readingIs(page, "y categories", el("first trellis plot viewer"), 4));
      await session.step(144, "And the \"y categories\" reading of second trellis plot viewer should be 6", () => readingIs(page, "y categories", el("second trellis plot viewer"), 6));
      await session.step(145, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("General > Save as PNG and Control+C give the trellis picture", async () => {
      await session.step(148, "Given user closes all views", () => closeAllViews(page));
      await session.step(149, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
      await session.step(150, "And user adds a trellis plot viewer with:", () => addViewerWith(page, "trellis plot", [["X Column Names","SEX"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"]]), [["X Column Names","SEX"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"]]);
      await session.step(154, "And user watches downloads", () => watchDownloads(page));
      await session.step(155, "When user picks \"General > Save as PNG\" from the context menu of the \"cell body F | Caucasian\" area of trellis plot viewer", () => pickFromAreaContextMenu(page, "General > Save as PNG", "cell body F | Caucasian", el("trellis plot viewer")));
      await session.step(156, "Then a file matching \"trellis_plot\\.png$\" should have been downloaded", () => fileMatchingDownloaded(page, "trellis_plot\\.png$"));
      await session.step(157, "When user clicks on the \"cell M | Asian\" area of trellis plot viewer", () => clickArea(page, "cell M | Asian", el("trellis plot viewer")));
      await session.step(158, "And user presses Control+C in trellis plot viewer", () => pressKeyIn(page, "Control+C", el("trellis plot viewer")));
      await session.step(159, "Then the clipboard should hold a PNG image of at least 20000 bytes", () => clipboardImage(page, 20000));
    });
    await run.scenario("Set to another table in the context panel, the trellis works on it with the Multi Curve viewer inside, and set back it draws its grid", async () => {
      await session.step(162, "Given the \"Curves\" package is installed", () => packageInstalled(page, "Curves"));
      await session.step(163, "And user closes all views", () => closeAllViews(page));
      await session.step(164, "And user opens curves dataset", () => openDataset(page, ds("curves")));
      await session.step(165, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
      await session.step(166, "And user adds a trellis plot viewer with:", () => addViewerWith(page, "trellis plot", [["X Column Names","SEX"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"]]), [["X Column Names","SEX"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"]]);
      await session.step(170, "When user clicks on settings icon of trellis plot viewer", () => clickOn(page, el("settings icon of trellis plot viewer")));
      await session.step(171, "And user selects \"curves\" in \"Table\" property in context panel", () => selectIn(page, "curves", el("\"Table\" property in context panel")));
      await session.step(172, "Then trellis plot viewer should be bound to table \"curves\"", () => boundTable(page, el("trellis plot viewer"), "curves"));
      await session.step(173, "And the \"table rows\" reading of trellis plot viewer should be 30", () => readingIs(page, "table rows", el("trellis plot viewer"), 30));
      await session.step(174, "When user picks \"Curves\" in the viewer selector of trellis plot viewer", () => pickInnerViewer(page, "Curves", el("trellis plot viewer")));
      await session.step(175, "Then the \"inner viewer type\" reading of trellis plot viewer should be \"MultiCurveViewer\"", () => readingReads(page, "inner viewer type", el("trellis plot viewer"), "MultiCurveViewer"));
      await session.step(176, "And the \"cells drawn\" reading of trellis plot viewer should be 1", () => readingIs(page, "cells drawn", el("trellis plot viewer"), 1));
      await session.step(177, "And the \"blank cells\" reading of trellis plot viewer should be 0", () => readingIs(page, "blank cells", el("trellis plot viewer"), 0));
      await session.step(178, "When user selects \"demog-1000\" in \"Table\" property in context panel", () => selectIn(page, "demog-1000", el("\"Table\" property in context panel")));
      await session.step(179, "And user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["X Column Names","SEX"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"]]), [["X Column Names","SEX"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"]]);
      await session.step(183, "Then trellis plot viewer should be bound to table \"demog-1000\"", () => boundTable(page, el("trellis plot viewer"), "demog-1000"));
      await session.step(184, "And the \"cells\" reading of trellis plot viewer should be 8", () => readingIs(page, "cells", el("trellis plot viewer"), 8));
      await session.step(185, "And the \"rows shown\" reading of trellis plot viewer should be 1000", () => readingIs(page, "rows shown", el("trellis plot viewer"), 1000));
      await session.step(186, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
