/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/trellis-plot/trellis-plot-layout-and-chrome.feature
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
import {clickOn, shouldBe, shouldContainText, shouldHaveText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {autostartsCompleted, openDataset} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewerWith, clickArea, closeContextMenu, hasArea, hasNoArea, hoverArea, menuLists, noErrors, pickFromAreaContextMenu, pickFromContextMenu, propertyShouldBe, readingIs, readingReads, resizeTo, restoreSize, rightClickArea, setProperties, setProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {areaLies, cellsWideTall} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {ds, el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Trellis plot layout, chrome and menus", () => {
  const session = feature(test, "features/viewers/trellis-plot/trellis-plot-layout-and-chrome.feature", import.meta.url);
  test("Trellis plot layout, chrome and menus", {tag: ["@journey", "@viewers", "@realizes:viewers.trellis-plot"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 4, page);
    await session.step(8, "Given user is logged in", () => loggedIn(page));
    await session.step(9, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(10, "And user adds a trellis plot viewer with:", () => addViewerWith(page, "trellis plot", [["X Column Names","SEX"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"]]), [["X Column Names","SEX"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"]]);
    await session.step(14, "Then the \"cells\" reading of trellis plot viewer should be 8", () => readingIs(page, "cells", el("trellis plot viewer"), 8));
    await run.scenario("A one-column split lays out tiles Tiles Per Row wide, padded to a full row, and Tiles off gives one band", async () => {
      await session.step(17, "When user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["X Column Names","DIS_POP"],["Y Column Names",""],["Pack Categories","false"]]), [["X Column Names","DIS_POP"],["Y Column Names",""],["Pack Categories","false"]]);
      await session.step(21, "Then \"Tiles Per Row\" property of trellis plot viewer should be \"4\"", () => propertyShouldBe(page, "Tiles Per Row", el("trellis plot viewer"), "4"));
      await session.step(22, "And the cells of trellis plot viewer should be 4 wide and 2 tall", () => cellsWideTall(page, el("trellis plot viewer"), 4, 2));
      await session.step(23, "And the \"cells drawn\" reading of trellis plot viewer should be 6", () => readingIs(page, "cells drawn", el("trellis plot viewer"), 6));
      await session.step(24, "And the \"blank cells\" reading of trellis plot viewer should be 1", () => readingIs(page, "blank cells", el("trellis plot viewer"), 1));
      await session.step(25, "And the \"distinct cell signatures\" reading of trellis plot viewer should be 6", () => readingIs(page, "distinct cell signatures", el("trellis plot viewer"), 6));
      await session.step(26, "And trellis plot viewer should have a \"title UC\" area", () => hasArea(page, el("trellis plot viewer"), "title UC"));
      await session.step(27, "When user sets \"Tiles Per Row\" property of trellis plot viewer to \"1\"", () => setProperty(page, "Tiles Per Row", el("trellis plot viewer"), "1"));
      await session.step(28, "Then the cells of trellis plot viewer should be 1 wide and 5 tall", () => cellsWideTall(page, el("trellis plot viewer"), 1, 5));
      await session.step(29, "And trellis plot viewer should not have a \"cell UC\" area", () => hasNoArea(page, el("trellis plot viewer"), "cell UC"));
      await session.step(30, "When user sets \"Tiles Per Row\" property of trellis plot viewer to \"3\"", () => setProperty(page, "Tiles Per Row", el("trellis plot viewer"), "3"));
      await session.step(31, "Then the cells of trellis plot viewer should be 3 wide and 2 tall", () => cellsWideTall(page, el("trellis plot viewer"), 3, 2));
      await session.step(32, "And the \"cells drawn\" reading of trellis plot viewer should be 6", () => readingIs(page, "cells drawn", el("trellis plot viewer"), 6));
      await session.step(33, "When user sets \"Tiles\" property of trellis plot viewer to \"false\"", () => setProperty(page, "Tiles", el("trellis plot viewer"), "false"));
      await session.step(34, "Then the cells of trellis plot viewer should be 5 wide and 1 tall", () => cellsWideTall(page, el("trellis plot viewer"), 5, 1));
      await session.step(35, "And the \"blank cells\" reading of trellis plot viewer should be 0", () => readingIs(page, "blank cells", el("trellis plot viewer"), 0));
      await session.step(36, "When user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["Tiles","true"],["Tiles Per Row","4"],["X Column Names","SEX"],["Y Column Names","RACE"],["Pack Categories","true"]]), [["Tiles","true"],["Tiles Per Row","4"],["X Column Names","SEX"],["Y Column Names","RACE"],["Pack Categories","true"]]);
      await session.step(42, "Then the cells of trellis plot viewer should be 2 wide and 4 tall", () => cellsWideTall(page, el("trellis plot viewer"), 2, 4));
      await session.step(43, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Auto Layout drops the control panel and each strip on its own threshold, keeps the labels, and clicks still land; the strips leave and come back without touching the type", async () => {
      await session.step(46, "When user resizes trellis plot viewer to 900 by 280", () => resizeTo(page, el("trellis plot viewer"), 900, 280));
      await session.step(47, "Then trellis plot viewer should not have a \"control panel\" area", () => hasNoArea(page, el("trellis plot viewer"), "control panel"));
      await session.step(48, "And \"Show Control Panel\" property of trellis plot viewer should be \"true\"", () => propertyShouldBe(page, "Show Control Panel", el("trellis plot viewer"), "true"));
      await session.step(49, "When user resizes trellis plot viewer to 240 by 400", () => resizeTo(page, el("trellis plot viewer"), 240, 400));
      await session.step(50, "Then trellis plot viewer should not have an \"x selectors\" area", () => hasNoArea(page, el("trellis plot viewer"), "x selectors"));
      await session.step(51, "And trellis plot viewer should have a \"y selectors\" area", () => hasArea(page, el("trellis plot viewer"), "y selectors"));
      await session.step(52, "When user resizes trellis plot viewer to 900 by 200", () => resizeTo(page, el("trellis plot viewer"), 900, 200));
      await session.step(53, "Then the \"x labels shown\" reading of trellis plot viewer should be 2", () => readingIs(page, "x labels shown", el("trellis plot viewer"), 2));
      await session.step(54, "And the \"y labels shown\" reading of trellis plot viewer should be 4", () => readingIs(page, "y labels shown", el("trellis plot viewer"), 4));
      await session.step(55, "And trellis plot viewer should have an \"x selectors\" area", () => hasArea(page, el("trellis plot viewer"), "x selectors"));
      await session.step(56, "And trellis plot viewer should not have a \"y selectors\" area", () => hasNoArea(page, el("trellis plot viewer"), "y selectors"));
      await session.step(57, "When user clicks on the \"cell M | Caucasian\" area of trellis plot viewer", () => clickArea(page, "cell M | Caucasian", el("trellis plot viewer")));
      await session.step(58, "Then the \"current cell\" reading of trellis plot viewer should be \"M | Caucasian\"", () => readingReads(page, "current cell", el("trellis plot viewer"), "M | Caucasian"));
      await session.step(59, "When user resizes trellis plot viewer to 400 by 180", () => resizeTo(page, el("trellis plot viewer"), 400, 180));
      await session.step(60, "And user clicks on the \"cell F | Other\" area of trellis plot viewer", () => clickArea(page, "cell F | Other", el("trellis plot viewer")));
      await session.step(61, "Then the \"current cell\" reading of trellis plot viewer should be \"F | Other\"", () => readingReads(page, "current cell", el("trellis plot viewer"), "F | Other"));
      await session.step(62, "And the \"y labels shown\" reading of trellis plot viewer should be 4", () => readingIs(page, "y labels shown", el("trellis plot viewer"), 4));
      await session.step(63, "When user sets \"Auto Layout\" property of trellis plot viewer to \"false\"", () => setProperty(page, "Auto Layout", el("trellis plot viewer"), "false"));
      await session.step(64, "And user resizes trellis plot viewer to 900 by 280", () => resizeTo(page, el("trellis plot viewer"), 900, 280));
      await session.step(65, "Then trellis plot viewer should have a \"control panel\" area", () => hasArea(page, el("trellis plot viewer"), "control panel"));
      await session.step(66, "When user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["Auto Layout","true"],["Show X Selectors","false"],["Show Y Selectors","false"],["Show Control Panel","false"]]), [["Auto Layout","true"],["Show X Selectors","false"],["Show Y Selectors","false"],["Show Control Panel","false"]]);
      await session.step(71, "And user restores the size of trellis plot viewer", () => restoreSize(page, el("trellis plot viewer")));
      await session.step(72, "Then trellis plot viewer should not have an \"x selector 1\" area", () => hasNoArea(page, el("trellis plot viewer"), "x selector 1"));
      await session.step(73, "And trellis plot viewer should not have a \"y selectors\" area", () => hasNoArea(page, el("trellis plot viewer"), "y selectors"));
      await session.step(74, "And trellis plot viewer should not have a \"control panel\" area", () => hasNoArea(page, el("trellis plot viewer"), "control panel"));
      await session.step(75, "And the \"inner viewer type\" reading of trellis plot viewer should be \"Scatter plot\"", () => readingReads(page, "inner viewer type", el("trellis plot viewer"), "Scatter plot"));
      await session.step(76, "When user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["Show Y Selectors","true"],["Show Control Panel","true"]]), [["Show Y Selectors","true"],["Show Control Panel","true"]]);
      await session.step(79, "And user resizes trellis plot viewer to 240 by 240", () => resizeTo(page, el("trellis plot viewer"), 240, 240));
      await session.step(80, "Then trellis plot viewer should not have a \"y selector 1\" area", () => hasNoArea(page, el("trellis plot viewer"), "y selector 1"));
      await session.step(81, "When user restores the size of trellis plot viewer", () => restoreSize(page, el("trellis plot viewer")));
      await session.step(82, "Then trellis plot viewer should have a \"y selector 1\" area", () => hasArea(page, el("trellis plot viewer"), "y selector 1"));
      await session.step(83, "And trellis plot viewer should have a \"control panel\" area", () => hasArea(page, el("trellis plot viewer"), "control panel"));
      await session.step(84, "And trellis plot viewer should not have an \"x selector 1\" area", () => hasNoArea(page, el("trellis plot viewer"), "x selector 1"));
      await session.step(85, "When user sets \"Show X Selectors\" property of trellis plot viewer to \"true\"", () => setProperty(page, "Show X Selectors", el("trellis plot viewer"), "true"));
      await session.step(86, "Then trellis plot viewer should have an \"x selector 1\" area", () => hasArea(page, el("trellis plot viewer"), "x selector 1"));
      await session.step(87, "And the \"x selectors\" area of trellis plot viewer should lie below the \"x labels\" area", () => areaLies(page, "x selectors", el("trellis plot viewer"), "below", "x labels"));
      await session.step(88, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The title and the description take each of the four slots", async () => {
      await session.step(91, "When user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["Show Title","true"],["Title","Demographics"],["Description","By race and sex"],["Description Visibility Mode","Always"],["Description Position","Top"]]), [["Show Title","true"],["Title","Demographics"],["Description","By race and sex"],["Description Visibility Mode","Always"],["Description Position","Top"]]);
      await session.step(97, "Then title of trellis plot viewer should have text \"Demographics\"", () => shouldHaveText(page, el("title of trellis plot viewer"), "Demographics"));
      await session.step(98, "And description of trellis plot viewer should have text \"By race and sex\"", () => shouldHaveText(page, el("description of trellis plot viewer"), "By race and sex"));
      await session.step(99, "And the \"description slot\" reading of trellis plot viewer should be \"top\"", () => readingReads(page, "description slot", el("trellis plot viewer"), "top"));
      await session.step(100, "When user sets \"Description Position\" property of trellis plot viewer to \"Bottom\"", () => setProperty(page, "Description Position", el("trellis plot viewer"), "Bottom"));
      await session.step(101, "Then the \"description slot\" reading of trellis plot viewer should be \"bottom\"", () => readingReads(page, "description slot", el("trellis plot viewer"), "bottom"));
      await session.step(102, "When user sets \"Description Position\" property of trellis plot viewer to \"Left\"", () => setProperty(page, "Description Position", el("trellis plot viewer"), "Left"));
      await session.step(103, "Then the \"description slot\" reading of trellis plot viewer should be \"left\"", () => readingReads(page, "description slot", el("trellis plot viewer"), "left"));
      await session.step(104, "When user sets \"Description Position\" property of trellis plot viewer to \"Right\"", () => setProperty(page, "Description Position", el("trellis plot viewer"), "Right"));
      await session.step(105, "Then the \"description slot\" reading of trellis plot viewer should be \"right\"", () => readingReads(page, "description slot", el("trellis plot viewer"), "right"));
      await session.step(106, "When user sets \"Description Visibility Mode\" property of trellis plot viewer to \"Never\"", () => setProperty(page, "Description Visibility Mode", el("trellis plot viewer"), "Never"));
      await session.step(107, "Then description of trellis plot viewer should be absent", () => shouldBe(page, el("description of trellis plot viewer"), "absent"));
      await session.step(108, "When user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["Title",""],["Description",""],["Description Visibility Mode","Auto"],["Description Position","Top"]]), [["Title",""],["Description",""],["Description Visibility Mode","Auto"],["Description Position","Top"]]);
      await session.step(113, "Then the \"description slot\" reading of trellis plot viewer should be \"\"", () => readingReads(page, "description slot", el("trellis plot viewer"), ""));
      await session.step(114, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The trellis menu opens from every part, painted labels and glyphs included, holds the inner viewer's group, sets On Click, and To Script prints the call", async () => {
      await session.step(117, "When user right-clicks on the \"cell body F | Caucasian\" area of trellis plot viewer", () => rightClickArea(page, "cell body F | Caucasian", el("trellis plot viewer")));
      await session.step(118, "Then the open menu should list \"Scatter plot > Lasso Tool\"", () => menuLists(page, "Scatter plot > Lasso Tool"));
      await session.step(119, "And the open menu should list \"Scatter plot > Markers\"", () => menuLists(page, "Scatter plot > Markers"));
      await session.step(120, "And the open menu should list \"Reset View\"", () => menuLists(page, "Reset View"));
      await session.step(121, "When user closes the context menu", () => closeContextMenu(page));
      await session.step(122, "And user right-clicks on the \"x label F\" area of trellis plot viewer", () => rightClickArea(page, "x label F", el("trellis plot viewer")));
      await session.step(123, "Then the open menu should list \"Pick Up / Apply\"", () => menuLists(page, "Pick Up / Apply"));
      await session.step(124, "And the open menu should list \"Scatter plot > Selection\"", () => menuLists(page, "Scatter plot > Selection"));
      await session.step(125, "When user closes the context menu", () => closeContextMenu(page));
      await session.step(126, "And user hovers over the \"x label F\" area of trellis plot viewer", () => hoverArea(page, "x label F", el("trellis plot viewer")));
      await session.step(127, "And user right-clicks on the \"x plus\" area of trellis plot viewer", () => rightClickArea(page, "x plus", el("trellis plot viewer")));
      await session.step(128, "Then the open menu should list \"Reset View\"", () => menuLists(page, "Reset View"));
      await session.step(129, "When user closes the context menu", () => closeContextMenu(page));
      await session.step(130, "And user right-clicks on the \"control panel\" area of trellis plot viewer", () => rightClickArea(page, "control panel", el("trellis plot viewer")));
      await session.step(131, "Then the open menu should list \"Properties...\"", () => menuLists(page, "Properties..."));
      await session.step(132, "When user closes the context menu", () => closeContextMenu(page));
      await session.step(133, "And user picks \"On Click > Select\" from the context menu of the \"cell body F | Caucasian\" area of trellis plot viewer", () => pickFromAreaContextMenu(page, "On Click > Select", "cell body F | Caucasian", el("trellis plot viewer")));
      await session.step(134, "Then \"On Click\" property of trellis plot viewer should be \"Select\"", () => propertyShouldBe(page, "On Click", el("trellis plot viewer"), "Select"));
      await session.step(135, "And the \"cells inert\" reading of trellis plot viewer should be \"true\"", () => readingReads(page, "cells inert", el("trellis plot viewer"), "true"));
      await session.step(136, "When user closes the context menu", () => closeContextMenu(page));
      await session.step(137, "And user sets \"On Click\" property of trellis plot viewer to \"None\"", () => setProperty(page, "On Click", el("trellis plot viewer"), "None"));
      await session.step(138, "Given the package autostarts have completed", () => autostartsCompleted(page));
      await session.step(139, "When user picks \"To Script > To JavaScript\" from the context menu of trellis plot viewer", () => pickFromContextMenu(page, "To Script > To JavaScript", el("trellis plot viewer")));
      await session.step(140, "Then balloon should contain text \"addViewer\"", () => shouldContainText(page, el("balloon"), "addViewer"));
      await session.step(141, "And balloon should contain text \"Trellis\"", () => shouldContainText(page, el("balloon"), "Trellis"));
      await session.step(142, "When user clicks on balloon", () => clickOn(page, el("balloon")));
      await session.step(143, "Then balloon should be absent", () => shouldBe(page, el("balloon"), "absent"));
      await session.step(144, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
