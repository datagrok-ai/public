/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/trellis-plot/trellis-plot-axes-and-zoom.feature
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
import {shouldBe} from '@datagrok-libraries/bdd/bindings/common/steps';
import {addCategoricalFilter, filterPassesAll} from '@datagrok-libraries/bdd/bindings/platform/data';
import {openDataset} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewerWith, closeContextMenu, doubleClickArea, dragAreaBy, hasArea, hasNoArea, hoverArea, noErrors, pickFromAreaContextMenu, propertyShouldBe, readingAsRemembered, readingAtLeast, readingDiffers, readingIs, readingNotAsRemembered, readingSame, rememberReading, resizeTo, restoreSize, rightClickArea, setProperties, setProperty, wheelOverArea} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {areaLies, areaPlacedAsRemembered, cellsWideTall, pickInnerViewer, rememberAreaPlace, setInnerProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {ds, el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Trellis plot axes, global scale, range sliders and zoom", () => {
  const session = feature(test, "features/viewers/trellis-plot/trellis-plot-axes-and-zoom.feature", import.meta.url);
  test("Trellis plot axes, global scale, range sliders and zoom", {tag: ["@journey", "@viewers", "@realizes:viewers.trellis-plot", "@known-failure:150"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 5, page);
    await session.step(11, "Given user is logged in", () => loggedIn(page));
    await session.step(12, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(13, "And user adds a trellis plot viewer with:", () => addViewerWith(page, "trellis plot", [["X Column Names","SEX"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"]]), [["X Column Names","SEX"],["Y Column Names","RACE"],["Viewer Type","Scatter plot"]]);
    await session.step(17, "Then the \"cells\" reading of trellis plot viewer should be 8", () => readingIs(page, "cells", el("trellis plot viewer"), 8));
    await session.step(18, "And \"Global Scale\" property of trellis plot viewer should be \"false\"", () => propertyShouldBe(page, "Global Scale", el("trellis plot viewer"), "false"));
    await run.scenario("The axes need Global Scale, whose every flip redraws every cell; Always, Never and Auto, Show Range Sliders and Reset View obey it", async () => {
      await session.step(21, "When user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["Show X Axes","Always"],["Show Y Axes","Always"],["Show Range Sliders","true"]]), [["Show X Axes","Always"],["Show Y Axes","Always"],["Show Range Sliders","true"]]);
      await session.step(25, "Then trellis plot viewer should not have an \"x axis\" area", () => hasNoArea(page, el("trellis plot viewer"), "x axis"));
      await session.step(26, "And the \"y axis sliders\" reading of trellis plot viewer should be 0", () => readingIs(page, "y axis sliders", el("trellis plot viewer"), 0));
      await session.step(27, "When user sets \"Global Scale\" property of trellis plot viewer to \"true\"", () => setProperty(page, "Global Scale", el("trellis plot viewer"), "true"));
      await session.step(28, "Then the \"cell signature F | Caucasian\" reading of trellis plot viewer should differ from before", () => readingDiffers(page, "cell signature F | Caucasian", el("trellis plot viewer")));
      await session.step(29, "And the \"cell signature M | Asian\" reading of trellis plot viewer should differ from before", () => readingDiffers(page, "cell signature M | Asian", el("trellis plot viewer")));
      await session.step(30, "And trellis plot viewer should have an \"x axis cell 1\" area", () => hasArea(page, el("trellis plot viewer"), "x axis cell 1"));
      await session.step(31, "And trellis plot viewer should have a \"y axis\" area", () => hasArea(page, el("trellis plot viewer"), "y axis"));
      await session.step(32, "And the \"x axis sliders\" reading of trellis plot viewer should be 3", () => readingIs(page, "x axis sliders", el("trellis plot viewer"), 3));
      await session.step(33, "And the \"y axis sliders\" reading of trellis plot viewer should be 5", () => readingIs(page, "y axis sliders", el("trellis plot viewer"), 5));
      await session.step(34, "When user sets \"Global Scale\" property of trellis plot viewer to \"false\"", () => setProperty(page, "Global Scale", el("trellis plot viewer"), "false"));
      await session.step(35, "Then the \"cell signature F | Caucasian\" reading of trellis plot viewer should differ from before", () => readingDiffers(page, "cell signature F | Caucasian", el("trellis plot viewer")));
      await session.step(36, "And trellis plot viewer should not have an \"x axis\" area", () => hasNoArea(page, el("trellis plot viewer"), "x axis"));
      await session.step(37, "When user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["Global Scale","true"],["Show X Axes","Never"],["Show Y Axes","Never"]]), [["Global Scale","true"],["Show X Axes","Never"],["Show Y Axes","Never"]]);
      await session.step(41, "Then trellis plot viewer should not have a \"y axis\" area", () => hasNoArea(page, el("trellis plot viewer"), "y axis"));
      await session.step(42, "And the \"x axis sliders\" reading of trellis plot viewer should be 0", () => readingIs(page, "x axis sliders", el("trellis plot viewer"), 0));
      await session.step(43, "When user right-clicks on the \"view\" area of trellis plot viewer", () => rightClickArea(page, "view", el("trellis plot viewer")));
      await session.step(44, "Then \"Reset View\" menu item in context menu should be visible", () => shouldBe(page, el("\"Reset View\" menu item in context menu"), "visible"));
      await session.step(45, "And \"Properties...\" menu item in context menu should be visible", () => shouldBe(page, el("\"Properties...\" menu item in context menu"), "visible"));
      await session.step(46, "When user closes the context menu", () => closeContextMenu(page));
      await session.step(47, "And user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["Show X Axes","Auto"],["Show Y Axes","Auto"]]), [["Show X Axes","Auto"],["Show Y Axes","Auto"]]);
      await session.step(50, "Then trellis plot viewer should have an \"x axis\" area", () => hasArea(page, el("trellis plot viewer"), "x axis"));
      await session.step(51, "And the \"y axis sliders\" reading of trellis plot viewer should be 5", () => readingIs(page, "y axis sliders", el("trellis plot viewer"), 5));
      await session.step(52, "When user sets \"Show Range Sliders\" property of trellis plot viewer to \"false\"", () => setProperty(page, "Show Range Sliders", el("trellis plot viewer"), "false"));
      await session.step(53, "Then the \"x axis sliders\" reading of trellis plot viewer should be 0", () => readingIs(page, "x axis sliders", el("trellis plot viewer"), 0));
      await session.step(54, "And trellis plot viewer should have an \"x axis\" area", () => hasArea(page, el("trellis plot viewer"), "x axis"));
      await session.step(55, "When user right-clicks on the \"view\" area of trellis plot viewer", () => rightClickArea(page, "view", el("trellis plot viewer")));
      await session.step(56, "Then \"Reset View\" menu item in context menu should be visible", () => shouldBe(page, el("\"Reset View\" menu item in context menu"), "visible"));
      await session.step(57, "When user closes the context menu", () => closeContextMenu(page));
      await session.step(58, "And user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["Show Range Sliders","true"],["Global Scale","false"]]), [["Show Range Sliders","true"],["Global Scale","false"]]);
      await session.step(61, "Then the \"x axis sliders\" reading of trellis plot viewer should be 0", () => readingIs(page, "x axis sliders", el("trellis plot viewer"), 0));
      await session.step(62, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Each inner type asks for its own strips under Global Scale, and the strips go when the viewer is small", async () => {
      await session.step(65, "When user sets \"Global Scale\" property of trellis plot viewer to \"true\"", () => setProperty(page, "Global Scale", el("trellis plot viewer"), "true"));
      await session.step(66, "And user picks \"Histogram\" in the viewer selector of trellis plot viewer", () => pickInnerViewer(page, "Histogram", el("trellis plot viewer")));
      await session.step(67, "Then trellis plot viewer should have an \"x axis\" area", () => hasArea(page, el("trellis plot viewer"), "x axis"));
      await session.step(68, "And trellis plot viewer should not have a \"y axis\" area", () => hasNoArea(page, el("trellis plot viewer"), "y axis"));
      await session.step(69, "When user picks \"Box plot\" in the viewer selector of trellis plot viewer", () => pickInnerViewer(page, "Box plot", el("trellis plot viewer")));
      await session.step(70, "Then trellis plot viewer should have a \"y axis\" area", () => hasArea(page, el("trellis plot viewer"), "y axis"));
      await session.step(71, "And trellis plot viewer should not have an \"x axis\" area", () => hasNoArea(page, el("trellis plot viewer"), "x axis"));
      await session.step(72, "When user picks \"Density plot\" in the viewer selector of trellis plot viewer", () => pickInnerViewer(page, "Density plot", el("trellis plot viewer")));
      await session.step(73, "Then trellis plot viewer should have an \"x axis\" area", () => hasArea(page, el("trellis plot viewer"), "x axis"));
      await session.step(74, "And trellis plot viewer should have a \"y axis\" area", () => hasArea(page, el("trellis plot viewer"), "y axis"));
      await session.step(75, "When user resizes trellis plot viewer to 240 by 240", () => resizeTo(page, el("trellis plot viewer"), 240, 240));
      await session.step(76, "Then trellis plot viewer should not have an \"x axis\" area", () => hasNoArea(page, el("trellis plot viewer"), "x axis"));
      await session.step(77, "When user restores the size of trellis plot viewer", () => restoreSize(page, el("trellis plot viewer")));
      await session.step(78, "And user picks \"Scatter plot\" in the viewer selector of trellis plot viewer", () => pickInnerViewer(page, "Scatter plot", el("trellis plot viewer")));
      await session.step(79, "And user sets \"Global Scale\" property of trellis plot viewer to \"false\"", () => setProperty(page, "Global Scale", el("trellis plot viewer"), "false"));
      await session.step(80, "Then trellis plot viewer should not have an \"x axis\" area", () => hasNoArea(page, el("trellis plot viewer"), "x axis"));
      await session.step(81, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The shared sliders re-bound every cell and Reset View puts them back exactly; a double-click on the slider and Global Scale off end the zoom", async () => {
      await session.step(84, "When user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["X Column Names","SEX, DIS_POP"],["Global Scale","true"]]), [["X Column Names","SEX, DIS_POP"],["Global Scale","true"]]);
      await session.step(87, "Then the cells of trellis plot viewer should be 5 wide and 4 tall", () => cellsWideTall(page, el("trellis plot viewer"), 5, 4));
      await session.step(88, "When user hovers over the \"cell body F, Indigestion | Caucasian\" area of trellis plot viewer", () => hoverArea(page, "cell body F, Indigestion | Caucasian", el("trellis plot viewer")));
      await session.step(89, "Then trellis plot viewer should have a \"y range slider max handle\" area", () => hasArea(page, el("trellis plot viewer"), "y range slider max handle"));
      await session.step(90, "And the \"x range slider\" area of trellis plot viewer should lie below the \"cell body F, Indigestion | Caucasian\" area", () => areaLies(page, "x range slider", el("trellis plot viewer"), "below", "cell body F, Indigestion | Caucasian"));
      await session.step(91, "When user remembers the \"cell signature F, Indigestion | Caucasian\" reading of trellis plot viewer", () => rememberReading(page, "cell signature F, Indigestion | Caucasian", el("trellis plot viewer")));
      await session.step(92, "And user remembers the \"cell signature F, RA | Other\" reading of trellis plot viewer", () => rememberReading(page, "cell signature F, RA | Other", el("trellis plot viewer")));
      await session.step(93, "And user drags the \"y range slider max handle\" area of trellis plot viewer by 40 pixels to the down", () => dragAreaBy(page, "y range slider max handle", el("trellis plot viewer"), 40, "down"));
      await session.step(94, "Then the \"cell signature F, Indigestion | Caucasian\" reading of trellis plot viewer should not be as remembered", () => readingNotAsRemembered(page, "cell signature F, Indigestion | Caucasian", el("trellis plot viewer")));
      await session.step(95, "And the \"cell signature F, RA | Other\" reading of trellis plot viewer should not be as remembered", () => readingNotAsRemembered(page, "cell signature F, RA | Other", el("trellis plot viewer")));
      await session.step(96, "When user picks \"Reset View\" from the context menu of the \"view\" area of trellis plot viewer", () => pickFromAreaContextMenu(page, "Reset View", "view", el("trellis plot viewer")));
      await session.step(97, "Then the \"cell signature F, Indigestion | Caucasian\" reading of trellis plot viewer should be as remembered", () => readingAsRemembered(page, "cell signature F, Indigestion | Caucasian", el("trellis plot viewer")));
      await session.step(98, "And the \"cell signature F, RA | Other\" reading of trellis plot viewer should be as remembered", () => readingAsRemembered(page, "cell signature F, RA | Other", el("trellis plot viewer")));
      await session.step(99, "When user hovers over the \"cell body F, Indigestion | Caucasian\" area of trellis plot viewer", () => hoverArea(page, "cell body F, Indigestion | Caucasian", el("trellis plot viewer")));
      await session.step(100, "And user drags the \"x range slider max handle\" area of trellis plot viewer by 50 pixels to the left", () => dragAreaBy(page, "x range slider max handle", el("trellis plot viewer"), 50, "left"));
      await session.step(101, "Then the \"cell signature F, Indigestion | Caucasian\" reading of trellis plot viewer should not be as remembered", () => readingNotAsRemembered(page, "cell signature F, Indigestion | Caucasian", el("trellis plot viewer")));
      await session.step(102, "When user hovers over the \"cell body F, Indigestion | Caucasian\" area of trellis plot viewer", () => hoverArea(page, "cell body F, Indigestion | Caucasian", el("trellis plot viewer")));
      await session.step(103, "And user double-clicks on the \"x range slider\" area of trellis plot viewer", () => doubleClickArea(page, "x range slider", el("trellis plot viewer")));
      await session.step(104, "Then the \"cell signature F, Indigestion | Caucasian\" reading of trellis plot viewer should differ from before", () => readingDiffers(page, "cell signature F, Indigestion | Caucasian", el("trellis plot viewer")));
      await session.step(105, "When user hovers over the \"cell body F, Indigestion | Caucasian\" area of trellis plot viewer", () => hoverArea(page, "cell body F, Indigestion | Caucasian", el("trellis plot viewer")));
      await session.step(106, "And user drags the \"x range slider max handle\" area of trellis plot viewer by 50 pixels to the left", () => dragAreaBy(page, "x range slider max handle", el("trellis plot viewer"), 50, "left"));
      await session.step(107, "And user sets \"Global Scale\" property of trellis plot viewer to \"false\"", () => setProperty(page, "Global Scale", el("trellis plot viewer"), "false"));
      await session.step(108, "Then the \"x axis sliders\" reading of trellis plot viewer should be 0", () => readingIs(page, "x axis sliders", el("trellis plot viewer"), 0));
      await session.step(109, "When user sets \"X Column Names\" property of trellis plot viewer to \"SEX\"", () => setProperty(page, "X Column Names", el("trellis plot viewer"), "SEX"));
      await session.step(110, "Then no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The wheel zooms a cell only once Allow Zoom says so, and never a bar chart or a box plot cell", async () => {
      await session.step(113, "When user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["X Column Names","SEX"],["Global Scale","false"]]), [["X Column Names","SEX"],["Global Scale","false"]]);
      await session.step(116, "And user remembers the \"cell signature F | Caucasian\" reading of trellis plot viewer", () => rememberReading(page, "cell signature F | Caucasian", el("trellis plot viewer")));
      await session.step(117, "And user scrolls the mouse wheel down over the \"cell body F | Caucasian\" area of trellis plot viewer", () => wheelOverArea(page, "down", "cell body F | Caucasian", el("trellis plot viewer")));
      await session.step(118, "Then the \"cell signature F | Caucasian\" reading of trellis plot viewer should be as remembered", () => readingAsRemembered(page, "cell signature F | Caucasian", el("trellis plot viewer")));
      await session.step(119, "When user sets \"allowZoom\" inner property of trellis plot viewer to \"true\"", () => setInnerProperty(page, "allowZoom", el("trellis plot viewer"), "true"));
      await session.step(120, "And user scrolls the mouse wheel down over the \"cell body F | Caucasian\" area of trellis plot viewer", () => wheelOverArea(page, "down", "cell body F | Caucasian", el("trellis plot viewer")));
      await session.step(121, "Then the \"cell signature F | Caucasian\" reading of trellis plot viewer should not be as remembered", () => readingNotAsRemembered(page, "cell signature F | Caucasian", el("trellis plot viewer")));
      await session.step(122, "When user sets \"allowZoom\" inner property of trellis plot viewer to \"false\"", () => setInnerProperty(page, "allowZoom", el("trellis plot viewer"), "false"));
      await session.step(123, "And user remembers the \"cell signature F | Caucasian\" reading of trellis plot viewer", () => rememberReading(page, "cell signature F | Caucasian", el("trellis plot viewer")));
      await session.step(124, "And user scrolls the mouse wheel down over the \"cell body F | Caucasian\" area of trellis plot viewer", () => wheelOverArea(page, "down", "cell body F | Caucasian", el("trellis plot viewer")));
      await session.step(125, "Then the \"cell signature F | Caucasian\" reading of trellis plot viewer should be as remembered", () => readingAsRemembered(page, "cell signature F | Caucasian", el("trellis plot viewer")));
      await session.step(126, "When user sets \"Viewer Type\" property of trellis plot viewer to \"Bar chart\"", () => setProperty(page, "Viewer Type", el("trellis plot viewer"), "Bar chart"));
      await session.step(127, "And user remembers the \"cell signature F | Caucasian\" reading of trellis plot viewer", () => rememberReading(page, "cell signature F | Caucasian", el("trellis plot viewer")));
      await session.step(128, "And user scrolls the mouse wheel down over the \"cell body F | Caucasian\" area of trellis plot viewer", () => wheelOverArea(page, "down", "cell body F | Caucasian", el("trellis plot viewer")));
      await session.step(129, "Then the \"cell signature F | Caucasian\" reading of trellis plot viewer should be the same as before", () => readingSame(page, "cell signature F | Caucasian", el("trellis plot viewer")));
      await session.step(130, "And the \"distinct cell signatures\" reading of trellis plot viewer should be at least 2", () => readingAtLeast(page, "distinct cell signatures", el("trellis plot viewer"), 2));
      await session.step(131, "When user sets \"Viewer Type\" property of trellis plot viewer to \"Box plot\"", () => setProperty(page, "Viewer Type", el("trellis plot viewer"), "Box plot"));
      await session.step(132, "And user remembers the \"cell signature F | Caucasian\" reading of trellis plot viewer", () => rememberReading(page, "cell signature F | Caucasian", el("trellis plot viewer")));
      await session.step(133, "And user scrolls the mouse wheel down over the \"cell body F | Caucasian\" area of trellis plot viewer", () => wheelOverArea(page, "down", "cell body F | Caucasian", el("trellis plot viewer")));
      await session.step(134, "Then the \"cell signature F | Caucasian\" reading of trellis plot viewer should be the same as before", () => readingSame(page, "cell signature F | Caucasian", el("trellis plot viewer")));
      await session.step(135, "And the \"distinct cell signatures\" reading of trellis plot viewer should be at least 2", () => readingAtLeast(page, "distinct cell signatures", el("trellis plot viewer"), 2));
      await session.step(136, "When user sets \"Viewer Type\" property of trellis plot viewer to \"Scatter plot\"", () => setProperty(page, "Viewer Type", el("trellis plot viewer"), "Scatter plot"));
      await session.step(137, "Then no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A zoom survives a filter (known failure: the shared scale moves after a re-sync, MISSING.md)", async () => {
      await session.step(141, "When user sets properties of trellis plot viewer:", () => setProperties(page, el("trellis plot viewer"), [["X Column Names","SEX, DIS_POP"],["Global Scale","true"]]), [["X Column Names","SEX, DIS_POP"],["Global Scale","true"]]);
      await session.step(144, "And user hovers over the \"cell body F, Indigestion | Caucasian\" area of trellis plot viewer", () => hoverArea(page, "cell body F, Indigestion | Caucasian", el("trellis plot viewer")));
      await session.step(145, "And user drags the \"x range slider max handle\" area of trellis plot viewer by 50 pixels to the left", () => dragAreaBy(page, "x range slider max handle", el("trellis plot viewer"), 50, "left"));
      await session.step(146, "And user remembers the place of the \"x range slider max handle\" area of trellis plot viewer", () => rememberAreaPlace(page, "x range slider max handle", el("trellis plot viewer")));
      await session.step(147, "And user adds a categorical filter on \"SEVERITY\" keeping \"None, Low, Medium, High, Critical\"", () => addCategoricalFilter(page, "SEVERITY", "None, Low, Medium, High, Critical"));
      await session.step(148, "And user hovers over the \"cell body F, Indigestion | Caucasian\" area of trellis plot viewer", () => hoverArea(page, "cell body F, Indigestion | Caucasian", el("trellis plot viewer")));
      await session.step(149, "Then all rows should pass the filter", () => filterPassesAll(page));
      await session.step(150, "And the \"x range slider max handle\" area of trellis plot viewer should be placed as remembered", () => areaPlacedAsRemembered(page, "x range slider max handle", el("trellis plot viewer")));
    }, {knownFailure: true, line: 150});
    run.finish();
  });
});
