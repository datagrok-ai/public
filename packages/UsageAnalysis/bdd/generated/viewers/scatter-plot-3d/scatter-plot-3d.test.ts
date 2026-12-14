/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/scatter-plot-3d/scatter-plot-3d.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.scatter-plot3d]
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
import {clickOn, shouldBe, shouldContainText, shouldHaveItems} from '@datagrok-libraries/bdd/bindings/common/steps';
import {currentRowValue} from '@datagrok-libraries/bdd/bindings/platform/data';
import {openDataset} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewer, addViewerWith, clickArea, dragAcrossArea, hasArea, hoverArea, legendSide, noErrors, pickFromContextMenu, pointerAway, propertiesShouldBe, propertyShouldBe, readingDiffers, readingHigher, readingIs, readingLower, setProperties, setProperty, takeSnapshot, wheelOverArea} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("3D scatter plot", () => {
  const session = feature(test, "features/viewers/scatter-plot-3d/scatter-plot-3d.feature", import.meta.url);
  test("3D scatter plot", {tag: ["@journey", "@viewers", "@realizes:viewers.scatter-plot3d"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 12, page);
    await session.step(15, "Given user is logged in", () => loggedIn(page));
    await session.step(16, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(17, "And user adds a 3d scatter plot viewer", () => addViewer(page, "3d scatter plot"));
    await session.step(18, "Then the \"rows shown\" reading of 3d scatter plot viewer should be 872", () => readingIs(page, "rows shown", el("3d scatter plot viewer"), 872));
    await run.scenario("The axes are assigned automatically", async () => {
      await session.step(21, "Then X column input in 3d scatter plot viewer should contain text \"AGE\"", () => shouldContainText(page, el("X column input in 3d scatter plot viewer"), "AGE"));
      await session.step(22, "And Y column input in 3d scatter plot viewer should contain text \"HEIGHT\"", () => shouldContainText(page, el("Y column input in 3d scatter plot viewer"), "HEIGHT"));
      await session.step(23, "And Z column input in 3d scatter plot viewer should contain text \"WEIGHT\"", () => shouldContainText(page, el("Z column input in 3d scatter plot viewer"), "WEIGHT"));
      await session.step(24, "And properties of 3d scatter plot viewer should be:", () => propertiesShouldBe(page, el("3d scatter plot viewer"), [["X","AGE"],["Y","HEIGHT"],["Z","WEIGHT"]]), [["X","AGE"],["Y","HEIGHT"],["Z","WEIGHT"]]);
      await session.step(28, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Reassigning X and Z moves the selectors and redraws the scene", async () => {
      await session.step(31, "When user sets properties of 3d scatter plot viewer:", () => setProperties(page, el("3d scatter plot viewer"), [["X","WEIGHT"],["Z","AGE"]]), [["X","WEIGHT"],["Z","AGE"]]);
      await session.step(34, "Then X column input in 3d scatter plot viewer should contain text \"WEIGHT\"", () => shouldContainText(page, el("X column input in 3d scatter plot viewer"), "WEIGHT"));
      await session.step(35, "And Z column input in 3d scatter plot viewer should contain text \"AGE\"", () => shouldContainText(page, el("Z column input in 3d scatter plot viewer"), "AGE"));
      await session.step(36, "And the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(37, "When user sets properties of 3d scatter plot viewer:", () => setProperties(page, el("3d scatter plot viewer"), [["X","AGE"],["Z","WEIGHT"]]), [["X","AGE"],["Z","WEIGHT"]]);
      await session.step(40, "Then the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(41, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Color by a category draws a legend of its values", async () => {
      await session.step(44, "Then legend of 3d scatter plot viewer should be hidden", () => shouldBe(page, el("legend of 3d scatter plot viewer"), "hidden"));
      await session.step(45, "When user sets \"Color\" property of 3d scatter plot viewer to \"SEX\"", () => setProperty(page, "Color", el("3d scatter plot viewer"), "SEX"));
      await session.step(46, "Then legend of 3d scatter plot viewer should have 2 items", () => shouldHaveItems(page, el("legend of 3d scatter plot viewer"), 2));
      await session.step(47, "And the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(48, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Color by a number takes the legend away", async () => {
      await session.step(51, "When user sets \"Color\" property of 3d scatter plot viewer to \"AGE\"", () => setProperty(page, "Color", el("3d scatter plot viewer"), "AGE"));
      await session.step(52, "Then legend of 3d scatter plot viewer should be hidden", () => shouldBe(page, el("legend of 3d scatter plot viewer"), "hidden"));
      await session.step(53, "And the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(54, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Marker type redraws the markers", async () => {
      await session.step(57, "When user sets \"Marker Type\" property of 3d scatter plot viewer to \"box\"", () => setProperty(page, "Marker Type", el("3d scatter plot viewer"), "box"));
      await session.step(58, "Then the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(59, "When user sets \"Marker Type\" property of 3d scatter plot viewer to \"sphere\"", () => setProperty(page, "Marker Type", el("3d scatter plot viewer"), "sphere"));
      await session.step(60, "Then the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(61, "When user sets \"Marker Type\" property of 3d scatter plot viewer to \"cylinder\"", () => setProperty(page, "Marker Type", el("3d scatter plot viewer"), "cylinder"));
      await session.step(62, "Then the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(63, "When user sets \"Marker Type\" property of 3d scatter plot viewer to \"octahedron\"", () => setProperty(page, "Marker Type", el("3d scatter plot viewer"), "octahedron"));
      await session.step(64, "Then the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(65, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Marker opacity redraws the markers", async () => {
      await session.step(68, "When user sets \"Marker Opacity\" property of 3d scatter plot viewer to \"25\"", () => setProperty(page, "Marker Opacity", el("3d scatter plot viewer"), "25"));
      await session.step(69, "Then the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(70, "When user sets \"Marker Opacity\" property of 3d scatter plot viewer to \"69\"", () => setProperty(page, "Marker Opacity", el("3d scatter plot viewer"), "69"));
      await session.step(71, "Then the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(72, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Show Axes hides and restores the axes", async () => {
      await session.step(75, "When user sets \"Show Axes\" property of 3d scatter plot viewer to \"false\"", () => setProperty(page, "Show Axes", el("3d scatter plot viewer"), "false"));
      await session.step(76, "Then the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(77, "When user sets \"Show Axes\" property of 3d scatter plot viewer to \"true\"", () => setProperty(page, "Show Axes", el("3d scatter plot viewer"), "true"));
      await session.step(78, "Then the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(79, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A drag rotates the scene and Reset View brings the camera home", async () => {
      await session.step(82, "When user drags across the \"view\" area of 3d scatter plot viewer", () => dragAcrossArea(page, "view", el("3d scatter plot viewer")));
      await session.step(83, "Then the \"camera x\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "camera x", el("3d scatter plot viewer")));
      await session.step(84, "And the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(85, "When user picks \"Reset View\" from the context menu of 3d scatter plot viewer", () => pickFromContextMenu(page, "Reset View", el("3d scatter plot viewer")));
      await session.step(86, "Then the \"camera x\" reading of 3d scatter plot viewer should be 0", () => readingIs(page, "camera x", el("3d scatter plot viewer"), 0));
      await session.step(87, "And the \"camera y\" reading of 3d scatter plot viewer should be 0", () => readingIs(page, "camera y", el("3d scatter plot viewer"), 0));
      await session.step(88, "And the \"camera distance\" reading of 3d scatter plot viewer should be 4", () => readingIs(page, "camera distance", el("3d scatter plot viewer"), 4));
      await session.step(89, "And the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(90, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The mouse wheel zooms the scene", async () => {
      await session.step(93, "When user scrolls the mouse wheel up over the \"view\" area of 3d scatter plot viewer", () => wheelOverArea(page, "up", "view", el("3d scatter plot viewer")));
      await session.step(94, "Then the \"camera distance\" reading of 3d scatter plot viewer should be lower than before", () => readingLower(page, "camera distance", el("3d scatter plot viewer")));
      await session.step(95, "And the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(96, "When user scrolls the mouse wheel down over the \"view\" area of 3d scatter plot viewer", () => wheelOverArea(page, "down", "view", el("3d scatter plot viewer")));
      await session.step(97, "Then the \"camera distance\" reading of 3d scatter plot viewer should be higher than before", () => readingHigher(page, "camera distance", el("3d scatter plot viewer")));
      await session.step(98, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A click makes the row under the pointer current", async () => {
      await session.step(101, "When user picks \"Reset View\" from the context menu of 3d scatter plot viewer", () => pickFromContextMenu(page, "Reset View", el("3d scatter plot viewer")));
      await session.step(102, "Then the \"camera distance\" reading of 3d scatter plot viewer should be 4", () => readingIs(page, "camera distance", el("3d scatter plot viewer"), 4));
      await session.step(103, "When user clicks on the \"point\" area of 3d scatter plot viewer", () => clickArea(page, "point", el("3d scatter plot viewer")));
      await session.step(104, "Then \"USUBJID\" of the current row should be \"X0273T44004500022\"", () => currentRowValue(page, "USUBJID", "X0273T44004500022"));
      await session.step(105, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A hover on a bar chart highlights the matching points", async () => {
      await session.step(108, "When user adds a bar chart viewer with:", () => addViewerWith(page, "bar chart", [["Split","SEX"]]), [["Split","SEX"]]);
      await session.step(110, "Then bar chart viewer should have a \"bar F\" area", () => hasArea(page, el("bar chart viewer"), "bar F"));
      await session.step(111, "And \"Show Mouse Over Row Group\" property of 3d scatter plot viewer should be \"true\"", () => propertyShouldBe(page, "Show Mouse Over Row Group", el("3d scatter plot viewer"), "true"));
      await session.step(112, "And the \"highlighted rows\" reading of 3d scatter plot viewer should be 0", () => readingIs(page, "highlighted rows", el("3d scatter plot viewer"), 0));
      await session.step(113, "When user takes a snapshot of 3d scatter plot viewer", () => takeSnapshot(page, el("3d scatter plot viewer")));
      await session.step(114, "And user hovers over the \"bar F\" area of bar chart viewer", () => hoverArea(page, "bar F", el("bar chart viewer")));
      await session.step(115, "Then the \"highlighted rows\" reading of 3d scatter plot viewer should be higher than before", () => readingHigher(page, "highlighted rows", el("3d scatter plot viewer")));
      await session.step(116, "And the \"scene signature\" reading of 3d scatter plot viewer should differ from before", () => readingDiffers(page, "scene signature", el("3d scatter plot viewer")));
      await session.step(117, "When user moves the pointer away from bar chart viewer", () => pointerAway(page, el("bar chart viewer")));
      await session.step(118, "And user sets \"Show Mouse Over Row Group\" property of 3d scatter plot viewer to \"false\"", () => setProperty(page, "Show Mouse Over Row Group", el("3d scatter plot viewer"), "false"));
      await session.step(119, "And user hovers over the \"bar F\" area of bar chart viewer", () => hoverArea(page, "bar F", el("bar chart viewer")));
      await session.step(120, "Then the \"highlighted rows\" reading of 3d scatter plot viewer should be 0", () => readingIs(page, "highlighted rows", el("3d scatter plot viewer"), 0));
      await session.step(121, "When user moves the pointer away from bar chart viewer", () => pointerAway(page, el("bar chart viewer")));
      await session.step(122, "And user sets \"Show Mouse Over Row Group\" property of 3d scatter plot viewer to \"true\"", () => setProperty(page, "Show Mouse Over Row Group", el("3d scatter plot viewer"), "true"));
      await session.step(123, "And user clicks on close icon of bar chart viewer", () => clickOn(page, el("close icon of bar chart viewer")));
      await session.step(124, "Then bar chart viewer should be absent", () => shouldBe(page, el("bar chart viewer"), "absent"));
      await session.step(125, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Legend Position docks the legend on the side it names", async () => {
      await session.step(128, "When user sets properties of 3d scatter plot viewer:", () => setProperties(page, el("3d scatter plot viewer"), [["Color","SEX"],["Legend Visibility","Always"]]), [["Color","SEX"],["Legend Visibility","Always"]]);
      await session.step(131, "Then legend of 3d scatter plot viewer should have 2 items", () => shouldHaveItems(page, el("legend of 3d scatter plot viewer"), 2));
      await session.step(132, "When user sets \"Legend Position\" property of 3d scatter plot viewer to \"Left\"", () => setProperty(page, "Legend Position", el("3d scatter plot viewer"), "Left"));
      await session.step(133, "Then the legend of 3d scatter plot viewer should be on the left", () => legendSide(page, el("3d scatter plot viewer"), "left"));
      await session.step(134, "When user sets \"Legend Position\" property of 3d scatter plot viewer to \"Right\"", () => setProperty(page, "Legend Position", el("3d scatter plot viewer"), "Right"));
      await session.step(135, "Then the legend of 3d scatter plot viewer should be on the right", () => legendSide(page, el("3d scatter plot viewer"), "right"));
      await session.step(136, "When user sets properties of 3d scatter plot viewer:", () => setProperties(page, el("3d scatter plot viewer"), [["Legend Position","Auto"],["Legend Visibility","Auto"],["Color",""]]), [["Legend Position","Auto"],["Legend Visibility","Auto"],["Color",""]]);
      await session.step(140, "Then legend of 3d scatter plot viewer should be hidden", () => shouldBe(page, el("legend of 3d scatter plot viewer"), "hidden"));
      await session.step(141, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
