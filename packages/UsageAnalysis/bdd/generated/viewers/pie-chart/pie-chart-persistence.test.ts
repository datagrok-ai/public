/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/pie-chart/pie-chart-persistence.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.pie-chart, public#482]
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
import {slicesOffCentre} from '../../../bindings/pie-chart.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, shouldBe, shouldHaveText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {categoricalColorIs, colorCategorical, colorCodedCategorically, colorOff, noColorCoding} from '@datagrok-libraries/bdd/bindings/platform/data';
import {closeAllViews, openDataset, openProject, saveAsProject} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewer, addViewerWith, areaColor, areaNotColor, legendItemColor, legendLists, loadLayout, noErrors, propertiesShouldBe, readingBetween, readingIs, saveLayoutToServer} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {stackViewer, switchTab, viewersTabbed} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {ds, el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Pie chart persistence", () => {
  const session = feature(test, "features/viewers/pie-chart/pie-chart-persistence.feature", import.meta.url);
  test("Pie chart persistence", {tag: ["@journey", "@viewers", "@realizes:viewers.pie-chart", "@realizes:public#482"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 5, page);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(18, "And user adds a pie chart viewer with:", () => addViewerWith(page, "pie chart", [["Category","RACE"],["Segment Angle Aggr Type","sum"],["Show Value","true"],["Start Angle","45"],["Shift","5"],["Legend Visibility","Always"],["Show Title","true"],["Title","Race mix"]]), [["Category","RACE"],["Segment Angle Aggr Type","sum"],["Show Value","true"],["Start Angle","45"],["Shift","5"],["Legend Visibility","Always"],["Show Title","true"],["Title","Race mix"]]);
    await session.step(27, "And user colors \"RACE\" column categorically:", () => colorCategorical(page, "RACE", [["Asian","#9467BD"]]), [["Asian","#9467BD"]]);
    await session.step(29, "Then the \"slices\" reading of pie chart viewer should be 4", () => readingIs(page, "slices", el("pie chart viewer"), 4));
    await session.step(30, "And the \"start angle of Asian\" reading of pie chart viewer should be 45", () => readingIs(page, "start angle of Asian", el("pie chart viewer"), 45));
    await session.step(31, "And the \"share of Caucasian\" reading of pie chart viewer should be between 89.55 and 89.6", () => readingBetween(page, "share of Caucasian", el("pie chart viewer"), 89.55, 89.6));
    await run.scenario("The configured chart is the one on screen", async () => {
      await session.step(34, "Then title of pie chart viewer should have text \"Race mix\"", () => shouldHaveText(page, el("title of pie chart viewer"), "Race mix"));
      await session.step(35, "And the slices of pie chart viewer should sit 5 pixels off the centre", () => slicesOffCentre(page, el("pie chart viewer"), 5));
      await session.step(36, "And \"RACE\" column should be color-coded categorically", () => colorCodedCategorically(page, "RACE"));
      await session.step(37, "And the \"Asian\" item in the legend of pie chart viewer should be colored \"#9467BD\"", () => legendItemColor(page, "Asian", el("pie chart viewer"), "#9467BD"));
      await session.step(38, "And the \"pie\" area of pie chart viewer should contain the color \"#9467BD\"", () => areaColor(page, "pie", el("pie chart viewer"), "#9467BD"));
      await session.step(39, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A layout saved on the server restores the configuration and the viewer set", async () => {
      await session.step(42, "When user saves the layout of the current table view to the server", () => saveLayoutToServer(page));
      await session.step(43, "And user clicks on close icon of pie chart viewer", () => clickOn(page, el("close icon of pie chart viewer")));
      await session.step(44, "Then pie chart viewer should be absent", () => shouldBe(page, el("pie chart viewer"), "absent"));
      await session.step(45, "When user adds a scatter plot viewer", () => addViewer(page, "scatter plot"));
      await session.step(46, "Then scatter plot viewer should be visible", () => shouldBe(page, el("scatter plot viewer"), "visible"));
      await session.step(47, "When user colors \"RACE\" column categorically:", () => colorCategorical(page, "RACE", [["Asian","#1F77B4"]]), [["Asian","#1F77B4"]]);
      await session.step(49, "Then the categorical color of \"Asian\" in \"RACE\" column should be \"#1F77B4\"", () => categoricalColorIs(page, "Asian", "RACE", "#1F77B4"));
      await session.step(50, "When user loads the saved layout", () => loadLayout(page));
      await session.step(51, "Then pie chart viewer should be visible", () => shouldBe(page, el("pie chart viewer"), "visible"));
      await session.step(52, "And scatter plot viewer should be absent", () => shouldBe(page, el("scatter plot viewer"), "absent"));
      await session.step(53, "And properties of pie chart viewer should be:", () => propertiesShouldBe(page, el("pie chart viewer"), [["Category","RACE"],["Segment Angle Aggr Type","sum"],["Show Value","true"],["Start Angle","45"],["Shift","5"],["Title","Race mix"]]), [["Category","RACE"],["Segment Angle Aggr Type","sum"],["Show Value","true"],["Start Angle","45"],["Shift","5"],["Title","Race mix"]]);
      await session.step(60, "And the \"start angle of Asian\" reading of pie chart viewer should be 45", () => readingIs(page, "start angle of Asian", el("pie chart viewer"), 45));
      await session.step(61, "And the \"share of Caucasian\" reading of pie chart viewer should be between 89.55 and 89.6", () => readingBetween(page, "share of Caucasian", el("pie chart viewer"), 89.55, 89.6));
      await session.step(62, "And the slices of pie chart viewer should sit 5 pixels off the centre", () => slicesOffCentre(page, el("pie chart viewer"), 5));
      await session.step(63, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The custom category colour comes back with the layout", async () => {
      await session.step(66, "Then \"RACE\" column should be color-coded categorically", () => colorCodedCategorically(page, "RACE"));
      await session.step(67, "And the categorical color of \"Asian\" in \"RACE\" column should be \"#9467BD\"", () => categoricalColorIs(page, "Asian", "RACE", "#9467BD"));
      await session.step(68, "And the \"pie\" area of pie chart viewer should contain the color \"#9467BD\"", () => areaColor(page, "pie", el("pie chart viewer"), "#9467BD"));
      await session.step(69, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A project saved, closed and reopened brings all of it back, the legend of a pie stacked as the second tab included (public#482)", async () => {
      await session.step(73, "Given user adds a bar chart viewer", () => addViewer(page, "bar chart"));
      await session.step(74, "When user stacks pie chart viewer onto bar chart viewer as a tab", () => stackViewer(page, el("pie chart viewer"), el("bar chart viewer")));
      await session.step(75, "Then the viewers \"Bar chart, Race mix\" should be the tabs of one panel", () => viewersTabbed(page, "Bar chart, Race mix"));
      await session.step(76, "When user switches the tabbed panel to the \"Race mix\" tab", () => switchTab(page, "Race mix"));
      await session.step(77, "Then the legend of pie chart viewer should list 4 items", () => legendLists(page, el("pie chart viewer"), 4));
      await session.step(78, "When user saves the current view as project \"bdd pie chart round trip\"", () => saveAsProject(page, "bdd pie chart round trip"));
      await session.step(79, "And user closes all views", () => closeAllViews(page));
      await session.step(80, "And user opens the \"bdd pie chart round trip\" project", () => openProject(page, "bdd pie chart round trip"));
      await session.step(81, "Then the viewers \"Bar chart, Race mix\" should be the tabs of one panel", () => viewersTabbed(page, "Bar chart, Race mix"));
      await session.step(82, "When user switches the tabbed panel to the \"Race mix\" tab", () => switchTab(page, "Race mix"));
      await session.step(83, "Then pie chart viewer should be visible", () => shouldBe(page, el("pie chart viewer"), "visible"));
      await session.step(84, "And the legend of pie chart viewer should list 4 items", () => legendLists(page, el("pie chart viewer"), 4));
      await session.step(85, "And properties of pie chart viewer should be:", () => propertiesShouldBe(page, el("pie chart viewer"), [["Category","RACE"],["Segment Angle Aggr Type","sum"],["Show Value","true"],["Start Angle","45"],["Shift","5"],["Title","Race mix"]]), [["Category","RACE"],["Segment Angle Aggr Type","sum"],["Show Value","true"],["Start Angle","45"],["Shift","5"],["Title","Race mix"]]);
      await session.step(92, "And the \"slices\" reading of pie chart viewer should be 4", () => readingIs(page, "slices", el("pie chart viewer"), 4));
      await session.step(93, "And the \"start angle of Asian\" reading of pie chart viewer should be 45", () => readingIs(page, "start angle of Asian", el("pie chart viewer"), 45));
      await session.step(94, "And the \"share of Caucasian\" reading of pie chart viewer should be between 89.55 and 89.6", () => readingBetween(page, "share of Caucasian", el("pie chart viewer"), 89.55, 89.6));
      await session.step(95, "And \"RACE\" column should be color-coded categorically", () => colorCodedCategorically(page, "RACE"));
      await session.step(96, "And the \"pie\" area of pie chart viewer should contain the color \"#9467BD\"", () => areaColor(page, "pie", el("pie chart viewer"), "#9467BD"));
      await session.step(97, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The coloring goes back where it was found", async () => {
      await session.step(100, "When user colors \"RACE\" column categorically:", () => colorCategorical(page, "RACE", [["Asian","#1F77B4"]]), [["Asian","#1F77B4"]]);
      await session.step(102, "Then the \"pie\" area of pie chart viewer should contain the color \"#1F77B4\"", () => areaColor(page, "pie", el("pie chart viewer"), "#1F77B4"));
      await session.step(103, "And the \"pie\" area of pie chart viewer should not contain the color \"#9467BD\"", () => areaNotColor(page, "pie", el("pie chart viewer"), "#9467BD"));
      await session.step(104, "When user removes the coloring of \"RACE\" column", () => colorOff(page, "RACE"));
      await session.step(105, "Then \"RACE\" column should have no color coding", () => noColorCoding(page, "RACE"));
      await session.step(106, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
