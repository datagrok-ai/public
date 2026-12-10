/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/annotation-regions/annotation-regions-line-chart-axes.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.line-chart, powerpack.dialogs.formula-lines]
--- */
import {test} from '@playwright/test';
import '../../bindings/add-new-column.js';
import '../../bindings/enrichment.js';
import '../../bindings/home.js';
import '../../bindings/identifiers.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {shouldContainText} from '@datagrok-libraries/bdd/bindings/common/steps';
import {clearSelection, selectedRowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {openDataset} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewerWith, clickArea, hasArea, hoverArea, noErrors, pointerAway, readingIs, resizeTo, setProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {areaLiesBeside} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Line chart regions and lines follow its multi axis mode and an inverted X axis", () => {
  const session = feature(test, "features/annotation-regions/annotation-regions-line-chart-axes.feature", import.meta.url);
  test("A region keeps its rows when the user switches Multi Axis on and off", {tag: ["@viewers", "@realizes:viewers.line-chart", "@realizes:powerpack.dialogs.formula-lines"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(13, "Given user adds a line chart viewer with:", () => addViewerWith(page, "line chart", [["xColumnName","AGE"],["yColumnNames","HEIGHT, WEIGHT"],["annotationRegions","[{\"type\":\"formula\",\"header\":\"Medium height\",\"formula1\":\"${avg(HEIGHT)} = 165\",\"formula2\":\"${avg(HEIGHT)} = 175\"}]"]]), [["xColumnName","AGE"],["yColumnNames","HEIGHT, WEIGHT"],["annotationRegions","[{\"type\":\"formula\",\"header\":\"Medium height\",\"formula1\":\"${avg(HEIGHT)} = 165\",\"formula2\":\"${avg(HEIGHT)} = 175\"}]"]]);
    await session.step(17, "And user resizes line chart viewer to 800 by 500", () => resizeTo(page, el("line chart viewer"), 800, 500));
    await session.step(18, "When user clicks on the \"left edge of region Medium height\" area of line chart viewer", () => clickArea(page, "left edge of region Medium height", el("line chart viewer")));
    await session.step(19, "Then 822 rows should be selected", () => selectedRowCount(page, 822));
    await session.step(20, "When user clears the row selection", () => clearSelection(page));
    await session.step(21, "And user sets \"multiAxis\" property of line chart viewer to \"true\"", () => setProperty(page, "multiAxis", el("line chart viewer"), "true"));
    await session.step(22, "Then the \"regions shown\" reading of line chart viewer should be 1", () => readingIs(page, "regions shown", el("line chart viewer"), 1));
    await session.step(23, "And line chart viewer should have a \"region Medium height\" area", () => hasArea(page, el("line chart viewer"), "region Medium height"));
    await session.step(24, "When user hovers over the \"left edge of region Medium height\" area of line chart viewer", () => hoverArea(page, "left edge of region Medium height", el("line chart viewer")));
    await session.step(25, "Then the \"regions hovered\" reading of line chart viewer should be 1", () => readingIs(page, "regions hovered", el("line chart viewer"), 1));
    await session.step(26, "And tooltip should contain text \"822 rows\"", () => shouldContainText(page, el("tooltip"), "822 rows"));
    await session.step(27, "When user clicks on the \"left edge of region Medium height\" area of line chart viewer", () => clickArea(page, "left edge of region Medium height", el("line chart viewer")));
    await session.step(28, "Then 822 rows should be selected", () => selectedRowCount(page, 822));
    await session.step(29, "When user clears the row selection", () => clearSelection(page));
    await session.step(30, "And user sets \"multiAxis\" property of line chart viewer to \"false\"", () => setProperty(page, "multiAxis", el("line chart viewer"), "false"));
    await session.step(31, "And user clicks on the \"left edge of region Medium height\" area of line chart viewer", () => clickArea(page, "left edge of region Medium height", el("line chart viewer")));
    await session.step(32, "Then 822 rows should be selected", () => selectedRowCount(page, 822));
    await session.step(33, "When user clears the row selection", () => clearSelection(page));
    await session.step(34, "And user moves the pointer away from line chart viewer", () => pointerAway(page, el("line chart viewer")));
    await session.step(35, "Then the \"regions hovered\" reading of line chart viewer should be 0", () => readingIs(page, "regions hovered", el("line chart viewer"), 0));
    await session.step(36, "And no errors should have been logged", () => noErrors(page));
  });
  test("Vertical formula lines swap sides when the X axis is inverted", {tag: ["@viewers", "@realizes:viewers.line-chart", "@realizes:powerpack.dialogs.formula-lines"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(39, "Given user adds a line chart viewer with:", () => addViewerWith(page, "line chart", [["xColumnName","AGE"],["yColumnNames","HEIGHT"],["formulaLines","[{\"type\":\"line\",\"title\":\"Thirty\",\"formula\":\"${AGE} = 30\"},{\"type\":\"line\",\"title\":\"Sixty\",\"formula\":\"${AGE} = 60\"}]"]]), [["xColumnName","AGE"],["yColumnNames","HEIGHT"],["formulaLines","[{\"type\":\"line\",\"title\":\"Thirty\",\"formula\":\"${AGE} = 30\"},{\"type\":\"line\",\"title\":\"Sixty\",\"formula\":\"${AGE} = 60\"}]"]]);
    await session.step(43, "And user resizes line chart viewer to 800 by 500", () => resizeTo(page, el("line chart viewer"), 800, 500));
    await session.step(44, "Then the \"formula line Thirty\" area of line chart viewer should lie to the left of the \"formula line Sixty\" area", () => areaLiesBeside(page, "formula line Thirty", el("line chart viewer"), "left", "formula line Sixty"));
    await session.step(45, "When user sets \"invertXAxis\" property of line chart viewer to \"true\"", () => setProperty(page, "invertXAxis", el("line chart viewer"), "true"));
    await session.step(46, "Then the \"formula line Thirty\" area of line chart viewer should lie to the right of the \"formula line Sixty\" area", () => areaLiesBeside(page, "formula line Thirty", el("line chart viewer"), "right", "formula line Sixty"));
    await session.step(47, "When user sets \"invertXAxis\" property of line chart viewer to \"false\"", () => setProperty(page, "invertXAxis", el("line chart viewer"), "false"));
    await session.step(48, "Then the \"formula line Thirty\" area of line chart viewer should lie to the left of the \"formula line Sixty\" area", () => areaLiesBeside(page, "formula line Thirty", el("line chart viewer"), "left", "formula line Sixty"));
    await session.step(49, "And no errors should have been logged", () => noErrors(page));
  });
});
