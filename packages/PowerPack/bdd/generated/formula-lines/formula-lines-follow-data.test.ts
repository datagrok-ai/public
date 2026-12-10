/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/formula-lines/formula-lines-follow-data.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.scatter-plot, viewers.line-chart, powerpack.dialogs.formula-lines]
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
import {selectedRowCount, setTableTagText} from '@datagrok-libraries/bdd/bindings/platform/data';
import {editCellsDown, openDataset} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {drawsFormulaLines} from '@datagrok-libraries/bdd/bindings/tiers/viewers/formula-lines';
import {addViewerWith, clickArea, noErrors, resizeTo, setProperties, setProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {areaLies, walkToColumn} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Formula lines on statistics follow the data the user corrects", () => {
  const session = feature(test, "features/formula-lines/formula-lines-follow-data.feature", import.meta.url);
  test("The mean line and the top-quarter band move with the prices corrected in the grid", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:viewers.line-chart", "@realizes:powerpack.dialogs.formula-lines"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(13, "Given user is logged in", () => loggedIn(page));
    await session.step(14, "And user opens cars dataset", () => openDataset(page, ds("cars")));
    await session.step(15, "When user sets the \".formula-lines\" tag of the table to:", () => setTableTagText(page, ".formula-lines", "[{\"type\": \"line\", \"title\": \"Mean\", \"formula\": \"${price} = avg($[price])\"},\n {\"type\": \"band\", \"title\": \"Top quarter\", \"formula\": \"${price} > q3\", \"column2\": \"horsepower\"},\n {\"type\": \"line\", \"title\": \"12k\", \"formula\": \"${price} = 12000\"},\n {\"type\": \"line\", \"title\": \"15k\", \"formula\": \"${price} = 15000\"}]"));
    await session.step(22, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["xColumnName","horsepower"],["yColumnName","price"]]), [["xColumnName","horsepower"],["yColumnName","price"]]);
    await session.step(25, "And user resizes scatter plot viewer to 800 by 500", () => resizeTo(page, el("scatter plot viewer"), 800, 500));
    await session.step(26, "Then the \"formula line Mean\" area of scatter plot viewer should lie above the \"formula line 12k\" area", () => areaLies(page, "formula line Mean", el("scatter plot viewer"), "above", "formula line 12k"));
    await session.step(27, "And the \"formula line 15k\" area of scatter plot viewer should lie below the \"formula band Top quarter\" area", () => areaLies(page, "formula line 15k", el("scatter plot viewer"), "below", "formula band Top quarter"));
    await session.step(30, "When user clicks on the \"cell 1 of model\" area of grid", () => clickArea(page, "cell 1 of model", el("grid")));
    await session.step(31, "And user moves the current cell of grid to the \"price\" column", () => walkToColumn(page, el("grid"), "price"));
    await session.step(32, "And user edits 5 cells down the column from the current one", () => editCellsDown(page, 5));
    await session.step(33, "Then the \"formula line Mean\" area of scatter plot viewer should lie below the \"formula line 12k\" area", () => areaLies(page, "formula line Mean", el("scatter plot viewer"), "below", "formula line 12k"));
    await session.step(34, "And the \"formula line 15k\" area of scatter plot viewer should lie inside the \"formula band Top quarter\" area", () => areaLies(page, "formula line 15k", el("scatter plot viewer"), "inside", "formula band Top quarter"));
    await session.step(35, "And no errors should have been logged", () => noErrors(page));
  });
  test("Lines hidden while the prices are corrected come back at the new statistics", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:viewers.line-chart", "@realizes:powerpack.dialogs.formula-lines"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(13, "Given user is logged in", () => loggedIn(page));
    await session.step(14, "And user opens cars dataset", () => openDataset(page, ds("cars")));
    await session.step(15, "When user sets the \".formula-lines\" tag of the table to:", () => setTableTagText(page, ".formula-lines", "[{\"type\": \"line\", \"title\": \"Mean\", \"formula\": \"${price} = avg($[price])\"},\n {\"type\": \"band\", \"title\": \"Top quarter\", \"formula\": \"${price} > q3\", \"column2\": \"horsepower\"},\n {\"type\": \"line\", \"title\": \"12k\", \"formula\": \"${price} = 12000\"},\n {\"type\": \"line\", \"title\": \"15k\", \"formula\": \"${price} = 15000\"}]"));
    await session.step(22, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["xColumnName","horsepower"],["yColumnName","price"]]), [["xColumnName","horsepower"],["yColumnName","price"]]);
    await session.step(25, "And user resizes scatter plot viewer to 800 by 500", () => resizeTo(page, el("scatter plot viewer"), 800, 500));
    await session.step(26, "Then the \"formula line Mean\" area of scatter plot viewer should lie above the \"formula line 12k\" area", () => areaLies(page, "formula line Mean", el("scatter plot viewer"), "above", "formula line 12k"));
    await session.step(27, "And the \"formula line 15k\" area of scatter plot viewer should lie below the \"formula band Top quarter\" area", () => areaLies(page, "formula line 15k", el("scatter plot viewer"), "below", "formula band Top quarter"));
    await session.step(38, "When user sets \"showDataframeFormulaLines\" property of scatter plot viewer to \"false\"", () => setProperty(page, "showDataframeFormulaLines", el("scatter plot viewer"), "false"));
    await session.step(39, "Then scatter plot viewer should draw 0 formula lines", () => drawsFormulaLines(page, el("scatter plot viewer"), 0));
    await session.step(40, "When user clicks on the \"cell 1 of model\" area of grid", () => clickArea(page, "cell 1 of model", el("grid")));
    await session.step(41, "And user moves the current cell of grid to the \"price\" column", () => walkToColumn(page, el("grid"), "price"));
    await session.step(42, "And user edits 5 cells down the column from the current one", () => editCellsDown(page, 5));
    await session.step(43, "And user sets \"showDataframeFormulaLines\" property of scatter plot viewer to \"true\"", () => setProperty(page, "showDataframeFormulaLines", el("scatter plot viewer"), "true"));
    await session.step(44, "Then scatter plot viewer should draw 4 formula lines", () => drawsFormulaLines(page, el("scatter plot viewer"), 4));
    await session.step(45, "And the \"formula line Mean\" area of scatter plot viewer should lie below the \"formula line 12k\" area", () => areaLies(page, "formula line Mean", el("scatter plot viewer"), "below", "formula line 12k"));
    await session.step(46, "And the \"formula line 15k\" area of scatter plot viewer should lie inside the \"formula band Top quarter\" area", () => areaLies(page, "formula line 15k", el("scatter plot viewer"), "inside", "formula band Top quarter"));
    await session.step(47, "And no errors should have been logged", () => noErrors(page));
  });
  test("A price region selects the rows of the part of it the plot shows", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:viewers.line-chart", "@realizes:powerpack.dialogs.formula-lines"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(13, "Given user is logged in", () => loggedIn(page));
    await session.step(14, "And user opens cars dataset", () => openDataset(page, ds("cars")));
    await session.step(15, "When user sets the \".formula-lines\" tag of the table to:", () => setTableTagText(page, ".formula-lines", "[{\"type\": \"line\", \"title\": \"Mean\", \"formula\": \"${price} = avg($[price])\"},\n {\"type\": \"band\", \"title\": \"Top quarter\", \"formula\": \"${price} > q3\", \"column2\": \"horsepower\"},\n {\"type\": \"line\", \"title\": \"12k\", \"formula\": \"${price} = 12000\"},\n {\"type\": \"line\", \"title\": \"15k\", \"formula\": \"${price} = 15000\"}]"));
    await session.step(22, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["xColumnName","horsepower"],["yColumnName","price"]]), [["xColumnName","horsepower"],["yColumnName","price"]]);
    await session.step(25, "And user resizes scatter plot viewer to 800 by 500", () => resizeTo(page, el("scatter plot viewer"), 800, 500));
    await session.step(26, "Then the \"formula line Mean\" area of scatter plot viewer should lie above the \"formula line 12k\" area", () => areaLies(page, "formula line Mean", el("scatter plot viewer"), "above", "formula line 12k"));
    await session.step(27, "And the \"formula line 15k\" area of scatter plot viewer should lie below the \"formula band Top quarter\" area", () => areaLies(page, "formula line 15k", el("scatter plot viewer"), "below", "formula band Top quarter"));
    await session.step(50, "When user sets the \".annotation-regions\" tag of the table to:", () => setTableTagText(page, ".annotation-regions", "[{\"type\": \"formula\", \"header\": \"Mid price\", \"formula1\": \"${price} = 8000\", \"formula2\": \"${price} = 12000\"}]"));
    await session.step(54, "And user clicks on the \"region Mid price\" area of scatter plot viewer", () => clickArea(page, "region Mid price", el("scatter plot viewer")));
    await session.step(55, "Then 3 rows should be selected", () => selectedRowCount(page, 3));
    await session.step(56, "When user sets properties of scatter plot viewer:", () => setProperties(page, el("scatter plot viewer"), [["xMin","60"],["xMax","100"]]), [["xMin","60"],["xMax","100"]]);
    await session.step(59, "And user clicks on the \"region Mid price\" area of scatter plot viewer", () => clickArea(page, "region Mid price", el("scatter plot viewer")));
    await session.step(60, "Then 2 rows should be selected", () => selectedRowCount(page, 2));
    await session.step(61, "When user sets properties of scatter plot viewer:", () => setProperties(page, el("scatter plot viewer"), [["xMin",""],["xMax",""]]), [["xMin",""],["xMax",""]]);
    await session.step(64, "And user clicks on the \"region Mid price\" area of scatter plot viewer", () => clickArea(page, "region Mid price", el("scatter plot viewer")));
    await session.step(65, "Then 3 rows should be selected", () => selectedRowCount(page, 3));
    await session.step(66, "And no errors should have been logged", () => noErrors(page));
  });
});
