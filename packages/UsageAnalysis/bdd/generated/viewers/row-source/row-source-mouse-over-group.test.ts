/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/row-source/row-source-mouse-over-group.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.scatter-plot, viewers.line-chart, viewers.histogram, viewers.bar-chart, viewers.pie-chart, viewers.box-plot, viewers.pc-plot]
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
import {openDataset} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewerWith, hoverArea, noErrors, setProperty, showsRows} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Row Source MouseOverGroup on seven viewers", () => {
  const session = feature(test, "features/viewers/row-source/row-source-mouse-over-group.feature", import.meta.url);
  test("scatter plot is empty until a group of pie chart is hovered, then shows that group within its filter [viewer=scatter plot, property=xColumnName, column=AGE, property 2=yColumnName, column 2=WEIGHT, source=pie chart, source property=categoryColumnName, small group=slice Asian, small rows=5, large group=slice Caucasian, large rows=463]", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:viewers.line-chart", "@realizes:viewers.histogram", "@realizes:viewers.bar-chart", "@realizes:viewers.pie-chart", "@realizes:viewers.box-plot", "@realizes:viewers.pc-plot"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(20, "Given user adds a pie chart viewer with:", () => addViewerWith(page, "pie chart", [["categoryColumnName","RACE"]]), [["categoryColumnName","RACE"]]);
    await session.step(22, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["xColumnName","AGE"],["yColumnName","WEIGHT"],["filter","${AGE} > 44"]]), [["xColumnName","AGE"],["yColumnName","WEIGHT"],["filter","${AGE} > 44"]]);
    await session.step(26, "When user sets \"rowSource\" property of scatter plot viewer to \"MouseOverGroup\"", () => setProperty(page, "rowSource", el("scatter plot viewer"), "MouseOverGroup"));
    await session.step(27, "Then scatter plot viewer should show 0 rows", () => showsRows(page, el("scatter plot viewer"), 0));
    await session.step(28, "When user hovers over the \"slice Asian\" area of pie chart viewer", () => hoverArea(page, "slice Asian", el("pie chart viewer")));
    await session.step(29, "Then scatter plot viewer should show 5 rows", () => showsRows(page, el("scatter plot viewer"), 5));
    await session.step(30, "When user hovers over the \"slice Caucasian\" area of pie chart viewer", () => hoverArea(page, "slice Caucasian", el("pie chart viewer")));
    await session.step(31, "Then scatter plot viewer should show 463 rows", () => showsRows(page, el("scatter plot viewer"), 463));
    await session.step(32, "And no errors should have been logged", () => noErrors(page));
  });
  test("line chart is empty until a group of pie chart is hovered, then shows that group within its filter [viewer=line chart, property=xColumnName, column=AGE, property 2=yColumnNames, column 2=WEIGHT, source=pie chart, source property=categoryColumnName, small group=slice Asian, small rows=5, large group=slice Caucasian, large rows=463]", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:viewers.line-chart", "@realizes:viewers.histogram", "@realizes:viewers.bar-chart", "@realizes:viewers.pie-chart", "@realizes:viewers.box-plot", "@realizes:viewers.pc-plot"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(20, "Given user adds a pie chart viewer with:", () => addViewerWith(page, "pie chart", [["categoryColumnName","RACE"]]), [["categoryColumnName","RACE"]]);
    await session.step(22, "And user adds a line chart viewer with:", () => addViewerWith(page, "line chart", [["xColumnName","AGE"],["yColumnNames","WEIGHT"],["filter","${AGE} > 44"]]), [["xColumnName","AGE"],["yColumnNames","WEIGHT"],["filter","${AGE} > 44"]]);
    await session.step(26, "When user sets \"rowSource\" property of line chart viewer to \"MouseOverGroup\"", () => setProperty(page, "rowSource", el("line chart viewer"), "MouseOverGroup"));
    await session.step(27, "Then line chart viewer should show 0 rows", () => showsRows(page, el("line chart viewer"), 0));
    await session.step(28, "When user hovers over the \"slice Asian\" area of pie chart viewer", () => hoverArea(page, "slice Asian", el("pie chart viewer")));
    await session.step(29, "Then line chart viewer should show 5 rows", () => showsRows(page, el("line chart viewer"), 5));
    await session.step(30, "When user hovers over the \"slice Caucasian\" area of pie chart viewer", () => hoverArea(page, "slice Caucasian", el("pie chart viewer")));
    await session.step(31, "Then line chart viewer should show 463 rows", () => showsRows(page, el("line chart viewer"), 463));
    await session.step(32, "And no errors should have been logged", () => noErrors(page));
  });
  test("histogram is empty until a group of pie chart is hovered, then shows that group within its filter [viewer=histogram, property=valueColumnName, column=AGE, property 2=valueColumnName, column 2=AGE, source=pie chart, source property=categoryColumnName, small group=slice Asian, small rows=5, large group=slice Caucasian, large rows=463]", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:viewers.line-chart", "@realizes:viewers.histogram", "@realizes:viewers.bar-chart", "@realizes:viewers.pie-chart", "@realizes:viewers.box-plot", "@realizes:viewers.pc-plot"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(20, "Given user adds a pie chart viewer with:", () => addViewerWith(page, "pie chart", [["categoryColumnName","RACE"]]), [["categoryColumnName","RACE"]]);
    await session.step(22, "And user adds a histogram viewer with:", () => addViewerWith(page, "histogram", [["valueColumnName","AGE"],["valueColumnName","AGE"],["filter","${AGE} > 44"]]), [["valueColumnName","AGE"],["valueColumnName","AGE"],["filter","${AGE} > 44"]]);
    await session.step(26, "When user sets \"rowSource\" property of histogram viewer to \"MouseOverGroup\"", () => setProperty(page, "rowSource", el("histogram viewer"), "MouseOverGroup"));
    await session.step(27, "Then histogram viewer should show 0 rows", () => showsRows(page, el("histogram viewer"), 0));
    await session.step(28, "When user hovers over the \"slice Asian\" area of pie chart viewer", () => hoverArea(page, "slice Asian", el("pie chart viewer")));
    await session.step(29, "Then histogram viewer should show 5 rows", () => showsRows(page, el("histogram viewer"), 5));
    await session.step(30, "When user hovers over the \"slice Caucasian\" area of pie chart viewer", () => hoverArea(page, "slice Caucasian", el("pie chart viewer")));
    await session.step(31, "Then histogram viewer should show 463 rows", () => showsRows(page, el("histogram viewer"), 463));
    await session.step(32, "And no errors should have been logged", () => noErrors(page));
  });
  test("bar chart is empty until a group of pie chart is hovered, then shows that group within its filter [viewer=bar chart, property=valueColumnName, column=AGE, property 2=splitColumnName, column 2=RACE, source=pie chart, source property=categoryColumnName, small group=slice Asian, small rows=5, large group=slice Caucasian, large rows=463]", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:viewers.line-chart", "@realizes:viewers.histogram", "@realizes:viewers.bar-chart", "@realizes:viewers.pie-chart", "@realizes:viewers.box-plot", "@realizes:viewers.pc-plot"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(20, "Given user adds a pie chart viewer with:", () => addViewerWith(page, "pie chart", [["categoryColumnName","RACE"]]), [["categoryColumnName","RACE"]]);
    await session.step(22, "And user adds a bar chart viewer with:", () => addViewerWith(page, "bar chart", [["valueColumnName","AGE"],["splitColumnName","RACE"],["filter","${AGE} > 44"]]), [["valueColumnName","AGE"],["splitColumnName","RACE"],["filter","${AGE} > 44"]]);
    await session.step(26, "When user sets \"rowSource\" property of bar chart viewer to \"MouseOverGroup\"", () => setProperty(page, "rowSource", el("bar chart viewer"), "MouseOverGroup"));
    await session.step(27, "Then bar chart viewer should show 0 rows", () => showsRows(page, el("bar chart viewer"), 0));
    await session.step(28, "When user hovers over the \"slice Asian\" area of pie chart viewer", () => hoverArea(page, "slice Asian", el("pie chart viewer")));
    await session.step(29, "Then bar chart viewer should show 5 rows", () => showsRows(page, el("bar chart viewer"), 5));
    await session.step(30, "When user hovers over the \"slice Caucasian\" area of pie chart viewer", () => hoverArea(page, "slice Caucasian", el("pie chart viewer")));
    await session.step(31, "Then bar chart viewer should show 463 rows", () => showsRows(page, el("bar chart viewer"), 463));
    await session.step(32, "And no errors should have been logged", () => noErrors(page));
  });
  test("box plot is empty until a group of pie chart is hovered, then shows that group within its filter [viewer=box plot, property=categoryColumnNames, column=RACE, property 2=valueColumnName, column 2=AGE, source=pie chart, source property=categoryColumnName, small group=slice Asian, small rows=5, large group=slice Caucasian, large rows=463]", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:viewers.line-chart", "@realizes:viewers.histogram", "@realizes:viewers.bar-chart", "@realizes:viewers.pie-chart", "@realizes:viewers.box-plot", "@realizes:viewers.pc-plot"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(20, "Given user adds a pie chart viewer with:", () => addViewerWith(page, "pie chart", [["categoryColumnName","RACE"]]), [["categoryColumnName","RACE"]]);
    await session.step(22, "And user adds a box plot viewer with:", () => addViewerWith(page, "box plot", [["categoryColumnNames","RACE"],["valueColumnName","AGE"],["filter","${AGE} > 44"]]), [["categoryColumnNames","RACE"],["valueColumnName","AGE"],["filter","${AGE} > 44"]]);
    await session.step(26, "When user sets \"rowSource\" property of box plot viewer to \"MouseOverGroup\"", () => setProperty(page, "rowSource", el("box plot viewer"), "MouseOverGroup"));
    await session.step(27, "Then box plot viewer should show 0 rows", () => showsRows(page, el("box plot viewer"), 0));
    await session.step(28, "When user hovers over the \"slice Asian\" area of pie chart viewer", () => hoverArea(page, "slice Asian", el("pie chart viewer")));
    await session.step(29, "Then box plot viewer should show 5 rows", () => showsRows(page, el("box plot viewer"), 5));
    await session.step(30, "When user hovers over the \"slice Caucasian\" area of pie chart viewer", () => hoverArea(page, "slice Caucasian", el("pie chart viewer")));
    await session.step(31, "Then box plot viewer should show 463 rows", () => showsRows(page, el("box plot viewer"), 463));
    await session.step(32, "And no errors should have been logged", () => noErrors(page));
  });
  test("pc plot is empty until a group of pie chart is hovered, then shows that group within its filter [viewer=pc plot, property=columnNames, column=AGE, WEIGHT, property 2=columnNames, column 2=AGE, WEIGHT, source=pie chart, source property=categoryColumnName, small group=slice Asian, small rows=5, large group=slice Caucasian, large rows=463]", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:viewers.line-chart", "@realizes:viewers.histogram", "@realizes:viewers.bar-chart", "@realizes:viewers.pie-chart", "@realizes:viewers.box-plot", "@realizes:viewers.pc-plot"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(20, "Given user adds a pie chart viewer with:", () => addViewerWith(page, "pie chart", [["categoryColumnName","RACE"]]), [["categoryColumnName","RACE"]]);
    await session.step(22, "And user adds a pc plot viewer with:", () => addViewerWith(page, "pc plot", [["columnNames","AGE, WEIGHT"],["columnNames","AGE, WEIGHT"],["filter","${AGE} > 44"]]), [["columnNames","AGE, WEIGHT"],["columnNames","AGE, WEIGHT"],["filter","${AGE} > 44"]]);
    await session.step(26, "When user sets \"rowSource\" property of pc plot viewer to \"MouseOverGroup\"", () => setProperty(page, "rowSource", el("pc plot viewer"), "MouseOverGroup"));
    await session.step(27, "Then pc plot viewer should show 0 rows", () => showsRows(page, el("pc plot viewer"), 0));
    await session.step(28, "When user hovers over the \"slice Asian\" area of pie chart viewer", () => hoverArea(page, "slice Asian", el("pie chart viewer")));
    await session.step(29, "Then pc plot viewer should show 5 rows", () => showsRows(page, el("pc plot viewer"), 5));
    await session.step(30, "When user hovers over the \"slice Caucasian\" area of pie chart viewer", () => hoverArea(page, "slice Caucasian", el("pie chart viewer")));
    await session.step(31, "Then pc plot viewer should show 463 rows", () => showsRows(page, el("pc plot viewer"), 463));
    await session.step(32, "And no errors should have been logged", () => noErrors(page));
  });
  test("pie chart is empty until a group of bar chart is hovered, then shows that group within its filter [viewer=pie chart, property=categoryColumnName, column=RACE, property 2=categoryColumnName, column 2=RACE, source=bar chart, source property=splitColumnName, small group=bar Asian, small rows=5, large group=bar Caucasian, large rows=463]", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:viewers.line-chart", "@realizes:viewers.histogram", "@realizes:viewers.bar-chart", "@realizes:viewers.pie-chart", "@realizes:viewers.box-plot", "@realizes:viewers.pc-plot"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(20, "Given user adds a bar chart viewer with:", () => addViewerWith(page, "bar chart", [["splitColumnName","RACE"]]), [["splitColumnName","RACE"]]);
    await session.step(22, "And user adds a pie chart viewer with:", () => addViewerWith(page, "pie chart", [["categoryColumnName","RACE"],["categoryColumnName","RACE"],["filter","${AGE} > 44"]]), [["categoryColumnName","RACE"],["categoryColumnName","RACE"],["filter","${AGE} > 44"]]);
    await session.step(26, "When user sets \"rowSource\" property of pie chart viewer to \"MouseOverGroup\"", () => setProperty(page, "rowSource", el("pie chart viewer"), "MouseOverGroup"));
    await session.step(27, "Then pie chart viewer should show 0 rows", () => showsRows(page, el("pie chart viewer"), 0));
    await session.step(28, "When user hovers over the \"bar Asian\" area of bar chart viewer", () => hoverArea(page, "bar Asian", el("bar chart viewer")));
    await session.step(29, "Then pie chart viewer should show 5 rows", () => showsRows(page, el("pie chart viewer"), 5));
    await session.step(30, "When user hovers over the \"bar Caucasian\" area of bar chart viewer", () => hoverArea(page, "bar Caucasian", el("bar chart viewer")));
    await session.step(31, "Then pie chart viewer should show 463 rows", () => showsRows(page, el("pie chart viewer"), 463));
    await session.step(32, "And no errors should have been logged", () => noErrors(page));
  });
});
