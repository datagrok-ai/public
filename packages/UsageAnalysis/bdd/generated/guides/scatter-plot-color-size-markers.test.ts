/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/guides/scatter-plot-color-size-markers.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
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
import {clickOn, enterInto, hoverOver, isExpanded, rightClickOn, selectIn, shouldBe} from '@datagrok-libraries/bdd/bindings/common/steps';
import {categoryMarkerIs, colorCodedAs} from '@datagrok-libraries/bdd/bindings/platform/data';
import {openDataset, simpleModeOff} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewerWith, areaColor, hasArea, legendItemColor, legendLists, pickColorSwatch, pickFromAreaContextMenu, propertyShouldBe} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {pickInColumnSelector} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Scatter plot: color by a gradient or by bins, size by a column, and pick the markers", () => {
  const session = feature(test, "features/guides/scatter-plot-color-size-markers.feature", import.meta.url);
  test("Color by a gradient: switch the scheme, then make one with your own colors", {tag: ["@guide", "@help:visualize/viewers"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(12, "Given user is logged in", () => loggedIn(page));
    await session.step(13, "And simple mode is off", () => simpleModeOff(page));
    await session.step(14, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(15, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["X","WEIGHT"],["Y","HEIGHT"],["Color","AGE"]]), [["X","WEIGHT"],["Y","HEIGHT"],["Color","AGE"]]);
    await session.step(19, "Then scatter plot viewer should have a \"color scale\" area", () => hasArea(page, el("scatter plot viewer"), "color scale"));
    await session.step(20, "When user picks \"Color Coding > Linear\" from the context menu of the \"header AGE\" area of grid", () => pickFromAreaContextMenu(page, "Color Coding > Linear", "header AGE", el("grid")));
    await session.step(21, "And user picks \"Color Coding > Edit...\" from the context menu of the \"header AGE\" area of grid", () => pickFromAreaContextMenu(page, "Color Coding > Edit...", "header AGE", el("grid")));
    await session.step(22, "Then \"Color-coding: AGE\" dialog should be visible", () => shouldBe(page, el("\"Color-coding: AGE\" dialog"), "visible"));
    await session.step(23, "When user clicks on Scheme input in \"Color-coding: AGE\" dialog", () => clickOn(page, el("Scheme input in \"Color-coding: AGE\" dialog")));
    await session.step(25, "And user clicks on second item", () => clickOn(page, el("second item")), undefined, "Pick another scheme from the list");
    await session.step(26, "Then \"AGE\" column should be color-coded linearly", () => colorCodedAs(page, "AGE", "linearly"));
    await session.step(27, "When user clicks on \"Edit scheme...\" action in \"Color-coding: AGE\" dialog", () => clickOn(page, el("\"Edit scheme...\" action in \"Color-coding: AGE\" dialog")));
    await session.step(28, "Then \"Edit color scheme\" dialog should be visible", () => shouldBe(page, el("\"Edit color scheme\" dialog"), "visible"));
    await session.step(29, "When user clicks on \"Stop 1 color\" button in \"Edit color scheme\" dialog", () => clickOn(page, el("\"Stop 1 color\" button in \"Edit color scheme\" dialog")));
    await session.step(30, "And user picks the color \"#1F77B4\" in the color picker dialog", () => pickColorSwatch(page, "#1F77B4"));
    await session.step(31, "And user clicks on OK button in \"18\" dialog", () => clickOn(page, el("OK button in \"18\" dialog")));
    await session.step(32, "And user clicks on \"Stop 3 color\" button in \"Edit color scheme\" dialog", () => clickOn(page, el("\"Stop 3 color\" button in \"Edit color scheme\" dialog")));
    await session.step(33, "And user picks the color \"#9467BD\" in the color picker dialog", () => pickColorSwatch(page, "#9467BD"));
    await session.step(34, "And user clicks on OK button in \"89\" dialog", () => clickOn(page, el("OK button in \"89\" dialog")));
    await session.step(35, "And user clicks on OK button in \"Edit color scheme\" dialog", () => clickOn(page, el("OK button in \"Edit color scheme\" dialog")));
    await session.step(36, "And user clicks on CLOSE button in \"Color-coding: AGE\" dialog", () => clickOn(page, el("CLOSE button in \"Color-coding: AGE\" dialog")));
    await session.step(37, "Then the \"view\" area of scatter plot viewer should contain the color \"#9467BD\"", () => areaColor(page, "view", el("scatter plot viewer"), "#9467BD"));
  });
  test("Color by bins: set the ranges and a color for each", {tag: ["@guide", "@help:visualize/viewers"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(40, "Given user is logged in", () => loggedIn(page));
    await session.step(41, "And simple mode is off", () => simpleModeOff(page));
    await session.step(42, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(43, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["X","WEIGHT"],["Y","HEIGHT"],["Color","AGE"]]), [["X","WEIGHT"],["Y","HEIGHT"],["Color","AGE"]]);
    await session.step(47, "When user picks \"Color Coding > Conditional\" from the context menu of the \"header AGE\" area of grid", () => pickFromAreaContextMenu(page, "Color Coding > Conditional", "header AGE", el("grid")));
    await session.step(48, "And user picks \"Color Coding > Edit...\" from the context menu of the \"header AGE\" area of grid", () => pickFromAreaContextMenu(page, "Color Coding > Edit...", "header AGE", el("grid")));
    await session.step(49, "Then \"Color-coding: AGE\" dialog should be visible", () => shouldBe(page, el("\"Color-coding: AGE\" dialog"), "visible"));
    await session.step(50, "When user clicks on \"Bin...\" link in \"Color-coding: AGE\" dialog", () => clickOn(page, el("\"Bin...\" link in \"Color-coding: AGE\" dialog")));
    await session.step(51, "And user enters \"3\" into \"Number of bins\" input in \"Edit\" dialog", () => enterInto(page, "3", el("\"Number of bins\" input in \"Edit\" dialog")));
    await session.step(52, "And user clicks on OK button in \"Edit\" dialog", () => clickOn(page, el("OK button in \"Edit\" dialog")));
    await session.step(53, "And user enters \"<30\" into \"Pattern 1\" text input in \"Color-coding: AGE\" dialog", () => enterInto(page, "<30", el("\"Pattern 1\" text input in \"Color-coding: AGE\" dialog")));
    await session.step(54, "And user enters \"30-60\" into \"Pattern 2\" text input in \"Color-coding: AGE\" dialog", () => enterInto(page, "30-60", el("\"Pattern 2\" text input in \"Color-coding: AGE\" dialog")));
    await session.step(55, "And user enters \">60\" into \"Pattern 3\" text input in \"Color-coding: AGE\" dialog", () => enterInto(page, ">60", el("\"Pattern 3\" text input in \"Color-coding: AGE\" dialog")));
    await session.step(56, "And user clicks on \"Color 3\" button in \"Color-coding: AGE\" dialog", () => clickOn(page, el("\"Color 3\" button in \"Color-coding: AGE\" dialog")));
    await session.step(57, "And user picks the color \"#9467BD\" in the color picker dialog", () => pickColorSwatch(page, "#9467BD"));
    await session.step(58, "And user clicks on OK button in \"65.33 - 89\" dialog", () => clickOn(page, el("OK button in \"65.33 - 89\" dialog")));
    await session.step(59, "And user clicks on CLOSE button in \"Color-coding: AGE\" dialog", () => clickOn(page, el("CLOSE button in \"Color-coding: AGE\" dialog")));
    await session.step(60, "Then the legend of scatter plot viewer should list 3 items", () => legendLists(page, el("scatter plot viewer"), 3));
    await session.step(61, "And the \">60\" item in the legend of scatter plot viewer should be colored \"#9467BD\"", () => legendItemColor(page, ">60", el("scatter plot viewer"), "#9467BD"));
  });
  test("Size the markers by a column within a min and max size", {tag: ["@guide", "@help:visualize/viewers"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(64, "Given user is logged in", () => loggedIn(page));
    await session.step(65, "And simple mode is off", () => simpleModeOff(page));
    await session.step(66, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(67, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["X","WEIGHT"],["Y","HEIGHT"]]), [["X","WEIGHT"],["Y","HEIGHT"]]);
    await session.step(70, "When user picks \"AGE\" in the \"size\" column selector of scatter plot viewer", () => pickInColumnSelector(page, "AGE", "size", el("scatter plot viewer")));
    await session.step(71, "And user hovers over scatter plot viewer", () => hoverOver(page, el("scatter plot viewer")));
    await session.step(72, "And user clicks on settings icon of scatter plot viewer", () => clickOn(page, el("settings icon of scatter plot viewer")));
    await session.step(73, "Given \"Marker\" category in context panel is expanded", () => isExpanded(page, el("\"Marker\" category in context panel")));
    await session.step(74, "When user enters \"3\" into \"Marker Min Size\" property in context panel", () => enterInto(page, "3", el("\"Marker Min Size\" property in context panel")));
    await session.step(75, "And user enters \"20\" into \"Marker Max Size\" property in context panel", () => enterInto(page, "20", el("\"Marker Max Size\" property in context panel")));
    await session.step(76, "Then \"Marker Max Size\" property of scatter plot viewer should be \"20\"", () => propertyShouldBe(page, "Marker Max Size", el("scatter plot viewer"), "20"));
  });
  test("Pick a markers column, then the shape of each category", {tag: ["@guide", "@help:visualize/viewers"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(79, "Given user is logged in", () => loggedIn(page));
    await session.step(80, "And simple mode is off", () => simpleModeOff(page));
    await session.step(81, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(82, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["X","WEIGHT"],["Y","HEIGHT"]]), [["X","WEIGHT"],["Y","HEIGHT"]]);
    await session.step(85, "When user hovers over scatter plot viewer", () => hoverOver(page, el("scatter plot viewer")));
    await session.step(86, "And user clicks on settings icon of scatter plot viewer", () => clickOn(page, el("settings icon of scatter plot viewer")));
    await session.step(87, "Given \"Marker\" category in context panel is expanded", () => isExpanded(page, el("\"Marker\" category in context panel")));
    await session.step(88, "When user selects \"SEX\" in \"Markers\" property in context panel", () => selectIn(page, "SEX", el("\"Markers\" property in context panel")));
    await session.step(89, "Then the legend of scatter plot viewer should list 2 items", () => legendLists(page, el("scatter plot viewer"), 2));
    await session.step(91, "When user right-clicks on \"F\" legend item in legend of scatter plot viewer", () => rightClickOn(page, el("\"F\" legend item in legend of scatter plot viewer")), undefined, "Right-click a category in the legend to pick its shape");
    await session.step(92, "And user clicks on \"star\" marker shape", () => clickOn(page, el("\"star\" marker shape")));
    await session.step(93, "Then the marker of \"F\" in \"SEX\" column should be \"star\"", () => categoryMarkerIs(page, "F", "SEX", "star"));
    await session.step(94, "When user right-clicks on \"M\" legend item in legend of scatter plot viewer", () => rightClickOn(page, el("\"M\" legend item in legend of scatter plot viewer")));
    await session.step(95, "And user clicks on \"triangle top\" marker shape", () => clickOn(page, el("\"triangle top\" marker shape")));
    await session.step(96, "Then the marker of \"M\" in \"SEX\" column should be \"triangle top\"", () => categoryMarkerIs(page, "M", "SEX", "triangle top"));
  });
});
