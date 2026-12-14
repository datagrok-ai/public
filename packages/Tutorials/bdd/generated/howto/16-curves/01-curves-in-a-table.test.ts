/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/howto/16-curves/01-curves-in-a-table.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../../bindings/elements.js';
import '../../../bindings/howto-basics.js';
import '../../../bindings/howto-compute.js';
import '../../../bindings/howto-data-2.js';
import '../../../bindings/howto-data.js';
import '../../../bindings/howto-databases.js';
import '../../../bindings/howto-filters.js';
import '../../../bindings/howto-ml.js';
import '../../../bindings/howto-molecules.js';
import '../../../bindings/howto-more-viewers.js';
import '../../../bindings/howto-scripting.js';
import '../../../bindings/howto-sequences.js';
import '../../../bindings/howto-viewers.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {clickBesideCurve, hoverCurvePoint, noPointLeftOut} from '../../../bindings/howto-curves.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, doubleClickOn, expand, isExpanded, shouldBe} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnSemType} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {rowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {autostartsCompleted, browsePanelOpen, contextPanelClosed, packageInstalled, simpleModeOff, toolboxPaneHidden, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {doubleClickArea, hoverArea, noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("How-to · Curves", () => {
  const session = feature(test, "features/howto/16-curves/01-curves-in-a-table.feature", import.meta.url);
  test("Dose-response curves in a table", {tag: ["@guide", "@tutorial"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(17, "Given user is logged in", () => loggedIn(page));
    await session.step(18, "And simple mode is off", () => simpleModeOff(page));
    await session.step(19, "And the \"Curves\" package is installed", () => packageInstalled(page, "Curves"));
    await session.step(20, "And the \"Chem\" package is installed", () => packageInstalled(page, "Chem"));
    await session.step(21, "And the package autostarts have completed", () => autostartsCompleted(page));
    await session.step(22, "And the toolbox pane is hidden", () => toolboxPaneHidden(page));
    await session.step(23, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(24, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(25, "And Files tree node inside browse tree is expanded", () => isExpanded(page, el("Files tree node inside browse tree")));
    await session.step(26, "And Files---App-Data tree node inside browse tree is expanded", () => isExpanded(page, el("Files---App-Data tree node inside browse tree")));
    await session.step(28, "When user expands Files---App-Data---Curves tree node inside browse tree", () => expand(page, el("Files---App-Data---Curves tree node inside browse tree")), undefined, "Sample curves: Files > App Data > Curves > demo");
    await session.step(29, "And user expands Files---App-Data---Curves---demo tree node inside browse tree", () => expand(page, el("Files---App-Data---Curves---demo tree node inside browse tree")));
    await session.step(30, "And user double-clicks on Files---App-Data---Curves---demo---Assay_Curves.csv tree node inside browse tree", () => doubleClickOn(page, el("Files---App-Data---Curves---demo---Assay_Curves.csv tree node inside browse tree")));
    await session.step(31, "Then the \"Assay_Curves\" view should be current", () => viewIsCurrent(page, "Assay_Curves"));
    await session.step(32, "And the table should have 43 rows", () => rowCount(page, 43));
    await session.step(33, "And \"Fitted Curve\" column should have semantic type \"fit\"", () => columnSemType(page, "Fitted Curve", "fit"));
    await session.step(35, "When user hovers over the \"cell 1 of Fitted Curve\" area of grid", () => hoverArea(page, "cell 1 of Fitted Curve", el("grid")), undefined, "Each cell draws a curve: its points and the fit");
    await session.step(37, "And user hovers over point 12 of the curve in the \"cell 1 of Fitted Curve\" area of grid", () => hoverCurvePoint(page, 12, "cell 1 of Fitted Curve", el("grid")), undefined, "Point at a measurement: its concentration and response");
    await session.step(39, "And user clicks on \"Context Panel\" status bar toggle", () => clickOn(page, el("\"Context Panel\" status bar toggle")), undefined, "Open the context panel, then click a curve");
    await session.step(40, "And user clicks on the \"cell 1 of Fitted Curve\" area of grid beside its curve", () => clickBesideCurve(page, "cell 1 of Fitted Curve", el("grid")));
    await session.step(41, "Then no point of the curve in row 1 of the \"Fitted Curve\" column should be left out", () => noPointLeftOut(page, 1, "Fitted Curve"));
    await session.step(42, "And \"Chart\" pane in context panel should be visible", () => shouldBe(page, el("\"Chart\" pane in context panel"), "visible"));
    await session.step(44, "When user expands Chart accordion header in context panel", () => expand(page, el("Chart accordion header in context panel")), undefined, "Chart: the same curve, larger, with its axes labelled");
    await session.step(46, "And user expands Fit accordion header in context panel", () => expand(page, el("Fit accordion header in context panel")), undefined, "Fit: IC50, Hill slope, R² and more, fitted in your browser");
    await session.step(47, "Then \"IC50\" input in context panel should be visible", () => shouldBe(page, el("\"IC50\" input in context panel"), "visible"));
    await session.step(49, "When user double-clicks on the \"cell 1 of Fitted Curve\" area of grid", () => doubleClickArea(page, "cell 1 of Fitted Curve", el("grid")), undefined, "Double-click a curve to open it in a window");
    await session.step(50, "Then \"Edit chart\" dialog should be visible", () => shouldBe(page, el("\"Edit chart\" dialog"), "visible"));
    await session.step(51, "And no point of the curve in row 1 of the \"Fitted Curve\" column should be left out", () => noPointLeftOut(page, 1, "Fitted Curve"));
    await session.step(52, "When user clicks on \"Close\" button in \"Edit chart\" dialog", () => clickOn(page, el("\"Close\" button in \"Edit chart\" dialog")));
    await session.step(53, "Then \"Edit chart\" dialog should be absent", () => shouldBe(page, el("\"Edit chart\" dialog"), "absent"));
    await session.step(54, "And no errors should have been logged", () => noErrors(page));
  });
});
