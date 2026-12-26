/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/formula-lines/formula-lines-dialog-validity.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.scatter-plot, powerpack.dialogs.formula-lines]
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
import {clickOn, enterInto, pasteInto, shouldBe, shouldHaveValue, typeAtCaret} from '@datagrok-libraries/bdd/bindings/common/steps';
import {setTableTagText, tableTagContains} from '@datagrok-libraries/bdd/bindings/platform/data';
import {dialogCloses, openDataset} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewerWith, clickArea, doubleClickArea, hasArea, noErrors, pickFromContextMenu, pickFromOpenMenu, propertyShouldContain, readingIs, resizeTo} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("The OK button of the Formula Lines dialog follows the validity of the items", () => {
  const session = feature(test, "features/formula-lines/formula-lines-dialog-validity.feature", import.meta.url);
  test("Clicking through the table's bands leaves OK enabled, and an edit of another line is saved", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:powerpack.dialogs.formula-lines"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(14, "When user sets the \".formula-lines\" tag of the table to:", () => setTableTagText(page, ".formula-lines", "[{\"type\": \"band\", \"title\": \"Light\", \"formula\": \"${WEIGHT} < 80\", \"column2\": \"HEIGHT\"},\n {\"type\": \"band\", \"title\": \"Tallest\", \"formula\": \"${HEIGHT} > max\", \"column2\": \"WEIGHT\"},\n {\"type\": \"band\", \"title\": \"Middle\", \"formula\": \"${WEIGHT} in(80, 100)\", \"column2\": \"HEIGHT\"},\n {\"type\": \"line\", \"title\": \"Tall\", \"formula\": \"${HEIGHT} = 185\"}]"));
    await session.step(21, "And user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["xColumnName","WEIGHT"],["yColumnName","HEIGHT"]]), [["xColumnName","WEIGHT"],["yColumnName","HEIGHT"]]);
    await session.step(24, "And user resizes scatter plot viewer to 800 by 500", () => resizeTo(page, el("scatter plot viewer"), 800, 500));
    await session.step(25, "Then scatter plot viewer should have a \"formula band Light\" area", () => hasArea(page, el("scatter plot viewer"), "formula band Light"));
    await session.step(26, "When user picks \"Tools > Formula Lines...\" from the context menu of scatter plot viewer", () => pickFromContextMenu(page, "Tools > Formula Lines...", el("scatter plot viewer")));
    await session.step(27, "And user clicks on \"DataFrame\" tab in \"Formula Lines\" dialog", () => clickOn(page, el("\"DataFrame\" tab in \"Formula Lines\" dialog")));
    await session.step(28, "And user clicks on the \"cell 1 of title\" area of grid in \"Formula Lines\" dialog", () => clickArea(page, "cell 1 of title", el("grid in \"Formula Lines\" dialog")));
    await session.step(29, "Then the \"current row\" reading of grid in \"Formula Lines\" dialog should be 1", () => readingIs(page, "current row", el("grid in \"Formula Lines\" dialog"), 1));
    await session.step(30, "And OK button in \"Formula Lines\" dialog should be enabled", () => shouldBe(page, el("OK button in \"Formula Lines\" dialog"), "enabled"));
    await session.step(31, "When user clicks on the \"cell 2 of title\" area of grid in \"Formula Lines\" dialog", () => clickArea(page, "cell 2 of title", el("grid in \"Formula Lines\" dialog")));
    await session.step(32, "Then the \"current row\" reading of grid in \"Formula Lines\" dialog should be 2", () => readingIs(page, "current row", el("grid in \"Formula Lines\" dialog"), 2));
    await session.step(33, "And OK button in \"Formula Lines\" dialog should be enabled", () => shouldBe(page, el("OK button in \"Formula Lines\" dialog"), "enabled"));
    await session.step(34, "When user clicks on the \"cell 4 of title\" area of grid in \"Formula Lines\" dialog", () => clickArea(page, "cell 4 of title", el("grid in \"Formula Lines\" dialog")));
    await session.step(35, "And user enters \"Tall people\" into Title input in \"Formula Lines\" dialog", () => enterInto(page, "Tall people", el("Title input in \"Formula Lines\" dialog")));
    await session.step(36, "And user clicks OK button in \"Formula Lines\" dialog", () => clickOn(page, el("OK button in \"Formula Lines\" dialog")));
    await session.step(37, "Then the \"Formula Lines\" dialog should close", () => dialogCloses(page, "Formula Lines"));
    await session.step(38, "And the \".formula-lines\" tag of the table should contain \"Tall people\"", () => tableTagContains(page, ".formula-lines", "Tall people"));
    await session.step(39, "And no errors should have been logged", () => noErrors(page));
  });
  test("A click on a formula in the list goes to its field, where the fixed line can be saved", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:powerpack.dialogs.formula-lines"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(42, "Given user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["xColumnName","WEIGHT"],["yColumnName","HEIGHT"]]), [["xColumnName","WEIGHT"],["yColumnName","HEIGHT"]]);
    await session.step(45, "When user picks \"Tools > Formula Lines...\" from the context menu of scatter plot viewer", () => pickFromContextMenu(page, "Tools > Formula Lines...", el("scatter plot viewer")));
    await session.step(46, "And user clicks on \"ADD NEW\" button in \"Formula Lines\" dialog", () => clickOn(page, el("\"ADD NEW\" button in \"Formula Lines\" dialog")));
    await session.step(47, "And user picks \"Line\" from the open menu", () => pickFromOpenMenu(page, "Line"));
    await session.step(48, "And user pastes \"${HEIGHT} - ${WEIGHT} = 1\" into \"Formula\" input in \"Formula Lines\" dialog", () => pasteInto(page, "${HEIGHT} - ${WEIGHT} = 1", el("\"Formula\" input in \"Formula Lines\" dialog")));
    await session.step(49, "Then OK button in \"Formula Lines\" dialog should be disabled", () => shouldBe(page, el("OK button in \"Formula Lines\" dialog"), "disabled"));
    await session.step(50, "When user clicks on \"ADD NEW\" button in \"Formula Lines\" dialog", () => clickOn(page, el("\"ADD NEW\" button in \"Formula Lines\" dialog")));
    await session.step(51, "And user picks \"Line - Horizontal\" from the open menu", () => pickFromOpenMenu(page, "Line - Horizontal"));
    await session.step(52, "And user clicks on the \"cell 1 of formula\" area of grid in \"Formula Lines\" dialog", () => clickArea(page, "cell 1 of formula", el("grid in \"Formula Lines\" dialog")));
    await session.step(53, "Then editor of Value input in \"Formula Lines\" dialog should be focused", () => shouldBe(page, el("editor of Value input in \"Formula Lines\" dialog"), "focused"));
    await session.step(54, "When user clicks on the \"cell 2 of formula\" area of grid in \"Formula Lines\" dialog", () => clickArea(page, "cell 2 of formula", el("grid in \"Formula Lines\" dialog")));
    await session.step(55, "Then the \"current row\" reading of grid in \"Formula Lines\" dialog should be 2", () => readingIs(page, "current row", el("grid in \"Formula Lines\" dialog"), 2));
    await session.step(56, "When user types \"0\" at the caret", () => typeAtCaret(page, "0"));
    await session.step(57, "Then \"Formula\" input in \"Formula Lines\" dialog should have value \"${HEIGHT} - ${WEIGHT} = 10\"", () => shouldHaveValue(page, el("\"Formula\" input in \"Formula Lines\" dialog"), "${HEIGHT} - ${WEIGHT} = 10"));
    await session.step(58, "When user double-clicks on the \"cell 2 of formula\" area of grid in \"Formula Lines\" dialog", () => doubleClickArea(page, "cell 2 of formula", el("grid in \"Formula Lines\" dialog")));
    await session.step(59, "Then cell editor should be absent", () => shouldBe(page, el("cell editor"), "absent"));
    await session.step(60, "When user pastes \"${HEIGHT} = ${WEIGHT} + 1\" into \"Formula\" input in \"Formula Lines\" dialog", () => pasteInto(page, "${HEIGHT} = ${WEIGHT} + 1", el("\"Formula\" input in \"Formula Lines\" dialog")));
    await session.step(61, "Then OK button in \"Formula Lines\" dialog should be enabled", () => shouldBe(page, el("OK button in \"Formula Lines\" dialog"), "enabled"));
    await session.step(62, "When user clicks OK button in \"Formula Lines\" dialog", () => clickOn(page, el("OK button in \"Formula Lines\" dialog")));
    await session.step(63, "Then the \"Formula Lines\" dialog should close", () => dialogCloses(page, "Formula Lines"));
    await session.step(64, "And \"formulaLines\" property of scatter plot viewer should contain \"${HEIGHT} = ${WEIGHT} + 1\"", () => propertyShouldContain(page, "formulaLines", el("scatter plot viewer"), "${HEIGHT} = ${WEIGHT} + 1"));
    await session.step(65, "And no errors should have been logged", () => noErrors(page));
  });
  test("A region with an invalid first formula is not saved while the user edits the second one", {tag: ["@viewers", "@realizes:viewers.scatter-plot", "@realizes:powerpack.dialogs.formula-lines"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(68, "Given user adds a scatter plot viewer with:", () => addViewerWith(page, "scatter plot", [["xColumnName","WEIGHT"],["yColumnName","HEIGHT"]]), [["xColumnName","WEIGHT"],["yColumnName","HEIGHT"]]);
    await session.step(71, "When user picks \"Tools > Formula Lines...\" from the context menu of scatter plot viewer", () => pickFromContextMenu(page, "Tools > Formula Lines...", el("scatter plot viewer")));
    await session.step(72, "And user clicks on \"ADD NEW\" button in \"Formula Lines\" dialog", () => clickOn(page, el("\"ADD NEW\" button in \"Formula Lines\" dialog")));
    await session.step(73, "And user picks \"Region - Formula Lines\" from the open menu", () => pickFromOpenMenu(page, "Region - Formula Lines"));
    await session.step(74, "And user pastes \"${HEIGHT} = ${WEIGHT} -\" into \"Formula 1\" input in \"Formula Lines\" dialog", () => pasteInto(page, "${HEIGHT} = ${WEIGHT} -", el("\"Formula 1\" input in \"Formula Lines\" dialog")));
    await session.step(75, "Then \"Formula 1\" input in \"Formula Lines\" dialog should be invalid", () => shouldBe(page, el("\"Formula 1\" input in \"Formula Lines\" dialog"), "invalid"));
    await session.step(76, "And OK button in \"Formula Lines\" dialog should be disabled", () => shouldBe(page, el("OK button in \"Formula Lines\" dialog"), "disabled"));
    await session.step(77, "When user pastes \"${HEIGHT} = ${WEIGHT} + 10\" into \"Formula 2\" input in \"Formula Lines\" dialog", () => pasteInto(page, "${HEIGHT} = ${WEIGHT} + 10", el("\"Formula 2\" input in \"Formula Lines\" dialog")));
    await session.step(78, "Then \"Formula 2\" input in \"Formula Lines\" dialog should be valid", () => shouldBe(page, el("\"Formula 2\" input in \"Formula Lines\" dialog"), "valid"));
    await session.step(79, "And OK button in \"Formula Lines\" dialog should be disabled", () => shouldBe(page, el("OK button in \"Formula Lines\" dialog"), "disabled"));
    await session.step(80, "When user pastes \"${HEIGHT} = ${HEIGHT} + 5\" into \"Formula 1\" input in \"Formula Lines\" dialog", () => pasteInto(page, "${HEIGHT} = ${HEIGHT} + 5", el("\"Formula 1\" input in \"Formula Lines\" dialog")));
    await session.step(81, "Then \"Formula 1\" input in \"Formula Lines\" dialog should be invalid", () => shouldBe(page, el("\"Formula 1\" input in \"Formula Lines\" dialog"), "invalid"));
    await session.step(82, "And OK button in \"Formula Lines\" dialog should be disabled", () => shouldBe(page, el("OK button in \"Formula Lines\" dialog"), "disabled"));
    await session.step(83, "When user pastes \"${HEIGHT} = ${WEIGHT} - 10\" into \"Formula 1\" input in \"Formula Lines\" dialog", () => pasteInto(page, "${HEIGHT} = ${WEIGHT} - 10", el("\"Formula 1\" input in \"Formula Lines\" dialog")));
    await session.step(84, "Then OK button in \"Formula Lines\" dialog should be enabled", () => shouldBe(page, el("OK button in \"Formula Lines\" dialog"), "enabled"));
    await session.step(85, "When user clicks OK button in \"Formula Lines\" dialog", () => clickOn(page, el("OK button in \"Formula Lines\" dialog")));
    await session.step(86, "Then the \"Formula Lines\" dialog should close", () => dialogCloses(page, "Formula Lines"));
    await session.step(87, "And \"annotationRegions\" property of scatter plot viewer should contain \"${HEIGHT} = ${WEIGHT} - 10\"", () => propertyShouldContain(page, "annotationRegions", el("scatter plot viewer"), "${HEIGHT} = ${WEIGHT} - 10"));
    await session.step(88, "And no errors should have been logged", () => noErrors(page));
  });
});
