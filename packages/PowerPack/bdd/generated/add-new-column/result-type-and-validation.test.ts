/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/add-new-column/result-type-and-validation.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [powerpack.dialogs.add-new-column]
--- */
import {test} from '@playwright/test';
import '../../bindings/enrichment.js';
import '../../bindings/home.js';
import '../../bindings/identifiers.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {previewComputes} from '../../bindings/add-new-column.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clearField, clickOn, holdsCode, pressKeyIn, selectIn, shouldBe, shouldContainText, shouldHaveText, shouldHaveValue, typeAtCaret, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnType, hasColumn, valueInRow} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {openTableOf} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noErrors, readingReads} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Add New Column: the result type, a formula the dialog refuses, and a name already taken", () => {
  const session = feature(test, "features/add-new-column/result-type-and-validation.feature", import.meta.url);
  test("Add New Column: the result type, a formula the dialog refuses, and a name already taken", {tag: ["@journey", "@realizes:powerpack.dialogs.add-new-column"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 10, page);
    await session.step(23, "Given user is logged in", () => loggedIn(page));
    await session.step(24, "And user opens a table \"calc\" with:", () => openTableOf(page, "calc", [["x","s"],["1","a"],["2","b"],["4","c"]]), [["x","s"],["1","a"],["2","b"],["4","c"]]);
    await session.step(29, "When user clicks on \"Add New Column...\" icon", () => clickOn(page, el("\"Add New Column...\" icon")));
    await session.step(30, "Then \"Add New Column\" dialog should be visible", () => shouldBe(page, el("\"Add New Column\" dialog"), "visible"));
    await run.scenario("On auto, the Type choice names the type the formula computes", async () => {
      await session.step(33, "When user types \"${x} / 2\" into formula editor", () => typeInto(page, "${x} / 2", el("formula editor")));
      await session.step(34, "Then the preview grid should show \"${x} / 2\" computed as numbers", () => previewComputes(page, "${x} / 2"));
      await session.step(35, "And column type input should have value \"auto (double)\"", () => shouldHaveValue(page, el("column type input"), "auto (double)"));
      await session.step(36, "When user clears formula editor", () => clearField(page, el("formula editor")));
      await session.step(37, "And user types \"${x} > 1\" into formula editor", () => typeInto(page, "${x} > 1", el("formula editor")));
      await session.step(38, "Then column type input should have value \"auto (bool)\"", () => shouldHaveValue(page, el("column type input"), "auto (bool)"));
      await session.step(39, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A type picked by hand is the type of the added column", async () => {
      await session.step(42, "When user clears formula editor", () => clearField(page, el("formula editor")));
      await session.step(43, "And user types \"dbl\" into column name input", () => typeInto(page, "dbl", el("column name input")));
      await session.step(44, "And user types \"${x} * 2\" into formula editor", () => typeInto(page, "${x} * 2", el("formula editor")));
      await session.step(45, "And user selects \"double\" in column type input", () => selectIn(page, "double", el("column type input")));
      await session.step(46, "And user clicks on OK button in \"Add New Column\" dialog", () => clickOn(page, el("OK button in \"Add New Column\" dialog")));
      await session.step(47, "Then \"Add New Column\" dialog should be hidden", () => shouldBe(page, el("\"Add New Column\" dialog"), "hidden"));
      await session.step(48, "And \"dbl\" column should have type \"double\"", () => columnType(page, "dbl", "double"));
      await session.step(49, "And the value of \"dbl\" column in row 3 should be \"8\"", () => valueInRow(page, "dbl", 3, "8"));
      await session.step(50, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A picked type the formula cannot give is named, and OK is disabled", async () => {
      await session.step(53, "When user clicks on \"Add New Column...\" icon", () => clickOn(page, el("\"Add New Column...\" icon")));
      await session.step(54, "Then \"Add New Column\" dialog should be visible", () => shouldBe(page, el("\"Add New Column\" dialog"), "visible"));
      await session.step(55, "When user types \"${s}\" into formula editor", () => typeInto(page, "${s}", el("formula editor")));
      await session.step(56, "And user selects \"int\" in column type input", () => selectIn(page, "int", el("column type input")));
      await session.step(57, "Then formula error should contain text \"doesn't match with current column type (int)\"", () => shouldContainText(page, el("formula error"), "doesn't match with current column type (int)"));
      await session.step(58, "And OK button in \"Add New Column\" dialog should be disabled", () => shouldBe(page, el("OK button in \"Add New Column\" dialog"), "disabled"));
      await session.step(59, "When user selects \"string\" in column type input", () => selectIn(page, "string", el("column type input")));
      await session.step(60, "Then OK button in \"Add New Column\" dialog should be enabled", () => shouldBe(page, el("OK button in \"Add New Column\" dialog"), "enabled"));
      await session.step(61, "When user clicks on CANCEL button in \"Add New Column\" dialog", () => clickOn(page, el("CANCEL button in \"Add New Column\" dialog")));
      await session.step(62, "Then \"Add New Column\" dialog should be hidden", () => shouldBe(page, el("\"Add New Column\" dialog"), "hidden"));
      await session.step(63, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A formula naming a column the table has not got is refused", async () => {
      await session.step(66, "When user clicks on \"Add New Column...\" icon", () => clickOn(page, el("\"Add New Column...\" icon")));
      await session.step(67, "Then \"Add New Column\" dialog should be visible", () => shouldBe(page, el("\"Add New Column\" dialog"), "visible"));
      await session.step(68, "When user types \"${nope} + 1\" into formula editor", () => typeInto(page, "${nope} + 1", el("formula editor")));
      await session.step(69, "Then formula error should contain text \"nope\"", () => shouldContainText(page, el("formula error"), "nope"));
      await session.step(70, "And OK button in \"Add New Column\" dialog should be disabled", () => shouldBe(page, el("OK button in \"Add New Column\" dialog"), "disabled"));
      await session.step(71, "When user clicks on CANCEL button in \"Add New Column\" dialog", () => clickOn(page, el("CANCEL button in \"Add New Column\" dialog")));
      await session.step(72, "Then \"Add New Column\" dialog should be hidden", () => shouldBe(page, el("\"Add New Column\" dialog"), "hidden"));
      await session.step(73, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A vector function inside arithmetic is a valid formula and adds its column", async () => {
      await session.step(76, "When user clicks on \"Add New Column...\" icon", () => clickOn(page, el("\"Add New Column...\" icon")));
      await session.step(77, "Then \"Add New Column\" dialog should be visible", () => shouldBe(page, el("\"Add New Column\" dialog"), "visible"));
      await session.step(78, "When user types \"running\" into column name input", () => typeInto(page, "running", el("column name input")));
      await session.step(79, "And user types \"CumSum(${x}) * 2\" into formula editor", () => typeInto(page, "CumSum(${x}) * 2", el("formula editor")));
      await session.step(80, "Then the preview grid should show \"running\" computed as numbers", () => previewComputes(page, "running"));
      await session.step(81, "When user clicks on OK button in \"Add New Column\" dialog", () => clickOn(page, el("OK button in \"Add New Column\" dialog")));
      await session.step(82, "Then \"Add New Column\" dialog should be hidden", () => shouldBe(page, el("\"Add New Column\" dialog"), "hidden"));
      await session.step(83, "And the value of \"running\" column in row 1 should be \"2\"", () => valueInRow(page, "running", 1, "2"));
      await session.step(84, "And the value of \"running\" column in row 3 should be \"14\"", () => valueInRow(page, "running", 3, "14"));
      await session.step(85, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Plain text makes the formula a text template filled in for every row", async () => {
      await session.step(88, "When user clicks on \"Add New Column...\" icon", () => clickOn(page, el("\"Add New Column...\" icon")));
      await session.step(89, "Then \"Add New Column\" dialog should be visible", () => shouldBe(page, el("\"Add New Column\" dialog"), "visible"));
      await session.step(90, "When user types \"template\" into column name input", () => typeInto(page, "template", el("column name input")));
      await session.step(91, "And user types \"${s} + ${s}\" into formula editor", () => typeInto(page, "${s} + ${s}", el("formula editor")));
      await session.step(92, "And user selects \"plain text\" in column type input", () => selectIn(page, "plain text", el("column type input")));
      await session.step(93, "And user clicks on OK button in \"Add New Column\" dialog", () => clickOn(page, el("OK button in \"Add New Column\" dialog")));
      await session.step(94, "Then \"Add New Column\" dialog should be hidden", () => shouldBe(page, el("\"Add New Column\" dialog"), "hidden"));
      await session.step(95, "And \"template\" column should have type \"string\"", () => columnType(page, "template", "string"));
      await session.step(96, "And the value of \"template\" column in row 1 should be \"a + a\"", () => valueInRow(page, "template", 1, "a + a"));
      await session.step(97, "And the value of \"template\" column in row 3 should be \"c + c\"", () => valueInRow(page, "template", 3, "c + c"));
      await session.step(98, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A name the table already has is kept apart, and OK adds it under the new name", async () => {
      await session.step(101, "When user clicks on \"Add New Column...\" icon", () => clickOn(page, el("\"Add New Column...\" icon")));
      await session.step(102, "Then \"Add New Column\" dialog should be visible", () => shouldBe(page, el("\"Add New Column\" dialog"), "visible"));
      await session.step(103, "When user types \"${x} + 10\" into formula editor", () => typeInto(page, "${x} + 10", el("formula editor")));
      await session.step(104, "Then the preview grid should show \"${x} + 10\" computed as numbers", () => previewComputes(page, "${x} + 10"));
      await session.step(105, "When user types \"x\" into column name input", () => typeInto(page, "x", el("column name input")));
      await session.step(106, "Then formula error should contain text \"Column named x already exists. Column will be named x (2)\"", () => shouldContainText(page, el("formula error"), "Column named x already exists. Column will be named x (2)"));
      await session.step(107, "When user clicks on OK button in \"Add New Column\" dialog", () => clickOn(page, el("OK button in \"Add New Column\" dialog")));
      await session.step(108, "Then \"Add New Column\" dialog should be hidden", () => shouldBe(page, el("\"Add New Column\" dialog"), "hidden"));
      await session.step(109, "And the table should have a column \"x (2)\"", () => hasColumn(page, "x (2)"));
      await session.step(110, "And the value of \"x (2)\" column in row 3 should be \"14\"", () => valueInRow(page, "x (2)", 3, "14"));
      await session.step(111, "And the value of \"x\" column in row 3 should be \"4\"", () => valueInRow(page, "x", 3, "4"));
      await session.step(112, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A number the formula computes is added as text with string, and as the formula's text with plain text", async () => {
      await session.step(115, "When user clicks on \"Add New Column...\" icon", () => clickOn(page, el("\"Add New Column...\" icon")));
      await session.step(116, "Then \"Add New Column\" dialog should be visible", () => shouldBe(page, el("\"Add New Column\" dialog"), "visible"));
      await session.step(117, "When user types \"as text\" into column name input", () => typeInto(page, "as text", el("column name input")));
      await session.step(118, "And user selects \"string\" in column type input", () => selectIn(page, "string", el("column type input")));
      await session.step(119, "And user types \"${x} + 1\" into formula editor", () => typeInto(page, "${x} + 1", el("formula editor")));
      await session.step(120, "Then the preview grid should show \"as text\" computed as numbers", () => previewComputes(page, "as text"));
      await session.step(121, "When user clicks on OK button in \"Add New Column\" dialog", () => clickOn(page, el("OK button in \"Add New Column\" dialog")));
      await session.step(122, "Then \"Add New Column\" dialog should be hidden", () => shouldBe(page, el("\"Add New Column\" dialog"), "hidden"));
      await session.step(123, "And \"as text\" column should have type \"string\"", () => columnType(page, "as text", "string"));
      await session.step(124, "And the value of \"as text\" column in row 3 should be \"5\"", () => valueInRow(page, "as text", 3, "5"));
      await session.step(125, "When user clicks on \"Add New Column...\" icon", () => clickOn(page, el("\"Add New Column...\" icon")));
      await session.step(126, "Then \"Add New Column\" dialog should be visible", () => shouldBe(page, el("\"Add New Column\" dialog"), "visible"));
      await session.step(127, "When user types \"as template\" into column name input", () => typeInto(page, "as template", el("column name input")));
      await session.step(128, "And user selects \"plain text\" in column type input", () => selectIn(page, "plain text", el("column type input")));
      await session.step(129, "And user types \"${x} + 1\" into formula editor", () => typeInto(page, "${x} + 1", el("formula editor")));
      await session.step(130, "Then the \"text of cell 3 of as template\" reading of preview grid viewer should be \"4 + 1\"", () => readingReads(page, "text of cell 3 of as template", el("preview grid viewer"), "4 + 1"));
      await session.step(131, "When user clicks on OK button in \"Add New Column\" dialog", () => clickOn(page, el("OK button in \"Add New Column\" dialog")));
      await session.step(132, "Then \"Add New Column\" dialog should be hidden", () => shouldBe(page, el("\"Add New Column\" dialog"), "hidden"));
      await session.step(133, "And \"as template\" column should have type \"string\"", () => columnType(page, "as template", "string"));
      await session.step(134, "And the value of \"as template\" column in row 3 should be \"4 + 1\"", () => valueInRow(page, "as template", 3, "4 + 1"));
      await session.step(135, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("With the formula left empty, OK adds an empty column of the picked type", async () => {
      await session.step(138, "When user clicks on \"Add New Column...\" icon", () => clickOn(page, el("\"Add New Column...\" icon")));
      await session.step(139, "Then \"Add New Column\" dialog should be visible", () => shouldBe(page, el("\"Add New Column\" dialog"), "visible"));
      await session.step(140, "When user selects \"int\" in column type input", () => selectIn(page, "int", el("column type input")));
      await session.step(141, "And user types \"notes\" into column name input", () => typeInto(page, "notes", el("column name input")));
      await session.step(142, "Then the \"text of cell 1 of notes\" reading of preview grid viewer should be \"\"", () => readingReads(page, "text of cell 1 of notes", el("preview grid viewer"), ""));
      await session.step(143, "When user clicks on OK button in \"Add New Column\" dialog", () => clickOn(page, el("OK button in \"Add New Column\" dialog")));
      await session.step(144, "Then \"Add New Column\" dialog should be hidden", () => shouldBe(page, el("\"Add New Column\" dialog"), "hidden"));
      await session.step(145, "And \"notes\" column should have type \"int\"", () => columnType(page, "notes", "int"));
      await session.step(146, "And the value of \"notes\" column in row 1 should be \"\"", () => valueInRow(page, "notes", 1, ""));
      await session.step(147, "And the value of \"notes\" column in row 3 should be \"\"", () => valueInRow(page, "notes", 3, ""));
      await session.step(148, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A colon inside quoted text is not read as a package name", async () => {
      await session.step(151, "When user clicks on \"Add New Column...\" icon", () => clickOn(page, el("\"Add New Column...\" icon")));
      await session.step(152, "Then \"Add New Column\" dialog should be visible", () => shouldBe(page, el("\"Add New Column\" dialog"), "visible"));
      await session.step(153, "When user types \"colon\" into column name input", () => typeInto(page, "colon", el("column name input")));
      await session.step(154, "And user types \"Contains(${s}, '[#6]1:[#6]:')\" into formula editor", () => typeInto(page, "Contains(${s}, '[#6]1:[#6]:')", el("formula editor")));
      await session.step(155, "And user presses End in formula editor", () => pressKeyIn(page, "End", el("formula editor")));
      await session.step(156, "And user presses ArrowLeft in formula editor", () => pressKeyIn(page, "ArrowLeft", el("formula editor")));
      await session.step(157, "And user presses ArrowLeft in formula editor", () => pressKeyIn(page, "ArrowLeft", el("formula editor")));
      await session.step(158, "And user types \"1\" at the caret", () => typeAtCaret(page, "1"));
      await session.step(159, "Then formula editor should hold the code \"Contains(${s}, '[#6]1:[#6]:1')\"", () => holdsCode(page, el("formula editor"), "Contains(${s}, '[#6]1:[#6]:1')"));
      await session.step(160, "And formula error should have the text \"\"", () => shouldHaveText(page, el("formula error"), ""));
      await session.step(161, "And OK button in \"Add New Column\" dialog should be enabled", () => shouldBe(page, el("OK button in \"Add New Column\" dialog"), "enabled"));
      await session.step(162, "When user clicks on OK button in \"Add New Column\" dialog", () => clickOn(page, el("OK button in \"Add New Column\" dialog")));
      await session.step(163, "Then \"Add New Column\" dialog should be hidden", () => shouldBe(page, el("\"Add New Column\" dialog"), "hidden"));
      await session.step(164, "And \"colon\" column should have type \"bool\"", () => columnType(page, "colon", "bool"));
      await session.step(165, "And the value of \"colon\" column in row 1 should be \"false\"", () => valueInRow(page, "colon", 1, "false"));
      await session.step(166, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
