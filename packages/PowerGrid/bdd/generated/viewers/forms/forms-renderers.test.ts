/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/forms/forms-renderers.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.forms]
--- */
import {test} from '@playwright/test';
import '../../../bindings/vlaaivis.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, hoverOver, pressKeyIn, shouldBe, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnSemType, makeRowCurrent} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {addCategoricalFilter, clearSelection, filterPasses, openFilterPanel, selectWhereOneOf, selectedRowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {closeAllViews, openDataset, packageInstalled, sketcherIs} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addCardFor} from '@datagrok-libraries/bdd/bindings/tiers/viewers/filter-panel';
import {addViewer, addViewerWith, hasArea, noBalloons, noErrors, propertyShouldBe, readingAtLeast, readingHigher, readingIs, readingLower, readingReads, readingsEqual, setProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Forms viewer renderers, renderer size and the twenty-field cap", () => {
  const session = feature(test, "features/viewers/forms/forms-renderers.feature", import.meta.url);
  test("Forms viewer renderers, renderer size and the twenty-field cap", {tag: ["@journey", "@viewers", "@realizes:viewers.forms", "@GROK-18814"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 6, page);
    await session.step(24, "Given user is logged in", () => loggedIn(page));
    await session.step(25, "And the \"Chem\" package is installed", () => packageInstalled(page, "Chem"));
    await session.step(26, "And the molecule sketcher is \"OpenChemLib\"", () => sketcherIs(page, "OpenChemLib"));
    await session.step(27, "And user opens spgi dataset", () => openDataset(page, ds("spgi")));
    await session.step(28, "And user adds a forms viewer", () => addViewer(page, "forms"));
    await session.step(29, "And user makes row 1 current", () => makeRowCurrent(page, 1));
    await session.step(30, "Then forms viewer should be visible", () => shouldBe(page, el("forms viewer"), "visible"));
    await session.step(31, "And \"Structure\" column should have semantic type \"Molecule\"", () => columnSemType(page, "Structure", "Molecule"));
    await session.step(32, "And \"Core\" column should have semantic type \"Molecule\"", () => columnSemType(page, "Core", "Molecule"));
    await run.scenario("The field set stops at twenty columns, in table order, with no message", async () => {
      await session.step(35, "Then the \"fields shown\" reading of forms viewer should be 20", () => readingIs(page, "fields shown", el("forms viewer"), 20));
      await session.step(36, "And the \"fields\" reading of forms viewer should be \"Id, Structure, CAST Idea ID, Last Published Date, Chemist, Lab Notebook, Stereo Category, Series, Scaffold Names, Primary Series Name, Primary Scaffold Name, Has Unlabeled R-Groups, Core, R1, R2, R3, R100, R101, Chemical Space X, Chemical Space Y\"", () => readingReads(page, "fields", el("forms viewer"), "Id, Structure, CAST Idea ID, Last Published Date, Chemist, Lab Notebook, Stereo Category, Series, Scaffold Names, Primary Series Name, Primary Scaffold Name, Has Unlabeled R-Groups, Core, R1, R2, R3, R100, R101, Chemical Space X, Chemical Space Y"));
      await session.step(37, "And the \"fields\" and \"header labels\" readings of forms viewer should be the same", () => readingsEqual(page, "fields", "header labels", el("forms viewer")));
      await session.step(38, "And no error or warning balloon should have been shown", () => noBalloons(page));
      await session.step(39, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A molecule column is drawn on a canvas and a plain string is not", async () => {
      await session.step(42, "When user sets \"fieldsColumnNames\" property of forms viewer to \"Structure, Core, Primary Series Name\"", () => setProperty(page, "fieldsColumnNames", el("forms viewer"), "Structure, Core, Primary Series Name"));
      await session.step(43, "Then the \"field kind of Structure\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "field kind of Structure", el("forms viewer"), "canvas"));
      await session.step(44, "And the \"field kind of Core\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "field kind of Core", el("forms viewer"), "canvas"));
      await session.step(45, "And the \"field kind of Primary Series Name\" reading of forms viewer should be \"input\"", () => readingReads(page, "field kind of Primary Series Name", el("forms viewer"), "input"));
      await session.step(46, "And the \"Structure of card 1\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "Structure of card 1", el("forms viewer"), "canvas"));
      await session.step(47, "And the \"Primary Series Name of card 1\" reading of forms viewer should be \"Pyrrolidines\"", () => readingReads(page, "Primary Series Name of card 1", el("forms viewer"), "Pyrrolidines"));
      await session.step(48, "And forms viewer should have a \"field Structure of card 1\" area", () => hasArea(page, el("forms viewer"), "field Structure of card 1"));
      await session.step(49, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Renderer Size grows the canvas from small through normal to large", async () => {
      await session.step(52, "Then \"rendererSize\" property of forms viewer should be \"small\"", () => propertyShouldBe(page, "rendererSize", el("forms viewer"), "small"));
      await session.step(53, "And the \"width of Structure of card 1\" reading of forms viewer should be at least 1", () => readingAtLeast(page, "width of Structure of card 1", el("forms viewer"), 1));
      await session.step(54, "When user sets \"rendererSize\" property of forms viewer to \"normal\"", () => setProperty(page, "rendererSize", el("forms viewer"), "normal"));
      await session.step(55, "Then the \"width of Structure of card 1\" reading of forms viewer should be higher than before", () => readingHigher(page, "width of Structure of card 1", el("forms viewer")));
      await session.step(56, "And the \"height of Structure of card 1\" reading of forms viewer should be higher than before", () => readingHigher(page, "height of Structure of card 1", el("forms viewer")));
      await session.step(57, "When user sets \"rendererSize\" property of forms viewer to \"large\"", () => setProperty(page, "rendererSize", el("forms viewer"), "large"));
      await session.step(58, "Then the \"width of Structure of card 1\" reading of forms viewer should be higher than before", () => readingHigher(page, "width of Structure of card 1", el("forms viewer")));
      await session.step(59, "And the \"height of Structure of card 1\" reading of forms viewer should be higher than before", () => readingHigher(page, "height of Structure of card 1", el("forms viewer")));
      await session.step(60, "And the \"field kind of Structure\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "field kind of Structure", el("forms viewer"), "canvas"));
      await session.step(61, "When user sets \"rendererSize\" property of forms viewer to \"small\"", () => setProperty(page, "rendererSize", el("forms viewer"), "small"));
      await session.step(62, "Then the \"width of Structure of card 1\" reading of forms viewer should be lower than before", () => readingLower(page, "width of Structure of card 1", el("forms viewer")));
      await session.step(63, "And the \"height of Structure of card 1\" reading of forms viewer should be lower than before", () => readingLower(page, "height of Structure of card 1", el("forms viewer")));
      await session.step(64, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Every card of a selection carries its own molecule canvas, and a filter keeps the cards of the rows it keeps", async () => {
      await session.step(69, "When user sets \"fieldsColumnNames\" property of forms viewer to \"Structure, Core, Primary Series Name\"", () => setProperty(page, "fieldsColumnNames", el("forms viewer"), "Structure, Core, Primary Series Name"));
      await session.step(70, "And user sets \"rendererSize\" property of forms viewer to \"normal\"", () => setProperty(page, "rendererSize", el("forms viewer"), "normal"));
      await session.step(71, "And user selects rows where \"Id\" is one of \"CAST-634783, CAST-634784, CAST-634790\"", () => selectWhereOneOf(page, "Id", "CAST-634783, CAST-634784, CAST-634790"));
      await session.step(72, "Then 3 rows should be selected", () => selectedRowCount(page, 3));
      await session.step(73, "And the \"cards\" reading of forms viewer should be 5", () => readingIs(page, "cards", el("forms viewer"), 5));
      await session.step(74, "And the \"record of card 3\" reading of forms viewer should be \"1\"", () => readingReads(page, "record of card 3", el("forms viewer"), "1"));
      await session.step(75, "And the \"record of card 4\" reading of forms viewer should be \"2\"", () => readingReads(page, "record of card 4", el("forms viewer"), "2"));
      await session.step(76, "And the \"record of card 5\" reading of forms viewer should be \"8\"", () => readingReads(page, "record of card 5", el("forms viewer"), "8"));
      await session.step(77, "And the \"Structure of card 3\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "Structure of card 3", el("forms viewer"), "canvas"));
      await session.step(78, "And the \"Structure of card 5\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "Structure of card 5", el("forms viewer"), "canvas"));
      await session.step(79, "And the \"Core of card 4\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "Core of card 4", el("forms viewer"), "canvas"));
      await session.step(80, "When user adds a categorical filter on \"Primary Series Name\" keeping \"Pyrrolidines\"", () => addCategoricalFilter(page, "Primary Series Name", "Pyrrolidines"));
      await session.step(81, "Then 21 rows should pass the filter", () => filterPasses(page, 21));
      await session.step(82, "And the \"cards\" reading of forms viewer should be 4", () => readingIs(page, "cards", el("forms viewer"), 4));
      await session.step(83, "And the \"record of card 3\" reading of forms viewer should be \"1\"", () => readingReads(page, "record of card 3", el("forms viewer"), "1"));
      await session.step(84, "And the \"record of card 4\" reading of forms viewer should be \"2\"", () => readingReads(page, "record of card 4", el("forms viewer"), "2"));
      await session.step(85, "And the \"Structure of card 4\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "Structure of card 4", el("forms viewer"), "canvas"));
      await session.step(86, "And the \"Primary Series Name of card 3\" reading of forms viewer should be \"Pyrrolidines\"", () => readingReads(page, "Primary Series Name of card 3", el("forms viewer"), "Pyrrolidines"));
      await session.step(87, "When user hovers over \"Primary Series Name\" filter card", () => hoverOver(page, el("\"Primary Series Name\" filter card")));
      await session.step(88, "And user clicks on close of \"Primary Series Name\" filter card", () => clickOn(page, el("close of \"Primary Series Name\" filter card")));
      await session.step(89, "And user clears the row selection", () => clearSelection(page));
      await session.step(90, "Then 100 rows should pass the filter", () => filterPasses(page, 100));
      await session.step(91, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A substructure filter on the Structure card keeps the cards of the selected rows that hold it", async () => {
      await session.step(95, "When user sets \"fieldsColumnNames\" property of forms viewer to \"Structure, Core, Primary Series Name\"", () => setProperty(page, "fieldsColumnNames", el("forms viewer"), "Structure, Core, Primary Series Name"));
      await session.step(96, "And user selects rows where \"Id\" is one of \"CAST-634790, CAST-634791, CAST-634802, CAST-634803\"", () => selectWhereOneOf(page, "Id", "CAST-634790, CAST-634791, CAST-634802, CAST-634803"));
      await session.step(97, "Then the \"cards\" reading of forms viewer should be 6", () => readingIs(page, "cards", el("forms viewer"), 6));
      await session.step(98, "And the \"record of card 3\" reading of forms viewer should be \"8\"", () => readingReads(page, "record of card 3", el("forms viewer"), "8"));
      await session.step(99, "And the \"record of card 6\" reading of forms viewer should be \"21\"", () => readingReads(page, "record of card 6", el("forms viewer"), "21"));
      await session.step(100, "When user opens the filter panel", () => openFilterPanel(page));
      await session.step(101, "And user adds a card for \"Structure\" to the filter panel", () => addCardFor(page, "Structure"));
      await session.step(102, "And user clicks on \"Sketch\" text in \"Structure\" filter card", () => clickOn(page, el("\"Sketch\" text in \"Structure\" filter card")));
      await session.step(103, "Then sketcher dialog should be visible", () => shouldBe(page, el("sketcher dialog"), "visible"));
      await session.step(104, "When user types \"c1ccncc1\" into molecule input of sketcher dialog", () => typeInto(page, "c1ccncc1", el("molecule input of sketcher dialog")));
      await session.step(105, "And user presses Enter in molecule input of sketcher dialog", () => pressKeyIn(page, "Enter", el("molecule input of sketcher dialog")));
      await session.step(106, "And user clicks on OK button in sketcher dialog", () => clickOn(page, el("OK button in sketcher dialog")));
      await session.step(107, "Then 17 rows should pass the filter", () => filterPasses(page, 17));
      await session.step(108, "And the \"cards\" reading of forms viewer should be 4", () => readingIs(page, "cards", el("forms viewer"), 4));
      await session.step(109, "And the \"record of card 3\" reading of forms viewer should be \"9\"", () => readingReads(page, "record of card 3", el("forms viewer"), "9"));
      await session.step(110, "And the \"record of card 4\" reading of forms viewer should be \"21\"", () => readingReads(page, "record of card 4", el("forms viewer"), "21"));
      await session.step(111, "And the \"Structure of card 3\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "Structure of card 3", el("forms viewer"), "canvas"));
      await session.step(112, "And the \"Core of card 4\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "Core of card 4", el("forms viewer"), "canvas"));
      await session.step(113, "When user hovers over \"Structure\" filter card", () => hoverOver(page, el("\"Structure\" filter card")));
      await session.step(114, "And user clicks on close of \"Structure\" filter card", () => clickOn(page, el("close of \"Structure\" filter card")));
      await session.step(115, "And user clears the row selection", () => clearSelection(page));
      await session.step(116, "Then 100 rows should pass the filter", () => filterPasses(page, 100));
      await session.step(117, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("A fit column promotes Renderer Size to normal without anyone setting it", async () => {
      await session.step(120, "Given user closes all views", () => closeAllViews(page));
      await session.step(121, "And user opens curves dataset", () => openDataset(page, ds("curves")));
      await session.step(122, "And user adds a forms viewer with:", () => addViewerWith(page, "forms", [["fieldsColumnNames","smiles, multiple prefit"]]), [["fieldsColumnNames","smiles, multiple prefit"]]);
      await session.step(124, "And user makes row 1 current", () => makeRowCurrent(page, 1));
      await session.step(125, "Then forms viewer should be visible", () => shouldBe(page, el("forms viewer"), "visible"));
      await session.step(126, "And \"multiple prefit\" column should have semantic type \"fit\"", () => columnSemType(page, "multiple prefit", "fit"));
      await session.step(127, "And \"rendererSize\" property of forms viewer should be \"normal\"", () => propertyShouldBe(page, "rendererSize", el("forms viewer"), "normal"));
      await session.step(128, "And the \"field kind of multiple prefit\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "field kind of multiple prefit", el("forms viewer"), "canvas"));
      await session.step(129, "And the \"field kind of smiles\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "field kind of smiles", el("forms viewer"), "canvas"));
      await session.step(130, "And the \"multiple prefit of card 1\" reading of forms viewer should be \"canvas\"", () => readingReads(page, "multiple prefit of card 1", el("forms viewer"), "canvas"));
      await session.step(131, "And the \"width of multiple prefit of card 1\" reading of forms viewer should be 200", () => readingIs(page, "width of multiple prefit of card 1", el("forms viewer"), 200));
      await session.step(132, "And the \"height of multiple prefit of card 1\" reading of forms viewer should be 100", () => readingIs(page, "height of multiple prefit of card 1", el("forms viewer"), 100));
      await session.step(133, "And no errors should have been logged", () => noErrors(page));
    });
    run.finish();
  });
});
