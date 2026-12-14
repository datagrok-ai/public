/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/02-columns-dialog.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {dropLineOnto, hoverLine, labelsAre, lineReads, openDemo} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clearField, clickOn, hoverOver, shouldBe, typeInto, videoSays} from '@datagrok-libraries/bdd/bindings/common/steps';
import {selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {contextPanelClosed, simpleModeOff} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Datagrid · Choosing the columns", () => {
  const session = feature(test, "features/demos/02-columns-dialog.feature", import.meta.url);
  test("Add a column and join two in the Columns dialog", {tag: ["@guide", "@demo"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And simple mode is off", () => simpleModeOff(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207"));
    await session.step(13, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(14, "When the video says \"The cards show the columns of the viewer's Columns property\"", () => videoSays(page, "The cards show the columns of the viewer's Columns property"));
    await session.step(15, "And user hovers over Datagrid viewer", () => hoverOver(page, el("Datagrid viewer")));
    await session.step(16, "And user clicks on settings icon of Datagrid viewer", () => clickOn(page, el("settings icon of Datagrid viewer")));
    await session.step(17, "And user clicks on ellipsis of Columns property", () => clickOn(page, el("ellipsis of Columns property")));
    await session.step(18, "Then Columns dialog should be visible", () => shouldBe(page, el("Columns dialog"), "visible"));
    await session.step(19, "When the video says \"Find a column and add it\"", () => videoSays(page, "Find a column and add it"));
    await session.step(20, "And user types \"sel\" into \"Find and add columns\" typeahead", () => typeInto(page, "sel", el("\"Find and add columns\" typeahead")));
    await session.step(21, "And user clicks on \"Selectivity\" option", () => clickOn(page, el("\"Selectivity\" option")));
    await session.step(22, "And user clears \"Find and add columns\" typeahead", () => clearField(page, el("\"Find and add columns\" typeahead")));
    await session.step(23, "And user clicks on title of Columns dialog", () => clickOn(page, el("title of Columns dialog")));
    await session.step(24, "And the video says \"Drop a column onto another to join them\"", () => videoSays(page, "Drop a column onto another to join them"));
    await session.step(25, "And user drops the \"LogD\" line onto the \"pIC50\" line", () => dropLineOnto(page, "LogD", "pIC50"));
    await session.step(26, "And user clicks on OK button in Columns dialog", () => clickOn(page, el("OK button in Columns dialog")));
    await session.step(28, "Then the \"LogD / pIC50\" line of card \"CPD-104065\" in Datagrid viewer should read \"3.65/7.02\"", () => lineReads(page, "LogD / pIC50", "CPD-104065", el("Datagrid viewer"), "3.65/7.02"), undefined, "LogD and pIC50 side by side, Selectivity at the end");
    await session.step(29, "And the labels of Datagrid viewer should be \"Id, IC50 [nM], LogD / pIC50, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series, Selectivity\"", () => labelsAre(page, el("Datagrid viewer"), "Id, IC50 [nM], LogD / pIC50, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series, Selectivity"));
    await session.step(30, "When user hovers over the \"LogD / pIC50\" line of card \"CPD-106868\" in Datagrid viewer", () => hoverLine(page, "LogD / pIC50", "CPD-106868", el("Datagrid viewer")));
    await session.step(31, "Then no errors should have been logged", () => noErrors(page));
  });
});
