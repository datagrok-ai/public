/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demo.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardsShown, freshDot, labelsAre} from '../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, isExpanded} from '@datagrok-libraries/bdd/bindings/common/steps';
import {rowCount, selectedRowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {customFiredWith, listenCustom} from '@datagrok-libraries/bdd/bindings/platform/events';
import {browsePanelOpen, packageInstalled} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noBalloons, noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {scrollGridTo} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("The Compound cards demo", () => {
  const session = feature(test, "features/demo.feature", import.meta.url);
  test("The demo opens from the demo app with its twelve selected compounds as cards", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(10, "Given user is logged in", () => loggedIn(page));
    await session.step(11, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(12, "And the \"Tutorials\" package is installed", () => packageInstalled(page, "Tutorials"));
    await session.step(13, "And Apps tree node inside browse tree is expanded", () => isExpanded(page, el("Apps tree node inside browse tree")));
    await session.step(14, "And Apps---Demo tree node inside browse tree is expanded", () => isExpanded(page, el("Apps---Demo tree node inside browse tree")));
    await session.step(15, "And Apps---Demo---Cheminformatics tree node inside browse tree is expanded", () => isExpanded(page, el("Apps---Demo---Cheminformatics tree node inside browse tree")));
    await session.step(16, "And user listens for \"demo-loaded\" custom event", () => listenCustom(page, "demo-loaded"));
    await session.step(17, "When user clicks on Apps---Demo---Cheminformatics---Compound-cards tree node inside browse tree", () => clickOn(page, el("Apps---Demo---Cheminformatics---Compound-cards tree node inside browse tree")));
    await session.step(18, "Then the \"demo-loaded\" custom event should have fired with path \"Cheminformatics | Compound cards\"", () => customFiredWith(page, "demo-loaded", "path", "Cheminformatics | Compound cards"));
    await session.step(19, "And the table should have 360 rows", () => rowCount(page, 360));
    await session.step(20, "And 12 rows should be selected", () => selectedRowCount(page, 12));
    await session.step(21, "And Datagrid viewer should show the cards \"CPD-106836, CPD-106803, CPD-106721, CPD-106624, CPD-104065, CPD-104037, CPD-104025, CPD-103994, CPD-103304, CPD-103207, CPD-103177, CPD-103170\"", () => cardsShown(page, el("Datagrid viewer"), "CPD-106836, CPD-106803, CPD-106721, CPD-106624, CPD-104065, CPD-104037, CPD-104025, CPD-103994, CPD-103304, CPD-103207, CPD-103177, CPD-103170"));
    await session.step(22, "And the labels of Datagrid viewer should be \"Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series\"", () => labelsAre(page, el("Datagrid viewer"), "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"));
    await session.step(23, "And the \"IC50 [nM]\" line of card \"CPD-106836\" in Datagrid viewer should show a freshness dot", () => freshDot(page, "IC50 [nM]", "CPD-106836", el("Datagrid viewer")));
    await session.step(25, "When user scrolls the grid to the \"IC50 Curve ID\" column", () => scrollGridTo(page, "IC50 Curve ID"));
    await session.step(26, "Then no errors should have been logged", () => noErrors(page));
    await session.step(27, "And no error or warning balloon should have been shown", () => noBalloons(page));
  });
});
