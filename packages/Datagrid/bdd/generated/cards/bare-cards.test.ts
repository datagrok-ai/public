/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/cards/bare-cards.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardCount, cardSize, cardsShown, labelsAre, noStructureBox, openDemo, structureDrawn} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {selectFirstRows, selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {openDataset} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewer, propertyShouldBe, setProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Cards with nothing configured, and cards of a table without structures", () => {
  const session = feature(test, "features/cards/bare-cards.feature", import.meta.url);
  test("With no lines the cards are their structure and ID", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(11, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"));
    await session.step(12, "When user sets \"Columns\" property of Datagrid viewer to \"[]\"", () => setProperty(page, "Columns", el("Datagrid viewer"), "[]"));
    await session.step(13, "Then the labels of Datagrid viewer should be \"Id\"", () => labelsAre(page, el("Datagrid viewer"), "Id"));
    await session.step(14, "And the cards of Datagrid viewer should be 160 px wide and 144 px tall", () => cardSize(page, el("Datagrid viewer"), 160, 144));
    await session.step(15, "And card \"CPD-104065\" in Datagrid viewer should show a structure drawing", () => structureDrawn(page, "CPD-104065", el("Datagrid viewer")));
    await session.step(16, "And Datagrid viewer should show 12 cards", () => cardCount(page, el("Datagrid viewer"), 12));
  });
  test("A table with no molecule column: cards without a structure box, named by the first column, a line apart, showing five measurements of its own", async ({browser}) => {
    const page = await session.page(browser);
    await session.step(19, "Given user is logged in", () => loggedIn(page));
    await session.step(20, "And user opens cars dataset", () => openDataset(page, ds("cars")));
    await session.step(21, "And user adds a Datagrid viewer", () => addViewer(page, "Datagrid"));
    await session.step(22, "When user selects the first 3 rows", () => selectFirstRows(page, 3));
    await session.step(23, "Then Datagrid viewer should show the cards \"alfaromeo, audi, bmw\"", () => cardsShown(page, el("Datagrid viewer"), "alfaromeo, audi, bmw"));
    await session.step(24, "And the labels of Datagrid viewer should be \"model, wheel.base, length, width, height, curb.weight\"", () => labelsAre(page, el("Datagrid viewer"), "model, wheel.base, length, width, height, curb.weight"));
    await session.step(25, "And the cards of Datagrid viewer should have no structure box", () => noStructureBox(page, el("Datagrid viewer")));
    await session.step(26, "And the cards of Datagrid viewer should be 160 px wide and 168 px tall", () => cardSize(page, el("Datagrid viewer"), 160, 168));
    await session.step(27, "And \"Header\" property of Datagrid viewer should be \"model\"", () => propertyShouldBe(page, "Header", el("Datagrid viewer"), "model"));
    await session.step(28, "And \"Columns\" property of Datagrid viewer should be \"\"", () => propertyShouldBe(page, "Columns", el("Datagrid viewer"), ""));
  });
});
