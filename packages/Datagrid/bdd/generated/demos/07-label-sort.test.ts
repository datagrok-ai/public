/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/07-label-sort.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {dblclickLabel, firstCards, openDemo, sortArrow} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {videoSays} from '@datagrok-libraries/bdd/bindings/common/steps';
import {selectWhereOneOf} from '@datagrok-libraries/bdd/bindings/platform/data';
import {contextPanelClosed, simpleModeOff} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Datagrid · Sorting by a column", () => {
  const session = feature(test, "features/demos/07-label-sort.feature", import.meta.url);
  test("Sort the cards by a column", {tag: ["@guide", "@demo"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(9, "Given user is logged in", () => loggedIn(page));
    await session.step(10, "And simple mode is off", () => simpleModeOff(page));
    await session.step(11, "And user opens the compound cards demo", () => openDemo(page));
    await session.step(12, "And user selects rows where \"Id\" is one of \"CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-104037, CPD-103207, CPD-102709\"", () => selectWhereOneOf(page, "Id", "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-104037, CPD-103207, CPD-102709"));
    await session.step(13, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(14, "When the video says \"Double-click a label to sort by it\"", () => videoSays(page, "Double-click a label to sort by it"));
    await session.step(15, "And user double-clicks the \"IC50 [nM]\" label of Datagrid viewer", () => dblclickLabel(page, "IC50 [nM]", el("Datagrid viewer")));
    await session.step(17, "Then the first cards of Datagrid viewer should be \"CPD-106429, CPD-106868, CPD-106879\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106429, CPD-106868, CPD-106879"), undefined, "The most potent first");
    await session.step(18, "And the \"IC50 [nM]\" label of Datagrid viewer should show the sort arrow \"↑\"", () => sortArrow(page, "IC50 [nM]", el("Datagrid viewer"), "↑"));
    await session.step(19, "When the video says \"Again: descending, the >10000 first\"", () => videoSays(page, "Again: descending, the >10000 first"));
    await session.step(20, "And user double-clicks the \"IC50 [nM]\" label of Datagrid viewer", () => dblclickLabel(page, "IC50 [nM]", el("Datagrid viewer")));
    await session.step(21, "Then the first cards of Datagrid viewer should be \"CPD-104037, CPD-102709, CPD-103207\"", () => firstCards(page, el("Datagrid viewer"), "CPD-104037, CPD-102709, CPD-103207"));
    await session.step(22, "When user double-clicks the \"IC50 [nM]\" label of Datagrid viewer", () => dblclickLabel(page, "IC50 [nM]", el("Datagrid viewer")));
    await session.step(24, "Then the first cards of Datagrid viewer should be \"CPD-106879, CPD-106868, CPD-106429\"", () => firstCards(page, el("Datagrid viewer"), "CPD-106879, CPD-106868, CPD-106429"), undefined, "A third time: the table's order again");
  });
});
