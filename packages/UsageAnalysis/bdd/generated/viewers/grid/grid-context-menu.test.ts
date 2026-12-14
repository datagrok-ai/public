/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/viewers/grid/grid-context-menu.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [viewers.grid]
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
import {clipboardHas} from '@datagrok-libraries/bdd/bindings/common/steps';
import {currentRowIs} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {currentRowValue, rowCount} from '@datagrok-libraries/bdd/bindings/platform/data';
import {openDataset} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {clickArea, closeContextMenu, hasArea, hasNoArea, menuLists, noErrors, pickFromAreaContextMenu, readingIs, rightClickArea, showsRows, wheelOverAreaTimes} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("The context menu acts on the right-clicked cell", () => {
  const session = feature(test, "features/viewers/grid/grid-context-menu.feature", import.meta.url);
  test("A right click below the current row makes the clicked row current and keeps the scroll", {tag: ["@viewers", "@realizes:viewers.grid"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(15, "Given user is logged in", () => loggedIn(page));
    await session.step(18, "Given user opens demog-1000 dataset", () => openDataset(page, ds("demog-1000")));
    await session.step(19, "Then grid should show 1000 rows", () => showsRows(page, el("grid"), 1000));
    await session.step(20, "When user clicks on the \"cell 5 of AGE\" area of grid", () => clickArea(page, "cell 5 of AGE", el("grid")));
    await session.step(21, "Then row 5 should be current", () => currentRowIs(page, 5));
    await session.step(22, "When user scrolls the mouse wheel down 60 times over the \"cell 5 of AGE\" area of grid", () => wheelOverAreaTimes(page, "down", 60, "cell 5 of AGE", el("grid")));
    await session.step(23, "Then grid should have a \"cell 1000 of AGE\" area", () => hasArea(page, el("grid"), "cell 1000 of AGE"));
    await session.step(24, "And grid should not have a \"cell 5 of AGE\" area", () => hasNoArea(page, el("grid"), "cell 5 of AGE"));
    await session.step(25, "When user right-clicks on the \"cell 1000 of AGE\" area of grid", () => rightClickArea(page, "cell 1000 of AGE", el("grid")));
    await session.step(26, "Then the open menu should list \"Current Column\"", () => menuLists(page, "Current Column"));
    await session.step(27, "And row 1000 should be current", () => currentRowIs(page, 1000));
    await session.step(28, "And the \"current row\" reading of grid should be 1000", () => readingIs(page, "current row", el("grid"), 1000));
    await session.step(29, "And grid should have a \"cell 1000 of AGE\" area", () => hasArea(page, el("grid"), "cell 1000 of AGE"));
    await session.step(30, "And grid should not have a \"cell 5 of AGE\" area", () => hasNoArea(page, el("grid"), "cell 5 of AGE"));
    await session.step(31, "When user closes the context menu", () => closeContextMenu(page));
    await session.step(32, "Then row 1000 should be current", () => currentRowIs(page, 1000));
    await session.step(33, "And grid should have a \"cell 1000 of AGE\" area", () => hasArea(page, el("grid"), "cell 1000 of AGE"));
    await session.step(34, "And grid should not have a \"cell 5 of AGE\" area", () => hasNoArea(page, el("grid"), "cell 5 of AGE"));
    await session.step(35, "And no errors should have been logged", () => noErrors(page));
  });
  test("Copy as SMILES copies the right-clicked molecule, not the one that was current", {tag: ["@viewers", "@realizes:viewers.grid"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(15, "Given user is logged in", () => loggedIn(page));
    await session.step(38, "Given user opens smiles dataset", () => openDataset(page, ds("smiles")));
    await session.step(39, "Then the table should have 1000 rows", () => rowCount(page, 1000));
    await session.step(40, "When user clicks on the \"cell 5 of canonical_smiles\" area of grid", () => clickArea(page, "cell 5 of canonical_smiles", el("grid")));
    await session.step(41, "Then row 5 should be current", () => currentRowIs(page, 5));
    await session.step(42, "And \"canonical_smiles\" of the current row should be \"FC(F)(F)c1ccc(OC2CCNCC2)cc1\"", () => currentRowValue(page, "canonical_smiles", "FC(F)(F)c1ccc(OC2CCNCC2)cc1"));
    await session.step(43, "When user picks \"Current Value > Copy as SMILES\" from the context menu of the \"cell 2 of canonical_smiles\" area of grid", () => pickFromAreaContextMenu(page, "Current Value > Copy as SMILES", "cell 2 of canonical_smiles", el("grid")));
    await session.step(44, "Then the clipboard should have the text \"COc1ccc2cc(ccc2c1)C(C)C(=O)Oc3ccc(C)cc3OC\"", () => clipboardHas(page, "COc1ccc2cc(ccc2c1)C(C)C(=O)Oc3ccc(C)cc3OC"));
    await session.step(45, "And row 2 should be current", () => currentRowIs(page, 2));
    await session.step(46, "And \"canonical_smiles\" of the current row should be \"COc1ccc2cc(ccc2c1)C(C)C(=O)Oc3ccc(C)cc3OC\"", () => currentRowValue(page, "canonical_smiles", "COc1ccc2cc(ccc2c1)C(C)C(=O)Oc3ccc(C)cc3OC"));
    await session.step(47, "And no errors should have been logged", () => noErrors(page));
  });
});
