/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/howto/09-sequences/09-number-antibody-chains.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../../bindings/elements.js';
import '../../../bindings/howto-basics.js';
import '../../../bindings/howto-compute.js';
import '../../../bindings/howto-curves.js';
import '../../../bindings/howto-data-2.js';
import '../../../bindings/howto-data.js';
import '../../../bindings/howto-databases.js';
import '../../../bindings/howto-filters.js';
import '../../../bindings/howto-ml.js';
import '../../../bindings/howto-molecules.js';
import '../../../bindings/howto-more-viewers.js';
import '../../../bindings/howto-scripting.js';
import '../../../bindings/howto-viewers.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {bioReady, hoverRegionBand} from '../../../bindings/howto-sequences.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, hoverOver, shouldBe, shouldContainText, shouldHaveValue} from '@datagrok-libraries/bdd/bindings/common/steps';
import {columnTag} from '@datagrok-libraries/bdd/bindings/platform/columns';
import {newColumnNamed, pickFromTopMenu} from '@datagrok-libraries/bdd/bindings/platform/commands';
import {contextPanelClosed, openDataset, packageInstalled, simpleModeOff, toolboxPaneHidden} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {dragAreaBy, hoverArea, noBalloons, noErrors, pickFromAreaContextMenu, wheelOverAreaTimesHolding} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {gridColumnWidth, gridShowsColumns, hoverMonomer} from '@datagrok-libraries/bdd/bindings/tiers/viewers/widgets';
import {ds, el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("How-to · Sequences", () => {
  const session = feature(test, "features/howto/09-sequences/09-number-antibody-chains.feature", import.meta.url);
  test("Number antibody chains", {tag: ["@guide", "@tutorial"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(15, "Given user is logged in", () => loggedIn(page));
    await session.step(16, "And simple mode is off", () => simpleModeOff(page));
    await session.step(17, "And the \"HMM\" package is installed", () => packageInstalled(page, "HMM"));
    await session.step(18, "And user opens antibodies dataset", () => openDataset(page, ds("antibodies")));
    await session.step(19, "And the Bio package is initialized", () => bioReady(page));
    await session.step(20, "And the toolbox pane is hidden", () => toolboxPaneHidden(page));
    await session.step(21, "And the context panel is closed", () => contextPanelClosed(page));
    await session.step(22, "And the grid shows only the columns \"Antibody_ID, AntibodyHC\"", () => gridShowsColumns(page, "Antibody_ID, AntibodyHC"));
    await session.step(23, "And the \"AntibodyHC\" column of the grid is 600 px wide", () => gridColumnWidth(page, "AntibodyHC", 600));
    await session.step(25, "When user hovers over the \"cell 2 of AntibodyHC\" area of grid", () => hoverArea(page, "cell 2 of AntibodyHC", el("grid")), undefined, "493 antibodies; here their heavy chains");
    await session.step(27, "And user picks \"Bio > Annotate > Apply Numbering Scheme...\" from the top menu", () => pickFromTopMenu(page, "Bio > Annotate > Apply Numbering Scheme..."), undefined, "Bio > Annotate > Apply Numbering Scheme");
    await session.step(28, "Then \"Apply Antibody Numbering\" dialog should be visible", () => shouldBe(page, el("\"Apply Antibody Numbering\" dialog"), "visible"));
    await session.step(29, "And Scheme input in \"Apply Antibody Numbering\" dialog should have value \"imgt\"", () => shouldHaveValue(page, el("Scheme input in \"Apply Antibody Numbering\" dialog"), "imgt"));
    await session.step(31, "When user hovers over Scheme input in \"Apply Antibody Numbering\" dialog", () => hoverOver(page, el("Scheme input in \"Apply Antibody Numbering\" dialog")), undefined, "Scheme: IMGT by default; Kabat, Chothia and more too");
    await session.step(33, "And user clicks on OK button in \"Apply Antibody Numbering\" dialog", () => clickOn(page, el("OK button in \"Apply Antibody Numbering\" dialog")), undefined, "OK numbers every chain");
    await session.step(34, "Then a new column \"AntibodyHC (aligned)\" should have been added", () => newColumnNamed(page, "AntibodyHC (aligned)"));
    await session.step(35, "And \"AntibodyHC (aligned)\" column should have tag \".numberingScheme\" equal to \"imgt\"", () => columnTag(page, "AntibodyHC (aligned)", ".numberingScheme", "imgt"));
    await session.step(37, "When user hovers over monomer 30 of the \"cell 3 of AntibodyHC\" area of grid", () => hoverMonomer(page, 30, "cell 3 of AntibodyHC", el("grid")), undefined, "Frameworks and CDRs, colored on every chain");
    await session.step(38, "Then tooltip should contain text \"CDR1\"", () => shouldContainText(page, el("tooltip"), "CDR1"));
    await session.step(40, "When user hovers over the \"header AntibodyHC (aligned)\" area of grid", () => hoverArea(page, "header AntibodyHC (aligned)", el("grid")), undefined, "The new column: the chains aligned in IMGT positions");
    await session.step(42, "And user scrolls the mouse wheel down 43 times over the \"header AntibodyHC (aligned)\" area of grid holding Shift", () => wheelOverAreaTimesHolding(page, "down", 43, "header AntibodyHC (aligned)", el("grid"), "Shift"), undefined, "Shift + wheel over its header scrolls the positions");
    await session.step(43, "And user hovers over the region track under the \"position 111A of AntibodyHC (aligned) header\" area of grid", () => hoverRegionBand(page, "position 111A of AntibodyHC (aligned) header", el("grid")));
    await session.step(44, "Then tooltip should contain text \"CDR3\"", () => shouldContainText(page, el("tooltip"), "CDR3"));
    await session.step(46, "When user picks \"Annotations > Extract CDR3 as Column\" from the context menu of the \"cell 12 of AntibodyHC (aligned)\" area of grid", () => pickFromAreaContextMenu(page, "Annotations > Extract CDR3 as Column", "cell 12 of AntibodyHC (aligned)", el("grid")), undefined, "Right-click a chain: extract CDR3 as a column");
    await session.step(47, "Then a new column \"AntibodyHC (aligned)(CDR3)\" should have been added", () => newColumnNamed(page, "AntibodyHC (aligned)(CDR3)"));
    await session.step(49, "When user drags the \"column resizer AntibodyHC (aligned)(CDR3)\" area of grid by 200 pixels to the right", () => dragAreaBy(page, "column resizer AntibodyHC (aligned)(CDR3)", el("grid"), 200, "right"), undefined, "Drag its edge to widen it");
    await session.step(51, "And user hovers over the \"position 111A of AntibodyHC (aligned)(CDR3) header\" area of grid", () => hoverArea(page, "position 111A of AntibodyHC (aligned)(CDR3) header", el("grid")), undefined, "CDR3 alone, with its IMGT positions: 105 to 117");
    await session.step(52, "Then tooltip should contain text \"Position: 111A\"", () => shouldContainText(page, el("tooltip"), "Position: 111A"));
    await session.step(53, "And no error or warning balloon should have been shown", () => noBalloons(page));
    await session.step(54, "And no errors should have been logged", () => noErrors(page));
  });
});
