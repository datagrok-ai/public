/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/demos/21-oligo-toolkit.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '../../bindings/biostructure.js';
import '../../bindings/connections.js';
import '../../bindings/file-formats.js';
import '../../bindings/flow.js';
import '../../bindings/function-view.js';
import '../../bindings/grid.js';
import '../../bindings/queries.js';
import '../../bindings/tile-viewer.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {openAppOnView, zoomStructure} from '../../bindings/demo-oligo.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, selectIn, shouldContainText, shouldHaveValue, typeInto, videoSays} from '@datagrok-libraries/bdd/bindings/common/steps';
import {autostartsCompleted, browsePanelClosed, dialogCloses, simpleModeOff} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noBalloons, noErrors} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("3 · Oligonucleotides · Oligo Toolkit", () => {
  const session = feature(test, "features/demos/21-oligo-toolkit.feature", import.meta.url);
  test("One siRNA from notation to duplex", {tag: ["@guide", "@demo"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(16, "Given user is logged in", () => loggedIn(page));
    await session.step(17, "And simple mode is off", () => simpleModeOff(page));
    await session.step(18, "And the package autostarts have completed", () => autostartsCompleted(page));
    await session.step(19, "And user opens the \"Oligo Toolkit\" app on its \"Oligo Translator\" view", () => openAppOnView(page, "Oligo Toolkit", "Oligo Translator"));
    await session.step(20, "And the browse panel is closed", () => browsePanelClosed(page));
    await session.step(21, "When user types \"csAfsgCfaUfuGfaAfgGfcUfaCfaAfusUfsu\" into text area", () => typeInto(page, "csAfsgCfaUfuGfaAfgGfcUfaCfaAfusUfsu", el("text area")));
    await session.step(22, "Then \"Single sequence format\" choice input should have the value \"Axolabs\"", () => shouldHaveValue(page, el("\"Single sequence format\" choice input"), "Axolabs"));
    await session.step(23, "And \"Nucleotides\" table row should contain the text \"CAGCAUUGAAGGCUACAAUUU\"", () => shouldContainText(page, el("\"Nucleotides\" table row"), "CAGCAUUGAAGGCUACAAUUU"));
    await session.step(24, "When the video says \"One strand, every vendor notation\"", () => videoSays(page, "One strand, every vendor notation"));
    await session.step(25, "And user clicks on PATTERN tab", () => clickOn(page, el("PATTERN tab")));
    await session.step(26, "And user selects \"2'-O-Methyl\" in \"Sequence basis\" choice input", () => selectIn(page, "2'-O-Methyl", el("\"Sequence basis\" choice input")));
    await session.step(27, "And user clicks on \"Edit strands\" button", () => clickOn(page, el("\"Edit strands\" button")));
    await session.step(28, "And user selects \"2'-Fluoro\" in \"Sense modification 2\" choice input in \"Edit strands\" dialog", () => selectIn(page, "2'-Fluoro", el("\"Sense modification 2\" choice input in \"Edit strands\" dialog")));
    await session.step(29, "And user selects \"2'-Fluoro\" in \"Sense modification 4\" choice input in \"Edit strands\" dialog", () => selectIn(page, "2'-Fluoro", el("\"Sense modification 4\" choice input in \"Edit strands\" dialog")));
    await session.step(30, "And user clicks on OK button in \"Edit strands\" dialog", () => clickOn(page, el("OK button in \"Edit strands\" dialog")));
    await session.step(31, "Then the \"Edit strands\" dialog should close", () => dialogCloses(page, "Edit strands"));
    await session.step(32, "When the video says \"2'-fluoro at positions 2 and 4\"", () => videoSays(page, "2'-fluoro at positions 2 and 4"));
    await session.step(33, "And user clicks on STRUCTURE tab", () => clickOn(page, el("STRUCTURE tab")));
    await session.step(34, "And user types \"csAfsgCfaUfuGfaAfgGfcUfaCfaAfusUfsu\" into SS text area", () => typeInto(page, "csAfsgCfaUfuGfaAfgGfcUfaCfaAfusUfsu", el("SS text area")));
    await session.step(35, "And user types \"asAfsaUfuGfuAfgCfcUfuCfaAfuGfcsUfsg\" into AS text area", () => typeInto(page, "asAfsaUfuGfuAfgCfcUfuCfaAfuGfcsUfsg", el("AS text area")));
    await session.step(36, "And user clicks on the structure picture of the \"Oligo Structure\" view", () => zoomStructure(page, "Oligo Structure"));
    await session.step(37, "Then no error or warning balloon should have been shown", () => noBalloons(page));
    await session.step(38, "And no errors should have been logged", () => noErrors(page));
  });
});
