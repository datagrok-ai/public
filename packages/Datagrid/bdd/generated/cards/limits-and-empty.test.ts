/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/cards/limits-and-empty.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
--- */
import {test} from '@playwright/test';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import {cardCount, cardSize, clickOnCard, firstCards, labelsAre, messageShown, rightClickCard, statusLine} from '../../bindings/datagrid.js';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, noFileDownloaded, shouldBe, shouldContainText, watchDownloads} from '@datagrok-libraries/bdd/bindings/common/steps';
import {filterTo, resetFilter, selectFirstRows, selectNoRows} from '@datagrok-libraries/bdd/bindings/platform/data';
import {openDataset} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {addViewer, pickFromOpenMenu, setProperty} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("Up to 100,000 cards, and a line instead of none or too many", () => {
  const session = feature(test, "features/cards/limits-and-empty.feature", import.meta.url);
  test("Up to 100,000 cards, and a line instead of none or too many", {tag: ["@journey"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 4, page);
    await session.step(12, "Given user is logged in", () => loggedIn(page));
    await session.step(13, "And user opens spgi-full dataset", () => openDataset(page, ds("spgi-full")));
    await session.step(14, "And user adds a Datagrid viewer", () => addViewer(page, "Datagrid"));
    await run.scenario("Nothing selected: a line asks for a selection", async () => {
      await session.step(17, "Then Datagrid viewer should show the message \"Select rows to show them here.\"", () => messageShown(page, el("Datagrid viewer"), "Select rows to show them here."));
      await session.step(18, "And the labels of Datagrid viewer should be \"\"", () => labelsAre(page, el("Datagrid viewer"), ""));
    });
    await run.scenario("1001 selected rows are 1001 cards, and a move keeps its place as more rows come", async () => {
      await session.step(21, "When user selects the first 1000 rows", () => selectFirstRows(page, 1000));
      await session.step(22, "Then Datagrid viewer should show 1000 cards", () => cardCount(page, el("Datagrid viewer"), 1000));
      await session.step(23, "And the first cards of Datagrid viewer should be \"CAST-634783, CAST-634784, CAST-634785\"", () => firstCards(page, el("Datagrid viewer"), "CAST-634783, CAST-634784, CAST-634785"));
      await session.step(24, "And the labels of Datagrid viewer should be \"Id, Competition assay, Cellular assay 1, Whole blood assay 1, Whole blood assay 2, Cellular assay 2\"", () => labelsAre(page, el("Datagrid viewer"), "Id, Competition assay, Cellular assay 1, Whole blood assay 1, Whole blood assay 2, Cellular assay 2"));
      await session.step(25, "And the cards of Datagrid viewer should be 160 px wide and 264 px tall", () => cardSize(page, el("Datagrid viewer"), 160, 264));
      await session.step(26, "When user clicks the card \"CAST-634785\" in Datagrid viewer", () => clickOnCard(page, "CAST-634785", el("Datagrid viewer")));
      await session.step(27, "And user right-clicks the card \"CAST-634785\" in Datagrid viewer", () => rightClickCard(page, "CAST-634785", el("Datagrid viewer")));
      await session.step(28, "And user picks \"Move to top\" from the open menu", () => pickFromOpenMenu(page, "Move to top"));
      await session.step(29, "Then the first cards of Datagrid viewer should be \"CAST-634785, CAST-634783, CAST-634784\"", () => firstCards(page, el("Datagrid viewer"), "CAST-634785, CAST-634783, CAST-634784"));
      await session.step(30, "When user selects the first 1001 rows", () => selectFirstRows(page, 1001));
      await session.step(31, "Then Datagrid viewer should show 1001 cards", () => cardCount(page, el("Datagrid viewer"), 1001));
      await session.step(32, "And the first cards of Datagrid viewer should be \"CAST-634785, CAST-634783, CAST-634784\"", () => firstCards(page, el("Datagrid viewer"), "CAST-634785, CAST-634783, CAST-634784"));
      await session.step(33, "And the status line of Datagrid viewer should read \"1,001 cards, Custom order\"", () => statusLine(page, el("Datagrid viewer"), "1,001 cards, Custom order"));
      await session.step(34, "When user clicks on reset order button of Datagrid viewer", () => clickOn(page, el("reset order button of Datagrid viewer")));
      await session.step(35, "Then the first cards of Datagrid viewer should be \"CAST-634783, CAST-634784, CAST-634785\"", () => firstCards(page, el("Datagrid viewer"), "CAST-634783, CAST-634784, CAST-634785"));
      await session.step(36, "And the status line of Datagrid viewer should read \"1,001 cards\"", () => statusLine(page, el("Datagrid viewer"), "1,001 cards"));
      await session.step(37, "And user selects no rows", () => selectNoRows(page));
    });
    await run.scenario("Select mode shows every filtered row: 3624, then 874 of one series", async () => {
      await session.step(40, "When user sets \"Mode\" property of Datagrid viewer to \"Select\"", () => setProperty(page, "Mode", el("Datagrid viewer"), "Select"));
      await session.step(41, "Then Datagrid viewer should show 3624 cards", () => cardCount(page, el("Datagrid viewer"), 3624));
      await session.step(42, "When user filters rows where \"Series\" is \"Pyrrolidines\"", () => filterTo(page, "Series", "Pyrrolidines"));
      await session.step(43, "Then Datagrid viewer should show 874 cards", () => cardCount(page, el("Datagrid viewer"), 874));
      await session.step(44, "And the first cards of Datagrid viewer should be \"CAST-634783, CAST-634784, CAST-634785\"", () => firstCards(page, el("Datagrid viewer"), "CAST-634783, CAST-634784, CAST-634785"));
      await session.step(45, "When user resets the filter", () => resetFilter(page));
      await session.step(46, "And user sets \"Mode\" property of Datagrid viewer to \"Cherry pick\"", () => setProperty(page, "Mode", el("Datagrid viewer"), "Cherry pick"));
      await session.step(47, "Then Datagrid viewer should show the message \"Select rows to show them here.\"", () => messageShown(page, el("Datagrid viewer"), "Select rows to show them here."));
    });
    await run.scenario("An export of more than 1000 cards asks first; CANCEL exports nothing", async () => {
      await session.step(50, "Given user watches downloads", () => watchDownloads(page));
      await session.step(51, "When user sets \"Mode\" property of Datagrid viewer to \"Select\"", () => setProperty(page, "Mode", el("Datagrid viewer"), "Select"));
      await session.step(52, "Then Datagrid viewer should show 3624 cards", () => cardCount(page, el("Datagrid viewer"), 3624));
      await session.step(53, "When user right-clicks the card \"CAST-634783\" in Datagrid viewer", () => rightClickCard(page, "CAST-634783", el("Datagrid viewer")));
      await session.step(54, "And user picks \"Export all to PowerPoint (3624)\" from the open menu", () => pickFromOpenMenu(page, "Export all to PowerPoint (3624)"));
      await session.step(55, "Then Export to PowerPoint dialog should contain text \"Export 3,624 cards to PowerPoint, on 725 slides?\"", () => shouldContainText(page, el("Export to PowerPoint dialog"), "Export 3,624 cards to PowerPoint, on 725 slides?"));
      await session.step(56, "When user clicks on CANCEL button in Export to PowerPoint dialog", () => clickOn(page, el("CANCEL button in Export to PowerPoint dialog")));
      await session.step(57, "Then Export to PowerPoint dialog should be absent", () => shouldBe(page, el("Export to PowerPoint dialog"), "absent"));
      await session.step(58, "And no file should have been downloaded", () => noFileDownloaded(page));
      await session.step(59, "And user sets \"Mode\" property of Datagrid viewer to \"Cherry pick\"", () => setProperty(page, "Mode", el("Datagrid viewer"), "Cherry pick"));
    });
    run.finish();
  });
});
