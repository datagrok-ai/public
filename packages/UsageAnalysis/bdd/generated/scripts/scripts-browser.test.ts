/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/scripts/scripts-browser.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [views.scripts]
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
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, followingShouldBe, pressKeyIn, selectIn, shouldBe, shouldContainText, shouldHaveText, typeInto, uncheck} from '@datagrok-libraries/bdd/bindings/common/steps';
import {closeCurrentView, contextPanelOpen, contextPanelShows, dialogCloses, galleryMode, openDataset, paneCountAtLeast, pickSharingUser, scriptLogged, scriptOnServer, scriptsView, sharingPaneLists, sharingPaneListsNot, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noBalloons, noErrors, pickFromContextMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {ds, el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("The Scripts view and a script's context panel", () => {
  const session = feature(test, "features/scripts/scripts-browser.feature", import.meta.url);
  test("The Scripts view and a script's context panel", {tag: ["@journey", "@serial", "@realizes:views.scripts"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 7, page);
    await session.step(30, "Given user is logged in", () => loggedIn(page));
    await session.step(31, "And a script \"BddScriptBrowser{time}\" is on the server:", () => scriptOnServer(page, session.text("BddScriptBrowser{time}"), "//language: javascript\n//input: dataframe table\n//output: int count\n//output: string newParam\ncount = table.rowCount * table.columns.length;\nnewParam = \"test\";"));
    await session.step(40, "And the context panel is open", () => contextPanelOpen(page));
    await session.step(41, "And user opens the Scripts view", () => scriptsView(page));
    await run.scenario("The view modes and the order of the gallery", async () => {
      await session.step(44, "When user clicks on \"Switch to brief view\" icon inside gallery toolbar", () => clickOn(page, el("\"Switch to brief view\" icon inside gallery toolbar")));
      await session.step(45, "Then the gallery should be in brief mode", () => galleryMode(page, "brief"));
      await session.step(46, "When user clicks on \"Switch to grid view\" icon inside gallery toolbar", () => clickOn(page, el("\"Switch to grid view\" icon inside gallery toolbar")));
      await session.step(47, "Then the gallery should be in grid mode", () => galleryMode(page, "grid"));
      await session.step(48, "When user clicks on \"Switch to card view\" icon inside gallery toolbar", () => clickOn(page, el("\"Switch to card view\" icon inside gallery toolbar")));
      await session.step(49, "Then the gallery should be in card mode", () => galleryMode(page, "card"));
      await session.step(50, "Then no errors should have been logged", () => noErrors(page));
      await session.step(51, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    await run.scenario("A search narrows the gallery to the script", async () => {
      await session.step(54, "When user types \"BddScriptBrowser{time}\" into gallery search", () => typeInto(page, session.text("BddScriptBrowser{time}"), el("gallery search")));
      await session.step(55, "Then gallery counter should have text \"1\"", () => shouldHaveText(page, el("gallery counter"), "1"));
      await session.step(56, "And \"BddScriptBrowser{time}\" link in gallery should be visible", () => shouldBe(page, el(session.text("\"BddScriptBrowser{time}\" link in gallery")), "visible"));
      await session.step(57, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("The script fills the context panel", async () => {
      await session.step(60, "When user clicks on \"BddScriptBrowser{time}\" link in gallery", () => clickOn(page, el(session.text("\"BddScriptBrowser{time}\" link in gallery"))));
      await session.step(61, "Then the context panel should show \"BddScriptBrowser{time}\"", () => contextPanelShows(page, session.text("BddScriptBrowser{time}")));
      await session.step(62, "And the following elements should be visible:", () => followingShouldBe(page, "visible", [["\"Details\" section in context panel"],["\"Script\" section in context panel"],["\"Run\" section in context panel"],["\"Sharing\" section in context panel"],["\"Chats\" section in context panel"]]), [["\"Details\" section in context panel"],["\"Script\" section in context panel"],["\"Run\" section in context panel"],["\"Sharing\" section in context panel"],["\"Chats\" section in context panel"]]);
      await session.step(68, "When user clicks on \"Details\" pane header in context panel", () => clickOn(page, el("\"Details\" pane header in context panel")));
      await session.step(69, "Then \"Details\" section in context panel should contain text \"count, newParam\"", () => shouldContainText(page, el("\"Details\" section in context panel"), "count, newParam"));
      await session.step(70, "And \"Details\" section in context panel should contain text \"table\"", () => shouldContainText(page, el("\"Details\" section in context panel"), "table"));
      await session.step(71, "And no errors should have been logged", () => noErrors(page));
    });
    await run.scenario("Activity records what the script has been through", async () => {
      await session.step(74, "Given user opens cars dataset", () => openDataset(page, ds("cars")));
      await session.step(75, "And user opens the Scripts view", () => scriptsView(page));
      await session.step(76, "When user types \"BddScriptBrowser{time}\" into gallery search", () => typeInto(page, session.text("BddScriptBrowser{time}"), el("gallery search")));
      await session.step(77, "And user picks \"Run...\" from the context menu of \"BddScriptBrowser{time}\" link in gallery", () => pickFromContextMenu(page, "Run...", el(session.text("\"BddScriptBrowser{time}\" link in gallery"))));
      await session.step(78, "And user selects \"cars\" in Table input in \"BddScriptBrowser{time}\" dialog", () => selectIn(page, "cars", el(session.text("Table input in \"BddScriptBrowser{time}\" dialog"))));
      await session.step(79, "And user clicks on OK button in \"BddScriptBrowser{time}\" dialog", () => clickOn(page, el(session.text("OK button in \"BddScriptBrowser{time}\" dialog"))));
      await session.step(80, "Then the \"BddScriptBrowser{time}\" dialog should close", () => dialogCloses(page, session.text("BddScriptBrowser{time}")));
      await session.step(82, "Given the server has logged activity on the \"BddScriptBrowser{time}\" script", () => scriptLogged(page, session.text("BddScriptBrowser{time}")));
      await session.step(84, "When user closes the current view", () => closeCurrentView(page));
      await session.step(85, "And user opens the Scripts view", () => scriptsView(page));
      await session.step(86, "And user types \"BddScriptBrowser{time}\" into gallery search", () => typeInto(page, session.text("BddScriptBrowser{time}"), el("gallery search")));
      await session.step(87, "And user clicks on \"BddScriptBrowser{time}\" link in gallery", () => clickOn(page, el(session.text("\"BddScriptBrowser{time}\" link in gallery"))));
      await session.step(88, "Then the context panel should show \"BddScriptBrowser{time}\"", () => contextPanelShows(page, session.text("BddScriptBrowser{time}")));
      await session.step(89, "And the \"Activity\" pane of the context panel should count at least 1", () => paneCountAtLeast(page, "Activity", 1));
      await session.step(90, "And no errors should have been logged", () => noErrors(page));
      await session.step(91, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    await run.scenario("Share... gives the second account access", async () => {
      await session.step(94, "Then the sharing pane should not list the sharing user", () => sharingPaneListsNot(page));
      await session.step(95, "When user picks \"Share...\" from the context menu of \"BddScriptBrowser{time}\" link in gallery", () => pickFromContextMenu(page, "Share...", el(session.text("\"BddScriptBrowser{time}\" link in gallery"))));
      await session.step(96, "Then \"Share BddScriptBrowser{time}\" dialog should be visible", () => shouldBe(page, el(session.text("\"Share BddScriptBrowser{time}\" dialog")), "visible"));
      await session.step(97, "When user picks the sharing user in \"User, group, or email\" input in \"Share BddScriptBrowser{time}\" dialog", () => pickSharingUser(page, el(session.text("\"User, group, or email\" input in \"Share BddScriptBrowser{time}\" dialog"))));
      await session.step(98, "And user unchecks \"Send notifications\" input in \"Share BddScriptBrowser{time}\" dialog", () => uncheck(page, el(session.text("\"Send notifications\" input in \"Share BddScriptBrowser{time}\" dialog"))));
      await session.step(99, "And user clicks on OK button in \"Share BddScriptBrowser{time}\" dialog", () => clickOn(page, el(session.text("OK button in \"Share BddScriptBrowser{time}\" dialog"))));
      await session.step(100, "Then the \"Share BddScriptBrowser{time}\" dialog should close", () => dialogCloses(page, session.text("Share BddScriptBrowser{time}")));
      await session.step(101, "When user clicks on \"BddScriptBrowser{time}\" link in gallery", () => clickOn(page, el(session.text("\"BddScriptBrowser{time}\" link in gallery"))));
      await session.step(102, "Then the sharing pane should list the sharing user", () => sharingPaneLists(page));
      await session.step(103, "And no errors should have been logged", () => noErrors(page));
      await session.step(104, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    await run.scenario("A chat message stays on the script", async () => {
      await session.step(107, "When user clicks on \"Chats\" pane header in context panel", () => clickOn(page, el("\"Chats\" pane header in context panel")));
      await session.step(108, "When user types \"bdd chat {time}\" into chat input in context panel", () => typeInto(page, session.text("bdd chat {time}"), el("chat input in context panel")));
      await session.step(109, "And user presses Enter in chat input in context panel", () => pressKeyIn(page, "Enter", el("chat input in context panel")));
      await session.step(110, "Then \"Chats\" section in context panel should contain text \"bdd chat {time}\"", () => shouldContainText(page, el("\"Chats\" section in context panel"), session.text("bdd chat {time}")));
      await session.step(111, "And no errors should have been logged", () => noErrors(page));
      await session.step(112, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    await run.scenario("Edit... opens the script in the editor", async () => {
      await session.step(115, "Given user opens the Scripts view", () => scriptsView(page));
      await session.step(116, "When user types \"BddScriptBrowser{time}\" into gallery search", () => typeInto(page, session.text("BddScriptBrowser{time}"), el("gallery search")));
      await session.step(117, "And user picks \"Edit...\" from the context menu of \"BddScriptBrowser{time}\" link in gallery", () => pickFromContextMenu(page, "Edit...", el(session.text("\"BddScriptBrowser{time}\" link in gallery"))));
      await session.step(118, "Then the \"BddScriptBrowser{time}\" view should be current", () => viewIsCurrent(page, session.text("BddScriptBrowser{time}")));
      await session.step(119, "And code editor should contain the text \"//name: BddScriptBrowser{time}\"", () => shouldContainText(page, el("code editor"), session.text("//name: BddScriptBrowser{time}")));
      await session.step(120, "And no errors should have been logged", () => noErrors(page));
      await session.step(121, "When user closes the current view", () => closeCurrentView(page));
      await session.step(122, "And user opens the Scripts view", () => scriptsView(page));
    });
    run.finish();
  });
});
