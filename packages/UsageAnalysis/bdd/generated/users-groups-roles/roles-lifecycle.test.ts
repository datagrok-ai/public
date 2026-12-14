/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/users-groups-roles/roles-lifecycle.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [views.roles]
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
import {clearField, clickOn, expand, followingShouldBe, shouldBe, shouldHaveValue, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {browsePanelOpen, contextPanelOpen, dialogCloses, galleryCountHigher, galleryCountLower, groupsOnServer, noGroupOnServer, rememberGalleryCount, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {noBalloons, noErrors, pickFromContextMenu} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature, journey} from '@datagrok-libraries/bdd/runtime';

test.describe("A role from creation to deletion", () => {
  const session = feature(test, "features/users-groups-roles/roles-lifecycle.feature", import.meta.url);
  test("A role from creation to deletion", {tag: ["@journey", "@serial", "@roles", "@realizes:views.roles"]}, async ({browser}) => {
    const page = await session.page(browser);
    const run = journey(test, 3, page);
    await session.step(18, "Given user is logged in", () => loggedIn(page));
    await session.step(19, "And no role named \"BDD-RL-Role-{time}, BDD-RL-Renamed-{time}\" is on the server", () => noGroupOnServer(page, session.text("BDD-RL-Role-{time}, BDD-RL-Renamed-{time}")));
    await session.step(20, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(21, "And the context panel is open", () => contextPanelOpen(page));
    await session.step(22, "When user expands \"Platform\" tree node inside browse tree", () => expand(page, el("\"Platform\" tree node inside browse tree")));
    await session.step(23, "And user clicks on \"Platform > Roles\" tree node inside browse tree", () => clickOn(page, el("\"Platform > Roles\" tree node inside browse tree")));
    await run.scenario("The New Role dialog asks for a name, and a role is created (Roles-03, 05, 04)", async () => {
      await session.step(26, "Then the \"Roles\" view should be current", () => viewIsCurrent(page, "Roles"));
      await session.step(27, "When user remembers the gallery counter", () => rememberGalleryCount(page));
      await session.step(28, "And user clicks on \"New Role...\" button", () => clickOn(page, el("\"New Role...\" button")));
      await session.step(29, "Then \"Create New Role\" dialog should be visible", () => shouldBe(page, el("\"Create New Role\" dialog"), "visible"));
      await session.step(30, "And the following elements should be visible:", () => followingShouldBe(page, "visible", [["Name input in \"Create New Role\" dialog"],["Description input in \"Create New Role\" dialog"]]), [["Name input in \"Create New Role\" dialog"],["Description input in \"Create New Role\" dialog"]]);
      await session.step(33, "And Name input in \"Create New Role\" dialog should have value \"New Role\"", () => shouldHaveValue(page, el("Name input in \"Create New Role\" dialog"), "New Role"));
      await session.step(34, "And OK button in \"Create New Role\" dialog should be enabled", () => shouldBe(page, el("OK button in \"Create New Role\" dialog"), "enabled"));
      await session.step(35, "When user clears Name input in \"Create New Role\" dialog", () => clearField(page, el("Name input in \"Create New Role\" dialog")));
      await session.step(36, "Then Name input in \"Create New Role\" dialog should be invalid", () => shouldBe(page, el("Name input in \"Create New Role\" dialog"), "invalid"));
      await session.step(37, "And OK button in \"Create New Role\" dialog should be disabled", () => shouldBe(page, el("OK button in \"Create New Role\" dialog"), "disabled"));
      await session.step(38, "When user types \"BDD-RL-Role-{time}\" into Name input in \"Create New Role\" dialog", () => typeInto(page, session.text("BDD-RL-Role-{time}"), el("Name input in \"Create New Role\" dialog")));
      await session.step(39, "And user types \"created by the BDD suite\" into Description input in \"Create New Role\" dialog", () => typeInto(page, "created by the BDD suite", el("Description input in \"Create New Role\" dialog")));
      await session.step(40, "And user clicks on OK button in \"Create New Role\" dialog", () => clickOn(page, el("OK button in \"Create New Role\" dialog")));
      await session.step(41, "Then the \"Create New Role\" dialog should close", () => dialogCloses(page, "Create New Role"));
      await session.step(42, "And 1 role named \"BDD-RL-Role-{time}\" should be on the server", () => groupsOnServer(page, 1, session.text("BDD-RL-Role-{time}")));
      await session.step(43, "When user clicks on \"Refresh\" icon inside gallery toolbar", () => clickOn(page, el("\"Refresh\" icon inside gallery toolbar")));
      await session.step(44, "Then the gallery counter should be higher than remembered", () => galleryCountHigher(page));
      await session.step(45, "When user remembers the gallery counter", () => rememberGalleryCount(page));
      await session.step(46, "And user types \"BDD-RL-Role-{time}\" into gallery search", () => typeInto(page, session.text("BDD-RL-Role-{time}"), el("gallery search")));
      await session.step(47, "Then the gallery counter should be lower than remembered", () => galleryCountLower(page));
      await session.step(48, "And \"BDD-RL-Role-{time}\" link in gallery should be visible", () => shouldBe(page, el(session.text("\"BDD-RL-Role-{time}\" link in gallery")), "visible"));
      await session.step(49, "And no errors should have been logged", () => noErrors(page));
      await session.step(50, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    await run.scenario("Properties... renames the role and rewrites its description (Roles-09)", async () => {
      await session.step(53, "When user picks \"Properties...\" from the context menu of \"BDD-RL-Role-{time}\" link in gallery", () => pickFromContextMenu(page, "Properties...", el(session.text("\"BDD-RL-Role-{time}\" link in gallery"))));
      await session.step(54, "Then \"BDD-RL-Role-{time} Properties\" dialog should be visible", () => shouldBe(page, el(session.text("\"BDD-RL-Role-{time} Properties\" dialog")), "visible"));
      await session.step(55, "And Name input in \"BDD-RL-Role-{time} Properties\" dialog should have value \"BDD-RL-Role-{time}\"", () => shouldHaveValue(page, el(session.text("Name input in \"BDD-RL-Role-{time} Properties\" dialog")), session.text("BDD-RL-Role-{time}")));
      await session.step(56, "And Description input in \"BDD-RL-Role-{time} Properties\" dialog should have value \"created by the BDD suite\"", () => shouldHaveValue(page, el(session.text("Description input in \"BDD-RL-Role-{time} Properties\" dialog")), "created by the BDD suite"));
      await session.step(57, "When user types \"BDD-RL-Renamed-{time}\" into Name input in \"BDD-RL-Role-{time} Properties\" dialog", () => typeInto(page, session.text("BDD-RL-Renamed-{time}"), el(session.text("Name input in \"BDD-RL-Role-{time} Properties\" dialog"))));
      await session.step(58, "And user types \"renamed by the BDD suite\" into Description input in \"BDD-RL-Role-{time} Properties\" dialog", () => typeInto(page, "renamed by the BDD suite", el(session.text("Description input in \"BDD-RL-Role-{time} Properties\" dialog"))));
      await session.step(59, "And user clicks on OK button in \"BDD-RL-Role-{time} Properties\" dialog", () => clickOn(page, el(session.text("OK button in \"BDD-RL-Role-{time} Properties\" dialog"))));
      await session.step(60, "Then the \"BDD-RL-Role-{time} Properties\" dialog should close", () => dialogCloses(page, session.text("BDD-RL-Role-{time} Properties")));
      await session.step(61, "And 1 role named \"BDD-RL-Renamed-{time}\" should be on the server", () => groupsOnServer(page, 1, session.text("BDD-RL-Renamed-{time}")));
      await session.step(62, "And 0 roles named \"BDD-RL-Role-{time}\" should be on the server", () => groupsOnServer(page, 0, session.text("BDD-RL-Role-{time}")));
      await session.step(63, "When user types \"BDD-RL-Renamed-{time}\" into gallery search", () => typeInto(page, session.text("BDD-RL-Renamed-{time}"), el("gallery search")));
      await session.step(64, "Then the gallery counter should be lower than remembered", () => galleryCountLower(page));
      await session.step(65, "When user picks \"Properties...\" from the context menu of \"BDD-RL-Renamed-{time}\" link in gallery", () => pickFromContextMenu(page, "Properties...", el(session.text("\"BDD-RL-Renamed-{time}\" link in gallery"))));
      await session.step(66, "Then \"BDD-RL-Renamed-{time} Properties\" dialog should be visible", () => shouldBe(page, el(session.text("\"BDD-RL-Renamed-{time} Properties\" dialog")), "visible"));
      await session.step(67, "And Description input in \"BDD-RL-Renamed-{time} Properties\" dialog should have value \"renamed by the BDD suite\"", () => shouldHaveValue(page, el(session.text("Description input in \"BDD-RL-Renamed-{time} Properties\" dialog")), "renamed by the BDD suite"));
      await session.step(68, "When user clicks on CANCEL button in \"BDD-RL-Renamed-{time} Properties\" dialog", () => clickOn(page, el(session.text("CANCEL button in \"BDD-RL-Renamed-{time} Properties\" dialog"))));
      await session.step(69, "Then the \"BDD-RL-Renamed-{time} Properties\" dialog should close", () => dialogCloses(page, session.text("BDD-RL-Renamed-{time} Properties")));
      await session.step(70, "And no errors should have been logged", () => noErrors(page));
      await session.step(71, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    await run.scenario("Delete removes the role after confirmation (Roles-15)", async () => {
      await session.step(74, "When user picks \"Delete\" from the context menu of \"BDD-RL-Renamed-{time}\" link in gallery", () => pickFromContextMenu(page, "Delete", el(session.text("\"BDD-RL-Renamed-{time}\" link in gallery"))));
      await session.step(75, "Then \"Are you sure?\" dialog should be visible", () => shouldBe(page, el("\"Are you sure?\" dialog"), "visible"));
      await session.step(76, "When user clicks on DELETE button in \"Are you sure?\" dialog", () => clickOn(page, el("DELETE button in \"Are you sure?\" dialog")));
      await session.step(77, "Then the \"Are you sure?\" dialog should close", () => dialogCloses(page, "Are you sure?"));
      await session.step(78, "And 0 roles named \"BDD-RL-Renamed-{time}\" should be on the server", () => groupsOnServer(page, 0, session.text("BDD-RL-Renamed-{time}")));
      await session.step(79, "When user clears gallery search", () => clearField(page, el("gallery search")));
      await session.step(80, "And user types \"BDD-RL-Renamed-{time}\" into gallery search", () => typeInto(page, session.text("BDD-RL-Renamed-{time}"), el("gallery search")));
      await session.step(81, "Then \"BDD-RL-Renamed-{time}\" link in gallery should be absent", () => shouldBe(page, el(session.text("\"BDD-RL-Renamed-{time}\" link in gallery")), "absent"));
      await session.step(82, "When user clears gallery search", () => clearField(page, el("gallery search")));
      await session.step(83, "Then no errors should have been logged", () => noErrors(page));
      await session.step(84, "And no error or warning balloon should have been shown", () => noBalloons(page));
    });
    run.finish();
  });
});
