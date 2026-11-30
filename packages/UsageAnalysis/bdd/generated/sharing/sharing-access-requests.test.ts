/* eslint-disable max-len */
/* eslint-disable comma-spacing */
/* eslint-disable quotes */
/* ---
generated: features/sharing/sharing-access-requests.feature
generator: @datagrok-libraries/bdd — do not edit; run `grok-bdd compile` to regenerate
sub_features_covered: [sharing.access-requests, core#1887]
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
import '../../bindings/trellis-plot.js';
import '@datagrok-libraries/bdd/bindings/common/kinds';
import '@datagrok-libraries/bdd/bindings/common/parameter-types';
import '@datagrok-libraries/bdd/bindings/platform/datasets';
import '@datagrok-libraries/bdd/bindings/platform/elements';
import '@datagrok-libraries/bdd/bindings/tiers/molecules/crux';
import {loggedIn} from '@datagrok-libraries/bdd/bindings/common/session';
import {clickOn, expand, isExpanded, selectIn, shouldBe, shouldContainText, shouldHaveValue, shouldOfferChoice, typeInto} from '@datagrok-libraries/bdd/bindings/common/steps';
import {browsePanelOpen, contextPanelOpen, contextPanelShows, dialogCloses, openScriptLink, requestsBadge, runningAccountSignedIn, scriptInSpace, scriptOnServer, sharingPaneLists, sharingUserNoNotifications, sharingUserSignedIn, signInAsSelf, signInAsSharingUser, simpleModeOff, spaceOnServer, unreadNotifications, urlShouldContain, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {infoBalloonText, noBalloons, warningBalloonText} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Asking for access, and granting it", () => {
  const session = feature(test, "features/sharing/sharing-access-requests.feature", import.meta.url);
  test("A user asks for a script by its link, the owner approves, and the user opens it", {tag: ["@serial", "@realizes:sharing.access-requests", "@realizes:core#1887"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(28, "Given user is logged in", () => loggedIn(page));
    await session.step(29, "And simple mode is off", () => simpleModeOff(page));
    await session.step(30, "And the sharing user has no notifications, now and when the feature ends", () => sharingUserNoNotifications(page));
    await session.step(31, "And a script \"AskAccess{time}\" is on the server:", () => scriptOnServer(page, session.text("AskAccess{time}"), "//language: javascript\n//output: int answer\nanswer = 42;"));
    await session.step(37, "And a space named \"AskSpace{time}\" is on the server", () => spaceOnServer(page, session.text("AskSpace{time}")));
    await session.step(39, "And the script \"AskAccess{time}\" is in the space \"AskSpace{time}\"", () => scriptInSpace(page, session.text("AskAccess{time}"), session.text("AskSpace{time}")), undefined, "The owner keeps a private script in a space");
    await session.step(40, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(41, "And Spaces tree node inside browse tree is expanded", () => isExpanded(page, el("Spaces tree node inside browse tree")));
    await session.step(42, "When user clicks on Spaces---AskSpace{time} tree node inside browse tree", () => clickOn(page, el(session.text("Spaces---AskSpace{time} tree node inside browse tree"))));
    await session.step(43, "Then the \"AskSpace{time}\" view should be current", () => viewIsCurrent(page, session.text("AskSpace{time}")));
    await session.step(44, "And \"AskAccess{time}\" link in gallery should be visible", () => shouldBe(page, el(session.text("\"AskAccess{time}\" link in gallery")), "visible"));
    await session.step(48, "When user signs in as the sharing user", () => signInAsSharingUser(page), undefined, "Another user signs in");
    await session.step(49, "Then the sharing user should be signed in", () => sharingUserSignedIn(page));
    await session.step(51, "When user opens the link of the script \"AskAccess{time}\"", () => openScriptLink(page, session.text("AskAccess{time}")), undefined, "They follow a link to the script");
    await session.step(52, "Then a warning balloon containing \"You do not have access to this object\" should have been shown", () => warningBalloonText(page, "You do not have access to this object"));
    await session.step(53, "When user clicks on \"Request access\" link in notification", () => clickOn(page, el("\"Request access\" link in notification")));
    await session.step(54, "Then \"Request access\" dialog should be visible", () => shouldBe(page, el("\"Request access\" dialog"), "visible"));
    await session.step(55, "And \"Request access\" dialog should contain text \"View\"", () => shouldContainText(page, el("\"Request access\" dialog"), "View"));
    await session.step(56, "When user types \"I need it for the weekly report\" into \"Message\" input in \"Request access\" dialog", () => typeInto(page, "I need it for the weekly report", el("\"Message\" input in \"Request access\" dialog")));
    await session.step(57, "And user clicks on OK button in \"Request access\" dialog", () => clickOn(page, el("OK button in \"Request access\" dialog")));
    await session.step(58, "Then the \"Request access\" dialog should close", () => dialogCloses(page, "Request access"));
    await session.step(59, "And an info balloon containing \"Request sent\" should have been shown", () => infoBalloonText(page, "Request sent"));
    await session.step(61, "When user signs in as themselves again", () => signInAsSelf(page), undefined, "The owner signs in");
    await session.step(62, "Then the running account should be signed in", () => runningAccountSignedIn(page));
    await session.step(63, "Given the browse panel is open", () => browsePanelOpen(page));
    await session.step(65, "Then Platform tree node inside browse tree should show the count of the access requests to resolve", () => requestsBadge(page, el("Platform tree node inside browse tree")), undefined, "Platform shows how many requests wait for the owner");
    await session.step(66, "When user expands Platform tree node inside browse tree", () => expand(page, el("Platform tree node inside browse tree")));
    await session.step(68, "Then \"Access requests\" tree node inside browse tree should show the count of the access requests to resolve", () => requestsBadge(page, el("\"Access requests\" tree node inside browse tree")), undefined, "Expanded, the count is on Access requests");
    await session.step(69, "When user clicks on \"Access requests\" tree node inside browse tree", () => clickOn(page, el("\"Access requests\" tree node inside browse tree")));
    await session.step(70, "Then the \"Access requests\" view should be current", () => viewIsCurrent(page, "Access requests"));
    await session.step(71, "And the page address should contain \"/requests\"", () => urlShouldContain(page, "/requests"));
    await session.step(72, "And \"AskAccess{time}\" access request should contain text \"asks for View on\"", () => shouldContainText(page, el(session.text("\"AskAccess{time}\" access request")), "asks for View on"));
    await session.step(73, "And \"AskAccess{time}\" access request should contain text \"I need it for the weekly report\"", () => shouldContainText(page, el(session.text("\"AskAccess{time}\" access request")), "I need it for the weekly report"));
    await session.step(74, "When user clicks on Approve button in \"AskAccess{time}\" access request", () => clickOn(page, el(session.text("Approve button in \"AskAccess{time}\" access request"))));
    await session.step(75, "Then an info balloon containing \"The request is approved\" should have been shown", () => infoBalloonText(page, "The request is approved"));
    await session.step(76, "And \"AskAccess{time}\" access request should be absent", () => shouldBe(page, el(session.text("\"AskAccess{time}\" access request")), "absent"));
    await session.step(78, "And \"Access requests\" tree node inside browse tree should show the count of the access requests to resolve", () => requestsBadge(page, el("\"Access requests\" tree node inside browse tree")), undefined, "Nothing is left to resolve");
    await session.step(80, "When user signs in as the sharing user", () => signInAsSharingUser(page), undefined, "The user who asked signs in again");
    await session.step(81, "Then the signed-in user should have 1 unread notification on the server", () => unreadNotifications(page, 1));
    await session.step(83, "When user opens the link of the script \"AskAccess{time}\"", () => openScriptLink(page, session.text("AskAccess{time}")), undefined, "The same link now opens the script");
    await session.step(84, "Then the \"AskAccess{time}\" view should be current", () => viewIsCurrent(page, session.text("AskAccess{time}")));
    await session.step(85, "And no error or warning balloon should have been shown", () => noBalloons(page));
  });
  test("The owner approves with changes, granting on the space that contains the script", {tag: ["@serial", "@realizes:sharing.access-requests", "@realizes:core#1887"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(28, "Given user is logged in", () => loggedIn(page));
    await session.step(29, "And simple mode is off", () => simpleModeOff(page));
    await session.step(30, "And the sharing user has no notifications, now and when the feature ends", () => sharingUserNoNotifications(page));
    await session.step(31, "And a script \"AskAccess{time}\" is on the server:", () => scriptOnServer(page, session.text("AskAccess{time}"), "//language: javascript\n//output: int answer\nanswer = 42;"));
    await session.step(37, "And a space named \"AskSpace{time}\" is on the server", () => spaceOnServer(page, session.text("AskSpace{time}")));
    await session.step(39, "And the script \"AskAccess{time}\" is in the space \"AskSpace{time}\"", () => scriptInSpace(page, session.text("AskAccess{time}"), session.text("AskSpace{time}")), undefined, "The owner keeps a private script in a space");
    await session.step(40, "And the browse panel is open", () => browsePanelOpen(page));
    await session.step(41, "And Spaces tree node inside browse tree is expanded", () => isExpanded(page, el("Spaces tree node inside browse tree")));
    await session.step(42, "When user clicks on Spaces---AskSpace{time} tree node inside browse tree", () => clickOn(page, el(session.text("Spaces---AskSpace{time} tree node inside browse tree"))));
    await session.step(43, "Then the \"AskSpace{time}\" view should be current", () => viewIsCurrent(page, session.text("AskSpace{time}")));
    await session.step(44, "And \"AskAccess{time}\" link in gallery should be visible", () => shouldBe(page, el(session.text("\"AskAccess{time}\" link in gallery")), "visible"));
    await session.step(88, "When user signs in as the sharing user", () => signInAsSharingUser(page));
    await session.step(89, "And user opens the link of the script \"AskAccess{time}\"", () => openScriptLink(page, session.text("AskAccess{time}")));
    await session.step(90, "Then a warning balloon containing \"You do not have access to this object\" should have been shown", () => warningBalloonText(page, "You do not have access to this object"));
    await session.step(91, "When user clicks on \"Request access\" link in notification", () => clickOn(page, el("\"Request access\" link in notification")));
    await session.step(92, "And user clicks on OK button in \"Request access\" dialog", () => clickOn(page, el("OK button in \"Request access\" dialog")));
    await session.step(93, "Then an info balloon containing \"Request sent\" should have been shown", () => infoBalloonText(page, "Request sent"));
    await session.step(94, "When user signs in as themselves again", () => signInAsSelf(page));
    await session.step(95, "Given the browse panel is open", () => browsePanelOpen(page));
    await session.step(96, "And the context panel is open", () => contextPanelOpen(page));
    await session.step(97, "And Platform tree node inside browse tree is expanded", () => isExpanded(page, el("Platform tree node inside browse tree")));
    await session.step(98, "When user clicks on \"Access requests\" tree node inside browse tree", () => clickOn(page, el("\"Access requests\" tree node inside browse tree")));
    await session.step(99, "And user clicks on \"Approve with changes...\" button in \"AskAccess{time}\" access request", () => clickOn(page, el(session.text("\"Approve with changes...\" button in \"AskAccess{time}\" access request"))));
    await session.step(100, "Then \"Approve with changes\" dialog should be visible", () => shouldBe(page, el("\"Approve with changes\" dialog"), "visible"));
    await session.step(101, "And \"On\" input in \"Approve with changes\" dialog should have value \"AskAccess{time}\"", () => shouldHaveValue(page, el("\"On\" input in \"Approve with changes\" dialog"), session.text("AskAccess{time}")));
    await session.step(102, "And \"On\" input in \"Approve with changes\" dialog should offer the choice \"AskSpace{time} (contains it)\"", () => shouldOfferChoice(page, el("\"On\" input in \"Approve with changes\" dialog"), session.text("AskSpace{time} (contains it)")));
    await session.step(103, "When user selects \"AskSpace{time} (contains it)\" in \"On\" input in \"Approve with changes\" dialog", () => selectIn(page, session.text("AskSpace{time} (contains it)"), el("\"On\" input in \"Approve with changes\" dialog")));
    await session.step(104, "And user clicks on OK button in \"Approve with changes\" dialog", () => clickOn(page, el("OK button in \"Approve with changes\" dialog")));
    await session.step(105, "Then the \"Approve with changes\" dialog should close", () => dialogCloses(page, "Approve with changes"));
    await session.step(106, "And an info balloon containing \"The request is approved\" should have been shown", () => infoBalloonText(page, "The request is approved"));
    await session.step(107, "And \"AskAccess{time}\" access request should be absent", () => shouldBe(page, el(session.text("\"AskAccess{time}\" access request")), "absent"));
    await session.step(108, "Given Spaces tree node inside browse tree is expanded", () => isExpanded(page, el("Spaces tree node inside browse tree")));
    await session.step(109, "When user clicks on Spaces---AskSpace{time} tree node inside browse tree", () => clickOn(page, el(session.text("Spaces---AskSpace{time} tree node inside browse tree"))));
    await session.step(110, "Then the context panel should show \"AskSpace{time}\"", () => contextPanelShows(page, session.text("AskSpace{time}")));
    await session.step(111, "And the sharing pane should list the sharing user", () => sharingPaneLists(page));
  });
});
