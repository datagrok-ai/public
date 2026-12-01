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
import {clickOn, expand, isExpanded, selectIn, shouldBe, shouldContainText, shouldHaveValue, shouldOfferChoice, typeInto, videoShowsActorAct, videoStartsHere} from '@datagrok-libraries/bdd/bindings/common/steps';
import {openAddress} from '@datagrok-libraries/bdd/bindings/platform/browse';
import {browsePanelOpen, contextPanelOpen, contextPanelShows, dialogCloses, openScriptLink, requestsBadge, runningAccountSignedIn, scriptInSpace, scriptOnServer, sharingPaneLists, sharingUserNoNotifications, sharingUserSignedIn, signInAsSelf, signInAsSharingUser, simpleModeOff, spaceOnServer, unreadNotifications, urlShouldContain, viewIsCurrent} from '@datagrok-libraries/bdd/bindings/platform/steps';
import {infoBalloonText, noBalloons, warningBalloonText} from '@datagrok-libraries/bdd/bindings/tiers/viewers/steps';
import {el, feature} from '@datagrok-libraries/bdd/runtime';

test.describe("Asking for access, and granting it", () => {
  const session = feature(test, "features/sharing/sharing-access-requests.feature", import.meta.url);
  test("One user asks for a script by its link, another approves with changes, and the first gets in", {tag: ["@serial", "@realizes:sharing.access-requests", "@realizes:core#1887"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(35, "Given user is logged in", () => loggedIn(page));
    await session.step(36, "And simple mode is off", () => simpleModeOff(page));
    await session.step(37, "And the sharing user has no notifications, now and when the feature ends", () => sharingUserNoNotifications(page));
    await session.step(38, "And a script \"AskAccess{time}\" is on the server:", () => scriptOnServer(page, session.text("AskAccess{time}"), "//language: javascript\n//output: int answer\nanswer = 42;"));
    await session.step(44, "And a space named \"AskSpace{time}\" is on the server", () => spaceOnServer(page, session.text("AskSpace{time}")));
    await session.step(45, "And the script \"AskAccess{time}\" is in the space \"AskSpace{time}\"", () => scriptInSpace(page, session.text("AskAccess{time}"), session.text("AskSpace{time}")));
    await session.step(48, "Given the video starts here", () => videoStartsHere(page));
    await session.step(49, "And the video shows \"User 1 · requester\" as the acting user, in the act \"User 1 asks for access\"", () => videoShowsActorAct(page, "User 1 · requester", "User 1 asks for access"));
    await session.step(51, "When user signs in as the sharing user", () => signInAsSharingUser(page), undefined, "User 1 signs in");
    await session.step(53, "And user opens the address \"/u\"", () => openAddress(page, "/u"), undefined, "User 1's profile: this is who is signed in");
    await session.step(54, "Then the sharing user should be signed in", () => sharingUserSignedIn(page));
    await session.step(56, "When user opens the link of the script \"AskAccess{time}\"", () => openScriptLink(page, session.text("AskAccess{time}")), undefined, "User 1 follows a link to a script");
    await session.step(58, "Then a warning balloon containing \"You do not have access to this object\" should have been shown", () => warningBalloonText(page, "You do not have access to this object"), undefined, "User 1 has no access to it, and is offered to ask");
    await session.step(60, "When user clicks on \"Request access\" link in notification", () => clickOn(page, el("\"Request access\" link in notification")), undefined, "User 1 clicks Request access");
    await session.step(62, "And user types \"I need it for the weekly report\" into \"Message\" input in \"Request access\" dialog", () => typeInto(page, "I need it for the weekly report", el("\"Message\" input in \"Request access\" dialog")), undefined, "User 1 says what it is for");
    await session.step(64, "And user clicks on OK button in \"Request access\" dialog", () => clickOn(page, el("OK button in \"Request access\" dialog")), undefined, "User 1 sends the request");
    await session.step(66, "Then an info balloon containing \"Request sent\" should have been shown", () => infoBalloonText(page, "Request sent"), undefined, "User 1's request is sent");
    await session.step(67, "Given the video shows \"User 2 · owner\" as the acting user, in the act \"User 2 approves, with changes\"", () => videoShowsActorAct(page, "User 2 · owner", "User 2 approves, with changes"));
    await session.step(69, "When user signs in as themselves again", () => signInAsSelf(page), undefined, "User 2, the owner of the script, signs in");
    await session.step(71, "And user opens the address \"/u\"", () => openAddress(page, "/u"), undefined, "User 2's profile: another account");
    await session.step(72, "Then the running account should be signed in", () => runningAccountSignedIn(page));
    await session.step(73, "Given the browse panel is open", () => browsePanelOpen(page));
    await session.step(75, "Then Platform tree node inside browse tree should show the count of the access requests to resolve", () => requestsBadge(page, el("Platform tree node inside browse tree")), undefined, "User 2 sees one request waiting");
    await session.step(77, "When user expands Platform tree node inside browse tree", () => expand(page, el("Platform tree node inside browse tree")), undefined, "User 2 opens Platform");
    await session.step(79, "And user clicks on \"Access requests\" tree node inside browse tree", () => clickOn(page, el("\"Access requests\" tree node inside browse tree")), undefined, "User 2 opens Access requests");
    await session.step(80, "Then the \"Access requests\" view should be current", () => viewIsCurrent(page, "Access requests"));
    await session.step(82, "And \"AskAccess{time}\" access request should contain text \"asks for View on\"", () => shouldContainText(page, el(session.text("\"AskAccess{time}\" access request")), "asks for View on"), undefined, "User 2 reads who asks, and for what");
    await session.step(84, "And \"AskAccess{time}\" access request should contain text \"I need it for the weekly report\"", () => shouldContainText(page, el(session.text("\"AskAccess{time}\" access request")), "I need it for the weekly report"), undefined, "… and why");
    await session.step(86, "When user clicks on \"Approve with changes...\" button in \"AskAccess{time}\" access request", () => clickOn(page, el(session.text("\"Approve with changes...\" button in \"AskAccess{time}\" access request"))), undefined, "User 2 clicks Approve with changes");
    await session.step(88, "And user selects \"AskSpace{time} (contains it)\" in \"On\" input in \"Approve with changes\" dialog", () => selectIn(page, session.text("AskSpace{time} (contains it)"), el("\"On\" input in \"Approve with changes\" dialog")), undefined, "User 2 grants View on the whole space");
    await session.step(90, "And user clicks on OK button in \"Approve with changes\" dialog", () => clickOn(page, el("OK button in \"Approve with changes\" dialog")), undefined, "User 2 approves");
    await session.step(92, "Then an info balloon containing \"The request is approved\" should have been shown", () => infoBalloonText(page, "The request is approved"), undefined, "User 2 has approved the request");
    await session.step(93, "Given the video shows \"User 1 · requester\" as the acting user, in the act \"User 1 gets in\"", () => videoShowsActorAct(page, "User 1 · requester", "User 1 gets in"));
    await session.step(95, "When user signs in as the sharing user", () => signInAsSharingUser(page), undefined, "User 1 signs in again");
    await session.step(97, "And user opens the address \"/u\"", () => openAddress(page, "/u"), undefined, "User 1's profile again");
    await session.step(98, "Then the signed-in user should have 1 unread notification on the server", () => unreadNotifications(page, 1));
    await session.step(99, "Given the browse panel is open", () => browsePanelOpen(page));
    await session.step(101, "Given \"My stuff\" tree node inside browse tree is expanded", () => isExpanded(page, el("\"My stuff\" tree node inside browse tree")), undefined, "User 1 opens My stuff");
    await session.step(103, "When user clicks on \"My requests\" tree node inside browse tree", () => clickOn(page, el("\"My requests\" tree node inside browse tree")), undefined, "User 1 opens My requests");
    await session.step(104, "Then the \"My requests\" view should be current", () => viewIsCurrent(page, "My requests"));
    await session.step(106, "And \"AskAccess{time}\" access request should contain text \"Approved by\"", () => shouldContainText(page, el(session.text("\"AskAccess{time}\" access request")), "Approved by"), undefined, "User 1 sees the request approved in My requests");
    await session.step(108, "Given Spaces tree node inside browse tree is expanded", () => isExpanded(page, el("Spaces tree node inside browse tree")), undefined, "User 1 opens Spaces");
    await session.step(110, "Then Spaces---AskSpace{time} tree node inside browse tree should be visible", () => shouldBe(page, el(session.text("Spaces---AskSpace{time} tree node inside browse tree")), "visible"), undefined, "User 1 now sees the whole space");
    await session.step(112, "When user opens the link of the script \"AskAccess{time}\"", () => openScriptLink(page, session.text("AskAccess{time}")), undefined, "User 1 opens the script");
    await session.step(113, "Then the \"AskAccess{time}\" view should be current", () => viewIsCurrent(page, session.text("AskAccess{time}")));
    await session.step(114, "And no error or warning balloon should have been shown", () => noBalloons(page));
  });
  test("The owner approves the request as it was asked", {tag: ["@serial", "@realizes:sharing.access-requests", "@realizes:core#1887"]}, async ({browser}) => {
    const page = await session.page(browser);
    await session.step(35, "Given user is logged in", () => loggedIn(page));
    await session.step(36, "And simple mode is off", () => simpleModeOff(page));
    await session.step(37, "And the sharing user has no notifications, now and when the feature ends", () => sharingUserNoNotifications(page));
    await session.step(38, "And a script \"AskAccess{time}\" is on the server:", () => scriptOnServer(page, session.text("AskAccess{time}"), "//language: javascript\n//output: int answer\nanswer = 42;"));
    await session.step(44, "And a space named \"AskSpace{time}\" is on the server", () => spaceOnServer(page, session.text("AskSpace{time}")));
    await session.step(45, "And the script \"AskAccess{time}\" is in the space \"AskSpace{time}\"", () => scriptInSpace(page, session.text("AskAccess{time}"), session.text("AskSpace{time}")));
    await session.step(117, "When user signs in as the sharing user", () => signInAsSharingUser(page));
    await session.step(118, "And user opens the link of the script \"AskAccess{time}\"", () => openScriptLink(page, session.text("AskAccess{time}")));
    await session.step(119, "Then a warning balloon containing \"You do not have access to this object\" should have been shown", () => warningBalloonText(page, "You do not have access to this object"));
    await session.step(120, "When user clicks on \"Request access\" link in notification", () => clickOn(page, el("\"Request access\" link in notification")));
    await session.step(121, "Then \"Request access\" dialog should be visible", () => shouldBe(page, el("\"Request access\" dialog"), "visible"));
    await session.step(122, "And \"Request access\" dialog should contain text \"View\"", () => shouldContainText(page, el("\"Request access\" dialog"), "View"));
    await session.step(123, "When user clicks on OK button in \"Request access\" dialog", () => clickOn(page, el("OK button in \"Request access\" dialog")));
    await session.step(124, "Then the \"Request access\" dialog should close", () => dialogCloses(page, "Request access"));
    await session.step(125, "And an info balloon containing \"Request sent\" should have been shown", () => infoBalloonText(page, "Request sent"));
    await session.step(126, "When user signs in as themselves again", () => signInAsSelf(page));
    await session.step(127, "Given the browse panel is open", () => browsePanelOpen(page));
    await session.step(128, "And the context panel is open", () => contextPanelOpen(page));
    await session.step(129, "And Platform tree node inside browse tree is expanded", () => isExpanded(page, el("Platform tree node inside browse tree")));
    await session.step(130, "When user clicks on \"Access requests\" tree node inside browse tree", () => clickOn(page, el("\"Access requests\" tree node inside browse tree")));
    await session.step(131, "Then the page address should contain \"/requests\"", () => urlShouldContain(page, "/requests"));
    await session.step(132, "When user clicks on \"Approve with changes...\" button in \"AskAccess{time}\" access request", () => clickOn(page, el(session.text("\"Approve with changes...\" button in \"AskAccess{time}\" access request"))));
    await session.step(133, "Then \"On\" input in \"Approve with changes\" dialog should have value \"AskAccess{time}\"", () => shouldHaveValue(page, el("\"On\" input in \"Approve with changes\" dialog"), session.text("AskAccess{time}")));
    await session.step(134, "And \"On\" input in \"Approve with changes\" dialog should offer the choice \"AskSpace{time} (contains it)\"", () => shouldOfferChoice(page, el("\"On\" input in \"Approve with changes\" dialog"), session.text("AskSpace{time} (contains it)")));
    await session.step(135, "When user clicks on CANCEL button in \"Approve with changes\" dialog", () => clickOn(page, el("CANCEL button in \"Approve with changes\" dialog")));
    await session.step(136, "Then the \"Approve with changes\" dialog should close", () => dialogCloses(page, "Approve with changes"));
    await session.step(137, "When user clicks on Approve button in \"AskAccess{time}\" access request", () => clickOn(page, el(session.text("Approve button in \"AskAccess{time}\" access request"))));
    await session.step(138, "Then an info balloon containing \"The request is approved\" should have been shown", () => infoBalloonText(page, "The request is approved"));
    await session.step(139, "And \"AskAccess{time}\" access request should be absent", () => shouldBe(page, el(session.text("\"AskAccess{time}\" access request")), "absent"));
    await session.step(140, "And \"Access requests\" tree node inside browse tree should show the count of the access requests to resolve", () => requestsBadge(page, el("\"Access requests\" tree node inside browse tree")));
    await session.step(141, "Given Spaces tree node inside browse tree is expanded", () => isExpanded(page, el("Spaces tree node inside browse tree")));
    await session.step(142, "When user clicks on Spaces---AskSpace{time} tree node inside browse tree", () => clickOn(page, el(session.text("Spaces---AskSpace{time} tree node inside browse tree"))));
    await session.step(143, "And user clicks on \"AskAccess{time}\" link in gallery", () => clickOn(page, el(session.text("\"AskAccess{time}\" link in gallery"))));
    await session.step(144, "Then the context panel should show \"AskAccess{time}\"", () => contextPanelShows(page, session.text("AskAccess{time}")));
    await session.step(145, "And the sharing pane should list the sharing user", () => sharingPaneLists(page));
  });
});
