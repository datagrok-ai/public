@serial @realizes:sharing.access-requests @realizes:core#1887
Feature: Asking for access, and granting it
  A user who follows a link to something they may not see gets a view in its place, No access: it
  says "You do not have access to this object" and takes the request right there, the permission
  named and a message optional; once sent it reads "Request sent" with My requests and Withdraw, and
  it turns into the object when the request is approved. Whoever can grant finds the request as a
  card under Browse > Platform > Access requests, counted on the tree (on Platform while it is
  collapsed, on Access requests once it is expanded), and approves it as asked, or with changes: on a
  space that contains the object, to a group of the requester, or by adding the requester to a group
  that already has the permission.
  The one who asked finds the request, and how it ended, under My stuff > My requests.

  The entities are this feature's own, made through the API and deleted when the feature ends, their
  grants with them: the script AskAccess{time}, private to the running account, inside the root space
  AskSpace{time}. A request a scenario leaves pending is denied before the script goes. The second
  account is the library's sharing user; it signs in on the feature's page, and its notifications
  are emptied before and after, so the one it gets for the approval is the feature's.

  Not claimed here, and why: who may resolve a request, what an approval grants and what a denial
  leaves are the server's answers (ApiTests, Dapi: access requests; datlas permission_requests_test);
  the "You have N permission requests" notification of the running account is one record the server
  keeps for it and rewrites, never the feature's to delete, so the tree's count stands for it; Deny
  and the group choices of Approve with changes are the same dialog and endpoint with other values.

  The count on the tree is claimed against the requests the server lists for the account, since a
  stand can hold requests other than this feature's.

  The first scenario is the one filmed (`grok-bdd guide`, the `# caption:` lines), in three acts: the
  video starts after the fixtures, opens each act with a card and keeps the frame in the colour of who
  is acting, User 1 the requester and User 2 the owner, as the accounts change on the one page; each
  shows its own profile after signing in. What the dialog offers and what an approval leaves on the
  owner's side (the card gone, the count cleared) is claimed in the second scenario, off the film;
  the third keeps the requester on the No access view while the owner approves from elsewhere (the
  request approved through the API with the owner's session), and the view becomes the script.

  Serial: it signs in as the second account on its page and counts that account's notifications.

  Background:
    Given user is logged in
    And simple mode is off
    And the sharing user has no notifications, now and when the feature ends
    And a script "AskAccess{time}" is on the server:
      """
      //language: javascript
      //output: int answer
      answer = 42;
      """
    And a space named "AskSpace{time}" is on the server
    And the script "AskAccess{time}" is in the space "AskSpace{time}"

  Scenario: One user asks for a script by its link, another approves with changes, and the first gets in
    Given the video starts here
    And the video shows "User 1 · requester" as the acting user, in the act "User 1 asks for access"
    # caption: User 1 signs in
    When user signs in as the sharing user
    # caption: User 1's profile: this is who is signed in
    And user opens the address "/u"
    Then the sharing user should be signed in
    # caption: User 1 follows a link to a script
    When user opens the link of the script "AskAccess{time}"
    Then the "No access" view should be current
    # caption: User 1 has no access, and can ask right there
    And no access view should contain text "You do not have access to this object"
    # caption: User 1 says what it is for
    When user types "I need it for the weekly report" into "Message" input in no access view
    # caption: User 1 clicks Request access
    And user clicks on "Request access" button in no access view
    # caption: User 1's request is sent
    Then no access view should contain text "Request sent"
    Given the video shows "User 2 · owner" as the acting user, in the act "User 2 approves, with changes"
    # caption: User 2, the owner of the script, signs in
    When user signs in as themselves again
    # caption: User 2's profile: another account
    And user opens the address "/u"
    Then the running account should be signed in
    Given the browse panel is open
    # caption: User 2 sees one request waiting
    Then Platform tree node inside browse tree should show the count of the access requests to resolve
    # caption: User 2 opens Platform
    When user expands Platform tree node inside browse tree
    # caption: User 2 opens Access requests
    And user clicks on "Access requests" tree node inside browse tree
    Then the "Access requests" view should be current
    # caption: User 2 reads who asks, and for what
    And "AskAccess{time}" access request should contain text "asks for View and use (View) on"
    # caption: … and why
    And "AskAccess{time}" access request should contain text "I need it for the weekly report"
    # caption: User 2 clicks Approve with changes
    When user clicks on "Approve with changes..." button in "AskAccess{time}" access request
    # caption: User 2 grants View on the whole space
    And user selects "AskSpace{time} (contains it)" in "On" input in "Approve with changes" dialog
    # caption: User 2 approves
    And user clicks on OK button in "Approve with changes" dialog
    # caption: User 2 has approved the request
    Then an info balloon containing "The request is approved" should have been shown
    Given the video shows "User 1 · requester" as the acting user, in the act "User 1 gets in"
    # caption: User 1 signs in again
    When user signs in as the sharing user
    # caption: User 1's profile again
    And user opens the address "/u"
    Then the signed-in user should have 1 unread notification on the server
    Given the browse panel is open
    # caption: User 1 opens My stuff
    Given "My stuff" tree node inside browse tree is expanded
    # caption: User 1 opens My requests
    When user clicks on "My requests" tree node inside browse tree
    Then the "My requests" view should be current
    # caption: User 1 sees the request approved in My requests
    And "AskAccess{time}" access request should contain text "Approved by"
    # caption: User 1 opens Spaces
    Given Spaces tree node inside browse tree is expanded
    # caption: User 1 now sees the whole space
    Then Spaces---AskSpace{time} tree node inside browse tree should be visible
    # caption: User 1 opens the script
    When user opens the link of the script "AskAccess{time}"
    Then the "AskAccess{time}" view should be current
    And no error or warning balloon should have been shown

  Scenario: The owner approves the request as it was asked
    When user signs in as the sharing user
    And user opens the link of the script "AskAccess{time}"
    Then the "No access" view should be current
    And the page address should contain "/e/"
    And no access view should contain text "It exists, but it is not shared with you"
    And no access view should contain text "Permission"
    And no access view should contain text "View"
    When user clicks on "Request access" button in no access view
    Then no access view should contain text "Request sent"
    And "My requests" action in no access view should be visible
    And "Withdraw" action in no access view should be visible
    And "Request access" button in no access view should be absent
    When user signs in as themselves again
    Given the browse panel is open
    And the context panel is open
    And Platform tree node inside browse tree is expanded
    When user clicks on "Access requests" tree node inside browse tree
    Then the page address should contain "/requests"
    When user clicks on "Approve with changes..." button in "AskAccess{time}" access request
    Then "On" input in "Approve with changes" dialog should have value "AskAccess{time}"
    And "On" input in "Approve with changes" dialog should offer the choice "AskSpace{time} (contains it)"
    When user clicks on CANCEL button in "Approve with changes" dialog
    Then the "Approve with changes" dialog should close
    When user clicks on Approve button in "AskAccess{time}" access request
    Then an info balloon containing "The request is approved" should have been shown
    And "AskAccess{time}" access request should be absent
    And "Access requests" tree node inside browse tree should show the count of the access requests to resolve
    Given Spaces tree node inside browse tree is expanded
    When user clicks on Spaces---AskSpace{time} tree node inside browse tree
    And user clicks on "AskAccess{time}" link in gallery
    Then the context panel should show "AskAccess{time}"
    And the sharing pane should list the sharing user

  Scenario: The No access view becomes the script when the owner approves meanwhile
    When user signs in as the sharing user
    And user opens the link of the script "AskAccess{time}"
    Then the "No access" view should be current
    When user clicks on "Request access" button in no access view
    Then no access view should contain text "Request sent"
    When the running account approves the access request for the script "AskAccess{time}" through the API
    Then the "AskAccess{time}" view should be current
    And no access view should be absent
    And the page address should contain "/e/"
    And no error or warning balloon should have been shown
