@serial @realizes:sharing.access-requests @realizes:core#1887
Feature: Asking for access, and granting it
  A user who follows a link to something they may not see is offered to ask for it: the warning
  "You do not have access to this object" carries a Request access link, and its dialog takes an
  optional message. Whoever can grant finds the request under Browse > Platform > Access requests,
  counted on the tree (on Platform while it is collapsed, on Access requests once it is expanded),
  and approves it as asked, or with changes: on a space that contains the object, to a group of
  the requester, or by adding the requester to a group that already has the permission.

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
    # caption: The owner keeps a private script in a space
    And the script "AskAccess{time}" is in the space "AskSpace{time}"
    And the browse panel is open
    And Spaces tree node inside browse tree is expanded
    When user clicks on Spaces---AskSpace{time} tree node inside browse tree
    Then the "AskSpace{time}" view should be current
    And "AskAccess{time}" link in gallery should be visible

  Scenario: A user asks for a script by its link, the owner approves, and the user opens it
    # caption: Another user signs in
    When user signs in as the sharing user
    Then the sharing user should be signed in
    # caption: They follow a link to the script
    When user opens the link of the script "AskAccess{time}"
    Then a warning balloon containing "You do not have access to this object" should have been shown
    When user clicks on "Request access" link in notification
    Then "Request access" dialog should be visible
    And "Request access" dialog should contain text "View"
    When user types "I need it for the weekly report" into "Message" input in "Request access" dialog
    And user clicks on OK button in "Request access" dialog
    Then the "Request access" dialog should close
    And an info balloon containing "Request sent" should have been shown
    # caption: The owner signs in
    When user signs in as themselves again
    Then the running account should be signed in
    Given the browse panel is open
    # caption: Platform shows how many requests wait for the owner
    Then Platform tree node inside browse tree should show the count of the access requests to resolve
    When user expands Platform tree node inside browse tree
    # caption: Expanded, the count is on Access requests
    Then "Access requests" tree node inside browse tree should show the count of the access requests to resolve
    When user clicks on "Access requests" tree node inside browse tree
    Then the "Access requests" view should be current
    And the page address should contain "/requests"
    And "AskAccess{time}" access request should contain text "asks for View on"
    And "AskAccess{time}" access request should contain text "I need it for the weekly report"
    When user clicks on Approve button in "AskAccess{time}" access request
    Then an info balloon containing "The request is approved" should have been shown
    And "AskAccess{time}" access request should be absent
    # caption: Nothing is left to resolve
    And "Access requests" tree node inside browse tree should show the count of the access requests to resolve
    # caption: The user who asked signs in again
    When user signs in as the sharing user
    Then the signed-in user should have 1 unread notification on the server
    # caption: The same link now opens the script
    When user opens the link of the script "AskAccess{time}"
    Then the "AskAccess{time}" view should be current
    And no error or warning balloon should have been shown

  Scenario: The owner approves with changes, granting on the space that contains the script
    When user signs in as the sharing user
    And user opens the link of the script "AskAccess{time}"
    Then a warning balloon containing "You do not have access to this object" should have been shown
    When user clicks on "Request access" link in notification
    And user clicks on OK button in "Request access" dialog
    Then an info balloon containing "Request sent" should have been shown
    When user signs in as themselves again
    Given the browse panel is open
    And the context panel is open
    And Platform tree node inside browse tree is expanded
    When user clicks on "Access requests" tree node inside browse tree
    And user clicks on "Approve with changes..." button in "AskAccess{time}" access request
    Then "Approve with changes" dialog should be visible
    And "On" input in "Approve with changes" dialog should have value "AskAccess{time}"
    And "On" input in "Approve with changes" dialog should offer the choice "AskSpace{time} (contains it)"
    When user selects "AskSpace{time} (contains it)" in "On" input in "Approve with changes" dialog
    And user clicks on OK button in "Approve with changes" dialog
    Then the "Approve with changes" dialog should close
    And an info balloon containing "The request is approved" should have been shown
    And "AskAccess{time}" access request should be absent
    Given Spaces tree node inside browse tree is expanded
    When user clicks on Spaces---AskSpace{time} tree node inside browse tree
    Then the context panel should show "AskSpace{time}"
    And the sharing pane should list the sharing user
