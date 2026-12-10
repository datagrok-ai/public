@journey
Feature: Up to 100,000 cards, and a line instead of none or too many
  Every selected row is a card (Cherry pick), every filtered row in Select, up to 100,000 cards (a virtual grid draws
  only those near the scroll position); past that, or with more rows of cards than the browser can scroll at the
  viewer's width, a message says what to do (src/tests/viewer-tests.ts: 100,000 and 100,001 cards, a narrow viewer
  of tall cards). With no card to show a line says why. A PowerPoint export of more than 1000 cards asks first, naming
  the cards and the slides. The whole SPGI demo table (3624 compounds) is the data, its structures and IDs drawn, no
  columns configured (no default columns are set), so its cards show five measurements of its own: its five assay
  results, its only qualified numbers.

  Background:
    Given user is logged in
    And user opens spgi-full dataset
    And user adds a Datagrid viewer

  Scenario: Nothing selected: a line asks for a selection
    Then Datagrid viewer should show the message "Select rows to show them here."
    And the labels of Datagrid viewer should be ""

  Scenario: 1001 selected rows are 1001 cards, and a move keeps its place as more rows come
    When user selects the first 1000 rows
    Then Datagrid viewer should show 1000 cards
    And the first cards of Datagrid viewer should be "CAST-634783, CAST-634784, CAST-634785"
    And the labels of Datagrid viewer should be "Id, Competition assay, Cellular assay 1, Whole blood assay 1, Whole blood assay 2, Cellular assay 2"
    And the cards of Datagrid viewer should be 160 px wide and 264 px tall
    When user clicks the card "CAST-634785" in Datagrid viewer
    And user right-clicks the card "CAST-634785" in Datagrid viewer
    And user picks "Move to top" from the open menu
    Then the first cards of Datagrid viewer should be "CAST-634785, CAST-634783, CAST-634784"
    When user selects the first 1001 rows
    Then Datagrid viewer should show 1001 cards
    And the first cards of Datagrid viewer should be "CAST-634785, CAST-634783, CAST-634784"
    And the status line of Datagrid viewer should read "1,001 cards, Custom order"
    When user clicks on reset order button of Datagrid viewer
    Then the first cards of Datagrid viewer should be "CAST-634783, CAST-634784, CAST-634785"
    And the status line of Datagrid viewer should read "1,001 cards"
    And user selects no rows

  Scenario: Select mode shows every filtered row: 3624, then 874 of one series
    When user sets "Mode" property of Datagrid viewer to "Select"
    Then Datagrid viewer should show 3624 cards
    When user filters rows where "Series" is "Pyrrolidines"
    Then Datagrid viewer should show 874 cards
    And the first cards of Datagrid viewer should be "CAST-634783, CAST-634784, CAST-634785"
    When user resets the filter
    And user sets "Mode" property of Datagrid viewer to "Cherry pick"
    Then Datagrid viewer should show the message "Select rows to show them here."

  Scenario: An export of more than 1000 cards asks first; CANCEL exports nothing
    Given user watches downloads
    When user sets "Mode" property of Datagrid viewer to "Select"
    Then Datagrid viewer should show 3624 cards
    When user right-clicks the card "CAST-634783" in Datagrid viewer
    And user picks "Export all to PowerPoint (3624)" from the open menu
    Then Export to PowerPoint dialog should contain text "Export 3,624 cards to PowerPoint, on 725 slides?"
    When user clicks on CANCEL button in Export to PowerPoint dialog
    Then Export to PowerPoint dialog should be absent
    And no file should have been downloaded
    And user sets "Mode" property of Datagrid viewer to "Cherry pick"
