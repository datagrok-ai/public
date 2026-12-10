@journey
Feature: Cherry pick: the cards are the selected rows, clicks pick among them
  In Cherry pick mode (the default) the cards are the rows that are selected and pass the filter, in table order. A
  click picks only that card, a second click on the only picked card clears it, Cmd/Ctrl+click adds or drops a card
  (with Shift too), Shift+click picks the run from the card clicked last, even when that click cleared or dropped it,
  and with no card clicked yet picks just that one; a picked card is outlined in blue, and a plain click makes its row
  the current one. Picks belong to the viewer: the table's selection does not change, a change of the cards keeps
  them, a card filtered out or deselected comes back picked, a removed row takes its pick with it, and a row inserted
  among the table's rows leaves them on their compounds. The rules over every case (gestures on cards
  that go, ranges backwards) are src/tests/picks-tests.ts and card-rows-tests.ts.

  Background:
    Given user is logged in
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"

  Scenario: The cards are the selected rows that pass the filter, in table order
    Then Datagrid viewer should show the cards "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"
    When user filters rows where "Series" is "Diazabicyclooctanes"
    Then Datagrid viewer should show the cards "CPD-106879, CPD-106868, CPD-106717, CPD-106429"
    When user selects rows where "Id" is one of "CPD-106717, CPD-104065, CPD-106879"
    Then Datagrid viewer should show the cards "CPD-106879, CPD-106717"
    When user resets the filter
    Then Datagrid viewer should show the cards "CPD-106879, CPD-106717, CPD-104065"
    When user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"
    Then Datagrid viewer should show 12 cards

  # no card has been clicked yet: the first gesture is a Shift-click
  Scenario: Shift with no card clicked picks just that one, after a clearing click runs from it; Shift with Control toggles
    When user clicks the card "CPD-104037" in Datagrid viewer holding Shift
    Then the picked cards of Datagrid viewer should be "CPD-104037"
    When user clicks the card "CPD-104037" in Datagrid viewer
    Then the picked cards of Datagrid viewer should be ""
    When user clicks the card "CPD-103207" in Datagrid viewer holding Shift
    Then the picked cards of Datagrid viewer should be "CPD-104037, CPD-104025, CPD-103304, CPD-103207"
    When user clicks the card "CPD-106717" in Datagrid viewer holding Control+Shift
    Then the picked cards of Datagrid viewer should be "CPD-106717, CPD-104037, CPD-104025, CPD-103304, CPD-103207"
    When user clicks the card "CPD-104025" in Datagrid viewer holding Control+Shift
    Then the picked cards of Datagrid viewer should be "CPD-106717, CPD-104037, CPD-103304, CPD-103207"
    And 12 rows should be selected
    When user clicks the card "CPD-106717" in Datagrid viewer
    And user clicks the card "CPD-106717" in Datagrid viewer
    Then the picked cards of Datagrid viewer should be ""

  Scenario: A click picks only that card; a click on the only picked card clears it
    When user clicks the card "CPD-106717" in Datagrid viewer
    Then the picked cards of Datagrid viewer should be "CPD-106717"
    When user clicks the card "CPD-103170" in Datagrid viewer
    Then the picked cards of Datagrid viewer should be "CPD-103170"
    And 12 rows should be selected
    When user clicks the card "CPD-103170" in Datagrid viewer
    Then the picked cards of Datagrid viewer should be ""

  Scenario: Control adds or drops a card; Shift picks the run from the card clicked last, one just dropped too
    When user clicks the card "CPD-106868" in Datagrid viewer
    And user clicks the card "CPD-104065" in Datagrid viewer holding Control
    Then the picked cards of Datagrid viewer should be "CPD-106868, CPD-104065"
    When user clicks the card "CPD-106868" in Datagrid viewer holding Control
    Then the picked cards of Datagrid viewer should be "CPD-104065"
    When user clicks the card "CPD-106429" in Datagrid viewer holding Shift
    Then the picked cards of Datagrid viewer should be "CPD-106868, CPD-106717, CPD-106429"
    When user clicks the card "CPD-104037" in Datagrid viewer holding Shift
    Then the picked cards of Datagrid viewer should be "CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037"
    When user clicks the card "CPD-103304" in Datagrid viewer
    And user clicks the card "CPD-104065" in Datagrid viewer holding Shift
    Then the picked cards of Datagrid viewer should be "CPD-104065, CPD-104037, CPD-104025, CPD-103304"
    And 12 rows should be selected
    When user clicks the card "CPD-104065" in Datagrid viewer
    And user clicks the card "CPD-104065" in Datagrid viewer
    Then the picked cards of Datagrid viewer should be ""

  Scenario: Picks survive a change of the cards; a card filtered out comes back picked
    When user clicks the card "CPD-104065" in Datagrid viewer
    And user clicks the card "CPD-106717" in Datagrid viewer holding Control
    And user filters rows where "Series" is "Diazabicyclooctanes"
    Then Datagrid viewer should show the cards "CPD-106879, CPD-106868, CPD-106717, CPD-106429"
    And the picked cards of Datagrid viewer should be "CPD-106717"
    When user resets the filter
    Then Datagrid viewer should show 12 cards
    And the picked cards of Datagrid viewer should be "CPD-106717, CPD-104065"
    When user sets "Card Width" property of Datagrid viewer to "180"
    Then the picked cards of Datagrid viewer should be "CPD-106717, CPD-104065"
    When user sets "Card Width" property of Datagrid viewer to "160"
    And user clicks the card "CPD-106717" in Datagrid viewer
    Then the picked cards of Datagrid viewer should be "CPD-106717"
    When user clicks the card "CPD-106717" in Datagrid viewer
    Then the picked cards of Datagrid viewer should be ""

  Scenario: A row of a picked compound inserted among the rows leaves the picks and the order on their compounds
    When user clicks the card "CPD-104065" in Datagrid viewer
    And user clicks the card "CPD-103170" in Datagrid viewer holding Control
    And user right-clicks the card "CPD-103170" in Datagrid viewer
    And user picks "Move to top" from the open menu
    Then the first cards of Datagrid viewer should be "CPD-104065, CPD-103170, CPD-106879"
    When user inserts a selected copy of the row of card "CPD-104065" above it
    Then the table should have 361 rows
    And Datagrid viewer should show 13 cards
    And the first cards of Datagrid viewer should be "CPD-104065, CPD-103170, CPD-106879"
    And the picked cards of Datagrid viewer should be "CPD-104065, CPD-103170"
    When user right-clicks the card "CPD-106879" in Datagrid viewer
    And user picks "Reset order" from the open menu
    Then Datagrid viewer should show the cards "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"
    And the picked cards of Datagrid viewer should be "CPD-104065, CPD-103170"
