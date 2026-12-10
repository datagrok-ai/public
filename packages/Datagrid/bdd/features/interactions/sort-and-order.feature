@journey
Feature: The order of the cards: a label's sort, moves, Order by, and back
  A double-click on a line's label sorts the cards by that line, ascending, then descending, then back to the rows'
  order; the label shows the direction and the status line over the cards names the sort beside the count, its ✕
  resetting it. Numbers sort by value, a qualified value next to its number ("<" first, ">" last), empty values last
  either way, ties keep their order. The cards' items at the top of the viewer menu move the picked cards (top, bottom,
  up, down; off with the reason shown on hover while none is picked); Order by sorts by a line or any column, or puts
  typed IDs first; Reset order (or the status line's ✕) goes back. Every comparison rule is src/tests/sorting-tests.ts.

  Background:
    Given user is logged in
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"

  Scenario: A double-click on a label sorts by it: ascending, descending, then the rows' own order
    When user double-clicks the "IC50 [nM]" label of Datagrid viewer
    Then Datagrid viewer should show the cards "CPD-106429, CPD-106717, CPD-106868, CPD-106879, CPD-104065, CPD-104025, CPD-103170, CPD-103207, CPD-103304, CPD-102458, CPD-104037, CPD-102709"
    And the "IC50 [nM]" label of Datagrid viewer should show the sort arrow "↑"
    And the status line of Datagrid viewer should read "12 cards, Sorted by IC50 [nM]"
    When user double-clicks the "IC50 [nM]" label of Datagrid viewer
    Then Datagrid viewer should show the cards "CPD-104037, CPD-102709, CPD-102458, CPD-103304, CPD-103207, CPD-103170, CPD-104025, CPD-104065, CPD-106879, CPD-106868, CPD-106717, CPD-106429"
    And the "IC50 [nM]" label of Datagrid viewer should show the sort arrow "↓"
    When user double-clicks the "IC50 [nM]" label of Datagrid viewer
    Then Datagrid viewer should show the cards "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"
    And the "IC50 [nM]" label of Datagrid viewer should show no sort arrow
    And the status line of Datagrid viewer should read "12 cards"

  Scenario: Qualified values sort next to their number and empty values last, either way; the status line's ✕ resets
    When user double-clicks the "hERG IC50 [µM]" label of Datagrid viewer
    Then Datagrid viewer should show the cards "CPD-106868, CPD-104025, CPD-104065, CPD-102458, CPD-103207, CPD-103304, CPD-106879, CPD-103170, CPD-102709, CPD-106717, CPD-106429, CPD-104037"
    When user double-clicks the "hERG IC50 [µM]" label of Datagrid viewer
    Then Datagrid viewer should show the cards "CPD-106879, CPD-103170, CPD-102709, CPD-103304, CPD-103207, CPD-102458, CPD-104065, CPD-104025, CPD-106868, CPD-106717, CPD-106429, CPD-104037"
    And the "IC50 [nM]" label of Datagrid viewer should show no sort arrow
    When user clicks on reset order button of Datagrid viewer
    Then the first cards of Datagrid viewer should be "CPD-106879, CPD-106868, CPD-106717"
    And the "hERG IC50 [µM]" label of Datagrid viewer should show no sort arrow

  Scenario: The picked cards move to the top, down, to the bottom and up
    When user clicks the card "CPD-106429" in Datagrid viewer
    And user right-clicks the card "CPD-106429" in Datagrid viewer
    And user picks "Move to top" from the open menu
    Then the first cards of Datagrid viewer should be "CPD-106429, CPD-106879, CPD-106868, CPD-106717"
    And the status line of Datagrid viewer should read "12 cards, Custom order"
    When user right-clicks the card "CPD-106429" in Datagrid viewer
    And user picks "Move down" from the open menu
    And user right-clicks the card "CPD-106429" in Datagrid viewer
    And user picks "Move down" from the open menu
    Then the first cards of Datagrid viewer should be "CPD-106879, CPD-106868, CPD-106429, CPD-106717"
    When user right-clicks the card "CPD-106429" in Datagrid viewer
    And user picks "Move to bottom" from the open menu
    And user right-clicks the card "CPD-106429" in Datagrid viewer
    And user picks "Move up" from the open menu
    Then Datagrid viewer should show the cards "CPD-106879, CPD-106868, CPD-106717, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-106429, CPD-102458"
    And the picked cards of Datagrid viewer should be "CPD-106429"
    When user clicks the card "CPD-103170" in Datagrid viewer holding Control
    And user right-clicks the card "CPD-103170" in Datagrid viewer
    And user picks "Move to top" from the open menu
    Then the first cards of Datagrid viewer should be "CPD-103170, CPD-106429, CPD-106879"
    When user right-clicks the card "CPD-106879" in Datagrid viewer
    And user picks "Reset order" from the open menu
    Then the first cards of Datagrid viewer should be "CPD-106879, CPD-106868, CPD-106717"
    And the status line of Datagrid viewer should read "12 cards"
    And the picked cards of Datagrid viewer should be "CPD-106429, CPD-103170"
    When user clicks the card "CPD-106429" in Datagrid viewer
    And user clicks the card "CPD-106429" in Datagrid viewer

  Scenario: With nothing picked the moves are off and say why; Reset order is off while the order is the rows'
    When user right-clicks the card "CPD-106868" in Datagrid viewer
    Then the open menu should list "Move to top" as disabled
    When user hovers over "Move to top" menu item
    Then tooltip should contain text "Click a card to pick it first"
    And the open menu should list "Move down" as disabled
    And the open menu should list "Reset order" as disabled
    When user hovers over "Reset order" menu item
    Then tooltip should contain text "The cards are in their usual order"
    And the open menu should list "Order by..." as enabled
    When user presses Escape
    Then the picked cards of Datagrid viewer should be ""

  Scenario: Order by a column, descending
    When user right-clicks the card "CPD-106868" in Datagrid viewer
    And user picks "Order by..." from the open menu
    Then Order by dialog should be visible
    When user selects "LogD" in Column input
    And user selects "Descending" in Direction input
    And user clicks on ORDER button
    Then Datagrid viewer should show the cards "CPD-104065, CPD-102458, CPD-106717, CPD-104037, CPD-106868, CPD-106429, CPD-103304, CPD-106879, CPD-103170, CPD-102709, CPD-104025, CPD-103207"
    And the status line of Datagrid viewer should read "12 cards, Sorted by LogD"
    And the "LogD" label of Datagrid viewer should show the sort arrow "↓"
    When user clicks on reset order button of Datagrid viewer

  Scenario: Order by IDs puts the typed IDs first, in the order typed, and names the ones no card has
    When user right-clicks the card "CPD-106868" in Datagrid viewer
    And user picks "Order by..." from the open menu
    And user selects "By IDs" in Order input
    And user types "XYZ-1" into IDs text area
    Then ORDER button should be disabled because "No card has these IDs"
    When user types "cpd-103304; CPD-102458,XYZ-1" into IDs text area
    Then Order by dialog should contain text "Not found: XYZ-1"
    When user clicks on ORDER button
    Then the first cards of Datagrid viewer should be "CPD-103304, CPD-102458, CPD-106879, CPD-106868"
    And the status line of Datagrid viewer should read "12 cards, Custom order"
    When user clicks on reset order button of Datagrid viewer

  Scenario: Escape closes Order by and changes nothing
    When user right-clicks the card "CPD-106868" in Datagrid viewer
    And user picks "Order by..." from the open menu
    And user selects "LogD" in Column input
    And user presses Escape
    Then Order by dialog should be absent
    And the first cards of Datagrid viewer should be "CPD-106879, CPD-106868, CPD-106717"
    And the status line of Datagrid viewer should read "12 cards"
