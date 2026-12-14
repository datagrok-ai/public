@journey
Feature: Drag and drop: cards into a new order
  A card pressed and dragged over another goes before it (dropped on its left part) or after it (its right part); a
  picked card takes every picked card along, in card order, and the picks stay. The drop starts a custom order, named
  on the status line over the cards beside their count; Reset order (its ✕) goes back. Escape cancels a drag, and an
  Escape pressed again just after goes no further; a press that moves no more than a few pixels is a click. The drags
  here move the mouse the way a hand does: eased, bowed to one side, trembling a little. The rules of the slot, auto
  scroll near the edges and Select mode's drags are src/tests/drag-tests.ts.

  Background:
    Given user is logged in
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"
    And the context panel is closed

  Scenario: A card dragged onto another row lands there, in a custom order that Reset order undoes
    When user drags the card "CPD-106879" after the card "CPD-104065" in Datagrid viewer
    Then the first cards of Datagrid viewer should be "CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-106879, CPD-104037"
    And the status line of Datagrid viewer should read "12 cards, Custom order"
    And the picked cards of Datagrid viewer should be ""
    When user clicks on reset order button of Datagrid viewer
    Then the first cards of Datagrid viewer should be "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037"
    And the status line of Datagrid viewer should read "12 cards"

  Scenario: Three picked cards move together, in their order, and stay picked
    When user clicks the card "CPD-106868" in Datagrid viewer
    And user clicks the card "CPD-106429" in Datagrid viewer holding Control
    And user clicks the card "CPD-104037" in Datagrid viewer holding Control
    And user drags the card "CPD-104037" before the card "CPD-106879" in Datagrid viewer
    Then the first cards of Datagrid viewer should be "CPD-106868, CPD-106429, CPD-104037, CPD-106879, CPD-106717, CPD-104065, CPD-104025"
    And the picked cards of Datagrid viewer should be "CPD-106868, CPD-106429, CPD-104037"
    And the status line of Datagrid viewer should read "12 cards, Custom order"
    And 12 rows should be selected
    # the journey's next scenarios start from the table's order with nothing picked
    When user clicks on reset order button of Datagrid viewer
    And user clicks the card "CPD-106868" in Datagrid viewer
    And user clicks the card "CPD-106868" in Datagrid viewer
    Then the picked cards of Datagrid viewer should be ""
    And the status line of Datagrid viewer should read "12 cards"

  Scenario: Escape cancels a drag: the order stays, and letting go is no click
    When user drags the card "CPD-106879" after the card "CPD-104065" in Datagrid viewer and holds it
    And user presses Escape
    And user lets go of the mouse button
    And user presses Escape
    Then the first cards of Datagrid viewer should be "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037"
    And the status line of Datagrid viewer should read "12 cards"
    And the picked cards of Datagrid viewer should be ""
    And 12 rows should be selected

  Scenario: A press that trembles a few pixels is a click, not a drag
    When user presses the card "CPD-104065" in Datagrid viewer with a 3 px tremor and lets go
    Then the picked cards of Datagrid viewer should be "CPD-104065"
    And the first cards of Datagrid viewer should be "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037"
    And the status line of Datagrid viewer should read "12 cards"
