@guide @demo
Feature: Datagrid · Drag and drop
  A demo clip of the Datagrid showcase. A card dragged onto another goes before or after it; a picked card takes every
  picked card along, in their order; the status line names the custom order beside the count, and its ✕ puts the
  cards back.

  Scenario: Drag cards into a new order
    Drag a card where it belongs; grab a picked card to move all the picked ones together.

    Given user is logged in
    And simple mode is off
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207"
    And the context panel is closed
    When the video says "Drag a card to where it belongs"
    And user drags the card "CPD-106879" after the card "CPD-104065" in Datagrid viewer
    # caption: The card goes where it was dropped
    Then the first cards of Datagrid viewer should be "CPD-106868, CPD-106429, CPD-104065, CPD-106879, CPD-103304, CPD-103207"
    And the status line of Datagrid viewer should read "6 cards, Custom order"
    When the video says "Pick cards, then drag one: the picked ones go together"
    And user clicks the card "CPD-103304" in Datagrid viewer
    And user clicks the card "CPD-103207" in Datagrid viewer holding Control
    And user drags the card "CPD-103207" before the card "CPD-106868" in Datagrid viewer
    # caption: Both picked cards lead, still picked
    Then the first cards of Datagrid viewer should be "CPD-103304, CPD-103207, CPD-106868, CPD-106429, CPD-104065, CPD-106879"
    And the picked cards of Datagrid viewer should be "CPD-103304, CPD-103207"
