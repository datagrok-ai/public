@guide @demo
Feature: Datagrid · Cherry picking
  A demo clip of the Datagrid showcase. In Cherry pick mode a click picks a card, Cmd/Ctrl+click adds one, and the
  viewer menu moves the picked cards; the status line names the order beside the count, and its ✕ puts the cards back.

  Scenario: Pick cards and move them to the top
    Click to pick, Cmd+click to add; the menu moves the picked cards, Reset order undoes it.

    Given user is logged in
    And simple mode is off
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207"
    And the context panel is closed
    When the video says "Click a card to pick it, Cmd+click to add another"
    And user clicks the card "CPD-104065" in Datagrid viewer
    And user clicks the card "CPD-103207" in Datagrid viewer holding Control
    Then the picked cards of Datagrid viewer should be "CPD-104065, CPD-103207"
    When the video says "Move the picked cards to the top"
    And user right-clicks the card "CPD-103207" in Datagrid viewer
    And user picks "Move to top" from the open menu
    # caption: The picked cards lead; the status line names the order
    Then the first cards of Datagrid viewer should be "CPD-104065, CPD-103207, CPD-106879"
    And the status line of Datagrid viewer should read "6 cards, Custom order"
    When the video says "Reset order puts the cards back in table order"
    And user clicks on reset order button of Datagrid viewer
    Then the first cards of Datagrid viewer should be "CPD-106879, CPD-106868, CPD-106429"
