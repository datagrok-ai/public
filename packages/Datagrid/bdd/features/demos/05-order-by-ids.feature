@guide @demo
Feature: Datagrid · Order by
  A demo clip of the Datagrid showcase. Order by puts the typed IDs first, in the order typed (separated by spaces,
  commas, semicolons or new lines, any case), and lists the IDs no card has under the box before it is applied.

  Scenario: Put a list of IDs first
    Paste the IDs to look at first; the dialog names any it cannot find.

    Given user is logged in
    And simple mode is off
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207"
    And the context panel is closed
    When the video says "Order by: the IDs you care about first"
    And user right-clicks the card "CPD-106868" in Datagrid viewer
    And user picks "Order by..." from the open menu
    And user selects "By IDs" in Order input
    And user types "cpd-103207; CPD-104065, CPD-999999" into IDs text area
    # caption: An ID no card has is named
    Then Order by dialog should contain text "Not found: CPD-999999"
    When user clicks on ORDER button
    # caption: The typed IDs lead, in the order typed
    Then the first cards of Datagrid viewer should be "CPD-103207, CPD-104065, CPD-106879"
    And the status line of Datagrid viewer should read "6 cards, Custom order"
