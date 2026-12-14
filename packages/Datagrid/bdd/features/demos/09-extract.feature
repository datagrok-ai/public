@guide @demo
Feature: Datagrid · Extract to a new table
  A demo clip of the Datagrid showcase. The context menu extracts the picked cards, or all of them, into a new table
  with every column of the viewer's table, its rows in card order, opened in a view of its own.

  Scenario: Extract the picked cards into a new table
    Pick the cards to keep, then extract them: a new table with every column, in card order.

    Given user is logged in
    And simple mode is off
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207"
    And the context panel is closed
    When the video says "Pick the cards to keep"
    And user clicks the card "CPD-104065" in Datagrid viewer
    And user clicks the card "CPD-106868" in Datagrid viewer holding Control
    And user right-clicks the card "CPD-104065" in Datagrid viewer
    Then the open menu should list "Extract picked to new table (2)" as enabled
    When the video says "Extract them into a new table"
    And user picks "Extract picked to new table (2)" from the open menu
    # caption: A new table: the picked rows in card order, every column kept
    Then the current view should show table "Compounds (picked)"
    And the "Id" column of table "Compounds (picked)" should read "CPD-106868, CPD-104065"
    And table "Compounds (picked)" should have the columns of table "Compounds"
