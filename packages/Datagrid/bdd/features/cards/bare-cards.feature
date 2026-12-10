Feature: Cards with nothing configured, and cards of a table without structures
  A card is its structure box, its ID line and a line per configured line. With every line removed a card is its
  structure and ID; a table with no molecule column gives cards that start with their ID after a line's height of
  space (so the rows of cards stand apart), and its first column that is not a molecule names them. A viewer added to
  a table with no default columns (none are set) shows five columns of its own: measurements (decimals) before
  integers, no IDs or 0/1 flags, in table order.

  Scenario: With no lines the cards are their structure and ID
    Given user is logged in
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"
    When user sets "Columns" property of Datagrid viewer to "[]"
    Then the labels of Datagrid viewer should be "Id"
    And the cards of Datagrid viewer should be 160 px wide and 144 px tall
    And card "CPD-104065" in Datagrid viewer should show a structure drawing
    And Datagrid viewer should show 12 cards

  Scenario: A table with no molecule column: cards without a structure box, named by the first column, a line apart, showing five measurements of its own
    Given user is logged in
    And user opens cars dataset
    And user adds a Datagrid viewer
    When user selects the first 3 rows
    Then Datagrid viewer should show the cards "alfaromeo, audi, bmw"
    And the labels of Datagrid viewer should be "model, wheel.base, length, width, height, curb.weight"
    And the cards of Datagrid viewer should have no structure box
    And the cards of Datagrid viewer should be 160 px wide and 168 px tall
    And "Header" property of Datagrid viewer should be "model"
    And "Columns" property of Datagrid viewer should be ""
