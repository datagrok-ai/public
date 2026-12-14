@guide @demo
Feature: Datagrid · Select mode
  A demo clip of the Datagrid showcase. In Select mode every row that passes the filter is a card, in the order of the
  grid beside it: a sort of the grid reorders the cards, and a click on a card selects its row in the table.

  Scenario: Select mode follows the grid
    Every filtered row is a card, in the grid's order; a click selects the row.

    Given user is logged in
    And simple mode is off
    And user opens the compound cards demo
    And user filters rows where "Series" is "Hydroxypiperidines"
    And the grid shows only the columns "Id, Structure, pIC50"
    And the context panel is closed
    When the video says "Select mode: every filtered row is a card"
    And user hovers over Datagrid viewer
    And user clicks on settings icon of Datagrid viewer
    And user selects "Select" in Mode property
    Then Datagrid viewer should show 45 cards
    When the video says "Sort the grid: the cards follow"
    And user double-clicks on the "header pIC50" area of grid
    # caption: The most potent compounds lead
    Then the first cards of Datagrid viewer should be "CPD-102704, CPD-102495, CPD-101977"
    When the video says "A click on a card selects its row"
    And user clicks the card "CPD-102495" in Datagrid viewer
    Then only rows where "Id" is "CPD-102495" should be selected
    And the cards marked as selected in Datagrid viewer should be "CPD-102495"
