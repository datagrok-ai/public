@journey
Feature: Select mode: the cards are the filtered rows, clicks select them
  In Select mode the cards are the rows that pass the filter, in the order of the grid of the viewer's own table view,
  and they follow a sort of that grid. The same gestures as Cherry pick write the table's selection, so every viewer
  of the table shows it; a selected card is marked with an orange border. A Shift-click runs from the card clicked
  last while the selection is what the viewer's clicks left; once it changed elsewhere, from the first selected card.
  The rules (the order a grid not yet listing a row gives it, ranges) are src/tests/card-rows-tests.ts and
  picks-tests.ts.

  Background:
    Given user is logged in
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"
    And user sets "Mode" property of Datagrid viewer to "Select"

  Scenario: The cards are the filtered rows, the selected ones marked
    When user filters rows where "Series" is "Hydroxypiperidines"
    Then Datagrid viewer should show 45 cards
    And the first cards of Datagrid viewer should be "CPD-103304, CPD-103207, CPD-103177, CPD-103170, CPD-103075"
    And the cards marked as selected in Datagrid viewer should be "CPD-103304, CPD-103207, CPD-103170, CPD-102709"
    When user resets the filter
    Then Datagrid viewer should show 360 cards

  Scenario: The cards follow the order of the grid
    Given user filters rows where "Series" is "Hydroxypiperidines"
    When user sorts the grid by "pIC50" descending
    Then the first cards of Datagrid viewer should be "CPD-102704, CPD-102495, CPD-101977, CPD-103170"
    When user sorts the grid by "Id" ascending
    Then the first cards of Datagrid viewer should be "CPD-100303, CPD-100347, CPD-100378, CPD-100408, CPD-100538"
    # the demo's rows are newest first, so Id descending is their own order again, which the next scenarios count on
    When user sorts the grid by "Id" descending
    Then the first cards of Datagrid viewer should be "CPD-103304, CPD-103207, CPD-103177, CPD-103170, CPD-103075"
    And user resets the filter

  Scenario: Clicks write the table's selection
    Given user filters rows where "Series" is "Hydroxypiperidines"
    When user clicks the card "CPD-103177" in Datagrid viewer
    Then only rows where "Id" is "CPD-103177" should be selected
    And the cards marked as selected in Datagrid viewer should be "CPD-103177"
    When user clicks the card "CPD-103075" in Datagrid viewer holding Control
    Then 2 rows should be selected
    And the cards marked as selected in Datagrid viewer should be "CPD-103177, CPD-103075"
    When user clicks the card "CPD-103304" in Datagrid viewer holding Shift
    Then the cards marked as selected in Datagrid viewer should be "CPD-103304, CPD-103207, CPD-103177, CPD-103170, CPD-103075"
    And 5 rows should be selected
    When user clicks the card "CPD-103207" in Datagrid viewer
    And user clicks the card "CPD-103207" in Datagrid viewer
    Then no rows should be selected
    And user resets the filter

  Scenario: A selection changed elsewhere moves Shift's start to the first selected card
    Given user filters rows where "Series" is "Hydroxypiperidines"
    When user clicks the card "CPD-103177" in Datagrid viewer
    And user selects rows where "Id" is one of "CPD-103207, CPD-103075"
    Then the cards marked as selected in Datagrid viewer should be "CPD-103207, CPD-103075"
    When user clicks the card "CPD-103170" in Datagrid viewer holding Shift
    Then the cards marked as selected in Datagrid viewer should be "CPD-103207, CPD-103177, CPD-103170"
    And only rows where "Id" is one of "CPD-103207, CPD-103177, CPD-103170" should be selected
    When user clicks the card "CPD-103075" in Datagrid viewer holding Shift
    Then the cards marked as selected in Datagrid viewer should be "CPD-103207, CPD-103177, CPD-103170, CPD-103075"
    And user resets the filter

  Scenario: No row passing the filter leaves a line saying so
    When user filters rows where "pIC50" is between 20 and 30
    Then Datagrid viewer should show the message "No rows pass the filter."
    When user resets the filter
    Then Datagrid viewer should show 360 cards
