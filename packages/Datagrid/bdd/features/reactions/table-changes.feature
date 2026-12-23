@journey
Feature: The cards follow the table
  The cards show the table as it is: an edited value, a column's new format or colour coding, a renamed column (the
  line follows it, the setting too), a removed column (its line goes; a joined line keeps its other part), deleted rows,
  and a trip to another view and back that leaves the cards where they were. What each change re-renders is
  src/tests/viewer-reactions-tests.ts.

  Background:
    Given user is logged in
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"

  # CPD-106879 is row 7 of the demo table
  Scenario: An edited value shows on its card
    When user sets "pIC50" column in row 7 to "7.5"
    Then the "pIC50" line of card "CPD-106879" in Datagrid viewer should read "7.50"
    When user sets "pIC50" column in row 7 to "7.87"
    Then the "pIC50" line of card "CPD-106879" in Datagrid viewer should read "7.87"

  Scenario: A column's format shows on its cards
    When user sets the format of the "pIC50" column to "0.0"
    Then the "pIC50" line of card "CPD-104065" in Datagrid viewer should read "7.0"
    And the "pIC50" line of card "CPD-106429" in Datagrid viewer should read "8.9"
    When user sets the format of the "pIC50" column to "0.00"
    Then the "pIC50" line of card "CPD-104065" in Datagrid viewer should read "7.02"

  Scenario: A colour coding added and removed shows at once
    When user colors "Series" column categorically:
      | Triazoles           | #1f77b4 |
      | Hydroxypiperidines  | #d62728 |
      | Diazabicyclooctanes | #9467bd |
    Then the "Series" line of card "CPD-104065" in Datagrid viewer should be colored "#1f77b4"
    And the "Series" line of card "CPD-103304" in Datagrid viewer should be colored "#d62728"
    When user removes the coloring of "Series" column
    Then the "Series" line of card "CPD-104065" in Datagrid viewer should be in the default text color

  Scenario: A renamed column keeps its line, under its new name
    When user renames "pIC50" column to "pIC50 HTS"
    Then the labels of Datagrid viewer should start with "Id, IC50 [nM], pIC50 HTS, Cell IC50 ± SD"
    And the "pIC50 HTS" line of card "CPD-104065" in Datagrid viewer should read "7.02"
    And "Columns" property of Datagrid viewer should contain "pIC50 HTS"
    When user renames "Cell IC50 Std Dev" column to "Cell SD"
    Then the "Cell IC50 ± SD" line of card "CPD-104065" in Datagrid viewer should read "312/50"
    When user renames "pIC50 HTS" column to "pIC50"
    And user renames "Cell SD" column to "Cell IC50 Std Dev"
    Then the labels of Datagrid viewer should start with "Id, IC50 [nM], pIC50, Cell IC50 ± SD"

  Scenario: Another view and back: the cards are where they were
    Given user resizes Datagrid viewer to 430 wide
    And user scrolls Datagrid viewer to the card "CPD-103207"
    When user opens cars dataset
    And user switches to the "Compounds" view
    Then the first row of cards on screen in Datagrid viewer should hold the card "CPD-103207"
    And Datagrid viewer should show 12 cards
    And user restores the size of Datagrid viewer

  Scenario: A removed column takes its line; a joined line keeps its other part
    When user removes "LogD" column
    Then the labels of Datagrid viewer should be "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"
    When user removes "Cell IC50 Std Dev" column
    Then the "Cell IC50 ± SD" line of card "CPD-104065" in Datagrid viewer should read "312"
    And the "Cell IC50 ± SD" line of card "CPD-103304" in Datagrid viewer should read ""

  Scenario: Deleted rows leave the cards
    When user selects rows where "Id" is one of "CPD-106868, CPD-102709"
    Then Datagrid viewer should show the cards "CPD-106868, CPD-102709"
    When user deletes the selected rows
    Then the table should have 358 rows
    And Datagrid viewer should show the message "Select rows to show them here."
