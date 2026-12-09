@guide @demo
Feature: Datagrid · Choosing the columns
  A demo clip of the Datagrid showcase. The Columns dialog (the "…" of the Columns property) finds a column by name
  and adds it to the cards, and a column dropped onto another joins them, their values side by side on the cards.

  Scenario: Add a column and join two in the Columns dialog
    Find a column by name to add it; drop one onto another to show both side by side.

    Given user is logged in
    And simple mode is off
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207"
    And the context panel is closed
    When the video says "The cards show the columns of the viewer's Columns property"
    And user hovers over Datagrid viewer
    And user clicks on settings icon of Datagrid viewer
    And user clicks on ellipsis of Columns property
    Then Columns dialog should be visible
    When the video says "Find a column and add it"
    And user types "sel" into "Find and add columns" typeahead
    And user clicks on "Selectivity" option
    And user clears "Find and add columns" typeahead
    And user clicks on title of Columns dialog
    And the video says "Drop a column onto another to join them"
    And user drops the "LogD" line onto the "pIC50" line
    And user clicks on OK button in Columns dialog
    # caption: LogD and pIC50 side by side, Selectivity at the end
    Then the "LogD / pIC50" line of card "CPD-104065" in Datagrid viewer should read "3.65/7.02"
    And the labels of Datagrid viewer should be "Id, IC50 [nM], LogD / pIC50, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series, Selectivity"
    When user hovers over the "LogD / pIC50" line of card "CPD-106868" in Datagrid viewer
    Then no errors should have been logged
