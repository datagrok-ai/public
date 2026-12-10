@guide @demo
Feature: Datagrid · Sorting by a column
  A demo clip of the Datagrid showcase. A double-click on a label sorts the cards by its column, ascending, then
  descending, then back; qualified values sort next to their number, empty values last.

  Scenario: Sort the cards by a column
    Double-click a label: ascending, descending, then the table's order again.

    Given user is logged in
    And simple mode is off
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-104037, CPD-103207, CPD-102709"
    And the context panel is closed
    When the video says "Double-click a label to sort by it"
    And user double-clicks the "IC50 [nM]" label of Datagrid viewer
    # caption: The most potent first
    Then the first cards of Datagrid viewer should be "CPD-106429, CPD-106868, CPD-106879"
    And the "IC50 [nM]" label of Datagrid viewer should show the sort arrow "↑"
    When the video says "Again: descending, the >10000 first"
    And user double-clicks the "IC50 [nM]" label of Datagrid viewer
    Then the first cards of Datagrid viewer should be "CPD-104037, CPD-102709, CPD-103207"
    When user double-clicks the "IC50 [nM]" label of Datagrid viewer
    # caption: A third time: the table's order again
    Then the first cards of Datagrid viewer should be "CPD-106879, CPD-106868, CPD-106429"
