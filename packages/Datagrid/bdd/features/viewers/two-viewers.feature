@journey
Feature: Two Datagrid viewers on one table, and a configuration passed from one to the other
  Several Datagrid viewers of one table show the same rows, each with its own settings and its own picks. A viewer
  added with nothing configured writes its default structure and header columns into its properties, where the
  property grid shows them. The platform's Pick Up / Apply in the viewer menu takes one viewer's settings and gives
  them to another. The second viewer is added through the API with nothing configured (no default columns are set),
  so it shows five measurements of the table's own; closing it leaves the first as it was.

  Background:
    Given user is logged in
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"
    And user adds a Datagrid viewer

  Scenario: A Datagrid viewer added with nothing configured writes its default columns, which its properties show
    Then "Structure" property of second Datagrid viewer should be "Structure"
    And "Header" property of second Datagrid viewer should be "Id"
    Given the context panel is closed
    When user hovers over second Datagrid viewer
    And user clicks on settings icon of second Datagrid viewer
    Then value of Structure property should contain text "Structure"
    And value of Header property should contain text "Id"
    And the context panel is closed

  Scenario: Both show the selected rows; each keeps its own picks
    Then the open tableview should have 2 Datagrid viewers
    And the labels of second Datagrid viewer should be "Id, IC50 [nM], pIC50, Cell IC50 [nM], Solubility [µM], hERG IC50 [µM]"
    And second Datagrid viewer should show 12 cards
    When user clicks the card "CPD-106868" in first Datagrid viewer
    Then the picked cards of first Datagrid viewer should be "CPD-106868"
    And the picked cards of second Datagrid viewer should be ""
    When user clicks the card "CPD-102709" in second Datagrid viewer
    Then the picked cards of second Datagrid viewer should be "CPD-102709"
    And the picked cards of first Datagrid viewer should be "CPD-106868"
    When user selects rows where "Id" is one of "CPD-106868, CPD-106717"
    Then first Datagrid viewer should show the cards "CPD-106868, CPD-106717"
    And second Datagrid viewer should show the cards "CPD-106868, CPD-106717"
    And the picked cards of first Datagrid viewer should be "CPD-106868"
    And the picked cards of second Datagrid viewer should be ""

  Scenario: A configuration picked up in one viewer applies to the other
    When user right-clicks the card "CPD-106868" in first Datagrid viewer
    And user picks "Pick Up / Apply > Pick Up" from the open menu
    And user right-clicks the card "CPD-106868" in second Datagrid viewer
    And user picks "Pick Up / Apply > Apply" from the open menu
    Then the labels of second Datagrid viewer should be "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"
    And the "IC50 [nM]" line of card "CPD-106868" in second Datagrid viewer should read "10.3"
    And the labels of first Datagrid viewer should be "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"

  Scenario: Closing one viewer leaves the other as it was
    When user hovers over second Datagrid viewer
    And user clicks on close icon of second Datagrid viewer
    Then the open tableview should have 1 Datagrid viewer
    And Datagrid viewer should show the cards "CPD-106868, CPD-106717"
    And the picked cards of Datagrid viewer should be "CPD-106868"
    And no errors should have been logged
