Feature: The Datagrid in the toolbox
  The table view's toolbox lists Datagrid in its Viewers pane, among the platform's viewers; a click on it adds a
  Datagrid viewer to the view, beside the grid, set up for the table on its own: the first column named id (else the
  first plain one) names the cards, and the first number columns are their lines (src/tests/settings-tests.ts).

  Scenario: The Viewers pane adds a Datagrid viewer
    Given user is logged in
    And user opens cars dataset
    And the toolbox pane is shown
    And user selects the first 3 rows
    When user clicks on Datagrid icon in the toolbox
    Then the open tableview should have 1 Datagrid viewer
    And Datagrid viewer should show the cards "alfaromeo, audi, bmw"
    And the status line of Datagrid viewer should read "3 cards"
    And the labels of Datagrid viewer should start with "model"
