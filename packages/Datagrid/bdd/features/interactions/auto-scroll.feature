@journey
Feature: Auto scroll to the current row
  With Auto Scroll To Current Row on, the cards scroll to the current row's card and mark it with a dark border
  whenever that card's row of cards is not the one last scrolled to: when the current row changes, and when it
  becomes a card; off, the current row leaves the cards where they are and unmarked. Select mode makes every filtered
  row a card (360, far more than the viewer shows at once). The rule over every case is
  src/tests/viewer-gestures-tests.ts ("auto scroll…").

  Background:
    Given user is logged in
    And user opens the compound cards demo
    And user sets "Mode" property of Datagrid viewer to "Select"
    And the context panel is closed

  Scenario: On, the current row's card is scrolled to and marked
    Given user clicks on settings icon of Datagrid viewer
    When user checks Auto Scroll To Current Row property
    And user makes row 300 current
    Then the card "CPD-101325" in Datagrid viewer should be marked as the current row
    When user makes row 2 current
    Then the card "CPD-106944" in Datagrid viewer should be marked as the current row

  Scenario: On, a current row that becomes a card is scrolled to
    Given user filters rows where "Series" is "Triazoles"
    When user makes row 300 current
    Then no card of Datagrid viewer should be marked as the current row
    When user resets the filter
    Then the card "CPD-101325" in Datagrid viewer should be marked as the current row

  Scenario: On, a plain click on a card makes its row current, as a click in the grid does
    When user clicks the card "CPD-106944" in Datagrid viewer
    Then the card "CPD-106944" in Datagrid viewer should be marked as the current row

  Scenario: Off, the current row moves nothing and marks nothing
    Given the context panel is closed
    And user clicks on settings icon of Datagrid viewer
    When user unchecks Auto Scroll To Current Row property
    Then no card of Datagrid viewer should be marked as the current row
    When user scrolls Datagrid viewer to the card "CPD-104157"
    And user makes row 300 current
    Then the first row of cards on screen in Datagrid viewer should hold the card "CPD-104157"
    And no card of Datagrid viewer should be marked as the current row
