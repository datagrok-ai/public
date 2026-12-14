@journey @viewers @realizes:viewers.line-chart
Feature: Line chart mouse-over row line
  A hover over a grid row draws the vertical mouse-over row line, and Show Mouse-over Row Line
  switches it off. Same fixture as line-chart.feature: spgi-100, one point per row on CAST Idea ID.
  The Stacked Bar Chart overview is walked with the other overview types in line-chart.feature
  (BDD round 13 Dec 2026).
  Not translated: Show Mouse-over Category — nothing reports which split line a category hovered in
  another viewer highlights; see MISSING.md.

  Background:
    Given user is logged in
    And user opens spgi dataset
    And user adds a line chart viewer with:
      | xColumnName  | CAST Idea ID     |
      | yColumnNames | Chemical Space X |
    Then the "rows shown" reading of line chart viewer should be 100
    And line chart viewer should report no error

  Scenario: A grid hover draws the mouse-over row line, and Show Mouse-over Row Line switches it off
    When user takes a snapshot of line chart viewer
    And user hovers over the "cell 3 of Id" area of grid
    Then the mouse-over row of the table should be 3
    And line chart viewer should have more ink than before
    When user moves the pointer away from grid
    And user sets "showMouseOverRowLine" property of line chart viewer to "false"
    And user takes a snapshot of line chart viewer
    And user hovers over the "cell 3 of Id" area of grid
    Then the mouse-over row of the table should be 3
    And line chart viewer should not have repainted
    When user moves the pointer away from grid
    And user sets "showMouseOverRowLine" property of line chart viewer to "true"
    Then no errors should have been logged
