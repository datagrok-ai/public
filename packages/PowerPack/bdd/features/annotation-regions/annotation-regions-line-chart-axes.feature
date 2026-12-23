@viewers @realizes:viewers.line-chart @realizes:powerpack.dialogs.formula-lines
Feature: Line chart regions and lines follow its multi axis mode and an inverted X axis
  With Multi Axis on, the charts of the Y columns share one box, each on its own scale: a region of
  each column is drawn on its column's scale, hovered and clicked there, and selects the same rows as
  in the stacked charts. Vertical formula lines follow an inverted X axis. On demog-1000 (the line
  chart aggregates HEIGHT and WEIGHT by AGE): 822 rows have an average height of 165 to 175 per age.

  Background:
    Given user is logged in
    And user opens demog-1000 dataset

  Scenario: A region keeps its rows when the user switches Multi Axis on and off
    Given user adds a line chart viewer with:
      | xColumnName       | AGE            |
      | yColumnNames      | HEIGHT, WEIGHT |
      | annotationRegions | [{"type":"formula","header":"Medium height","formula1":"${avg(HEIGHT)} = 165","formula2":"${avg(HEIGHT)} = 175"}] |
    And user resizes line chart viewer to 800 by 500
    When user clicks on the "left edge of region Medium height" area of line chart viewer
    Then 822 rows should be selected
    When user clears the row selection
    And user sets "multiAxis" property of line chart viewer to "true"
    Then the "regions shown" reading of line chart viewer should be 1
    And line chart viewer should have a "region Medium height" area
    When user hovers over the "left edge of region Medium height" area of line chart viewer
    Then the "regions hovered" reading of line chart viewer should be 1
    And tooltip should contain text "822 rows"
    When user clicks on the "left edge of region Medium height" area of line chart viewer
    Then 822 rows should be selected
    When user clears the row selection
    And user sets "multiAxis" property of line chart viewer to "false"
    And user clicks on the "left edge of region Medium height" area of line chart viewer
    Then 822 rows should be selected
    When user clears the row selection
    And user moves the pointer away from line chart viewer
    Then the "regions hovered" reading of line chart viewer should be 0
    And no errors should have been logged

  Scenario: Vertical formula lines swap sides when the X axis is inverted
    Given user adds a line chart viewer with:
      | xColumnName  | AGE                                                                                                  |
      | yColumnNames | HEIGHT                                                                                               |
      | formulaLines | [{"type":"line","title":"Thirty","formula":"${AGE} = 30"},{"type":"line","title":"Sixty","formula":"${AGE} = 60"}] |
    And user resizes line chart viewer to 800 by 500
    Then the "formula line Thirty" area of line chart viewer should lie to the left of the "formula line Sixty" area
    When user sets "invertXAxis" property of line chart viewer to "true"
    Then the "formula line Thirty" area of line chart viewer should lie to the right of the "formula line Sixty" area
    When user sets "invertXAxis" property of line chart viewer to "false"
    Then the "formula line Thirty" area of line chart viewer should lie to the left of the "formula line Sixty" area
    And no errors should have been logged
