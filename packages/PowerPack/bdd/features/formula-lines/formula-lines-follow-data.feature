@viewers @realizes:viewers.scatter-plot @realizes:viewers.line-chart @realizes:powerpack.dialogs.formula-lines
Feature: Formula lines on statistics follow the data the user corrects
  A line on a column aggregate (`avg($[price])`) and a band on a column statistic (`> q3`) are
  evaluated again when the values of the table change, also while they are hidden, so they never show
  a statistic of data that is no longer there. On cars (30 rows), the lines in the table's
  `.formula-lines` tag as a script puts them there: the mean price is 13,059 and its third quartile
  16,500; with the first five prices corrected to 1..5 they are 10,887 and 13,436, so the mean drops
  below the 12,000 line and the 15,000 line falls inside the top-quarter band.
  A region on the price axis selects the rows of the part of it the plot shows: 3 cars cost 8,000 to
  12,000, 2 of them with at most 100 horsepower.

  Background:
    Given user is logged in
    And user opens cars dataset
    When user sets the ".formula-lines" tag of the table to:
      """
      [{"type": "line", "title": "Mean", "formula": "${price} = avg($[price])"},
       {"type": "band", "title": "Top quarter", "formula": "${price} > q3", "column2": "horsepower"},
       {"type": "line", "title": "12k", "formula": "${price} = 12000"},
       {"type": "line", "title": "15k", "formula": "${price} = 15000"}]
      """
    And user adds a scatter plot viewer with:
      | xColumnName | horsepower |
      | yColumnName | price      |
    And user resizes scatter plot viewer to 800 by 500
    Then the "formula line Mean" area of scatter plot viewer should lie above the "formula line 12k" area
    And the "formula line 15k" area of scatter plot viewer should lie below the "formula band Top quarter" area

  Scenario: The mean line and the top-quarter band move with the prices corrected in the grid
    When user clicks on the "cell 1 of model" area of grid
    And user moves the current cell of grid to the "price" column
    And user edits 5 cells down the column from the current one
    Then the "formula line Mean" area of scatter plot viewer should lie below the "formula line 12k" area
    And the "formula line 15k" area of scatter plot viewer should lie inside the "formula band Top quarter" area
    And no errors should have been logged

  Scenario: Lines hidden while the prices are corrected come back at the new statistics
    When user sets "showDataframeFormulaLines" property of scatter plot viewer to "false"
    Then scatter plot viewer should draw 0 formula lines
    When user clicks on the "cell 1 of model" area of grid
    And user moves the current cell of grid to the "price" column
    And user edits 5 cells down the column from the current one
    And user sets "showDataframeFormulaLines" property of scatter plot viewer to "true"
    Then scatter plot viewer should draw 4 formula lines
    And the "formula line Mean" area of scatter plot viewer should lie below the "formula line 12k" area
    And the "formula line 15k" area of scatter plot viewer should lie inside the "formula band Top quarter" area
    And no errors should have been logged

  Scenario: A price region selects the rows of the part of it the plot shows
    When user sets the ".annotation-regions" tag of the table to:
      """
      [{"type": "formula", "header": "Mid price", "formula1": "${price} = 8000", "formula2": "${price} = 12000"}]
      """
    And user clicks on the "region Mid price" area of scatter plot viewer
    Then 3 rows should be selected
    When user sets properties of scatter plot viewer:
      | xMin | 60  |
      | xMax | 100 |
    And user clicks on the "region Mid price" area of scatter plot viewer
    Then 2 rows should be selected
    When user sets properties of scatter plot viewer:
      | xMin |  |
      | xMax |  |
    And user clicks on the "region Mid price" area of scatter plot viewer
    Then 3 rows should be selected
    And no errors should have been logged
