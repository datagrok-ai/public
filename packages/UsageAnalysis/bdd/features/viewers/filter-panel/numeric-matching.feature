@journey @viewers @realizes:viewers.filters
Feature: Numeric matching in the search box
  A float column keeps its values in single precision, so the cell that shows as 0.47 holds
  0.4699999988079071; the search box compares a typed number in the form the column stores it, so
  "0.47" finds both 0.47 rows, ">= 0.83" keeps the 0.83 row and "< 0.47" drops it.
  Not translated: which rows the search keeps is claimed by count only — the row check compares
  the stored single-precision value against a typed bound, which is the very comparison under test.
  The expression filter's comparisons of the same values (Score "= 0.47", All Columns "equals" with a
  number) are `expression-filter-all-columns.feature` and the expression card's xamgle test (BDD round
  13 Dec 2026).

  Background:
    Given user is logged in
    And the toolbox pane is shown
    And user opens a table "scores" with:
      | Score | Prediction |
      | 0.47  | Medium     |
      | 0.5   | Low        |
      | 0.47  | High       |
      | 0.83  | Medium     |
      | 1.25  | Low        |
    Then all rows should pass the filter

  Scenario: Ctrl+F, a float typed as the cell shows it, Enter — the search box filters the rows
    When user presses Control+f in grid overlay
    Then table search should be visible
    When user types "0.47" into table search
    And user presses Enter in table search
    Then 2 rows should pass the filter
    When user types ">= 0.83" into table search
    And user presses Enter in table search
    Then 2 rows should pass the filter
    When user types "< 0.47" into table search
    And user presses Enter in table search
    Then 0 rows should pass the filter
    When user types "0.47-0.5" into table search
    And user presses Enter in table search
    Then 3 rows should pass the filter
    When user clears table search
    And user presses Enter in table search
    Then all rows should pass the filter
    And no errors should have been logged
