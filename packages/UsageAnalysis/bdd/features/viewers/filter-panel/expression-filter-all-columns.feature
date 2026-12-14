@journey @viewers @realizes:viewers.filters @realizes:GROK-20977
Feature: Expression filter over All Columns
  With Column set to All Columns, the expression card looks for its value in every column it can
  compare it with, and keeps the rows where any of them holds it. The table is written below, and
  the Background checks the type each column gets from it: Name and Prediction are strings, Score
  and Mass doubles, Idea ID an integer, Registered a date. Score's short decimals are held in 32
  bits, so its first row reads 0.4699999988079071, while its 0.5 is exact. Prediction is Medium in
  2 rows (Alpha, Delta); Score shows 0.47 in 2 (Alpha, Gamma).
  The card's own gesture is claimed twice, each scenario committing a rule and claiming the rule
  the card shows as well as the rows it keeps, then Remove All and a fresh card: a text value in
  All Columns mode, typed in another case than the column holds it, and 0.47 with "=" on Score
  itself — the card compares a typed number in the 32-bit form Score stores (GROK-20977).
  Which rows every rule keeps — "equals" and "=" in any case, spaces around a value, an integer or
  a double, a comparison over every numeric column and no date, a date, a value no column holds —
  is the matching rule's, tested once where it lives: xamgle `filters_test.dart`, the expression
  card over this same table (BDD round 13 Dec 2026).

  Background:
    Given user is logged in
    And user opens a table "expression-types" with:
      | Name    | Prediction | Score | Mass        | Idea ID | Registered |
      | Alpha   | Medium     | 0.47  | 15.05460453 | 634783  | 2020-01-15 |
      | Beta    | Low        | 0.5   | 2.274373293 | 634784  | 2021-06-30 |
      | Gamma   | High       | 0.47  | 10.34033203 | 12      | 2022-03-01 |
      | Delta   | Medium     | 0.83  | 12.90704918 | 7       | 2020-01-15 |
      | Epsilon | Low        | 1.25  | 1.877748251 | 634783  | 2023-11-20 |
    Then "Prediction" column should have type "string"
    And "Score" column should have type "double"
    And "Mass" column should have type "double"
    And "Idea ID" column should have type "int"
    And "Registered" column should have type "datetime"
    And the value of "Score" column in row 1 should be "0.4699999988079071"
    And the value of "Score" column in row 2 should be "0.5"
    When user opens an empty filter panel
    And user picks "Add Filter | Expression" from the filter panel menu
    Then "Expression" filter card should be visible
    And all rows should pass the filter

  Scenario: All Columns with a text value keeps the rows of its category, and Remove All gives them back
    When user selects "All Columns" in Column input in "Expression" filter card
    And user selects "equals" in Operation input in "Expression" filter card
    And user types "medium" into Value input in "Expression" filter card
    And user clicks on "Add filter" button in "Expression" filter card
    Then the "categories of Expression" reading of filter panel should be "*  equals medium"
    And 2 rows should pass the filter
    And the filter should pass exactly the rows where "Prediction" is "Medium"
    When user picks "Remove All" from the filter panel menu
    Then all rows should pass the filter
    When user picks "Add Filter | Expression" from the filter panel menu
    Then "Expression" filter card should be visible
    And no errors should have been logged

  Scenario: A short decimal with "=" on Score keeps the rows that show it (GROK-20977)
    When user selects "Score" in Column input in "Expression" filter card
    And user selects "=" in Operation input in "Expression" filter card
    And user types "0.47" into Value input in "Expression" filter card
    And user clicks on "Add filter" button in "Expression" filter card
    Then the "categories of Expression" reading of filter panel should be "${Score} = 0.47"
    And 2 rows should pass the filter
    And the filter should pass exactly the rows where "Score" is between 0.465 and 0.475
    When user picks "Remove All" from the filter panel menu
    Then all rows should pass the filter
    And no errors should have been logged
