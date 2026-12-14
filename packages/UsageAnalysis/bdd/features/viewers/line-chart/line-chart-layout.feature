@journey @viewers @realizes:viewers.line-chart
Feature: Line chart through a saved layout
  What `line-chart.md` saves with the view and expects back, each time with the viewer closed before
  the layout is applied, so that nothing on the screen is left over from before: the configured
  chart (X = STARTED, Y = AGE and HEIGHT, split by SEX, Multi Axis, Line Width 3, spline
  interpolation), the four Selection checkboxes switched away from their defaults and the Data
  panel's Pack Categories, all in one save and one load. Then `legend-color-and-persistence.md`'s
  second scenario: a category colour picked in the legend itself comes back from a layout applied
  after the viewer was closed. The checks read the viewer's own look and readings after the reload;
  the legend colour is taken off the column between the save and the load, so the layout has to
  bring it back. The layouts go through the server by the API (the md uses View > Layout).
  One journey on demog-1000, whose SEX has F and M; the layouts are deleted at the end.
  Not translated: the md's right-click paths to Split Columns and Multi Axis — the same properties,
  set directly; the gesture is not what these scenarios are about. What Show Selected Rows does to the
  chart is `line-chart-selection.feature`'s; the project round-trip of the legend colour repeated the
  layout's (a project restores the view through its layout; BDD round 13 Dec 2026).
  Closed issue: a layout with a categorical X and Row Source = Selected, applied with nothing
  selected, loads without an error and then draws the rows selected (public#2350).

  Background:
    Given user is logged in
    And user opens demog-1000 dataset
    And user adds a line chart viewer with:
      | xColumnName  | AGE    |
      | yColumnNames | HEIGHT |
    Then line chart viewer should report no error

  Scenario: The configured chart, its Selection checkboxes and Pack Categories come back from a layout applied after the viewer was closed
    When user sets properties of line chart viewer:
      | xColumnName           | STARTED     |
      | yColumnNames          | AGE, HEIGHT |
      | splitColumnNames      | SEX         |
      | multiAxis             | true        |
      | lineWidth             | 3           |
      | interpolation         | Spline      |
      | packCategories        | false       |
      | showSelectedRows      | false       |
      | showCurrentRowLine    | true        |
      | showMouseOverCategory | false       |
      | showMouseOverRowLine  | false       |
    Then the "x column" reading of line chart viewer should be "STARTED"
    And the "y columns" reading of line chart viewer should be "AGE, HEIGHT"
    And the "split columns" reading of line chart viewer should be 1
    And the "multi axis" reading of line chart viewer should be "true"
    When user saves the layout of the current table view to the server
    And user clicks on close icon of line chart viewer
    Then line chart viewer should be absent
    When user loads the saved layout
    Then line chart viewer should be visible
    And properties of line chart viewer should be:
      | xColumnName           | STARTED     |
      | yColumnNames          | AGE, HEIGHT |
      | splitColumnNames      | SEX         |
      | multiAxis             | true        |
      | lineWidth             | 3           |
      | interpolation         | Spline      |
      | packCategories        | false       |
      | showSelectedRows      | false       |
      | showCurrentRowLine    | true        |
      | showMouseOverCategory | false       |
      | showMouseOverRowLine  | false       |
    And the "x column" reading of line chart viewer should be "STARTED"
    And the "y columns" reading of line chart viewer should be "AGE, HEIGHT"
    And the "split columns" reading of line chart viewer should be 1
    And the "categories" reading of line chart viewer should be 2
    And the "multi axis" reading of line chart viewer should be "true"
    And the "charts" reading of line chart viewer should be 1
    And line chart viewer should report no error
    And line chart viewer should be painted
    And no errors should have been logged
    When user sets properties of line chart viewer:
      | xColumnName           | AGE    |
      | yColumnNames          | HEIGHT |
      | splitColumnNames      |        |
      | multiAxis             | false  |
      | packCategories        | true   |
      | showSelectedRows      | true   |
      | showCurrentRowLine    | false  |
      | showMouseOverCategory | true   |
      | showMouseOverRowLine  | true   |
    Then the "multi axis" reading of line chart viewer should be "false"

  @realizes:public#2350
  Scenario: A layout with a categorical X and Row Source Selected loads with nothing selected (public#2350)
    When user sets properties of line chart viewer:
      | xColumnName  | RACE     |
      | yColumnNames | AGE      |
      | rowSource    | Selected |
    And user selects rows where "RACE" is "Asian"
    Then the "rows shown" reading of line chart viewer should be 15
    When user saves the layout of the current table view
    And user clears the row selection
    Then the "rows shown" reading of line chart viewer should be 0
    When user loads the saved layout
    Then line chart viewer should report no error
    And "rowSource" property of line chart viewer should be "Selected"
    And the "rows shown" reading of line chart viewer should be 0
    When user selects rows where "RACE" is "Black"
    Then the "rows shown" reading of line chart viewer should be 27
    And the "x categories" reading of line chart viewer should be 1
    When user clears the row selection
    And user sets properties of line chart viewer:
      | xColumnName  | AGE      |
      | yColumnNames | HEIGHT   |
      | rowSource    | Filtered |
    Then no errors should have been logged

  Scenario: A colour picked in the legend comes back from a layout
    When user sets "splitColumnNames" property of line chart viewer to "SEX"
    Then legend of line chart viewer should be visible
    When user right-clicks on "F" legend item in legend of line chart viewer
    Then "F" dialog should be visible
    When user picks the color "#9467BD" in the color picker dialog
    And user clicks on OK button in "F" dialog
    Then the categorical color of "F" in "SEX" column should be "#9467BD"
    And the "F" item in the legend of line chart viewer should be colored "#9467BD"
    When user saves the layout of the current table view to the server
    And user clicks on close icon of line chart viewer
    Then line chart viewer should be absent
    When user removes the coloring of "SEX" column
    Then "SEX" column should have no color coding
    When user loads the saved layout
    Then line chart viewer should be visible
    And legend of line chart viewer should be visible
    And the categorical color of "F" in "SEX" column should be "#9467BD"
    And the "F" item in the legend of line chart viewer should be colored "#9467BD"
    And no errors should have been logged
