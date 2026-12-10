@guide @tutorial
Feature: How-to · Tables, views and projects
  A how-to of the Datagrok series (features/howto, filmed with `grok-bdd guide`: the @tutorial tag films it as a demo
  clip that outlines what each step presses). What two views of one table share: demog's view has a grid and a
  scatter plot; View > Layout > Clone View made "demog copy" off camera, and a histogram of AGE was added to the copy
  (the first view is current again). On camera rows 1 to 10 are selected by their row headers in the first view, and
  the copy, clicked by its tab, shows the same 10 rows selected in its grid, plot and histogram; there the filter
  panel keeps only the F rows (3243 of 5850), and back in the first view, which has no filter panel, the same 3243
  rows pass: the selection and the filter are the table's, the viewers each view's own (the filter bitset belongs to
  the DataFrame). Nothing is made on the server.

  Scenario: Views of one table share their rows
    Views of one table show the same rows: a selection or a filter made in one view shows in every other.

    Given user is logged in
    And simple mode is off
    And user opens demog dataset
    And user adds a scatter plot viewer with:
      | xColumnName | AGE    |
      | yColumnName | WEIGHT |
    And user picks "View > Layout > Clone View" from the top menu
    And the "demog copy" view should be current
    And user adds a histogram viewer with:
      | valueColumnName | AGE |
    And user clicks on the tab of the "demog" view
    And the "demog" view should be current
    And the toolbox pane is hidden
    And the context panel is closed
    And the browse panel is closed
    # caption: Two views of the demog table, a tab each
    When user hovers over "demog copy" view tab
    # caption: Select rows in this view
    When user clicks on the "row header 1" area of grid
    And user clicks on the "row header 10" area of grid holding Shift
    Then 10 rows should be selected
    # caption: The other view shows the same rows selected
    When user clicks on the tab of the "demog copy" view
    Then the "demog copy" view should be current
    And 10 rows should be selected
    And histogram viewer should show a selection highlight
    # caption: Filter in this view: keep only women
    When user clicks on filter icon in toolbar
    Then filter panel should be visible
    When user clicks on the "category F of SEX" area of filter panel
    Then 3243 rows should pass the filter
    # caption: The first view shows only those rows too
    When user clicks on the tab of the "demog" view
    Then the "demog" view should be current
    And 3243 rows should pass the filter
    When user hovers over the text "Filtered" in status bar
    When the video says "Each view keeps its viewers. Selection and filter are shared"
    And user hovers over "demog copy" view tab
    Then no errors should have been logged
