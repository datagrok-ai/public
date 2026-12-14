@journey @viewers @realizes:charts.viewer.tree @realizes:viewers.filters.categorical
Feature: Tree filter panel, clicks, style settings, On Click and the Clone View round trip
  The Tree viewer draws a categorical hierarchy as branches and reports each one it drew as a
  `branch <path>` area (the names from the root down, `branch All | false | F | Asian`, on the line
  into the node, where a click selects its rows), with `branches` and `rows of branch <path>`
  readings; a style setting is claimed as reaching the viewer (its property) and the viewer drawing
  again (its canvas changed). The viewer is added from the ribbon's Add viewer gallery on demog-1000
  (1000 rows; CONTROL true 6, all Caucasian: 5 F, 1 M; false | F | Asian 7, false | F | Black 18,
  false | M | Asian 8) and its hierarchy is picked in the Select columns dialog of the
  Hierarchy property.
  With On Click set to Filter, a click on a branch filters the table to the rows under it, a Shift+click
  or a Control+click adds another branch's rows, and a plain click starts over from the new branch;
  switched back to Select, the clicks select again (public#3298). Rows selected in the grid are drawn on
  the tree, and clearing the selection takes the highlight away (public#3249). A first click made with
  Shift filters to the branch too (public#4393, fixed). The rows a Filter click filtered out come back
  when On Click goes back to Select, when the tree is closed (public#4425) and when the column of the
  clicked branch is removed (core#1174).
  Translated from the TestTrack cases Charts/tree and Charts/charts-ui (branch clicks with Shift), and
  the github-3245 spec tree-rowsource-onclick-state-bug. The hierarchy is checked in the order CONTROL,
  SEX, RACE; the dialog keeps the check order, so no row is dragged.
  One journey (it was tree.feature and tree-on-click-filter.feature, each scenario a test of its own,
  until 2026-12-13): every scenario puts back what it changed, a scenario that reads the Context Panel
  first brings the tree's properties back to it, and the last one removes RACE and closes the tree.
  That the settings survive a project is the Charts package's `Viewers | Tree` test (every option
  through a layout); the one project walk of the Charts viewers is `radar.feature`'s.

  Background:
    Given user is logged in
    And the package autostarts have completed
    And user opens demog-1000 dataset
    When user clicks on "Add viewer" icon
    Then "Add Viewer" dialog should be visible
    When user clicks on first "Tree" card in "Add Viewer" dialog
    Then tree viewer should be visible
    And tree viewer should be bound to table "demog-1000"
    When user clicks on grid
    And user clicks on settings icon of tree viewer
    Then "Hierarchy" property in context panel should be visible
    When user clicks on "..." button in "Hierarchy" property in context panel
    Then "Select columns..." dialog should be visible
    When user clicks on "None" link in "Select columns..." dialog
    Then "0 checked" text in "Select columns..." dialog should be visible
    When user toggles the "CONTROL" column in the column list of "Select columns..." dialog
    And user toggles the "SEX" column in the column list of "Select columns..." dialog
    And user toggles the "RACE" column in the column list of "Select columns..." dialog
    Then "3 checked" text in "Select columns..." dialog should be visible
    When user clicks on OK button in "Select columns..." dialog
    Then "Select columns..." dialog should be absent
    And "Hierarchy" property of tree viewer should be "CONTROL, SEX, RACE"
    And tree viewer should be painted
    And tree viewer should have a "branch All | false | F | Asian" area

  Scenario: The Tree follows the Filter Panel
    When user clicks on filter icon in toolbar
    Then filter panel should be visible
    When user takes a snapshot of tree viewer
    And user clicks on the "category true of CONTROL" area of filter panel
    Then 6 rows should pass the filter
    And the filter should pass exactly the rows where "CONTROL" is "true"
    And tree viewer should have repainted
    And tree viewer should have a "branch All | true | F | Caucasian" area
    And tree viewer should not have a "branch All | false" area
    And no errors should have been logged
    When user takes a snapshot of tree viewer
    And user hovers over "CONTROL" filter card
    And user clicks on close of "CONTROL" filter card
    Then 1000 rows should pass the filter
    And tree viewer should have repainted
    And tree viewer should have a "branch All | false" area
    And no errors should have been logged

  Scenario: Shift+Click on branches adds their rows to the selection
    When user presses Escape in grid
    Then no rows should be selected
    When user clicks on the "branch All | false | F | Asian" area of tree viewer holding Shift
    And user clicks on the "branch All | false | F | Black" area of tree viewer holding Shift
    And user clicks on the "branch All | false | M | Asian" area of tree viewer holding Shift
    Then 33 rows should be selected
    When user clicks on the "branch All | true | F | Caucasian" area of tree viewer holding Shift
    Then 38 rows should be selected
    And no errors should have been logged

  Scenario: A branch Shift+clicked under a filter adds only the rows under it
    When user presses Escape in grid
    And user clicks on the "branch All | false | F | Asian" area of tree viewer holding Shift
    And user clicks on the "branch All | false | F | Black" area of tree viewer holding Shift
    And user clicks on the "branch All | false | M | Asian" area of tree viewer holding Shift
    Then 33 rows should be selected
    When user adds a card for "CONTROL" to the filter panel
    And user clicks on the "category true of CONTROL" area of filter panel
    Then 6 rows should pass the filter
    And 0 selected rows should pass the filter
    When user clicks on the "branch All | true | F | Caucasian" area of tree viewer holding Shift
    Then 5 selected rows should pass the filter
    When user hovers over "CONTROL" filter card
    And user clicks on close of "CONTROL" filter card
    Then 1000 rows should pass the filter
    And 38 rows should be selected
    When user presses Escape in grid
    Then no rows should be selected
    And no errors should have been logged

  Scenario: On Click sets Row Source (github-3245, GROK-18323)
    When user clicks on settings icon of tree viewer
    Then the context panel should show "Tree"
    Given "Misc" category in context panel is expanded
    When user clicks on value of "On Click" property in context panel
    Then "On Click" property in context panel should offer "Select, Filter, None"
    When user selects "Filter" in "On Click" property in context panel
    Then "On Click" property of tree viewer should be "Filter"
    And "Row Source" property in context panel should contain text "All"
    When user selects "None" in "On Click" property in context panel
    Then "Row Source" property in context panel should contain text "All"
    When user selects "Select" in "On Click" property in context panel
    Then "Row Source" property in context panel should contain text "Filtered"
    And no errors should have been logged

  @realizes:public#3249 @realizes:public#3298 @realizes:public#4425
  Scenario: The grid's selection is drawn on the tree; a click filters to the branch, Shift or Control adds a branch, a plain click starts over, and Select gives the rows back and selects again (public#3249, public#3298, public#4425)
    When user takes a snapshot of tree viewer
    And user selects rows where "RACE" is "Asian"
    Then 15 rows should be selected
    And tree viewer should show more selection highlight than before
    When user takes a snapshot of tree viewer
    And user clears the row selection
    Then no rows should be selected
    And tree viewer should show less selection highlight than before
    When user clicks on settings icon of tree viewer
    Then the context panel should show "Tree"
    Given "Misc" category in context panel is expanded
    When user selects "Filter" in "On Click" property in context panel
    Then "On Click" property of tree viewer should be "Filter"
    And 1000 rows should pass the filter
    When user clicks on the "branch All | false | F | Asian" area of tree viewer
    Then 7 rows should pass the filter
    And no rows where "SEX" is "M" should pass the filter
    And no rows where "RACE" is "Caucasian" should pass the filter
    And no rows should be selected
    When user clicks on the "branch All | false | M | Asian" area of tree viewer holding Shift
    Then 15 rows should pass the filter
    And the filter should pass exactly the rows where "RACE" is "Asian"
    When user clicks on the "branch All | true | F | Caucasian" area of tree viewer
    Then 5 rows should pass the filter
    And no rows where "CONTROL" is "false" should pass the filter
    And no rows where "RACE" is "Asian" should pass the filter
    And no rows should be selected
    When user clicks on the "branch All | false | F | Asian" area of tree viewer
    Then 7 rows should pass the filter
    When user clicks on the "branch All | false | M | Asian" area of tree viewer holding Control
    Then 15 rows should pass the filter
    And the filter should pass exactly the rows where "RACE" is "Asian"
    And no rows should be selected
    When user selects "Select" in "On Click" property in context panel
    Then "On Click" property of tree viewer should be "Select"
    And 1000 rows should pass the filter
    When user clicks on the "branch All | false | F | Asian" area of tree viewer
    Then 7 rows should be selected
    And no rows where "SEX" is "M" should be selected
    When user clicks on the "branch All | false | M | Asian" area of tree viewer holding Control
    Then 15 rows should be selected
    When user presses Escape in grid
    Then no rows should be selected
    And no errors should have been logged

  Scenario: Style, size and color settings apply without errors (github-3221, GROK-17376, GROK-17405, GROK-18087)
    When user clicks on settings icon of tree viewer
    Then the context panel should show "Tree"
    Given "Style" category in context panel is expanded
    Then "Orient" property of tree viewer should be "LR"
    And "Layout" property of tree viewer should be "orthogonal"
    When user takes a snapshot of tree viewer
    And user checks "Show Counts" property in context panel
    Then "Show Counts" property of tree viewer should be "true"
    And tree viewer should have repainted
    And no errors should have been logged
    When user takes a snapshot of tree viewer
    And user enters "20" into "Font Size" property in context panel
    Then "Font Size" property of tree viewer should be "20"
    And tree viewer should have repainted
    When user takes a snapshot of tree viewer
    And user enters "0" into "Label Rotate" property in context panel
    Then "Label Rotate" property of tree viewer should be "0"
    And tree viewer should have repainted
    And no errors should have been logged
    When user takes a snapshot of tree viewer
    And user selects "TB" in "Orient" property in context panel
    Then tree viewer should have repainted
    When user takes a snapshot of tree viewer
    And user selects "RL" in "Orient" property in context panel
    Then tree viewer should have repainted
    When user takes a snapshot of tree viewer
    And user selects "LR" in "Orient" property in context panel
    Then tree viewer should have repainted
    And no errors should have been logged
    When user takes a snapshot of tree viewer
    And user selects "radial" in "Layout" property in context panel
    Then tree viewer should have repainted
    When user takes a snapshot of tree viewer
    And user selects "orthogonal" in "Layout" property in context panel
    Then tree viewer should have repainted
    And no errors should have been logged
    Given "Size" category in context panel is expanded
    When user takes a snapshot of tree viewer
    And user selects "HEIGHT" in "Size" property in context panel
    Then "Size" property of tree viewer should be "HEIGHT"
    And tree viewer should have repainted
    And no errors should have been logged
    When user selects "nulls" in "Size Aggr Type" property in context panel
    Then "Size Aggr Type" property of tree viewer should be "nulls"
    And tree viewer should be painted
    When user selects "#selected" in "Size Aggr Type" property in context panel
    Then "Size Aggr Type" property of tree viewer should be "#selected"
    And tree viewer should be painted
    When user selects "avg" in "Size Aggr Type" property in context panel
    Then "Size Aggr Type" property of tree viewer should be "avg"
    And tree viewer should be painted
    And no errors should have been logged
    Given "Color" category in context panel is expanded
    When user takes a snapshot of tree viewer
    And user selects "AGE" in "Color" property in context panel
    Then "Color" property of tree viewer should be "AGE"
    And tree viewer should have repainted
    And no errors should have been logged
    Given "Value" category in context panel is expanded
    When user unchecks "Include Nulls" property in context panel
    Then "Include Nulls" property of tree viewer should be "false"
    When user checks "Include Nulls" property in context panel
    Then "Include Nulls" property of tree viewer should be "true"
    And no errors should have been logged
    When user takes a snapshot of tree viewer
    And user double-clicks on the "cell 1 of RACE" area of grid
    And user presses Control+A
    And user types "Other" at the caret
    And user presses Enter
    Then the value of "RACE" column in row 1 should be "Other"
    And tree viewer should have repainted
    When user sets "RACE" column in row 1 to "Caucasian"
    Then the value of "RACE" column in row 1 should be "Caucasian"
    And no errors should have been logged

  Scenario: Settings survive Clone View (GROK-18322, GROK-18265, GROK-18324)
    When user clicks on settings icon of tree viewer
    Then the context panel should show "Tree"
    Given "Style" category in context panel is expanded
    When user checks "Show Counts" property in context panel
    And user enters "20" into "Font Size" property in context panel
    And user selects "TB" in "Orient" property in context panel
    Given "Misc" category in context panel is expanded
    When user selects "Filter" in "On Click" property in context panel
    Then properties of tree viewer should be:
      | Hierarchy   | CONTROL, SEX, RACE |
      | Show Counts | true               |
      | Font Size   | 20                 |
      | Orient      | TB                 |
      | On Click    | Filter             |
    When user picks "View > Layout > Clone View" from the top menu
    Then the open table views should be exactly "demog-1000, demog-1000"
    And the open tableview should have 1 tree viewer
    And tree viewer should be painted
    And properties of tree viewer should be:
      | Hierarchy   | CONTROL, SEX, RACE |
      | Show Counts | true               |
      | Font Size   | 20                 |
      | Orient      | TB                 |
      | On Click    | Filter             |
    When user closes the current view
    Then the "demog-1000" view should be current
    And no errors should have been logged

  @realizes:core#1174 @realizes:public#4425
  Scenario: A first click made with Shift filters to the branch as a plain click does; removing the clicked column or closing the tree gives the rows back (core#1174, public#4425)
    When user clicks on settings icon of tree viewer
    Then the context panel should show "Tree"
    Given "Misc" category in context panel is expanded
    When user selects "Filter" in "On Click" property in context panel
    Then "On Click" property of tree viewer should be "Filter"
    And 1000 rows should pass the filter
    When user clicks on the "branch All | false | F | Asian" area of tree viewer holding Shift
    Then 7 rows should pass the filter
    When user scrolls the grid to the "RACE" column
    And user picks "Remove" from the context menu of the "header RACE" area of grid
    Then 1000 rows should pass the filter
    When user clicks on the "branch All | false | F" area of tree viewer
    Then 548 rows should pass the filter
    When user clicks on close icon of tree viewer
    Then 1000 rows should pass the filter
    And no errors should have been logged
