@journey @viewers @realizes:charts.viewer.sunburst
Feature: Sunburst segments, clicks, filtering and the layout round trip
  The Sunburst draws a categorical hierarchy as nested rings, one segment per distinct value under
  its parent. Every claim is the viewer's own report: a segment is the `segment <path>` area (its
  path from the centre joined by " | ", `segment F | Caucasian`), and its row count the
  `rows of segment <path>` reading; `segments`, `hierarchy columns` and `on click` are readings too.
  The viewer is added from the ribbon's Add viewer gallery and its hierarchy is
  picked in the Select columns dialog of the Hierarchy property, as a user does it. The dialog keeps
  a column that is already in the hierarchy in its place and appends the ones checked after it, so
  RACE with SEX checked again is RACE, SEX (12 segments). The md's last step, SEX dragged back above
  RACE, has no gesture: the dialog's rows cannot be dragged (a drag starts a column drag-out), and the
  checked columns come back in the order of its rows, the current hierarchy's on top.
  The table is demog-1000 under a run's own name, which the layout the Layouts pane saves takes.
  Counts on demog-1000: SEX F 553 / M 447; F | Caucasian 480, F | Other 48, F | Black 18,
  F | Asian 7, M | Caucasian 416, M | Other 14, M | Black 9, M | Asian 8.
  Translated from the TestTrack case Charts/sunburst; its scenarios on ae.csv and spgi-100 are
  `sunburst-other-tables.feature`. The rows a Filter click filtered
  out come back when On Click goes back to Select, when the sunburst is closed (public#4425) and when
  the column of the clicked segment is removed (core#1174). One journey: every scenario puts the
  SEX, RACE hierarchy back, and the last one removes SEX and closes the viewer. That the hierarchy and
  On Click survive a project is the Charts package's `Viewers | Sunburst` test (every option through a
  layout) and the layout scenario here; the one project walk of the Charts viewers is `radar.feature`'s.

  Background:
    Given user is logged in
    And the package autostarts have completed
    And user opens demog-1000 dataset keeping the first 1000 rows as "Sunburst-{time}"
    When user clicks on "Add viewer" icon
    Then "Add Viewer" dialog should be visible
    When user clicks on first "Sunburst" card in "Add Viewer" dialog
    Then sunburst viewer should be visible
    And "Add Viewer" dialog should be absent
    When user picks "Properties..." from the context menu of the "view" area of sunburst viewer
    And user clicks on "..." button in "Hierarchy" property in context panel
    Then "Select columns..." dialog should be visible
    When user clicks on "None" link in "Select columns..." dialog
    Then "0 checked" text in "Select columns..." dialog should be visible
    When user toggles the "SEX" column in the column list of "Select columns..." dialog
    And user toggles the "RACE" column in the column list of "Select columns..." dialog
    Then "2 checked" text in "Select columns..." dialog should be visible
    When user clicks on OK button in "Select columns..." dialog
    Then "Select columns..." dialog should be absent
    And the "hierarchy columns" reading of sunburst viewer should be "SEX, RACE"
    And the "segments" reading of sunburst viewer should be 10

  Scenario: The hierarchy draws one segment per value with its row count
    Then the "segment names" reading of sunburst viewer should contain "F"
    And the "segment names" reading of sunburst viewer should contain "M"
    And the "segment names" reading of sunburst viewer should contain "F | Caucasian"
    And the "segment names" reading of sunburst viewer should contain "M | Asian"
    And the "rows of segment F" reading of sunburst viewer should be 553
    And the "rows of segment M" reading of sunburst viewer should be 447
    And the "rows of segment F | Caucasian" reading of sunburst viewer should be 480
    And the "rows of segment M | Asian" reading of sunburst viewer should be 8
    When user hovers over the "segment F | Black" area of sunburst viewer
    Then tooltip should contain text "18"
    And tooltip should contain text "Black"
    When user moves the pointer away from sunburst viewer
    And user clicks on "..." button in "Hierarchy" property in context panel
    Then "Select columns..." dialog should be visible
    When user toggles the "SEX" column in the column list of "Select columns..." dialog
    Then "1 checked" text in "Select columns..." dialog should be visible
    When user clicks on OK button in "Select columns..." dialog
    Then the "hierarchy columns" reading of sunburst viewer should be "RACE"
    And the "segments" reading of sunburst viewer should be 4
    And the "rows of segment Caucasian" reading of sunburst viewer should be 896
    When user clicks on "..." button in "Hierarchy" property in context panel
    Then "Select columns..." dialog should be visible
    When user toggles the "SEX" column in the column list of "Select columns..." dialog
    Then "2 checked" text in "Select columns..." dialog should be visible
    When user clicks on OK button in "Select columns..." dialog
    Then the "hierarchy columns" reading of sunburst viewer should be "RACE, SEX"
    And the "segments" reading of sunburst viewer should be 12
    And the "rows of segment Caucasian | F" reading of sunburst viewer should be 480
    And sunburst viewer should report no error
    When user clicks on "..." button in "Hierarchy" property in context panel
    Then "Select columns..." dialog should be visible
    When user clicks on "None" link in "Select columns..." dialog
    And user toggles the "SEX" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then the "hierarchy columns" reading of sunburst viewer should be "SEX"
    When user clicks on "..." button in "Hierarchy" property in context panel
    Then "Select columns..." dialog should be visible
    When user toggles the "RACE" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then the "hierarchy columns" reading of sunburst viewer should be "SEX, RACE"
    And the "segments" reading of sunburst viewer should be 10
    And no errors should have been logged

  Scenario: Click, Ctrl+Click, Shift+Click and Ctrl+Shift+Click select segments
    When user presses Escape in grid
    Then no rows should be selected
    When user clicks on the "segment F" area of sunburst viewer
    Then 553 rows should be selected
    And only rows where "SEX" is "F" should be selected
    When user clicks on the "segment M | Asian" area of sunburst viewer holding Control
    Then 561 rows should be selected
    When user clicks on the "segment M | Asian" area of sunburst viewer holding Control+Shift
    Then 553 rows should be selected
    And only rows where "SEX" is "F" should be selected
    When user clicks on the "segment M | Other" area of sunburst viewer holding Shift
    Then 567 rows should be selected
    When user clicks on the "segment F | Black" area of sunburst viewer
    Then 18 rows should be selected
    And no rows where "SEX" is "M" should be selected
    And no rows where "RACE" is "Caucasian" should be selected
    And no rows where "RACE" is "Other" should be selected
    And no rows where "RACE" is "Asian" should be selected
    When user presses Escape in grid
    Then no rows should be selected
    And no errors should have been logged

  @realizes:public#4425
  Scenario: On Click = Filter; a double-click on empty space and Reset View clear it, and so does a switch back to Select (github-2994, github-3097, public#4425)
    Given "Misc" category in context panel is expanded
    When user presses Escape in grid
    And user selects "Filter" in "On Click" property in context panel
    Then the "on click" reading of sunburst viewer should be "Filter"
    And "Row Source" property in context panel should contain text "All"
    When user clicks on the "segment F | Black" area of sunburst viewer
    Then 18 rows should pass the filter
    And the "segments" reading of sunburst viewer should be 10
    When user double-clicks on empty plot space of sunburst viewer
    Then 1000 rows should pass the filter
    When user clicks on the "segment M" area of sunburst viewer
    Then 447 rows should pass the filter
    And the filter should pass exactly the rows where "SEX" is "M"
    When user picks "Reset View" from the context menu of the "view" area of sunburst viewer
    Then 1000 rows should pass the filter
    When user clicks on the "segment F" area of sunburst viewer
    Then 553 rows should pass the filter
    When user selects "Select" in "On Click" property in context panel
    Then 1000 rows should pass the filter
    And the "on click" reading of sunburst viewer should be "Select"
    And "Row Source" property in context panel should contain text "Filtered"
    And no errors should have been logged

  Scenario: A layout saved from the Layouts pane restores the hierarchy
    Given the layouts named "Sunburst-{time}" are deleted when the feature ends
    And the toolbox pane is shown
    And Layouts accordion header in toolbox is expanded
    When user clicks on Save button in layouts pane
    Then "Sunburst-{time}" layout card should be visible
    When user picks "Properties..." from the context menu of the "view" area of sunburst viewer
    And user clicks on "..." button in "Hierarchy" property in context panel
    Then "Select columns..." dialog should be visible
    When user toggles the "SEX" column in the column list of "Select columns..." dialog
    Then "1 checked" text in "Select columns..." dialog should be visible
    When user clicks on OK button in "Select columns..." dialog
    Then the "hierarchy columns" reading of sunburst viewer should be "RACE"
    And the "segments" reading of sunburst viewer should be 4
    When user clicks on "Sunburst-{time}" layout card
    Then the "hierarchy columns" reading of sunburst viewer should be "SEX, RACE"
    And the "segments" reading of sunburst viewer should be 10
    And no errors should have been logged

  @realizes:core#1174 @realizes:public#4425
  Scenario: The viewer's filter and the Filter Panel combine (GROK-15543); removing the clicked column or closing the viewer gives the rows back (core#1174, public#4425)
    When user picks "Properties..." from the context menu of the "view" area of sunburst viewer
    Given "Misc" category in context panel is expanded
    When user selects "Filter" in "On Click" property in context panel
    And user clicks on the "segment F" area of sunburst viewer
    Then 553 rows should pass the filter
    When user clicks on filter icon in toolbar
    Then filter panel should be visible
    When user clicks on the "category Caucasian of RACE" area of filter panel
    Then 480 rows should pass the filter
    And no rows where "SEX" is "M" should pass the filter
    When user hovers over "RACE" filter card
    And user clicks on close of "RACE" filter card
    Then 553 rows should pass the filter
    And the filter should pass exactly the rows where "SEX" is "F"
    When user scrolls the grid to the "SEX" column
    And user picks "Remove" from the context menu of the "header SEX" area of grid
    Then 1000 rows should pass the filter
    When user clicks on the "segment Caucasian" area of sunburst viewer
    Then 896 rows should pass the filter
    When user clicks on close icon of sunburst viewer
    Then 1000 rows should pass the filter
    And no errors should have been logged
