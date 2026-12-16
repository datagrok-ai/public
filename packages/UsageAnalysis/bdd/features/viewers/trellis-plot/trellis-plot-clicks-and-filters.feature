@journey @viewers @realizes:viewers.trellis-plot
Feature: Trellis plot clicks, selection, filter and row source
  What a click on a cell does as an analyst drills into a dashboard under each On Click (GROK-17708, GROK-17714,
  core#932), Row Source and On Click correcting each other (GROK-17711), the eight row sources and the Filter formula.
  One journey on demog-1000 with SEX by RACE: F | Caucasian holds 480 rows, M | Caucasian 416, M | Asian 8, F | Black 18.

  Background:
    Given user is logged in
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    Then the "cells" reading of trellis plot viewer should be 8
    And "On Click" property of trellis plot viewer should be "None"

  Scenario: Switching On Click alone redraws nothing; under None a click only makes the cell current, and both trellis events fire
    Then the "cells inert" reading of trellis plot viewer should be "false"
    When user remembers the "cell signature F | Caucasian" reading of trellis plot viewer
    And user sets "On Click" property of trellis plot viewer to "Select"
    Then the "cell signature F | Caucasian" reading of trellis plot viewer should be as remembered
    And the "columns" reading of trellis plot viewer should be 2
    And the "cells inert" reading of trellis plot viewer should be "true"
    When user sets "On Click" property of trellis plot viewer to "None"
    And user clicks on the "cell M | Black" area of trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "M | Black"
    And trellis plot viewer should have a "current cell" area
    And trellis plot viewer should have repainted
    And no rows should be selected
    And all rows should pass the filter
    Given user listens for "d4-trellis-plot-current-cell-changed" event on trellis plot viewer
    And user listens for "d4-trellis-plot-inner-viewer-clicked" event on trellis plot viewer
    When user clicks on the "cell body F | Black" area of trellis plot viewer
    And user clicks on the "cell F | Black" area of trellis plot viewer
    Then "d4-trellis-plot-current-cell-changed" event should have fired on trellis plot viewer
    And "d4-trellis-plot-inner-viewer-clicked" event should have fired on trellis plot viewer
    When user sets properties of trellis plot viewer:
      | X Column Names | DIS_POP |
      | Y Column Names |         |
    And user listens for "d4-trellis-plot-inner-viewer-clicked" event on trellis plot viewer
    And user clicks on the "cell body RA" area of trellis plot viewer
    Then "d4-trellis-plot-inner-viewer-clicked" event should have fired on trellis plot viewer
    When user sets properties of trellis plot viewer:
      | X Column Names | SEX  |
      | Y Column Names | RACE |
    Then no errors should have been logged

  Scenario: Under Select a click picks the cell's rows and Control, Shift and Control+Shift edit the set; a cell the filter emptied still adds its rows; the rows outlive a type and a split change; an empty cell takes the current cell
    When user sets "On Click" property of trellis plot viewer to "Select"
    And user clicks on the "cell body F | Caucasian" area of trellis plot viewer
    Then 480 rows should be selected
    And no rows where "SEX" is "M" should be selected
    And the "selected cells" reading of trellis plot viewer should be "F | Caucasian"
    When user clicks on the "cell F | Caucasian" area of trellis plot viewer
    Then no rows should be selected
    When user clicks on the "cell M | Caucasian" area of trellis plot viewer
    And user clicks on the "cell F | Caucasian" area of trellis plot viewer
    Then 480 rows should be selected
    When user clicks on the "cell M | Caucasian" area of trellis plot viewer holding Control
    And user clicks on the "cell M | Asian" area of trellis plot viewer holding Control
    Then 904 rows should be selected
    And the "current cell" reading of trellis plot viewer should be "M | Asian"
    When user clicks on the "cell M | Caucasian" area of trellis plot viewer holding Control
    Then 488 rows should be selected
    And the "selected cells" reading of trellis plot viewer should not contain "M | Caucasian"
    When user clicks on the "cell M | Asian" area of trellis plot viewer holding Shift
    And user clicks on the "cell F | Black" area of trellis plot viewer holding Shift
    Then 506 rows should be selected
    When user clicks on the "cell M | Black" area of trellis plot viewer holding Control+Shift
    And user clicks on the "cell F | Black" area of trellis plot viewer holding Control+Shift
    Then 488 rows should be selected
    And the "selected cells" reading of trellis plot viewer should not contain "F | Black"
    When user clears the row selection
    Then the "selected cells" reading of trellis plot viewer should be ""
    When user clicks on the "cell M | Asian" area of trellis plot viewer holding Control
    And user presses Escape in trellis plot viewer
    Then no rows should be selected
    When user sets "Row Source" property of trellis plot viewer to "All"
    And user clicks on the "cell M | Caucasian" area of trellis plot viewer
    And user adds a categorical filter on "SEX" keeping "M"
    Then 447 rows should pass the filter
    And the "cells" reading of trellis plot viewer should be 8
    When user clicks on the "cell F | Caucasian" area of trellis plot viewer holding Control
    Then 896 rows should be selected
    And all rows where "RACE" is "Caucasian" should be selected
    When user hovers over "SEX" filter card
    And user clicks on close of "SEX" filter card
    And user sets "Row Source" property of trellis plot viewer to "Filtered"
    And user clicks on the "cell M | Asian" area of trellis plot viewer
    Then 8 rows should be selected
    When user sets "Viewer Type" property of trellis plot viewer to "Bar chart"
    Then 8 rows should be selected
    When user sets properties of trellis plot viewer:
      | Viewer Type    | Scatter plot |
      | X Column Names | CONTROL      |
    Then trellis plot viewer should have a "cell false | Asian" area
    And 8 rows should be selected
    When user sets properties of trellis plot viewer:
      | X Column Names  | RACE     |
      | Y Column Names  | SEVERITY |
      | Pack Categories | false    |
    Then the "cells drawn" reading of trellis plot viewer should be 17
    When user clicks on the "cell Caucasian | Critical" area of trellis plot viewer
    And user clicks on the "cell Asian | Critical" area of trellis plot viewer holding Control
    Then 5 rows should be selected
    And the "current cell" reading of trellis plot viewer should be "Asian | Critical"
    When user clicks on the "cell Black | Critical" area of trellis plot viewer
    Then no rows should be selected
    When user sets properties of trellis plot viewer:
      | X Column Names  | SEX  |
      | Y Column Names  | RACE |
      | Pack Categories | true |
      | On Click        | None |
    Then all rows should pass the filter
    And no errors should have been logged

  Scenario: Under Filter the cells filter to their union composed with filter cards; every way out gives the rows back, a type change keeps them
    When user remembers the "cell signature M | Asian" reading of trellis plot viewer
    And user sets "On Click" property of trellis plot viewer to "Filter"
    Then the "cell signature M | Asian" reading of trellis plot viewer should be as remembered
    And "Row Source" property of trellis plot viewer should be "All"
    When user clicks on the "cell F | Caucasian" area of trellis plot viewer
    Then 480 rows should pass the filter
    And no rows where "RACE" is "Asian" should pass the filter
    When user picks "Bar chart" in the viewer selector of trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "F | Caucasian"
    And 480 rows should pass the filter
    When user presses Escape in trellis plot viewer
    Then all rows should pass the filter
    When user picks "Scatter plot" in the viewer selector of trellis plot viewer
    And user clicks on the "cell F | Caucasian" area of trellis plot viewer
    And user clicks on the "cell M | Caucasian" area of trellis plot viewer holding Control
    And user clicks on the "cell M | Asian" area of trellis plot viewer holding Control
    Then 904 rows should pass the filter
    When user adds a categorical filter on "DIS_POP" keeping "RA"
    Then 365 rows should pass the filter
    When user clicks on the "cell M | Caucasian" area of trellis plot viewer holding Control
    Then 272 rows should pass the filter
    When user presses Escape in trellis plot viewer
    Then 434 rows should pass the filter
    And the "selected cells" reading of trellis plot viewer should be ""
    When user clicks on the "cell M | Asian" area of trellis plot viewer
    And user sets "X Column Names" property of trellis plot viewer to "CONTROL"
    Then 434 rows should pass the filter
    And all rows where "DIS_POP" is "RA" should pass the filter
    When user sets "X Column Names" property of trellis plot viewer to "SEX"
    And user hovers over "DIS_POP" filter card
    And user clicks on close of "DIS_POP" filter card
    And user clicks on the "cell M | Asian" area of trellis plot viewer
    Then 8 rows should pass the filter
    When user clicks on the "cell M | Asian" area of trellis plot viewer
    Then all rows should pass the filter
    When user clicks on the "cell F | Caucasian" area of trellis plot viewer
    And user clicks on the "cell M | Asian" area of trellis plot viewer holding Control
    Then 488 rows should pass the filter
    When user picks "View > Reset Filter" from the top menu
    Then all rows should pass the filter
    And the "selected cells" reading of trellis plot viewer should be ""
    And the "current cell" reading of trellis plot viewer should be ""
    When user clicks on the "cell M | Caucasian" area of trellis plot viewer
    And user sets "On Click" property of trellis plot viewer to "Select"
    Then all rows should pass the filter
    And no rows should be selected
    When user sets "On Click" property of trellis plot viewer to "Filter"
    And user clicks on the "cell F | Caucasian" area of trellis plot viewer
    And user clicks on close icon of trellis plot viewer
    Then all rows should pass the filter
    When user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    Then no errors should have been logged

  Scenario: Row Source and On Click correct each other in the context panel, eight row sources feed their own rows, and the Filter formula narrows only the cells
    When user clicks on settings icon of trellis plot viewer
    And user selects "Filtered" in "Row Source" property in context panel
    And "Misc" category in context panel is expanded
    And user selects "Filter" in "On Click" property in context panel
    Then "Row Source" property of trellis plot viewer should be "All"
    When user selects "Filtered" in "Row Source" property in context panel
    Then "On Click" property of trellis plot viewer should be "None"
    When user sets "Pack Categories" property of trellis plot viewer to "false"
    And user adds a categorical filter on "SEX" keeping "F"
    And user selects rows where "RACE" is "Caucasian"
    And user sets "Row Source" property of trellis plot viewer to "All"
    Then trellis plot viewer should show 1000 rows
    And the "distinct cell signatures" reading of trellis plot viewer should be 8
    When user sets "Row Source" property of trellis plot viewer to "Filtered"
    Then trellis plot viewer should show 553 rows
    And the "blank cells" reading of trellis plot viewer should be 4
    When user sets "Row Source" property of trellis plot viewer to "Selected"
    Then trellis plot viewer should show 896 rows
    And the "blank cells" reading of trellis plot viewer should be 6
    When user sets "Row Source" property of trellis plot viewer to "FilteredSelected"
    Then trellis plot viewer should show 480 rows
    And the "blank cells" reading of trellis plot viewer should be 7
    When user sets "Row Source" property of trellis plot viewer to "SelectedOrCurrent"
    Then trellis plot viewer should show 896 rows
    When user sets "Row Source" property of trellis plot viewer to "CurrentRow"
    Then trellis plot viewer should show 1 rows
    When user sets "Row Source" property of trellis plot viewer to "MouseOverGroup"
    Then trellis plot viewer should show 0 rows
    When user sets "Row Source" property of trellis plot viewer to "MouseOverRow"
    Then trellis plot viewer should show 0 rows
    And the "blank cells" reading of trellis plot viewer should be 8
    When user sets properties of trellis plot viewer:
      | Row Source      | Filtered |
      | Pack Categories | true     |
    And user clears the row selection
    And user hovers over "SEX" filter card
    And user clicks on close of "SEX" filter card
    And user clicks on settings icon of trellis plot viewer
    And user types "${AGE} > 40" into "Filter" property in context panel
    And user presses Enter
    Then the "rows shown" reading of trellis plot viewer should be 635
    And all rows should pass the filter
    When user clears "Filter" property in context panel
    And user presses Enter
    Then the "rows shown" reading of trellis plot viewer should be 1000
    And no errors should have been logged
