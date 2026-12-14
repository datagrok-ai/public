@journey @viewers @realizes:viewers.trellis-plot @realizes:viewers.scatter-plot
Feature: Trellis plot cells, full screen and legend
  Working inside the cells of a dashboard: boxes and labels in scatter cells, the full-screen cell, the legend that
  filters the cells but not the table, and a box plot keeping Show All Categories through legend clicks (GROK-20432).
  One journey on demog-1000 with SEX by RACE (scatter plots of HEIGHT by WEIGHT), labelled by USUBJID where claimed.

  Background:
    Given user is logged in
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    Then the "cells" reading of trellis plot viewer should be 8
    And "showLabelsFor" inner property of trellis plot viewer should be "FilteredSelected"

  Scenario: A box in a cell selects its rows only; a cell labels the selected rows it draws, at most 20, and keeps the selection a standalone plot clears
    When user drags a box over the "cell body F | Caucasian" area of trellis plot viewer holding Shift
    Then some rows should be selected
    And no rows where "SEX" is "M" should be selected
    And no rows where "RACE" is "Black" should be selected
    And no rows where "RACE" is "Asian" should be selected
    And no rows where "RACE" is "Other" should be selected
    When user sets "labelColumnNames" inner property of trellis plot viewer to "USUBJID"
    And user selects rows where "AGE" is between 20 and 25
    Then the "cell labels shown F | Black" reading of trellis plot viewer should be 1
    And the "cell labels shown F | Other" reading of trellis plot viewer should be 3
    And the "cell labels shown M | Black" reading of trellis plot viewer should be 0
    And the "cell labels shown F | Caucasian" reading of trellis plot viewer should be 20
    When user sets "showLabelsFor" inner property of trellis plot viewer to "All"
    Then the "cell labels shown F | Other" reading of trellis plot viewer should be 3
    When user selects no rows
    Then the "cell labels shown F | Other" reading of trellis plot viewer should be 0
    When user sets "showLabelsFor" inner property of trellis plot viewer to "FilteredSelected"
    And user selects rows where "SEX" is "F"
    Then the "cell labels shown F | Black" reading of trellis plot viewer should be 17
    And the "cell labels shown M | Caucasian" reading of trellis plot viewer should be 0
    When user sets "displayLabels" inner property of trellis plot viewer to "Always"
    Then the "cell labels shown F | Caucasian" reading of trellis plot viewer should be 20
    When user sets "displayLabels" inner property of trellis plot viewer to "Never"
    Then the "cell labels shown F | Black" reading of trellis plot viewer should be 0
    When user sets "displayLabels" inner property of trellis plot viewer to "Auto"
    And user listens for "d4-trellis-plot-inner-viewer-clicked" event on trellis plot viewer
    And user clicks on the "top left corner of cell body F | Caucasian" area of trellis plot viewer
    Then "d4-trellis-plot-inner-viewer-clicked" event should have fired on trellis plot viewer
    And only rows where "SEX" is "F" should be selected
    And the "cell labels shown F | Caucasian" reading of trellis plot viewer should be 20
    When user adds a scatter plot viewer
    And user clicks on the "empty space" area of scatter plot viewer
    Then no rows should be selected
    And the "cell labels shown F | Caucasian" reading of trellis plot viewer should be 0
    When user clicks on close icon of scatter plot viewer
    And user sets "labelColumnNames" inner property of trellis plot viewer to ""
    Then trellis plot viewer should not report a "cell labels shown F | Caucasian" reading
    And no errors should have been logged

  Scenario: The full-screen icon lives in the hovered cell and opens a live viewer of its rows: labelled with no cap, a click keeps the selection, a box selects, and the selection outlives it
    When user moves the pointer away from trellis plot viewer
    Then trellis plot viewer should not have a "full screen icon" area
    When user hovers over the "cell body M | Asian" area of trellis plot viewer
    Then trellis plot viewer should have a "full screen icon" area
    When user sets "labelColumnNames" inner property of trellis plot viewer to "USUBJID"
    And user selects rows where "SEX" is "F"
    And user sets "showLabelsFor" inner property of trellis plot viewer to "Selected"
    And user hovers over the "cell body F | Caucasian" area of trellis plot viewer
    And user clicks on the "full screen icon" area of trellis plot viewer
    Then "SEX: F, RACE: Caucasian" dialog should be visible
    And the canvases of "SEX: F, RACE: Caucasian" dialog should be painted in at least 2 colors
    And the "full screen rows" reading of trellis plot viewer should be 480
    And the "full screen labels shown" reading of trellis plot viewer should be 429
    When user listens for "d4-trellis-plot-inner-viewer-clicked" event on trellis plot viewer
    And user clicks on the "top left corner of full screen view" area of trellis plot viewer
    Then "d4-trellis-plot-inner-viewer-clicked" event should have fired on trellis plot viewer
    And only rows where "SEX" is "F" should be selected
    When user clears the row selection
    And user drags a box over the "full screen view" area of trellis plot viewer holding Shift
    Then some rows should be selected
    And no rows where "RACE" is "Asian" should be selected
    When user presses Escape
    Then "SEX: F, RACE: Caucasian" dialog should be absent
    And trellis plot viewer should not report a "full screen rows" reading
    And some rows should be selected
    And no rows where "SEX" is "M" should be selected
    When user selects no rows
    And user sets "showLabelsFor" inner property of trellis plot viewer to "FilteredSelected"
    And user sets "labelColumnNames" inner property of trellis plot viewer to ""
    And user sets properties of trellis plot viewer:
      | Allow Viewer Full Screen | false   |
      | X Column Names           | DIS_POP |
      | Y Column Names           |         |
    And user hovers over the "cell body Psoriasis" area of trellis plot viewer
    Then trellis plot viewer should not have a "full screen icon" area
    When user sets "Allow Viewer Full Screen" property of trellis plot viewer to "true"
    And user hovers over the "cell body Psoriasis" area of trellis plot viewer
    And user clicks on the "full screen icon" area of trellis plot viewer
    Then "DIS_POP: Psoriasis" dialog should be visible
    And the "full screen rows" reading of trellis plot viewer should be 204
    When user presses Escape
    And user sets properties of trellis plot viewer:
      | X Column Names | SEX  |
      | Y Column Names | RACE |
    Then "DIS_POP: Psoriasis" dialog should be absent
    And no errors should have been logged

  Scenario: The colour column gives the trellis a legend that takes every slot, shrinks the grid, and filters the cells but not the table
    Then legend of trellis plot viewer should be hidden
    When user sets "colorColumnName" inner property of trellis plot viewer to "SEX"
    And user sets "Legend Visibility" property of trellis plot viewer to "Always"
    Then the legend of trellis plot viewer should list 2 items
    When user sets "colorColumnName" inner property of trellis plot viewer to "RACE"
    Then the legend of trellis plot viewer should list 4 items
    And legend of trellis plot viewer should contain text "Caucasian"
    When user sets "Legend Position" property of trellis plot viewer to "Right"
    Then the legend of trellis plot viewer should be in the "right" slot
    When user sets "Legend Position" property of trellis plot viewer to "Top"
    Then the legend of trellis plot viewer should be in the "top" slot
    When user sets "Legend Position" property of trellis plot viewer to "Bottom"
    Then the legend of trellis plot viewer should be in the "bottom" slot
    When user sets "Legend Visibility" property of trellis plot viewer to "Never"
    Then legend of trellis plot viewer should be hidden
    When user sets properties of trellis plot viewer:
      | Legend Visibility | Always |
      | Legend Position   | Left   |
    Then the legend of trellis plot viewer should be in the "left" slot
    And the "view" area of trellis plot viewer should be narrower than before
    When user sets "colorColumnName" inner property of trellis plot viewer to "DIS_POP"
    And user clicks on "RA" item in the legend of trellis plot viewer
    Then the "rows shown" reading of trellis plot viewer should be 434
    And all rows should pass the filter
    And the "cells" reading of trellis plot viewer should be 8
    When user clicks on "Psoriasis" item in the legend of trellis plot viewer holding Control
    Then the "rows shown" reading of trellis plot viewer should be 638
    When user clicks on the cross of "Psoriasis" item in the legend of trellis plot viewer
    Then the "rows shown" reading of trellis plot viewer should be 434
    When user clicks on the cross of "RA" item in the legend of trellis plot viewer
    Then the "rows shown" reading of trellis plot viewer should be 1000
    When user sets properties of trellis plot viewer:
      | Legend Visibility | Auto |
      | Legend Position   | Auto |
    And user sets "colorColumnName" inner property of trellis plot viewer to ""
    Then legend of trellis plot viewer should be hidden
    And no errors should have been logged

  Scenario: A box plot inside keeps Show All Categories through the legend's label and cross clicks (GROK-20432)
    When user sets properties of trellis plot viewer:
      | Legend Visibility | Always   |
      | Viewer Type       | Box plot |
    And user sets "showAllCategories" inner property of trellis plot viewer to "true"
    Then the legend of trellis plot viewer should list 6 items
    When user clicks on "AS" item in the legend of trellis plot viewer
    And user clicks on "Indigestion" item in the legend of trellis plot viewer holding Control
    Then "AS" legend item in legend of trellis plot viewer should be selected
    And "Indigestion" legend item in legend of trellis plot viewer should be selected
    And "PsA" legend item in legend of trellis plot viewer should not be selected
    When user clicks on the cross of "AS" item in the legend of trellis plot viewer
    Then "AS" legend item in legend of trellis plot viewer should not be selected
    And "showAllCategories" inner property of trellis plot viewer should be "true"
    When user clicks on "PsA" item in the legend of trellis plot viewer
    Then "Indigestion" legend item in legend of trellis plot viewer should not be selected
    When user clicks on the cross of "PsA" item in the legend of trellis plot viewer
    Then "PsA" legend item in legend of trellis plot viewer should not be selected
    And the legend of trellis plot viewer should list 6 items
    And "showAllCategories" inner property of trellis plot viewer should be "true"
    And no errors should have been logged
    When user sets "showAllCategories" inner property of trellis plot viewer to "false"
    And user sets properties of trellis plot viewer:
      | Viewer Type       | Scatter plot |
      | Legend Visibility | Auto         |
    Then the "inner viewer type" reading of trellis plot viewer should be "Scatter plot"
