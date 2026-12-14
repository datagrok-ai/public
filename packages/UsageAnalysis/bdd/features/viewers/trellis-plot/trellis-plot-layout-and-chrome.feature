@journey @viewers @realizes:viewers.trellis-plot
Feature: Trellis plot layout, chrome and menus
  Fitting a trellis into a dashboard and reaching its commands: tiles, Auto Layout, the strips switched off and on, the
  title and description slots, the trellis menu from every part, To Script. One journey on demog-1000 with SEX by RACE;
  the tiles use DIS_POP with packing off, where UC (no row has both HEIGHT and WEIGHT) is the tile drawn blank.

  Background:
    Given user is logged in
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    Then the "cells" reading of trellis plot viewer should be 8

  Scenario: A one-column split lays out tiles Tiles Per Row wide, padded to a full row, and Tiles off gives one band
    When user sets properties of trellis plot viewer:
      | X Column Names  | DIS_POP |
      | Y Column Names  |         |
      | Pack Categories | false   |
    Then "Tiles Per Row" property of trellis plot viewer should be "4"
    And the cells of trellis plot viewer should be 4 wide and 2 tall
    And the "cells drawn" reading of trellis plot viewer should be 6
    And the "blank cells" reading of trellis plot viewer should be 1
    And the "distinct cell signatures" reading of trellis plot viewer should be 6
    And trellis plot viewer should have a "title UC" area
    When user sets "Tiles Per Row" property of trellis plot viewer to "1"
    Then the cells of trellis plot viewer should be 1 wide and 5 tall
    And trellis plot viewer should not have a "cell UC" area
    When user sets "Tiles Per Row" property of trellis plot viewer to "3"
    Then the cells of trellis plot viewer should be 3 wide and 2 tall
    And the "cells drawn" reading of trellis plot viewer should be 6
    When user sets "Tiles" property of trellis plot viewer to "false"
    Then the cells of trellis plot viewer should be 5 wide and 1 tall
    And the "blank cells" reading of trellis plot viewer should be 0
    When user sets properties of trellis plot viewer:
      | Tiles           | true |
      | Tiles Per Row   | 4    |
      | X Column Names  | SEX  |
      | Y Column Names  | RACE |
      | Pack Categories | true |
    Then the cells of trellis plot viewer should be 2 wide and 4 tall
    And no errors should have been logged

  Scenario: Auto Layout drops the control panel and each strip on its own threshold, keeps the labels, and clicks still land; the strips leave and come back without touching the type
    When user resizes trellis plot viewer to 900 by 280
    Then trellis plot viewer should not have a "control panel" area
    And "Show Control Panel" property of trellis plot viewer should be "true"
    When user resizes trellis plot viewer to 240 by 400
    Then trellis plot viewer should not have an "x selectors" area
    And trellis plot viewer should have a "y selectors" area
    When user resizes trellis plot viewer to 900 by 200
    Then the "x labels shown" reading of trellis plot viewer should be 2
    And the "y labels shown" reading of trellis plot viewer should be 4
    And trellis plot viewer should have an "x selectors" area
    And trellis plot viewer should not have a "y selectors" area
    When user clicks on the "cell M | Caucasian" area of trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "M | Caucasian"
    When user resizes trellis plot viewer to 400 by 180
    And user clicks on the "cell F | Other" area of trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "F | Other"
    And the "y labels shown" reading of trellis plot viewer should be 4
    When user sets "Auto Layout" property of trellis plot viewer to "false"
    And user resizes trellis plot viewer to 900 by 280
    Then trellis plot viewer should have a "control panel" area
    When user sets properties of trellis plot viewer:
      | Auto Layout        | true  |
      | Show X Selectors   | false |
      | Show Y Selectors   | false |
      | Show Control Panel | false |
    And user restores the size of trellis plot viewer
    Then trellis plot viewer should not have an "x selector 1" area
    And trellis plot viewer should not have a "y selectors" area
    And trellis plot viewer should not have a "control panel" area
    And the "inner viewer type" reading of trellis plot viewer should be "Scatter plot"
    When user sets properties of trellis plot viewer:
      | Show Y Selectors   | true |
      | Show Control Panel | true |
    And user resizes trellis plot viewer to 240 by 240
    Then trellis plot viewer should not have a "y selector 1" area
    When user restores the size of trellis plot viewer
    Then trellis plot viewer should have a "y selector 1" area
    And trellis plot viewer should have a "control panel" area
    And trellis plot viewer should not have an "x selector 1" area
    When user sets "Show X Selectors" property of trellis plot viewer to "true"
    Then trellis plot viewer should have an "x selector 1" area
    And the "x selectors" area of trellis plot viewer should lie below the "x labels" area
    And no errors should have been logged

  Scenario: The title and the description take each of the four slots
    When user sets properties of trellis plot viewer:
      | Show Title                  | true            |
      | Title                       | Demographics    |
      | Description                 | By race and sex |
      | Description Visibility Mode | Always          |
      | Description Position        | Top             |
    Then title of trellis plot viewer should have text "Demographics"
    And description of trellis plot viewer should have text "By race and sex"
    And the "description slot" reading of trellis plot viewer should be "top"
    When user sets "Description Position" property of trellis plot viewer to "Bottom"
    Then the "description slot" reading of trellis plot viewer should be "bottom"
    When user sets "Description Position" property of trellis plot viewer to "Left"
    Then the "description slot" reading of trellis plot viewer should be "left"
    When user sets "Description Position" property of trellis plot viewer to "Right"
    Then the "description slot" reading of trellis plot viewer should be "right"
    When user sets "Description Visibility Mode" property of trellis plot viewer to "Never"
    Then description of trellis plot viewer should be absent
    When user sets properties of trellis plot viewer:
      | Title                       |      |
      | Description                 |      |
      | Description Visibility Mode | Auto |
      | Description Position        | Top  |
    Then the "description slot" reading of trellis plot viewer should be ""
    And no errors should have been logged

  Scenario: The trellis menu opens from every part, painted labels and glyphs included, holds the inner viewer's group, sets On Click, and To Script prints the call
    When user right-clicks on the "cell body F | Caucasian" area of trellis plot viewer
    Then the open menu should list "Scatter plot > Lasso Tool"
    And the open menu should list "Scatter plot > Markers"
    And the open menu should list "Reset View"
    When user closes the context menu
    And user right-clicks on the "x label F" area of trellis plot viewer
    Then the open menu should list "Pick Up / Apply"
    And the open menu should list "Scatter plot > Selection"
    When user closes the context menu
    And user hovers over the "x label F" area of trellis plot viewer
    And user right-clicks on the "x plus" area of trellis plot viewer
    Then the open menu should list "Reset View"
    When user closes the context menu
    And user right-clicks on the "control panel" area of trellis plot viewer
    Then the open menu should list "Properties..."
    When user closes the context menu
    And user picks "On Click > Select" from the context menu of the "cell body F | Caucasian" area of trellis plot viewer
    Then "On Click" property of trellis plot viewer should be "Select"
    And the "cells inert" reading of trellis plot viewer should be "true"
    When user closes the context menu
    And user sets "On Click" property of trellis plot viewer to "None"
    Given the package autostarts have completed
    When user picks "To Script > To JavaScript" from the context menu of trellis plot viewer
    Then balloon should contain text "addViewer"
    And balloon should contain text "Trellis"
    When user clicks on balloon
    Then balloon should be absent
    And no errors should have been logged
