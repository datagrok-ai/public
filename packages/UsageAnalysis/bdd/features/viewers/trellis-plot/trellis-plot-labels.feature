@journey @viewers @realizes:viewers.trellis-plot
Feature: Trellis plot category labels
  The labels the trellis paints, read while a dashboard is resized and re-split: boxes along the grid, levels sized and
  turned within 30% of the viewer, forced orientation, small viewers, stability, the label font, hover, tooltips, clicks
  and tile titles; on spgi-full wrapping, `(no value)` and molecule pictures. One journey on demog-1000 (SEX by RACE);
  spgi-full scenarios use a view of their own. Pixel-dependent readings are claimed as ranges and orientations.

  Background:
    Given user is logged in
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    Then the "cells" reading of trellis plot viewer should be 8

  Scenario: The labels are painted along the grid, one box per run of cells, and Show Labels takes them and their glyphs away
    Then the "x labels shown" reading of trellis plot viewer should be 2
    And the "y labels shown" reading of trellis plot viewer should be 4
    And the "x label F" area of trellis plot viewer should be painted
    And the "x labels" and "view" areas of trellis plot viewer should be the same width
    And the "x labels" area of trellis plot viewer should lie below the "view" area
    And the "y labels" area of trellis plot viewer should lie to the left of the "view" area
    When user sets "X Column Names" property of trellis plot viewer to "RACE, SEX"
    Then the "x labels shown" reading of trellis plot viewer should be 8
    And the "x label Asian" area of trellis plot viewer should be wider than the "x label M" area
    When user sets properties of trellis plot viewer:
      | Show X Labels | false |
      | Show Y Labels | false |
    Then the "x labels shown" reading of trellis plot viewer should be 0
    And the "y labels shown" reading of trellis plot viewer should be 0
    And trellis plot viewer should not have an "x labels" area
    And trellis plot viewer should not have an "x plus" area
    And trellis plot viewer should not have a "y minus" area
    When user sets properties of trellis plot viewer:
      | Show X Labels  | true |
      | Show Y Labels  | true |
      | X Column Names | SEX  |
    Then the "x labels shown" reading of trellis plot viewer should be 2
    And no errors should have been logged

  Scenario: Every level is sized for its own text within 30% of the viewer and turns its own way
    When user sets properties of trellis plot viewer:
      | X Column Names | SEX, DIS_POP |
      | Y Column Names | RACE         |
    And user resizes trellis plot viewer to 1200 by 800
    Then the "x label angles" reading of trellis plot viewer should be "0, 0"
    And the "y label angles" reading of trellis plot viewer should be "0"
    And the "x labels shortened" reading of trellis plot viewer should be 0
    And the "x labels size" reading of trellis plot viewer should be between 20 and 80
    And the "label layout" reading of trellis plot viewer should include the text '"lines":["Indigestion"]'
    When user resizes trellis plot viewer to 380 by 800
    Then the "x label angles" reading of trellis plot viewer should be "0, 0"
    And the "x labels shortened" reading of trellis plot viewer should be between 1 and 3
    When user resizes trellis plot viewer to 240 by 800
    Then the "x label angles" reading of trellis plot viewer should be "0, -90"
    And the "x label angle" reading of trellis plot viewer should be -90
    And the "x labels shortened" reading of trellis plot viewer should be 0
    And the "x labels share" reading of trellis plot viewer should be between 0.01 and 0.3
    When user sets properties of trellis plot viewer:
      | X Column Names | SEX           |
      | Y Column Names | RACE, DIS_POP |
    And user resizes trellis plot viewer to 900 by 600
    Then the "y label angles" reading of trellis plot viewer should be "0, 0"
    And the "y labels shortened" reading of trellis plot viewer should be 0
    And the "y label Asian" area of trellis plot viewer should be narrower than the "y label Indigestion" area
    When user resizes trellis plot viewer to 160 by 700
    Then the "y label angles" reading of trellis plot viewer should contain "-90"
    And the "y labels share" reading of trellis plot viewer should be between 0.01 and 0.3
    When user restores the size of trellis plot viewer
    And user sets "Y Column Names" property of trellis plot viewer to "RACE"
    Then no errors should have been logged

  Scenario: Horz and Vert force every level and the strips still fit the text; Auto decides again
    When user sets properties of trellis plot viewer:
      | X Column Names       | SEX, CONTROL |
      | X Labels Orientation | Vert         |
      | Y Labels Orientation | Horz         |
    Then the "x label angles" reading of trellis plot viewer should be "-90, -90"
    And the "y label angles" reading of trellis plot viewer should be "0"
    And the "y labels size" reading of trellis plot viewer should be at least 40
    And the "x labels shortened" reading of trellis plot viewer should be 0
    And the "y labels shortened" reading of trellis plot viewer should be 0
    When user sets properties of trellis plot viewer:
      | X Column Names       | SEX  |
      | X Labels Orientation | Horz |
      | Y Labels Orientation | Vert |
    Then the "x label angle" reading of trellis plot viewer should be 0
    And the "y label angle" reading of trellis plot viewer should be -90
    When user sets properties of trellis plot viewer:
      | X Labels Orientation | Auto |
      | Y Labels Orientation | Auto |
    Then the "y label angle" reading of trellis plot viewer should be 0
    And no errors should have been logged

  Scenario: Small viewers keep a line per level, a too narrow leaf turns instead of going, the label font is the one measured, and the layout is stable
    When user sets properties of trellis plot viewer:
      | X Column Names | RACE, SEX, CONTROL |
      | Y Column Names | SEVERITY, DIS_POP  |
    And user resizes trellis plot viewer to 400 by 180
    Then the "x labels shown" reading of trellis plot viewer should be at least 1
    And the "y labels shown" reading of trellis plot viewer should be at least 1
    And the "x labels share" reading of trellis plot viewer should be between 0.01 and 0.3
    When user resizes trellis plot viewer to 900 by 600
    And user remembers the "label layout" reading of trellis plot viewer
    And user resizes trellis plot viewer to 500 by 400
    And user resizes trellis plot viewer to 900 by 600
    Then the "label layout" reading of trellis plot viewer should be as remembered
    When user sets properties of trellis plot viewer:
      | X Column Names  | SEVERITY, RACE |
      | Y Column Names  | SEX            |
      | Pack Categories | false          |
    And user resizes trellis plot viewer to 300 by 400
    And user double-clicks on the "x scroll handle" area of trellis plot viewer
    Then the "columns" reading of trellis plot viewer should be 20
    And the "x label angles" reading of trellis plot viewer should be "0, -90"
    And trellis plot viewer should have an "x label Critical" area
    When user sets properties of trellis plot viewer:
      | X Column Names  | RACE |
      | Pack Categories | true |
    And user resizes trellis plot viewer to 400 by 400
    Then the "label layout" reading of trellis plot viewer should include the text '"lines":["Caucasian"],"angle":0'
    When user remembers the "x labels size" reading of trellis plot viewer
    And user sets "Category Label Font" property of trellis plot viewer to "normal normal 20px Roboto"
    Then the "x labels size" reading of trellis plot viewer should be higher than remembered
    And the "label layout" reading of trellis plot viewer should not include the text '"lines":["Caucasian"],"angle":0'
    When user sets "Category Label Font" property of trellis plot viewer to 'normal normal 13px "Roboto"'
    Then the "x labels size" reading of trellis plot viewer should be as remembered
    When user restores the size of trellis plot viewer
    And user sets properties of trellis plot viewer:
      | X Column Names | SEX  |
      | Y Column Names | RACE |
    Then no errors should have been logged

  Scenario: A label's hover outlines it and shows its row group; its click selects its rows with the modifiers and leaves the current cell and the keys alone
    When user clicks on the "cell F | Asian" area of trellis plot viewer
    And user hovers over the "y label Caucasian" area of trellis plot viewer
    Then the "y label Caucasian" area of trellis plot viewer should have repainted
    And exactly one tooltip should be shown
    And the tooltip should show "RACE" as "Caucasian"
    And tooltip should contain text "896 rows"
    And tooltip should be inside the window
    When user clicks on the "y label Asian" area of trellis plot viewer
    Then only rows where "RACE" is "Asian" should be selected
    And the "current cell" reading of trellis plot viewer should be "F | Asian"
    When user clicks on the "y label Black" area of trellis plot viewer holding Control
    Then only rows where "RACE" is one of "Asian, Black" should be selected
    When user clicks on the "y label Asian" area of trellis plot viewer holding Control+Shift
    Then only rows where "RACE" is "Black" should be selected
    When user clicks on the "y label Other" area of trellis plot viewer holding Shift
    Then only rows where "RACE" is one of "Black, Other" should be selected
    When user presses ArrowDown in trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "F | Black"
    When user sets "X Column Names" property of trellis plot viewer to "RACE, SEX"
    And user hovers over the "x label Black, F" area of trellis plot viewer
    Then the tooltip should show "SEX" as "F"
    When user clicks on the "x label Black, F" area of trellis plot viewer
    Then 18 rows should be selected
    And no rows where "SEX" is "M" should be selected
    When user moves the pointer away from trellis plot viewer
    Then tooltip should be hidden
    When user clears the row selection
    And user sets "X Column Names" property of trellis plot viewer to "SEX"
    Then no errors should have been logged

  Scenario: Tile titles follow the label rules: the font, the tooltip, and a click that makes the tile current under On Click
    When user sets properties of trellis plot viewer:
      | X Column Names | DIS_POP |
      | Y Column Names |         |
    Then trellis plot viewer should have a "title RA" area
    And the "x labels shown" reading of trellis plot viewer should be 0
    And the "label layout" reading of trellis plot viewer should include the text '"axis":"title"'
    When user hovers over the "title Indigestion" area of trellis plot viewer
    Then the tooltip should show "DIS_POP" as "Indigestion"
    When user clicks on the "title Indigestion" area of trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "Indigestion"
    And no rows should be selected
    When user sets "On Click" property of trellis plot viewer to "Select"
    And user clicks on the "title RA" area of trellis plot viewer
    Then only rows where "DIS_POP" is "RA" should be selected
    And the "current cell" reading of trellis plot viewer should be "RA"
    When user clears the row selection
    And user sets properties of trellis plot viewer:
      | On Click            | None                      |
      | Category Label Font | normal normal 20px Roboto |
    Then the "title RA" area of trellis plot viewer should be taller than before
    When user sets "Category Label Font" property of trellis plot viewer to 'normal normal 13px "Roboto"'
    And user sets properties of trellis plot viewer:
      | X Column Names | SEX  |
      | Y Column Names | RACE |
    Then no errors should have been logged

  Scenario: On spgi-full, long labels wrap between words and shorten at their end within the budget, and an empty category reads (no value)
    Given user opens spgi-full dataset
    And the semantic types of the current table are detected
    And user adds a trellis plot viewer with:
      | X Column Names | Scaffold Names, Primary Series Name, Species |
      | Y Column Names | Series                                       |
    When user resizes trellis plot viewer to 1500 by 700
    Then the "x labels share" reading of trellis plot viewer should be between 0.01 and 0.3
    And the "y labels share" reading of trellis plot viewer should be between 0.01 and 0.3
    And the "x labels shown" reading of trellis plot viewer should be at least 3
    And the "label layout" reading of trellis plot viewer should not include the text 'Aminopiperi"'
    And the "label layout" reading of trellis plot viewer should not include the text '...es"'
    When user restores the size of trellis plot viewer
    And user sets "X Column Names" property of trellis plot viewer to "Primary Series Name"
    Then the "label layout" reading of trellis plot viewer should include the text '"category":"(no value)"'
    When user hovers over the "y label (no value)" area of trellis plot viewer
    Then exactly one tooltip should be shown
    And tooltip should contain text "Series"
    When user clicks on the "y label (no value)" area of trellis plot viewer
    Then some rows should be selected
    And no errors should have been logged
    When user clears the row selection
    And user closes the current view
    And user switches to the "demog-1000" table view
    Then the "cells" reading of trellis plot viewer should be 8

  Scenario: On spgi-full, molecule categories are pictures at any level, sized for the picture, and molecule tiles get picture titles
    Given the "Chem" package is installed
    And user opens spgi-full dataset
    And the semantic types of the current table are detected
    And user adds a trellis plot viewer with:
      | X Column Names | Stereo Category     |
      | Y Column Names | Primary Series Name |
    When user resizes trellis plot viewer to 900 by 600
    And user remembers the "x labels size" reading of trellis plot viewer
    And user sets "X Column Names" property of trellis plot viewer to "Stereo Category, Core"
    Then the "x label pictures" reading of trellis plot viewer should be at least 1
    And the "x labels size" reading of trellis plot viewer should be higher than remembered
    And the "x labels share" reading of trellis plot viewer should be between 0.01 and 0.3
    When user sets properties of trellis plot viewer:
      | X Column Names | Core |
      | Y Column Names |      |
    Then the "label layout" reading of trellis plot viewer should include the text '"axis":"title","level":-1'
    And the "label layout" reading of trellis plot viewer should include the text '"image":true'
    And no errors should have been logged
    When user restores the size of trellis plot viewer
    And user closes the current view
    And user switches to the "demog-1000" table view
    Then the "cells" reading of trellis plot viewer should be 8
