@journey @viewers @realizes:viewers.trellis-plot
Feature: Trellis plot paging, scrolling and the keyboard
  Moving around a grid larger than the viewer: the window of up to seven categories, the scroll strip and its handle,
  the painted (+) / (-) glyphs, the wheel, Reset View and the cells painted past 250; the arrow keys walking, announcing,
  stopping at the ends, carrying On Click, passing the window edge, skipping packed categories and staying on tiles.
  One journey on demog-1000 with scatter plots inside; every scenario sets the split it needs and puts it back.

  Background:
    Given user is logged in
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    Then the cells of trellis plot viewer should be 2 wide and 4 tall

  Scenario: The window shows up to seven categories; the scroll strip comes with six categories or more; the painted glyphs show on hover, say what they do, page one category and report their ends
    Then trellis plot viewer should not have an "x scroll slider" area
    And the "x scroll handle share" reading of trellis plot viewer should be 1
    When user sets properties of trellis plot viewer:
      | X Column Names  | DIS_POP |
      | Pack Categories | false   |
    Then the cells of trellis plot viewer should be 6 wide and 4 tall
    And trellis plot viewer should have an "x scroll slider" area
    And the "x scroll handle share" reading of trellis plot viewer should be 1
    And the "x plus disabled" reading of trellis plot viewer should be "true"
    When user clicks on the "x minus" area of trellis plot viewer
    Then the cells of trellis plot viewer should be 5 wide and 4 tall
    And the "x plus disabled" reading of trellis plot viewer should be "false"
    And the "x scroll handle share" reading of trellis plot viewer should be between 0.83 and 0.84
    And the "x labels" area of trellis plot viewer should lie below the "x scroll handle" area
    When user drags the "x scroll handle" area of trellis plot viewer by 400 pixels to the right
    And user clicks on the "x plus" area of trellis plot viewer
    Then the cells of trellis plot viewer should be 6 wide and 4 tall
    When user sets properties of trellis plot viewer:
      | X Column Names | SEX           |
      | Y Column Names | DIS_POP, RACE |
    Then the "y categories" reading of trellis plot viewer should be 24
    And the cells of trellis plot viewer should be 2 wide and 5 tall
    And the "y scroll handle share" reading of trellis plot viewer should be between 0.2 and 0.21
    And the "y labels" area of trellis plot viewer should lie to the left of the "y scroll slider" area
    When user sets properties of trellis plot viewer:
      | X Column Names | SEX, DIS_POP |
      | Y Column Names | RACE         |
    Then trellis plot viewer should not have a "y scroll slider" area
    And the cells of trellis plot viewer should be 5 wide and 4 tall
    And the "x scroll handle share" reading of trellis plot viewer should be between 0.41 and 0.42
    And the "x plus" area of trellis plot viewer should lie to the left of the "x labels" area
    And the "y minus" area of trellis plot viewer should lie below the "y labels" area
    When user moves the pointer away from trellis plot viewer
    And user hovers over the "x label F" area of trellis plot viewer
    Then the "x plus" area of trellis plot viewer should have more ink than before
    When user hovers over the "x plus" area of trellis plot viewer
    Then tooltip should contain text "Show more categories"
    When user clicks on the "x plus" area of trellis plot viewer
    Then the cells of trellis plot viewer should be 6 wide and 4 tall
    When user clicks on the "x minus" area of trellis plot viewer
    And user clicks on the "x minus" area of trellis plot viewer
    And user clicks on the "x minus" area of trellis plot viewer
    And user clicks on the "x minus" area of trellis plot viewer
    And user clicks on the "x minus" area of trellis plot viewer
    And user clicks on the "x minus" area of trellis plot viewer
    Then the cells of trellis plot viewer should be 1 wide and 4 tall
    And the "x minus disabled" reading of trellis plot viewer should be "true"
    And the "y plus disabled" reading of trellis plot viewer should be "true"
    When user clicks on the "y plus" area of trellis plot viewer
    Then the cells of trellis plot viewer should be 1 wide and 4 tall
    When user double-clicks on the "x scroll handle" area of trellis plot viewer
    Then the cells of trellis plot viewer should be 12 wide and 4 tall
    And the "x plus disabled" reading of trellis plot viewer should be "true"
    When user clicks on the "x minus" area of trellis plot viewer
    Then the cells of trellis plot viewer should be 11 wide and 4 tall
    When user sets properties of trellis plot viewer:
      | X Column Names  | SEX  |
      | Pack Categories | true |
    Then no errors should have been logged

  Scenario: The handle pans, the wheel pages X over its slider and Y over the cells, Reset View brings the default window back, and more than 250 cells are painted instead of inner viewers
    When user sets properties of trellis plot viewer:
      | X Column Names | SEX, DIS_POP  |
      | Y Column Names | DIS_POP, RACE |
    Then the cells of trellis plot viewer should be 5 wide and 5 tall
    And trellis plot viewer should not have an "x label M" area
    And trellis plot viewer should not have a "y label PsA" area
    When user drags the "x scroll handle" area of trellis plot viewer by 200 pixels to the right
    Then trellis plot viewer should have an "x label M" area
    When user remembers the "label layout" reading of trellis plot viewer
    And user scrolls the mouse wheel up 3 times over the "x scroll slider" area of trellis plot viewer
    Then the "label layout" reading of trellis plot viewer should not be as remembered
    When user scrolls the mouse wheel down 3 times over the "view" area of trellis plot viewer
    Then trellis plot viewer should have a "y label PsA" area
    When user picks "Reset View" from the context menu of the "view" area of trellis plot viewer
    Then trellis plot viewer should not have a "y label PsA" area
    And trellis plot viewer should not have an "x label M" area
    When user sets "Pack Categories" property of trellis plot viewer to "false"
    And user double-clicks on the "x scroll handle" area of trellis plot viewer
    Then the cells of trellis plot viewer should be 12 wide and 5 tall
    When user double-clicks on the "y scroll handle" area of trellis plot viewer
    Then the "cells" reading of trellis plot viewer should be 288
    And the "cells painted" reading of trellis plot viewer should be "true"
    And the "error" reading of trellis plot viewer should be ""
    When user sets properties of trellis plot viewer:
      | X Column Names  | SEX  |
      | Y Column Names  | RACE |
      | Pack Categories | true |
    Then the "cells painted" reading of trellis plot viewer should be "false"
    And the "error" reading of trellis plot viewer should be ""
    And no errors should have been logged

  Scenario: The arrows walk the current cell around a square, announce every move, stop at the ends, ignore Shift, and carry the filter or the selection
    Given user listens for "d4-trellis-plot-current-cell-changed" event on trellis plot viewer
    When user clicks on the "cell F | Caucasian" area of trellis plot viewer
    And user presses ArrowRight in trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "M | Caucasian"
    When user presses ArrowDown in trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "M | Other"
    When user presses ArrowRight in trellis plot viewer
    And user presses ArrowDown in trellis plot viewer
    And user presses Shift+ArrowLeft in trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "M | Other"
    When user presses ArrowLeft in trellis plot viewer
    And user presses ArrowUp in trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "F | Caucasian"
    And "d4-trellis-plot-current-cell-changed" event should have fired on trellis plot viewer
    And no rows should be selected
    When user sets "On Click" property of trellis plot viewer to "Filter"
    And user clicks on the "cell F | Asian" area of trellis plot viewer
    And user presses ArrowDown in trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "F | Black"
    And 18 rows should pass the filter
    And no rows where "SEX" is "M" should pass the filter
    When user presses Escape in trellis plot viewer
    Then all rows should pass the filter
    And the "current cell" reading of trellis plot viewer should be ""
    When user sets "On Click" property of trellis plot viewer to "Select"
    And user clicks on the "cell M | Caucasian" area of trellis plot viewer
    And user presses ArrowLeft in trellis plot viewer
    Then 480 rows should be selected
    And no rows where "SEX" is "M" should be selected
    When user presses Escape in trellis plot viewer
    And user sets properties of trellis plot viewer:
      | On Click   | None     |
      | Row Source | Filtered |
    Then no rows should be selected
    And no errors should have been logged

  Scenario: The arrows walk past the window edge, keep working after a glyph click, and reach the on-screen neighbour of packed categories
    When user sets properties of trellis plot viewer:
      | X Column Names  | DIS_POP   |
      | Y Column Names  | RACE, SEX |
      | Pack Categories | false     |
    Then the cells of trellis plot viewer should be 6 wide and 5 tall
    When user clicks on the "cell 1,1" area of trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "AS | Asian, F"
    When user presses ArrowDown in trellis plot viewer
    And user presses ArrowDown in trellis plot viewer
    And user presses ArrowDown in trellis plot viewer
    And user presses ArrowDown in trellis plot viewer
    And user presses ArrowDown in trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "AS | Caucasian, M"
    When user presses ArrowDown in trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "AS | Other, F"
    When user clicks on the "x minus" area of trellis plot viewer
    And user presses ArrowUp in trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "AS | Caucasian, M"
    When user sets properties of trellis plot viewer:
      | X Column Names  | SEX     |
      | Y Column Names  | DIS_POP |
      | Pack Categories | true    |
    Then the "y categories packed" reading of trellis plot viewer should be 5
    When user clicks on the "cell F | RA" area of trellis plot viewer
    And user presses ArrowUp in trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "F | Psoriasis"
    When user sets properties of trellis plot viewer:
      | X Column Names | RACE, SEX |
      | Y Column Names | SEVERITY  |
    And user adds a categorical filter on "RACE" keeping "Caucasian"
    And user clicks on the "cell 1,1" area of trellis plot viewer
    And user presses ArrowRight in trellis plot viewer
    Then the cells of trellis plot viewer should be 2 wide and 5 tall
    And the "current cell" reading of trellis plot viewer should be "Caucasian, M | Critical"
    When user hovers over "RACE" filter card
    And user clicks on close of "RACE" filter card
    And user sets properties of trellis plot viewer:
      | X Column Names | SEX  |
      | Y Column Names | RACE |
    Then all rows should pass the filter
    And no errors should have been logged

  Scenario: In tiles the arrows stay on the tiles, a padding tile clears the selection, a Y-only split tiles too, and six tiles a row scroll with the wheel
    When user sets properties of trellis plot viewer:
      | X Column Names | SEVERITY |
      | Y Column Names |          |
      | On Click       | Select   |
    Then the cells of trellis plot viewer should be 4 wide and 2 tall
    When user clicks on the "cell None" area of trellis plot viewer
    And user presses ArrowRight in trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "None"
    And only rows where "SEVERITY" is "None" should be selected
    When user clicks on the "cell Critical" area of trellis plot viewer
    And user presses ArrowRight in trellis plot viewer
    Then the "current cell" reading of trellis plot viewer should be "High"
    And only rows where "SEVERITY" is "High" should be selected
    When user clicks on the "cell 4,2" area of trellis plot viewer
    Then no rows should be selected
    When user sets properties of trellis plot viewer:
      | X Column Names |          |
      | Y Column Names | SEVERITY |
      | On Click       | None     |
    Then the "cells drawn" reading of trellis plot viewer should be 5
    When user sets properties of trellis plot viewer:
      | X Column Names | DEMOG |
      | Y Column Names |       |
      | Tiles Per Row  | 6     |
    Then the "columns" reading of trellis plot viewer should be 6
    And trellis plot viewer should have a "cell 20 O F" area
    And trellis plot viewer should have a "cell 21 C F" area
    When user scrolls the mouse wheel down 3 times over the "view" area of trellis plot viewer
    Then trellis plot viewer should not have a "cell 18 C F" area
    When user sets properties of trellis plot viewer:
      | X Column Names | SEX  |
      | Y Column Names | RACE |
      | Tiles Per Row  | 4    |
    Then no errors should have been logged
