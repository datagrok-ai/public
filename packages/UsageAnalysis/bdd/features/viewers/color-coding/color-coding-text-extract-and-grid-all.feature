@journey @viewers @realizes:viewers.grid
Feature: A coloring applied to the text survives Extract
  On demog-1000. AGE gets a linear coloring from the header menu and Apply to = text in its editor,
  which sets the column's text flag (the renderer's text colour has no reading, see MISSING.md).
  Extract on the column copies it into a new table that keeps the coloring on the text
  (GROK-18365). Translated from that closed ticket; Apply to on its own is
  `color-coding-editor-linear.feature`; a layout bringing the text coloring back (GROK-13668) is what
  a layout stores, ApiTests `Grid: Color Coding`. Grid Color Coding > All colouring the boolean
  CONTROL column too (GROK-11394) is claimed with the rest of that ladder in
  `grid/grid-appearance.feature` (BDD round 13 Dec 2026). The scenario puts back what it changed.

  Background:
    Given user is logged in
    And user opens demog-1000 dataset
    Then "AGE" column should have no color coding

  Scenario: Extract keeps the coloring on the text
    When user picks "Color Coding > Linear" from the context menu of the "header AGE" area of grid
    And user picks "Color Coding > Edit..." from the context menu of the "header AGE" area of grid
    And user selects "text" in Apply to input in "Color-coding: AGE" dialog
    And user clicks on CLOSE button in "Color-coding: AGE" dialog
    Then "Color-coding: AGE" dialog should be hidden
    And the text of "AGE" column should be color-coded
    When user picks "Extract" from the context menu of the "header AGE" area of grid
    Then the open table views should be exactly "demog-1000, result"
    When user switches to the "result" table view
    Then the table should have the columns "AGE"
    And "AGE" column should be color-coded linearly
    And the text of "AGE" column should be color-coded
    When user closes the current view
    And user switches to the "demog-1000" table view
    Then the open table views should be exactly "demog-1000"
    When user picks "Color Coding > Edit..." from the context menu of the "header AGE" area of grid
    And user selects "background" in Apply to input in "Color-coding: AGE" dialog
    And user clicks on CLOSE button in "Color-coding: AGE" dialog
    And user picks "Color Coding > Off" from the context menu of the "header AGE" area of grid
    Then "AGE" column should have no color coding
    And no errors should have been logged
