@journey @viewers @realizes:viewers.trellis-plot
Feature: Trellis plot axes, global scale, range sliders and zoom
  Putting every cell of a dashboard on one scale and zooming into it: the axes need Global Scale, whose every flip
  redraws every cell; Always / Never / Auto, Show Range Sliders and Reset View; each inner type's own strips, gone in a
  small viewer; the shared sliders re-bound every cell and Reset View puts them back exactly (GROK-17986), a double-click
  and Global Scale off end the zoom; the wheel zooms a cell only with Allow Zoom, never a bar or box cell (GROK-14587).
  The last scenario is a known failure: a filter moves the shared scale, so the zoom shifts (MISSING.md). One journey
  on demog-1000 with SEX by RACE and scatter plots inside; every scenario puts back what it changed.

  Background:
    Given user is logged in
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    Then the "cells" reading of trellis plot viewer should be 8
    And "Global Scale" property of trellis plot viewer should be "false"

  Scenario: The axes need Global Scale, whose every flip redraws every cell; Always, Never and Auto, Show Range Sliders and Reset View obey it
    When user sets properties of trellis plot viewer:
      | Show X Axes        | Always |
      | Show Y Axes        | Always |
      | Show Range Sliders | true   |
    Then trellis plot viewer should not have an "x axis" area
    And the "y axis sliders" reading of trellis plot viewer should be 0
    When user sets "Global Scale" property of trellis plot viewer to "true"
    Then the "cell signature F | Caucasian" reading of trellis plot viewer should differ from before
    And the "cell signature M | Asian" reading of trellis plot viewer should differ from before
    And trellis plot viewer should have an "x axis cell 1" area
    And trellis plot viewer should have a "y axis" area
    And the "x axis sliders" reading of trellis plot viewer should be 3
    And the "y axis sliders" reading of trellis plot viewer should be 5
    When user sets "Global Scale" property of trellis plot viewer to "false"
    Then the "cell signature F | Caucasian" reading of trellis plot viewer should differ from before
    And trellis plot viewer should not have an "x axis" area
    When user sets properties of trellis plot viewer:
      | Global Scale | true  |
      | Show X Axes  | Never |
      | Show Y Axes  | Never |
    Then trellis plot viewer should not have a "y axis" area
    And the "x axis sliders" reading of trellis plot viewer should be 0
    When user right-clicks on the "view" area of trellis plot viewer
    Then "Reset View" menu item in context menu should be visible
    And "Properties..." menu item in context menu should be visible
    When user closes the context menu
    And user sets properties of trellis plot viewer:
      | Show X Axes | Auto |
      | Show Y Axes | Auto |
    Then trellis plot viewer should have an "x axis" area
    And the "y axis sliders" reading of trellis plot viewer should be 5
    When user sets "Show Range Sliders" property of trellis plot viewer to "false"
    Then the "x axis sliders" reading of trellis plot viewer should be 0
    And trellis plot viewer should have an "x axis" area
    When user right-clicks on the "view" area of trellis plot viewer
    Then "Reset View" menu item in context menu should be visible
    When user closes the context menu
    And user sets properties of trellis plot viewer:
      | Show Range Sliders | true  |
      | Global Scale       | false |
    Then the "x axis sliders" reading of trellis plot viewer should be 0
    And no errors should have been logged

  Scenario: Each inner type asks for its own strips under Global Scale, and the strips go when the viewer is small
    When user sets "Global Scale" property of trellis plot viewer to "true"
    And user picks "Histogram" in the viewer selector of trellis plot viewer
    Then trellis plot viewer should have an "x axis" area
    And trellis plot viewer should not have a "y axis" area
    When user picks "Box plot" in the viewer selector of trellis plot viewer
    Then trellis plot viewer should have a "y axis" area
    And trellis plot viewer should not have an "x axis" area
    When user picks "Density plot" in the viewer selector of trellis plot viewer
    Then trellis plot viewer should have an "x axis" area
    And trellis plot viewer should have a "y axis" area
    When user resizes trellis plot viewer to 240 by 240
    Then trellis plot viewer should not have an "x axis" area
    When user restores the size of trellis plot viewer
    And user picks "Scatter plot" in the viewer selector of trellis plot viewer
    And user sets "Global Scale" property of trellis plot viewer to "false"
    Then trellis plot viewer should not have an "x axis" area
    And no errors should have been logged

  Scenario: The shared sliders re-bound every cell and Reset View puts them back exactly; a double-click on the slider and Global Scale off end the zoom
    When user sets properties of trellis plot viewer:
      | X Column Names | SEX, DIS_POP |
      | Global Scale   | true         |
    Then the cells of trellis plot viewer should be 5 wide and 4 tall
    When user hovers over the "cell body F, Indigestion | Caucasian" area of trellis plot viewer
    Then trellis plot viewer should have a "y range slider max handle" area
    And the "x range slider" area of trellis plot viewer should lie below the "cell body F, Indigestion | Caucasian" area
    When user remembers the "cell signature F, Indigestion | Caucasian" reading of trellis plot viewer
    And user remembers the "cell signature F, RA | Other" reading of trellis plot viewer
    And user drags the "y range slider max handle" area of trellis plot viewer by 40 pixels to the down
    Then the "cell signature F, Indigestion | Caucasian" reading of trellis plot viewer should not be as remembered
    And the "cell signature F, RA | Other" reading of trellis plot viewer should not be as remembered
    When user picks "Reset View" from the context menu of the "view" area of trellis plot viewer
    Then the "cell signature F, Indigestion | Caucasian" reading of trellis plot viewer should be as remembered
    And the "cell signature F, RA | Other" reading of trellis plot viewer should be as remembered
    When user hovers over the "cell body F, Indigestion | Caucasian" area of trellis plot viewer
    And user drags the "x range slider max handle" area of trellis plot viewer by 50 pixels to the left
    Then the "cell signature F, Indigestion | Caucasian" reading of trellis plot viewer should not be as remembered
    When user hovers over the "cell body F, Indigestion | Caucasian" area of trellis plot viewer
    And user double-clicks on the "x range slider" area of trellis plot viewer
    Then the "cell signature F, Indigestion | Caucasian" reading of trellis plot viewer should differ from before
    When user hovers over the "cell body F, Indigestion | Caucasian" area of trellis plot viewer
    And user drags the "x range slider max handle" area of trellis plot viewer by 50 pixels to the left
    And user sets "Global Scale" property of trellis plot viewer to "false"
    Then the "x axis sliders" reading of trellis plot viewer should be 0
    When user sets "X Column Names" property of trellis plot viewer to "SEX"
    Then no errors should have been logged

  Scenario: The wheel zooms a cell only once Allow Zoom says so, and never a bar chart or a box plot cell
    When user sets properties of trellis plot viewer:
      | X Column Names | SEX   |
      | Global Scale   | false |
    And user remembers the "cell signature F | Caucasian" reading of trellis plot viewer
    And user scrolls the mouse wheel down over the "cell body F | Caucasian" area of trellis plot viewer
    Then the "cell signature F | Caucasian" reading of trellis plot viewer should be as remembered
    When user sets "allowZoom" inner property of trellis plot viewer to "true"
    And user scrolls the mouse wheel down over the "cell body F | Caucasian" area of trellis plot viewer
    Then the "cell signature F | Caucasian" reading of trellis plot viewer should not be as remembered
    When user sets "allowZoom" inner property of trellis plot viewer to "false"
    And user remembers the "cell signature F | Caucasian" reading of trellis plot viewer
    And user scrolls the mouse wheel down over the "cell body F | Caucasian" area of trellis plot viewer
    Then the "cell signature F | Caucasian" reading of trellis plot viewer should be as remembered
    When user sets "Viewer Type" property of trellis plot viewer to "Bar chart"
    And user remembers the "cell signature F | Caucasian" reading of trellis plot viewer
    And user scrolls the mouse wheel down over the "cell body F | Caucasian" area of trellis plot viewer
    Then the "cell signature F | Caucasian" reading of trellis plot viewer should be the same as before
    And the "distinct cell signatures" reading of trellis plot viewer should be at least 2
    When user sets "Viewer Type" property of trellis plot viewer to "Box plot"
    And user remembers the "cell signature F | Caucasian" reading of trellis plot viewer
    And user scrolls the mouse wheel down over the "cell body F | Caucasian" area of trellis plot viewer
    Then the "cell signature F | Caucasian" reading of trellis plot viewer should be the same as before
    And the "distinct cell signatures" reading of trellis plot viewer should be at least 2
    When user sets "Viewer Type" property of trellis plot viewer to "Scatter plot"
    Then no errors should have been logged

  @known-failure:150
  Scenario: A zoom survives a filter (known failure: the shared scale moves after a re-sync, MISSING.md)
    When user sets properties of trellis plot viewer:
      | X Column Names | SEX, DIS_POP |
      | Global Scale   | true         |
    And user hovers over the "cell body F, Indigestion | Caucasian" area of trellis plot viewer
    And user drags the "x range slider max handle" area of trellis plot viewer by 50 pixels to the left
    And user remembers the place of the "x range slider max handle" area of trellis plot viewer
    And user adds a categorical filter on "SEVERITY" keeping "None, Low, Medium, High, Critical"
    And user hovers over the "cell body F, Indigestion | Caucasian" area of trellis plot viewer
    Then all rows should pass the filter
    And the "x range slider max handle" area of trellis plot viewer should be placed as remembered
