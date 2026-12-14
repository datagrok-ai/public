@journey @viewers @realizes:viewers.trellis-plot
Feature: Trellis plot persistence, undo, Pick Up / Apply, another table and export
  What a dashboard keeps of its trellises and what leaves the page: layouts (GROK-15494), projects (GROK-19902), undo,
  Pick Up / Apply, the picture, another table with the Multi Curve viewer. One journey whose scenarios each start on a
  fresh view; the layout and projects are removed now and at feature end; the Curves scenario comes last.

  Background:
    Given user is logged in
    And no project named "bdd-trellis-plot, bdd-trellis-selected, bdd-trellis-empty" is on the server

  Scenario: Two trellises keep their own settings through one layout
    Given user closes all views
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX, CONTROL |
      | Y Column Names | RACE         |
      | Viewer Type    | Pie chart    |
    And user adds a trellis plot viewer
    When user sets properties of second trellis plot viewer:
      | X Column Names | RACE      |
      | Y Column Names | SEX       |
      | Viewer Type    | Bar chart |
    And user saves the layout of the current table view to the server
    And user adds a scatter plot viewer
    And user loads the saved layout
    Then scatter plot viewer should be absent
    And the open tableview should have 2 trellis plot viewers
    And properties of first trellis plot viewer should be:
      | X Column Names | SEX, CONTROL |
      | Y Column Names | RACE         |
      | Viewer Type    | Pie chart    |
    And properties of second trellis plot viewer should be:
      | X Column Names | RACE      |
      | Y Column Names | SEX       |
      | Viewer Type    | Bar chart |
    And the "cells drawn" reading of second trellis plot viewer should be 8
    When user sets "Viewer Type" property of first trellis plot viewer to "Histogram"
    Then the "inner viewer type" reading of first trellis plot viewer should be "Histogram"
    And the "inner viewer type" reading of second trellis plot viewer should be "Bar chart"
    And no errors should have been logged

  Scenario: A project brings back the split, the inner type, the row source and the window the user scrolled to
    Given user closes all views
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX, DIS_POP |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
      | Row Source     | All          |
    When user drags the "x scroll handle" area of trellis plot viewer by 200 pixels to the right
    Then trellis plot viewer should have an "x label M" area
    When user saves the current view as project "bdd-trellis-plot"
    And user closes all views
    And user opens the "bdd-trellis-plot" project
    Then the open tableview should have 1 trellis plot viewer
    And properties of trellis plot viewer should be:
      | X Column Names | SEX, DIS_POP |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
      | Row Source     | All          |
    And the cells of trellis plot viewer should be 5 wide and 4 tall
    And trellis plot viewer should have an "x label M" area
    And trellis plot viewer should show 1000 rows
    And no errors should have been logged

  Scenario: A trellis on Row Source Selected comes back from a project alive, its selection not restored, and so does one saved with nothing selected
    Given user closes all views
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX, CONTROL |
      | Y Column Names | RACE         |
      | Viewer Type    | Pie chart    |
      | On Click       | Select       |
    When user clicks on the "cell F, false | Caucasian" area of trellis plot viewer
    And user sets "Row Source" property of trellis plot viewer to "Selected"
    Then 475 rows should be selected
    And trellis plot viewer should show 475 rows
    When user saves the current view as project "bdd-trellis-selected"
    And user closes all views
    And user opens the "bdd-trellis-selected" project
    Then properties of trellis plot viewer should be:
      | On Click   | Select   |
      | Row Source | Selected |
    And no rows should be selected
    And trellis plot viewer should show 0 rows
    When user saves the current view as project "bdd-trellis-empty"
    And user closes all views
    And user opens the "bdd-trellis-empty" project
    Then "Row Source" property of trellis plot viewer should be "Selected"
    And trellis plot viewer should show 0 rows
    When user selects all rows
    Then trellis plot viewer should show 1000 rows
    And the "cells" reading of trellis plot viewer should be 16
    When user clears the row selection
    And user sets "Row Source" property of trellis plot viewer to "All"
    Then trellis plot viewer should show 1000 rows
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Undo brings the closed trellis back and redo closes it again, twice in a row
    Given user closes all views
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    When user clicks on close icon of trellis plot viewer
    Then the open tableview should have 0 trellis plot viewers
    When user presses Control+Z
    Then the open tableview should have 1 trellis plot viewer
    And the "cells drawn" reading of trellis plot viewer should be 8
    When user presses Control+Shift+Z
    Then the open tableview should have 0 trellis plot viewers
    When user presses Control+Z
    Then the "cells drawn" reading of trellis plot viewer should be 8
    When user presses Control+Shift+Z
    Then the open tableview should have 0 trellis plot viewers
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Pick Up / Apply carries the Y split, the inner viewer, the legend and the title, and later changes stay apart
    Given user closes all views
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer
    And user adds a trellis plot viewer
    When user sets properties of first trellis plot viewer:
      | Y Column Names    | DIS_POP   |
      | Viewer Type       | Bar chart |
      | Legend Visibility | Always    |
      | Legend Position   | Left      |
      | Show Title        | true      |
      | Title             | First     |
    Then second trellis plot viewer should not have a "y label RA" area
    When user picks "Pick Up / Apply > Pick Up" from the viewer menu of first trellis plot viewer
    And user picks "Pick Up / Apply > Apply" from the viewer menu of second trellis plot viewer
    Then properties of second trellis plot viewer should be:
      | Y Column Names  | DIS_POP   |
      | Viewer Type     | Bar chart |
      | Legend Position | Left      |
    And second trellis plot viewer should have a "y label RA" area
    And title of second trellis plot viewer should have text "First"
    When user sets "Y Column Names" property of first trellis plot viewer to "RACE"
    Then the "y categories" reading of first trellis plot viewer should be 4
    And the "y categories" reading of second trellis plot viewer should be 6
    And no errors should have been logged

  Scenario: General > Save as PNG and Control+C give the trellis picture
    Given user closes all views
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    And user watches downloads
    When user picks "General > Save as PNG" from the context menu of the "cell body F | Caucasian" area of trellis plot viewer
    Then a file matching "trellis_plot\.png$" should have been downloaded
    When user clicks on the "cell M | Asian" area of trellis plot viewer
    And user presses Control+C in trellis plot viewer
    Then the clipboard should hold a PNG image of at least 20000 bytes

  Scenario: Set to another table in the context panel, the trellis works on it with the Multi Curve viewer inside, and set back it draws its grid
    Given the "Curves" package is installed
    And user closes all views
    And user opens curves dataset
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    When user clicks on settings icon of trellis plot viewer
    And user selects "curves" in "Table" property in context panel
    Then trellis plot viewer should be bound to table "curves"
    And the "table rows" reading of trellis plot viewer should be 30
    When user picks "Curves" in the viewer selector of trellis plot viewer
    Then the "inner viewer type" reading of trellis plot viewer should be "MultiCurveViewer"
    And the "cells drawn" reading of trellis plot viewer should be 1
    And the "blank cells" reading of trellis plot viewer should be 0
    When user selects "demog-1000" in "Table" property in context panel
    And user sets properties of trellis plot viewer:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    Then trellis plot viewer should be bound to table "demog-1000"
    And the "cells" reading of trellis plot viewer should be 8
    And the "rows shown" reading of trellis plot viewer should be 1000
    And no errors should have been logged
