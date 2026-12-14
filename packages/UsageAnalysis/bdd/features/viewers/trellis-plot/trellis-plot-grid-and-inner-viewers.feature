@journey @viewers @realizes:viewers.trellis-plot
Feature: Trellis plot grid and inner viewers
  Building the grid of a dashboard: splits, the toolbox trellis and its selectors, renamed and removed split columns,
  packing; every inner type, its settings (public#2144), the control strip, the inner tab and category order; grid
  lines and Back Color; spgi-100 bar charts (public#3617, public#1547); colour by RACE; Use in Trellis. One journey on
  demog-1000: a scenario needing its own trellis closes the journey's and adds it back; removed columns are copies.

  Background:
    Given user is logged in
    And the package autostarts have completed
    And user opens demog-1000 dataset
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    Then the "cells" reading of trellis plot viewer should be 8

  Scenario: Nested splits multiply and name the cells; renamed and removed split columns; packing drops what the inner viewer cannot draw and follows the filter
    Then the "x categories" reading of trellis plot viewer should be 2
    And the "y categories shown" reading of trellis plot viewer should be 4
    And the "distinct cell signatures" reading of trellis plot viewer should be 8
    When user sets "X Column Names" property of trellis plot viewer to "SEX, CONTROL"
    Then the cells of trellis plot viewer should be 4 wide and 4 tall
    And trellis plot viewer should have a "cell F, true | Caucasian" area
    And the "x label F" area of trellis plot viewer should be wider than the "x label true" area
    When user sets properties of trellis plot viewer:
      | X Column Names  | SEX, DIS_POP |
      | Pack Categories | false        |
    Then the "x categories" reading of trellis plot viewer should be 12
    And the "cells drawn" reading of trellis plot viewer should be 18
    When user adds a calculated column "Ethnicity" with formula "${RACE}"
    And user sets properties of trellis plot viewer:
      | X Column Names  | SEX       |
      | Y Column Names  | Ethnicity |
      | Pack Categories | true      |
    And user renames "Ethnicity" column to "Origin"
    Then "Y Column Names" property of trellis plot viewer should be "Origin"
    And trellis plot viewer should have a "y label Asian" area
    When user removes "Origin" column
    Then "Y Column Names" property of trellis plot viewer should not be "Origin"
    And trellis plot viewer should report no error
    And no error or warning balloon should have been shown
    When user sets "Y Column Names" property of trellis plot viewer to "DIS_POP"
    Then the "y categories" reading of trellis plot viewer should be 6
    And the "y categories packed" reading of trellis plot viewer should be 5
    And trellis plot viewer should not have a "y label UC" area
    When user sets properties of trellis plot viewer:
      | X Column Names | RACE |
      | Y Column Names | SEX  |
    And user adds a categorical filter on "RACE" keeping "Caucasian"
    Then the "x categories packed" reading of trellis plot viewer should be 1
    And the cells of trellis plot viewer should be 1 wide and 2 tall
    And trellis plot viewer should show 896 rows
    When user sets "Pack Categories" property of trellis plot viewer to "false"
    Then the cells of trellis plot viewer should be 4 wide and 2 tall
    When user hovers over "RACE" filter card
    And user clicks on close of "RACE" filter card
    And user sets properties of trellis plot viewer:
      | X Column Names  | RACE, SEVERITY |
      | Pack Categories | true           |
    Then all rows should pass the filter
    And the "x categories packed" reading of trellis plot viewer should be 16
    And the "x scroll handle share" reading of trellis plot viewer should be 0.3125
    When user sets properties of trellis plot viewer:
      | X Column Names | SEX  |
      | Y Column Names | RACE |
    Then no errors should have been logged

  Scenario: The toolbox trellis picks its own splits, and the column selectors change and reset them
    When user clicks on close icon of trellis plot viewer
    And user adds a trellis plot viewer
    Then the "inner viewer type" reading of trellis plot viewer should be "Pie chart"
    And "X Column Names" property of trellis plot viewer should be "DIS_POP"
    And "Y Column Names" property of trellis plot viewer should be "SEVERITY"
    When user picks "SEX" in the column selector at the "x selector 1" area of trellis plot viewer
    Then "X Column Names" property of trellis plot viewer should be "SEX"
    When user sets "X Column Names" property of trellis plot viewer to "SEX, DIS_POP"
    And user clicks on the "x plus" area of trellis plot viewer
    Then the cells of trellis plot viewer should be 6 wide and 5 tall
    When user right-clicks on the "x selector 1" area of trellis plot viewer
    Then the open menu should list "Show X Selectors"
    When user picks "Reset X columns" from the open menu
    Then "X Column Names" property of trellis plot viewer should be ""
    And the "cells drawn" reading of trellis plot viewer should be 5
    When user clicks on close icon of trellis plot viewer
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    Then no errors should have been logged

  Scenario Outline: <type> picked in the viewer selector announces itself and draws a picture per cell
    Given user listens for "d4-trellis-plot-viewer-type-changed" event on trellis plot viewer
    When user picks "<type>" in the viewer selector of trellis plot viewer
    Then "d4-trellis-plot-viewer-type-changed" event should have fired on trellis plot viewer
    And the "inner viewer type" reading of trellis plot viewer should be "<type>"
    And the "cells drawn" reading of trellis plot viewer should be 8
    And the "distinct cell signatures" reading of trellis plot viewer should be at least <pictures>
    When user picks "Scatter plot" in the viewer selector of trellis plot viewer
    Then no errors should have been logged

    Examples:
      | type         | pictures |
      | Bar chart    | 8        |
      | Histogram    | 8        |
      | Line chart   | 8        |
      | Pie chart    | 2        |
      | Box plot     | 8        |
      | Density plot | 2        |
      | Summary      | 8        |
      | Sparklines   | 8        |
      | PC Plot      | 8        |
      | Heatmap      | 8        |

  Scenario Outline: The <type> inside takes its own <setting> and redraws every cell
    When user picks "<type>" in the viewer selector of trellis plot viewer
    And user remembers the "cell signature F | Caucasian" reading of trellis plot viewer
    And user sets "<setting>" inner property of trellis plot viewer to "<value>"
    Then "<setting>" inner property of trellis plot viewer should be "<value>"
    And the "cell signature F | Caucasian" reading of trellis plot viewer should not be as remembered
    And the "blank cells" reading of trellis plot viewer should be 0
    When user picks "Scatter plot" in the viewer selector of trellis plot viewer
    Then no errors should have been logged

    Examples:
      | type       | setting         | value     |
      | Summary    | visualization   | circles   |
      | Sparklines | sparklineType   | Bar Chart |
      | PC Plot    | colorColumnName | SEX       |
      | Heatmap    | columnNames     | AGE       |

  @realizes:public#2144
  Scenario: An inner type keeps its settings through another and back (public#2144), resolves in any case, an unknown one is reported, and a no-data excursion leaves no stale frame
    When user picks "Bar chart" in the viewer selector of trellis plot viewer
    And user remembers the "cell signature F | Caucasian" reading of trellis plot viewer
    And user sets "valueAggrType" inner property of trellis plot viewer to "avg"
    Then the "cell signature F | Caucasian" reading of trellis plot viewer should not be as remembered
    When user remembers the "cell signature F | Caucasian" reading of trellis plot viewer
    And user picks "Pie chart" in the viewer selector of trellis plot viewer
    And user picks "Bar chart" in the viewer selector of trellis plot viewer
    Then "valueAggrType" inner property of trellis plot viewer should be "avg"
    And the "cell signature F | Caucasian" reading of trellis plot viewer should be as remembered
    When user sets "Viewer Type" property of trellis plot viewer to "line chart"
    Then the "blank cells" reading of trellis plot viewer should be 0
    When user sets "Viewer Type" property of trellis plot viewer to "Klingon plot"
    Then the "error" reading of trellis plot viewer should include the text 'Inner viewer "Klingon plot" is not available'
    When user sets properties of trellis plot viewer:
      | Y Column Names |           |
      | Viewer Type    | Bar chart |
    Then the "y categories" reading of trellis plot viewer should be 1
    When user sets properties of trellis plot viewer:
      | Y Column Names | RACE      |
      | Viewer Type    | Pie chart |
    Then trellis plot viewer should report no error
    And the "cells drawn" reading of trellis plot viewer should be 8
    And the "blank cells" reading of trellis plot viewer should be 0
    And the "cell signature F | Caucasian" and "cell signature M | Asian" readings of trellis plot viewer should differ
    When user sets "Viewer Type" property of trellis plot viewer to "Scatter plot"
    Then no errors should have been logged

  Scenario: The control strip, the inner tab and the inner category order change every cell; the inner viewer cannot filter and re-picks a lost column
    When user remembers the "cell signature F | Caucasian" reading of trellis plot viewer
    And user picks "AGE" in the "x" column selector of trellis plot viewer
    Then "xColumnName" inner property of trellis plot viewer should be "AGE"
    And the "cell signature F | Caucasian" reading of trellis plot viewer should not be as remembered
    And the "cell signature M | Caucasian" reading of trellis plot viewer should differ from before
    When user clicks on settings icon of trellis plot viewer
    And user clicks on "Scatter plot" tab in context panel
    And "X Axis" category in context panel is expanded
    And user selects "HEIGHT" in "X" property in context panel
    Then "xColumnName" inner property of trellis plot viewer should be "HEIGHT"
    And the "cell signature F | Caucasian" reading of trellis plot viewer should be as remembered
    When user sets properties of trellis plot viewer:
      | Y Column Names |  |
    And user sets "xColumnName" inner property of trellis plot viewer to "RACE"
    And user adds a categorical filter on "RACE" keeping "Asian, Black, Caucasian, Other"
    And user remembers the "cell signature F" reading of trellis plot viewer
    And user remembers the "cell signature M" reading of trellis plot viewer
    And user clicks on button in "X Category Order" property in context panel
    Then "APPLY TO ALL VIEWERS" button in "Order categories: RACE" dialog should be absent
    When user selects "Row count" in "Order by" input in "Order categories: RACE" dialog
    Then the "cell signature F" reading of trellis plot viewer should not be as remembered
    And the "cell signature M" reading of trellis plot viewer should not be as remembered
    And the "categories of RACE" reading of filter panel should be "Asian, Black, Caucasian, Other"
    When user selects "Default" in "Order by" input in "Order categories: RACE" dialog
    And user clicks on "CLOSE" button in "Order categories: RACE" dialog
    Then the "cell signature F" reading of trellis plot viewer should be as remembered
    When user hovers over "RACE" filter card
    And user clicks on close of "RACE" filter card
    And user adds a calculated column "Weight copy" with formula "${WEIGHT}"
    And user sets "xColumnName" inner property of trellis plot viewer to "HEIGHT"
    And user sets "yColumnName" inner property of trellis plot viewer to "Weight copy"
    And user removes "Weight copy" column
    Then "xColumnName" inner property of trellis plot viewer should be "HEIGHT"
    And the "blank cells" reading of trellis plot viewer should be 0
    When user picks "Bar chart" in the viewer selector of trellis plot viewer
    And user sets "onClick" inner property of trellis plot viewer to "Filter"
    Then a warning balloon containing "cannot be set to Filter" should have been shown
    When user picks "Scatter plot" in the viewer selector of trellis plot viewer
    And user sets "yColumnName" inner property of trellis plot viewer to "WEIGHT"
    And user sets "Y Column Names" property of trellis plot viewer to "RACE"
    Then no errors should have been logged

  Scenario: Grid lines follow the mode and the inner type and are painted; empty cells hold no viewer, and Back Color reaches the strips and the empty cells, not the inner viewers
    Then "Show Gridlines" property of trellis plot viewer should be "always"
    And the "gridlines" reading of trellis plot viewer should be "true"
    When user sets "Show Gridlines" property of trellis plot viewer to "never"
    Then the "gridlines" reading of trellis plot viewer should be "false"
    And the "view" area of trellis plot viewer should have less ink than before
    When user sets "Show Gridlines" property of trellis plot viewer to "auto"
    Then the "gridlines" reading of trellis plot viewer should be "true"
    When user sets "Viewer Type" property of trellis plot viewer to "Bar chart"
    Then the "gridlines" reading of trellis plot viewer should be "false"
    When user sets properties of trellis plot viewer:
      | Viewer Type     | Scatter plot |
      | Show Gridlines  | always       |
      | X Column Names  | RACE         |
      | Y Column Names  | SEVERITY     |
      | Pack Categories | false        |
    Then the "cells" reading of trellis plot viewer should be 20
    And the "cells drawn" reading of trellis plot viewer should be 17
    When user sets "backColor" property of trellis plot viewer to "#FF00FF"
    Then the "x label Asian" area of trellis plot viewer should contain the color "#FF00FF"
    And the "cell body Asian | Critical" area of trellis plot viewer should contain the color "#FF00FF"
    And the "cell body Caucasian | None" area of trellis plot viewer should not contain the color "#FF00FF"
    When user sets properties of trellis plot viewer:
      | backColor       | #FFFFFF |
      | X Column Names  | SEX     |
      | Y Column Names  | RACE    |
      | Pack Categories | true    |
    Then the "x label F" area of trellis plot viewer should not contain the color "#FF00FF"
    And no errors should have been logged

  Scenario Outline: A <type> inside, colored by RACE, repaints its cells
    When user clicks on close icon of trellis plot viewer
    And user adds a trellis plot viewer with:
      | X Column Names | SEX    |
      | Y Column Names | RACE   |
      | Viewer Type    | <type> |
    And user remembers the "cell signature F | Caucasian" reading of trellis plot viewer
    And user remembers the "cell signature M | Asian" reading of trellis plot viewer
    And user sets "<color property>" inner property of trellis plot viewer to "RACE"
    Then the "cell signature F | Caucasian" reading of trellis plot viewer should not be as remembered
    And the "cell signature M | Asian" reading of trellis plot viewer should not be as remembered
    When user clicks on close icon of trellis plot viewer
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    Then no errors should have been logged

    Examples:
      | type      | color property        |
      | Pie chart | categoryColumnName    |
      | Box plot  | markerColorColumnName |

  @realizes:public#3617 @realizes:public#1547
  Scenario: On spgi-100, Include Nulls redraws the inner bar charts and comes back (public#3617), and inner bar charts draw complete on the first pass (public#1547)
    Given user opens spgi dataset
    And user adds a trellis plot viewer with:
      | Y Column Names | Stereo Category |
    When user picks "Bar chart" in the viewer selector of trellis plot viewer
    And user sets "splitColumnName" inner property of trellis plot viewer to "Series"
    Then the "cells drawn" reading of trellis plot viewer should be 15
    When user remembers the "cell signature Chemist 13 | R_ONE" reading of trellis plot viewer
    And user sets "includeNulls" inner property of trellis plot viewer to "false"
    Then the "cell signature Chemist 13 | R_ONE" reading of trellis plot viewer should not be as remembered
    When user sets "includeNulls" inner property of trellis plot viewer to "true"
    Then the "cell signature Chemist 13 | R_ONE" reading of trellis plot viewer should be as remembered
    When user clicks on close icon of trellis plot viewer
    And user adds a trellis plot viewer with:
      | X Column Names | Scaffold Names |
      | Y Column Names | Series         |
    And user picks "Bar chart" in the viewer selector of trellis plot viewer
    And user sets "valueColumnName" inner property of trellis plot viewer to "CAST Idea ID"
    And user sets "splitColumnName" inner property of trellis plot viewer to "Stereo Category"
    Then the "blank cells" reading of trellis plot viewer should be 0
    And the "distinct cell signatures" reading of trellis plot viewer should be 6
    When user remembers the "cell signature TRISUBSTITUTED | Triazoles" reading of trellis plot viewer
    And user sets "barSortOrder" inner property of trellis plot viewer to "desc"
    Then the "cell signature TRISUBSTITUTED | Triazoles" reading of trellis plot viewer should not be as remembered
    When user sets "barSortOrder" inner property of trellis plot viewer to "asc"
    Then the "cell signature TRISUBSTITUTED | Triazoles" reading of trellis plot viewer should be as remembered
    When user closes the current view
    And user switches to the "demog-1000" table view
    Then the "cells" reading of trellis plot viewer should be 8
    And no errors should have been logged

  Scenario Outline: A <viewer> used in a trellis becomes its inner viewer, its <caption> carried over
    When user clicks on close icon of trellis plot viewer
    And user adds a <viewer> viewer
    And user sets "<caption>" property of <viewer> viewer to "<value>"
    And user picks "General > Use in Trellis" from the context menu of the "<area>" area of <viewer> viewer
    Then the open tableview should have 1 <viewer> viewer
    And the "inner viewer type" reading of trellis plot viewer should be "<type>"
    And "<inner>" inner property of trellis plot viewer should be "<value>"
    And the "cells drawn" reading of trellis plot viewer should be <cells>
    When user clicks on close icon of trellis plot viewer
    And user clicks on close icon of <viewer> viewer
    And user adds a trellis plot viewer with:
      | X Column Names | SEX          |
      | Y Column Names | RACE         |
      | Viewer Type    | Scatter plot |
    Then no errors should have been logged

    Examples:
      | viewer       | type         | area        | caption | value   | inner           | cells |
      | scatter plot | Scatter plot | empty space | Y       | HEIGHT  | yColumnName     | 23    |
      | bar chart    | Bar chart    | view        | Value   | WEIGHT  | valueColumnName | 28    |
      | histogram    | Histogram    | view        | Value   | HEIGHT  | valueColumnName | 23    |
      | line chart   | Line chart   | plot        | X       | STARTED | xColumnName     | 28    |
      | box plot     | Box plot     | view        | Value   | WEIGHT  | valueColumnName | 28    |
