@guide @tutorial
Feature: How-to · Viewers
  For the maintainer: a scatter plot set up from the plot itself, then from its properties, on cars (30
  rows, so the labels can be read). X and Y are picked in the selectors on the axes (horsepower against
  price), Color on the plot's right edge and Size at its top, which show under the pointer (city.mpg and
  curb.weight). The wheel zooms, and since the plot's Zoom and Filter is "filter by zoom" by default,
  the table keeps only the rows in view; a plain drag pans and a double-click on empty space brings
  everything back. The context menu's Tools > Show Regression Line draws the fit. The gear then opens
  the properties in the context panel, and one setting is changed in each of three sections: Marker (the
  marker type), Labels (the model names, picked in the column dialog) and X Axis (a histogram along the
  axis); Statistics was dropped (Pearson's r is too small to read on film). The plot is added off camera on wheel.base and
  length, so neither pick plots a column against itself; cars is opened off camera; nothing is made on
  the server.

  Scenario: Configure a scatter plot
    Pick the columns on the plot, zoom and pan, add a regression line, then change its settings from the gear icon.

    Given user is logged in
    And simple mode is off
    And user opens cars dataset
    And the toolbox pane is hidden
    And the context panel is closed
    And the browse panel is closed
    And user adds a scatter plot viewer with:
      | X | wheel.base |
      | Y | length     |
    And scatter plot viewer takes 65% of the space it shares with the grid
    # caption: One dot per row; pick X and Y on the axes
    When user picks "horsepower" in the "x" column selector of scatter plot viewer
    And user picks "price" in the "y" column selector of scatter plot viewer
    Then "X" property of scatter plot viewer should be "horsepower"
    And "Y" property of scatter plot viewer should be "price"
    # caption: Color: the selector on the right edge
    When user picks "city.mpg" in the "color" column selector of scatter plot viewer
    Then scatter plot viewer should have a "color scale" area
    # caption: Size: the selector at the top
    When user picks "curb.weight" in the "size" column selector of scatter plot viewer
    Then "Size" property of scatter plot viewer should be "curb.weight"
    # caption: The wheel zooms; the table keeps just the rows in view
    When user scrolls the mouse wheel up over the "view" area of scatter plot viewer
    Then fewer than 30 rows should pass the filter
    # caption: Drag to move; double-click empty space to see all
    When user drags across the "view" area of scatter plot viewer
    And user double-clicks on empty plot space of scatter plot viewer
    Then 30 rows should pass the filter
    # caption: Right-click for more, like a regression line
    When user picks "Tools > Show Regression Line" from the context menu of the "view" area of scatter plot viewer
    And user closes the context menu
    Then scatter plot viewer should have a "regression line" area
    # caption: The gear opens every setting, grouped in sections
    When user hovers over empty plot space of scatter plot viewer
    And user clicks on settings icon of scatter plot viewer
    Then the context panel should show "Scatter plot"
    # caption: Marker: the shape of the dots
    When user expands "Marker" category in context panel
    And user selects "square" in "Marker Type" property in context panel
    Then "Marker Type" property of scatter plot viewer should be "square"
    # caption: Labels: write a column's value next to each dot
    When user expands "Labels" category in context panel
    And user clicks on "..." button in "Label Columns" property in context panel
    Then "Select columns..." dialog should be visible
    When user toggles the "model" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then "Label Columns" property of scatter plot viewer should contain "model"
    And the "labels shown" reading of scatter plot viewer should be at least 10
    # caption: X Axis: a histogram along the axis
    When user expands "X Axis" category in context panel
    And user checks "Show X Histogram" property in context panel
    Then scatter plot viewer should have an "x histogram" area
    And no errors should have been logged
