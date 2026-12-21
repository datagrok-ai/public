@guide @help:visualize/viewers
Feature: Scatter plot: color by a gradient or by bins, size by a column, and pick the markers
  A guide: the answer to "how do I color a scatter plot by a gradient or by bins of a value, with
  my own colors, size its markers by a column, and choose the marker of each category?". A scatter
  plot takes its colors from the column set as its Color, so a gradient or bins are set up on the
  column: Color Coding in the column header's context menu, then Edit... to pick a scheme, make one
  with your own stop colors, or cut the values into ranges with a color each. Size takes a numeric
  column, bounded by Marker Min Size and Marker Max Size. Markers take a categorical column, and a
  right-click on a category in the legend picks its shape. Demo: demog-1000, WEIGHT by HEIGHT.

  Scenario: Color by a gradient: switch the scheme, then make one with your own colors
    Given user is logged in
    And simple mode is off
    And user opens demog-1000 dataset
    And user adds a scatter plot viewer with:
      | X     | WEIGHT |
      | Y     | HEIGHT |
      | Color | AGE    |
    Then scatter plot viewer should have a "color scale" area
    When user picks "Color Coding > Linear" from the context menu of the "header AGE" area of grid
    And user picks "Color Coding > Edit..." from the context menu of the "header AGE" area of grid
    Then "Color-coding: AGE" dialog should be visible
    When user clicks on Scheme input in "Color-coding: AGE" dialog
    # caption: Pick another scheme from the list
    And user clicks on second item
    Then "AGE" column should be color-coded linearly
    When user clicks on "Edit scheme..." action in "Color-coding: AGE" dialog
    Then "Edit color scheme" dialog should be visible
    When user clicks on "Stop 1 color" button in "Edit color scheme" dialog
    And user picks the color "#1F77B4" in the color picker dialog
    And user clicks on OK button in "18" dialog
    And user clicks on "Stop 3 color" button in "Edit color scheme" dialog
    And user picks the color "#9467BD" in the color picker dialog
    And user clicks on OK button in "89" dialog
    And user clicks on OK button in "Edit color scheme" dialog
    And user clicks on CLOSE button in "Color-coding: AGE" dialog
    Then the "view" area of scatter plot viewer should contain the color "#9467BD"

  Scenario: Color by bins: set the ranges and a color for each
    Given user is logged in
    And simple mode is off
    And user opens demog-1000 dataset
    And user adds a scatter plot viewer with:
      | X     | WEIGHT |
      | Y     | HEIGHT |
      | Color | AGE    |
    When user picks "Color Coding > Conditional" from the context menu of the "header AGE" area of grid
    And user picks "Color Coding > Edit..." from the context menu of the "header AGE" area of grid
    Then "Color-coding: AGE" dialog should be visible
    When user clicks on "Bin..." link in "Color-coding: AGE" dialog
    And user enters "3" into "Number of bins" input in "Edit" dialog
    And user clicks on OK button in "Edit" dialog
    And user enters "<30" into "Pattern 1" text input in "Color-coding: AGE" dialog
    And user enters "30-60" into "Pattern 2" text input in "Color-coding: AGE" dialog
    And user enters ">60" into "Pattern 3" text input in "Color-coding: AGE" dialog
    And user clicks on "Color 3" button in "Color-coding: AGE" dialog
    And user picks the color "#9467BD" in the color picker dialog
    And user clicks on OK button in "65.33 - 89" dialog
    And user clicks on CLOSE button in "Color-coding: AGE" dialog
    Then the legend of scatter plot viewer should list 3 items
    And the ">60" item in the legend of scatter plot viewer should be colored "#9467BD"

  Scenario: Size the markers by a column within a min and max size
    Given user is logged in
    And simple mode is off
    And user opens demog-1000 dataset
    And user adds a scatter plot viewer with:
      | X | WEIGHT |
      | Y | HEIGHT |
    When user picks "AGE" in the "size" column selector of scatter plot viewer
    And user hovers over scatter plot viewer
    And user clicks on settings icon of scatter plot viewer
    Given "Marker" category in context panel is expanded
    When user enters "3" into "Marker Min Size" property in context panel
    And user enters "20" into "Marker Max Size" property in context panel
    Then "Marker Max Size" property of scatter plot viewer should be "20"

  Scenario: Pick a markers column, then the shape of each category
    Given user is logged in
    And simple mode is off
    And user opens demog-1000 dataset
    And user adds a scatter plot viewer with:
      | X | WEIGHT |
      | Y | HEIGHT |
    When user hovers over scatter plot viewer
    And user clicks on settings icon of scatter plot viewer
    Given "Marker" category in context panel is expanded
    When user selects "SEX" in "Markers" property in context panel
    Then the legend of scatter plot viewer should list 2 items
    # caption: Right-click a category in the legend to pick its shape
    When user right-clicks on "F" legend item in legend of scatter plot viewer
    And user clicks on "star" marker shape
    Then the marker of "F" in "SEX" column should be "star"
    When user right-clicks on "M" legend item in legend of scatter plot viewer
    And user clicks on "triangle top" marker shape
    Then the marker of "M" in "SEX" column should be "triangle top"
