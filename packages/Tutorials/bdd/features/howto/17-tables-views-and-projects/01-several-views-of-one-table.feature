@guide @tutorial
Feature: How-to · Tables, views and projects
  A how-to of the Datagrok series (features/howto, filmed with `grok-bdd guide`: the @tutorial tag films it as a demo
  clip that outlines what each step presses). One table, several views: demog opens in its table view with a scatter
  plot (added off camera). View > Layout > Clone View opens "demog copy", a second view of the same table with the
  same viewers (layout.dart cmdViewLayoutCloneView); a histogram added there stays in the copy, and the first view,
  clicked by its tab, still has only its grid and scatter plot. Then the view tab's context menu, Table > Add View
  (table_meta.dart), opens a third view of demog with just the grid, and the same menu's Rename... names it "Raw
  data" (the Rename view dialog). Nothing is made on the server.

  Scenario: Open several views of one table
    A table can have several views, each with its own charts: clone a view, or add a new one with only the grid.

    Given user is logged in
    And simple mode is off
    And user opens demog dataset
    And user adds a scatter plot viewer with:
      | xColumnName     | AGE    |
      | yColumnName     | WEIGHT |
      | colorColumnName | SEX    |
    And the toolbox pane is shown
    And the context panel is closed
    And the browse panel is closed
    # caption: A view shows a table: here its grid and a scatter plot
    When user hovers over "demog" view tab
    # caption: Clone View: a second view of the same table
    And user picks "View > Layout > Clone View" from the top menu
    Then the "demog copy" view should be current
    And scatter plot viewer should be visible
    # caption: Same viewers to start with. Change this view freely
    When user clicks on "histogram" icon in toolbox
    Then histogram viewer should be visible
    # caption: The first view keeps its own viewers
    When user clicks on the tab of the "demog" view
    Then the "demog" view should be current
    And scatter plot viewer should be visible
    And histogram viewer should be absent
    # caption: Add View: a new view of the table with only the grid
    When user picks "Table > Add View" from the context menu of the current view tab
    Then the open table views should be exactly "demog, demog, demog"
    And scatter plot viewer should be absent
    # caption: Give each view a name that says what it is for
    When user picks "View > Rename..." from the context menu of the current view tab
    Then "Rename view" dialog should be visible
    When user enters "Raw data" into "New name:" text input in "Rename view" dialog
    And user clicks on OK button in "Rename view" dialog
    Then the "Rename view" dialog should close
    And the "Raw data" view should be current
    When the video says "Three views, one demog table under them all" at the bottom
    And user hovers over "Raw data" view tab
    Then no errors should have been logged
