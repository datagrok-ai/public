@guide @tutorial
Feature: How-to · Tables, views and projects
  A how-to of the Datagrok series (features/howto, filmed with `grok-bdd guide`: the @tutorial tag films it as a demo
  clip that outlines what each step presses). The sidebar's Dashboards panel (simple_mode.dart, the local projects
  tree of browse_panel_tree.dart refreshLocalTree) lists what is open: the unsaved workspace as "New Dashboard", its
  tables, and under a table with more than one view, its views (project_meta.dart). Off camera: Northwind products
  with a scatter plot, cloned by View > Layout > Clone View into "products copy" with a bar chart added, and
  order-details opened after it and cloned too. On camera the panel opens from the sidebar, products is expanded to
  its two views, a click on "products copy" goes to that view; closing that view's tab leaves products open (another
  view still shows it, and its tab is clicked), the table node's Close closes order-details with both its views, and
  closing products' last view closes
  products too (close_guard.dart closesTable): nothing is left, and the platform shows Browse by itself (it docks
  over the Dashboards panel, as a tab beside it). Nothing is made on the server.

  Scenario: See and close your open tables and views
    The Dashboards panel lists your open tables and their views. Close a view, or close a whole table.

    Given user is logged in
    And simple mode is off
    And user opens northwind-products dataset
    And user adds a scatter plot viewer with:
      | xColumnName | UnitPrice    |
      | yColumnName | UnitsInStock |
    And user picks "View > Layout > Clone View" from the top menu
    And the "products copy" view should be current
    And user adds a bar chart viewer with:
      | splitColumnName | CategoryID |
    And user opens northwind-order-details dataset
    And user picks "View > Layout > Clone View" from the top menu
    And the "order-details copy" view should be current
    And the toolbox pane is hidden
    And the context panel is closed
    And the browse panel is closed
    # caption: Dashboards: your open tables, under New Dashboard until saved
    When user clicks on "Dashboards" tab
    Then "New Dashboard" tree node should be visible
    # caption: A table with several views lists each of them
    When user expands "products" tree node
    Then "products copy" tree node should be visible
    # caption: Click a view to go to it
    When user clicks on "products copy" tree node
    Then the "products copy" view should be current
    When user hovers over the "cell 3 of ProductName" area of grid
    When the video says "Close a view: its table stays open in its other view" at the bottom
    And user hovers over "products copy" view tab
    And user closes "products copy" view tab
    Then the open table views should be exactly "products, order-details, order-details"
    And "products copy" tree node should be absent
    When user clicks on the tab of the "products" view
    Then the "products" view should be current
    When the video says "Close a table: all its views close with it" at the bottom
    And user picks "Close" from the context menu of "order-details" tree node
    Then the open table views should be exactly "products"
    And "order-details" tree node should be absent
    When the video says "Close a table's last view, and the table closes too" at the bottom
    And user hovers over "products" view tab
    And user closes "products" view tab
    Then no table should be left in the workspace
    And "products" tree node should be absent
    And browse panel should be visible
    # the closed tab's tooltip stays on the page after the tab is gone
    Given the tooltip is hidden
    When the video says "Nothing is open now, so Datagrok shows Browse"
    And user hovers over Files tree node inside browse tree
    Then no errors should have been logged
