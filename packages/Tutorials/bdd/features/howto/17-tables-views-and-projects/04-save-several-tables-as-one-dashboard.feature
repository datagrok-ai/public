@guide @tutorial
Feature: How-to · Tables, views and projects
  A how-to of the Datagrok series (features/howto, filmed with `grok-bdd guide`: the @tutorial tag films it as a demo
  clip that outlines what each step presses). A dashboard (a project) holds several tables, each with its views.
  Off camera: Northwind products with a scatter plot, cloned by View > Layout > Clone View into "products copy"
  with a bar chart, and order-details with a histogram. On camera the ribbon's SAVE opens the Save project dialog,
  which lists both tables (each with its Data sync switch; a table's views are saved with it), the dashboard is
  saved as "Northwind sales" and the Share offer cancelled; the sidebar's Dashboards panel now shows it by name
  with its two tables, and its Close closes both tables and all three views (the platform then shows Browse by
  itself). Browse > Dashboards and a search find it, and a double click brings back both tables and the three
  views, products' two views listed under it in the Dashboards panel.

  The project, with its tables, views and picture, is deleted when the feature starts and ends.

  Scenario: Save several tables as one dashboard
    A dashboard can hold several tables, each with its views. Save them together and open them together again.

    Given user is logged in
    And simple mode is off
    And no project named "Northwind sales" is on the server
    And user opens northwind-products dataset
    And user adds a scatter plot viewer with:
      | xColumnName | UnitPrice    |
      | yColumnName | UnitsInStock |
    And user picks "View > Layout > Clone View" from the top menu
    And the "products copy" view should be current
    And user adds a bar chart viewer with:
      | splitColumnName | CategoryID |
    And user opens northwind-order-details dataset
    And user adds a histogram viewer with:
      | valueColumnName | Quantity |
    And the toolbox pane is hidden
    And the context panel is closed
    And the browse panel is closed
    # caption: Two tables are open. SAVE puts both in one dashboard
    When user clicks on Save ribbon item
    Then "Save project" dialog should be visible
    # caption: The dialog lists every open table. Their views go with them
    When user hovers over "products" text in "Save project" dialog
    Then "order-details" text in "Save project" dialog should be visible
    # caption: One name for the whole dashboard
    When user enters "Northwind sales" into Name text input in "Save project" dialog
    And user clicks on OK button in "Save project" dialog
    Then the "Save project" dialog should close
    And 1 project named "Northwind sales" should be on the server
    And "Share Northwind sales" dialog should be visible
    # caption: Not sharing it yet: only you can see it
    When user clicks on CANCEL button in "Share Northwind sales" dialog
    Then the "Share Northwind sales" dialog should close
    # caption: The Dashboards panel shows it by name, with both tables
    When user clicks on "Dashboards" tab
    Then "Northwind sales" tree node should be visible
    When user expands "Northwind sales" tree node
    Then "order-details" tree node should be visible
    When user hovers over "order-details" tree node
    # caption: Close it: both tables and all their views close
    When user picks "Close" from the context menu of "Northwind sales" tree node
    Then no table should be left in the workspace
    And browse panel should be visible
    # caption: Later, find it in Browse > Dashboards
    When user clicks on Dashboards tree node inside browse tree
    And user enters "Northwind sales" into gallery search
    Then "Northwind sales" gallery card should be visible
    # caption: Open it: both tables come back, with all their views
    When user double-clicks on "Northwind sales" gallery card and the project opens
    Then the open table views should be exactly "products, products, order-details"
    # caption: Look in the Dashboards panel again
    When user clicks on "Dashboards" tab
    And user expands "Northwind sales" tree node
    And user expands "products" tree node
    Then "products copy" tree node should be visible
    # caption: One dashboard, two tables, three views
    When user hovers over "order-details" tree node
    Then no errors should have been logged
