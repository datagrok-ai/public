@journey
Feature: The Models view, the platform's entry points that open it
  The Models view (the catalog at /models) from Browse > Platform > Predictive models and from Forge:forgeModels, its
  toolbar, and ML | Models opening Forge's Train view and Apply dialog. Translated from the manual scenarios 1.1, 1.2,
  1.4, 1.6, 2.9, 4.13 (steps 1-2) and 6.4 of core/docs/features/platform/predictive-modeling/forge/manual-checks.md.
  Only the Train view's training run of the feature's own table is saved, swept at the feature's start and end, so the
  feature runs in the parallel lane; it opens iris from the demo files because the top menu shows ML only over a table
  view. The catalog's mode and sort are the account's settings, which catalog.feature (serial) changes, so this
  feature claims neither the mode nor the order of the models.

  Not claimed here: 1.1's place of the node among the other Platform nodes and that Forge left Browse > Apps (the Apps
  group has no stable positive to pair the absence with); 1.4's visual parts (the toolbar on one line, the icon
  colours) and the catalog's mode, cards, sort and search (catalog.feature); 1.3's Methods grid, which the view no
  longer has (the methods are Forge:listMethods, the package's API tests); 1.4 step 2's tab cross (the view is closed
  through the API and claimed gone); 1.6 step 1's table, target and features inputs (the Train view is told apart from
  the old one by its form, and by the old one's model preview missing); 1.6 step 3 and 2.9 step 3 (models of the
  earlier tool are not named); 4.13 step 2's Predicted By tag (apply-iris.feature claims the Forge side), step 3 (the
  table pane, table-pane.feature); 6.4's MLFlow node; that ML has no Forge group (the package test UI "catalog menu
  item").

  Where the product moved on from the manual text: Forge is no app (no Browse > Apps > Forge, no /apps/Forge): the view
  is Models at /models, opened from Browse > Platform > Predictive models; ML | Models opens Forge's Train view and
  Apply dialog, and the catalog has no menu item: Forge:forgeModels focuses an open catalog rather than opening a second
  one (1.2's "a second instance"), so the feature claims that it makes the Models view current from a table view and
  that one Models view is open.

  Background:
    Given user is logged in
    And no Forge training runs of the table "forge-test-iris-{time}" are on the server
    And user opens the demo file "iris.csv" as "forge-test-iris-{time}"
    Then no balloon of any colour should have been shown
    And no errors should have been logged

  Scenario: The Models view opens from Browse > Platform > Predictive models and from Forge:forgeModels (1.1, 1.2, 6.4, 4.13)
    Then the top menu should list:
      | ML > Models > Train Model... |
      | ML > Models > Apply Model... |
    And the "ML > Models" top menu group should list exactly "Train Model..., Apply Model..."
    Given the browse panel is open
    When user expands "Platform" tree node inside browse tree
    And user clicks on "Predictive models" tree node inside browse tree
    Then the "Models" view should be current
    And model catalog should be visible
    And the page address should contain "/models"
    When user switches to the "forge-test-iris-{time}" table view
    And user calls "Forge:forgeModels" function
    Then the "Models" view should be current
    And there should be 1 open view named "Models"
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: The catalog's toolbar: Refresh, the view modes, the sort, the search and Applicable to; Engine appears nowhere (1.3, 1.4)
    Given user switches to the "Models" view
    Then "Refresh" icon in model catalog should be enabled
    And "Show as a list" icon in model catalog should be visible
    And "Show as cards" icon in model catalog should be visible
    And "Show as a table" icon in model catalog should be visible
    And "Sort" icon in model catalog should be visible
    And catalog search should be visible
    And the placeholder of catalog search should start with "Search models by name, target, method or #tag"
    And "Applicable to" input in model catalog should be visible
    And "Applicable to" input in model catalog should have value ""
    And model catalog should not contain text "Engine"
    When user hovers over "Refresh" icon in model catalog
    Then tooltip should contain text "Refresh"
    When user closes the current view
    Then model catalog should be absent
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: ML | Models opens Forge's Train view and Apply dialog, not the old tool's (1.6, 2.9)
    Given user switches to the "forge-test-iris-{time}" table view
    And user remembers the shown training
    When user picks "ML > Models > Train Model..." from the top menu
    Then the "Predictive model" view should be current
    And a new training's result should be shown
    And train form should be visible
    And model preview should be absent
    When user closes the current view
    And user switches to the "forge-test-iris-{time}" table view
    And user picks "ML > Models > Apply Model..." from the top menu
    Then there should be 1 visible "Apply predictive model" dialog
    And Inputs input in "Apply predictive model" dialog should be absent
    When user clicks on CANCEL button in "Apply predictive model" dialog
    Then the "Apply predictive model" dialog should close
    When user calls "Forge:forgeModels" function
    Then the "Models" view should be current
    And no error or warning balloon should have been shown
    And no errors should have been logged
