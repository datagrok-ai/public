@journey @serial
Feature: The Models view, and the platform's entry points that open it
  The Models view (Forge's catalog, at /models) from Browse > Platform > Predictive models and from Forge:forgeModels,
  its catalog's captions and toolbar, and ML | Models opening Forge's Train view and Apply dialog. Translated from the
  manual scenarios 1.2, 1.4, 1.6, 2.9, 4.13 (steps 1-2) and 6.4 of
  core/docs/features/platform/predictive-modeling/forge/manual-checks.md. The Background puts one model row without a
  model file on the server, since an empty catalog shows "No models yet." instead of its grid (such a row fits no
  table, so no Apply dialog of another feature presets it), and the Train view saves a training run of the feature's
  own table; both are swept at the feature's start and end. The feature is serial with the others that switch the
  catalog to table mode (catalog, apply-iris, train-iris): the mode is one setting of the account, which each puts back
  at its end and reads back from the server, and another page's switch in between would fail that read. It opens iris
  from the demo files because the top menu shows ML only over a table view. The catalog's captions are read as
  its grid draws them (table mode, which the account keeps: its settings are put back at feature end), and the word
  "Engine" is looked for in every drawn cell and header of that grid as well as in the view's own text.

  Not claimed here: 1.4's visual parts (the grid as wide as the view without a horizontal scroll bar, the header on one
  line, the icon colours), the Applicable to input's own icons, and "No models yet." (the feature saves one); 1.3's
  "Engine appears nowhere" beyond the view's text and the catalog's drawn cells and headers; 1.4 step 2's tab cross (the
  view is closed through the API and claimed gone); 1.6 step 1's table, target and features inputs (the Train view is
  told apart from the old one by its form, and by the old one's model preview missing); 1.6 step 3 and 2.9 step 3
  (models of the earlier tool are not named); 4.13 step 2's Predicted By tag (apply-iris.feature claims the Forge
  side), step 3 (the table pane, table-pane.feature); 6.4's MLFlow node; that ML has no Forge group (the package test
  UI "catalog menu item"). Gone from the product, so no longer claimed (MISSING.md): 1.1 (Forge is no app: no Browse >
  Apps > Forge), 1.3 and 1.4's Methods grid and its tooltips (the methods are the Train view's Method choices,
  train-iris.feature), and the catalog toolbar's Apply model, Delete model and Compare icons (the catalog's row menu,
  catalog.feature).

  Where the product moved on from the manual text: ML | Models opens Forge, and the catalog has no menu item; the
  feature opens it with Forge:forgeModels, which focuses an open catalog rather than opening a second one (1.2's "a
  second instance"), so the feature claims that it makes the Models view current from a table view and that one Models
  view is open.

  Background:
    Given user is logged in
    And the "Forge view" user settings are put back at feature end
    And no Forge models named "forge-test-app-hand-{time}" are on the server
    And no Forge training runs of the table "forge-test-iris-{time}" are on the server
    And user opens the demo file "iris.csv" as "forge-test-iris-{time}"
    And a Forge model row "forge-test-app-hand-{time}" without a model file is on the server
    Then no balloon of any colour should have been shown
    And no errors should have been logged

  Scenario: The Models view opens from Browse > Platform > Predictive models and from Forge:forgeModels (1.2, 6.4, 4.13)
    Then the top menu should list:
      | ML > Models > Train Model... |
      | ML > Models > Apply Model... |
    And the "ML > Models" top menu group should list exactly "Train Model..., Apply Model..."
    Given the browse panel is open
    When user expands "Platform" tree node inside browse tree
    And user clicks on "Predictive models" tree node inside browse tree
    Then the "Models" view should be current
    And forge app should be visible
    When user switches to the "forge-test-iris-{time}" table view
    And user calls "Forge:forgeModels" function
    Then the "Models" view should be current
    And there should be 1 open view named "Models"
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: The catalog shows its captions, its Refresh icon and Applicable to; Engine appears nowhere (1.3, 1.4)
    Given user switches to the "Models" view
    When user clicks on "Show as a table" icon in forge app
    Then grid viewer in forge app should show the columns "Name, Method, Task, Target, Data storage, Training rows, Tags, Created"
    And grid viewer in forge app should list the Forge model "forge-test-app-hand-{time}"
    And "Refresh" icon in forge app should be enabled
    And "Applicable to" input in forge app should be visible
    And "Applicable to" input in forge app should have value ""
    And forge app should not contain text "Engine"
    And no drawn cell or header of grid viewer in forge app should contain "Engine"
    When user hovers over "Refresh" icon in forge app
    Then tooltip should contain text "Refresh"
    When user closes the current view
    Then forge app should be absent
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
