@journey @serial
Feature: The model catalog: its cards, search, sort and modes, a model's panes and menu, comparing, sharing, evaluating and deleting
  The Models view (opened with Forge:forgeModels) with three iris and quality models the Background trains and saves
  through Forge:trainModel (XGBoost; the iris classifier tagged "demo", a second iris classifier keeping a reference
  to iris.csv, the quality regressor saved last, so it is the newest), and a model row made by hand without a model
  file. Translated from the manual scenarios 2.6, 3.7 (step 3), 4.0 (step 3), 4.1, 4.2 (steps 1-2), 4.3, 4.4 (steps
  1-2), 4.5, 4.6, 4.7 (steps 2-3), 4.8, 4.9, 4.11, 4.12 (steps 1-3) and 5.15 of
  core/docs/features/platform/predictive-modeling/forge/manual-checks.md, and the catalog of stage U1 (cards, list and
  table modes, the sort menu, the search by text and #tag, the counter, the mode and sort remembered, the model's
  menu). A reload of the catalog is claimed by the load it shows (data-forge-catalog-load on the models pane of every
  open Models view, a hidden one too): a delete or an edit is followed by a later load before the cards are read. The
  stand holds other models: every claim on the cards names this feature's models by their run suffix, and a counter
  claim follows a search that leaves only them. The view keeps its mode and sort in the account's settings: the
  Background starts it from the defaults, and the feature end puts the account's own back. The context panel is
  rebuilt only when another model is clicked, so a scenario that needs a model's panel built anew reopens the model
  (another card shown first). The Performance pane is claimed against the model row's stored metrics, and Last run
  against the newest application's time; an application's or an evaluation's end is its task bar entry gone, and each
  scenario counts the entries it caused.

  Not claimed here: 4.1's title (the star and the context actions; the package's UI: Catalog tests), Created and
  Updated, and the Data source of the Reference model; 4.2's Domains card (manual) and the tooltip's date; 4.3's other
  header and cell tooltips and the seed's copy icon; 4.4's When (the time) beyond Last run; 4.5's comparison card
  fields and the Compare models view's columns and values (the package's catalog tests: compare-models); 4.6's Domains
  row menu (manual); 4.7 step 1 (train-iris.feature), step 3's Description input, step 4 (the Domains view, manual) and
  the browser's autofill (headless never shows it); 4.8's file size and the Domains row menu (manual; the model file's
  content is the package's storage tests); 4.9 step 2 (the Domains view, manual), a second open catalog (Forge:forgeModels
  focuses the open one) and what a delete leaves on the server beyond the model row (its file, applications and run:
  the package's storage tests); 4.11's exact list of Applicable to (the platform's table input lists every open table
  twice); 4.12 step 1's All users row, step 4 (the second user on the release build, manual) and the dialog's group
  "All users" (the feature shares with the second account DATAGROK_SHARING_LOGIN and takes the grant back); 5.15's tab
  icon, the Insights & Tips text, the evaluation's metric values, that it records no application and adds no column
  (the package's apply tests: evaluateModel), step 2's "the Target list offers the text columns only" and the divider
  drag; 2.6's Refresh tooltip (app-and-menus.feature); the empty catalog's "Train a model..." (it shows only on a stand
  without any model, and the feature cannot delete the stand's other models). The reason the disabled OK of Edit model
  gives on hover (4.7 step 3): the platform shows no tooltip of a disabled button inside a dialog (MISSING.md); OK is
  claimed disabled.

  Where the product moved on from the manual text: the view is Models, not the Forge app, and shows cards by default;
  its toolbar keeps only Refresh: Apply..., Delete model and Compare are in a model's menu (right-click on its card),
  which also has Share...; a selection is made with Ctrl+click on the cards. 4.4's "click the catalog row again" is not
  needed: the shown model's Details and Activity show the application by themselves. 4.6 opens a second iris copy, so
  the iris model fits two tables: the demo opener names the copy after the platform has listed it, and an open view's
  Applicable to keeps a table under the name it was listed with, so the view is closed and opened again; with
  Applicable to empty, Apply... opens on the first open table the model fits (no table is current while the catalog
  is in front). The sort is put back to Created, newest first while the table mode is shown, since a sort picked in
  the cards after a visit to the table mode is lost at the next reload (MISSING.md).

  Background:
    Given user is logged in
    And the Models view starts with cards sorted by Created, newest first
    And no Forge models named "forge-test-cat-iris-{time}, forge-test-cat-ref-{time}, forge-test-cat-quality-{time}, forge-test-cat-hand-{time}, forge-test-cat-edited-{time}" are on the server
    And no Forge training runs of the tables "forge-test-iris-{time}, forge-test-wine-{time}" are on the server
    And user opens the demo file "iris.csv" as "forge-test-iris-{time}"
    And a Forge model "forge-test-cat-ref-{time}" is trained on the current table through the API with:
      | target  | Species   |
      | method  | XGBoost   |
      | storage | reference |
    And a Forge model "forge-test-cat-iris-{time}" is trained on the current table through the API with:
      | target | Species |
      | method | XGBoost |
      | tags   | demo    |
    And user opens the demo file "winequality.csv" as "forge-test-wine-{time}"
    And a Forge model "forge-test-cat-quality-{time}" is trained on the current table through the API with:
      | target | quality |
      | method | XGBoost |
    When user calls "Forge:forgeModels" function
    Then the "Models" view should be current
    And the gallery should be in card mode
    And the catalog should show exactly "forge-test-cat-quality-{time}, forge-test-cat-iris-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    Given the context panel is open
    Then no balloon of any colour should have been shown
    And no errors should have been logged

  Scenario: A clicked card shows the model's Details (4.0, 4.1)
    When user clicks on "forge-test-cat-iris-{time}" catalog card
    Then the context panel should show the Forge model "forge-test-cat-iris-{time}"
    And the catalog should mark exactly "forge-test-cat-iris-{time}" among the models ending in "-{time}"
    And "Details" pane in context panel should be expanded
    And "Performance" pane in context panel should be visible
    And "Activity" pane in context panel should be visible
    And "Sharing" pane in context panel should be visible
    And "History" pane in context panel should be visible
    And the context panel should not contain text "Chats"
    And value of "Author" detail in context panel should contain text "admin"
    And value of "Table" detail in context panel should have the text "forge-test-iris-{time} (150 rows)"
    And value of "Data storage" detail in context panel should have the text "None"
    And value of "Last run" detail in context panel should have the text "Never"
    And value of "Applications" detail in context panel should have the text "0"
    And value of "Features" detail in context panel should have the text "Sepal.Length, Sepal.Width, Petal.Length, Petal.Width"
    And value of "Target" detail in context panel should have the text "Species"
    And value of "Method" detail in context panel should have the text "XGBoost"
    And value of "Task" detail in context panel should have the text "classification"
    And value of "Applicable to" detail in context panel should have the text "forge-test-iris-{time}"
    And there should be 1 visible tag chips in "Details" pane in context panel
    When user switches to the "forge-test-iris-{time}" table view
    And user closes the current view
    And user switches to the "Models" view
    And user clicks on "forge-test-cat-quality-{time}" catalog card
    Then the context panel should show the Forge model "forge-test-cat-quality-{time}"
    And the catalog should mark exactly "forge-test-cat-quality-{time}" among the models ending in "-{time}"
    And value of "Table" detail in context panel should have the text "forge-test-wine-{time} (6497 rows)"
    And value of "Task" detail in context panel should have the text "regression"
    And value of "Applicable to" detail in context panel should have the text "forge-test-wine-{time}"
    When user clicks on "forge-test-cat-iris-{time}" catalog card
    Then the context panel should show the Forge model "forge-test-cat-iris-{time}"
    And value of "Method" detail in context panel should have the text "XGBoost"
    And "Details" pane in context panel should not contain text "Applicable to"
    Given user opens the demo file "iris.csv" as "forge-test-iris-{time}"
    And user switches to the "Models" view
    Then no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: The cards say what a model predicts, a tooltip says it whole; the search, the sort and the modes, remembered (4.2)
    Then "forge-test-cat-iris-{time}" catalog card should contain text "Predict Species"
    And "forge-test-cat-iris-{time}" catalog card should contain text "by Sepal.Length, Sepal.Width, Petal.Length, Petal.Width"
    And "forge-test-cat-iris-{time}" catalog card should contain text "using XGBoost"
    And "forge-test-cat-iris-{time}" catalog card should contain text "Created on "
    When user slides the pointer onto "forge-test-cat-iris-{time}" catalog card
    Then tooltip should contain text "forge-test-cat-iris-{time}"
    And tooltip should contain text "Predicts Species with XGBoost from Sepal.Length, Sepal.Width, Petal.Length"
    And tooltip should contain text "by admin"
    When user slides the pointer onto "forge-test-cat-quality-{time}" catalog card
    Then tooltip should contain text "Predicts quality with XGBoost from fixed.acidity, volatile.acidity, citric.acid"
    When user enters "#demo forge-test-cat" into catalog search
    Then the catalog should show exactly "forge-test-cat-iris-{time}" among the models ending in "-{time}"
    And the catalog counter should show 1 of the catalog's models
    When user enters "forge-test-cat-r" into catalog search
    Then the catalog should show exactly "forge-test-cat-ref-{time}" among the models ending in "-{time}"
    And the catalog counter should show 1 of the catalog's models
    When user enters "{time}" into catalog search
    Then the catalog should show exactly "forge-test-cat-quality-{time}, forge-test-cat-iris-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    And the catalog counter should show 3 of the catalog's models
    When user clicks on "Sort" icon in model catalog
    Then the open menu should list exactly "Created, Name, Method, Target, Task, Training rows, Ascending, Descending"
    When user picks "Name" from the open menu
    Then the catalog should show exactly "forge-test-cat-ref-{time}, forge-test-cat-quality-{time}, forge-test-cat-iris-{time}" among the models ending in "-{time}"
    When user clicks on "Sort" icon in model catalog
    And user picks "Ascending" from the open menu
    Then the catalog should show exactly "forge-test-cat-iris-{time}, forge-test-cat-quality-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    When user clicks on "Show as a list" icon in model catalog
    Then the gallery should be in brief mode
    And "Show as a list" icon in model catalog should be selected
    And "forge-test-cat-iris-{time}" catalog line should be visible
    And the catalog should show exactly "forge-test-cat-iris-{time}, forge-test-cat-quality-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    When user closes the current view
    And user calls "Forge:forgeModels" function
    Then the "Models" view should be current
    And the gallery should be in brief mode
    And the catalog should show exactly "forge-test-cat-iris-{time}, forge-test-cat-quality-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    When user clicks on "Show as a table" icon in model catalog
    Then the gallery should be in grid mode
    And grid viewer in model catalog should show the columns "Name, Method, Task, Target, Data storage, Training rows, Tags, Created"
    And the "sort column" reading of grid viewer in model catalog should be "name"
    And the "sort direction" reading of grid viewer in model catalog should be "ascending"
    When user enters "{time}" into catalog search
    Then the "rows shown" reading of grid viewer in model catalog should be 3
    When user clicks on "Sort" icon in model catalog
    And user picks "Created" from the open menu
    And user clicks on "Sort" icon in model catalog
    And user picks "Descending" from the open menu
    Then the "sort column" reading of grid viewer in model catalog should be "created_on"
    And the "sort direction" reading of grid viewer in model catalog should be "descending"
    When user clicks on "Show as cards" icon in model catalog
    Then the gallery should be in card mode
    And the catalog should show exactly "forge-test-cat-quality-{time}, forge-test-cat-iris-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    When user clears catalog search
    Then "forge-test-cat-iris-{time}" catalog card should be visible
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Performance shows the stored metrics and offers Run Evaluation; a model without metrics says so (4.3)
    When user reopens the Forge model "forge-test-cat-iris-{time}" in the catalog
    Then the context panel should show the Forge model "forge-test-cat-iris-{time}"
    When user expands "Performance" pane in context panel
    Then the "text of cell 1 of Metric" reading of grid viewer in "Performance" pane in context panel should be "Accuracy"
    And the "text of cell 2 of Metric" reading of grid viewer in "Performance" pane in context panel should be "F1 score"
    And the "rows" reading of grid viewer in "Performance" pane in context panel should be 8
    And the "text of cell 1 of Train" reading of grid viewer in "Performance" pane in context panel should be the "metrics.train.accuracy" of the Forge model "forge-test-cat-iris-{time}" on the server to three decimals
    And the "text of cell 1 of Validation" reading of grid viewer in "Performance" pane in context panel should be the "metrics.validation.accuracy" of the Forge model "forge-test-cat-iris-{time}" on the server to three decimals
    And the "text of cell 2 of Train" reading of grid viewer in "Performance" pane in context panel should be the "metrics.train.f1" of the Forge model "forge-test-cat-iris-{time}" on the server to three decimals
    And the "text of cell 2 of Validation" reading of grid viewer in "Performance" pane in context panel should be the "metrics.validation.f1" of the Forge model "forge-test-cat-iris-{time}" on the server to three decimals
    And "Performance" pane in context panel should contain text "Validation: 5-fold cross-validation on 150 rows"
    And the seed in the context panel should be the seed of the Forge model "forge-test-cat-iris-{time}" on the server
    When user hovers over the "header Validation" area of grid viewer in "Performance" pane in context panel
    Then tooltip should contain text "Value on rows the model did not see"
    And "Run Evaluation" button in "Performance" pane in context panel should be visible
    When user hovers over "Run Evaluation" button in "Performance" pane in context panel
    Then tooltip should contain text "Apply the model to its training data, or to an open table, and show how well it predicts."
    When user clicks on "forge-test-cat-quality-{time}" catalog card
    Then the context panel should show the Forge model "forge-test-cat-quality-{time}"
    When user expands "Performance" pane in context panel
    Then the "text of cell 1 of Metric" reading of grid viewer in "Performance" pane in context panel should be "MSE"
    And the "text of cell 2 of Metric" reading of grid viewer in "Performance" pane in context panel should be "RMSE"
    And the "text of cell 3 of Metric" reading of grid viewer in "Performance" pane in context panel should be "MAE"
    And the "text of cell 4 of Metric" reading of grid viewer in "Performance" pane in context panel should be "R2"
    Given a Forge model row "forge-test-cat-hand-{time}" without a model file is on the server
    When user remembers the catalog loads
    And user clicks on "Refresh" icon in model catalog
    Then every catalog should have reloaded
    And the catalog should show exactly "forge-test-cat-hand-{time}, forge-test-cat-quality-{time}, forge-test-cat-iris-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    When user clicks on "forge-test-cat-hand-{time}" catalog card
    Then the context panel should show the Forge model "forge-test-cat-hand-{time}"
    When user expands "Performance" pane in context panel
    Then "Performance" pane in context panel should contain text "No metrics were recorded for this model."
    And "Run Evaluation" button in "Performance" pane in context panel should be absent
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Applied from the card's menu, the model's Activity, Last run and Applications show the application (4.4)
    Given user counts the task bar entries
    When user clicks on "forge-test-cat-iris-{time}" catalog card
    Then the context panel should show the Forge model "forge-test-cat-iris-{time}"
    And value of "Last run" detail in context panel should have the text "Never"
    And value of "Applications" detail in context panel should have the text "0"
    When user expands "Activity" pane in context panel
    Then "Activity" pane in context panel should contain text "Not applied yet."
    When user right-clicks on "forge-test-cat-iris-{time}" catalog card
    And user picks "Apply..." from the open menu
    Then there should be 1 visible "Apply predictive model" dialog
    And Model input in "Apply predictive model" dialog should have value "forge-test-cat-iris-{time}"
    And Table input in "Apply predictive model" dialog should have value "forge-test-iris-{time}"
    When user clicks on OK button in "Apply predictive model" dialog
    Then the "Apply predictive model" dialog should close
    And the "forge-test-iris-{time}" view should be current
    And the task bar entry that showed "Predicting Species" should have ended
    And the task bar should have shown 1 entry "Predicting Species"
    And an info balloon containing 'Added the column "Species (predicted)" to forge-test-iris-{time}.' should have been shown
    And the table should have a column "Species (predicted)"
    Given user switches to the "Models" view
    Then the context panel should show the Forge model "forge-test-cat-iris-{time}"
    And value of "Applications" detail in context panel should have the text "1"
    And value of "Last run" detail in context panel should start with the time of the newest application of the model "forge-test-cat-iris-{time}"
    When user expands "Activity" pane in context panel
    Then "Activity" pane in context panel should contain text "1 application"
    And the "text of cell 1 of Who" reading of grid viewer in "Activity" pane in context panel should be "admin"
    And the "text of cell 1 of Table" reading of grid viewer in "Activity" pane in context panel should be "forge-test-iris-{time}"
    And the "text of cell 1 of Rows" reading of grid viewer in "Activity" pane in context panel should be "150"
    When user scrolls grid viewer in "Activity" pane in context panel to the "Prediction column" column
    Then the "text of cell 1 of Prediction column" reading of grid viewer in "Activity" pane in context panel should be "Species (predicted)"
    When user scrolls grid viewer in "Activity" pane in context panel to the "Status" column
    Then the "text of cell 1 of Status" reading of grid viewer in "Activity" pane in context panel should be "completed"
    When user hovers over the "header Status" area of grid viewer in "Activity" pane in context panel
    Then tooltip should contain text "Outcome of the application."
    When user hovers over the "cell 1 of Status" area of grid viewer in "Activity" pane in context panel
    Then tooltip should contain text "Completed: the column was added."
    When user scrolls grid viewer in "Activity" pane in context panel to the "Source" column
    Then the "text of cell 1 of Source" reading of grid viewer in "Activity" pane in context panel should be "ui"
    When user hovers over the "cell 1 of Source" area of grid viewer in "Activity" pane in context panel
    Then tooltip should contain text "The Apply dialog or the catalog."
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Two models selected with Ctrl+click compare in the context panel and in a view of their own (4.5)
    When user clicks on "forge-test-cat-quality-{time}" catalog card
    And user clicks on "forge-test-cat-iris-{time}" catalog card holding Control
    Then the catalog should mark exactly "forge-test-cat-quality-{time}, forge-test-cat-iris-{time}" among the models ending in "-{time}"
    And the context panel should contain text "Compare 2 models"
    And forms viewer in context panel should be visible
    When user right-clicks on "forge-test-cat-quality-{time}" catalog card
    Then the open menu should list exactly "Apply..., Edit model..., Share..., Download, Delete model, Compare"
    When user picks "Compare" from the open menu
    Then the "Compare models" view should be current
    And table "Compare models" should have 2 rows
    And forms viewer should be visible
    And the "text of cell 1 of Name" reading of grid viewer should be "forge-test-cat-quality-{time}"
    And the "text of cell 2 of Name" reading of grid viewer should be "forge-test-cat-iris-{time}"
    When user closes the current view
    And user switches to the "Models" view
    And user clicks on "forge-test-cat-iris-{time}" catalog card holding Control
    Then the catalog should mark exactly "forge-test-cat-quality-{time}" among the models ending in "-{time}"
    And the context panel should show the Forge model "forge-test-cat-quality-{time}"
    When user right-clicks on "forge-test-cat-quality-{time}" catalog card
    Then the open menu should not list "Compare"
    When user closes the context menu
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: A model's menu has Forge's commands; Apply... opens on the table Applicable to holds, else the first open one it fits (4.6)
    When user right-clicks on "forge-test-cat-iris-{time}" catalog card
    Then the open menu should list exactly "Apply..., Edit model..., Share..., Download, Delete model"
    When user closes the context menu
    Given user opens the demo file "iris.csv" as "forge-test-iris2-{time}"
    And user switches to the "Models" view
    When user closes the current view
    And user switches to the "forge-test-wine-{time}" table view
    And user calls "Forge:forgeModels" function
    Then the "Models" view should be current
    And there should be 1 open view named "Models"
    When user selects "forge-test-iris2-{time}" in "Applicable to" input in model catalog
    Then "Applicable to" input in model catalog should have value "forge-test-iris2-{time}"
    When user right-clicks on "forge-test-cat-iris-{time}" catalog card
    And user picks "Apply..." from the open menu
    Then there should be 1 visible "Apply predictive model" dialog
    And Table input in "Apply predictive model" dialog should have value "forge-test-iris2-{time}"
    And Model input in "Apply predictive model" dialog should have value "forge-test-cat-iris-{time}"
    When user clicks on CANCEL button in "Apply predictive model" dialog
    Then the "Apply predictive model" dialog should close
    When user selects "" in "Applicable to" input in model catalog
    Then "Applicable to" input in model catalog should have value ""
    Given user switches to the "forge-test-iris2-{time}" table view
    And user switches to the "Models" view
    When user right-clicks on "forge-test-cat-iris-{time}" catalog card
    And user picks "Apply..." from the open menu
    Then there should be 1 visible "Apply predictive model" dialog
    And Table input in "Apply predictive model" dialog should have value "forge-test-iris-{time}"
    And Model input in "Apply predictive model" dialog should have value "forge-test-cat-iris-{time}"
    When user clicks on CANCEL button in "Apply predictive model" dialog
    Then the "Apply predictive model" dialog should close
    Given user switches to the "forge-test-iris2-{time}" table view
    When user closes the current view
    And user switches to the "Models" view
    Then no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Tags are edited in Details and in Edit model..., which renames the model too; the name is never empty (4.7)
    Given the table "forge-test-iris2-{time}" is closed
    And user switches to the "Models" view
    When user reopens the Forge model "forge-test-cat-iris-{time}" in the catalog
    Then the context panel should show the Forge model "forge-test-cat-iris-{time}"
    And there should be 1 visible tag chips in "Details" pane in context panel
    When user remembers the catalog loads
    And user types "second" into tags box in "Details" pane in context panel
    And user presses Enter in tags box in "Details" pane in context panel
    Then there should be 2 visible tag chips in "Details" pane in context panel
    And every catalog should have reloaded
    When user enters "#second forge-test-cat" into catalog search
    Then the catalog should show exactly "forge-test-cat-iris-{time}" among the models ending in "-{time}"
    When user clears catalog search
    And user right-clicks on "forge-test-cat-iris-{time}" catalog card
    And user picks "Edit model..." from the open menu
    Then there should be 1 visible "Edit model" dialog
    And Name input in "Edit model" dialog should have value "forge-test-cat-iris-{time}"
    And there should be 2 visible tag chips in "Edit model" dialog
    When user clears Name input in "Edit model" dialog
    Then Name input in "Edit model" dialog should be invalid
    And OK button in "Edit model" dialog should be disabled
    When user enters "forge-test-cat-edited-{time}" into Name input in "Edit model" dialog
    And user types "third" into tags box in "Edit model" dialog
    And user presses Enter in tags box in "Edit model" dialog
    Then there should be 3 visible tag chips in "Edit model" dialog
    When user remembers the catalog loads
    And user clicks on OK button in "Edit model" dialog
    Then the "Edit model" dialog should close
    And an info balloon containing 'Model "forge-test-cat-edited-{time}" updated.' should have been shown
    And every catalog should have reloaded
    And the catalog should show exactly "forge-test-cat-hand-{time}, forge-test-cat-quality-{time}, forge-test-cat-edited-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    And the context panel should show the Forge model "forge-test-cat-edited-{time}"
    When user enters "#third forge-test-cat" into catalog search
    Then the catalog should show exactly "forge-test-cat-edited-{time}" among the models ending in "-{time}"
    When user clears catalog search
    And user right-clicks on "forge-test-cat-edited-{time}" catalog card
    And user picks "Edit model..." from the open menu
    Then there should be 1 visible "Edit model" dialog
    When user enters "forge-test-cat-iris-{time}" into Name input in "Edit model" dialog
    And user remembers the catalog loads
    And user clicks on OK button in "Edit model" dialog
    Then the "Edit model" dialog should close
    And every catalog should have reloaded
    And the catalog should show exactly "forge-test-cat-hand-{time}, forge-test-cat-quality-{time}, forge-test-cat-iris-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Download takes the model file out; a row without one offers no Download and is deleted from its menu (4.8, 3.7)
    Given user watches downloads
    When user right-clicks on "forge-test-cat-iris-{time}" catalog card
    And user picks "Download" from the open menu
    Then a file "forge-test-cat-iris-{time}.bin" should have been downloaded
    When user right-clicks on "forge-test-cat-hand-{time}" catalog card
    Then the open menu should list exactly "Apply..., Edit model..., Share..., Delete model"
    When user remembers the catalog loads
    And user picks "Delete model" from the open menu
    Then there should be 1 visible "Delete model" dialog
    And "Delete model" dialog should contain text 'Delete the model "forge-test-cat-hand-{time}"?'
    When user clicks on OK button in "Delete model" dialog
    Then every catalog should have reloaded
    And the catalog should show exactly "forge-test-cat-quality-{time}, forge-test-cat-iris-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    And 0 Forge models named "forge-test-cat-hand-{time}" should be on the server
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Applicable to keeps the models an open table fits, in the browser; a closed table leaves it (4.11)
    When user selects "forge-test-iris-{time}" in "Applicable to" input in model catalog
    Then the catalog should show exactly "forge-test-cat-iris-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    When user selects "forge-test-wine-{time}" in "Applicable to" input in model catalog
    Then the catalog should show exactly "forge-test-cat-quality-{time}" among the models ending in "-{time}"
    When user selects "" in "Applicable to" input in model catalog
    Then the catalog should show exactly "forge-test-cat-quality-{time}, forge-test-cat-iris-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    When user selects "forge-test-wine-{time}" in "Applicable to" input in model catalog
    And user switches to the "forge-test-wine-{time}" table view
    And user closes the current view
    And user switches to the "Models" view
    Then "Applicable to" input in model catalog should have value ""
    And the catalog should show exactly "forge-test-cat-quality-{time}, forge-test-cat-iris-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    And "Applicable to" input in model catalog should contain text "forge-test-iris-{time}"
    And "Applicable to" input in model catalog should not contain text "forge-test-wine-{time}"
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Shared from the model's menu with a user, the model shows the grant; the grant is taken back (4.12)
    When user reopens the Forge model "forge-test-cat-quality-{time}" in the catalog
    Then the context panel should show the Forge model "forge-test-cat-quality-{time}"
    When user expands "Sharing" pane in context panel
    Then "Sharing" pane in context panel should contain text "Not shared yet. Only its author and administrators can see this model."
    When user right-clicks on "forge-test-cat-quality-{time}" catalog card
    And user picks "Share..." from the open menu
    Then there should be 1 visible "Share forge-test-cat-quality-{time}" dialog
    And "Share forge-test-cat-quality-{time}" dialog should contain text "Full access"
    When user picks the sharing user by name in "User, group, or email" input in "Share forge-test-cat-quality-{time}" dialog
    And user unchecks "Send notifications" input in "Share forge-test-cat-quality-{time}" dialog
    And user clicks on OK button in "Share forge-test-cat-quality-{time}" dialog
    Then the "Share forge-test-cat-quality-{time}" dialog should close
    And an info balloon containing "Shared" should have been shown
    And value of "Can view" detail in context panel should name the sharing user
    And the Forge model "forge-test-cat-quality-{time}" should be shared with the sharing user on the server
    When user clicks on "Share..." button in "Sharing" pane in context panel
    Then there should be 1 visible "Share forge-test-cat-quality-{time}" dialog
    And "Share forge-test-cat-quality-{time}" dialog should contain text "Full access"
    When user removes the sharing user by name from "Share forge-test-cat-quality-{time}" dialog
    And user clicks on OK button in "Share forge-test-cat-quality-{time}" dialog
    Then the "Share forge-test-cat-quality-{time}" dialog should close
    And "Sharing" pane in context panel should contain text "Not shared yet. Only its author and administrators can see this model."
    And the Forge model "forge-test-cat-quality-{time}" should not be shared with the sharing user on the server
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Run Evaluation measures a model on its data or an open table (5.15)
    Given user counts the task bar entries
    When user clicks on "forge-test-cat-ref-{time}" catalog card
    Then the context panel should show the Forge model "forge-test-cat-ref-{time}"
    When user expands "Performance" pane in context panel
    And user clicks on "Run Evaluation" button in "Performance" pane in context panel
    Then the "Evaluation: forge-test-cat-ref-{time}" view should be current
    And results area should become ready
    And the task bar entry that showed "Evaluating forge-test-cat-ref-{time}" should have ended
    And the task bar should have shown 1 entry "Evaluating forge-test-cat-ref-{time}"
    And "Performance" results panel should contain text "Evaluation: iris (150 rows)"
    And "Predicted Species vs Actual" results panel should be visible
    When user closes the current view
    And user switches to the "Models" view
    And user clicks on "forge-test-cat-iris-{time}" catalog card
    Then the context panel should show the Forge model "forge-test-cat-iris-{time}"
    When user expands "Performance" pane in context panel
    And user clicks on "Run Evaluation" button in "Performance" pane in context panel
    Then there should be 1 visible "Evaluate model" dialog
    And Table input in "Evaluate model" dialog should have value "forge-test-iris-{time}"
    And editor of Target input in "Evaluate model" dialog should have text "Species"
    When user clicks on OK button in "Evaluate model" dialog
    Then the "Evaluation: forge-test-cat-iris-{time}" view should be current
    And results area should become ready
    And the task bar entry that showed "Evaluating forge-test-cat-iris-{time}" should have ended
    And the task bar should have shown 1 entry "Evaluating forge-test-cat-iris-{time}"
    And "Performance" results panel should contain text "Evaluation: forge-test-iris-{time} (150 rows)"
    And the table "forge-test-iris-{time}" should have no mouse-over row
    When user hovers over the "marker of row 5" area of scatter plot viewer in "Predicted Species vs Actual" results panel
    Then the mouse-over row of the table "forge-test-iris-{time}" should be the "hovered row" reading of scatter plot viewer in "Predicted Species vs Actual" results panel
    When user closes the current view
    And user switches to the "forge-test-iris-{time}" table view
    And user closes the current view
    And user switches to the "Models" view
    And user reopens the Forge model "forge-test-cat-iris-{time}" in the catalog
    Then the context panel should show the Forge model "forge-test-cat-iris-{time}"
    When user expands "Performance" pane in context panel
    And user clicks on "Run Evaluation" button in "Performance" pane in context panel
    Then a warning balloon containing "No open table has the columns the model needs. Open its training data or a similar table." should have been shown
    When user clicks on "forge-test-cat-ref-{time}" catalog card
    Then the context panel should show the Forge model "forge-test-cat-ref-{time}"
    When user expands "Performance" pane in context panel
    And user clicks on "Run Evaluation" button in "Performance" pane in context panel
    Then the "Evaluation: forge-test-cat-ref-{time}" view should be current
    And results area should become ready
    And no table should be left in the workspace
    When user closes the current view
    Then no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Deleted from its menu, a model leaves the catalog and the context panel (2.6, 4.9)
    When user switches to the "Models" view
    And user clicks on "forge-test-cat-quality-{time}" catalog card
    Then the context panel should show the Forge model "forge-test-cat-quality-{time}"
    When user right-clicks on "forge-test-cat-quality-{time}" catalog card
    And user remembers the catalog loads
    And user picks "Delete model" from the open menu
    Then there should be 1 visible "Delete model" dialog
    And "Delete model" dialog should contain text 'Delete the model "forge-test-cat-quality-{time}"?'
    When user clicks on OK button in "Delete model" dialog
    Then every catalog should have reloaded
    And the catalog should show exactly "forge-test-cat-iris-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    And the context panel should not show the Forge model "forge-test-cat-quality-{time}"
    When user remembers the catalog loads
    And user clicks on "Refresh" icon in model catalog
    Then the shown catalog should have reloaded
    And the catalog should show exactly "forge-test-cat-iris-{time}, forge-test-cat-ref-{time}" among the models ending in "-{time}"
    When user reopens the Forge model "forge-test-cat-iris-{time}" in the catalog
    And user right-clicks on "forge-test-cat-iris-{time}" catalog card
    And user remembers the catalog loads
    And user picks "Delete model" from the open menu
    Then there should be 1 visible "Delete model" dialog
    And "Delete model" dialog should contain text 'Delete the model "forge-test-cat-iris-{time}"?'
    When user clicks on OK button in "Delete model" dialog
    Then every catalog should have reloaded
    And the catalog should show exactly "forge-test-cat-ref-{time}" among the models ending in "-{time}"
    And the context panel should not show the Forge model "forge-test-cat-iris-{time}"
    And 0 Forge models named "forge-test-cat-quality-{time}, forge-test-cat-iris-{time}" should be on the server
    And no error or warning balloon should have been shown
    And no errors should have been logged
