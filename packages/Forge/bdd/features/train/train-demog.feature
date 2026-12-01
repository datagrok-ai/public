@journey @serial
Feature: Training on demog in the Train view: dates, one-hot, ids, Predict probability, the threshold, the ROC curve
  ML | Models | Train Model... over demog opened from the demo files (HEIGHT has 751 gaps, WEIGHT one, AGE one; STARTED
  is a date; USUBJID an id). Translated from the manual scenarios 3.14 (step 1), 3.15 (step 1), 5.8, 5.9, 5.10 and 5.14
  of core/docs/features/platform/predictive-modeling/forge/manual-checks.md, and the Output group of stage U2 (Predict
  probability, Classification threshold, Best threshold by, the threshold's status and Set). A training is claimed by
  the run its results show (data-forge-run-id): a new run's result, then that run as the table's newest on the server
  with the method and the preparation it recorded; nothing trained is claimed by the table's run count once the view
  has settled. A threshold re-cuts the shown result without a training: claimed as the same run shown and the
  threshold's status. With Predict probability the Performance panel is in the second row, next to Confusions, and its
  grid shows only the Metric column until it is scrolled.

  Not claimed here: 3.15 step 1's Save of "Demog gaps" (claimed inside 5.8 without the Save; apply-demog's Background
  trains the saved model); what the one-hot, ids and probability models store and predict once applied (the package's
  training and apply tests: one-hot categories, skipped columns, probability columns, an unseen category); the label
  metrics a threshold re-cuts and the ROC curve's AUC against its points (the package's training and metrics tests);
  the order of the Columns rows of 5.9 (visible and absent only); 5.10's "no progress bar, no loader" (claimed as the
  same run shown), the slider (the threshold is typed), Set's tooltip and the AUC-ROC tooltip beyond its first sentence; 5.14's hover
  of the diagonal (a formula line is no hit area), the curve that "does not jump or redraw", the ROC panel "in place"
  and the viewers "not drawn from scratch" (pixel claims; the sizes of the panels of every row that keeps its panels
  across the threshold are claimed), Confusions and Wrong predictions changing (claimable as repaints, left out), the
  Insights line (it depends on the model), the axis captions, the colours of Class balance; the grid highlight of a
  hovered point (the table's mouse-over row is read through the API). 5.4 (a slow method on Train only, a cancel) is
  train-iris.feature's, on iris with RealMLP, which never retrains by itself.

  Where the product moved on from the manual text: Predict probability, Classification threshold (the manual's
  Positive class cutoff) and Best threshold by are in the Output group; the labels come from the method's own class
  probabilities, so Predict probability keeps the classifiers and trains no regressor; the threshold starts at the best
  one for the Best threshold by metric (F1 score), reads "Customized" once typed, and Set puts the best one back.
  Features lists the columns in the order they were checked (5.10 ends on HEIGHT, WEIGHT, AGE); XGBoost, the method
  suggested in 3.14 and 5.10, takes the rows with missing values as they are, so Missing values is hidden. The hovered
  point of 5.14 step 3 is a row of the plot past demog's first skipped row (965), claimed by its values.

  Background:
    Given user is logged in
    And no Forge models named "forge-test-demog-ids-{time}" are on the server
    And no Forge training runs of the table "forge-test-demog-{time}" are on the server
    And user opens the demo file "demog.csv" as "forge-test-demog-{time}"
    And user remembers the shown training
    When user picks "ML > Models > Train Model..." from the top menu
    Then the "Predictive model" view should be current
    And a new training's result should be shown
    And no balloon of any colour should have been shown
    And no errors should have been logged

  Scenario: Dates are not default features; a feature or a target the method cannot use is flagged, and nothing trains (3.14)
    Then editor of Target input should have text "SEVERITY"
    And editor of Features input should have text "(3) AGE, HEIGHT, WEIGHT"
    And Method input should have value "XGBoost"
    And the groups of train form should be "Data, Method, Output, Validation, Trained models"
    When user remembers the training run count of the table "forge-test-demog-{time}"
    And user clicks on editor of Features input
    And user types "STARTED" into column search in "Select columns..." dialog
    Then the "STARTED" column should not be checked in the column list of "Select columns..." dialog
    When user toggles the "STARTED" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then editor of Features input should be invalid
    And Train button in train form should be hidden
    And Method input should have value "XGBoost"
    When user hovers over label of Features input
    Then tooltip should contain text "XGBoost needs numerical features. Uncheck: STARTED."
    And the training run count of the table "forge-test-demog-{time}" should be as remembered
    When user clicks on editor of Features input
    And user types "STARTED" into column search in "Select columns..." dialog
    And user toggles the "STARTED" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then a new training's result should be shown
    When user clicks on editor of Features input
    And user types "SEX" into column search in "Select columns..." dialog
    And user toggles the "SEX" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then "One-hot encoding" input in "Preparation" group should be checked
    And editor of Features input should be valid
    And a new training's result should be shown
    When user remembers the training run count of the table "forge-test-demog-{time}"
    And user unchecks "One-hot encoding" input
    Then editor of Features input should be invalid
    And Method input should have value "XGBoost"
    When user hovers over label of Features input
    Then tooltip should contain text "XGBoost needs numerical features. Check One-hot encoding in Preparation, or uncheck: SEX."
    And the training run count of the table "forge-test-demog-{time}" should be as remembered
    When user clicks on editor of Features input
    And user types "SEX" into column search in "Select columns..." dialog
    And user toggles the "SEX" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then "One-hot encoding" input should be hidden
    And editor of Features input should be valid
    And a new training's result should be shown
    When user remembers the training run count of the table "forge-test-demog-{time}"
    And user selects "STARTED" in Target input
    Then editor of Target input should be invalid
    And Method input should have value "XGBoost"
    When user hovers over label of Target input
    Then tooltip should contain text "XGBoost cannot predict 'STARTED' (type datetime). Choose a numerical, text or boolean target."
    And the training run count of the table "forge-test-demog-{time}" should be as remembered
    When user selects "SEVERITY" in Target input
    Then a new training's result should be shown
    And editor of Target input should be valid
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Text features train through one-hot, and unchecking One-hot flags them (5.8, 3.15)
    When user remembers the training run count of the table "forge-test-demog-{time}"
    And user selects "AGE" in Target input
    Then editor of Features input should be invalid
    When user hovers over label of Features input
    Then tooltip should contain text "The target 'AGE' is also a feature. Uncheck it in Features."
    And the training run count of the table "forge-test-demog-{time}" should be as remembered
    When user clicks on editor of Features input
    And user toggles the "AGE" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then a new training's result should be shown
    And Method input should have value "Linear Regression"
    And the shown training should be the newest training run of the table "forge-test-demog-{time}", with:
      | engine_name                       | Linear Regression  |
      | target_name                       | AGE                |
      | row_count                         | 5097               |
      | options.preprocessingInfo         | ["ignore-missing"] |
      | options.missingValues.skippedRows | 753                |
    And "Performance" results panel should contain text "Rows: 5097 used, 753 skipped (missing values)"
    And the "text of cell 1 of Metric" reading of grid viewer in "Performance" results panel should be "MSE"
    And the "text of cell 4 of Metric" reading of grid viewer in "Performance" results panel should be "R2"
    When user hovers over label of "Missing values" input
    Then tooltip should contain text "Rows with missing values in: HEIGHT: 751, WEIGHT: 1."
    When user clicks on editor of Features input
    And user types "SEX" into column search in "Select columns..." dialog
    And user toggles the "SEX" column in the column list of "Select columns..." dialog
    And user types "RACE" into column search in "Select columns..." dialog
    And user toggles the "RACE" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then "One-hot encoding" input in "Preparation" group should be visible
    And "One-hot encoding" input should be checked
    And editor of Features input should be valid
    And a new training's result should be shown
    And Method input should have value "PLS Regression"
    And the "text of cell 1 of Metric" reading of grid viewer in "Performance" results panel should be "MSE"
    And the "text of cell 2 of Metric" reading of grid viewer in "Performance" results panel should be "RMSE"
    And the "text of cell 3 of Metric" reading of grid viewer in "Performance" results panel should be "MAE"
    And the "text of cell 4 of Metric" reading of grid viewer in "Performance" results panel should be "R2"
    When user hovers over label of "One-hot encoding" input
    Then tooltip should contain text "Lets the model use categories as numbers without implying an order: each category gets its own 0/1 column."
    When user remembers the training run count of the table "forge-test-demog-{time}"
    And user unchecks "One-hot encoding" input
    Then editor of Features input should be invalid
    When user hovers over label of Features input
    Then tooltip should contain text "PLS Regression needs numerical features. Check One-hot encoding in Preparation, or uncheck: SEX, RACE."
    And the training run count of the table "forge-test-demog-{time}" should be as remembered
    When user checks "One-hot encoding" input
    Then editor of Features input should be valid
    And a new training's result should be shown
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: An id-like text column is left out, and applying the model does not ask for it (5.9)
    When user clicks on editor of Features input
    And user types "USUBJID" into column search in "Select columns..." dialog
    And user toggles the "USUBJID" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then "Skip unique categories" input in "Preparation" group should be visible
    And "Skip unique categories" input should be checked
    And a new training's result should be shown
    And Method input should have value "PLS Regression"
    When user hovers over label of "Skip unique categories" input
    Then tooltip should contain text "Leaves out text features whose values are all different, such as ids."
    When user clicks on Save button
    And user selects "None" in "Data storage" input in "Save model" dialog
    And user enters "forge-test-demog-ids-{time}" into Name input in "Save model" dialog
    And user clicks on OK button in "Save model" dialog
    Then the "Save model" dialog should close
    And 1 Forge model named "forge-test-demog-ids-{time}" should be on the server
    When user switches to the "forge-test-demog-{time}" table view
    And user picks "ML > Models > Apply Model..." from the top menu
    Then there should be 1 visible "Apply predictive model" dialog
    When user selects "forge-test-demog-ids-{time}" in Model input in "Apply predictive model" dialog
    Then Model input in "Apply predictive model" dialog should have value "forge-test-demog-ids-{time}"
    And summary of "Columns" group should have the text "4 of 4 matched"
    When user expands "Columns" group
    Then "HEIGHT" input in "Apply predictive model" dialog should be visible
    And "WEIGHT" input in "Apply predictive model" dialog should be visible
    And "SEX" input in "Apply predictive model" dialog should be visible
    And "RACE" input in "Apply predictive model" dialog should be visible
    And "USUBJID" input in "Apply predictive model" dialog should be absent
    When user clicks on CANCEL button in "Apply predictive model" dialog
    Then the "Apply predictive model" dialog should close
    When user switches to the "Predictive model" view
    And user clicks on editor of Features input
    And user types "USUBJID" into column search in "Select columns..." dialog
    And user toggles the "USUBJID" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then "Skip unique categories" input should be hidden
    And a new training's result should be shown
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: Predict probability keeps the classifiers; the threshold re-cuts without a training, Set puts back the best (5.10)
    When user clicks on editor of Features input
    And user types "SEX" into column search in "Select columns..." dialog
    And user toggles the "SEX" column in the column list of "Select columns..." dialog
    And user types "RACE" into column search in "Select columns..." dialog
    And user toggles the "RACE" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then "One-hot encoding" input should be hidden
    And a new training's result should be shown
    When user selects "SEX" in Target input
    Then a new training's result should be shown
    When user clicks on editor of Features input
    And user toggles the "AGE" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then a new training's result should be shown
    And editor of Features input should have text "(3) HEIGHT, WEIGHT, AGE"
    And the "Output" group should show exactly the inputs "Predict probability"
    And "Predict probability" input should not be checked
    And Method input should have value "XGBoost"
    And Method input should offer the browser methods "Auto, CatBoost, Decision Tree, Extra Trees, Hist Gradient Boosting, k-Nearest Neighbors, LDA, Naive Bayes, Neural Network, Random Forest, RealMLP, Softmax, SVM, TabM, XGBoost"
    And the "rows" reading of grid viewer in "Performance" results panel should be 12
    And the "text of cell 1 of Metric" reading of grid viewer in "Performance" results panel should be "Accuracy"
    And the "text of cell 2 of Metric" reading of grid viewer in "Performance" results panel should be "F1 score"
    And the "text of cell 3 of Metric" reading of grid viewer in "Performance" results panel should be "Recall (Sensitivity)"
    And the "text of cell 4 of Metric" reading of grid viewer in "Performance" results panel should be "Specificity"
    And the "text of cell 7 of Metric" reading of grid viewer in "Performance" results panel should be "AUC-ROC"
    And "Performance" results panel should contain text "Positive class: F"
    When user hovers over label of "Predict probability" input
    Then tooltip should contain text "Adds the probability of each class when the model is applied; for two classes, lets you choose the classification threshold of F."
    When user checks "Predict probability" input
    Then the "Output" group should show exactly the inputs "Predict probability, Classification threshold, Best threshold by"
    And "Best threshold by" input should have value "F1 score"
    And "Output" group should contain text "Best for F1 score"
    And Set button in "Output" group should be hidden
    And Method input should have value "XGBoost"
    When user hovers over label of "Classification threshold" input
    Then tooltip should contain text "Rows whose probability of F is at least this value are predicted as F, the others as M."
    When user remembers the shown training
    And user enters "0.9" into "Classification threshold" input
    Then "Output" group should contain text "Customized"
    And Set button in "Output" group should be visible
    And the same training's result should be shown
    When user clicks on Set button in "Output" group
    Then "Output" group should contain text "Best for F1 score"
    And Set button in "Output" group should be hidden
    And the same training's result should be shown
    When user enters "1.5" into "Classification threshold" input
    Then editor of "Classification threshold" input should be invalid
    And "Performance" results panel should contain text "Fix the settings."
    And Save button should be disabled
    When user remembers the training run count of the table "forge-test-demog-{time}"
    And user clicks on editor of Features input
    And user toggles the "AGE" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    Then editor of Features input should have text "(2) HEIGHT, WEIGHT"
    And results area should be invalid
    And "Performance" results panel should contain text "Fix the settings."
    And the training run count of the table "forge-test-demog-{time}" should be as remembered
    When user clicks on editor of Features input
    And user toggles the "AGE" column in the column list of "Select columns..." dialog
    And user clicks on OK button in "Select columns..." dialog
    And user enters "0.5" into "Classification threshold" input
    Then a new training's result should be shown
    And editor of "Classification threshold" input should be valid
    And editor of Features input should have text "(3) HEIGHT, WEIGHT, AGE"
    And Save button should be enabled
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: The ROC curve marks the point of the threshold; a threshold moves only that point (5.14)
    When user scrolls grid viewer in "Performance" results panel to the "Train" column
    Then "Predicted SEX vs Actual" results panel should be visible
    And ROC Curve panel should be visible
    And "Confusions" results panel should be visible
    And "Class balance" results panel should be visible
    And "Features" results panel should be visible
    And "Features correlation" results panel should be visible
    And the "bars" reading of bar chart viewer in "Class balance" results panel should be 2
    And "Classification threshold" input should have value "0.5"
    And "Output" group should contain text "Customized"
    And the current row of scatter plot viewer in ROC Curve panel should be its last point whose "Threshold" is at least 0.5
    When user hovers over the "marker of row 20" area of scatter plot viewer in ROC Curve panel
    Then tooltip should contain text "Threshold"
    When user remembers the shown training
    And user remembers the sizes of the results panels
    And user enters "0.9" into "Classification threshold" input
    Then the current row of scatter plot viewer in ROC Curve panel should be its last point whose "Threshold" is at least 0.9
    And the same training's result should be shown
    And the results panels should keep their remembered sizes
    When user enters "0.5" into "Classification threshold" input
    Then the current row of scatter plot viewer in ROC Curve panel should be its last point whose "Threshold" is at least 0.5
    And the "rows shown" reading of scatter plot viewer in "Predicted SEX vs Actual" results panel should be 5098
    And the table "forge-test-demog-{time}" should have no mouse-over row
    When user hovers over the point of row 1000 of scatter plot viewer in "Predicted SEX vs Actual" results panel
    Then the mouse-over row of the table "forge-test-demog-{time}" should hold the "AGE, HEIGHT, WEIGHT" values of the hovered row of scatter plot viewer in "Predicted SEX vs Actual" results panel
    When user closes the current view
    Then no error or warning balloon should have been shown
    And no errors should have been logged
