@journey
Feature: Which files of a share open as a sensorgram
  The SPR viewer is registered for every .csv and .txt file and tells a Biacore export by its first line.
  A T200 export opened from a file share becomes a sensorgram, as a dropped one does; its header carries
  the concentrations, so there is no layout to attach. Any other table or text opens as it would without
  the package, even a CSV with a sensorgram's own column names, and its columns get no SPR Layout pane.

  Scenario: A T200 export opens from the share as its sensorgram
    Given user is logged in
    And the package autostarts have completed
    And the files "fixtures/import-plain-text.txt" of the project are in the "bdd-plain-text-{time}" folder of the SPR share
    And the browse panel is open
    And user refreshes the browse tree
    And Files tree node inside browse tree is expanded
    And Files---App-Data tree node inside browse tree is expanded
    And SPR app data folder is expanded
    And Files---App-Data---Spr---demo-data tree node inside browse tree is expanded
    And Files---App-Data---Spr---demo-data---biacore-t200 tree node inside browse tree is expanded
    When user double-clicks on Files---App-Data---Spr---demo-data---biacore-t200---Example_T200_Chip1_Channel2.txt tree node inside browse tree
    Then the "Example_T200_Chip1_Channel2 — Sensorgram" view should be current
    And the sensorgram should be colored by "Concentration" on a logarithmic scale
    And kinetics state should contain the text "1 of 1 analyte fitted"
    And layout ribbon should be absent
    And the open table views should be exactly "Example_T200_Chip1_Channel2 Sensorgram, Example_T200_Chip1_Channel2 Wide, Example_T200_Chip1_Channel2 Kinetics"

  Scenario: A CSV that is no Biacore export opens as a plain table
    When user closes all views
    And the browse panel is open
    Given Files---App-Data---Spr---demo-data---synthetic tree node inside browse tree is expanded
    When user double-clicks on Files---App-Data---Spr---demo-data---synthetic---synthetic-clean-1to1.csv tree node inside browse tree
    Then the open table views should be exactly "synthetic-clean-1to1"
    And kinetics state should be absent
    And layout ribbon should be absent
    Given the context panel is open
    And the "Response" column is the current object
    Then the context panel should show "Response"
    And "Stats" pane in context panel should be visible
    And "SPR Layout" pane in context panel should be absent

  Scenario: A TXT that is no Biacore export opens as text
    When user closes all views
    And the browse panel is open
    Given Files---App-Data---Spr---bdd-plain-text-{time} tree node inside browse tree is expanded
    When user double-clicks on Files---App-Data---Spr---bdd-plain-text-{time}---import-plain-text.txt tree node inside browse tree
    Then the "import-plain-text.txt" view should be current
    And the current view should show the text "Assay notes"
    And no table should be left in the workspace
    And kinetics state should be absent
