@journey
Feature: Attach a layout to a Biacore X100 export
  A Biacore X100 export opened from a folder with no layout workbook still shows its sensorgram; the
  import warns, the ribbon and the SPR Layout pane of the context panel say that no layout is attached,
  and nothing can be fitted. "Attach layout..." answers with a workbook from disk: the ribbon and the
  pane then name it, and the kinetics ribbon, whose first fit failed for want of concentrations, offers
  the re-fit. The export is uploaded alone into a folder of its own and removed at the end.

  Scenario: An export with no layout beside it opens and says what is missing
    Given user is logged in
    And the package autostarts have completed
    And the files "../files/demo-data/biacore-x100/FC2-1_MCK.csv" of the project are in the "bdd-no-layout-{time}" folder of the SPR share
    And the browse panel is open
    And user refreshes the browse tree
    And Files tree node inside browse tree is expanded
    And Files---App-Data tree node inside browse tree is expanded
    And SPR app data folder is expanded
    And Files---App-Data---Spr---bdd-no-layout-{time} tree node inside browse tree is expanded
    When user double-clicks on Files---App-Data---Spr---bdd-no-layout-{time}---FC2-1_MCK.csv tree node inside browse tree
    Then the "FC2-1_MCK — Sensorgram" view should be current
    And the SPR import should have warned "No XLSX files found in"
    And layout ribbon should contain the text "No layout attached"
    And kinetics state should contain the text "No cycle has a concentration: attach a layout first"
    And the SPR import should have warned "kinetics not fitted"
    And the open table views should be exactly "FC2-1_MCK Sensorgram, FC2-1_MCK Wide"

  # attachSensorgram looks for NaN in the empty column, whose missing values are the platform's null number
  @known-failure:30
  Scenario: Without concentrations the sensorgram is colored by cycle
    Then the sensorgram should be colored by "Cycle" on a linear scale

  Scenario: The SPR Layout pane of a sensorgram column says that no layout is attached
    Given the context panel is open
    And the "Response" column is the current object
    When user expands "SPR Layout" pane in context panel
    Then "SPR Layout" pane in context panel should contain the text "No layout attached"
    And "Attach layout..." button in "SPR Layout" pane in context panel should be visible

  Scenario: Attaching the layout fills the concentrations and offers the re-fit
    When user uploads "../files/demo-data/biacore-x100/MCK_layout.xlsx" through "Attach layout..." button in layout ribbon
    Then layout ribbon should contain the text "Layout: MCK_layout.xlsx — 3 analytes, 26/27 cycles"
    And "SPR Layout" pane in context panel should contain the text "Layout: MCK_layout.xlsx — 3 analytes, 26/27 cycles"
    And kinetics state should contain the text "the layout changed, re-fit needed"
    And Fit Kinetics button should have the text "Re-fit"
    When user clicks on Fit Kinetics button
    Then kinetics state should contain the text "3 of 3 analytes fitted"
    And the open table views should be exactly "FC2-1_MCK Sensorgram, FC2-1_MCK Wide, FC2-1_MCK Kinetics"
