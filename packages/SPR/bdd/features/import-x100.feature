@journey
Feature: Import a Biacore X100 export with its layout
  A Biacore X100 export carries no concentrations: they are in a layout workbook beside it. Opening the
  export from a file share finds that workbook, fills Concentration and Analyte from it, names it in the
  sensorgram's ribbon and fits the kinetics, for a multi-cycle run (MCK) and a single-cycle one (SCK)
  alike. The package's demo folder holds the exports and the layouts of both, so each export has to pick
  its own. How a layout is parsed and mapped to cycles is the package tests' subject (SPR: Layout
  reader), and so are the fitted numbers; these scenarios claim what the user sees.

  Scenario: The multi-cycle export picks up its layout and is fitted
    Given user is logged in
    And the package autostarts have completed
    And the browse panel is open
    And Files tree node inside browse tree is expanded
    And Files---App-Data tree node inside browse tree is expanded
    And SPR app data folder is expanded
    And Files---App-Data---Spr---demo-data tree node inside browse tree is expanded
    And Files---App-Data---Spr---demo-data---biacore-x100 tree node inside browse tree is expanded
    When user double-clicks on Files---App-Data---Spr---demo-data---biacore-x100---FC2-1_MCK.csv tree node inside browse tree
    Then the "FC2-1_MCK — Sensorgram" view should be current
    And layout ribbon should contain the text "Layout: MCK_layout.xlsx — 3 analytes, 26/27 cycles"
    And "Change layout..." button in layout ribbon should be visible
    And kinetics state should contain the text "3 of 3 analytes fitted"
    And the open table views should be exactly "FC2-1_MCK Sensorgram, FC2-1_MCK Wide, FC2-1_MCK Kinetics"
    When user switches to the "FC2-1_MCK — Kinetics" view
    Then the table should have 3 rows
    And the value of "Analyte" column in row 1 should be "Apt-101"
    And the value of "Analyte" column in row 2 should be "Apt-101.2"
    And the value of "Analyte" column in row 3 should be "Ctrl-01"

  Scenario: The single-cycle export picks up its own layout, not the multi-cycle one beside it
    When user closes all views
    And the browse panel is open
    And user double-clicks on Files---App-Data---Spr---demo-data---biacore-x100---FC2-1_SCK.csv tree node inside browse tree
    Then the "FC2-1_SCK — Sensorgram" view should be current
    And layout ribbon should contain the text "Layout: SCK_layout.xlsx — 3 analytes, 21/21 cycles"
    And the sensorgram should be colored by "Concentration" on a linear scale
    And kinetics state should contain the text "3 of 3 analytes fitted"
    And the open table views should be exactly "FC2-1_SCK Sensorgram, FC2-1_SCK Wide, FC2-1_SCK Kinetics"
    When user switches to the "FC2-1_SCK — Kinetics" view
    Then the table should have 3 rows
    And the value of "Analyte" column in row 1 should be "Apt-201"
    And the value of "Analyte" column in row 2 should be "Apt-202"
    And the value of "Analyte" column in row 3 should be "Ctrl-02"
