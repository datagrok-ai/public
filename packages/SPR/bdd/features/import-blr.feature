@journey
Feature: Import a Biacore T200 Control result file (.blr)
  A `.blr` is the instrument's own result file, and it carries what an X100 CSV does not: the analyte
  of every cycle, its concentration and the unit they are stated in. So opening one from a file share
  needs no layout workbook — the sensorgram is colored by concentration and the kinetics are fitted
  straight away, with no layout ribbon to attach anything to. What the parser reads out of the file is
  the package tests' subject (SPR: BLR Parser); this scenario claims what the user sees.

  Scenario: The demo run opens as a sensorgram and is fitted, with no layout
    Given user is logged in
    And the package autostarts have completed
    And the browse panel is open
    And Files tree node inside browse tree is expanded
    And Files---App-Data tree node inside browse tree is expanded
    And SPR app data folder is expanded
    And Files---App-Data---Spr---demo-data tree node inside browse tree is expanded
    And Files---App-Data---Spr---demo-data---biacore-blr tree node inside browse tree is expanded
    When user double-clicks on Files---App-Data---Spr---demo-data---biacore-blr---Streptavidin_Dsuprabodies.blr tree node inside browse tree
    Then the "Streptavidin_Dsuprabodies — Sensorgram" view should be current
    And the sensorgram should be colored by "Concentration" on a linear scale
    And layout ribbon should be absent
    And kinetics state should contain the text "2 of 2 analytes fitted"
    And the open table views should be exactly "Streptavidin_Dsuprabodies Sensorgram, Streptavidin_Dsuprabodies Wide, Streptavidin_Dsuprabodies Kinetics"
    When user switches to the "Streptavidin_Dsuprabodies — Kinetics" view
    Then the table should have 2 rows
    And the value of "Analyte" column in row 1 should be "Ala6 Hp"
    And the value of "Analyte" column in row 2 should be "ST-HP"
