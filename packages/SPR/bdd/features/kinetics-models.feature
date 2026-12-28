@journey
Feature: Kinetic models beyond 1:1
  The Fit Kinetics dialog offers models past 1:1 Langmuir, and each brings parameters of its own: the
  Kinetics table gains their columns and names the model it was fitted with. What the parameters come out as
  is the package tests' subject (SPR: Kinetics). 1:1 with mass transport is re-fitted in kinetics.feature.

  Scenario: The 1:1 fit an import starts with has no other model's parameters
    Given user is logged in
    And the package autostarts have completed
    When user drops the "../files/demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt" file of the project onto workspace view
    Then kinetics state should contain the text "1 of 1 analyte fitted"
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then the value of "Model" column in row 1 should be "1:1 Langmuir"
    And the table should not have a column "kc"
    And the table should not have a column "Rmax bridged"
    And the table should not have a column "KD1 (µg/mL)"

  Scenario: Induced fit adds the rates of the conformational change
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    And user selects "Induced fit" in Model input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    Then kinetics state should contain the text "1 of 1 analyte fitted"
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then the value of "Model" column in row 1 should be "Induced fit"
    And "kc" column should have no missing values
    And "krev" column should have no missing values

  Scenario: Bivalent analyte adds the Rmax of the bridged complex
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    And user selects "Bivalent analyte" in Model input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    Then kinetics state should contain the text "1 of 1 analyte fitted"
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then the value of "Model" column in row 1 should be "Bivalent analyte"
    And "Rmax bridged" column should have no missing values
    And the table should not have a column "kc"

  Scenario: Heterogeneous ligand reports each site's own constants
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    And user selects "Heterogeneous ligand" in Model input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    Then the kinetics fit should be done within 60 seconds
    And kinetics state should contain the text "1 of 1 analyte fitted"
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then the value of "Model" column in row 1 should be "Heterogeneous ligand"
    And "KD1 (µg/mL)" column should have no missing values
    And "KD2 (µg/mL)" column should have no missing values
    And "Site 1 fraction" column should have no missing values
