@guide
Feature: Fit SPR kinetics from a Biacore export
  A guide: the answer to "how do I get ka, kd, KD and Rmax out of a Biacore T200 export, and re-fit it
  without a noisy cycle?", written as a scenario so that it is also a test of that answer. Dropping the
  export opens its sensorgram at once; Crux fits the kinetics in the background and adds a Kinetics
  view: one row per analyte with its rate constants and a Sensorgram cell (measured and fitted curves),
  above a Cycles table with every injection. The Fit Kinetics dialog re-fits with a cycle left out.

  Scenario: Drop a T200 export, read its kinetics, and re-fit without its noisiest cycle
    Given user is logged in
    And simple mode is off
    And the package autostarts have completed
    And the workspace is empty
    # caption: Drop the T200 export onto Datagrok
    When user drops the "../files/demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt" file of the project onto empty workspace
    Then the "Example_T200_Chip1_Channel2 — Sensorgram" view should be current
    # caption: Crux fits the kinetics in the background
    And kinetics state should contain the text "1 of 1 analyte fitted"
    # caption: Open the Kinetics view
    When user clicks on the tab of the "Example_T200_Chip1_Channel2 — Kinetics" view
    # caption: One row per analyte, fitted 1:1 Langmuir
    Then the value of "Model" column in row 1 should be "1:1 Langmuir"
    # caption: ka, kd, KD and Rmax, with the measured and fitted curves in the Sensorgram cell
    And the table should have a column "KD (µg/mL)"
    # caption: Below it, the Cycles table: every injection and its fit
    And Cycles grid should be visible
    # caption: Back to the sensorgram
    When user clicks on the tab of the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    Then Fit Kinetics dialog should be visible
    # caption: Leave out cycle 15, the lowest-concentration and noisiest one
    When user unchecks "15" checkbox in Cycles input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    # caption: The fit runs again without it
    Then kinetics state should contain the text "1 of 1 analyte fitted"
    # caption: Open the re-fitted Kinetics view
    When user clicks on the tab of the "Example_T200_Chip1_Channel2 — Kinetics" view
    # caption: The analyte is now fitted over 7 cycles
    Then the value of "Cycles" column in row 1 should be "7"
    And the Home view is open again
