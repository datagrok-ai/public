@journey
Feature: Kinetics after import
  A Biacore T200 export is aligned at the injection, so dropping one opens the sensorgram at once and
  fits every analyte's concentration series in the background (Crux, in a worker); the Kinetics view
  appears when the fit is done, each analyte's cycles drawn measured and fitted in its Sensorgram cell
  (Curves). The Fit Kinetics dialog re-fits with another model, and keeps OK off while the injection
  window cannot be fitted. The numbers the fit computes are the package tests' subject (SPR:
  Kinetics); these scenarios claim what the user sees.

  Scenario: Dropping a T200 export fits its kinetics without blocking the sensorgram
    Given user is logged in
    And the package autostarts have completed
    When user drops the "../files/demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt" file of the project onto workspace view
    Then the "Example_T200_Chip1_Channel2 — Sensorgram" view should be current
    And the sensorgram should be colored by "Concentration" on a logarithmic scale
    And kinetics state should contain the text "1 of 1 analyte fitted"
    And the open table views should be exactly "Example_T200_Chip1_Channel2 Sensorgram, Example_T200_Chip1_Channel2 Wide, Example_T200_Chip1_Channel2 Kinetics"
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then the table should have 1 row
    And the value of "Analyte" column in row 1 should be "AE.A244"
    And the value of "Cycles" column in row 1 should be "8"
    And "Sensorgram" column should have semantic type "fit"
    And the "Status" column of the Cycles table should be "fitted" for cycles "15, 16, 17, 18, 19, 20, 21, 22"

  Scenario: The Fit Kinetics dialog re-fits with another model
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    Then Fit Kinetics dialog should be visible
    When user selects "1:1 with mass transport" in Model input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    Then kinetics state should contain the text "analyte fitted"
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then the value of "Model" column in row 1 should be "1:1 with mass transport"

  Scenario: The dialog keeps OK off while the injection ends before it starts
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    And user enters "-5" into "Injection end" input in Fit Kinetics dialog
    Then OK button in Fit Kinetics dialog should be disabled
    And Fit Kinetics dialog should contain the text "The injection must end after it starts"
    When user enters "180" into "Injection end" input in Fit Kinetics dialog
    Then OK button in Fit Kinetics dialog should be enabled
    When user clicks on CANCEL button in Fit Kinetics dialog
    Then Fit Kinetics dialog should be absent

  Scenario: The disabled OK button says why it is off
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    And user enters "-5" into "Injection end" input in Fit Kinetics dialog
    Then OK button in Fit Kinetics dialog should be disabled because "The injection must end after it starts"
