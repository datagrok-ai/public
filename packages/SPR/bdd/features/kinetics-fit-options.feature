@journey
Feature: Options of the Fit Kinetics dialog
  The dialog opens with what the import fitted with (the injection read off the export), and a re-fit
  with other options replaces the Kinetics view in place. Each scenario changes one option and claims
  what the user sees of it in the Kinetics and Cycles tables; the numbers themselves are the package
  tests' subject (SPR: Kinetics). The re-fits build on one another: the dialog keeps what the last one used.

  Scenario: The dialog opens with the options the import fitted with
    Given user is logged in
    And the package autostarts have completed
    When user drops the "../files/demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt" file of the project onto workspace view
    Then kinetics state should contain the text "1 of 1 analyte fitted"
    When user clicks on Fit Kinetics button
    Then Model input in Fit Kinetics dialog should have the value "1:1 Langmuir"
    And Fit input in Fit Kinetics dialog should have the value "Association and dissociation"
    And "Shared Rmax" input in Fit Kinetics dialog should be unchecked
    And "95% intervals" input in Fit Kinetics dialog should be checked
    And "Subtract blanks" input in Fit Kinetics dialog should be checked
    And "Injection start" input in Fit Kinetics dialog should have the value "0"
    And "Data end" input in Fit Kinetics dialog should have the value ""
    And Cycles input in Fit Kinetics dialog should contain the text "8 of 8"
    When user clicks on CANCEL button in Fit Kinetics dialog
    Then Fit Kinetics dialog should be absent

  Scenario: The injection end reads as the export gives it
    When user clicks on Fit Kinetics button
    Then "Injection end" input in Fit Kinetics dialog should have the value "180.14"
    When user clicks on CANCEL button in Fit Kinetics dialog
    Then Fit Kinetics dialog should be absent

  Scenario: No cycle selected keeps OK off and says so
    When user clicks on Fit Kinetics button
    And user unchecks all cycles checkbox
    Then OK button in Fit Kinetics dialog should be disabled
    And Fit Kinetics dialog should contain the text "Choose at least one cycle"
    When user checks "15" checkbox in Cycles input in Fit Kinetics dialog
    Then OK button in Fit Kinetics dialog should be enabled
    And Fit Kinetics dialog should not contain the text "Choose at least one cycle"
    When user clicks on CANCEL button in Fit Kinetics dialog
    Then Fit Kinetics dialog should be absent

  Scenario: Turning the 95% intervals off leaves them out of the table
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then "KD (µg/mL) 95% low" column should have no missing values
    And "KD (µg/mL) 95% high" column should have no missing values
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    And user unchecks "95% intervals" input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    Then kinetics state should contain the text "1 of 1 analyte fitted"
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then "KD (µg/mL) 95% low" column should have missing values
    And "KD (µg/mL) 95% high" column should have missing values
    And "KD (µg/mL)" column should have no missing values

  Scenario: Shared Rmax fits one Rmax for all the cycles of an analyte
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then the fitted cycles of the Cycles table should have different Rmax
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    And user checks "Shared Rmax" input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    Then kinetics state should contain the text "1 of 1 analyte fitted"
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then the fitted cycles of the Cycles table should have one Rmax

  Scenario: An excluded cycle stays in the Cycles table, marked excluded
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    And user unchecks "21" checkbox in Cycles input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    Then kinetics state should contain the text "7/8 cycles"
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then the "Status" column of the Cycles table should be "excluded" for cycles "21"
    And the "Status" column of the Cycles table should be "fitted" for cycles "15, 16, 17, 18, 19, 20, 22"

  Scenario: The re-fits replaced the Kinetics view, and the dialog reopens with what the last one used
    Then the open table views should be exactly "Example_T200_Chip1_Channel2 Sensorgram, Example_T200_Chip1_Channel2 Wide, Example_T200_Chip1_Channel2 Kinetics"
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    Then "95% intervals" input in Fit Kinetics dialog should be unchecked
    And "Shared Rmax" input in Fit Kinetics dialog should be checked
    And "21" checkbox in Cycles input in Fit Kinetics dialog should be unchecked
    And Cycles input in Fit Kinetics dialog should contain the text "7 of 8"
    When user clicks on CANCEL button in Fit Kinetics dialog
    Then Fit Kinetics dialog should be absent

  Scenario: A later injection start leaves the earlier rise out of the fit
    Then the "Rmax observed" cell of row 1 of table "Example_T200_Chip1_Channel2 Kinetics" should be displayed as "91.2"
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    And user enters "60" into "Injection start" input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    Then kinetics state should contain the text "1 of 1 analyte fitted"
    And the "Rmax observed" cell of row 1 of table "Example_T200_Chip1_Channel2 Kinetics" should be displayed as "51.7"

  Scenario: A data end soon after the injection leaves the off-rate undetermined
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then the value of "Status" column in row 1 should be "qc_warning"
    And "kd" column should have no missing values
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    And user enters "0" into "Injection start" input in Fit Kinetics dialog
    And user enters "190" into "Data end" input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    Then kinetics state should contain the text "1 of 1 analyte fitted"
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then the value of "Status" column in row 1 should be "koff_unidentifiable"
    And "kd" column should have missing values
    And "KD (µg/mL)" column should have missing values

  Scenario: Fitting the dissociation alone gives no association rate
    When user switches to the "Example_T200_Chip1_Channel2 — Sensorgram" view
    And user clicks on Fit Kinetics button
    And user clears "Data end" input in Fit Kinetics dialog
    And user selects "Dissociation only" in Fit input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    Then kinetics state should contain the text "1 of 1 analyte fitted"
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then "ka" column should have missing values

  # The fit has the rate, but the table shows it in a column of the engine's own name (k_off, no unit) and
  # leaves kd empty.
  @known-failure:127
  Scenario: Fitting the dissociation alone reports its off-rate as kd
    When user switches to the "Example_T200_Chip1_Channel2 — Kinetics" view
    Then "kd" column should have no missing values
