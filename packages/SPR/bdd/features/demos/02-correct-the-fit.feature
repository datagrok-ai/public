@guide @demo @viewport:1920x1080
Feature: 2 · SPR in Datagrok
  Demo clip 2 of 3 (see INDEX.md). An air bubble spoiled cycle 17 (mAb-03, 50 nM). Leaving it out in the Fit
  Kinetics dialog takes mAb-03 from poor_fit to ok, and its KD from 3.64 to 3.10 nM (3.2 was simulated).
  The data are synthetic: files/demo-data/antibody-panel.

  Scenario: Correct the fit
    An air bubble spoiled one injection of mAb-03. Leave that cycle out and fit again.

    Given user is logged in
    And simple mode is off
    And the package autostarts have completed
    And the workspace is empty
    And the notification balloons are closed
    And user drops the "../files/demo-data/antibody-panel/Antibody_Panel_T200.txt" file of the project onto empty workspace
    And kinetics state should contain the text "5 of 5 analytes fitted, 3 with QC flags"
    And the toolbox pane is hidden
    And the browse panel is closed
    And the context panel is closed
    And user drags the tab of the "Antibody_Panel_T200 — Kinetics" view to the right side of the "Antibody_Panel_T200 — Sensorgram" view
    And user clicks on the tab of the "Antibody_Panel_T200 — Sensorgram" view
    And user filters rows where "Analyte" is "mAb-03"
    And the Kinetics view shows every analyte, and its Cycles table starts at cycle 15
    Then the Kinetics table should give "mAb-03" the status "poor_fit" and a KD of "3.64" nM
    When the video says "Cycle 17: the measured curve (blue) leaves the fit (black)" at the bottom
    And user clicks on Fit Kinetics button
    Then Fit Kinetics dialog should be visible
    When user unchecks "17" checkbox in Cycles input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    Then kinetics state should contain the text "5 of 5 analytes fitted, 2 with QC flags, 24/30 cycles"
    When user drags the tab of the "Antibody_Panel_T200 — Kinetics" view to the right side of the "Antibody_Panel_T200 — Sensorgram" view
    Given the Kinetics view shows every analyte, and its Cycles table starts at cycle 15
    Then the Kinetics table should give "mAb-03" the status "ok" and a KD of "3.10" nM
    When the video says "mAb-03 is now ok: KD goes from 3.64 to 3.10 nM" at the bottom
    And the Home view is open again
