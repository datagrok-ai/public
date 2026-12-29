@guide @demo @viewport:1920x1080
Feature: 1 · SPR in Datagrok
  Demo clip 1 of 3 (see INDEX.md). A dropped Biacore T200 export opens its raw curves, Crux fits the
  kinetics in the browser, and the two views are docked side by side.
  The data are synthetic: files/demo-data/antibody-panel.

  Scenario: Raw sensorgrams beside the results
    Drop a Biacore T200 export: raw curves open at once and the kinetics are fitted in the browser. Synthetic demo data.

    Given user is logged in
    And simple mode is off
    And the package autostarts have completed
    And the workspace is empty
    And the notification balloons are closed
    When user drops the "../files/demo-data/antibody-panel/Antibody_Panel_T200.txt" file of the project onto empty workspace
    Then the "Antibody_Panel_T200 — Sensorgram" view should be current
    And kinetics state should contain the text "5 of 5 analytes fitted, 3 with QC flags"
    Given the toolbox pane is hidden
    And the browse panel is closed
    And the context panel is closed
    And the Kinetics view shows every analyte, and its Cycles table starts at cycle 15
    When the video says "Five antibodies, thirty cycles, all the raw data" at the bottom
    And user drags the tab of the "Antibody_Panel_T200 — Kinetics" view to the right side of the "Antibody_Panel_T200 — Sensorgram" view
    Then the "Antibody_Panel_T200 — Kinetics" view should be docked right-of the "Antibody_Panel_T200 — Sensorgram" view
    Given the Kinetics view shows every analyte, and its Cycles table starts at cycle 15
    When the video says "Raw data and fitted ka, kd and KD, side by side" at the bottom
    And user clicks on the tab of the "Antibody_Panel_T200 — Sensorgram" view
    And user filters rows where "Analyte" is "mAb-03"
    Then 5046 rows should pass the filter
    When the video says "mAb-03 is flagged poor_fit. The raw data shows why: one curve collapses" at the bottom
    And the Home view is open again
