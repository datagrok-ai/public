@guide @demo @viewport:1920x1080
Feature: 3 · SPR in Datagrok
  Demo clip 3 of 3 (see INDEX.md). mAb-04 has two classes of site. The model is chosen for the whole run, so
  the other antibodies fail under it or gain a spurious second site: the clip says to read those from the 1:1 fit.
  The data are synthetic: files/demo-data/antibody-panel.

  Scenario: Try another binding model
    mAb-04 does not follow a 1:1 model. Fit it with two binding sites instead.

    Given user is logged in
    And simple mode is off
    And the package autostarts have completed
    And the workspace is empty
    And the notification balloons are closed
    And user drops the "../files/demo-data/antibody-panel/Antibody_Panel_T200.txt" file of the project onto empty workspace
    And kinetics state should contain the text "5 of 5 analytes fitted, 3 with QC flags"
    And user clicks on Fit Kinetics button
    And user unchecks "17" checkbox in Cycles input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    And kinetics state should contain the text "24/30 cycles"
    And the toolbox pane is hidden
    And the browse panel is closed
    And the context panel is closed
    And user filters rows where "Analyte" is "mAb-04"
    When the video says "mAb-04: a fast and a slow dissociation in the raw data" at the bottom
    And user clicks on Fit Kinetics button
    And user selects "Heterogeneous ligand" in Model input in Fit Kinetics dialog
    And user clicks on OK button in Fit Kinetics dialog
    Then kinetics state should contain the text "2 of 5 analytes fitted"
    When user clicks on the tab of the "Antibody_Panel_T200 — Kinetics" view
    Given the Kinetics view shows every analyte, and its Cycles table starts at cycle 20
    Then the value of "Status" column in row 4 should be "ok"
    When the video says "mAb-04 now fits two sites. The model applies to the whole run, so judge the other antibodies by their 1:1 fits" at the bottom
    And the Home view is open again
