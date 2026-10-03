Feature: Differential Expression dialog
  The dialog picks the contrast (its hint says which way log2FC points), the method (the peptide
  count picker shows only for DEqMS) and the FDR correction: Benjamini–Hochberg by default, or
  Storey q-values (BH scaled by the estimated share of true nulls). Scenarios that run DE use the
  t-test, which runs in the browser; limma and DEqMS run R scripts, which package tests cover.

  Fixture: files/demo/spectronaut-hye-demo.tsv, the HYE benchmark report (mix A vs mix B).

  Background:
    Given user is logged in
    And the "../files/demo/spectronaut-hye-demo.tsv" file of the project is imported as a Spectronaut Report
    Then the current table should have the "proteomics.source" tag equal to "spectronaut"

  Scenario: Storey q-value is applied and recorded
    When user picks "Proteomics > Analyze > Differential Expression..." from the top menu
    And user selects "t-test" in "Method" input
    And user selects "Storey q-value" in "FDR method" input
    And user clicks on "OK" button in "Differential Expression" dialog
    Then the current table should have the "proteomics.fdr_method" tag equal to "Storey"
    And an info balloon containing "Adjusted p-values are Storey q-values" should have been shown

  Scenario: Benjamini–Hochberg stays the default
    When user picks "Proteomics > Analyze > Differential Expression..." from the top menu
    And user selects "t-test" in "Method" input
    And user clicks on "OK" button in "Differential Expression" dialog
    Then the current table should have the "proteomics.fdr_method" tag equal to "BH"

  Scenario: The peptide count picker shows only for DEqMS
    When user picks "Proteomics > Analyze > Differential Expression..." from the top menu
    Then "Peptide count column" input should be hidden
    When user selects "DEqMS" in "Method" input
    Then "Peptide count column" input should be visible
    When user selects "limma" in "Method" input
    Then "Peptide count column" input should be hidden

  Scenario: The fold-change hint follows the comparison
    When user picks "Proteomics > Analyze > Differential Expression..." from the top menu
    Then "Differential Expression" dialog should contain text "Positive log2FC = higher in HYE mix A"
    When user selects "HYE mix B vs HYE mix A" in "Comparison" input
    Then "Differential Expression" dialog should contain text "Positive log2FC = higher in HYE mix B"
