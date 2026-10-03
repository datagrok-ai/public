Feature: Differential expression with Storey q-values
  The Differential Expression dialog adjusts raw p-values by Benjamini–Hochberg or, on request,
  by Storey q-values (BH scaled by the estimated share of true nulls). The t-test runs in the
  browser; limma and DEqMS run R scripts, which a package test covers instead.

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
