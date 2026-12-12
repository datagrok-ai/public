@guide
Feature: Interactive differential expression
  "How do I run differential expression on my proteomics report and see the volcano?"
  Differential expression (limma, or DEqMS when a peptide count column is picked) is solved in
  the browser, so the volcano opens as soon as OK is pressed; switching the significance metric
  in the Volcano Options redraws it on the raw p-value on the spot.

  Fixture: files/demo/spectronaut-hye-demo.tsv, the HYE benchmark report (mix A vs mix B).

  Scenario: Run differential expression and re-gate the volcano
    Given user is logged in
    And simple mode is off
    And the "../files/demo/spectronaut-hye-demo.tsv" file of the project is imported as a Spectronaut Report
    Then the current table should have the "proteomics.source" tag equal to "spectronaut"
    When user picks "Proteomics > Analyze > Differential Expression..." from the top menu
    And user selects "limma" in "Method" input
    And user clicks on "OK" button in "Differential Expression" dialog
    Then volcano viewer should become visible within 30 seconds
    And the current table should have the "proteomics.de_method" tag equal to "limma"
    And the "Enriched in HYE mix A" item in the legend of volcano viewer should be colored "#ff00ff"
    And volcano viewer should contain text "-Log10(Q-value)"
    When user picks "Proteomics > Visualize > Volcano Plot..." from the top menu
    And user selects "P-value (raw)" in "Significance metric" input
    And user clicks on "OK" button in "Volcano Options" dialog
    Then the current table should have the "proteomics.volcano_metric" tag equal to "p-value"
    And volcano viewer should contain text "-Log10(p-value)"
