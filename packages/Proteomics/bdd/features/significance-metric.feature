Feature: Significance metric
  A Candidates report carries both Spectronaut's q-value and the raw p-value. Analyze >
  Significance Metric picks which one the analysis gates on; the Enrichment dialog's threshold
  its significant-protein count and the volcano's classes follow the choice.

  Fixture: fixtures/candidates-3-comparisons.tsv. Drug B / Vehicle has 11 significant proteins
  on the q-value and 18 on the raw p-value (seven up rows pass on p only).

  Background:
    Given user is logged in
    And the "fixtures/candidates-3-comparisons.tsv" file of the project is imported as Spectronaut Candidates
    Then the "rows shown" reading of volcano viewer should be 120
    When user adds a categorical filter on "Comparison (group1/group2)" keeping "Drug B / Vehicle"
    Then the "visible proteins" reading of volcano viewer should be 40
    And the "visible proteins: Enriched in Drug B" reading of volcano viewer should be 2

  Scenario: The q-value is the default
    When user picks "Proteomics > Analyze > Enrichment Analysis..." from the top menu
    Then "Enrichment Analysis" dialog should contain text "Q-value threshold"
    And "Enrichment Analysis" dialog should contain text "11 of 40 proteins are significant"

  Scenario: Switching to the raw p-value moves enrichment onto it
    When user picks "Proteomics > Analyze > Significance Metric..." from the top menu
    And user selects "P-value (raw)" in "Significance metric" input
    And user clicks on "OK" button in "Significance Metric" dialog
    Then the current table should have the "proteomics.volcano_metric" tag equal to "p-value"
    And the "visible proteins: Enriched in Drug B" reading of volcano viewer should be 9
    When user picks "Proteomics > Analyze > Enrichment Analysis..." from the top menu
    Then "Enrichment Analysis" dialog should contain text "P-value threshold"
    And "Enrichment Analysis" dialog should contain text "18 of 40 proteins are significant"
