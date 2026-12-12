Feature: Enrichment follows the filtered comparison
  On a multi-comparison Candidates file the Enrichment dialog queries the rows the Comparison
  filter leaves (one comparison's proteins), against a background of every detected gene. With
  several comparisons left it says their genes are pooled. Only the dialog is checked: running
  the enrichment calls g:Profiler, which a package test covers instead.

  Fixture: fixtures/candidates-3-comparisons.tsv (Drug A 12 significant, Drug B 11, Drug C 10).

  Background:
    Given user is logged in
    And the "fixtures/candidates-3-comparisons.tsv" file of the project is imported as Spectronaut Candidates
    Then the "rows shown" reading of volcano viewer should be 120

  Scenario: One comparison filtered in: the dialog queries its rows only
    When user adds a categorical filter on "Comparison (group1/group2)" keeping "Drug B / Vehicle"
    And user picks "Proteomics > Analyze > Enrichment Analysis..." from the top menu
    Then "Enrichment Analysis" dialog should contain text "Querying the 40 filtered rows (Drug B / Vehicle)"
    And "Enrichment Analysis" dialog should contain text "11 of 40 proteins are significant"
    And "Enrichment Analysis" dialog should not contain text "pooled"

  Scenario: Several comparisons in the query: the dialog warns that their genes are pooled
    When user adds a categorical filter on "Comparison (group1/group2)" keeping "Drug A / Vehicle, Drug C / Vehicle"
    And user picks "Proteomics > Analyze > Enrichment Analysis..." from the top menu
    Then "Enrichment Analysis" dialog should contain text "Querying the 80 filtered rows"
    And "Enrichment Analysis" dialog should contain text "2 comparisons are in the query and their genes are pooled"
    And "Enrichment Analysis" dialog should contain text "22 of 80 proteins are significant"
