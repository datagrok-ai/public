Feature: Importing from the main menu
  The importers live in the main (left-bar) menu, the one entry point with no table open. A
  Candidates import opens the protein table with the volcano and, for a file with several
  comparisons, the Comparison filter.

  Scenario: Spectronaut Candidates from the main menu opens the volcano and the Comparison filter
    Given user is logged in
    And the package autostarts have completed
    When user clicks on main menu icon
    Then Proteomics group of the main menu should be visible
    When user picks "Proteomics > Import > Spectronaut Candidates..." from the open menu and chooses the "fixtures/candidates-3-comparisons.tsv" file of the project
    Then the "rows shown" reading of volcano viewer should be 120
    And the filter panel should have a filter on "Comparison (group1/group2)" column
    And no error or warning balloon should have been shown
