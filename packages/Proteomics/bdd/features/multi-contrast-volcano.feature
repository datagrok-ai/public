Feature: Multi-comparison Candidates volcano
  A Spectronaut Candidates export can stack several comparisons in one table, one row per protein
  per comparison. The volcano opens on all of them, and the Comparison filter narrows it: with one
  comparison left, the title, the legend and the Visible Proteins counter name that comparison;
  with several, the title counts them and the legend names every numerator against the shared
  denominator, so no single comparison is claimed for the mix.

  The fixture (fixtures/make-candidates.py) has three comparisons against Vehicle, 40 proteins
  each: Drug A 8 up / 4 down, Drug B 2 up / 9 down, Drug C 5 up / 5 down.

  Background:
    Given user is logged in
    And the "fixtures/candidates-3-comparisons.tsv" file of the project is imported as Spectronaut Candidates
    Then the "rows shown" reading of volcano viewer should be 120

  Scenario: Importing a multi-comparison file opens the volcano on every comparison
    Then "Title" property of volcano viewer should be "Volcano Plot: 3 comparisons"
    And the "visible proteins" reading of volcano viewer should be 120
    And the "Enriched in Drug A, Drug B, Drug C" item in the legend of volcano viewer should be colored "#ff00ff"
    And the "Enriched in Vehicle" item in the legend of volcano viewer should be colored "#00ffff"
    And the "visible proteins: Enriched in Drug A, Drug B, Drug C" reading of volcano viewer should be 15
    And the "visible proteins: Enriched in Vehicle" reading of volcano viewer should be 18
    And the filter panel should have a filter on "Comparison (group1/group2)" column
    And no error or warning balloon should have been shown

  Scenario: Filtering to one comparison names it in the title, the legend and the counter
    When user adds a categorical filter on "Comparison (group1/group2)" keeping "Drug B / Vehicle"
    Then "Title" property of volcano viewer should be "Volcano Plot: Drug B vs Vehicle"
    And the "rows shown" reading of volcano viewer should be 40
    And the "Enriched in Drug B" item in the legend of volcano viewer should be colored "#ff00ff"
    And the "Enriched in Vehicle" item in the legend of volcano viewer should be colored "#00ffff"
    And the "visible proteins: Enriched in Drug B" reading of volcano viewer should be 2
    And the "visible proteins: Enriched in Vehicle" reading of volcano viewer should be 9
    And the "visible proteins: Not significant" reading of volcano viewer should be 29

  Scenario: Switching to another comparison moves the title and the counts with it
    When user adds a categorical filter on "Comparison (group1/group2)" keeping "Drug B / Vehicle"
    And user adds a categorical filter on "Comparison (group1/group2)" keeping "Drug C / Vehicle"
    Then "Title" property of volcano viewer should be "Volcano Plot: Drug C vs Vehicle"
    And the "visible proteins: Enriched in Drug C" reading of volcano viewer should be 5
    And the "visible proteins: Enriched in Vehicle" reading of volcano viewer should be 5

  Scenario: With two comparisons left the title counts the two and the legend names both
    When user adds a categorical filter on "Comparison (group1/group2)" keeping "Drug A / Vehicle, Drug B / Vehicle"
    Then the "rows shown" reading of volcano viewer should be 80
    And "Title" property of volcano viewer should be "Volcano Plot: 2 comparisons"
    And the "Enriched in Drug A, Drug B" item in the legend of volcano viewer should be colored "#ff00ff"
    And the "visible proteins: Enriched in Drug A, Drug B" reading of volcano viewer should be 10
    And the "visible proteins: Enriched in Vehicle" reading of volcano viewer should be 13
    And the "visible proteins: Not significant" reading of volcano viewer should be 57

  Scenario: Back to one comparison after a mix restores its own labels
    When user adds a categorical filter on "Comparison (group1/group2)" keeping "Drug A / Vehicle, Drug B / Vehicle"
    And user adds a categorical filter on "Comparison (group1/group2)" keeping "Drug A / Vehicle"
    Then "Title" property of volcano viewer should be "Volcano Plot: Drug A vs Vehicle"
    And the "visible proteins: Enriched in Drug A" reading of volcano viewer should be 8
    And the "visible proteins: Enriched in Vehicle" reading of volcano viewer should be 4
