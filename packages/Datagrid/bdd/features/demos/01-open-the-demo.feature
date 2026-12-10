@guide @demo
Feature: Datagrid · The demo
  A demo clip of the Datagrid showcase (features/demos, filmed with `grok-bdd guide`: the @demo tag leaves the set-up
  and the uncaptioned checks off camera). Browse > Apps > Demo > Cheminformatics > Compound cards opens 360 invented
  compounds; the selected rows show as cards beside the grid. Nothing is written to the server.

  Scenario: Open the Compound cards demo
    The selected compounds become cards: structure, ID and the chosen columns.

    Given user is logged in
    And simple mode is off
    And the "Tutorials" package is installed
    And the browse panel is open
    And Apps tree node inside browse tree is expanded
    And Apps---Demo tree node inside browse tree is expanded
    And user listens for "demo-loaded" custom event
    When user expands Apps---Demo---Cheminformatics tree node inside browse tree
    And user clicks on Apps---Demo---Cheminformatics---Compound-cards tree node inside browse tree
    Then the "demo-loaded" custom event should have fired with path "Cheminformatics | Compound cards"
    And Datagrid viewer should show 12 cards
    When the video says "The selected compounds become cards beside the grid"
    And user hovers over the freshness dot of the "IC50 [nM]" line of card "CPD-106836" in Datagrid viewer
    # caption: A result from the last seven days has a dot that says when
    Then tooltip should contain text "IC50 Date:"
    And no errors should have been logged
