Feature: The Compound cards demo
  Browse > Apps > Demo > Cheminformatics > Compound cards runs Datagrid:datagridDemo: 360 invented compounds
  (structures from the SPGI demo set, newest first) as the table Compounds, the four newest IC50 results and the first
  four Triazoles and Hydroxypiperidines selected, and a Datagrid viewer beside the grid showing eleven columns on its
  cards, among them two joined ones and a curve id left out of PowerPoint. The Tutorials demo app says when the demo has run (the
  `demo-loaded` event, with the demo's path). The demo's tags and dates are src/tests/demo-tests.ts'. The other
  features open the demo through its function and select the rows they need.

  Scenario: The demo opens from the demo app with its twelve selected compounds as cards
    Given user is logged in
    And the browse panel is open
    And the "Tutorials" package is installed
    And Apps tree node inside browse tree is expanded
    And Apps---Demo tree node inside browse tree is expanded
    And Apps---Demo---Cheminformatics tree node inside browse tree is expanded
    And user listens for "demo-loaded" custom event
    When user clicks on Apps---Demo---Cheminformatics---Compound-cards tree node inside browse tree
    Then the "demo-loaded" custom event should have fired with path "Cheminformatics | Compound cards"
    And the table should have 360 rows
    And 12 rows should be selected
    And Datagrid viewer should show the cards "CPD-106836, CPD-106803, CPD-106721, CPD-106624, CPD-104065, CPD-104037, CPD-104025, CPD-103994, CPD-103304, CPD-103207, CPD-103177, CPD-103170"
    And the labels of Datagrid viewer should be "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"
    And the "IC50 [nM]" line of card "CPD-106836" in Datagrid viewer should show a freshness dot
    # the grid draws the curve ids too, as text
    When user scrolls the grid to the "IC50 Curve ID" column
    Then no errors should have been logged
    And no error or warning balloon should have been shown
