@journey @viewers @realizes:viewers.forms
Feature: Forms viewer renderers, renderer size and the twenty-field cap
  A column with a semantic type and a cell renderer is drawn on a canvas inside the card instead of
  in an input, and the canvas is sized by the Renderer Size property. On spgi-100 `Structure` and
  `Core` carry Molecule; `Primary Series Name` is a plain string next to them, which is how "two
  molecular canvases per card" is claimed without counting DOM nodes.
  The Renderer Size ladder is claimed as monotone growth: large is bigger than normal and normal
  bigger than small, not the product's own sizing formula retyped in the test.
  The twenty-field cap is silent: spgi-100 has far more than twenty columns and the viewer takes
  the first twenty in table order with no message and no balloon.
  A substructure filter drawn on the Structure card of the filter panel drives the cards as any
  filter does (GROK-18814): of four selected rows, the two whose structure holds a pyridine keep
  their cards, each with its molecule canvas, and the other two lose theirs. The molecules and the
  filter card are Chem's: a stand without the Chem package skips the feature.
  The last scenario is the fit renderer on curves.csv, where the semantic type promotes Renderer
  Size to `normal` without anyone setting it.
  Cards are read by position: card 1 is the current row's, card 2 the mouse-over card (blank while
  nothing is hovered), and the selected rows follow from card 3 in table order. What a renderer draws
  inside its canvas is the Chem and Curves package tests', not a claim here.
  Moved from UsageAnalysis `viewers/forms` (BDD round 13 Dec 2026), which tested this viewer a second
  time; the record cards are read through `record of card <n>` and `<COL> of card <n>`.

  Background:
    Given user is logged in
    And the "Chem" package is installed
    And the molecule sketcher is "OpenChemLib"
    And user opens spgi dataset
    And user adds a forms viewer
    And user makes row 1 current
    Then forms viewer should be visible
    And "Structure" column should have semantic type "Molecule"
    And "Core" column should have semantic type "Molecule"

  Scenario: The field set stops at twenty columns, in table order, with no message
    Then the "fields shown" reading of forms viewer should be 20
    And the "fields" reading of forms viewer should be "Id, Structure, CAST Idea ID, Last Published Date, Chemist, Lab Notebook, Stereo Category, Series, Scaffold Names, Primary Series Name, Primary Scaffold Name, Has Unlabeled R-Groups, Core, R1, R2, R3, R100, R101, Chemical Space X, Chemical Space Y"
    And the "fields" and "header labels" readings of forms viewer should be the same
    And no error or warning balloon should have been shown
    And no errors should have been logged

  Scenario: A molecule column is drawn on a canvas and a plain string is not
    When user sets "fieldsColumnNames" property of forms viewer to "Structure, Core, Primary Series Name"
    Then the "field kind of Structure" reading of forms viewer should be "canvas"
    And the "field kind of Core" reading of forms viewer should be "canvas"
    And the "field kind of Primary Series Name" reading of forms viewer should be "input"
    And the "Structure of card 1" reading of forms viewer should be "canvas"
    And the "Primary Series Name of card 1" reading of forms viewer should be "Pyrrolidines"
    And forms viewer should have a "field Structure of card 1" area
    And no errors should have been logged

  Scenario: Renderer Size grows the canvas from small through normal to large
    Then "rendererSize" property of forms viewer should be "small"
    And the "width of Structure of card 1" reading of forms viewer should be at least 1
    When user sets "rendererSize" property of forms viewer to "normal"
    Then the "width of Structure of card 1" reading of forms viewer should be higher than before
    And the "height of Structure of card 1" reading of forms viewer should be higher than before
    When user sets "rendererSize" property of forms viewer to "large"
    Then the "width of Structure of card 1" reading of forms viewer should be higher than before
    And the "height of Structure of card 1" reading of forms viewer should be higher than before
    And the "field kind of Structure" reading of forms viewer should be "canvas"
    When user sets "rendererSize" property of forms viewer to "small"
    Then the "width of Structure of card 1" reading of forms viewer should be lower than before
    And the "height of Structure of card 1" reading of forms viewer should be lower than before
    And no errors should have been logged

  Scenario: Every card of a selection carries its own molecule canvas, and a filter keeps the cards of the rows it keeps
    # Three rows: the card list is virtual, so a selection larger than the strip leaves cards out of the DOM.
    # Rows 1 and 2 are Pyrrolidines, row 8 is Triazoles, so the filter takes row 8's card away.
    When user sets "fieldsColumnNames" property of forms viewer to "Structure, Core, Primary Series Name"
    And user sets "rendererSize" property of forms viewer to "normal"
    And user selects rows where "Id" is one of "CAST-634783, CAST-634784, CAST-634790"
    Then 3 rows should be selected
    And the "cards" reading of forms viewer should be 5
    And the "record of card 3" reading of forms viewer should be "1"
    And the "record of card 4" reading of forms viewer should be "2"
    And the "record of card 5" reading of forms viewer should be "8"
    And the "Structure of card 3" reading of forms viewer should be "canvas"
    And the "Structure of card 5" reading of forms viewer should be "canvas"
    And the "Core of card 4" reading of forms viewer should be "canvas"
    When user adds a categorical filter on "Primary Series Name" keeping "Pyrrolidines"
    Then 21 rows should pass the filter
    And the "cards" reading of forms viewer should be 4
    And the "record of card 3" reading of forms viewer should be "1"
    And the "record of card 4" reading of forms viewer should be "2"
    And the "Structure of card 4" reading of forms viewer should be "canvas"
    And the "Primary Series Name of card 3" reading of forms viewer should be "Pyrrolidines"
    When user hovers over "Primary Series Name" filter card
    And user clicks on close of "Primary Series Name" filter card
    And user clears the row selection
    Then 100 rows should pass the filter
    And no errors should have been logged

  @GROK-18814
  Scenario: A substructure filter on the Structure card keeps the cards of the selected rows that hold it
    When user sets "fieldsColumnNames" property of forms viewer to "Structure, Core, Primary Series Name"
    And user selects rows where "Id" is one of "CAST-634790, CAST-634791, CAST-634802, CAST-634803"
    Then the "cards" reading of forms viewer should be 6
    And the "record of card 3" reading of forms viewer should be "8"
    And the "record of card 6" reading of forms viewer should be "21"
    When user opens the filter panel
    And user adds a card for "Structure" to the filter panel
    And user clicks on "Sketch" text in "Structure" filter card
    Then sketcher dialog should be visible
    When user types "c1ccncc1" into molecule input of sketcher dialog
    And user presses Enter in molecule input of sketcher dialog
    And user clicks on OK button in sketcher dialog
    Then 17 rows should pass the filter
    And the "cards" reading of forms viewer should be 4
    And the "record of card 3" reading of forms viewer should be "9"
    And the "record of card 4" reading of forms viewer should be "21"
    And the "Structure of card 3" reading of forms viewer should be "canvas"
    And the "Core of card 4" reading of forms viewer should be "canvas"
    When user hovers over "Structure" filter card
    And user clicks on close of "Structure" filter card
    And user clears the row selection
    Then 100 rows should pass the filter
    And no errors should have been logged

  Scenario: A fit column promotes Renderer Size to normal without anyone setting it
    Given user closes all views
    And user opens curves dataset
    And user adds a forms viewer with:
      | fieldsColumnNames | smiles, multiple prefit |
    And user makes row 1 current
    Then forms viewer should be visible
    And "multiple prefit" column should have semantic type "fit"
    And "rendererSize" property of forms viewer should be "normal"
    And the "field kind of multiple prefit" reading of forms viewer should be "canvas"
    And the "field kind of smiles" reading of forms viewer should be "canvas"
    And the "multiple prefit of card 1" reading of forms viewer should be "canvas"
    And the "width of multiple prefit of card 1" reading of forms viewer should be 200
    And the "height of multiple prefit of card 1" reading of forms viewer should be 100
    And no errors should have been logged
