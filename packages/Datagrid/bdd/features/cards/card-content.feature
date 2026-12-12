@journey
Feature: What a card shows
  A card is a structure box (120 px), the ID under it and a 24 px line per configured line, in the column's own text
  (its format), coloured by the column's colour coding; a joined line shows its values side by side, "-" for an empty
  part; an empty value is an empty line. Hovered, a value shows its text in a tooltip only while its line cuts it, as
  does a cut ID; a molecule always shows its drawing, a fresh result's dot when it was published. The ID, centred,
  shows a copy icon over the line's end; a card without an ID a "-" saying there is no data; a result published in the
  last 7 days has a dot. The demo's values (files/demo/compounds.csv) and colour codings (pIC50 linear, Permeability
  categorical, LogD conditional) are the data. A curve id's image tooltip needs an image server (the curve image URL
  setting) and is left to the package tests (src/tests/curves-tests.ts, viewer-tests.ts).

  Background:
    Given user is logged in
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"

  Scenario: A card is its structure, its ID and a line per configured line
    Then the cards of Datagrid viewer should be 160 px wide and 408 px tall
    And card "CPD-104065" in Datagrid viewer should show a structure drawing
    And card "CPD-102458" in Datagrid viewer should show no structure drawing
    And the "IC50 [nM]" line of card "CPD-104065" in Datagrid viewer should read "94.6"
    And the "pIC50" line of card "CPD-104065" in Datagrid viewer should read "7.02"
    And the "Cell IC50 ± SD" line of card "CPD-104065" in Datagrid viewer should read "312/50"
    And the "Clint [µL/min/mg]" line of card "CPD-104065" in Datagrid viewer should read "81.0"
    And the "IC50 curve" line of card "CPD-104065" in Datagrid viewer should read "432379414"
    And the "Series" line of card "CPD-104065" in Datagrid viewer should read "Triazoles"

  Scenario: Qualified values keep their qualifier; empty values and empty parts of a joined line
    Then the "IC50 [nM]" line of card "CPD-102709" in Datagrid viewer should read ">10000"
    And the "Solubility [µM]" line of card "CPD-102709" in Datagrid viewer should read ">200"
    And the "hERG IC50 [µM]" line of card "CPD-102709" in Datagrid viewer should read ">30"
    And the "Species / Route" line of card "CPD-103207" in Datagrid viewer should read "Dog/IV"
    And the "Cell IC50 ± SD" line of card "CPD-106879" in Datagrid viewer should read "205/-"
    And the "Species / Route" line of card "CPD-104065" in Datagrid viewer should read "-/-"
    And the "hERG IC50 [µM]" line of card "CPD-106717" in Datagrid viewer should read ""
    And the "Clint [µL/min/mg]" line of card "CPD-106868" in Datagrid viewer should read ""

  Scenario: Values take the colours of their columns' colour coding
    Then the "Permeability" line of card "CPD-106879" in Datagrid viewer should be colored "#d62728"
    And the "Permeability" line of card "CPD-106868" in Datagrid viewer should be colored "#238123"
    And the "LogD" line of card "CPD-104037" in Datagrid viewer should be colored "#238123"
    And the "LogD" line of card "CPD-104065" in Datagrid viewer should be colored "#d62728"
    And the "LogD" line of card "CPD-102709" in Datagrid viewer should be colored "#1f77b4"
    And the "IC50 [nM]" line of card "CPD-104065" in Datagrid viewer should be in the default text color
    When user removes the coloring of "LogD" column
    Then the "LogD" line of card "CPD-104037" in Datagrid viewer should be in the default text color

  Scenario: A value shows its text in a tooltip only while its line cuts it; a cut ID too
    When user hovers over the "Cell IC50 ± SD" line of card "CPD-104065" in Datagrid viewer
    Then no tooltip should show
    When user hovers over the "IC50 [nM]" line of card "CPD-102709" in Datagrid viewer
    Then no tooltip should show
    When user hovers over the ID of card "CPD-102709" in Datagrid viewer
    Then no tooltip should show
    Given user sets "Card Width" property of Datagrid viewer to "40"
    When user hovers over the "IC50 [nM]" line of card "CPD-102709" in Datagrid viewer
    Then tooltip should have text ">10000"
    When user hovers over the ID of card "CPD-102709" in Datagrid viewer
    Then tooltip should have text "CPD-102709"
    And user sets "Card Width" property of Datagrid viewer to "160"

  Scenario: The ID copies on a click of its icon
    When user hovers over the ID of card "CPD-106868" in Datagrid viewer
    Then the card "CPD-106868" in Datagrid viewer should be outlined under the pointer
    And copy icon of "CPD-106868" Datagrid card should be visible
    When user clicks the copy icon of card "CPD-106868" in Datagrid viewer
    Then the clipboard should have text "CPD-106868"
    And the picked cards of Datagrid viewer should be ""

  Scenario: A result dated in the last seven days has a dot that says its date column and when
    Given user selects rows where "Id" is one of "CPD-104065, CPD-106642"
    Then the "IC50 [nM]" line of card "CPD-106642" in Datagrid viewer should show a freshness dot
    And the "IC50 [nM]" line of card "CPD-104065" in Datagrid viewer should show no freshness dot
    And the "pIC50" line of card "CPD-106642" in Datagrid viewer should show no freshness dot
    When user hovers over the freshness dot of the "IC50 [nM]" line of card "CPD-106642" in Datagrid viewer
    Then tooltip should contain text "IC50 Date:"
    And tooltip should contain text "days ago"

  Scenario: A card with no ID shows "-", which says there is no data
    Given user selects all rows
    When user hovers over the ID of card "-" in Datagrid viewer
    Then tooltip should have text "No data available"
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"

  Scenario: A label cut short shows its full text on hover, clear of the label under it
    Given user sets "Label Column Width" property of Datagrid viewer to "100"
    When user hovers over the "Clint [µL/min/mg]" label of Datagrid viewer
    Then tooltip should have text "Clint [µL/min/mg]"
    And tooltip should not overlap first "hERG IC50 [µM]" card label
    When user hovers over the "LogD" label of Datagrid viewer
    Then tooltip should be hidden
    And user sets "Label Column Width" property of Datagrid viewer to "260"

  Scenario: A molecule on a line is drawn in its tooltip
    Given user sets "Columns" property of Datagrid viewer to '[{"columns":["Primary Scaffold"]},{"columns":["IC50 [nM]"]}]'
    When user hovers over the "Primary Scaffold" line of card "CPD-104065" in Datagrid viewer
    Then the tooltip should show a structure drawing
