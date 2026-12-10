@journey
Feature: Datagrid settings in the property grid
  The viewer's settings are its own properties in the platform's property grid, under Data, Layout, Format and
  Export, opened by the title bar's gear or the viewer menu's Properties...; each change applies to the cards at once.
  A font's size may be in any unit, and its lines grow with it (font size × 1.25, at least 24 px); under 6 px the
  default font is drawn instead. The property values, their bounds (1..500 px) and the package settings an empty
  property stands for are the package's tests (src/tests/settings-tests.ts, settings-viewer-tests.ts).

  Background:
    Given user is logged in
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"
    And the context panel is closed

  Scenario: The gear opens the viewer's properties, grouped as Data, Layout, Format and Export
    When user clicks on settings icon of Datagrid viewer
    Then the context panel should show "Datagrid"
    And the following elements should be visible:
      | Data category                     |
      | Layout category                   |
      | Format category                   |
      | Export category                   |
      | Structure property                |
      | Header property                   |
      | Columns property                  |
      | Mode property                     |
      | Auto Scroll To Current Row property |
    And Mode property should contain text "Cherry pick"

  Scenario: Mode "Select" turns every filtered row into a card, the selected ones marked
    Given user filters rows where "Series" is "Hydroxypiperidines"
    And the context panel is closed
    And user clicks on settings icon of Datagrid viewer
    When user selects "Select" in Mode property
    Then Datagrid viewer should show 45 cards
    And the cards marked as selected in Datagrid viewer should be "CPD-103304, CPD-103207, CPD-103170, CPD-102709"
    When user selects "Cherry pick" in Mode property
    Then Datagrid viewer should show the cards "CPD-103304, CPD-103207, CPD-103170, CPD-102709"
    And the picked cards of Datagrid viewer should be ""
    When user resets the filter
    Then Datagrid viewer should show 12 cards

  Scenario: The widths of the cards and of the label column apply at once
    Given the context panel is closed
    And user clicks on settings icon of Datagrid viewer
    And user expands Layout category
    When user enters "200" into Card Width property
    Then the cards of Datagrid viewer should be 200 px wide and 408 px tall
    When user enters "120" into Label Column Width property
    Then the label column of Datagrid viewer should be 120 px wide
    When user enters "160" into Card Width property
    And user enters "260" into Label Column Width property
    Then the cards of Datagrid viewer should be 160 px wide and 408 px tall
    And the label column of Datagrid viewer should be 260 px wide

  Scenario: The fonts of the IDs, the labels and the values are set apart
    Given the context panel is closed
    And user clicks on settings icon of Datagrid viewer
    And user expands Format category
    Then the IDs of Datagrid viewer should be drawn in "bold 12px Roboto"
    When user clicks on "Increase font size" icon in Header Font property
    And user clicks on "Increase font size" icon in Header Font property
    Then the IDs of Datagrid viewer should be drawn in "bold 14px Roboto"
    And the labels of Datagrid viewer should be drawn in "bold 12px Roboto"
    And the values of Datagrid viewer should be drawn in "bold 12px Roboto"
    When user sets "Header Font" property of Datagrid viewer to "bold 12px Roboto"
    Then the IDs of Datagrid viewer should be drawn in "bold 12px Roboto"
    When user sets "Value Font" property of Datagrid viewer to "bold 30pt Roboto"
    Then the values of Datagrid viewer should be drawn in "bold 40px Roboto"
    And the cards of Datagrid viewer should be 160 px wide and 694 px tall
    When user sets "Value Font" property of Datagrid viewer to "bold 4px Roboto"
    Then the values of Datagrid viewer should be drawn in "bold 12px Roboto"
    And the cards of Datagrid viewer should be 160 px wide and 408 px tall
    When user sets "Value Font" property of Datagrid viewer to "bold 12px Roboto"

  Scenario: The structure column offers only molecule columns; the scaffold draws where a compound has no structure
    Given the context panel is closed
    And user clicks on settings icon of Datagrid viewer
    Then card "CPD-102458" in Datagrid viewer should show no structure drawing
    And Structure property should offer the columns "Structure, Primary Scaffold"
    When user selects "Primary Scaffold" in Structure property
    Then card "CPD-102458" in Datagrid viewer should show a structure drawing
    When user selects "Structure" in Structure property
    Then card "CPD-102458" in Datagrid viewer should show no structure drawing

  Scenario: The header column names the cards and gives the label column its first label
    Given the context panel is closed
    And user clicks on settings icon of Datagrid viewer
    When user selects "Chemist" in Header property
    Then the labels of Datagrid viewer should start with "Chemist, IC50 [nM]"
    When user selects "Id" in Header property
    Then the labels of Datagrid viewer should start with "Id, IC50 [nM]"
    And the first cards of Datagrid viewer should be "CPD-106879, CPD-106868"

  Scenario: Properties... in the viewer menu makes it the context panel's object
    Given the context panel is closed
    When user right-clicks the card "CPD-106868" in Datagrid viewer
    And user picks "Properties..." from the open menu
    Then the context panel should show "Datagrid"
    And Mode property should be visible
