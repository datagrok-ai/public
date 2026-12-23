@journey
Feature: The cards' context menu: counts, PowerPoint, Extract to new table, Deselect picked rows
  A right-click anywhere on the cards opens the platform's viewer menu with the cards' items first: what concerns the
  picked cards counts them and is off, saying why, while none is picked; the platform's own items (Pick Up / Apply,
  General, Properties...) follow. Escape closes the menu and nothing else. Export to PowerPoint downloads
  Datagrid.pptx (its slides are src/tests/export-tests.ts; past 1000 cards it asks first: limits-and-empty.feature);
  Extract to new table opens the picked cards, or all of them, as a new table in a view of its own, named
  "<table> (picked)" or "<table> (cards)", with every column of the viewer's table and its rows in card order (types,
  tags and colours: src/tests/menu-tests.ts); Deselect picked rows (Cherry pick only) deselects them in the table, so
  their cards go. Order by, Reset order and the moves are sort-and-order.feature's, drags drag-and-drop.feature's,
  Properties... property-grid.feature's.

  Background:
    Given user is logged in
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"

  Scenario: The menu counts the cards and the picked ones
    When user right-clicks the card "CPD-106868" in Datagrid viewer
    Then the open menu should list "Export all to PowerPoint (12)" as enabled
    And the open menu should list "Extract all to new table (12)" as enabled
    And the open menu should list "Export picked to PowerPoint" as disabled
    And the open menu should list "Extract picked to new table" as disabled
    And the open menu should list "Deselect picked rows" as disabled
    And the open menu should list "Deselect picked rows" above "Pick Up / Apply"
    And the open menu should list "Properties..."
    When user presses Escape
    Then Datagrid viewer should show 12 cards
    When user clicks the card "CPD-102709" in Datagrid viewer
    And user clicks the card "CPD-106868" in Datagrid viewer holding Control
    And user right-clicks the card "CPD-106868" in Datagrid viewer
    Then the open menu should list "Export picked to PowerPoint (2)" as enabled
    And the open menu should list "Extract picked to new table (2)" as enabled
    And the open menu should list "Deselect picked rows (2)" as enabled
    And the open menu should list "Move to top" as enabled
    When user presses Escape
    Then 12 rows should be selected

  Scenario: Extract opens the picked cards as a new table in a view of its own, in card order, every column kept
    # sorted by IC50 descending, CPD-102709 (>10000) comes before CPD-106868, the other way round from the table
    When user double-clicks the "IC50 [nM]" label of Datagrid viewer
    And user double-clicks the "IC50 [nM]" label of Datagrid viewer
    And user right-clicks the card "CPD-106868" in Datagrid viewer
    And user picks "Extract picked to new table (2)" from the open menu
    Then the current view should show table "Compounds (picked)"
    And the "Id" column of table "Compounds (picked)" should read "CPD-102709, CPD-106868"
    And table "Compounds (picked)" should have the columns of table "Compounds"
    When user switches to the "Compounds" table view

  Scenario: Extract all opens every card as a new table, in card order
    Given user switches to the "Compounds" table view
    When user right-clicks the card "CPD-106868" in Datagrid viewer
    And user picks "Extract all to new table (12)" from the open menu
    Then the current view should show table "Compounds (cards)"
    And table "Compounds (cards)" should have 12 rows
    And the "Id" column of table "Compounds (cards)" should read "CPD-104037, CPD-102709, CPD-102458, CPD-103304, CPD-103207, CPD-103170, CPD-104025, CPD-104065, CPD-106879, CPD-106868, CPD-106717, CPD-106429"
    And table "Compounds (cards)" should have the columns of table "Compounds"
    When user switches to the "Compounds" table view
    And user clicks on reset order button of Datagrid viewer

  Scenario: Export to PowerPoint downloads Datagrid.pptx, all the cards or the picked ones
    Given user switches to the "Compounds" table view
    And user watches downloads
    And user watches the task bar
    When user right-clicks the card "CPD-106868" in Datagrid viewer
    And user picks "Export all to PowerPoint (12)" from the open menu
    Then a file "Datagrid.pptx" should have been downloaded
    And the task bar should have finished "Exporting to PowerPoint"
    When user right-clicks the card "CPD-106868" in Datagrid viewer
    And user picks "Export picked to PowerPoint (2)" from the open menu
    Then a file "Datagrid.pptx" should have been downloaded

  Scenario: Deselect picked rows deselects them, so their cards go
    Given user switches to the "Compounds" table view
    When user right-clicks the card "CPD-106868" in Datagrid viewer
    And user picks "Deselect picked rows (2)" from the open menu
    Then 10 rows should be selected
    And Datagrid viewer should show the cards "CPD-106879, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102458"
    And the picked cards of Datagrid viewer should be ""
    When user right-clicks the card "CPD-106879" in Datagrid viewer
    Then the open menu should list "Deselect picked rows" as disabled
    When user presses Escape
