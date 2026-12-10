Feature: The Columns dialog: the lines of the cards
  The "…" of the Columns property opens the Columns dialog over the viewer's lines. "Find and add columns" lists the
  columns on a click and finds them by name or by their group (the value of the column group tag, under headings;
  the demo tags its columns with `group`; a column without a value is "Other"), adding each pick as a line and keeping
  the query; a line is dragged by its grip to another place, or dropped onto another line to join them (its columns
  side by side, in its place), and a joined line splits back in its members' order (asking first when its label was
  typed over); a label is typed over and restored (asking first); the − removes a line (asking first for a joined one),
  the focus moving to the − of the next line; the Export check leaves a line out of PowerPoint; the count is of
  columns. Every question is modal over the dialog and closes with it. The focus stays in the dialog through a split,
  a removal and a restore, so Escape still reaches it. A viewer has one Columns dialog: its "…" again brings the open
  one to the front. OK writes the lines once; CANCEL and Escape write nothing. "Use the table's defaults" and a picker
  without groups are the package's tests (src/tests/columns-dialog-tests.ts), as are the line rules (labels, joins,
  what is stored: settings-tests.ts).

  Background:
    Given user is logged in
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"
    And the context panel is closed
    And user clicks on settings icon of Datagrid viewer

  Scenario: The picker lists the columns under their groups; a pick adds a line
    When user clicks on ellipsis of Columns property
    Then Columns dialog should be visible
    And the lines of the Columns dialog should be "IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"
    And Columns dialog should contain text "Columns (13)"
    When user types "e" into "Find and add columns" typeahead
    Then the column picker should list:
      | ADMET    | Selectivity                             |
      | Compound | Structure, Project, Chemist, Registered |
      | Potency  | IC50 Date                               |
    When user types "compound" into "Find and add columns" typeahead
    Then the column picker should list:
      | Compound | Id, Structure, Primary Scaffold, Project, Chemist, Registered |
    When user clicks on "Chemist" option
    Then the lines of the Columns dialog should be "IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series, Chemist"
    And Columns dialog should contain text "Columns (14)"
    And "Find and add columns" typeahead should have value "compound"
    And the column picker should list:
      | Compound | Id, Structure, Primary Scaffold, Project, Registered |
    When user clears "Find and add columns" typeahead
    And user clicks on OK button in Columns dialog
    Then Columns dialog should be absent
    And the labels of Datagrid viewer should be "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series, Chemist"
    And the "Chemist" line of card "CPD-104065" in Datagrid viewer should read "Elin Starkweather"

  Scenario: OK right after a pick writes the new line
    When user clicks on ellipsis of Columns property
    And user types "chem" into "Find and add columns" typeahead
    And user clicks on "Chemist" option
    And user clicks on OK button in Columns dialog
    Then Columns dialog should be absent
    And the labels of Datagrid viewer should be "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series, Chemist"

  Scenario: A line dragged to another place moves there
    When user clicks on ellipsis of Columns property
    And user drags the "Series" line above the "IC50 [nM]" line
    Then the lines of the Columns dialog should be "Series, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve"
    When user clicks on OK button in Columns dialog
    Then the labels of Datagrid viewer should be "Id, Series, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve"

  Scenario: A line dropped onto another joins it; the joined line splits back in its members' order
    When user clicks on ellipsis of Columns property
    And user drops the "LogD" line onto the "pIC50" line
    Then the lines of the Columns dialog should be "IC50 [nM], LogD / pIC50, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"
    And Columns dialog should contain text "Columns (13)"
    When user clicks on OK button in Columns dialog
    Then the "LogD / pIC50" line of card "CPD-104065" in Datagrid viewer should read "3.65/7.02"
    When user clicks on ellipsis of Columns property
    And user picks "Split" from the actions of the "LogD / pIC50" line
    Then the lines of the Columns dialog should be "IC50 [nM], LogD, pIC50, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"
    When user picks "Join with > IC50 [nM]" from the actions of the "Series" line
    Then the lines of the Columns dialog should be "Series / IC50 [nM], LogD, pIC50, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve"
    When user opens the actions of the "LogD" line
    Then "Split" menu item should be disabled because "Only a joined line splits"
    When user presses Escape
    And user clicks on OK button in Columns dialog
    Then the labels of Datagrid viewer should be "Id, Series / IC50 [nM], LogD, pIC50, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve"
    And the "Series / IC50 [nM]" line of card "CPD-102709" in Datagrid viewer should read "Hydroxypiperidines/>10000"

  Scenario: A label typed over shows on the cards; restoring the original one asks first
    When user clicks on ellipsis of Columns property
    And user renames the "Series" line to "Chemical series"
    And user clicks on OK button in Columns dialog
    Then the labels of Datagrid viewer should start with "Id, IC50 [nM]"
    And the "Chemical series" line of card "CPD-104065" in Datagrid viewer should read "Triazoles"
    When user clicks on ellipsis of Columns property
    And user opens the actions of the "LogD" line
    Then "Restore original label" menu item should be disabled because "The label is the original one"
    When user presses Escape
    And user picks "Restore original label" from the actions of the "Chemical series" line
    Then Restore original label dialog should contain text 'Replace "Chemical series" with "Series"?'
    When user clicks on Restore button in Restore original label dialog
    Then the lines of the Columns dialog should be "IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"
    When user renames the "LogD" line to ""
    Then OK button in Columns dialog should be disabled
    When user renames the "" line to "LogD"
    And user clicks on OK button in Columns dialog
    Then the labels of Datagrid viewer should be "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"

  Scenario: The − removes a line at once, a joined line only once confirmed; a click on the picker lists the columns, Backspace there removes nothing
    When user clicks on ellipsis of Columns property
    And user removes the "Permeability" line
    Then the lines of the Columns dialog should be "IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Species / Route, IC50 curve, Series"
    And the focus should be on the remove button of the "Species / Route" line
    When user removes the "Species / Route" line
    Then Remove line dialog should contain text 'Remove "Species / Route"?'
    When user clicks on CANCEL button in Remove line dialog
    Then the lines of the Columns dialog should be "IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Species / Route, IC50 curve, Series"
    When user removes the "Species / Route" line
    And user clicks on Remove button in Remove line dialog
    Then the lines of the Columns dialog should be "IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], IC50 curve, Series"
    And Columns dialog should contain text "Columns (10)"
    When user clicks on "Find and add columns" typeahead
    Then the column picker should list:
      | ADMET    | Permeability, Selectivity                                     |
      | Compound | Id, Structure, Primary Scaffold, Project, Chemist, Registered |
      | In vivo  | Species, Route                                                |
      | Potency  | IC50 Date                                                     |
    When user presses Backspace
    Then the lines of the Columns dialog should be "IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], IC50 curve, Series"
    When user clicks on OK button in Columns dialog
    Then the labels of Datagrid viewer should be "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], IC50 curve, Series"

  Scenario: The focus stays in the dialog through a split, a removal and a restore; Escape then closes it and writes nothing
    When user clicks on ellipsis of Columns property
    And user drops the "LogD" line onto the "pIC50" line
    And user picks "Split" from the actions of the "LogD / pIC50" line
    Then the lines of the Columns dialog should be "IC50 [nM], LogD, pIC50, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"
    And the focus should be on the "LogD" line
    When user removes the "Clint [µL/min/mg]" line
    Then the focus should be on the remove button of the "hERG IC50 [µM]" line
    When user renames the "Series" line to "Chemical series"
    And user picks "Restore original label" from the actions of the "Chemical series" line
    And user clicks on Restore button in Restore original label dialog
    Then the lines of the Columns dialog should be "IC50 [nM], LogD, pIC50, Cell IC50 ± SD, Solubility [µM], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"
    And the focus should be in the Columns dialog
    When user presses Escape where the focus is
    Then Columns dialog should be absent
    And the labels of Datagrid viewer should be "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"

  Scenario: A renamed joined line splits only once confirmed
    When user clicks on ellipsis of Columns property
    And user drops the "LogD" line onto the "pIC50" line
    And user renames the "LogD / pIC50" line to "Pair"
    And user picks "Split" from the actions of the "Pair" line
    Then Split line dialog should contain text 'Split "Pair" into its columns?'
    When user clicks on CANCEL button in Split line dialog
    Then the lines of the Columns dialog should be "IC50 [nM], Pair, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"
    When user picks "Split" from the actions of the "Pair" line
    And user clicks on Split button in Split line dialog
    Then the lines of the Columns dialog should be "IC50 [nM], LogD, pIC50, Cell IC50 ± SD, Solubility [µM], Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"
    And the focus should be on the "LogD" line
    When user clicks on CANCEL button in Columns dialog
    Then Columns dialog should be absent

  Scenario: A viewer has one Columns dialog: its "..." again brings the open one to the front
    When user right-clicks the card "CPD-106868" in Datagrid viewer
    And user picks "Order by..." from the open menu
    Then Order by dialog should be visible
    When user clicks on ellipsis of Columns property
    Then the dialog titled "Columns" should be in front
    When user drags title of Columns dialog by -500 and 0 pixels
    And user clicks on title of Order by dialog
    Then the dialog titled "Order by" should be in front
    When user clicks on ellipsis of Columns property
    Then 1 Columns dialog should be open
    And the dialog titled "Columns" should be in front
    And the focus should be in the Columns dialog
    When user clicks on CANCEL button in Columns dialog
    And user clicks on CANCEL button in Order by dialog
    Then Columns dialog should be absent
    And Order by dialog should be absent

  Scenario: The Export check leaves a line out of PowerPoint; CANCEL writes nothing
    When user clicks on ellipsis of Columns property
    Then the "IC50 curve" line should be left out of PowerPoint
    And the "Series" line should go to PowerPoint
    When user unchecks the export of the "Series" line
    And user clicks on OK button in Columns dialog
    Then "Columns" property of Datagrid viewer should contain '{"columns":["Series"],"export":false}'
    When user clicks on ellipsis of Columns property
    Then the "Series" line should be left out of PowerPoint
    When user removes the "IC50 [nM]" line
    And user drops the "LogD" line onto the "pIC50" line
    And user clicks on CANCEL button in Columns dialog
    Then Columns dialog should be absent
    And the labels of Datagrid viewer should be "Id, IC50 [nM], pIC50, Cell IC50 ± SD, Solubility [µM], LogD, Clint [µL/min/mg], hERG IC50 [µM], Permeability, Species / Route, IC50 curve, Series"
