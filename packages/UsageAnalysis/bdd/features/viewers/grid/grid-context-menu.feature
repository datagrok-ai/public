@viewers @realizes:viewers.grid
Feature: The context menu acts on the right-clicked cell
  A right click on a cell makes that cell current, as a left click does, wherever the grid is
  scrolled to and whichever row was current before. The Current Value group of the menu then acts
  on the cell under the pointer: Chem's Copy as SMILES copies that molecule. Reported 2026-09-22:
  with a current row set and the grid scrolled away from it, a right click made the clicked cell
  current for a moment, then the grid jumped back to the old current row and scrolled it into view,
  and the Current Value actions took whichever cell the pointer landed on after the jump.
  The scroll is claimed once, on demog-1000; Copy as SMILES is claimed on a row that is not the
  current one without scrolling 1000 molecules (200 wheel notches, 7 s, BDD round 13 Dec 2026).
  Helm's Edit Helm... on a cell other than the current one is the Helm package's own feature
  (`editor/open.feature`, GROK-20962).

  Background:
    Given user is logged in

  Scenario: A right click below the current row makes the clicked row current and keeps the scroll
    Given user opens demog-1000 dataset
    Then grid should show 1000 rows
    When user clicks on the "cell 5 of AGE" area of grid
    Then row 5 should be current
    When user scrolls the mouse wheel down 60 times over the "cell 5 of AGE" area of grid
    Then grid should have a "cell 1000 of AGE" area
    And grid should not have a "cell 5 of AGE" area
    When user right-clicks on the "cell 1000 of AGE" area of grid
    Then the open menu should list "Current Column"
    And row 1000 should be current
    And the "current row" reading of grid should be 1000
    And grid should have a "cell 1000 of AGE" area
    And grid should not have a "cell 5 of AGE" area
    When user closes the context menu
    Then row 1000 should be current
    And grid should have a "cell 1000 of AGE" area
    And grid should not have a "cell 5 of AGE" area
    And no errors should have been logged

  Scenario: Copy as SMILES copies the right-clicked molecule, not the one that was current
    Given user opens smiles dataset
    Then the table should have 1000 rows
    When user clicks on the "cell 5 of canonical_smiles" area of grid
    Then row 5 should be current
    And "canonical_smiles" of the current row should be "FC(F)(F)c1ccc(OC2CCNCC2)cc1"
    When user picks "Current Value > Copy as SMILES" from the context menu of the "cell 2 of canonical_smiles" area of grid
    Then the clipboard should have the text "COc1ccc2cc(ccc2c1)C(C)C(=O)Oc3ccc(C)cc3OC"
    And row 2 should be current
    And "canonical_smiles" of the current row should be "COc1ccc2cc(ccc2c1)C(C)C(=O)Oc3ccc(C)cc3OC"
    And no errors should have been logged
