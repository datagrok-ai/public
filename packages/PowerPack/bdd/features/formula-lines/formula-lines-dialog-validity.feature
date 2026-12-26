@viewers @realizes:viewers.scatter-plot @realizes:powerpack.dialogs.formula-lines
Feature: The OK button of the Formula Lines dialog follows the validity of the items
  OK is disabled while an item of the list is invalid and enabled again once none is. A band the
  platform draws is valid in the dialog too: `${WEIGHT} < 80` and `${HEIGHT} > max` are bands the
  viewers draw (the help and the ApiSamples script use them), so looking at one in the dialog must
  not stop the user from saving another edit. On demog-1000, with the lines in the table's
  `.formula-lines` tag as a script puts them there.

  Background:
    Given user is logged in
    And user opens demog-1000 dataset

  Scenario: Clicking through the table's bands leaves OK enabled, and an edit of another line is saved
    When user sets the ".formula-lines" tag of the table to:
      """
      [{"type": "band", "title": "Light", "formula": "${WEIGHT} < 80", "column2": "HEIGHT"},
       {"type": "band", "title": "Tallest", "formula": "${HEIGHT} > max", "column2": "WEIGHT"},
       {"type": "band", "title": "Middle", "formula": "${WEIGHT} in(80, 100)", "column2": "HEIGHT"},
       {"type": "line", "title": "Tall", "formula": "${HEIGHT} = 185"}]
      """
    And user adds a scatter plot viewer with:
      | xColumnName | WEIGHT |
      | yColumnName | HEIGHT |
    And user resizes scatter plot viewer to 800 by 500
    Then scatter plot viewer should have a "formula band Light" area
    When user picks "Tools > Formula Lines..." from the context menu of scatter plot viewer
    And user clicks on "DataFrame" tab in "Formula Lines" dialog
    And user clicks on the "cell 1 of title" area of grid in "Formula Lines" dialog
    Then the "current row" reading of grid in "Formula Lines" dialog should be 1
    And OK button in "Formula Lines" dialog should be enabled
    When user clicks on the "cell 2 of title" area of grid in "Formula Lines" dialog
    Then the "current row" reading of grid in "Formula Lines" dialog should be 2
    And OK button in "Formula Lines" dialog should be enabled
    When user clicks on the "cell 4 of title" area of grid in "Formula Lines" dialog
    And user enters "Tall people" into Title input in "Formula Lines" dialog
    And user clicks OK button in "Formula Lines" dialog
    Then the "Formula Lines" dialog should close
    And the ".formula-lines" tag of the table should contain "Tall people"
    And no errors should have been logged

  Scenario: A click on a formula in the list goes to its field, where the fixed line can be saved
    Given user adds a scatter plot viewer with:
      | xColumnName | WEIGHT |
      | yColumnName | HEIGHT |
    When user picks "Tools > Formula Lines..." from the context menu of scatter plot viewer
    And user clicks on "ADD NEW" button in "Formula Lines" dialog
    And user picks "Line" from the open menu
    And user pastes "${HEIGHT} - ${WEIGHT} = 1" into "Formula" input in "Formula Lines" dialog
    Then OK button in "Formula Lines" dialog should be disabled
    When user clicks on "ADD NEW" button in "Formula Lines" dialog
    And user picks "Line - Horizontal" from the open menu
    And user clicks on the "cell 1 of formula" area of grid in "Formula Lines" dialog
    Then editor of Value input in "Formula Lines" dialog should be focused
    When user clicks on the "cell 2 of formula" area of grid in "Formula Lines" dialog
    Then the "current row" reading of grid in "Formula Lines" dialog should be 2
    When user types "0" at the caret
    Then "Formula" input in "Formula Lines" dialog should have value "${HEIGHT} - ${WEIGHT} = 10"
    When user double-clicks on the "cell 2 of formula" area of grid in "Formula Lines" dialog
    Then cell editor should be absent
    When user pastes "${HEIGHT} = ${WEIGHT} + 1" into "Formula" input in "Formula Lines" dialog
    Then OK button in "Formula Lines" dialog should be enabled
    When user clicks OK button in "Formula Lines" dialog
    Then the "Formula Lines" dialog should close
    And "formulaLines" property of scatter plot viewer should contain "${HEIGHT} = ${WEIGHT} + 1"
    And no errors should have been logged

  Scenario: A region with an invalid first formula is not saved while the user edits the second one
    Given user adds a scatter plot viewer with:
      | xColumnName | WEIGHT |
      | yColumnName | HEIGHT |
    When user picks "Tools > Formula Lines..." from the context menu of scatter plot viewer
    And user clicks on "ADD NEW" button in "Formula Lines" dialog
    And user picks "Region - Formula Lines" from the open menu
    And user pastes "${HEIGHT} = ${WEIGHT} -" into "Formula 1" input in "Formula Lines" dialog
    Then "Formula 1" input in "Formula Lines" dialog should be invalid
    And OK button in "Formula Lines" dialog should be disabled
    When user pastes "${HEIGHT} = ${WEIGHT} + 10" into "Formula 2" input in "Formula Lines" dialog
    Then "Formula 2" input in "Formula Lines" dialog should be valid
    And OK button in "Formula Lines" dialog should be disabled
    When user pastes "${HEIGHT} = ${HEIGHT} + 5" into "Formula 1" input in "Formula Lines" dialog
    Then "Formula 1" input in "Formula Lines" dialog should be invalid
    And OK button in "Formula Lines" dialog should be disabled
    When user pastes "${HEIGHT} = ${WEIGHT} - 10" into "Formula 1" input in "Formula Lines" dialog
    Then OK button in "Formula Lines" dialog should be enabled
    When user clicks OK button in "Formula Lines" dialog
    Then the "Formula Lines" dialog should close
    And "annotationRegions" property of scatter plot viewer should contain "${HEIGHT} = ${WEIGHT} - 10"
    And no errors should have been logged
