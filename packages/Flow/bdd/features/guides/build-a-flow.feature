@guide @help:transform
Feature: Build a flow
  A help GIF for transform/flow.md: the answer to "how do I build a flow?". A file of the Files tab
  is double-clicked onto the canvas (a step that opens it, titled with its name), a function is found
  through the catalog's search and double-clicked in, and a wire is dragged from the file's Result
  dot to the function's Table dot. Demo: demog.csv of the Demo connection.

  Scenario: Add two steps and connect them
    Given user is logged in
    And simple mode is off
    And the Flow app is open
    And the toolbox pane is shown
    And the canvas is zoomed to 85%
    And the Files tab shows "demog.csv" of the "Demo" connection
    And the notification balloons are closed
    When user double-clicks on "demog.csv" tree node
    Then "demog.csv" flow node should be visible
    And start panel should be hidden
    When user clicks on catalog search
    And user types "add new column" into catalog search
    And user double-clicks on "Add New Column" catalog item
    Then "Add New Column" flow node should be visible
    When user drags dot of "Result" flow output in "demog.csv" flow node to dot of "Table" flow input in "Add New Column" flow node
    Then there should be 1 visible wire
