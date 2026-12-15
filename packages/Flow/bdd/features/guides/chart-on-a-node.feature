@guide @help:transform
Feature: Chart on a step
  A help GIF for transform/flow.md: the answer to "how do I see a chart of a step's result?". Every
  viewer is a step: found in the catalog, double-clicked in and wired to a table, it draws its chart
  right on the step (the in-node preview), filled in as soon as its table arrives. Demo: a scatter
  plot of demog.csv.

  Scenario: Add a scatter plot step fed by a file
    Given user is logged in
    And simple mode is off
    And the Flow app is open
    And the toolbox pane is shown
    And the flow "demog.flow" is loaded
    And the canvas is zoomed to 65%
    And the notification balloons are closed
    When user clicks on catalog search
    And user types "scatter" into catalog search
    And user double-clicks on "Scatter Plot" catalog item
    Then "Scatter Plot" flow node should be visible
    When user drags dot of "Result" flow output in "demog.csv" flow node to dot of "Table" flow input in "Scatter Plot" flow node
    Then status line of "Scatter Plot" flow node should contain text "Done"
    And "Scatter Plot" step chart should be visible
