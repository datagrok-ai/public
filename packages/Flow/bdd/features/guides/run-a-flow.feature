@guide @help:transform
Feature: Run a flow
  A help GIF for transform/flow.md: the answer to "how do I run a flow and see what each step
  made?". Run in the ribbon runs every step: each lights up as it works, turns green with the size
  of its result, and every wire shows how many rows passed through it. A click on a finished step
  shows its result in the preview panel under the canvas. Demo: demog.csv filtered to patients over
  60, with a column of their age in months.

  Scenario: Run the flow and look at a step's result
    Given user is logged in
    And simple mode is off
    And the Flow app is open
    And the toolbox pane is hidden
    And the flow "filter-and-compute.flow" is loaded
    And the canvas is zoomed to 70%, clear of the tutorials button
    And the notification balloons are closed
    When user clicks on Run button
    Then status line of "Filter Rows" flow node should contain text "Done"
    And status line of "Add New Column" flow node should contain text "Done"
    When user clicks on title of "Add New Column" flow node
    Then preview panel should contain text "Add New Column"
