@guide @help:transform
Feature: Show, hide and resize a step's chart
  A help GIF for transform/flow.md: the answer to "how do I hide the chart on a step, or make it
  bigger?". ⊟ in the step's title hides the in-node preview and ⊞ brings it back; the grip at the
  box's bottom-right corner resizes it, and the size is saved with the flow. Demo: a scatter plot
  of demog.csv's height and weight.

  Scenario: Hide, show and resize the chart on a step
    Given user is logged in
    And simple mode is off
    And the Flow app is open
    And the toolbox pane is hidden
    And the flow "scatter-on-node.flow" is loaded
    And the canvas is zoomed to 70%
    And the notification balloons are closed
    When user clicks on preview toggle of "Scatter Plot" flow node
    Then "Scatter Plot" step chart should be absent
    When user clicks on preview toggle of "Scatter Plot" flow node
    Then "Scatter Plot" step chart should be visible
    When user drags grip of "Scatter Plot" step chart by -100 and -80 pixels
    And user drags grip of "Scatter Plot" step chart by 100 and 80 pixels
    Then "Scatter Plot" step chart should be visible
