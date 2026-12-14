@eda @realizes:eda.viewer.pareto-front
Feature: Pareto front viewer
  ML | Pareto Front... adds the viewer to the table. Translated from
  files/TestTrack/EDA/pareto-front-viewer.md and the package's playwright/pareto-front-viewer.test.ts.

  cars' model is its column of unique values, so it is the label; iris has no category of unique values
  (Species repeats), so its label stays empty. The rule is claimed on these two tables once (demog-1000's
  USUBJID was the same rule again; MISSING.md). The properties chosen in the context panel, the objectives,
  the axes and the labels, are pareto-front-objectives.feature.

  Background:
    Given user is logged in

  Scenario: The viewer picks the column of unique values as its label
    Given user opens cars dataset
    When user picks "ML > Pareto Front..." from the top menu
    Then pareto front viewer should be visible
    And scatter plot viewer in pareto front viewer should be painted
    And "Label Columns" property of pareto front viewer should be "model"
    And "Label Columns" property of scatter plot viewer in pareto front viewer should be "model"
    And the "labels shown" reading of scatter plot viewer in pareto front viewer should be at least 1
    And "Minimize" property of pareto front viewer should be "highway.mpg, price"
    And no errors should have been logged

  Scenario: Without a column of unique values the label stays empty
    Given user opens iris dataset
    When user picks "ML > Pareto Front..." from the top menu
    Then pareto front viewer should be visible
    And scatter plot viewer in pareto front viewer should be painted
    And "Minimize" property of pareto front viewer should be "Petal.Length, Petal.Width"
    And "Label Columns" property of pareto front viewer should be ""
    And "Label Columns" property of scatter plot viewer in pareto front viewer should be ""
    And the "labels shown" reading of scatter plot viewer in pareto front viewer should be 0
    And no errors should have been logged
