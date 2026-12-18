@viewers @realizes:viewers.scatter-plot @realizes:viewers.line-chart @realizes:viewers.histogram @realizes:viewers.bar-chart @realizes:viewers.pie-chart @realizes:viewers.box-plot @realizes:viewers.pc-plot
Feature: Row Source MouseOverGroup on seven viewers
  MouseOverGroup draws the rows of the group hovered in another viewer, within the viewer's own
  `${AGE} > 44` filter, and nothing while no group has been hovered. The same seven viewers as
  `row-source.feature`, on a fresh table view for every example: the hovered group is the table's
  and outlives the hover (measured: a pointer that leaves the source, or rests on its empty space,
  leaves it standing), so only a table on which nothing has been hovered yet can show the empty
  state. Each example adds only the two viewers it uses — the source, with no filter of its own, so
  the hovered group is the whole category (15 Asian, 896 Caucasian rows), and the viewer under test,
  with its columns and the `${AGE} > 44` filter, which alone can bring the group to 5 and 463. A
  one-column viewer repeats its one column pair. The pie chart is the source for the other six and
  the bar chart the source for the pie chart.
  demog-1000: 5 of the 15 Asian rows and 463 of the 896 Caucasian rows have AGE > 44.

  Background:
    Given user is logged in
    And user opens demog-1000 dataset

  Scenario Outline: <viewer> is empty until a group of <source> is hovered, then shows that group within its filter
    Given user adds a <source> viewer with:
      | <source property> | RACE |
    And user adds a <viewer> viewer with:
      | <property>   | <column>    |
      | <property 2> | <column 2>  |
      | filter       | ${AGE} > 44 |
    When user sets "rowSource" property of <viewer> viewer to "MouseOverGroup"
    Then <viewer> viewer should show 0 rows
    When user hovers over the "<small group>" area of <source> viewer
    Then <viewer> viewer should show <small rows> rows
    When user hovers over the "<large group>" area of <source> viewer
    Then <viewer> viewer should show <large rows> rows
    And no errors should have been logged

    Examples:
      | viewer       | property            | column      | property 2         | column 2    | source    | source property    | small group | small rows | large group     | large rows |
      | scatter plot | xColumnName         | AGE         | yColumnName        | WEIGHT      | pie chart | categoryColumnName | slice Asian | 5          | slice Caucasian | 463        |
      | line chart   | xColumnName         | AGE         | yColumnNames       | WEIGHT      | pie chart | categoryColumnName | slice Asian | 5          | slice Caucasian | 463        |
      | histogram    | valueColumnName     | AGE         | valueColumnName    | AGE         | pie chart | categoryColumnName | slice Asian | 5          | slice Caucasian | 463        |
      | bar chart    | valueColumnName     | AGE         | splitColumnName    | RACE        | pie chart | categoryColumnName | slice Asian | 5          | slice Caucasian | 463        |
      | box plot     | categoryColumnNames | RACE        | valueColumnName    | AGE         | pie chart | categoryColumnName | slice Asian | 5          | slice Caucasian | 463        |
      | pc plot      | columnNames         | AGE, WEIGHT | columnNames        | AGE, WEIGHT | pie chart | categoryColumnName | slice Asian | 5          | slice Caucasian | 463        |
      | pie chart    | categoryColumnName  | RACE        | categoryColumnName | RACE        | bar chart | splitColumnName    | bar Asian   | 5          | bar Caucasian   | 463        |
