@journey
Feature: Cards laid out by the width of the viewer
  Each row of cards starts with the label column (260 px), then as many cards (160 px) as fit beside it, at least one;
  a resize lays them out again. A viewer too narrow for the labels and a card gives the labels less room, down to
  80 px, so a card stays in view. Only the rows near the scroll position exist (u2 VirtualGrid): the counts and the
  order of the cards are read by scrolling through them.

  Background:
    Given user is logged in
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106717, CPD-106429, CPD-104065, CPD-104037, CPD-104025, CPD-103304, CPD-103207, CPD-103170, CPD-102709, CPD-102458"

  Scenario: As many cards per row as fit beside the labels, the labels on every row
    When user resizes Datagrid viewer to 600 wide
    Then Datagrid viewer should lay out 2 cards per row
    And every row of cards of Datagrid viewer should start with the labels
    And the label column of Datagrid viewer should be 260 px wide
    When user resizes Datagrid viewer to 430 wide
    Then Datagrid viewer should lay out 1 card per row
    And every row of cards of Datagrid viewer should start with the labels
    And Datagrid viewer should show 12 cards
    When user restores the size of Datagrid viewer

  Scenario: Narrower than the labels and a card, the labels give way
    When user resizes Datagrid viewer to 300 wide
    Then Datagrid viewer should lay out 1 card per row
    And the label column of Datagrid viewer should be narrower than 260 px
    And the first card of Datagrid viewer should be whole in view
    When user resizes Datagrid viewer to 200 wide
    Then the label column of Datagrid viewer should be 80 px wide
    And the cards of Datagrid viewer should be 160 px wide and 408 px tall
    When user restores the size of Datagrid viewer
    Then the label column of Datagrid viewer should be 260 px wide

  Scenario: Scrolled down, the cards keep their place through a change of the settings
    Given user resizes Datagrid viewer to 430 wide
    When user scrolls Datagrid viewer to the card "CPD-103304"
    Then the first row of cards on screen in Datagrid viewer should hold the card "CPD-103304"
    When user sets "Card Width" property of Datagrid viewer to "170"
    Then the first row of cards on screen in Datagrid viewer should hold the card "CPD-103304"
    When user sets "Card Width" property of Datagrid viewer to "160"
    And user restores the size of Datagrid viewer
