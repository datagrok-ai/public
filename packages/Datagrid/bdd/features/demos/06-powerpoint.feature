@guide @demo
Feature: Datagrid · PowerPoint
  A demo clip of the Datagrid showcase. The context menu exports every card, or the picked ones in the order shown, to
  Datagrid.pptx: wide slides of structure pictures and the columns' values in their colours.

  Scenario: Export the picked cards to PowerPoint
    Pick the cards to present, then export them as slides.

    Given user is logged in
    And simple mode is off
    And user opens the compound cards demo
    And user selects rows where "Id" is one of "CPD-106879, CPD-106868, CPD-106429, CPD-104065, CPD-103304, CPD-103207"
    And the context panel is closed
    And user watches downloads
    When the video says "Pick the cards to present"
    And user clicks the card "CPD-106868" in Datagrid viewer
    And user clicks the card "CPD-103304" in Datagrid viewer holding Control
    And user right-clicks the card "CPD-103304" in Datagrid viewer
    Then the open menu should list "Export picked to PowerPoint (2)" as enabled
    When user picks "Export picked to PowerPoint (2)" from the open menu
    # caption: Datagrid.pptx is downloaded
    Then a file "Datagrid.pptx" should have been downloaded
