Feature: Sample notebooks in Browse
  Browse > Platform > Notebooks lists the notebooks the Samples package ships as cards under their friendly names; a
  click on a card makes that notebook the current object, and the context panel shows its description, its tags and
  its actions, and follows to the next card clicked. Nothing is opened, run or created: the notebook view converts the
  notebook to HTML in the Jupyter container, which a feature never uses (notebook view and execution are the package's
  Playwright suite, playwright/samples-notebooks-ui and samples-notebooks-run). That Platform > Notebooks opens the
  Notebooks view is UsageAnalysis' browse-platform-and-databases feature; the Details, Actions and Sharing panes of a
  notebook the spec makes itself are playwright/browser.test.ts.

  Background:
    Given user is logged in
    And the "Samples" package is installed
    And the browse panel is open
    And the context panel is open

  Scenario: The sample notebooks are cards, and the context panel follows the card clicked
    Given Platform tree node inside browse tree is expanded
    When user clicks on Platform---Notebooks tree node inside browse tree
    Then the "Notebooks" view should be current
    And the following elements should be visible:
      | "Chemical Space Using tSNE" gallery card                       |
      | "Logistic models of well switching in Bangladesh" gallery card |
      | "Datagrok API" gallery card                                    |
      | "Reactions" gallery card                                       |
    When user clicks on "Chemical Space Using tSNE" gallery card
    Then the context panel should show "Chemical Space Using tSNE"
    When user expands "Details" accordion header in context panel
    Then context panel should contain text "Plots Spanning Tree, Linkage Tree and Chemical Space"
    And context panel should contain text "#tsne"
    When user expands "Actions" accordion header in context panel
    Then context panel should contain text "Save As JSON"
    When user clicks on "Logistic models of well switching in Bangladesh" gallery card
    Then the context panel should show "Logistic models of well switching in Bangladesh"
    And context panel should contain text "with wells having an unsafe amount of arsenic"
    And context panel should not contain text "Plots Spanning Tree, Linkage Tree and Chemical Space"
    And no errors should have been logged
    And no error or warning balloon should have been shown
