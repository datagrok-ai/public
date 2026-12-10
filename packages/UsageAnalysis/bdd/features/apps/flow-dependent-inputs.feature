@journey
Feature: Flow inputs suggest and offer the choices their function's parameters do
  A Property Input wired into a function's parameter mimics it, and with it what the parameter offers: suggestions read
  as the user types, and choices that depend on another parameter. The functions are Chembl queries: the organism of
  "Browse | Bioactivity For Bacterial Targets By Organism" suggests the organisms of the database
  ({suggestions: Chembl:organisms}), and the second level of "Search | By ATC Classification" lists the subgroups of the
  first level picked (its choices are a query reading @level1). The input's card and its Value row in the context panel
  are typeaheads, and so is the parameter's row in the query node's own panel when nothing is wired into it; another
  level 1 lists other level 2 choices with nothing run, and the flow runs with what was picked. How the options bind
  and when they rebuild are Flow's package tests ("Flow: dependent inputs").

  Needs Chembl and its database. The flow is made through the API under the run's time and removed when the feature
  starts and ends; it is never saved.

  Background:
    Given user is logged in
    And simple mode is off
    And the "Chembl" package is installed
    And the stand has a reachable "Chembl" connection
    And a script "BDDFlowOptions{time}" is on the server:
      """
      //language: flow
      //tags: flow
      {"version":"2.0","name":"BDDFlowOptions{time}","description":"","author":"","created":"","modified":"","nodes":[{"id":"o","typeName":"Inputs/Property Input","label":"Organism","description":"","pos":{"x":40,"y":40},"properties":{},"inputValues":{}},{"id":"a","typeName":"DG Functions/Uncategorized/BioactivityDataForBacterialTargetsForOrganism","label":"Bioactivity A","description":"","pos":{"x":400,"y":40},"properties":{},"inputValues":{"organism":"Shigella"}},{"id":"b","typeName":"DG Functions/Uncategorized/BioactivityDataForBacterialTargetsForOrganism","label":"Bioactivity B","description":"","pos":{"x":400,"y":200},"properties":{},"inputValues":{"organism":"Shigella"}},{"id":"l1","typeName":"Inputs/Property Input","label":"Level 1","description":"","pos":{"x":40,"y":360},"properties":{},"inputValues":{}},{"id":"l2","typeName":"Inputs/Property Input","label":"Level 2","description":"","pos":{"x":40,"y":520},"properties":{},"inputValues":{}},{"id":"t","typeName":"DG Functions/Uncategorized/AtcClassification","label":"ATC","description":"","pos":{"x":400,"y":400},"properties":{},"inputValues":{"level1":"NERVOUS SYSTEM","level2":"","level3":"","level4":""}}],"connections":[{"id":"c1","source":"o","sourceOutput":"value","target":"a","targetInput":"organism"},{"id":"c2","source":"l1","sourceOutput":"value","target":"t","targetInput":"level1"},{"id":"c3","source":"l2","sourceOutput":"value","target":"t","targetInput":"level2"}],"annotations":[],"groups":[],"metadata":{"settings":{"scriptName":"BDDFlowOptions{time}","scriptDescription":"","tags":["flow"]}}}
      """
    And user opens the "Flow" app

  Scenario: The organism input suggests organisms on its card as the user types
    When user clicks on "BDDFlowOptions{time}" recent flow
    Then the "nodes" reading of flow editor widget should be 6
    And Value input in "Organism" flow node should have value "Shigella"
    When user types "Shig" into Value input in "Organism" flow node
    Then there should be 7 visible typeahead suggestion in "Organism" flow node
    And "Shigella flexneri" typeahead suggestion in "Organism" flow node should be visible
    And "Plesiomonas shigelloides" typeahead suggestion in "Organism" flow node should be visible
    When user clicks on "Shigella flexneri" typeahead suggestion in "Organism" flow node
    Then Value input in "Organism" flow node should have value "Shigella flexneri"
    And there should be 0 visible typeahead suggestion in "Organism" flow node
    When user clicks on title of "Organism" flow node
    Then Value input in context panel should have value "Shigella flexneri"

  Scenario: Its Value row in the context panel suggests too, and a pick there reaches the card
    When user types "sonn" into Value input in context panel
    Then there should be 1 visible typeahead suggestion in context panel
    When user clicks on "Shigella sonnei" typeahead suggestion in context panel
    Then Value input in context panel should have value "Shigella sonnei"
    And Value input in "Organism" flow node should have value "Shigella sonnei"

  Scenario: The query node's own panel suggests for an organism nothing is wired into
    When user clicks on title of "Bioactivity B" flow node
    Then Organism input in context panel should have value "Shigella"
    When user types "Shig" into Organism input in context panel
    Then there should be 7 visible typeahead suggestion in context panel
    When user clicks on "Shigella boydii" typeahead suggestion in context panel
    Then Organism input in context panel should have value "Shigella boydii"

  Scenario: Level 2 lists the subgroups of the level 1 picked, and nothing runs
    Then Value input in "Level 1" flow node should have value "NERVOUS SYSTEM"
    And Value input in "Level 2" flow node should offer "ANALGESICS, ANESTHETICS, ANTI-PARKINSON DRUGS, ANTIEPILEPTICS, OTHER NERVOUS SYSTEM DRUGS, PSYCHOANALEPTICS, PSYCHOLEPTICS"
    When user selects "ANTIINFECTIVES FOR SYSTEMIC USE" in Value input in "Level 1" flow node
    Then Value input in "Level 2" flow node should offer "ANTIBACTERIALS FOR SYSTEMIC USE, ANTIMYCOBACTERIALS, ANTIMYCOTICS FOR SYSTEMIC USE, ANTIVIRALS FOR SYSTEMIC USE, IMMUNE SERA AND IMMUNOGLOBULINS, VACCINES"
    And info line of "ATC" flow node should contain text "Searches compound structures"

  Scenario: The flow runs with what was picked
    When user selects "ANTIMYCOBACTERIALS" in Value input in "Level 2" flow node
    And user clicks on flow run button
    Then info line of "ATC" flow node should have text "Done · 26 × 5"
    And info line of "Bioactivity A" flow node should have text "Done · 651 × 8"
    And info line of "Bioactivity B" flow node should have text "Done · 326 × 8"
