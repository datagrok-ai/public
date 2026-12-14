@journey @diffstudio @realizes:diffstudio.app.diff-studio
Feature: A model saved to the library
  Saving a model from Diff Studio into the shared library and finding it there again. Translated
  from files/TestTrack/DiffStudio/catalog.md and the spec beside it.

  Saving writes a real file into System:AppData/DiffStudio/library, so the feature deletes exactly
  what it added when it ends — the old suite did not, which is why the stand's library carries
  PK-PD(1)…PK-PD(14) from earlier runs.

  The platform announces the change on its own event bus (diff-studio:library-changed), so the save
  is claimed by that event rather than by the balloon the old spec watched for and had to treat as
  best-effort because it auto-dismisses. The saved model is then found where the library shows it: a
  card of its own in the Library section of the Diff Studio hub, beside the built-in PK-PD. (The Model
  Hub lists the built-in PK-PD whatever was saved: a run with the save left out passed the old "Model
  Hub lists the saved model", 2026-12-13.)

  The Model Hub opens a model as a function view whose charts are docked under tabs; the viewers of
  a tab not shown stay in the DOM without a rectangle, so a claim names the tab it reads. The chart
  is a real line chart of the platform, and a repaint is its own word — the old spec hashed a
  canvas that answers toDataURL with a blank image.

  Background:
    Given user is logged in
    And user opens the "PK-PD" model of the Diff Studio library

  Scenario: The model is the one the library serves
    Then the "PK-PD" view should be current
    And dose input should be visible

  Scenario: The model answers to its inputs
    When user clicks on Multiaxis tab
    And user takes a snapshot of line chart viewer
    And user enters "5000" into dose input
    Then line chart viewer should have repainted

  Scenario: Saving it to the library is announced
    Given user listens for "diff-studio:library-changed" custom event
    When user saves the model to the Diff Studio library
    Then the "diff-studio:library-changed" custom event should have fired

  Scenario: The Diff Studio hub lists the saved model beside the built-in one
    Given user opens the Diff Studio app
    Then the Diff Studio hub should list the model the feature saved, as "PK-PD"

  Scenario: The model runs from the Model Hub, its grid holding the solution
    Given user opens the Model Hub
    When user double-clicks on PK-PD link in gallery
    Then dose input should be visible
    And "PK-PD / DiffStudio Facet" tab should be selected
    When user clicks on "PK-PD / Grid" tab
    Then "PK-PD / Grid" tab should be selected
    And the "rows" reading of grid viewer should be "610"
    And no errors should have been logged
