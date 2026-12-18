@journey @serial @sticky-meta
Feature: Sticky metadata belongs to the molecule, not to the table that shows it
  Metadata written for two SPGI molecules is found again wherever those molecules are shown: in a
  clone of the table and a new view of it, in a project saved and reopened, and after the page is
  reloaded (the reload of the emptied-field scenario). The same project moved into a space (3.2) is not
  repeated: the molecules it shows are the reopened project's, and a project opening from a space is
  projects-move's subject. Removed with Clear values for the
  schema, it is gone; a field emptied in the cell's dialog and saved is gone too. A CSV round trip, a
  non-canonical SMILES, and what Clear values and a deleted schema leave on the server are ApiTests'
  and datlas' claims (ApiTests `Dapi: sticky meta: molecules`, datlas `test/sticky_meta`). Translated from TestTrack
  StickyMeta/03-persistence-copy-delete.md (Tests 3.1-3.4), its primary copy-clone-delete case, and
  playwright-tests/e2e/stickymeta/03-persistence-copy-delete.test.ts.

  On every surface the claim names the row first (the grid's text of its Id cell), then reads the
  cell's marker tooltip — the values the grid draws the marker for. The tooltip is built from a cache
  the page keeps per molecule, so after a fresh load the values are read from the cell's Sticky meta
  pane first, whose fields appear only once the values have come from the server; an absence ("No
  sticky meta for this cell") is read only after such a read. The old spec drove these operations
  through the JS API and read the values back with getAllValues; here each one is made the way a user
  makes it. Another account signing in and the running one coming back (3.3) is not claimed: the
  library signs the account back in with the session it had, which proves nothing a reload does not
  (a fresh session of the same account is in MISSING.md). Not translated: a server restart, which a
  feature cannot cause.

  A field emptied in the cell's dialog and saved is deleted (core #2288, 2026-12-11; GROK-15602 "cannot
  remove values"), and Clear values for the schema removes every value of the cell: the case's "delete the
  fields, save" is claimed on one of the two fields, the other one read back after the reload.

  The cell's dialog and pane list one section per schema that matches molecules, each named after its
  schema, so the fields are named in the feature's own section and another schema matching molecules on
  the stand (dev has four) is no concern.

  The entity type and the schema are made through the API in the Background and removed at feature end
  (the New Entity Type and New Schema dialogs and the galleries' Delete are schema-and-type's subject); the
  schema alone is deleted before the last scenario, its entity type kept, as GROK-18980 describes. The
  project is removed by its step when the feature ends.

  Background:
    Given user is logged in
    And the "Chem" package is installed
    And no project named "bdd-sm-keep-{time}" is on the server
    And a Sticky Meta schema "bdd-sm-keep-{time}" for molecules, with the entity type "bdd-sm-keep-type-{time}", is on the server with the properties:
      | rating | int    |
      | notes  | string |
    And the browse panel is open
    And the context panel is open
    Given user opens spgi dataset

  Scenario: Metadata is written for two molecules
    Then the "text of cell 1 of Id" reading of grid should be "CAST-634783"
    When user picks "Sticky meta > Edit for current cell..." from the context menu of the "cell 1 of Structure" area of grid
    And user enters "5" into Rating input in "bdd-sm-keep-{time}" section in "Sticky meta" dialog
    And user enters "excellent" into Notes input in "bdd-sm-keep-{time}" section in "Sticky meta" dialog
    Then Save button in "bdd-sm-keep-{time}" section in "Sticky meta" dialog should be enabled
    When user clicks on Save button in "bdd-sm-keep-{time}" section in "Sticky meta" dialog
    Then Save button in "bdd-sm-keep-{time}" section in "Sticky meta" dialog should be disabled
    When user clicks on CANCEL button in "Sticky meta" dialog
    Then the "Sticky meta" dialog should close
    When user picks "Sticky meta > Edit for current cell..." from the context menu of the "cell 2 of Structure" area of grid
    And user enters "4" into Rating input in "bdd-sm-keep-{time}" section in "Sticky meta" dialog
    And user enters "good" into Notes input in "bdd-sm-keep-{time}" section in "Sticky meta" dialog
    Then Save button in "bdd-sm-keep-{time}" section in "Sticky meta" dialog should be enabled
    When user clicks on Save button in "bdd-sm-keep-{time}" section in "Sticky meta" dialog
    Then Save button in "bdd-sm-keep-{time}" section in "Sticky meta" dialog should be disabled
    When user clicks on CANCEL button in "Sticky meta" dialog
    Then the "Sticky meta" dialog should close
    When user hovers over the "top right corner of cell 1 of Structure" area of grid
    Then the tooltip should show "rating" as "5"
    And the tooltip should show "notes" as "excellent"
    When user hovers over the "top right corner of cell 2 of Structure" area of grid
    Then the tooltip should show "rating" as "4"
    And the tooltip should show "notes" as "good"
    And no errors should have been logged
    And no error or warning balloon should have been shown

  Scenario: A clone of the table and a new view of it show the same metadata (3.1)
    Given simple mode is off
    When user picks "Table > Clone" from the context menu of the current view tab
    Then table "spgi-100 (2)" should be open
    And the "spgi-100 (2)" view should be current
    And the "text of cell 1 of Id" reading of grid should be "CAST-634783"
    When user hovers over the "top right corner of cell 1 of Structure" area of grid
    Then the tooltip should show "rating" as "5"
    And the tooltip should show "notes" as "excellent"
    When user picks "View > Layout > Clone View" from the top menu
    Then the current view should hold at least 1 viewer
    And the "spgi-100 (2) copy" view should be current
    When user hovers over the "top right corner of cell 2 of Structure" area of grid
    Then the tooltip should show "rating" as "4"
    And the tooltip should show "notes" as "good"
    And no errors should have been logged
    And no error or warning balloon should have been shown

  Scenario: A project saved with the table and reopened shows the same metadata (3.2)
    When user closes all views
    And user opens spgi dataset
    And user opens the Save project dialog from the ribbon
    And user types "bdd-sm-keep-{time}" into text input in "Save project" dialog
    And user clicks on OK in the Save project dialog and the project uploads
    Then the "Save project" dialog should close
    When user presses Escape
    Then 1 project named "bdd-sm-keep-{time}" should be on the server
    And the "spgi-100" table of the "bdd-sm-keep-{time}" project should be saved as a snapshot
    When user closes all views
    And user opens the "bdd-sm-keep-{time}" project and waits for its table
    Then the "text of cell 1 of Id" reading of grid should be "CAST-634783"
    When user hovers over the "top right corner of cell 1 of Structure" area of grid
    Then the tooltip should show "rating" as "5"
    And the tooltip should show "notes" as "excellent"
    And no errors should have been logged
    And no error or warning balloon should have been shown

  Scenario: Clear values for the schema removes the cell's metadata (3.4)
    When user picks "Sticky meta > Edit for current cell..." from the context menu of the "cell 1 of Structure" area of grid
    Then Rating input in "bdd-sm-keep-{time}" section in "Sticky meta" dialog should have value "5"
    When user hovers over the text "sm-keep-{time}" in "Sticky meta" dialog
    And user clicks on "Clear values for the schema" icon in "bdd-sm-keep-{time}" section in "Sticky meta" dialog
    Then "Are you sure?" dialog should be visible
    When user clicks on YES button in "Are you sure?" dialog
    Then the "Are you sure?" dialog should close
    When user clicks on CANCEL button in "Sticky meta" dialog
    Then the "Sticky meta" dialog should close
    When user clicks on the "cell 2 of Structure" area of grid
    Then the context panel should show the current cell
    And the "current row" reading of grid should be 2
    Given "Sticky meta" pane in context panel is expanded
    Then Rating input in "bdd-sm-keep-{time}" section in context panel should have value "4"
    When user clicks on the "cell 1 of Structure" area of grid
    Then the context panel should show the current cell
    And the "current row" reading of grid should be 1
    And Rating input in "bdd-sm-keep-{time}" section in context panel should have value ""
    And Notes input in "bdd-sm-keep-{time}" section in context panel should have value ""
    When user hovers over the "top right corner of cell 1 of Structure" area of grid
    Then tooltip should contain text "No sticky meta for this cell"
    And no errors should have been logged
    And no error or warning balloon should have been shown

  # A field emptied in the cell's dialog and saved is deleted (core #2288, 2026-12-11; GROK-15602 "cannot remove
  # values"): claimed in the dialog and the cell's pane right after the save, and on the server; the field left
  # filled stays. The reload stands for 3.3 alone: the metadata is there after the page is reloaded, in the pane and
  # in the tooltip
  Scenario: A field emptied in the cell's dialog and saved is deleted, and the other one is there after a reload (3.3, 3.4)
    When user picks "Sticky meta > Edit for current cell..." from the context menu of the "cell 2 of Structure" area of grid
    Then Rating input in "bdd-sm-keep-{time}" section in "Sticky meta" dialog should have value "4"
    And Notes input in "bdd-sm-keep-{time}" section in "Sticky meta" dialog should have value "good"
    When user clears Notes input in "bdd-sm-keep-{time}" section in "Sticky meta" dialog
    Then Save button in "bdd-sm-keep-{time}" section in "Sticky meta" dialog should be enabled
    When user clicks on Save button in "bdd-sm-keep-{time}" section in "Sticky meta" dialog
    Then Save button in "bdd-sm-keep-{time}" section in "Sticky meta" dialog should be disabled
    And Notes input in "bdd-sm-keep-{time}" section in "Sticky meta" dialog should have value ""
    When user clicks on CANCEL button in "Sticky meta" dialog
    Then the "Sticky meta" dialog should close
    And the "notes" sticky meta value of row 2 of "Structure" column in the "bdd-sm-keep-{time}" schema should be "" on the server
    And the "rating" sticky meta value of row 2 of "Structure" column in the "bdd-sm-keep-{time}" schema should be "4" on the server
    When user clicks on the "cell 2 of Structure" area of grid
    Then the context panel should show the current cell
    And the "current row" reading of grid should be 2
    Given "Sticky meta" pane in context panel is expanded
    Then Rating input in "bdd-sm-keep-{time}" section in context panel should have value "4"
    And Notes input in "bdd-sm-keep-{time}" section in context panel should have value ""
    When user reloads the page
    And user opens spgi dataset
    And user clicks on the "cell 2 of Structure" area of grid
    Then the context panel should show the current cell
    And the "current row" reading of grid should be 2
    Given "Sticky meta" pane in context panel is expanded
    Then Rating input in "bdd-sm-keep-{time}" section in context panel should have value "4"
    When user hovers over the "top right corner of cell 2 of Structure" area of grid
    Then the tooltip should show "rating" as "4"
    And no errors should have been logged
    And no error or warning balloon should have been shown

  # GROK-18980 (Open) reported the values of a deleted schema still shown on the molecule until its
  # entity type was deleted too; on 2026-10-01 the pane showed none — this claims it stays that way.
  # The pane's "Semantic Type" header is built in the same pass as its schema sections, once every
  # value has been read (stickyMetaEditorForCell), so it is the sign the absence is read after the load.
  Scenario: The values of a deleted schema are no longer shown on the molecule
    Given the Sticky Meta schema "bdd-sm-keep-{time}" is deleted on the server
    When user closes all views
    And user reloads the page
    And user opens spgi dataset
    And user clicks on the "cell 2 of Structure" area of grid
    Then the context panel should show the current cell
    And the "current row" reading of grid should be 2
    Given "Sticky meta" pane in context panel is expanded
    Then "Sticky meta" pane in context panel should contain text "Semantic Type"
    And Rating input in context panel should be absent
    And Notes input in context panel should be absent
    And "Sticky meta" pane in context panel should not contain text "sm-keep-{time}"
    And no errors should have been logged
