@realizes:views.projects @realizes:file.menu.save.tables-as-project
Feature: Projects uploaded from a Get Top 100 result of the NorthwindTest orders table
  NorthwindTest is the Postgres connection PostgresTest of the DbTests package, listed as
  NorthwindTest under Browse > Databases > Postgres; a stand without it, or where it cannot reach its
  database, skips the feature (the gate in the Background).

  The md's "Project from the Get Top 100 query result" as written, on the Northwind orders it names:
  Get Top 100 on NorthwindTest > Schemas > public > orders opens 100 of its 830 rows, its creation
  script reads the table with limit = 100, and the result is saved with Data sync on. It reopens from
  its Dashboards card with the query re-run, 100 rows. Translated from the TestTrack case
  Projects/uploading-ui (a manual companion whose automatable cases the operator asked to translate).
  The save with Data sync off is not repeated here: a snapshot opens from the uploaded data whatever
  the source (projects-uploading, ApiTests `Dapi: projects: data sync`).

  Parked (see the request document): the SDF case (mol1K.sdf reopened with its molecules rendered —
  no reading of a column's renderer) and the System:Datagrok version of this one (row counts differ
  per server); the proof that the reopened table is not a frame that stayed open. Not translated:
  "Project from two local files" (the operating system's file picker with files of the local
  machine, which a CI agent does not have).

  The project (with its table and view) is named with the run's time and removed before the scenario
  starts and when the feature ends. The console is claimed clean after the save and after the reopen
  (the Save dialog's preview noise, GROK-18606, shows for views of several tables, not for one). It
  is serial: the Dashboards search and the uploads are shared with every feature that saves a
  project.

  Background:
    Given user is logged in
    And the stand has a reachable "PostgresTest" connection
    And the browse panel is open

  Scenario: A Get Top 100 result of the NorthwindTest orders is saved with Data sync and re-run on reopen
    Given no project named "BDDNwUpXTopSync{time}" is on the server
    And Databases tree node inside browse tree is expanded
    And Databases---Postgres tree node inside browse tree is expanded
    And Databases---Postgres---NorthwindTest tree node inside browse tree is expanded
    And Databases---Postgres---NorthwindTest---Schemas tree node inside browse tree is expanded
    And Databases---Postgres---NorthwindTest---Schemas---public tree node inside browse tree is expanded
    When user picks "Get Top 100" from the context menu of Databases---Postgres---NorthwindTest---Schemas---public---orders tree node inside browse tree
    Then the "orders" view should be current
    And table "orders" should have 100 rows
    When user clicks on Save ribbon item
    Then "Save project" dialog should be visible
    When user clicks on "Creation script" button in "orders" project table in "Save project" dialog
    Then the text area of "orders" project table in "Save project" dialog should contain "limit = 100"
    When user enters "BDDNwUpXTopSync{time}" into Name text input in "Save project" dialog
    And user checks Data sync switch in "orders" project table in "Save project" dialog
    Then "Creation script" button in "orders" project table in "Save project" dialog should be visible
    When user clicks on OK button in "Save project" dialog
    Then the "Save project" dialog should close
    And an info balloon containing 'Project "BDDNwUpXTopSync{time}" uploaded' should have been shown
    And 1 project named "BDDNwUpXTopSync{time}" should be on the server
    And the "orders" table of the "BDDNwUpXTopSync{time}" project should be saved with data sync
    And "Share BDDNwUpXTopSync{time}" dialog should be visible
    When user clicks on CANCEL button in "Share BDDNwUpXTopSync{time}" dialog
    Then the "Share BDDNwUpXTopSync{time}" dialog should close
    And no errors should have been logged
    When user picks "Close All" from the context menu of browse tab
    Then the "Home" view should be current
    Given the browse panel is open
    When user clicks on Dashboards tree node inside browse tree
    And user enters "BDDNwUpXTopSync{time}" into gallery search
    And user clicks on "Refresh" icon inside gallery toolbar
    And user double-clicks on BDDNwUpXTopSync{time} gallery card and the project opens
    Then the "orders" view should be current
    And the table should have 100 rows
    And the table should have been reloaded by data sync
    And no errors should have been logged
    And no error or warning balloon should have been shown
