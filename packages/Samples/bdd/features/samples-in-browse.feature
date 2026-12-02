@journey
Feature: Samples in Browse
  What the Samples package ships, reached the way a user reaches it: a JavaScript sample script opens from
  Browse > Platform > Functions > Scripts in the script editor with its code, the sample project it-network opens from
  Browse > Dashboards into its table view, and a Postgres Northwind sample query opens from Browse > Platform >
  Functions > Queries in the query editor with its SQL and runs there. Each gallery is searched for the one sample and
  its search emptied again; nothing is saved, and the views close.

  Running every sample script, query and project, and checking what each returns or opens, is the package's Playwright
  suite (playwright/samples-scripts-run, samples-queries-run, samples-projects-open), which goes through the API: this
  feature claims the gestures once. The project is it-network (64 rows, a grid and a network diagram), whose data is in
  the package itself; the small Wells project comes from the package's S3 folder, which a stand without outside access
  does not have. The query runs on db.datagrok.ai, outside the stand: it is the last scenario, behind the connection
  gate, so a stand that cannot reach that host skips only the run.

  Background:
    Given user is logged in
    And the browse panel is open
    And Platform tree node inside browse tree is expanded
    And Platform---Functions tree node inside browse tree is expanded

  Scenario: A sample script opens from the Scripts gallery in the script editor
    When user clicks on Platform---Functions---Scripts tree node inside browse tree
    Then the "Scripts" view should be current
    When user types "cars" into gallery search
    And user double-clicks on "cars" gallery card
    Then the current view should be a ScriptView view
    And the "cars" view should be current
    And code editor should contain the text "//language: javascript"
    And code editor should contain the text "mpgPerCylinder = mpg / cyl;"
    When user closes the current view
    Then the "Scripts" view should be current
    When user clears gallery search
    Then no errors should have been logged
    And no error or warning balloon should have been shown

  Scenario: A sample project opens from the Dashboards gallery into its table view
    When user clicks on Dashboards tree node inside browse tree
    Then the "Projects" view should be current
    When user types "it-network" into gallery search
    And user double-clicks on "it-network" gallery card and the project opens
    Then the "corp_net" view should be current
    And the current view should be a TableView view
    And the table should have 64 rows
    And the "rows" reading of grid should be 64
    And network diagram viewer should be visible
    And no errors should have been logged
    And no error or warning balloon should have been shown
    When user closes all views
    And user clicks on Dashboards tree node inside browse tree
    Then the "Projects" view should be current
    When user clears gallery search
    Then no errors should have been logged

  Scenario: A sample query opens from the Queries gallery in the query editor and runs there
    When user clicks on Platform---Functions---Queries tree node inside browse tree
    Then the "Queries" view should be current
    When user types "postgres employees" into gallery search
    And user double-clicks on "postgres employees" gallery card
    Then the current view should be a DataQueryView view
    And the "postgres employees" view should be current
    And code editor should contain the text "--connection: PostgresNorthwind"
    And code editor should contain the text "select * from employees"
    Given the stand can reach the database of the "Samples:PostgresNorthwind" connection
    When user clicks on play icon
    Then grid should be visible
    And the "rows" reading of grid should be 9
    When user closes the current view
    Then the "Queries" view should be current
    When user clears gallery search
    Then no errors should have been logged
    And no error or warning balloon should have been shown
