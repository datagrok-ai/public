@guide @tutorial
Feature: How-to · Basics
  A how-to of the Datagrok series (features/howto, filmed with `grok-bdd guide`: the @tutorial tag films it as a
  demo clip that outlines what each step presses). The long tour of the window, every move filmed (the lead's
  "no jumps" round): Home and its search box, the sidebar's icons, then Browse with each section opened to show
  what is in it (My stuff's buckets, Spaces, the apps, the Dashboards gallery, the Biologics connection with its
  queries and tables, Platform's sections, Files > Demo; the film hides the stand's customer and test entities),
  demog opened from
  Files > Demo, then the table view around it: the ribbon's menus and icons, the toolbox and its sections, the
  context panel on a column, the status bar's table name, column and row counts and the toggles at its bottom
  right, each named by its tooltip; last, the ribbon follows the data: smiles.csv (molecules) opened from
  Files > Demo > chem brings a Chem menu and peptides.csv (sequences) from Files > Demo > bio a Bio menu. The
  Biologics connection is the stand's own Postgres (no outside database). Nothing is made on the server.
  Round 2 (notes read at twice the time): one note per group of controls, the tooltips and open menus name the
  members (the sidebar's icons, the menus, the ribbon's icons, the toolbox's sections, the status bar's toggles).

  Scenario: Find your way around Datagrok
    Home, the sidebar and Browse, then an open table with its menus, toolbox, context panel and status bar.

    Given user is logged in
    And simple mode is off
    When the video says "Home: one search box for everything on the server"
    And user hovers over home search
    # caption: Sidebar: Browse, Toolbox, Dashboards, Favorites, Help, Settings
    And user hovers over browse tab
    And user hovers over toolbox tab
    And user hovers over "Dashboards" tab
    And user hovers over favorites sidebar tab
    And user hovers over "Help" tab
    And user hovers over "Settings" tab
    # caption: Browse: everything on the server, in one tree
    And user clicks on browse tab
    Then browse panel should be visible
    # caption: My stuff: your recent items, favorites and shares
    When user expands "My stuff" tree node inside browse tree
    # caption: Spaces: folders a team keeps together
    And user expands Spaces tree node inside browse tree
    And user collapses Spaces tree node inside browse tree
    # caption: Apps: the applications installed on the server
    And user expands Apps tree node inside browse tree
    And user collapses Apps tree node inside browse tree
    # caption: Dashboards: every saved dashboard, with a preview
    And user clicks on Dashboards tree node inside browse tree
    # caption: Databases: connections, grouped by database type
    And user expands Databases tree node inside browse tree
    And user expands Databases---PostgresDart tree node inside browse tree
    # caption: A connection holds its queries and its tables
    And user expands Databases---PostgresDart---Biologics tree node inside browse tree
    And user expands Databases---PostgresDart---Biologics---Schemas tree node inside browse tree
    And user expands Databases---PostgresDart---Biologics---Schemas---biologics tree node inside browse tree
    And user collapses Databases tree node inside browse tree
    # caption: Platform: users, groups, plugins, functions, settings
    And user expands Platform tree node inside browse tree
    And user collapses Platform tree node inside browse tree
    # caption: Files: file shares; Demo holds sample data
    And user expands Files tree node inside browse tree
    And user expands Files---Demo tree node inside browse tree
    # caption: Double-click a file to open it as a table
    And user double-clicks on Files---Demo---demog.csv tree node inside browse tree
    Then the "demog" view should be current
    # caption: The menus: what you can do with the table
    When user hovers over "Edit" menu item
    And user hovers over "View" menu item
    And user hovers over "Select" menu item
    And user hovers over "Data" menu item
    And user hovers over "ML" menu item
    # caption: Icons: save, export, viewers, filters, selection, new column
    And user hovers over Save button in toolbar
    And user hovers over "arrow-to-bottom" icon in toolbar
    And user hovers over "Add viewer" icon in toolbar
    And user hovers over "Toggle filters" icon in toolbar
    And user hovers over "All" icon in toolbar
    And user hovers over "Add New Column..." icon in toolbar
    Then toolbox should be visible
    # caption: The toolbox took Browse's place: search, viewers, layouts
    When user hovers over toolbox tab
    And user hovers over Search accordion header inside toolbox
    And user hovers over Viewers accordion header inside toolbox
    And user hovers over Layouts accordion header inside toolbox
    # caption: Context panel: details of what you click
    And user clicks on "Context Panel" status bar toggle
    And user clicks on the "header AGE" area of grid
    Then the context panel should show "AGE"
    # caption: Status bar: the table's name, columns and rows
    When user hovers over "demog" text in status bar
    And user hovers over "Columns: 11" text in status bar
    And user hovers over "Rows: 5,850" text in status bar
    # caption: These toggles show and hide the panels around the data
    And user hovers over "AI" status bar toggle
    And user hovers over "Tabs" status bar toggle
    And user hovers over "Toolbox" status bar toggle
    And user hovers over "Context Panel" status bar toggle
    And user hovers over "Context Help" status bar toggle
    And user hovers over "Variables" status bar toggle
    And user hovers over "Console" status bar toggle
    And user hovers over "Presentation mode" status bar toggle
    # caption: The menus follow the data: open a table of molecules
    And user clicks on browse tab
    And user expands Files---Demo---chem tree node inside browse tree
    And user double-clicks on Files---Demo---chem---smiles.csv tree node inside browse tree
    Then the "smiles" view should be current
    # caption: Molecules bring the Chem menu
    When user hovers over "Chem" menu item
    Then "Chem" menu item should be visible
    # caption: A table of peptide sequences brings the Bio menu
    When user clicks on browse tab
    And user expands Files---Demo---bio tree node inside browse tree
    And user double-clicks on Files---Demo---bio---peptides.csv tree node inside browse tree
    Then the "peptides" view should be current
    When user hovers over "Bio" menu item
    Then "Bio" menu item should be visible
    And no errors should have been logged
