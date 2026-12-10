@guide @tutorial @viewport:1280x720
Feature: How-to · Data
  A short how-to of the Datagrok series (features/howto, filmed with `grok-bdd guide`: the @tutorial tag films it
  as a demo clip that outlines what each step presses). ML > Cluster > Cluster Data runs k-means in the browser
  (dml.kMeans in the Dart client, no script). On iris the dialog takes every numeric column without missing values
  as a feature: the four measurements (iris has no row-number column any more, so nothing is unticked and the list
  is not opened: its tooltip lists them). Show Scatter Plot, ticked first, colors a Petal.Length x Sepal.Length
  scatter plot by the clusters while the dialog is open, so changing Clusters from 3 to 2 is seen redrawing it; OK
  keeps the "clusters" column. With 2 clusters one group holds all 50 setosa flowers (petal length 1.0 to 1.9) and
  the three versicolor with petal lengths 3.0 to 3.3 (rows 58, 94, 99): 53 / 97, checked on the frames; the hover
  on a setosa marker shows its tooltip (Species setosa, clusters c1). Two clusters, not three: the dialog starts
  k-means from a round-robin assignment (no k-means++), and on iris, sorted by species, 3 clusters split setosa in
  two and merge versicolor with virginica for every Normalize choice (in the report of the 05-data clips). iris is
  opened off camera; nothing is made on the server.

  Scenario: Cluster data
    Group similar rows with k-means: pick the columns to compare and the number of clusters.

    Given user is logged in
    And simple mode is off
    And user opens iris dataset
    And the toolbox pane is hidden
    And the context panel is closed
    And the browse panel is closed
    # caption: Cluster Data puts similar rows into groups
    When user picks "ML > Cluster > Cluster Data..." from the top menu
    Then "Cluster Data" dialog should be visible
    # caption: Features: the columns to compare, here all four measurements
    When user hovers over Features input in "Cluster Data" dialog
    Then Features input in "Cluster Data" dialog should contain text "(4)"
    # caption: Show Scatter Plot: the groups, colored, as you set them up
    When user checks "Show Scatter Plot" input in "Cluster Data" dialog
    Then the open tableview should have 1 scatter plot viewer
    # caption: Clusters: how many groups (2 here); the plot follows
    When user enters "2" into Clusters input in "Cluster Data" dialog
    # caption: OK keeps the groups as a new column
    And user clicks on OK button in "Cluster Data" dialog
    Then "Cluster Data" dialog should be hidden
    And the table should have a column "clusters"
    And "clusters" column should have at least 2 distinct values
    # caption: This group: every setosa flower, and three more
    When user hovers over the "marker of row 1" area of scatter plot viewer
    Then no errors should have been logged
