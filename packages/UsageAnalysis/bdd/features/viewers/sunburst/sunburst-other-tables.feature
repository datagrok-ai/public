@viewers @realizes:charts.viewer.sunburst
Feature: Sunburst on ae.csv and spgi-100 — the categorical hierarchy, empty values and colors next to a scatter plot's legend
  The scenarios of the TestTrack case Charts/sunburst that need a table of their own, so they do not pay for the
  demog-1000 sunburst `sunburst.feature` builds: each opens its table, adds the Sunburst from the ribbon's Add viewer
  gallery and picks its hierarchy in the Select columns dialog of the Hierarchy property. A segment is the
  `segment <path>` area and its row count the `rows of segment <path>` reading; `segments`, `hierarchy columns` and
  `include nulls` are readings too. In ae.csv AESTDTC is a string column (its values are not parsed as dates), so the
  date column claimed missing is AEENDTC, as in the md. An empty value's sector is `segment S_PART | (empty)`
  (github-2992). Moved out of `sunburst.feature` on 2026-12-13.

  Background:
    Given user is logged in
    And the package autostarts have completed

  Scenario: Only categorical columns can build the hierarchy (github-2954, GROK-18010)
    ae.csv, opened from Browse, has 35 columns; the dialog lists the string and boolean ones only:
    the date column AEENDTC and the numeric AESEQ and AESTDY are not in its list, while a search for
    AESEV finds it. Then a Sunburst on spgi-100 draws Core and R101 (GROK-18010).
    Given the browse panel is open
    And Files tree node inside browse tree is expanded
    And Files---App-Data tree node inside browse tree is expanded
    And Files---App-Data---Charts tree node inside browse tree is expanded
    When user double-clicks on Files---App-Data---Charts---ae.csv tree node inside browse tree
    Then the "ae" view should be current
    When user clicks on "Add viewer" icon
    And user clicks on first "Sunburst" card in "Add Viewer" dialog
    Then sunburst viewer should be bound to table "ae"
    When user picks "Properties..." from the context menu of the "view" area of sunburst viewer
    And user clicks on "..." button in "Hierarchy" property in context panel
    Then "Select columns..." dialog should be visible
    And the "rows" reading of grid in "Select columns..." dialog should be 30
    And the column list of "Select columns..." dialog should not list "AEENDTC"
    And the column list of "Select columns..." dialog should not list "AESEQ"
    And the column list of "Select columns..." dialog should not list "AESTDY"
    When user types "AESEV" into "Search" input in "Select columns..." dialog
    Then the column list of "Select columns..." dialog should be exactly "AESEV"
    When user clicks on "CANCEL" button in "Select columns..." dialog
    Then "Select columns..." dialog should be absent
    Given user opens spgi dataset
    When user clicks on "Add viewer" icon
    And user clicks on first "Sunburst" card in "Add Viewer" dialog
    Then sunburst viewer should be bound to table "spgi-100"
    When user picks "Properties..." from the context menu of the "view" area of sunburst viewer
    And user clicks on "..." button in "Hierarchy" property in context panel
    Then "Select columns..." dialog should be visible
    When user clicks on "None" link in "Select columns..." dialog
    Then "0 checked" text in "Select columns..." dialog should be visible
    When user types "Core" into "Search" input in "Select columns..." dialog
    And user toggles the "Core" column in the column list of "Select columns..." dialog
    And user types "R101" into "Search" input in "Select columns..." dialog
    And user toggles the "R101" column in the column list of "Select columns..." dialog
    Then "2 checked" text in "Select columns..." dialog should be visible
    When user clicks on OK button in "Select columns..." dialog
    Then the "hierarchy columns" reading of sunburst viewer should be "Core, R101"
    And the "segments" reading of sunburst viewer should be 14
    And the "segment names" reading of sunburst viewer should contain "(empty)"
    And sunburst viewer should report no error
    And no errors should have been logged

  Scenario: Empty values — Include Nulls, and a click on the empty segment (github-2992)
    spgi-100: Stereo Category R_ONE 36, S_ACHIR 34, S_UNKN 18, S_PART 10, S_ABS 2; Series is empty
    in 3 S_PART rows, 3 R_ONE rows and 1 S_UNKN row.
    Given user opens spgi dataset
    When user clicks on "Add viewer" icon
    And user clicks on first "Sunburst" card in "Add Viewer" dialog
    Then sunburst viewer should be bound to table "spgi-100"
    When user picks "Properties..." from the context menu of the "view" area of sunburst viewer
    And user clicks on "..." button in "Hierarchy" property in context panel
    Then "Select columns..." dialog should be visible
    When user clicks on "None" link in "Select columns..." dialog
    Then "0 checked" text in "Select columns..." dialog should be visible
    When user types "Stereo Category" into "Search" input in "Select columns..." dialog
    And user toggles the "Stereo Category" column in the column list of "Select columns..." dialog
    And user types "Series" into "Search" input in "Select columns..." dialog
    And user toggles the "Series" column in the column list of "Select columns..." dialog
    Then "2 checked" text in "Select columns..." dialog should be visible
    When user clicks on OK button in "Select columns..." dialog
    Then the "hierarchy columns" reading of sunburst viewer should be "Stereo Category, Series"
    And the "include nulls" reading of sunburst viewer should be "true"
    And the "segments" reading of sunburst viewer should be 17
    And the "rows of segment S_PART" reading of sunburst viewer should be 10
    And the "rows of segment R_ONE" reading of sunburst viewer should be 36
    And the "rows of segment S_PART | (empty)" reading of sunburst viewer should be 3
    When user presses Escape in grid
    And user clicks on the "segment S_PART | (empty)" area of sunburst viewer
    Then 3 rows should be selected
    And no rows where "Stereo Category" is "R_ONE" should be selected
    And no rows where "Stereo Category" is "S_ACHIR" should be selected
    And no rows where "Stereo Category" is "S_UNKN" should be selected
    And no rows where "Stereo Category" is "S_ABS" should be selected
    When user presses Escape in grid
    Given "Value" category in context panel is expanded
    When user unchecks "Include Nulls" property in context panel
    Then the "include nulls" reading of sunburst viewer should be "false"
    And the "segments" reading of sunburst viewer should be 14
    And the "rows of segment S_PART" reading of sunburst viewer should be 7
    And the "rows of segment R_ONE" reading of sunburst viewer should be 33
    And the "rows of segment S_UNKN" reading of sunburst viewer should be 17
    And sunburst viewer should not have a "segment S_PART | (empty)" area
    When user checks "Include Nulls" property in context panel
    Then the "segments" reading of sunburst viewer should be 17
    And the "rows of segment S_PART" reading of sunburst viewer should be 10
    And no errors should have been logged

  Scenario: A scatter plot's legend color picker does not strip the Sunburst's colors (github-3412)
    Given user opens spgi dataset
    When user clicks on "Add viewer" icon
    And user clicks on first "Sunburst" card in "Add Viewer" dialog
    Then sunburst viewer should be bound to table "spgi-100"
    When user picks "Properties..." from the context menu of the "view" area of sunburst viewer
    And user clicks on "..." button in "Hierarchy" property in context panel
    Then "Select columns..." dialog should be visible
    When user clicks on "None" link in "Select columns..." dialog
    Then "0 checked" text in "Select columns..." dialog should be visible
    When user types "Stereo Category" into "Search" input in "Select columns..." dialog
    And user toggles the "Stereo Category" column in the column list of "Select columns..." dialog
    Then "1 checked" text in "Select columns..." dialog should be visible
    When user clicks on OK button in "Select columns..." dialog
    Then the "hierarchy columns" reading of sunburst viewer should be "Stereo Category"
    And the "segment R_ONE" area of sunburst viewer should contain the color "#1F77B4"
    And the "segment S_UNKN" area of sunburst viewer should contain the color "#9467BD"
    And the "segment S_UNKN" area of sunburst viewer should not contain the color "#1F77B4"
    When user clicks on "Add viewer" icon
    And user clicks on first "Scatter plot" card in "Add Viewer" dialog
    Then scatter plot viewer should be visible
    When user clicks on grid
    And user clicks on settings icon of scatter plot viewer
    Given "Color" category in context panel is expanded
    When user selects "Stereo Category" in "Color" property in context panel
    Then "Color" property of scatter plot viewer should be "Stereo Category"
    Then the legend of scatter plot viewer should list 5 items
    When user hovers over "R_ONE" legend item in legend of scatter plot viewer
    And user clicks on last color picker icon
    Then "R_ONE" dialog should be visible
    When user clicks on CANCEL button in "R_ONE" dialog
    Then "R_ONE" dialog should be absent
    When user hovers over the "segment S_ACHIR" area of sunburst viewer
    And user moves the pointer away from sunburst viewer
    Then the "segment R_ONE" area of sunburst viewer should contain the color "#1F77B4"
    And the "segment S_UNKN" area of sunburst viewer should contain the color "#9467BD"
    And the "segment S_UNKN" area of sunburst viewer should not contain the color "#1F77B4"
    When user clicks on close icon of sunburst viewer
    Then the open tableview should have 0 sunburst viewers
    When user clicks on "Add viewer" icon
    And user clicks on first "Sunburst" card in "Add Viewer" dialog
    Then sunburst viewer should be bound to table "spgi-100"
    When user picks "Properties..." from the context menu of the "view" area of sunburst viewer
    And user clicks on "..." button in "Hierarchy" property in context panel
    Then "Select columns..." dialog should be visible
    When user clicks on "None" link in "Select columns..." dialog
    Then "0 checked" text in "Select columns..." dialog should be visible
    When user types "Stereo Category" into "Search" input in "Select columns..." dialog
    And user toggles the "Stereo Category" column in the column list of "Select columns..." dialog
    Then "1 checked" text in "Select columns..." dialog should be visible
    When user clicks on OK button in "Select columns..." dialog
    Then the "hierarchy columns" reading of sunburst viewer should be "Stereo Category"
    And the "segment R_ONE" area of sunburst viewer should contain the color "#1F77B4"
    And the "segment S_UNKN" area of sunburst viewer should contain the color "#9467BD"
    And the "segment S_UNKN" area of sunburst viewer should not contain the color "#1F77B4"
    And no errors should have been logged
