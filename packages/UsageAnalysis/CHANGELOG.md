# Usage Analysis changelog

## v.next

* core#2407: AI usage, Benchmarks dashboard: Looked up the chat of a turn and counted the builds without creating every distinct string
* [public#4994](https://github.com/datagrok-ai/public/issues/4994): Installation time and Execution time subviews are not restored by F5 or a link
* [public#4987](https://github.com/datagrok-ai/public/issues/4987): Log and Errors filter panels get another set of filters on every Apply
* core#2373: BDD: Updated the Projects features for the redesigned Save project dialog (include checkboxes, Live | Snapshot, editable creation script, dependencies, copy-link icon)
* core#2588: Test Track: Fixed an error in the report table when its current row is cleared (Esc)
* core#2366: Overview: Fixed the first click on empty space after a bar click being ignored instead of clearing the selection
* core#2366: Errors: Fixed a second click on a Top errors bar not clearing the filter it applied
* [core#1946](https://github.com/datagrok-ai/core/issues/1946): Packages: Fixed Details in the context panel failing when the Events or Functions tab had not been opened yet

## 2.8.1 (WIP)

* BDD and TestTrack: The Hit Design campaign step, the substructure-filter step and the specs `chem-panels-chemistry-mixture` and `chem-substructure-search-top-menu` read molecules by Chem's engine in effect (`Chem:getChemModule`: Crux, or RDKit in RDKit mode) instead of RDKit.js; `st-lifecycle-molecule-column` waits for `Chem:getChemModule`

## 2.8.0 (2026-11-27)

* Reports widget: Report descriptions use the full width of the card, cut with an ellipsis instead of at 30 characters, with the full text in the tooltip
* Usage widget: System shows how many services run and names only those that do not, instead of a list that scrolled inside the card; hovering it lists every service
* core#1765: Detectors: Declared the column types the semantic type detectors check, so the platform no longer calls them for other columns
* Release dashboard: Tickets read GitHub issues instead of Jira (needs the `githubToken` credential)
* Test dashboards: Ticket verdicts read GitHub issues instead of Jira
* Test dashboards: Fixed the Test Track tickets status column
* Removed Jira ticket creation (the Jira connection, Create JIRA ticket, Test Track's Jira Tickets pane)
* Reports: Added a Ticket column with the report's GitHub issue (needs the `githubToken` credential)

## 2.7.2 (2026-11-17)

* Release dashboard: The Stress alert compares speed (tests per second) and median test duration of the latest sweep with the best sweep that completed the full suite and with the latest release branch, and reports an incomplete sweep; the Stress tab charts speed next to the median duration
* Release dashboard: Fixed the Stress tab and alert ordering builds by image build date, which several builds can share, instead of by when the sweep ran
* Tests: Added `trellis-plot-scatter-labels.feature` (core#1644: a scatter plot in a trellis cell labels at most 20 selected rows, Never hides them, the full-screen cell labels as a standalone plot), read through the trellis's new `cell labels shown <cell>` and `full screen labels shown` readings
* Tests: Added `edit-tooltip-guidance.feature` (the Edit Tooltip dialog's Use tooltip choices, hover help, status line and warnings, Design custom tooltip in the viewer's own mode, Remove/Reset group tooltip); the tooltip features read the dialog's new option labels "Table (shared)" and "<Viewer> only"
* Release dashboard: Fixed the Stress chart placing builds by name instead of by date, which hid the latest run among older ones
* Tests: Retired the known failures of [core#626](https://github.com/datagrok-ai/core/issues/626), [core#467](https://github.com/datagrok-ai/core/issues/467) and GROK-20535, fixed in the core; the routing scenario claims the core's 'Project "<name>" was not found'; the dock-layout feature closes the Dashboards panel it opens (left open, its SAVE beside every later table view's ribbon Save made "Save button" ambiguous); the app dashboard feature waits for Usage Analysis' toolbox before it picks a tab
* Release dashboard: Fixed the Overview, Tests and Benchmarks showing no data: the per-build pivot relied on `first()` of string columns, which the dataframe pivot drops
* Release dashboard: The Overview fills each card as soon as its own source answers instead of waiting for the slowest one, and logs a source that fails
* Release dashboard: Stress summaries are cached per build, so the Stress card and tab no longer wait minutes for a 20-build aggregation
* Release dashboard: The tests query returns only actual runs, Overview and Tests share one result, and the queries no longer run three times on open
* Release dashboard: The Vulnerabilities card counts the platform's bleeding-edge images; plugin and tool images are shown as a separate figure
* Metrics: Moved to the platform: Browse > Platform > Health > Metrics
* Cloud Logs, Service Logs: Moved to the platform as one explorer with stored and live service logs: Browse > Platform > Health > Logs
* [core#239](https://github.com/datagrok-ai/core/issues/239): Projects: The app is saved with a project and reopens on the same tab, sub-view and filters
* Filters: Fixed the groups filter reaching the address bar and package links as `users`, so a shared link dropped it
* [core#637](https://github.com/datagrok-ai/core/issues/637): Tests: Updated the line chart styling BDD scenario and the line chart and annotation region TestTrack specs to set opacity through the color alpha
* [#3924](https://github.com/datagrok-ai/public/issues/3924): Tests: Added BDD features for category order: box plot, scatter plot (with molecules), line chart, bar chart, pie chart, 3D scatter plot, trellis plot, the order shared by all viewers and everyday workflows
* Tests: Added BDD steps to the existing scenarios for closed bugs (a favorite opened once, Delete Project, column groups, toolbox search and Extract Rows, the script view's menu, a query address), viewer interactions (Sankey and Chord clicks, timelines under the Filter Panel, Globe, the confusion matrix tooltip, PC plot Save as PNG) and dialog cases a user meets (the Save dialog with its only table left out, an emptied name, a taken group name, Invite a Friend, the own account without Disable..., a Share dialog with nobody picked), and an Apps > Plates journey; checks that are not a gesture went to ApiTests, package and Dart tests, and each folder's MISSING.md says in one `Won't do` line what was left out
* Metrics: Added data growth (Postgres tables and categories, storage by nature and location, GC deleted and pending, growth alerts)
* Metrics: Added a drill-down from a route's error rate to its failed requests, their errors and log
* Metrics: Removed the Share button; the Metrics app URL no longer repeats `/metrics`
* Metrics, Reports, Service Logs, Cloud Logs: Moved from Browse > Platform > Admin to Platform > Health, next to Alerts
* Cloud Logs: Opens on this instance's platform events of the last hour instead of an empty CloudWatch form; choosing CloudWatch loads its log groups
* Cloud Logs: Fixed the Platform events source, which failed on every run
* AI Usage: Added a dashboard of the assistant's requests: counters of requests, users, tokens and estimated cost, usage over time by model, usage by user and by group, filters, the requests grid, and a request's details, prompt, answer, tool calls and chat in the context panel
* Toolbox: Fixed the Groups, Packages, Tags, Categories and Projects inputs, which were disabled on every tab
* Tests: Added BDD features for the table-view shell (`bdd/features/table-view/`): column edits and their undo (remove, rename, color coding, Ctrl+Shift+R, Column Properties with F2, Change Type), the Data menu dialogs (Join Tables, Compare Tables, Unpivot, Split Column, Batch Edit, Anonymize, Categorize), the Select menu and Add Rows, the shell shortcuts and the Column Manager, a table renamed from the Table Manager, and a folder and a file created, renamed and deleted in Files (`browse/files-lifecycle.feature`); findings filed as [public#4461](https://github.com/datagrok-ai/public/issues/4461), [core#1220](https://github.com/datagrok-ai/core/issues/1220), [core#1225](https://github.com/datagrok-ai/core/issues/1225), [core#1231](https://github.com/datagrok-ai/core/issues/1231), [core#1235](https://github.com/datagrok-ai/core/issues/1235) and [core#1236](https://github.com/datagrok-ai/core/issues/1236)
* Tests: Added BDD regression scenarios for closed viewer issues, folded into each viewer's own journeys where they share the scene (filter panel, scatter plot, legend, line chart, histogram, heat map, bar chart, box plot, color coding, correlation plot, form, grid, matrix plot, network diagram, pie chart, pivot table, radar, sunburst, tile viewer, tooltips, tree, trellis plot, word cloud and what every viewer inherits), with a regression journey for the filter panel and one for the trellis plot's inner bar charts, and a feature for the scatter plot's dragged labels; the legend's arrow keys ([core#1159](https://github.com/datagrok-ai/core/issues/1159)) are a @known-failure, and what the steps cannot claim yet is in each folder's MISSING.md
* [core#1158](https://github.com/datagrok-ai/core/issues/1158): System Activity: Added the e-mail confirmation and password reset and change audit records
* Test Track: Fixed the search box throwing on regular-expression characters such as "(" or "["; it now matches the typed text
* Tests: Added a BDD scenario for a "(" typed into the categorical filter card's search, which threw a regular-expression error
* Tests: Retired the known failure of a run link without a required value ([core#446](https://github.com/datagrok-ai/core/issues/446)): the scenario that opens the link now claims its warning, which a later scenario could never see; the Source link that keeps an unticked parameter until a reopen is now [core#1127](https://github.com/datagrok-ai/core/issues/1127)
* Tests: Closed BDD gaps in the viewers against their TestTrack cases and old Playwright specs: new features for the bar chart, box plot, histogram, pie chart, line chart, density plot, correlation, matrix and PC plots, statistics, pivot table, scatter plot legend, grid, filter panel, legend, NaN/Infinity, map, tile viewer, markup, network diagram, NX, forms, tree, sunburst, radar and the Biostructure/NGL ligands (GROK-17967), exact counts in place of "fewer than" claims, and a MISSING.md per folder for what the steps cannot reach; the Tree's first Shift-click ([public#4393](https://github.com/datagrok-ai/public/issues/4393), fixed meanwhile) and the Correlation plot's selection ([core#1087](https://github.com/datagrok-ai/core/issues/1087)) claimed as they work; [core#1089](https://github.com/datagrok-ai/core/issues/1089) and [core#467](https://github.com/datagrok-ai/core/issues/467) as `@known-failure`s
* Tests: Added BDD scenarios for script and query results through a project and REFRESH, REFRESH bringing back deleted rows of a visual query, the Recent activity view (its feed, its calendar's busiest day, its address), the Curve Fitting and Assay Curves demos, and the manual sections of the calendar, word cloud and form viewers; what they cannot claim yet is in bdd/features/viewers/calendar/MISSING.md and viewers/form/MISSING.md
* Tests: Added BDD sharing features: a shared layout applied by the second account, the Sharing pane of a shared connection (core#977 as a `@known-failure`), Full access and All users picked in the Share dialog, and two accounts in the chat of a shared query (`bdd/features/sharing/`), with `MISSING.md` for what the steps cannot reach yet; who may see, change or lose a shared entity is left to the ApiTests permission tests
* Tests: Added BDD scenarios for the tree map (Show Selected Rows, Row Source Selected, [#935](https://github.com/datagrok-ai/public/issues/935), [#2131](https://github.com/datagrok-ai/public/issues/2131)), the heat map ([#2927](https://github.com/datagrok-ai/public/issues/2927), [#2901](https://github.com/datagrok-ai/public/issues/2901), GROK-16239, [core#376](https://github.com/datagrok-ai/core/issues/376), [#182](https://github.com/datagrok-ai/public/issues/182), GROK-18672, GROK-17776) and the 3D scatter plot look and interaction (GROK-19048, [#398](https://github.com/datagrok-ai/public/issues/398))
* Tests: Translated the Projects TestTrack section into `bdd/features/projects/`: saving a project through the ribbon's Save dialog and reopening it from its Dashboards card (with Data sync on and off, a copy with Data sync turned back on, copies with link and with clone, a table left out and dropped back in through the Dashboards panel), sharing, renaming, Copy items, favorites, Save as Zip and deleting from the card, projects built from a file, a script, a file in a space (core#627 as a `@known-failure`), northwind files linked and saved from Files and from a space, a pivot published into a project, moving a project between spaces with access inherited from a shared space, renaming the sources of a pivot and a join (core#188) and a query under a join (core#628 as a `@known-failure`), a dashboard on a query with a URL parameter (its Toolbox > Source link, alias and saved values; core#569, core#630 and core#568 as `@known-failure`s), a function run from its URL (core#446 as a `@known-failure`) and the Save dialog's Presentation mode switch; the ticket regressions for GROK-15135, GROK-17700, GROK-17765, GROK-18454, GROK-18472, GROK-19580, GROK-19726, GROK-19788, GROK-20006, GROK-20013, GROK-20174, GROK-20197, core#460, core#463 (a `@known-failure`) and GROK-19792 (its display-name half as a `@known-failure`); the NorthwindTest cases (gated on the DbTests package's PostgresTest connection)
* Tests: Reviewed the Projects BDD: the features run in the parallel lanes but complex and move (they drag onto nodes of the account's Spaces tree, which other features change meanwhile) and the two NorthwindTest sharing features (one sweeps the second account's connection grant the other gives); spaces, queries and scripts that are not the subject go in through the API; claims other projects features already make and the UI cleanups dropped; cars instead of demog where the size is not the point; known failures pinned to their lines; added the custom creation script case (the newest file on reopen), and GROK-20535 (a visual query's parameter value lost on reopen) and the reopen of GROK-20013's copy (the in-place join replayed, no ticket yet), both known failures; moved the NorthwindTest cases into the suite behind a gate on the DbTests PostgresTest connection, the second account's grant on it swept, and the second account's opens of the shared table project (the share does not bring the connection) and of the shared query project (it fails deleting the query's view) pinned as known failures, no tickets yet
* Tests: Added BDD features for a pivot saved after its source table is closed (core#531), a Save as Column column in a data-sync project (core#602), two projects saved under one name (core#546), a dashboard named like its query moved into a space (core#563), a tag added by an account the project is shared with for viewing (core#296) and a table renamed from the status bar (core#626), all as `@known-failure`s, and an OK clicked as soon as the Save dialog opens (core#945) and the Source link of a dashboard on a query with a list parameter (core#567); retired the known failures of core#568 and of core#630's alias right after the save; the API and server tests and the steps requested for the other open project tickets are in bdd/features/projects/MISSING.md
* Tests: Retired the network diagram's known failure: its Shift-, Control- and Control+Shift-click scenario runs in full now that the viewer reads the click's own modifiers
* Tests: Added `bdd/features/general/find-and-replace.feature` — the Find and Replace dialog's column predicates, its options and kinds of columns once each, the messages for a predicate naming no column, an invalid pattern and a replacement a number column cannot hold, and the undo kept by a replace with no rows in scope (core#837, core#838, core#890, core#891)
* Tests: Added BDD features for the color coding editor: the linear, conditional and categorical editors (a category's colour picked from its bar), Apply to both ways, Edit scheme (a stop's colour, Below min), Bin..., Pick Up / Apply Coloring from the header menu, text coloring through Extract, with MISSING.md for what the steps cannot reach
* core#825: Tests: The line chart legend feature expects the legend to list only the Y column / category pairs with data (HEIGHT / UC has none, so 11 and 17 items where it counted 12 and 18)
* GROK-20884: Removed the Update events and Reports migration queries: they ran as the read-only System:Datagrok and always failed
* GROK-20884: Errors: Top errors and Top source come from the server's error metrics, by stack signature; a row's context panel shows its error incident and alert to users with Manage Alerts
* GROK-20884: Errors: Top errors and Top source say they need View Telemetry instead of failing; the Alert pane finds the incident of an error without a stack trace and says when it needs Manage Alerts; a Top errors bar of errors without a stack trace filters to them. Removed the unused TopErrors and TopErrorSources queries
* GROK-20884: Log: An event's Timeline button opens what happened in its session around it (its events and requests) as a table
* GROK-20881: Reporting: Fixed a batch change blanking the assignee of every row it touched. The handler wrote back fields the payload did not carry, which a rule with no assign action already did and resolving a selection now would
* Tests: Translated the Tooltips TestTrack section into BDD in `bdd/features/viewers/tooltips/` — the Tooltip group of every viewer's context menu, the grid's tooltip and Show Visible Columns In Tooltip, the default tooltip shared by the plots and the grid, Hide and Show Custom, the Edit Tooltip dialog (search, picking columns), a viewer's Show Tooltip and Row Tooltip, and the line chart's Edit Aggregated Tooltip with the aggregations a point's tooltip then shows — with the TestTrack cases updated to the behaviour confirmed as intended (the grid's default custom tooltip, Hide switching off every tooltip of the table, a custom tooltip with no Row Tooltip) and `MISSING.md` listing the steps still needed
* Tests: Added `bdd/features/layouts/layout-names-tags.feature` — a layout saved from the toolbox's Layouts section, renamed in the context panel, tagged with the Tags pencil, found by the section's filter by name and by tag, and — with the table opened again — listed under the new name with its tag and applied by a click on its card; the context panel title keeping the old name (GROK-21137) and Edit tags... putting the old name back (GROK-21138) are `@known-failure`s. The library gained the `layouts filter` element, the `details field` kind (a row of an entity's Details table and its pencil), and `the title of context panel should be {string}`
* Tests: Closed the Trellis plot TestTrack gaps in BDD — seven new features in `bdd/features/viewers/trellis-plot/` (Use in Trellis from five viewers, the viewer's Filter formula, a cell's context menu, To Script, the inner viewer's tab, two undo/redo cycles, the selector strips and the full-screen cell, the curves table with the Multi Curve viewer, On Click set in the context panel, axes without Global Scale, the Y range slider, paging ends, packing, Pick Up / Apply, inner color coding, category scrolling by drag and wheel) with `MISSING.md` for the rest
* Tests: Translated the General TestTrack section into BDD in `bdd/features/general/` — logout and the login form, the profile name, the Table Manager (its rows, a row click, Open as table), the table view's Search box, molecules exported to CSV as SMILES, and the tab order through a project — with `MISSING.md` keeping only the gaps still open
* Tests: BDD features keep to what only the browser shows and stay fast — scenarios an API or package test covers removed (spaces, roles, users, connections, scripts, sticky meta, Biostructure, sequence translator), spaces made through the API, Database meta claimed on the server instead of after five reloads and swept when a feature starts, the queries gated on PostgresTest
* GROK-21108: Tests: The favorites features follow Add To Favorites becoming a submenu ("Only for me" and every group the account may edit; picking a target again takes the entity out, as Remove from favorites did) and files getting the star and the menu item
* Tests: Translated the Charts, BiostructureViewer and SequenceTranslator TestTrack sections into BDD (`bdd/features/viewers/{sunburst,radar,timelines,tree,sankey-chord,charts-gallery}`, `bdd/features/biostructure-viewer`, `bdd/features/sequence-translator`)
* GROK-21098: Toolbox: Fixed the app failing to load when a filter-options query was cancelled during startup
* GROK-21091: Release: Fixed an Overview error when the stress tests query returned no result
* Tests: Translated the Sticky Meta TestTrack section into BDD — four features / 31 scenarios in `bdd/features/sticky-meta/` (an entity type and a schema from creation to deletion; metadata written for a molecule cell, as sticky columns and for selected rows; the metadata found again in a clone of the table, a new view, an exported file, a project, the project moved into a space, after a reload and after another account has signed in on the page and the running one has come back, removed by Clear values for the schema and no longer shown once its schema is deleted; the Database meta of a NorthwindTest schema, table and column), with the vocabulary the library has today and `MISSING.md` listing the steps and signals still needed
* Tests: Closed the Browse and Apps gaps in BDD — five new Browse features (`browse-apps-matrix`, `browse-gallery-filters`, `browse-node-matrix`, `browse-routing`, `browse-shell-modes`) and the existing nine extended (Refresh and Find path with their end signals, Recent and Favorites read back from the server, a file shared through the tree, a connection another user cannot see, addresses followed inside the app); four Apps demo features (`demos-bioinformatics`, `demos-cheminformatics`, `demos-data-access-compute-curves`, `demos-visualization`) that open each client-side demo from the tree and claim what it shows, ending on the `demo-loaded` event of the Tutorials demo app
* Home: Fixed the Open Usage Analysis link of the Usage widget, after which Home came back in front of the Overview view it opened
* Tests: Translated the Viewers/NX TestTrack section into `bdd/features/viewers/nx/`: `nx-chain`, one journey over five saved projects (linked tables, calculated columns, viewers over linked tables, formula lines and legends on tabbed viewers, scaffold and chem filters), and `legend-backward-compatibility` (the legend position of a pre-NX layout); the annotation regions and formula lines features moved to `packages/PowerPack/bdd`
* GROK-20977: Tests: Added `expression-filter-all-columns.feature`, the Expression filter card with Column set to All Columns over every column type
* [#4123](https://github.com/datagrok-ai/public/issues/4123): Usage Analysis: Add the ability to create a CSV report from the results of each tab
* Tests: Translated the Queries, Scripts and Connections material into BDD — 23 features / 77 scenarios in `bdd/features/{queries,scripts,connections}/`, from the TestTrack cases and the `playwright-public` specs: a query from creation to deletion, parameterized and visual queries, transformations (read back from the server), the Post-Process and Layout tabs, a query result saved as a project, every column of a schema in the context panel, the Scripts view, editor, Signature Editor and a run from every table source and the console, and the connection dialogs, browser, schema view, SPARQL provider and OpenAPI import. Script runs are JavaScript and Grok; R/Python/Octave/Julia/NodeJS/Pyodide runs, connection TEST answers and cases that need database credentials are left out by the bdd scope rule. New package bindings for the three areas and a shared layout cleanup; the library gained the queries/scripts/connections fixture sources and server claims, the code editor, console and browser-alert steps, a row-count claim that waits for the view, the context menu aimed at the visible part of a clipped row, and the chat and server-request helpers the suites had been re-implementing
* Tests: Translated the Annotation Regions and Formula Lines TestTrack sections into `bdd/features/viewers/annotation-regions/` and `bdd/features/viewers/formula-lines/` — ten new features, 66 scenarios: hovering and clicking regions (an overlap selects the rows both share, Control and Shift compose the selection), where a region title is drawn and what must not move it (GROK-20157, GROK-20158), regions on the line chart and the density plot, drawing on every viewer and editing from the region's own menu, a layout round trip, the Tools menu, the Annotations group of a numeric axis, the Formula Lines dialog and the look it writes, and the fixed defects around formula lines (GROK-19334, GROK-16214, GROK-20458). New library phrases for it: an edge or corner of an area (`left edge of x axis`, `top left corner of region Older`), the overlap of two areas, an area's place remembered and compared after a change, an area lying inside, above or beside another, a table tag set through the API, and a between-selection claim. Three scenarios carry `@known-failure`: a band title the strip cannot take is not drawn in the data (GROK-20388), Auto Layout off loses it the same way, and a resized line chart drops its band title
* Tests: Closed the gaps between the grid features and the TestTrack grid scenarios: four new features in `bdd/features/viewers/grid/` — `grid-persistence` (appearance and geometry back from a layout over a fresh view and from a project), `grid-pinning` (every item of the Pin menu, moved here from `grid-columns`), `grid-column-groups` (Group columns..., the band and its colour, the colours back from a layout and the groups back from a project, GROK-17441/17442/17505/18213) and `grid-forms-column` (Design a Form..., the two HTML forms) — and the existing ones extended with the two-level Sort dialog, the Order or Hide Columns type filter (GROK-19333/20167), the status-bar column manager across tables (GROK-19332), Tab wrapping at the row edges, linked column resizing, sideways scrolling (GROK-19753), the tooltip Columns and None settings, Pick Up / Apply, the Style background against colour coding (GROK-18638), Selected Rows Color, mouse selection, auto-append, Editable by and the clipboard's column order. New library phrases for it: the `editor` part of a property row (the colour picker step then finds the swatch in the popup it opens as well as in a dialog), the clipboard's lines, and the own and the second account's login typed into an input, the status-bar column manager as `column manager`, and the grid's overlay canvas as `grid overlay` - the element a key has to reach for Escape to clear the current row. The second table of `grid-viewer` is a 100-row subset of demog-1000 instead of spgi-100
* BDD: Added the Browse suite — 9 features, 43 scenarios over the Browse panel and its toolbar, the tree and its keyboard, browsing versus persistent views, Files, My stuff, Platform, Databases, Apps, Dashboards, the context panel and menus, and the per-section error matrix. Translated from the manual cases rather than from the old specs, and each feature states what it did not translate and why
* Tests: Translated the Users, Groups and Roles TestTrack specs and `playwright-public/user groups` into `bdd/features/users-groups-roles/` — 9 features / 65 scenarios. The features share two fixture users made once per stand (a user cannot be deleted), only the creation feature adds users, and every membership is claimed on the server as well as in the pane that shows it
* Tests: Translated the Legend TestTrack section's manual cases into features: `legend/legend-across-viewers`, `legend-filtering`, `legend-placement` and `legend-structures`, plus new scenarios in the scatter plot and line chart legend features — seven viewers with one legend column, colors from the grid and from the legend's picker, filters of every kind, the splitter, Position Auto, Visibility Auto, corners and the mini icon, molecules in the legend, each through a layout and a project; the known-failure mark on the layout that holds a histogram viewer is off (the filter panel's save before its first build was fixed in the core on 2026-09-15), and in review the corner claim reads the mode the legend publishes instead of its inline styles, and the splitter drag shares the area drag's pointer sequence
* Tests: Closed the remaining Viewers BDD gaps against their TestTrack mds — seven new features (line chart layout and styling, Row Source MouseOverGroup and rebound, the scatter plot's conditional legend, trellis plot persistence, docking by the title bar) and twenty-five extended; in review the viewer menu is walked group by group (a series' "Chart type" no longer lands on the chart-wide "Chart Type"), ordinals count visible viewers only (the Home page keeps hidden ones), and the docking drop waits for the wheel item's hover mark, which the core now keeps above the tab strip's drop zones; the GROK-20900 known-failure mark is off (fixed in the core on 2026-09-15).
* Tests: The filter panel's suspended card advertised its own on/off checkbox as disabled (`aria-disabled` on the whole card host, so Playwright and a screen reader could never switch it back on): the attribute is on the card body now. The AND/OR word of a text, expression, multi-value or combined boolean card is `filter-mode-toggle`, and a hierarchical node's box carries `aria-checked` (true, false, mixed) — three package steps that read the DOM around those gaps are gone
* Tests: The filter panel's summary scenario now states the product's real behaviour instead of a defect: the full list of active filters, the viewers' share included, is the tooltip of the "?" icon in the Filters title bar, where every source names itself as "column: criterion". Its known-failure tag is gone, the scatter plot's zoom, the bar click, the pie slice, the PC plot slider and the trellis cell are each claimed by the line they write, and `help icon of <viewer>` is a phrase of the library now
* Tests: Closed the filter panel's BDD gaps against its TestTrack md — five new features (Expression and Text cards, the cloned view, linked tables, saved states, the indicator with viewers filtering) and new scenarios in the ladder, entry points, categorical, hierarchical, combined boolean and compose-with-viewers features: header drags (a pinned one too), Column Properties' Add filter, card reordering, hidden columns, Select Columns, Multi Value and Filter to Column, Radio/Multi-Select, a pasted list, Ctrl+Z, the tri-state tree, Escape on the panel, and one click-filter outline over the bar chart, pie chart, trellis and PC plot
* GROK-20891: Reports widget: Fixed the Home page widget failing with `Cannot read properties of undefined (reading 'renderIcon')` when a report has no reporter
* BDD: Corrected the line-chart lasso test to close its checkbox menu before dragging and removed its stale known-failure tag. Fixed Spaces fixture cleanup and stale Browse nodes; file operations now require the test space to be current. Box-plot shortcut checks target the viewer explicitly. Rechecked and documented the remaining viewer failures
* GROK-20874: System Activity: Added a tab listing the platform-level audit records datlas now writes — logins, logouts, failed logins, impersonation, admin session start/end, developer-key generation, settings and log-settings changes, and server starts — as a filterable grid with a per-type timeline (`SystemActivity` / `SystemActivitySummary` queries); a row's parameters open on the context panel. Tabs whose names contain spaces now route by their space-free lowercase name
* Metrics: The tab reads request latency, per-route statistics, the function-call queue, connections, database size and the `pg_stat_statements` rankings from `grok.dapi.admin.getMetrics()` (the new `/api/admin/metrics` endpoint) instead of its own SQL; routes are the server's route templates (`/users/{id}/picture`), and the server picks the `pg_stat_statements` column names, so the Pg12 query variants are gone. Added a Queue card (queued + running function calls) next to Connections
* Tests: Fixed BDD clipboard, selection, and row-deletion shortcuts on macOS through shared platform-aware key bindings. Line-chart deselection, trellis additive selection, and Forms card selection now recognize Command. Layout-loading steps wait for the restored viewers to finish rendering. Fixed the core resize signal that could report the grid ready before its mouse-handling canvas was sized.
* Tests: Fixed the context menu of anything that is not a viewer — a tree node, a card, a list row — which the flake fixes had broken: `menuPoint` awaited the viewer's own `settle` and `stableArea` on every element, and both throw for a non-viewer (the first synchronously, past any `.catch`; the second inside a frame callback, where the wait never ends), so every Spaces feature failed on its first right-click. The viewer is looked up without throwing now and the waits are skipped for anything else. And the Spaces claim "N spaces named X should be on the server" carries the 60 s budget the dialog-close claim already had: a root space's save takes 4.8 s alone and 18 s with four features creating at once on a local stand, which is what left the Create Space dialog open past a 15 s budget. Spaces 10 of 10 under four-worker load.
* Tests: Fixed the viewer suite's flakiness tail — a full run was landing at 118-120 of 121 with a different feature failing each time. The largest cause by far was the platform's column picker, typed into four different ways in four files: its search box does not exist until a letter is typed at the selector (which does not reliably keep the focus its own mouse-down gave it), that letter lands in the box at an unpredictable moment (`"SEX"` came back `"EXS"`, `"RACE"` as `"RACER"`), and a mangled name matches no column, so the picker stays open having taken nothing and shows the row the pointer previewed — which is how `user picks "HEIGHT"` came back `WEIGHT`. All four callers go through one `pickInColumnGrid` now. Also: a dock layout pass took back the size `user resizes <widget> to` writes (the statistics journey then read a grid with `med` and `stdev` off screen), a gesture read the area it aims at before the viewer had finished laying it out, and a throw inside an `expect.poll` callback ended the poll instead of retrying it. A `@known-failure` scenario now runs on a 3 s assertion budget instead of the suite's 15 s, which was about 100 s of every run spent proving what the tag already says
* Tests: Closed the viewer suite's last four intermittent failures at their causes, in the library. A right-click meant for the pivot's `grid header` landed on the cell below it after a Title was set (one in twelve targeted runs): the title's auto-sizing text area grows on a 100 ms resize poll, after the render the gesture had waited for, so the core now sizes a viewer title in the same pass that sets it, and a gesture also waits for the area's rectangle to agree on three consecutive frames. The grid's cell editor was typed `51` and committed `1`, and the histogram's range input took a click without the focus and sent `18` into a grid cell instead: typed text is now read back and retyped until the editor holds exactly it, an editor that already has the focus is not clicked, and `user enters … into the … area` repeats its click until an editor inside the viewer owns the focus — and that verification found the product cause behind all three, a table view focusing its grid on a one-second timer after it opens, whatever the user is typing (fixed in the core, together with the tile viewer designer's column chooser crashing on every open since the morning's merge — its `isListed` was typed for a `Column` while the list holds `GridColumn`s). The Forms `@known-failure` on the header sort now states the precondition its defect needs (no current row after the double-click), so a pass names the reason
* TestTrack: Bio Analyze expected the Activity Cliffs dialog to be titled `Activity Cliffs`; the sequence viewer is now `Sequence Activity Cliffs`, which failed the umbrella spec on FASTA, HELM and MSA alike

* Tests: Translated every viewer TestTrack folder that was left into `bdd/features/viewers/` — the line chart, density plot, correlation plot, matrix plot, tree map, heat map, calendar, markup, network diagram, statistics, word cloud, forms viewer and GIS map. 44 new features / ~290 scenarios, bringing the project to 121 features that run in 3.6 min on four workers. Eleven viewers got an automation surface, ten of them their first, so the old specs' pixel arithmetic became readings: the correlation plot reports every pair's coefficient and every cell's text and colour instead of being probe-clicked into place, the matrix plot reports a signature per cell and drops a 106-line ink-settle helper, the tree map reports the rows behind every leaf instead of a hunted tooltip, the calendar reports its day, weekday and month cells, and the word cloud reports each word's box and count instead of a private echarts structure. The line chart's `lines` reading was returning 2 where the chart draws 12 under a multi-column split. Twenty-one step phrases moved out of package bindings into the library, two package files disappearing entirely; the `/bdd-translate` skill now carries the rule for when a binding belongs in the library
* Tests: Translated the remaining viewer TestTrack specs into `bdd/features/viewers/` — the trellis plot, tile viewer, pivot table, pie chart and PC plot folders, and the four specs that sit directly in `Viewers/` (annotation regions, colour coding, row source, NaN/Infinity). 38 new features / 262 scenarios, bringing the project to 77 features / 537 scenarios that run in 2.2 min on four workers. The pivot table's inner grid is re-exported as hit areas, so its scenarios click the cells and headers the viewer drew instead of the old spec's hard-coded offsets, and the two checks its spec called manual-only are now automated. Row Source is one journey that puts seven viewers on one table view and reads the same row count off all of them, so a viewer that ignores the setting is the one number out of line; colour coding covers what a colouring keeps across an off/on, a Pick Up / Apply, a link to another column and an inversion, always against the colour the grid renderer resolved rather than the tag
* Tests: Translated the grid, scatter plot, histogram, form and filter panel TestTrack specs into `bdd/features/viewers/`, and added the legend's interaction journey — 26 new features / 167 scenarios, bringing the project to 39 features / 276 scenarios that run in 1.9 min on four workers. Each viewer now reports the regions and readings its claims rest on, so the features click what the viewer drew instead of guessing offsets
* Tests: Added the first `grok-bdd` project (`bdd/`, tier `viewers`): `features/viewers/box-plot.feature` covers the whole of the TestTrack box-plot spec as 13 Gherkin scenarios in one `@journey`, compiled into a committed Playwright spec and green in 14 s against localhost (6 s of it the login and the open)
* TestTrack: Fixed 104 specs failing at login — every spec shared one session token, and the relogin scenarios POST /users/logout, which invalidates that session server-side for every spec logging in afterwards; each browser context now mints its own session
* Release: Added a Benchmarks tab to the `/release` dashboard, fed by the new `ReleaseBenchmarks` (per build, instance- and branch-scoped) and `ReleaseBenchmarkVersions` (per release line) queries. One row per benchmark with a duration sparkline over the last builds and a second over release lines (`1.26` → `1.27` → `bleeding-edge`), a per-package summary, and a drilldown. A benchmark is flagged slower when its latest run exceeds the median of the prior builds in the window, or the previous release's average, by more than the tab's threshold (default 20%); the Overview grows a Benchmarks card and raises a "slower than expected" alert listing each regression with both deltas
* GROK-20687: Cloud Logs: Fixed the archive tab being unusable on a managed instance — it required an archive connection to be picked, but a SaaS tenant has none and reads the bucket with its pod role, the same contract the CloudWatch tabs already used. The Prefix box also defaulted to `cw/`, which on a scoped instance resolved under the scope again (`cw/tenant-x/cw/`) and listed nothing; it now defaults to empty
* GROK-20687: Added a Cloud Logs explorer (`/cloud-logs`, admin-only) over the three log tiers: this instance's own events, the CloudWatch hot tier (30 days, filterable by group and time range), and the write-once S3 archive — listed by key prefix, then decoded on selection. Backed by the new `grok.dapi.log.getCloudLogGroups`/`getCloudLogEvents`/`getArchiveObjects`/`getArchiveEvents`
* Release: Added a Benchmarks tab to the `/release` dashboard, fed by the new `ReleaseBenchmarks` (per build, instance- and branch-scoped) and `ReleaseBenchmarkVersions` (per release line) queries. One row per benchmark with a duration sparkline over the last builds and a second over release lines (`1.26` → `1.27` → `bleeding-edge`), a per-package summary, and a drilldown. A benchmark is flagged slower when its latest run exceeds the median of the prior builds in the window, or the previous release's average, by more than the tab's threshold (default 20%); the Overview grows a Benchmarks card and raises a "slower than expected" alert listing each regression with both deltas
* GROK-20760: Tests dashboards: Scoped the build window to a branch, defaulting to `master` — every pipeline can run on any branch, so an ad-hoc run sat in the trunk column and read as master. `TestsDashboard` takes a `branchFilter` input; the `/release` dashboard gets a Branch picker in the ribbon beside Environment, backed by the new `TestBranches` query (branches that reported in the last 60 days, newest first). Pick "(all branches)" for the previous behaviour; both queries also return the branch, and `TestsDashboard` carries it as a per-build column tag alongside the instance. The `/release` branch follows the instance — `master` for dev, the highest `release/X.Y.Z` that has reported for release/public/release-ec2 — and switching instance re-picks it
* TestTrack: Drop the Share-dialog assertions on the `Advanced editor...` link. GROK-20322 deliberately removed it from the dialog when the umbrella sharing UI landed, so seven Sharing specs were requiring an element the product no longer renders. PermissionsView itself is unchanged and Block C.1 already navigates to /permissions/<id> directly, so the matrix coverage is untouched
* TestTrack: Re-apply the saved layout after a project reopen in the Legend round-trip specs. A programmatically saved project carries the table but no view layout (Project.layout is only populated by the interactive Project.showSaveDialog), so the viewers never came back and the specs read props off undefined. Layouts are entities and do persist, so loading the one each spec already saved is the supported way to restore viewer state
* TestTrack: Persist the table before saving a project in the Legend specs. They passed a raw DataFrame to Project.addChild and never called tables.uploadDataFrame/tables.save, so project_relations.entity_id referenced an entity that did not exist and the save died on the project_relations_entity_id_fkey constraint. Follows the canonical flow in ApiSamples/scripts/dapi/projects.js
* TestTrack: Mint the per-spec session from the ~/.grok/config.yaml dev key when the runner does not export DATAGROK_API_URL/DATAGROK_DEV_KEY. The published grok test exports only DATAGROK_AUTH_TOKEN, so mintToken always returned undefined on CI and every spec fell back to one shared session; the relogin specs POST /users/logout and invalidated it for everyone after them, which surfaced as 60s [name="Browse"] login timeouts. Same config fallback the second-user path already used
* TestTrack: Rewrote the six EDA/MLMethods specs onto the standard Playwright `page` fixture and `loginToDatagrok`. They attached to a developer own browser via `chromium.connectOverCDP('http://localhost:9222')`, which no CI agent runs, so every one of them failed with `connect ECONNREFUSED ::1:9222`
* TestTrack: Fixed the relative imports in 28 specs nested two levels deep (`../spec-login`, `../helpers/viewers`) — Playwright aborts collection when any spec fails to import, so the whole 284-spec suite had been producing zero results in CI
* GROK-20624: Context panes: Show 0 instead of the empty-stats sentinel when a summary query returns no rows
* GROK-6166: Query viewers: Surface query-load failures in the UI — missing/failing queries now clear the loader spinner and show an inline error message instead of silently swallowing the rejection
* GROK-20479: Set the Reports DataFrame name so it is not listed as "null" in the Table selector
* Release: Fixed the Tickets tab counting every "Won't fix" ticket as open — Jira spells the status with a lowercase f and `isActionable` compared case-sensitively against "Won't Fix", while resolution is null on those tickets. Overstated 1.28.0 open tickets by 20 (229 vs 209).

## 2.7.1 (2026-07-23)

* Restored the npm release channel: `datagrok-api` local path dependency replaced with the published `^1.27.7` (path deps block CI publishing, so 2.5.2–2.7.0 never reached npm and environments tracking `latest` kept downgrading to 2.5.1)

## 2.7.0 (2026-07-16)

* Release: Tests slow-test alert now compares each test's latest duration against both the bleeding-edge recent average and the previous release (previous minor semver, found across instances) and shows both deltas; sub-second tests are ignored to cut noise; ReleaseTests returns a `prev_release_ms` baseline. (Stress keeps its bleeding-edge p95-vs-prior comparison — the previous release has no stress data to compare against.)

## 2.6.1 (2026-07-16)

* Release: Tickets — match the "Main" label case-insensitively (was looking for "MAIN", so the MAIN panel was always empty)

## 2.6.0 (2026-07-16)

* Release: Added a global Environment (instance) picker to the dashboard ribbon that persists across all tabs and filters Overview and Tests to builds run on the selected instance (replaces the per-tab Tests instance input)
* Release: Tests tab — per-row mute icon (🔔/🔕) mutes a test for the current release version; version-bound mutes are stored in a dedicated ReleaseMutes sticky-meta schema and drop the test out of the failing/unstable/needs-attention counts for that version
* Release: Tickets tab — the tickets grid now fills the page
* Release: Tests tab — when a test didn't run in the latest build, its last known result is carried forward (shown dimmed) and used for the failing/pass-rate counts
* Release: Added a "not run for 7+ days" stale-test alert (Overview + a stale_days column), with a separate per-row mute independent of the failing mute; ReleaseTests now returns each test's last run date over a 14-day lookback
* Release: Tickets tab — color-coded status/priority/resolution cells; MAIN-labelled tickets shown in their own panel; the Overview Tickets card counts only actionable tickets (not Done / Won't Fix) split into MAIN vs other
* Release: Added a global Refresh button to the dashboard ribbon that reloads every tab
* Release: ReleaseTests now counts the latest CI/CD run per test (like TestsDashboard) instead of every test_run — retried-then-passed tests no longer count as failing and non-CI runs are excluded, so the failing counts stop being inflated by reruns
* Release: Tests tab — the detail grid now fills the page; per-build status cells show `+` (passed) / `−` (failed) / `·` (skipped)
* Release: Stress tab — replaced the last-build scatter plot with a box plot of duration by thread count (zero-padded `threads_string` category for numeric ordering, logarithmic ms axis); fixed charts being clipped by the fixed-height panel host

## 2.5.4 (2026-07-15)

* Release: Beautified the Tests grid — per-test passing history across the last 5 builds (color-coded status cells + a passing sparkline) and a duration sparkline, sorted to surface failing/flaky/slower tests first (mirrors the Overview alerts)
* Release: Fixed the success rate rounding up to 100% while tests were failing (now floored); the Tests card sub shows "N passed, M failing"

## 2.5.3 (2026-07-15)

* Release: Overview alerts pane fills the view and groups a second level by package (category → package → test); the success rate excludes skipped and did-not-run tests (passed / passed+failed, floored)

## 2.5.2 (2026-07-15)

* Release: Added a dev-only `/release` release-readiness dashboard (Overview + Tests + Manual + Stress + Vulnerabilities + Tickets) — reuses the Stress/Vulnerabilities tabs, adds a per-package Tests tab (unit/integration/package tests, success & duration sparklines, sticky-meta muting, raw+Jenkins drilldown), a Manual (Test Track batches) tab, and a Jira fixVersion Tickets tab, with an Overview of traffic-light status cards and computed alerts. Vulnerabilities show bleeding-edge core scans (release-channel core excluded)
* Release: Overview alerts are a navigable tree (categories → individual tests, click to open the tab); the vulnerabilities alert compares bleeding-edge vs the previously released image (new critical/high only); the test speed-regression check uses only passed runs; every grid has a '+' to open it as a table in the workspace; the Vulnerabilities grid is sorted by category
* Release: Fixed a "Wrong range" grid error on the Tests tab by deferring sparkline columns until the grid is laid out
* Vulnerabilities: Added a tab showing the published VEX scan results (data.datagrok.ai/vex) — per-image severity summary with drill-down to the per-CVE report
* Stress: Added a tab with per-build stress metrics (median duration by build split by threads, full metrics grid) and a last-build scatter plot (threads vs duration, colored by pass/fail)
* Metrics: Fixed app registration url ('/' → '/metrics') that shadowed all Usage Analysis deep links — any /apps/usage/<tab> URL used to land on Metrics
* Stress: Added passthrough JS post-processing to StressTestsRaw/StressTestsSummary — project datasync of plain (post-process-free) queries loses the result dataframe client-side, which broke the CicdTests dashboard's stress views on open
* Added the vexImages function (VEX scan results as a dataframe) — feeds the CicdTests dashboard's data-synced VEX view; core images use their bleeding-edge scan, packages/tools the latest released scan
* Added stressSummaryDashboard/stressRawDashboard wrapper functions for the CicdTests dashboard's stress tables (project datasync of DataQuery calls is unreliable — GROK-20391)
* Tests dashboard: Added an Unignore button next to "Mark as triaged" in the test properties panel — clears the ignored flag and its reason

* Stress tests: Replaced the old stress dashboards/queries with `StressTestsSummary` (all builds — median/avg/min/max/p95 of ms by threads, pass rate as the mean per-test pass fraction), `StressTestsRaw` (per-build raw runs incl. error text, latest default, boxplot of ms), and `StressTestsFailures` (failing test×thread combos with a sample error); rewired the CI/CD tests project. Backed by the new server `stress_tests` table populated from the Jenkins stress job.
* GROK-14456: Usage Analysis: Log tab improvements (added parameter details to the context panel and stack traces for errors)
* GROK-12108: Usage Analysis: Errors tab
* GROK-19820: Jira swagger: Removed three unused endpoints, keeping only `Jira Create Issue`
* Metrics: Added Admin Metrics dashboard tab
* TestTrack: Fixed node-expansion errors after the `Test Track`→`TestTrack` folder rename — the loader now skips `-run.md` run reports and `-spec.ts` files (filtered to `.md`) instead of parsing them as test cases, and guards against a null category node
* GROK-16262: TestTrack: Removed the `Browse > Browse tree states` test case

## 2.5.1 (2026-05-21)

* TestTrack: Wired Playwright suite (`files/TestTrack`) into `grok test` via the new `playwrightTests` opt-in; specs now authenticate via the same dev-key→token flow as the Puppeteer pass and run in CI alongside existing tests
* Test Dashboard: Moved "Watch a jira ticket" storage from the `ua_tickets` Postgres schema to a JSON file in `System:AppData/UsageAnalysis/manual-tickets.json`; removes the package-owned schema (and its `UA_tickets` connection / `ManualTicketFetch` / `ManualTicketCreation` queries) so UA installs cleanly on customer envs without CREATE SCHEMA/ROLE privileges
* Test Dashboard: Wired the JIRA-ticket verdict grids back into `onFrameAttached` so watched/auto-detected tickets now render as priority-bucketed grids in the dashboard accordion (previously the display path was defined but never called)
* Test Dashboard: Removed dead code (~115 lines): unused `verdictsOnTestTrack`/`testTrackDowngrades`, commented-out `unaddressedTests` block, stray `debugger` statement, and several unused locals
* Click Events widget: Added date range filter, section labels, highlight zones tooltip

## 2.5.0 (2026-03-20)

### Features

* GROK-18787: Click Tracking:
  * Added Clicks tab
  * Added tab control for Click Analysis and Specific Clicks
  * Added elements inspect
* [#3213](https://github.com/datagrok-ai/public/issues/3213): Introduced Projects tab
* Improved query performance, load time, and projects tab
* Reports: Added descending ordering by creation date in widget
* Reports: Truncated long text in widget
* Improved ticket loading with bulk method and background processing
* Decreased bundle size by removing unnecessary test library usages
* [#3604](https://github.com/datagrok-ai/public/issues/3604): Migrated tags to roles

### Bug Fixes

* GROK-19855: Reporting app now loads reports when opened by URL with report number
* GROK-19523: AppTreeBrowser decorator now finds the app properly
* GROK-19504: Invalid datagrok-api imports corrected

## 2.4.2 (2025-09-26)

* Test Track: Added advanced test case for visual query
* Reports: Fixed not visible add rule button
* TestTrack: Removed manual test that have autotest
* GROK-18772: ManualTests Dashboard: Unable to parse string "Test Track:test" when trying to "Run" test
* Test Track: updated and refined test cases for Projects (added Spaces)
* Tests: Added warning about missing packages tests
* Update Autocomplete.md
* Update Formula Refreshing.md
* GROK-17332: Removed unused queries
* Table name change
* Test Track: Line chart: Added context menu for test cases
* GROK-18366 Usage analysis: Log: an error occurs when opening the tab
* UsageAnalysis: Api: naming fixes

## 2.3.2 (2025-03-24)

* Tests Dashboards: improvements for gathering of benchmarks

## 2.3.1 (2025-03-13)

* Dependency: datagarok-api >= 1.24.0*

### Features

* Tests Dashboards: improvements and bug fixes
* Stress tests dashboards revisited 

## 2.3.0 (2025-02-18)

* Dependency: datagarok-api >= 1.24.0*

### Features

* Packages: Possibility to filter packages by category
* Functions: Possibility to filter functions by tags
* Improvements in usage queries and bug fixes
* Tests Dashboard

## 2.2.1 (2024-12-03)

* Dependency: datagarok-api >= 1.22.0*

### Features:

* Added detector for tests tables
* Updated test track business logic
* Added test cases to Test Track app 

## 2.2.0 (2024-10-24)

* Dependency: datagarok-api >= 1.22.0*

### Features:

* Reporting: Better subscriptions handling
* Service logs app: Application that gives possibility to see logs of different services within Datagrok infrastructure.

## 2.0.2 (2024-07-23)

* Dependency: datagarok-api >= 1.20.0*

### Features

* Reporting: Bugs fixes and improvements in UX
* Test Track:
  * Collaborative testing synchronization
  * Ability to set severity level of errors
  * Ability to associate test executions with Error reports
  * Updates Test Track according new tests registration

## 2.0.1 (2024-06-12)

### Features

* Reporting app

## 2.0.0 (2024-03-16)

* Dependency: datagarok-api >= 1.18.0*

### Features

* Test Track released
* GROK-14344 UA: Functions execution time
* UA: update routing, overall improvements
* UA: Test results for selected date in Test Track
* UA: Compare test results in Test Track
* GROK-14402 UA: Test Track

## 1.0.4 (2023-11-27)

*Dependency: datagarok-api >= 1.17.3*

### Features

* GROK-13271 Usage Analysis: Logs view (#2363)
* UA: Refactor Usage tab for Packages & fixes

### Bug Fixes

* UA: Tests fixes
* Enabled cards caching

## 1.0.3 (2023-11-09)

*Dependency: datagarok-api >= 1.16.1*

### Features

* UA: Packages installation time
* Overall improvements

## 1.0.2 (2023-10-31)

*Dependency: datagarok-api >= 1.16.1*

### Features

* GROK-13425 UA: Ability to call query without loading from server
* GROK-12578 UA: Tests
* GROK-13721 Test Track (WIP)
* UA:
    * Speedup
    * CSS tweaks
    * Better choiceInput
    * Client side cache
* GROK-13947 UA | TM: Usage tab for packages

### Bug Fixes

* UA: Fixes GROK-13498 & GROK-13500
* UA: Queries & widget fixes

## 1.0.1 (2023-07-03)

*Dependency: datagarok-api >= 1.13.8*

### Features

* Speedup, cleanup and styles fixes
* GROK-13342 Resurrect test tracking system

### Bug Fixes

* Query deploy bugfix

## 1.0.0 (2023-05-10)

*Dependency: datagarok-api >= 1.13.8*

### Features

* GROK-12111 UsageAnalysis: Packages tab
* GROK-12745 UsageAnalysis: Functions tab
* GROK-12796 UsageAnalysis: Widget
* GROK-12110: Usage Analysis: Overview tab
* GROK-12109 UsageAnalysis: Events tab
* UsageAnalysis: Cards
* Overall fixes & improvements

### Bug Fixes

* GROK-13127 UsageAnalysis: error in widget