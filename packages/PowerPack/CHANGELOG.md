# Power Pack changelog

## v.next

* Conditional color coding and the Filter property of viewers: Added a builder of conditions beside the formula field. It picks a column, an operator and a value, joins conditions by and/or with groups and `not`, and writes them as a formula. A formula it wrote opens in it again; any other formula stays text
* core#392: Formula Lines and the Filter property of viewers: The formula fields complete columns, functions and the statistics of a band, and show an error under the formula. A click on a formula in the list of Formula Lines goes to its field in the form; it is no longer edited in the list
* core#392: Conditional color coding: Added a rules editor that completes columns, functions and values, shows an error under its rule, and reorders rules
* core#3213: Add New Column: The formula editor is created before the dialog shows, so an early OK no longer fails reading the editor

## 1.9.2 (2026-12-17)

* core#2407: Viewers gallery: Counted the categories of string columns without creating every distinct string
* Dependencies: Restored the npm `overrides` for the exceljs tree (unzipper ^0.12.5, glob ^15.0.5, uuid ^11.1.1), which clear the published dependency tree's unzipper Zip Slip (High) and glob/uuid findings; the bundle is unchanged

## 1.9.1 (2026-12-17)

* Dependencies: Declares `datagrok-api` `^1.28.1`, so it installs on platforms from 1.28.1; there, the fixes below that need a platform fix (core#2509, core#2186) do not apply
* Add New Column: Fixed "Package ... not found" under the formula editor when the caret stood after a colon inside quoted text, such as a SMARTS edited in place (`'[#6]1:[#6]:1'`): quoted text is no function name, for the error, the hint, the hover and the autocomplete. Tests: `Add new column` (a colon in quoted text is not a package name), bdd `add-new-column/result-type-and-validation`
* [public#4992](https://github.com/datagrok-ai/public/issues/4992): Formula Lines: Fixed a constant line such as `${HEIGHT} = 180` moving to the other axis when that axis changes; it stays on the axis that shows its column
* [public#4995](https://github.com/datagrok-ai/public/issues/4995): Formula Lines: Fixed Line - Horizontal on a trellis of line charts taking the column instead of the aggregated `${avg(AGE)}`, and not being drawn
* [public#4996](https://github.com/datagrok-ai/public/issues/4996): Formula Lines: Fixed Line - Horizontal and Line on a line chart picking the X column instead of the Y column
* [public#4997](https://github.com/datagrok-ai/public/issues/4997): Formula Lines: Fixed the default value of a line or band on a small-valued column rounding to `0.0`
* [public#4998](https://github.com/datagrok-ai/public/issues/4998): Formula Lines: Fixed unknown names, functions, missing columns and bad band bounds being accepted with OK enabled, also when typed in the list
* [public#5000](https://github.com/datagrok-ai/public/issues/5000): Formula Lines: Fixed Clone losing the color and the arrangement of the item
* [public#5003](https://github.com/datagrok-ai/public/issues/5003): Formula Lines: Fixed the default title not following a formula edited in the list
* [public#5004](https://github.com/datagrok-ai/public/issues/5004): Formula Lines: Fixed the Value of a constant line showing the parsed formula, such as `Mul(Avg(GetColumn("AGE")), 4)`, instead of what was typed
* core#2508: Formula Lines: Fixed a line added from a trellis cell's menu being drawn in that cell only; the dialog previews the inner viewer of a trellis plot
* core#2509: Formula Lines: Fixed CANCEL keeping an item added from the axis menu (needs the platform's axis-menu fix)
* core#2523: Formula Lines: Fixed a line on a datetime column being misplaced; its default value is `Date(y, m, d)`, or `DateTime(...)` when the time is not midnight
* core#2513: Add new column: Fixed a column named with `]`, `\` or `}`, such as `IC50 [nM]`, inserted as a reference the formula does not read (`Avg($[IC50 [nM]])` gave a text column)
* core#2421: Fixed an error on the context menu of a trellis plot that paints its cells, having no inner viewers
* core#2186: Markdown file viewer: Fixed scripts and event handlers in a shared `.md` or `.mdx` file running for everyone who opens it: the file is rendered sanitized (needs the platform's `ui.input.markdownPreview` fix)
* Formula Lines: Added `<`, `>`, `<=` and `>=` to the formulas of an annotation region, such as `${height} > 185` and `${height} < 195`: each bounds the region as `=` does
* Formula Lines: Fixed the Delete button of an annotation region listed below formula lines removing another region, or none
* Formula Lines: Fixed the Delete button removing another item after the items table is sorted
* Formula Lines: Fixed Clone of an annotation region changing its fill opacity and landing in the formula lines history
* Formula Lines: Fixed the OK button being enabled while another item, or the other formula of a region, is invalid, and staying disabled after the invalid item is removed or fixed in the list
* Formula Lines: Fixed bands such as `${WEIGHT} < 80` or `${HEIGHT} > max`, which the viewers draw, being marked invalid and left out of the preview
* Formula Lines: Fixed an error on changing the preview's axis while the formula of the line is incomplete
* Formula Lines: Fixed an error on opening the dialog for a table
* Formula Lines: Fixed a line edited into a formula with no `${column} =`, such as `${y}-2.9`, opening as a constant line on another column and being saved as `${x} = 0` once the preview showed its axes; it opens as a formula and keeps what was typed
* core#2016: Add New Column: Fixed the preview column not following a rename made after a formula error
* core#2015: Formula panel: Fixed Apply failing with an error for a calculated column that is no longer in a table; the panel is no longer offered for such a column
* core#2025: Excel: Fixed import failing when a sheet repeats a column header more than once
* Tests: The input-functions Playwright test warms Chem up with `Chem:init` instead of fetching Chem's RDKit module
* Spotlight: Fixed "Cannot read properties of null (reading 'showTipOfTheDay')" when the package has no settings loaded; the Formula Lines dialog no longer fails the same way

## 1.9.0 (2026-11-27)

* Search: a search?q= link to ids now shows their cards once the package with the identifiers has loaded; the ids are tried again only when a package load adds object handlers, and only until they are recognised or the next search
* Views: Removed saving the scroll of every element of the page on each view change and on every edit in a view; the platform keeps the scroll of views and docked panels itself
* Spaces: `spaceSaveRow` takes `placeholder` and `tooltip`, the empty space box's text and its tooltip, for a dialog that saves something other than a project
* Home: Added a clear (x) button to the Search everywhere input; it empties the search and brings back the widgets, as does Esc
* Spotlight: The Recent list reads only the user's latest 5000 events, so it stays fast for accounts with hundreds of thousands of events a month
* [public#4668](https://github.com/datagrok-ai/public/issues/4668): Spotlight: Fixed the Recent and Shared with me lists failing with "Cannot read properties of null" when they held an entity the platform cannot show, such as a saved filter; such entities are left out
* core#1765: Detectors: Declared the column types the semantic type detectors check, so the platform no longer calls them for other columns
* Spotlight: Packages can add tabs: a function with `meta.role: spotlightTab` that returns a widget becomes a tab after the built-in ones, named by its friendly name; `meta.spotlightDefault: true` opens the Spotlight on it the first time it appears, after which the tab the user last picked is kept. What a tab finds goes to the preview below the Spotlight, as the Workspace tab's previews do, through `PowerPack:showSpotlightPreview(content, title)`
* [public#4640](https://github.com/datagrok-ai/public/issues/4640): Spotlight: Fixed the Interactive Tutorials links doing nothing; a new user's empty workspace shows the getting-started columns across the full width; headers sit further from their items than the items from each other; empty tabs' messages line up with the tab names
* Search: The home page's search moves into a row that is there anyway, leaving more room below: the tab strip while Home is the only tab, otherwise the view's ribbon; the page has less padding on top
* Spotlight: The home page's Spotlight widget is as tall as its tabs, longer tabs scroll
* Spotlight: Added the `showTipOfTheDay` setting to hide the tip of the day on the home page
* Search: Fixed Ctrl+Space not showing suggestions in an empty search box or after reopening the home page; the "Use Ctrl+Space" hint shows only once you type
* Search: Fixed a table result taking only the top of its widget on the home page; it fills the widget and follows its size
* Search: Fixed missing PDB structure images: RCSB moved them to `cdn.rcsb.org/images/structures/pdb/`
* [core#1507](https://github.com/datagrok-ai/core/issues/1507): Fixed Down arrow in the Space row's search not moving to the first matching space
* Spotlight: Fixed notifications staying bold after being clicked, and the Notifications tab showing the oldest notifications instead of the newest
* Spotlight: A notification's report "Details" link opens the report in the context panel instead of the Reports app
* [core#1352](https://github.com/datagrok-ai/core/issues/1352): Add New Column: Fixed a bigint column being rejected by functions that take a number, as `${b} * 2` and `Abs(${b})`
* [core#1507](https://github.com/datagrok-ai/core/issues/1507): Fixed the Space row refusing to move a project into a space that links it
* [core#1507](https://github.com/datagrok-ai/core/issues/1507): Added `spaceSaveRow` (`meta.role: spaceSaveRow`), which provides u2's Space row to the Save project dialog through `ui.spaceSaveRow()`
* [core#637](https://github.com/datagrok-ai/core/issues/637): Formula Lines: Removed the Opacity sliders - lines and bands take one RGBA color, regions an RGBA fill, outline and title color; an opacity saved earlier is folded into the color
* Enrichments: Fixed an enrichment saved for a catalog other than the connection's own (Databricks, Snowflake, SQL Server) being run in the connection's own catalog, where it failed or joined the rows of a table with the same name
* DB explorer: Added catalogs to Configure Identifiers: on a database that has them (Databricks, Snowflake, SQL Server) the dialog asks for the catalog first - it opens on the connection's own, lists the others with a search, and reads the schemas of the picked catalog alone; the configuration is listed as catalog.schema, and the Explore pane of a query result explores the catalog the result came from
* DB explorer: Fixed Configure Identifiers showing nothing until the schemas were read, and nothing at all when they could not be: the dialog opens at once and reports the error with a way to retry; a configuration that cannot be loaded says so in its view instead of loading forever; the editor opens on the configurations as the server has them now, not as they were when the page loaded
* [public#4538](https://github.com/datagrok-ai/public/issues/4538): Add New Column: Fixed the formula `null` being rejected for a column of a chosen type
* [public#4497](https://github.com/datagrok-ai/public/issues/4497): Search: Fixed the broken PubChem frame for "aspirin"; it now shows a link and the structure
* [public#4475](https://github.com/datagrok-ai/public/issues/4475): Compare Columns: Fixed Add Column over two tables being false in every row
* [public#4461](https://github.com/datagrok-ai/public/issues/4461): Add New Column: Fixed adding a column or editing its formula not being undoable
* [core#342](https://github.com/datagrok-ai/core/issues/342): Excel import: Fixed an unreadable .xlsx file leaving its loading indicator spinning forever; it now reports the error
* Chat: Fixed the compose box building its u2 input with no owner, which threw in strict mode (tests, dev) and leaked the input; it now lives on a root of its own that the chat disposes
* [public#4445](https://github.com/datagrok-ai/public/issues/4445): Add New Column: Fixed the preview wrapping a long double onto two lines when the column name is short
* [public#4404](https://github.com/datagrok-ai/public/issues/4404): Add New Column: Fixed an unknown table or column passed by name (`RowCount("nope")`, `Column("nope")`) showing no error and adding an empty column
* [public#4405](https://github.com/datagrok-ai/public/issues/4405), [public#4406](https://github.com/datagrok-ai/public/issues/4406): Add New Column: Fixed the preview and the auto type of a formula over the whole table (`RowCount()`, `Avg($[AGE])`) being computed on the first 20 rows
* Tests: Added BDD regression scenarios for closed formula-line issues (an axis-token line after the axes change, a band on a column with parentheses, a valid line next to an invalid one through a layout, the dialog opened from a trellis cell and after a log axis; formula-lines-regressions.feature) and a viewer over a calculated column redrawn after its formula changes ([public#434](https://github.com/datagrok-ai/public/issues/434), edit-column-formula.feature), and a table parameter in the formula editor offering the open tables (formula-editor.feature)
* [core#1146](https://github.com/datagrok-ai/core/issues/1146): DB explorer: connections expanded before the package started get their identifier items once the configurations are loaded, instead of a scan after 1 s that marked them done with no configurations when the load was slower; Add New Column: autocomplete opens right after typing or picking a function instead of 100 ms later; search widgets set up their table view once it is in the document instead of after 200 ms; the learning widget styles its DEMO pane without a 100 ms wait
* Spotlight: The workspace app preview finds an app's header as u2's `AppHeader` too (the utils `u2.appHeader` it looked for moved to u2), and closes the app's view and disposes that header when the selection moves on
* Formula Lines: Marked the OK button `aria-disabled` while the formula is invalid, as the platform's dialogs mark a disabled button
* Tests: Added BDD scenarios for the box plot's axis Annotations (Add Line, Band, Region on the value axis, none on the category axis) and a lasso region on the scatter plot, with MISSING.md for the region shape and its value span
* [core#770](https://github.com/datagrok-ai/core/issues/770): Added `chatMessageInput` (`tags: chatInput`) — the u2 MessageInput with @-mentions of users, the compose and edit box of the platform chat
* Tests: Added BDD scenarios for a rejected formula line (GROK-17282) and a line chart's formula line and band coming back from a layout (GROK-19943)
* [core#859](https://github.com/datagrok-ai/core/issues/859): Viewer gallery: Fixed the Add Viewer dialog not opening when a viewer function has no package
* Add New Column: Changed OK with an empty formula to add a plain empty column of the picked type (auto gives a string column) with no formula, where a picked type was refused as a mismatch
* Add New Column: Fixed the value for the rows that fail being dropped on OK when the gear was opened before the preview had computed the formula's type; the gear is named "Rows that fail"
* Tests: Added BDD features for calculated columns in Add New Column: the result type and validation, Edit Column Formula, a script in a formula, the rows that fail and Append Tables
* u2: Stopped bundling u2's stylesheets (nor the standalone Font Awesome fonts); u2 installs its stylesheet once per page, the newest copy any package carries
* EMS: imports `domains` from `@datagrok-libraries/ems`
* GROK-20298: Added `editDomainBinding` (`tags: domainAuthoring`, `meta.mode: edit`; `createDomainBinding` is `meta.mode: create`) — the u2 "Edit binding" dialog over a registered external binding (Design › Review › Saved), the function the platform's "Edit binding..." command on a binding's node runs
* GROK-20298: `createDomainBinding` answers the created schema's name out of the dialog's `{name, access}` result (the dialog now ends on a Created step when access rows were applied)
* GROK-20298: Added `createDomainBinding` (`tags: domainAuthoring`) — the u2 "Create domain schema" dialog over an external database (Connection › Design › Review), the function the platform's "Create domain schema..." commands on a database schema or table and "New schema over a connection..." on the Domains node run
* [public#4226](https://github.com/datagrok-ai/public/issues/4226): Data | Compare Columns is disabled while no table is open
* Formula Lines: Fixed the dialog opened from a viewer failing when the platform passes an unset line index as null (the Dart 3 client)
* [#4253](https://github.com/datagrok-ai/public/issues/4253): Add New Column: Fixed the validation rejecting vector functions nested in scalar expressions (`CumSum(${x}) * 2`, `CumSum(${x}) / Sum($[x])`, `${x} * Lookup(...)`)
* [#4293](https://github.com/datagrok-ai/public/issues/4293): Add New Column: Fixed the Edit Column Formula preview naming the edited column "<name> (2)"
* [#4295](https://github.com/datagrok-ai/public/issues/4295): Add New Column: A numeric formula can be added with Type string or plain text, and the plain text preview shows the text the column gets
* Tests: Added the Enrichment tests (an enrichment saved, applied and checked row by row, edited, deleted and applied again, a clashing column coming in as `result.<name>`, the foreign key lookup); the enrichment storage and apply functions moved from `db-explorer.ts` to `enrichment.ts`, and the data enrichment feature keeps to the pane and the editor
* Tests: Added the Excel: Import "three sheets" test (the sheets, columns, types and values of the workbook the XLSX features open); the features keep to the ways of opening it
* Tests: Added the Search tests of what "new", "use", "1+1" and "Project[0-9]+" suggest and find, over the suggestions now computed by `searchSuggestions`; the Enter-in-search feature keeps to Enter and the menu
* GROK-20076: Home: Fixed the Spotlight widget's remove icon covering the top of the tab scrollbar, and the scrollbars showing when nothing scrolls
* Home: The Workspace tab picks up favorites added or removed anywhere in the platform without a page reload
* Home: Fixed the Spotlight tab of the Spotlight widget staying blank when every entity of the account's recent activity had been deleted: it shows the Interactive Tutorials and Demo Apps a new user gets
* Tests: The Home widget features read the stored widget settings after flushing the page's settings sync, pin the running account's widgets, and reload once instead of four times
* Add New Column: Fixed Cmd+A in the formula editor (macOS) selecting every row and column of the table behind the dialog
* [#4286](https://github.com/datagrok-ai/public/issues/4286): Add New Column: Fixed the suggested error column name not following a result name typed after **Error column** was checked
* Add New Column: Fixed the column type (`auto (datetime)`) being cut off next to the error behavior icon
* Home: Fixed every Home page load writing back all the widget settings it had read, which undid a widget hidden or shown on another page of the same account
* GROK-21108: Removed the "Group favorites" context menu; the platform's "Add to favorites" menu covers groups
* Viewer gallery: A table view opened before the package's autostart ran kept the core Add viewer icon; every open view is configured now
* GROK-21019: Add New Column: Fixed the dialog dropping the error behavior of the call it was opened with
* GROK-21019: Add New Column: Added the gear next to the type that sets what happens to the rows the formula fails on: left empty or filled with a value, optionally with a column of per-row messages
* Tests: Added the `bdd/` project: the TestTrack PowerPack section translated into features — Add New Column (the dialog, the formula editor, the functions panel, formula refreshing, persistence over a file and over Northwind query results), the Home widgets, Enter in the Home search, a project opened by its direct link, XLSX opened five ways, data enrichment; the annotation regions and formula lines features moved here from UsageAnalysis, plus the Formula Lines regressions #2487, #671 and #2747
* Formula Lines: Added the item the dialog's preview was handed to its widget status (`current item`)
* Home: Named the widget hosts `widget-<name>`
* Home: Added `aria-busy` to the search results until the search paths have answered
* Home: Fixed the Community widget throwing when the community forum cannot be reached; it now says so
* Add New Column: Fixed the Name tooltip's "Column name.", which began with a Cyrillic С, so a search for the text missed it
* GROK-20931: Add New Column: Resizing the dialog now widens only the formula and preview pane; the column and function lists keep their width
* GROK-20931: Add New Column: Clicking a function in the formula makes it the current object, so its help shows in the context panel
* GROK-20931: Add New Column: Table-name and column-name selectors pop up automatically for parameters that take a table or a column, or for string parameters with the `TableName` / `ColumnName` semantic type; a column argument is offered from the table named by the parameter's `options.table` sibling (else the call's table argument), filtered by the parameter's column type filter
* GROK-20931: Add New Column: Autocomplete shows the highlighted function's signature and description; the hint below the editor describes the call the caret is inside of; inserted functions use parameter names as placeholders instead of types
* GROK-20931: Add New Column: Functions marked with the `accessor` option (`Table`, `Column`) are offered in autocomplete although they return a table or a column; a column-returning call satisfies a column parameter in validation
* Viewer gallery: Named the gallery surfaces — `viewer-card-<name>`, `card-label-<name>`, `viewer-tag-<tag>`, `viewer-gallery-root`, `viewer-gallery-controls`, `viewer-gallery-search`, `viewer-gallery-list`, `viewer-gallery-recent` — with `aria-label`, `role` and `aria-disabled` on the cards
* Status bar: The window toggles now carry `name`, `aria-label` and `aria-pressed`, so they are addressable by what they do rather than by the FontAwesome class of their icon; the Tabs toggle no longer bypasses the shared state setter
* GROK-20922: Apply the Learn overflow class to the Spotlight tab pane restored on start
* GROK-20753: Added `domainRouteView` (`tags: domainRoutes`) — the platform's `/domains/<schema>/<table>[/<keyOrId>]` addresses resolve to the u2 domain app through it
* GROK-17068: Formula Lines: The formula editor now accepts the axis tokens `X`/`Y` on the left side of a line (`Y = X + 25`) or a band (`X in(160, 190)`), not only a `${column}` reference, and no longer rewrites a token into a concrete column when the item is selected or the preview's axis changes
* GROK-20909: Open the playlist when the Learn > VIDEO play icon is clicked
* GROK-20899: Spotlight: Workspace no longer lists favorites that cannot be pinned there (saved layouts, saved views, tables, function calls), and the "Group favorites" context menu is offered only for entities Workspace can host — favorites written elsewhere (the platform's star icon, the context menu) bypassed the drop-target filter
* GROK-20488: Home: Optimized the "Most Recent Entities" query — parameters and entity types are filtered through id sets instead of per-row joins (dev: 1.1 s → 0.5 s warm, 3.3 s → 0.5 s cold)
* GROK-20753: Added the columnless "Filter Builder" filter (`PowerPack:filterBuilder`); the saved state is `{model, query}`; the status line is off by default (`showStatus`)
* GROK-20753: Semantic-type operators are discovered from `meta.role: filterOperators` package functions; `@datagrok-libraries/u2` and `datagrok-api` are referenced in-repo by relative path
* Search: Apps and functions are now matched ignoring case and spaces, so "modelhub" finds "Model Hub" — previously only the exact spelling with the space worked, because a package function's name is its JS export symbol and the `//name:` annotation lands in friendlyName. `meta.keywords` is searched too, and an app no longer appears under both Apps and Functions (the exclusion checked tags only, missing apps declared via `meta.role`)
* Add New Column: Fixed a formula edit being lost when the project reopens. A table that persists as a creation script is rebuilt from it, and the edit was applied straight to the column without being recorded, so the replay brought back the original formula (and the context panel's Apply recorded a plain `AddNewColumn`, which spawned a duplicate column on every open). Edits now run through the new `EditColumnFormula` transform, and renaming a column in the same dialog goes through `RenameColumn` instead of the name setter
* GROK-20771: Route every current-user-group lookup through getCurrentUserGroup() and handle an unavailable group instead of dereferencing it
* GROK-20631: Fire one open per Workspace row double-click and await the in-flight project preview before opening

## 1.8.3 (2026-08-18)

* Add New Column: Fixed "No such column: name" when picking a column in the columns list — the ColumnGrid internal name column is now `__name`, so read it through `ColumnGrid.nameCol` instead of by hardcoded name
* 23226: Use hasOwnProperty for function-name map lookups in getFunctionNameAtPosition to ignore inherited Object.prototype keys
* Add New Column: Added an expression-only widget mode (`aux.expressionEditorOnly`) that edits a formula as a value — no Apply button, no preview, and the debounced text published back onto the call so a host can read it through `call.inputParams['expression'].onChanged`
* Add New Column: The expression-only mode now validates what it is given — the formula is evaluated on the preview frame and checked against the call's declared type, so a filter/condition editor refuses anything that is not true/false. The verdict is published on the widget root (`data-expression-error` + an `expression-validated` event), the only channel that survives the package boundary
* Add New Column: Fixed "Edit in dialog" from a hosted expression editor. The dialog shares the FuncCall, so it inherited expression-only mode and took the widget's no-preview path: its preview grid never updated, and it republished the formula on every keystroke, which made the host rebuild its panel and yank focus out of the dialog mid-word. OK now publishes the formula back to the host instead of appending a column, and the widget picks up the accepted text
* Add New Column: A hosted widget no longer grabs focus 50ms after mounting — that is dialog behaviour, and in a context panel it steals the caret from wherever the user actually is
* Add New Column: A condition editor's type mismatch now reads "The formula is int, not a true/false condition" instead of pointing at a column-type input that is hidden (viewer filters) or absent (hosted editors)
* Add New Column: Fixed the widget-hosted editor always getting the DIALOG CodeMirror height (the class was chosen from `this.widget` before that field was assigned, so it always read undefined)
* Added `PowerPack:expressionEditorWidget(call)`, the formula editor as a widget bound to a table. Used by Flow's row-condition nodes; the Dart viewer `filter` property editor is the same idea in dialog form
* Add New Column: Fixed the preview grid ignoring column-name changes after a rename raced with a preview computation (e.g. when the dialog opens with a pre-filled expression and the name is edited right away) — the tracked preview column name could go stale, silently disabling all subsequent renames until the dialog was reopened
* Excel tests: moved the xlsx test/benchmark datasets out of Demo files to the public data.datagrok.ai bucket (`s3://datagrok-data/tests/excel`); tests create an anonymous S3 connection in `before()`
* Moved the PowerPack Playwright E2E suite into the package (playwright/); helpers from @datagrok-libraries/test/src/playwright
* Workspace: Fixed the editor-header "Open" doing nothing for a pinned query/function or data connection — it now opens the entity's own view the way the Browse tree does (a query's run view, a connection's queries browser) via the handler's `renderPreview`, consistently for all entity types, instead of `Func.apply()` (which ran with empty inputs and added no view) or only setting the context object. Running the query and viewing its table result stays on Run / the bottom-preview "Open"
* Search: Added Spaces, Plugins, Notebooks, and Models to the search provider
* Search: Added a "Demos" category returning demo functions (those with a `meta.demoPath`)
* Search: Ordered result categories by relevance; when more than 5 categories match, advanced ones collapse behind a "Show advanced" button
* Workspace: Pinned predictive models now render their own preview and launch via `prepare().edit()` on "Open", instead of being treated as a generic Func (which auto-ran them and failed)
* Workspace: Pinned predictive models (and other JS-handler entities) now render in the list instead of throwing and breaking the whole section — `entityIcon` passes the JS entity to the handler, and `EntityMetaDartProxy` (js-api) now converts it for Dart-backed handlers (`renderIcon`/`renderMarkup`/`renderTooltip`/`getCaption`/etc. now `toDart` their argument, like `isApplicable` already did)
* Workspace: Fixed "Open" on a pinned app (e.g. Demo) doing nothing — both the editor and the bottom-preview "Open" now launch the app (the preview button previously called `Func.apply()` and discarded the returned View)
* Workspace: Fixed the bottom-preview "Open" opening an app in a background tab without focusing it — the click no longer bubbles to the Welcome view's activation handler (which reverted the current view back to Home), so the launched app becomes the active view
* Workspace: App preview now fills the preview pane and scrolls instead of overflowing past it when the app's content is taller than the pane
* Workspace: Pinned project now shows a live preview in the bottom pane (its views' grids with their saved layouts, like the app preview) instead of a blank panel; "Open" closes the preview-opened instance and opens all of its views in the main area, instead of only the first view with an "already open" balloon
* GROK-19013: Viewers Gallery: Bio/Peptide sequence viewers (WebLogo, VdRegions, Peptides viewers) and tree viewers (Dendrogram, PhylocanvasGL) are now disabled for incompatible datasets in the Add Viewer dialog
* Add New Column dialog: Fixed autocomplete popup closing when clicking its scrollbar
* Add New Column dialog: Fixed TypeError when typing into the Name or Type input before CodeMirror finishes its async init

## 1.8.1 (2026-07-13)

* GROK-20040: Workspace: Pin Spaces; selecting a pinned space embeds the Browse-tree `DG.SpaceView` in the right pane and routes per-item previews into the bottom preview pane
* Workspace: Replaced card grid with a list + entity-controls layout; selecting a pinned query or function shows its parameter editor on the right and runs results into a preview area below the Spotlight widget
* Workspace: Function/query preview now uses the function's own result views (`FuncCall.getResultViews()`) — single view shown directly, multiple views wrapped in a tab control; falls back to a plain dataframe grid otherwise
* Workspace: Pinned dashboards (projects) now show a project card on the right and a live project preview below
* Workspace: Pin entities via drag-and-drop with dynamic drop zones (admin groups + "Myself only")
* Activity Dashboard: Reduced Spotlight tab load time by fetching entities server-side in parallel with SQL, and progressively rendering the Recent section
* GROK-19613: Add New Column dialog: Fixed duplicate scrollbars appearing on the column and function list panels when the dialog is resized
* Activity Dashboard: Replaced the "Mark all as read" floating button in the Notifications tab with a left-aligned "N unread · Mark all as read" summary row to prevent overlap with notification text in narrow panels
* Activity Dashboard: Fixed unread count header and tab badge not updating when marking a single notification as read
* GROK-20036: Formula Lines dialog: Added host support for box plot, histogram, bar chart, and density plot (matching preview viewer type, orientation-aware popup items, restricted column pickers) and fixed assorted preview, axis-context-menu, and band/region defaults issues

## 1.8.0 (2026-03-13)

### Features

* Enrichments:
  * Added data sync support
  * Added catalog support for tables coming from a different connection than the one configured
  * Disabled for datetime and boolean columns
* DB Explorer:
  * Added progressive loaders
  * Excluded file data sources from the list
* Cron Input: Introduced new cron schedule input widget
* Formula Lines: Added formula editor support for viewer filters
* GROK-19533: Viewers Gallery: Confusion matrix is now available in the gallery
* GROK-19524: Welcome View: Activity Dashboard no longer jumps at startup
* Power Search: Integrated AI query support
* Added entity similarity search
* Reduced bundle size by ~60% by making CodeMirror imports dynamic

### Bug Fixes

* GROK-19754: New enrichment no longer throws an error when opened in a different table
* GROK-19739: Formula lines dialog no longer errors on opening
* GROK-19657: Incorrect autocomplete when referencing an entire column in the Add New Column dialog
* GROK-19005: Specialty viewers (Chem, Sequence Similarity/Diversity Search) no longer available for incompatible datasets in the Add Viewer dialog
* [#3204](https://github.com/datagrok-ai/public/issues/3204): Formula lines validation messages added for cases where formula lines cannot be edited
* Formula Lines: Formula editor in the context menu now works correctly
* Formula Lines: Validation for formula lines and bands
* Add New Column: String trimming in plain text mode now works correctly
* Enrichments: Fixed errors when column name differs from the key column
* Molecule columns: Renderer now applied correctly to all columns created from plain text, not only the first one

## 1.7.19 (2025-12-19)

* DBExplorer: Handle semtypes

## 1.7.15 (2025-10-27)

* Removed recent projects widget

## 1.7.14 (2025-10-20)

* GROK-19080 Add new column: type change is broken

## 1.7.12 (2025-10-15)

* Add new column dialog: Some validation fixes

## 1.7.11 (2025-10-15)

* Add new column dialog: Case insensitive packages search for hints

## 1.7.10 (2025-10-09)

* Add new column dialog: Fixed validation error when passing empty array to vector functions

## 1.7.9 (2025-10-08)

* GROK-18237: Widgets: Removed the Settings button for widgets
* GROK-18139: Activity dashboard:
  * Made sure clicking on entities will open the property panel (needs new JS API version)
  * Removed `Previous tip` arrow
  * Retired `Learn` widget and added it to the activity dashboard instead

## 1.7.8 (2025-10-07)

* GROK-18139: Activity dashboard: Made subwidget functions return DG.Widget instead of HTMLElement[]
* Removed unnecessary logs
* Removed DG User handler

## 1.7.7 (2025-10-02)

* GROK-18139: Activity dashboard:
  * Fixed tips of the day
  * Removed admin tab
  * Added check for new users
* GROK-17174: Customize widgets: Fixed menu is empty
* GROk-18533: Browse: Fixed scroll position is reset after opening demo

## 1.7.6 (2025-10-02)

* GROK-18139: Activity dashboard: Fixed getting recent entities doesn't work correctly
* GROK-18977: Activity dashboard: Fixed text overlapping on window reduced width

## 1.7.5 (2025-09-26)

* GROK-18139: Activity dashboard: Fixed styles, fixed getting demo app hierarchy

## 1.7.4 (2025-09-25)

* GROK-18139: Activity dashboard:
  * Added ui.wait
  * Optimized performance
  * Merged requests to one where applicable
  * Fixed header jumps when removed
  * Refactored code
  * Improved styles
  * Added scroll in case something left below
  * Removed unnecessary data connections
  * Fixed notifications
  * Added link to reports
  * Added content for new users
  * Made sure content from other package funcs also comes to the dashboard
  * Uncommented activity dashboard
  * Moved tip of the day for all users
  * Fixed errors
  * Added null check
  * Fixed tips of the day
  * Fixed styles
  * Added randomized demo of the day
  * Added Demo Datasets subwidget, fixed it for new users
  * Fixed subwidgets names
  * Moved random tip to the left and to the bottom
  * Removed unnecessary demo datasets, added demos/tutorials
  * Fixed styles for the tip of the day
  * Added capability to change tips
  * Added prev/next steps and tutorials of the day
  * Added generalized tips of the day based on day and week (same for all the stands)
* Scatter plot: Adjacent column not changing upon changing the axes in formula line preview
* Bump db-exp
* GROK-18733: Recent projects:
  * Added ui.wait()
  * Made sure ui.wait() located in the center
* Top menu: Removed formula lines
* Excel: Improved cases when same column headers in the file

## 1.7.3 (2025-08-22)

* Commented out activity dashboard

## 1.7.2 (2025-08-11)

* GROK-18656: Power Search: Error when pressing ENTER in some cases
* Excel:
  * Fixed tests timeouts
  * Fixed sometimes empty values break the parsing
* GROK-18139: Activity dashboard:
  * Added scroll on each subwidget if needed
  * Removed the header

## 1.7.1 (2025-08-11)

## 1.7.0 (2025-08-07)

* DBEXP: Data source name config
* Return string error instead of throwing error in validation function
* md/mdx file preview fixes
* GROK-17445: Complex calculated columns persisting with the layout
* Added ability to disable viewers in the viewers gallery
* GROK-17282: Fixed cases when formula contains no column after = but 2 columns before it
* Add new column:
  * Added validation for typed lists like num_list, string_list etc.
  * Skip dataframe param validation for vector functions
  * Small UI fixes
  * Additional column type validation, fixed linter errors
  * Warning in case renaming to existing name
* [#2449](https://github.com/datagrok-ai/public/issues/2449): Add new column: Using non-empty rows in preview
* Renamed disableInViewerGallery tag to showInGallery
* [#3306](https://github.com/datagrok-ai/public/issues/3306): Calculated columns: If function types validation error
* File handlers: Added ExcelJS xlsx file handler with web workers, added tests
* [#3389](https://github.com/datagrok-ai/public/issues/3389): Formula lines: Fixed formula lines preview for Scatterplot used in Trellis doesn't reflect axes configured in Scatterplot
* [#3269](https://github.com/datagrok-ai/public/issues/3269): Projects: Added sheetName for JS file-handler (Excel in this case), removed unnecessary code
* Edit formula widget improvements
* [#3392](https://github.com/datagrok-ai/public/issues/3392): Scatterplot: Fixed axes in formula lines dialog should be the same as on the viewer
* GROK-18355: Add new column: Fixed receiving errors when trying to type name
* Renamed formula widget
* GROK-18377: Line Chart: Fixed opening the Formula Lines dialog causes an error if the X-axis is split by time
* GROK-18397: Line Chart: Fixed empty formula lines dialog for some splits enabled when date/time columns are set for X/Y
* GROK-18398 : Complex calculated columns: unexpected errors in Editing
* GROK-18396: Line Chart: Formula lines are not displayed in the dialog when the X-axis is time-splitted fixed
* Search improvement
* App and samples search
* Lazy loaded object handler
* Removed denial search
* GROK-18426: Add new column: Fixed renaming column to an existing name throws errors
* GROK-14990: Viewers gallery: Made core viewers disabled if they can't be added in the gallery
* GROK-18426: Add new column: Fixed renaming column to an existing name throws errors
* GROK-18139: Activity dashboard: Implemented and added Activity dashboard

## 1.5.0 (2025-03-29)

## 1.4.1 (2025-03-18)

### Bug Fixes

* GROK-17755: Failed to open "Add viewer" dialog

## 1.4.0 (2025-02-24)

### Features

* [#2708](https://github.com/datagrok-ai/public/issues/2708): Formula lines: Changed "\$\{x\}" to "x" on Formula Lines
* Updated validation, added tests for BinBySpecificLimits
* Widgets visibility
* PowerPack: Add new column dialog: Added code mirror border when not focused
* Viewers gallery: Temporarily removed Shape map (until we reincarnate it)
* Scrolling: Saved scrolling in tab mode for browse and other things

### Bug Fixes

* GROK-17109: Calculated columns: Fixed columns are not saved to project with data sync
* Welcome: Widgets: not showing the "drag" cursor on the header since it's not working
* Fixed table opening from powerSearch
* Fixed widgetHost func
* Fixed error, when returned widget is null

## 1.2.3 (2024-11-13)

### Bug Fixes

* [#3146](https://github.com/datagrok-ai/public/issues/3146): Add new columns: Error on calculated columns validation if a complex formula is pasted
* [#3147](https://github.com/datagrok-ai/public/issues/3147): Add new columns: Columns are not calculated for some formulae inside if clause

## 1.2.2 (2024-10-28)

### Bug Fixes

* [#3119](https://github.com/datagrok-ai/public/issues/3119): Calculated column: formula with multi-argument functions is parsed incorrectly if more than one argument contains a column

## 1.2.1 (2024-09-27)

Datagrok DB explorer

## 1.2.0 (2024-09-09)

### Features

* Add new column autocomplete: show packages in the separate section in the bottom of list
* Add new column: Filter out irrelevant functions for autocomplete

### Bug Fixes

* GROK-16608: Add new column: Function 'if(true, "yes", error("Error"))' leads to validation error
* Add new column: Code mirror focus is removed after autocomplete
* [#3009](https://github.com/datagrok-ai/public/issues/3009): Calculated column hints break with round bracket + curly bracket
* Add new column: Fixed preview grid styles
* [#3008](https://github.com/datagrok-ai/public/issues/3008): Qnum function is missing from hints

## 1.1.13 (2024-08-27)

### Bug Fixes

* Fixed the PDB search (only showing existing proteins)
* Add new column: Some validation fixes

## 1.1.12 (2024-08-21)

### Bug Fixes

* [#2918](https://github.com/datagrok-ai/public/issues/2918): Typing $ in the calculated column dialog pops up the available column drop down also within a quoted field

## 1.1.11 (2024-08-20)

### Bug Fixes

* [#2993](https://github.com/datagrok-ai/public/issues/2993): Calculated columns dialog: Cannot type in any input after adding a calculated column
* [#2988](https://github.com/datagrok-ai/public/issues/2988): Calculated columns dialog: Fixed qnum type validation
* [#2981](https://github.com/datagrok-ai/public/issues/2981): Calculated columns dialog: Typing calculated formula: input is overwritten unexpectedly in some cases

## 1.1.10 (2024-08-07)

### Bug Fixes

* Add new column: incorrect input parameters when autocomplete

## 1.1.9 (2024-08-05)

### Bug Fixes

* [#2949](https://github.com/datagrok-ai/public/issues/2949): Calculated columns dialog: extra scroll bars

## 1.1.8 (2024-07-24)

* Dependency: datagarok-api >= 1.20.0*

### Features

* Updated 'Add new column' dialog: autocomplete and hints, formula validation, sorting by column type

## 1.1.7 (2024-06-12)

* Semantic value extractors
* Better tooltip phrasing
* [#2747](https://github.com/datagrok-ai/public/issues/2747): Formula lines:
  * Fixed vertical line is rendered as horizontal in the dialog
  * Added capability to change axes in line chart dialog
* Startup speed improvements
* Home page: Search: support for recognized entities
* [#2424](https://github.com/datagrok-ai/public/issues/2424): Viewers gallery:
  * Added invalid data handling in viewers gallery for Charts
  * Made Charts viewers disabled if the data is invalid in viewers gallery
* [#2830](https://github.com/datagrok-ai/public/issues/2830): Recent projects: Fixed double-clicking issue
* Help: Synchronized icons with the settings

## 1.1.5 (2023-11-28)

### Bug Fixes

* 1.18.0 Platform version compatibility, Recent projects widget

## 1.1.4 (2023-11-28)

### Bug Fixes

* Disabled queries search to increase performance, until DG 1.18.0

## 1.1.1 (2023-11-09)

### Bug Fixes

* [#2488](https://github.com/datagrok-ai/public/issues/2488): Fixed colour selector is missing for formula lines dialog

## 1.1.0 (2023-10-31)

### Features

* Provided welcome view
* Balloon is shown if viewer cannot be added
* Provided tooltip for long names
* Added toolbox toggle to statusbar

### Bug Fixes

* Fixed links
* Fixed wiki links
* Removed DistributionProfilerViewer

## 1.0.8 (2023-06-21)

Introduces Windows Manager, and a bunch of improvements in other areas

### Features

* Windows Manager (icons on the right of the status bar that control visibility of tool windows)
* Improved "Add New Column" dialog
* Redesigned Viewer Gallery
