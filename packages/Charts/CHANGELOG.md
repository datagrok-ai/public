# Charts changelog

## v.next

* core#3514: Group Analysis: The T-test and the group charts count identical rows, leave empty cells out (they entered as 0 or -2147483648), and a group with a single row leaves the other p-values in place
* core#3457: Radar: The tooltip shows an empty value as empty, not as -2147483648 or 2.68e-34
* core#2689: Chord: CSV and PNG as ZIP and As Presentation draw the whole diagram instead of its lower-right quarter
* core#2987: Timelines: Fixed the crash on a bigint column: defaults skip it, and choosing one as a column shows an error
* core#2407: Chord, Sankey, Word cloud, Timelines: Read the category count without creating every distinct string
* core#3133: Surface plot: Fixed the crash when an axis has long or multi-line category labels (molfiles); labels are cut to one short line
* [public#5027](https://github.com/datagrok-ai/public/issues/5027): Surface Plot: Filtering the table breaks the surface into crossing sheets
* core#2570: Globe: Fixed three.js errors when a 3D scatter plot was opened earlier in the session
* core#3122: Globe: Fixed the crash on a latitude, longitude, magnitude or color column that is not a stored int or double one (big int, virtual, ...); the viewer picks only such columns and shows a message for others. Test: "Viewers: Globe | a latitude column other than a stored int or double one shows a message"
* core#3099: Radar: Shows the "requires a minimum of 1 numerical column" message instead of erroring on every redraw when none of the selected columns is numerical
* core#2672: Multiplot: Fixed the crash on a click on a category label or a timeline; the click selects the shown rows of the category, and a click on a point selects its row
* core#3136: Word cloud: Fixed the crash on a non-string word column with missing values; the viewer shows its column message instead
* core#3135: Timelines: Fixed the crash when the color or event column is not a string column; their values are shown as text. Test: "Timelines | Color map"

## 1.9.0 (2026-11-27)

* core#1765: Detectors: Declared the column types the semantic type detectors check, so the platform no longer calls them for other columns
* [public#4548](https://github.com/datagrok-ai/public/issues/4548): Sankey: Fixed freezing on large tables by drawing one link per source-target pair instead of one per row
* [public#4459](https://github.com/datagrok-ai/public/issues/4459): Timelines: Date Format resets to the default on any column change
* [public#4462](https://github.com/datagrok-ai/public/issues/4462): Sankey: a Value column with negative values or only zeros draws with no message
* [public#4514](https://github.com/datagrok-ai/public/issues/4514): Charts: Sankey: a click on a node selects rows the filter hides
* [public#4477](https://github.com/datagrok-ai/public/issues/4477): Charts: Sunburst paints a partial selection as full on the outer rings and not at all on the inner ring
* core#1174: Sunburst, Tree: Fixed the filter of a click staying after the clicked column is removed or the hierarchy changes
* Tests: Added "Viewers: no rows": every viewer with every row filtered out and with every row deleted logs no error

## 1.8.2 (2026-10-29)

* Word cloud: Fixed errors logged after the viewer is closed while a render waits for its size
* Radar: Fixed the legend overlapping the chart
* [public#4422](https://github.com/datagrok-ai/public/issues/4422): Charts: Sunburst does not show rows selected in the grid
* [public#4423](https://github.com/datagrok-ai/public/issues/4423): Tree viewer: Doesn't handle removal of the Size and Color columns
* [public#4421](https://github.com/datagrok-ai/public/issues/4421): Chord: Doesn't handle removal of the From column correctly
* [public#4420](https://github.com/datagrok-ai/public/issues/4420): Sankey: Doesn't handle removal of the Source column
* Sunburst, Radar, Timelines, Surface plot, Globe, Word cloud: Fixed handling of removed columns: an optional column is cleared, a required one is replaced, and a column whose type changes stays selected
* Group analysis: Fixed handling of a removed Group by column
* [public#4425](https://github.com/datagrok-ai/public/issues/4425): Sunburst, Tree: the filter of a click stays after the viewer is closed or On Click is switched to Select
* [public#4424](https://github.com/datagrok-ai/public/issues/4424): Word Cloud: Incorrect handling of invalid Rotation Step input
* [public#4393](https://github.com/datagrok-ai/public/issues/4393): Tree: Fixed Shift+click on a branch not filtering, with an error, when On Click is Filter
* [core#881](https://github.com/datagrok-ai/core/issues/881): Word cloud: Fixed out-of-memory errors and missing words when a column's values are very long
* GROK-21150: Surface plot: Fixed an error when the plot opened on a table with a datetime column on an axis
* Radar, Timelines, Tree: Added the automation surface — `getWidgetStatus` hit areas and readings, `isRenderPending` / `onRendered` / `renderError`
* Sankey, Chord: Added the automation surface — node, link, category and chord hit areas and readings, `isRenderPending` / `onRendered` / `renderError`
* Globe: Added the `points` automation reading and `isRenderPending` / `onRendered`
* Globe: Fixed a filter change not redrawing the globe
* Tree: Fixed one failed render stopping every later render
* GROK-21110: Sankey: Fixed "Invalid array length" when the filter leaves no rows; it now draws nothing, as it does when no row has both a source and a target
* Sankey: Fixed nodes drawn with no height when the Value column has a missing value (demog's M and Caucasian)
* GROK-21101: Sunburst: Fixed an error when reordering columns in the Order or Hide Columns dialog
* GROK-21111: Chord: Fixed the "Column '' not found" error when From and To are set to the same column
* Sunburst: Added the automation surface — `getWidgetStatus` reports a `segment <path>` hit area per drawn sector (a point the sector confirms it contains, not its bounding box; an empty value as `(empty)`) plus `segments`, `segment names`, `rows of segment <path>`, `hierarchy columns`, `on click`, `include nulls` and `rows shown`; added `isRenderPending` / `onRendered` / `renderError`
* Word cloud: Fixed two ways the viewer reported a cloud that was not there. A render on a host the dock has not sized yet emptied the root and then threw on the size, leaving no canvas, no message and a render that stayed pending for ever; it now measures the root as well as the host and keeps the picture that is up until a size it can use comes back. And a render declared itself finished on a canvas with no words in it — `echarts.init` creates the canvas, but the layout that places the words runs in the macrotask `setOption` queues — so it now waits for the boxes the layout leaves, which is what the automation surface reports
* Word cloud: Added the automation surface — `getWidgetStatus` reports a `word "<name>"` hit area per laid-out word plus `words`, `word names`, `rows of word "<name>"`, `column`, `rows shown`, `font` and the message the viewer shows instead of a cloud; added `isRenderPending` / `onRendered`
* GROK-20800: Timelines, Radar: Fixed the legend container placement — it is now a full-height strip on the right, filled by the legend
* Fixed the package build failing on `TS2610` — `name` is an accessor on the u2 `Component` base, so the viewer overrides it with its own accessor instead of redeclaring it as a property
* Charts | Globe: Fixed crash when columns are removed from the underlying dataframe
* GROK-20846: Charts: Timelines: X axis labels overlap and are unreadable
* [3677](https://github.com/datagrok-ai/public/issues/3677): Charts: Radar: Add absolute normalization with configurable min/max per axis
* Multiplot: Fixed duplicate points and wrong rows in split plots (CH-02)
* Radar: Missing values are no longer drawn as zeros (CH-03)
* Group Analysis: Group charts now respect filtering and sorting (CH-04)
* Tree: Fixed the tree not updating on data edits (CH-05)
* Word cloud: Fixed ignored filter (CH-06)
* Word cloud: Ctrl+click now adds to the selection (CH-07)
* Sankey: Fixed all rows shown when the filter matches none (CH-08)
* Radar: Fixed clicking the first row (CH-10)
* Tree, Sunburst: Fixed one bad molecule hiding the remaining structure labels (CH-14)
* Timelines: Mouse-wheel zoom now works on the time axis (CH-18)
* GROK-20892: Charts: Word cloud silently loses its column in layouts saved before the columnColumnName to wordColumnName rename

## 1.8.1 (2026-07-13)

* GROK-18695: Forced d3-color >= 3.1.0 (ReDoS fix under circos); kept echarts 5 — the 6.1.0 upgrade (XSS fix GHSA-fgmj-fm8m-jvvx) deterministically breaks the Tree and Surface plot viewers (CI EXECUTION TIMEOUT on two independent runs) and needs a proper migration
* Moved the Charts Playwright E2E suite into the package (`playwright/`); helpers sourced from `@datagrok-libraries/test/src/playwright`
* GROK-19683: Charts | Tree viewer: Option to customize molecule label size
* GROK-20084: Radar, Tree, Timelines: Broken help page
* GROK-19362: Charts: Radar: Inherits ordinary column coloring but not linked

## 1.7.0 (2026-03-20)

### Features

* Charts: Radar: Added legend

### Bug Fixes

* Charts: Timelines: Fixed legend color changes not reflected on chart
* GROK-15543: Charts | Sunburst: Does not support collaborative filtering
* GROK-18321: Charts | Tree viewer: Broken molecular label for radial layout

## 1.6.2 (2026-02-06)

### Features

* Charts: Sankey: Add support for color-coding nodes and links

### Bug Fixes

* GROK-19376: Projects: errors for opening data with radar viewer
* [3221](https://github.com/datagrok-ai/public/issues/3221): Charts | Tree: Add configuration to hide overlapping labels
* GROK-19226: Charts | Tree: Failed to load saved layout with attached tree viewer
* GROK-19095: Charts | Radar: Trigger the label formatter when resizing
* GROK-19097, GROK-19098: Charts: Chord: Row Source works incorrectly for some values
* GROK-17788: Globe viewer: Doesn't react on filtering when rowSource = Filter
* GROK-13833: Charts | Chord: Should respond on selecting groups
* GROK-18757: Charts: Radar: Improve column label visualization to prevent their cutting
* GROK-19035: Charts | Timelines: Range slider breaks in some cases


## 1.6.0 (2025-07-28)

### Bug Fixes

* GROK-18408: Charts | Radar: Console errors when click None in Select columns dialog
* [3420](https://github.com/datagrok-ai/public/issues/3420): Charts | Tree: Move "Show mouse over line" to Style section in properties
* [3421](https://github.com/datagrok-ai/public/issues/3421): Charts | Tree: Different row source behavior for changing "on click" property
* GROK-17772: Charts | Chord: Re-rendered only after click when filtering
* GROK-18576: Charts | Radar: Errors when switching to earthquakes dataset

## 1.5.5 (2025-07-03)

### Bug Fixes

* [3397](https://github.com/datagrok-ai/public/issues/3397): Tree viewer: selection and clicking issues

## 1.5.4 (2025-05-29)

### Bug Fixes

* Charts: Sunburst: Limit number of rendered columns

## 1.5.3 (2025-05-27)

### Bug Fixes

* [3377](https://github.com/datagrok-ai/public/issues/3377): Sunburst: Tooltip displays wrong number of rows

## 1.5.2 (2025-05-12)

### Features

* [3298](https://github.com/datagrok-ai/public/issues/3298): Tree:
  * Added Ctrl+Click support for branch selection to enable filtering
  * Implemented collaborative filtering

### Bug Fixes

* GROK-18010: Charts | Sunburst: Viewer formatting reset on property changes
* GROK-18011: Charts | Sunburst: Molecules appear smaller/bigger than expected
* GROK-18009: Charts | Sunburst: Errors after changing table with opened 'Select columns' dialog
* GROK-18036: Charts | Sankey: Selecting an empty column in the context panel causes errors
* GROK-18035: Charts | Sankey: Errors on hover after applying filters
* GROK-18087: Charts | Tree viewer: Size aggregation types 'nulls' and '#selected' break the viewer
* GROK-18085: Charts | Radar: Empty chart after restoring from project

## 1.5.1 (2025-04-01)

### Bug Fixes

* GROK-17944: Multiplot: New plot is added to CloseAll context menu

## 1.5.0 (2025-03-31)

### Features

* Moved Multiplot from separate package to Charts

### Bug Fixes

* [3307](https://github.com/datagrok-ai/public/issues/3307): Tree viewer not clickable upper node
* GROK-17781: Tree: Exception opening city_gps dataset
* GROK-17769: Radar: "Columns" on null
* GROK-17819: Console contains many messages

## 1.4.4 (2024-02-27)

### Features

* [#3249](https://github.com/datagrok-ai/public/issues/3249): Tree: Add cross-viewer selection

### Bug Fixes

* [3245](https://github.com/datagrok-ai/public/issues/3245): Tree: Usability issues:
  * Combination "Row Source: All - On Click: Filter" works differently in several cases
  * The viewer re-renders on every branch click, even when the row source remains unchanged
  * Pressing ESC on the keyboard deselects rows in the table, but the highlighting remains on the viewer
* GROK-17619: Charts | Tree viewer: Symbol size changes when aggregation function is set

## 1.4.3 (2024-01-30)

### Features

* [#3221](https://github.com/datagrok-ai/public/issues/3221): Tree: Improvements:
  * Display row counts for each branch
  * Allow selection of sets in each branch to be either filtered or selected in the grid
  * Enable font size customization
  * Fix issue where the last-level categories are not readable in horizontal view
  * Add a setting to hide null values
  * Support structure rendering
  * Use standard tooltips

### Bug Fixes

* GROK-17376: Charts | Tree: "NaN.floor()" error while changing Color in properties
* GROK-17405: Charts | Tree: Changing Size in properties caused errors
* GROK-17414: Charts | Tree: Dragging down the three causes errors
* GROK-17420: Charts | Tree: Prevent view reset when changing Symbol size, Label rotation, or Font size
* GROK-17424: Charts | Tree: Flickering structures when ShowMouseOverLine is enabled

## 1.4.2 (2024-12-19)

### Bug Fixes

* GROK-16954: Charts: Fixed globe throws errors if no column found
* Charts: Sunburst: Improved logic for labels rendering
* Charts: Word cloud: Fixed cases when no column selected
* [#3196](https://github.com/datagrok-ai/public/issues/3196): Charts: Sunburst causes performance issues
* Charts: Sunburst: Resolved an issue where certain columns were not used when applying the row source
* Charts: Sunburst: Increased the size of rendered structures in the tooltip and implemented dynamic size adjustments based on segment size

## 1.4.1 (2024-10-03)

### Bug Fixes

* GROK-16844: Word cloud: Fixed viewer opens empty on SPGI dataset
* Charts: Sunburst: Fixed test throws exception when this.dataframe is null in _render() in then
* Charts: Tree: Fixed test throws exception when this.dataframe is null in _render() in then

### Features

* [#3090](https://github.com/datagrok-ai/public/issues/3090): Sunburst: Usability improvements:
  * Reduce free space around
  * Reordering of the columns in the dialog is not reflected on the fly
* [#3097](https://github.com/datagrok-ai/public/issues/3097): Sunburst: change Row Source to 'All' once the setting 'On Click' is switched to 'Filtered'
* Charts: Sunburst: Improve logic for labels rendering

### Bug Fixes

* Dependency on the chem package has been removed

## 1.3.5 (2024-08-30)

### Features

* Charts: Sunburst: Speed up

## 1.3.4 (2024-08-23)

### Bug Fixes

* [#2994](https://github.com/datagrok-ai/public/issues/2994): Charts | Sunburst: Double click on the viewer resets the view
* [#2992](https://github.com/datagrok-ai/public/issues/2992): Charts: Sunburst does not select/filter on empty category
* Charts: Sunburst: Update emphasis in order not to fade out other data
* Charts: Sunburst: Use only categorical columns for building the hierarchy
* [#2979](https://github.com/datagrok-ai/public/issues/2979): Charts: Sunburst is showing default columns instead of selected ones after applying layaout in some cases
* Charts: Demo: Fix globe viewer doesn't show points

## 1.3.3 (2024-08-08)

### Bug Fixes

* [#2954](https://github.com/datagrok-ai/public/issues/2954): Sunburst: Unsupported columns are not filtered out in column selector

## 1.3.2 (2024-07-24)

## 1.3.1 (2024-07-02)

### Features

* GROK-15340: Charts | Radar: Support multiple series

### Bug Fixes

* GROK-15132: Charts | Timelines: Error when using the legend

## 1.3.0 (2024-03-21)

### Features

* [#2500](https://github.com/datagrok-ai/public/issues/2500): Sunburst: Improvements:
  * Implemented on-click filtering
  * Added Row Source
  * Provide a dialog like Order and Hide with all/visible/ hidden
  * Turned off the ability to drill down on click (ctrl +click or cmd+click)
  * Implemented the logic of wrapping the long labels
  * Added a tooltip: label + row count

### Bug Fixes

* Radar viewer minor imrpovements
* Links fixes
* [#2500](https://github.com/datagrok-ai/public/issues/2500): Sunburst: Labels were hidden after the structures were added
* GROK-15166: Charts | Sunburst: Error when trying to switch the Table property

## 1.2.2 (2023-09-19)

### Bug Fixes

* Fixed error when closing Radar viewer
* Fixed errors in Surface plot
* [#2096](https://github.com/datagrok-ai/public/issues/2096): Sunburst: Added different click types (make work for Mac keyboard shortcuts)

## 1.2.1 (2023-08-24)

### Bug Fixes

* [#2292](https://github.com/datagrok-ai/public/issues/2292): Suburst: Doesn't respond on table switching

## 1.2.0 (2023-08-17)

### Bug Fixes

* [#2098](https://github.com/datagrok-ai/public/issues/2098): Sunburst: UI/UX improvements:
  * Fixed an error when clicking on the root node
  * Minor tooltip and rendering fixes
  * Render if column semtype is molecule

## 1.1.1 (2023-08-02)

### Features

* [#2098](https://github.com/datagrok-ai/public/issues/2098): Sunburst: Added group tooltips using showRowGroup

## 1.1.0 (2023-08-01)

This release focuses on adding new functionality and improving the existing one.

### Features

* Switched to class decorators for registering viewers
* [#1974](https://github.com/datagrok-ai/public/issues/1974): Timelines: Set the default date format based on the time difference between event start and end values
* [#2096](https://github.com/datagrok-ai/public/issues/2096): Sunburst: Add different click types, highlighting, selection, remove animations:
  * Implemented Ctrl + Click for selecting specific parts of the plot
  * Implemented Shift + Click for adding selection on the plot
  * Implemented Ctrl + Shift + Click for removing selection
  * Implemented highlighting to sync with other viewers
  * Removed animations
* [#2098](https://github.com/datagrok-ai/public/issues/2098): Sunburst: UI/UX improvements:
  * Added tooltips
  * Added molecule rendering on plot
  * Synchronized plot with the table color coding
  * Text doesn't render if it doesn't fit
* [#2097](https://github.com/datagrok-ai/public/issues/2097): Sunburst: Add reset viewer functionality:
  * Added viewer reset on double click and to the context menu
  * Unsubscribes from events when viewer detached

### Bug Fixes

* [#1968](https://github.com/datagrok-ai/public/issues/1968): RadarViewer does not allow changing columns in SpiderChart:
  * Show actual number of columns that are selected
  * RadarViewer contains non numerical columns
* [#1962](https://github.com/datagrok-ai/public/issues/1962): RadarViewer errors on bigint datatype
* Surface plot fixes (format, axis labels)
* [#2098](https://github.com/datagrok-ai/public/issues/2098): Sunburst: UI/UX improvements:
  * Verified that the hierarchy column order is persisted properly if we reopen the "hierarchy" dialog
  * Fixed wrong behavior when second-level classes were not aggregated

## 1.0.24 (2023-05-26)

### Bug Fixes

* [#1973](https://github.com/datagrok-ai/public/issues/1973): Timelines: Visualization is not shown if the Split by column contains long category names
