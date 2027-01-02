# utils changelog

## v.next

* core#2965: `releaseNglStage` disposes the stage after the callbacks on `loadFile`'s promise have run, and only when it is still idle: a 3D pane leaving the page while its molecule loaded threw "Cannot read properties of undefined (reading 'length')"
* core#2407: string-categories: Added `categoryReader`, `categoryCount` and `categoryIndex`: read one category of a string column through `DG.StringColumn` without creating the others; platforms without it fall back to `Column.categories`
* core#2644: `ensureContainerRunning` fails with `Container <name> is not deployed on this server` when no container matches, instead of a `TypeError` reading `status`
* color: Added `categoryColors`: one colour per category for an app's viewers, grids and chips. A reference category (a control group) is slate and muted ones are grey; the rest take palette hues, its greys skipped, that do not depend on the order listed. The user's own colours win
* color: Added `categorySlots` and `slotsAfter`: the places in the palette an app keeps, so a category keeps its colour across sessions, renames and additions; `paletteHue` gives the hue at a place
* color: Added `setCategoryColors`: sets the colours as the column's categorical colour coding; the colours it had stay, also for categories not in it now, and a column coloured by rules (match type other than `equals`) is left alone
* color: Added `copyColorCoding`: every colour-coding tag of a column onto another, replacing the ones it had
* core#2389: `initAutoTests` loads the platform's Dart tests (`window.loadDartTests`) before it lists them, as the platform no longer registers them at startup
* core#3506: Query builder: Fixed a date "between" condition losing its inputs, and its dates turning into text, when it is loaded from a saved search, the history or a link
* core#3506: Query builder: Fixed `invalid` and `validationError` following only the condition edited last: a query with an empty condition counted as valid, and one switched to a boolean field stayed invalid
* core#3506: Query builder: Fixed a nested group staying, empty, after its last condition is deleted: the query could not be converted
* core#3506: Query builder: Made a structure condition invalid until a structure is drawn, and a similarity one without a threshold
* core#3506: Query builder: Fixed blank items and text in a numeric "in" list becoming empty values: blanks are skipped, and text that is not a number (or not a whole one, for an integer) makes the condition invalid
* core#3506: Query builder: Fixed the suggestions menu opening again after a pick, and with the suggestions for an earlier text
* core#3506: Query builder: Fixed the history showing `[object Object]` instead of the structure and threshold of a similarity condition
* core#3506: FuncCallParamsEditor: Fixed the funccall getting the value an input had before the last key: OK by Enter ran the function without it
* core#3506: SchemaEditor, PropertyTable: Added the Add icon to an empty list: there was no way to add the first item
* core#3506: SchemaEditor: Fixed the settings of a property not following its type: choices were missing for a string, the slider options for a number. A change of the type drops the settings that do not apply to the new one, and blank items of a list are not stored
* core#3506: SchemaEditor: Fixed the settings of a removed property staying on screen
* core#3506: ItemsGrid: Fixed the removal of an item clearing what is typed in the row of the new item

## 4.8.2 (2026-12-09)

* FuncCallParamsEditor: Syncs the funccall when the wrapped editor's `onParamsChanged` fires (`ParamsEditorLike.onParamsChanged`), for the editor's own changes without any event: the platform runs OK with the inputs the funccall has

## 4.8.1 (2026-12-02)

* [public#4732](https://github.com/datagrok-ai/public/issues/4732): FuncCallParamsEditor: Added the `onChanged` option for changes no input or DOM event of the wrapped editor carries, such as columns picked in a column list's dialog

## 4.8.0 (2026-11-27)

* ngl-stage: Added `nglStageOnPage` (an NGL stage made once its host is on the page and released once the host has left it) and `releaseNglStage` (the stage's WebGL context and its listeners on the document too, which `Stage.dispose()` keeps)
* BREAKING (release it as 5.0.0): Removed the `u2` namespace (`src/u2.ts`, `src/u2.css`); it moved to `@datagrok-libraries/u2`. `u2.appHeader({iconPath, learnMoreUrl, appTitle, appSubTitle, description, iconSize, bottomLine})` is `new AppHeader({icon, learnMore, title, subtitle, items | description, iconSize, bottomLine}).root`; `u2.panels.vert/horz` are u2's `divV`/`divH`; `u2.tools.runAsync(root, f)` is `ui.setUpdateIndicator` around the call, or u2's `AsyncValue` / `AsyncView`
* string-utils: Added `StringUtils.escapeRegExp`
* string-utils: `tryParseJson` takes an optional `warning` to log on malformed JSON, and a `reviver`
* validation-utils: Added `isLinkedRestriction` and `hasValidationIssue`
* Forms viewer: Fixed the mouse-over row staying set after the pointer left the viewer when the card under it had been re-rendered
* [#4647](https://github.com/datagrok-ai/public/issues/4647): Forms viewer: Fixed colour-coded fields keeping the dark text colour on a dark background
* format-version-utils: Added `isClientAtLeast(version)`

## 4.7.10 (WIP)

* `ScatterPlotLinesRenderer`: Added the automation surface — a `lines-on-scatter-plot` status provider on the scatter plot the lines are drawn onto, reporting a `line <i>` / `line <from>-<to>` hit area per line the frame actually stroked plus `lines`, `lines drawn`, `current line` and `hovered line`
* Forms viewer: Command-click toggles selection on macOS, and Command-Shift-click clears a row range.
* Forms viewer: `getWidgetStatus` now also reports `record of pinned card <n>`
* Forms viewer: `getWidgetStatus` now also reports `align of` / `font of <COL> of <label>`, `header labels`, `record of card <n>`, `card kind of card <n>`, `pinned pane shown`, `pinned values` and `pinned by`
* GROK-20849: `BitArray` is a compatibility wrapper over `DG.BitArray` (old names kept); `trueCount()` is no longer stale after raw-buffer writes; callerless members removed

## 4.7.9 (2026-08-27)

* Added FuncCallParamsEditor: adapts a `getParams()`-style dialog editor to the canonical `DG.FuncCallEditor` contract

## 4.7.8 (2026-08-07)

* #3765: Forms viewer: Added ability to pin the rows

## 4.7.7 (2026-07-09)

* GROK-20367: Forms viewer: Number formatting does not match grid in some cases

## 4.7.2 (2026-04-08)

Added method to ensure the table view for the given dataframe is active

## 4.6.14 (2025-12-15)

GROK-19378: Forms viewer: Non-molecule semantic type is incorrectly treated as Molecule

## 4.6.11 (2025-10-22)

Forms viewers: Enable custom renderers for all semantic types

## 4.6.10 (2025-10-21)

Froms viewers: extract coloring from dataframe instead of grid

## 4.6.9 (2025-10-09)

Query builder: converting strings in dates inputs

## 4.6.8 (2025-09-24)

Query builder: allow empty values for string input with 'equal' and 'not equat' operators

## 4.6.7 (2025-09-24)

Additional parameters for application header renderer

## 4.6.1 (2025-07-28)

Expect support dayjs
Expect support checking for addinal keys/colums
Json serialization added dayjs

## 4.6.0 (2025-07-25)

Compatibility with 1.26.0

## 4.5.8 (2025-05-02)

Fixes JSON serialization for NaN/Infinity

## 4.5.6 (2025-04-22)

Fixed error in invokeTestsInCategory

## 4.5.5 (2025-04-22)

Fixed tests failing due to DG.Widget.getAll() errors

## 4.5.3 (2025-04-14)

Added the drawLines method

## 4.4.2 (2025-03-10)

Added a method to verify that a container is running, starting it if necessary

## 4.4.1 (2025-14-01)

Testing output info minor update

## 4.3.9 (2024-13-07)

Added ability to set test owner in core tests

## 4.3.9 (2024-11-07)

Added ability to set category responsivness

## 4.3.8 (2024-11-06)

Added ability to set test responsivness

## 4.3.7 (2024-10-31)

Fix svgToImage for non Latin1 chars

## 4.3.6 (2024-10-03)

Add new item getting from items grid

## 4.3.4 (2024-09-25)

utils lib: Add setActive and onValueChanged for ActiveFiles for dialog history

## 4.3.5 (2024-09-26)

utils lib: Add setActive and onValueChanged for ActiveFiles for dialog history

## 4.2.30 (2024-09-06)

Preparing 1.21.1 release

## 4.2.29 (2024-08-23)

Fixed test reporting

## 4.2.28 (2024-08-21)

Forms viewer: Fixed color coding bug (incorrect indexing if dataframe is filtered or sorted)

## 4.2.27 (2024-08-16)

Invocation time refactoring

## 4.2.26 (2024-08-15)

Invocation time refactoring

## 4.2.25 (2024-08-15)

Added invocation time to tests

## 4.2.24 (2024-08-09)

Forms viewer: Don't use color coding with molecule columns

## 4.2.23 (2024-08-09)

Forms viewer: Ability to resize header, sending event on input click

## 4.2.22 (2024-08-09)

Added stress test invocation method

## 4.2.21 (2024-08-07)

Added stress test flag to test options

## 4.2.20 (2024-08-06)

Optimize linesrenderer for short lines and no mouseover checking conditions. add options to items grid

## 4.2.19 (2024-08-02)

Fix benchmark timeout

## 4.2.18 (2024-08-02)

Added benchmark timeout as test variable

## 4.2.17 (2024-08-02)

ScatterPlotLInesRenderer: speed up multiple lines indexes calculations

## 4.2.16 (2024-08-02)

Fixed core tests output to the Test Manager app

## 4.2.15 (2024-07-30)

Removed Unhadled exception test for benchmarks

## 4.2.14 (2024-07-29)

Fixed setting lines width, color and opacity in ScatterPlotLinesRenderer

## 4.2.13 (2024-07-15)

Added benchmark flag to category options

## 4.2.12 (2024-07-15)

Added benchmark flag to test options

## 4.2.11 (2023-06-20)

New tests reporting method.

## 4.2.10 (2023-06-17)

Fixed core tests compatibility.

## 4.2.9 (2023-06-13)

Fixed viewer testing.

## 4.2.8 (2023-06-05)

Fix the infinite loading of tests.

## 4.2.7 (2023-06-05)

Fix the lastError problem in the test engine.

## 4.2.6 (2023-05-29)

### Features

* Added timeouts for before/after
* Timeout function was updated to async method

## 4.2.5 (2024-05-13)

### Bug fixes

* Forms viewer: catching exceptions when creating inputs for types

## 4.2.4 (2024-05-09)

### Features

* Ability to test viewers with async rendering

## 4.2.3 (2024-05-06)

### Features

* Added support to check Sets and Maps
* Added serialization support for Sets and Maps

## 4.2.2 (2024-04-22)

### Bug fixes

* Forms Viewer: Added check for undefined grid when calculating color coding

## 4.2.1 (2024-04-19)

### Features

* Added svgToImage

## 4.2.0 (2024-04-01)

### Features

* Added active files handler

## 4.1.45 (2024-02-20)

### Bug fixes

* [#2687](https://github.com/datagrok-ai/public/issues/2687): Forms viewer: Fixed molecule size option name

## 4.1.44 (2024-02-16)

### Features

* [#2687](https://github.com/datagrok-ai/public/issues/2687): Forms viewer: Added an option to adjust the size of the
  molecule.
* Lowered line threshold for scatterplot lines renderer.

## 4.1.43 (2024-02-15)

### Features

* Added category for core tests.
* Added methods to items grid.

## 4.1.42 (2024-02-12)

### Features

* Updated lines renderer for scatterplot.

## 4.1.41 (2024-02-01)

## 4.1.40 (2024-01-29)

### Features

* Added to testViewer support options.awaitViewer

### Bug fixes

* Fixed testViewer for element selector

## 4.1.39 (2024-01-26)

## 4.1.38 (2024-01-19)

### Features

* Added timeout option.

## 4.1.37 (2024-01-19)

### Features

* Integrated Dart tests.
* Saved test console logs.

### Bug Fixes

* Added reason for test event.

## 4.1.36 (2023-12-14)

### Bug Fixes

* Fixed test data for the Biostructure viewer.

## 4.1.35 (2023-12-13)

### Bug Fixes

* Scatterplot lines renderer: Sending mouse event on line click.

## 4.1.34 (2023-12-12)

### Bug Fixes

* Forms viewer: Updated layout initial size.

## 4.1.33 (2023-11-30)

### Bug Fixes

* Forms viewer: Fixed indicator margins.

## 4.1.32 (2023-11-30)

### Bug Fixes

* Lines renderer: Fixed incorrect arrows direction in case of multilines.

## 4.1.31 (2023-11-29)

### Features

* Forms viewer:
  * Updated viewer layout.
  * Added styles for updated molecular input.
  * Click on input makes row current.
  * Made column label clickable.
  * Added tooltip on value.
  * Added close button for column labels.
  * Added indicators for current and mouse over row.

### Bug Fixes

* Forms viewer: Fixed setting input text color.

## 4.1.30 (2023-11-27)

### Bug Fixes

* Fixed tests running.

### Features

## 4.1.29 (2023-11-27)

### Features

* Forms viewer:
  * Handled color coding changing, columns removing, input values changing.
  * Made inputs read-only.
  * Set default limit for columns number.
  * Added reaction to Ctrl, Shift, and Ctrl+Shift-click.
  * Added help link.
  * Updated viewer layout.
* Test engine improvements:
  * Before/after isnow skipped if category is skipped.
  * Results now have a stacktrace.

### Bug Fixes

* Forms viewer:
  * Fixed styles.
  * Fixed removing several columns at once.
  * Fixed freezing when mouse enters form.
  * Fixed rendering when showCurrentRow is unset.
  * Fixed rendering in case showCurrentRow and showMouseOverRow are both switched off.
  * Fixed text color coding.
  * Fixed showSelectedRows and checkboxes height.

## 4.1.28 (2023-11-16)

### Features

* Added Forms viewer.

## 4.1.27 (2023-11-16)

### Features

* Added ArrayBuffer to JSON serialization.

## 4.1.26 (2023-11-14)

### Features

* Added capability to set line arrow size on scatterplot.

## 4.1.25 (2023-11-14)

## 4.1.24 (2023-11-11)

### Features

* Improved `appHeader` function.

## 4.1.23 (2023-11-11)

### Features

* Added `appHeader` function.

### Bug Fixes

* Fixed Dart tests in Test Manager.

## 4.1.22 (2023-11-09)

### Features

* Added `demoSkip` option in tests.

## 4.1.21 (2023-11-08)

### Features

* Improved lines rendering on scatterplot.

## 4.1.20 (2023-11-03)

### Features

* Improved vector operations.

## 4.1.19 (2023-10-30)

### Features

* Line rendering on scatterplot improvements.

## 4.1.18 (2023-10-17)

### Features

* Added unsupported dataset for viewers test.

## 4.1.17 (2023-10-13)

### Features

* Added demo tests registration.

## 4.1.16 (2023-10-12)

### Features

* Implemented generic method to draw lines on the scatterplot.

## 4.1.15 (2023-10-04)

### Bug Fixes

* Updated ItemsGrid classes.

## 4.1.14 (2023-09-13)

### Bug Fixes

* Added events after adding ItemsGrid.

## 4.1.13 (2023-09-13)

### Bug Fixes

* Fixed ItemsGrid removing label.

## 4.1.12 (2023-09-12)

### Bug Fixes

* Updated ItemsGrid with custom inputs.

## 4.1.11 (2023-09-10)

### Bug Fixes

* Fixed captions for ItemsGrid.

## 4.1.10 (2023-09-01)

### Bug Fixes

* Fixed checkbox for ItemsGrid.

## 4.1.9 (2023-09-01)

### Bug Fixes

* Added prefix for test parameters.

## 4.1.8 (2023-09-01)

## 4.1.7 (2023-08-31)

### Bug Fixes

* Fixed color input for ItemsGrid.

## 4.1.6 (2023-08-31)

### Features

* Added ItemsGrid component.

## 4.1.5 (2023-08-30)

### Bug Fixes

* Fixed tags for initTests().
* Handled test return values.
* Tests now run by name.

## 4.1.4 (2023-07-25)

### Bug Fixes

* Custom functions now run before tests.

## 4.1.3 (2023-07-19)

### Bug Fixes

* Fixed log transforms.

## 4.1.2 (2023-07-17)

### Bug Fixes

* Fixed y invertion when converting the coordinates in Transform.

## 4.1.1 (2023-06-30)

### Bug Fixes

* Fixed exception check.
* Fixed benchmark timeout.

## 4.1.0 (2023-06-30)

This release focuses on improving stability.

### Features

* Resurrected test tracking system.

## 4.0.17 (2023-06-28)

### Bug Fixes

* Removed y inversion in transform axes.

## 4.0.16 (2023-06-28)

### Bug Fixes

* Added test timeout for categories.

## 4.0.15 (2023-06-26)

### Features

* Added the capability to use custom test timeout.

## 4.0.14 (2023-06-26)

### Bug Fixes

* Fixed universal viewer test.

## 4.0.13 (2023-06-23)

### Bug Fixes

* Fixed test timeout setting.

## 4.0.12 (2023-06-12)

### Features

* Added linear and log transforming for screen/world coordinates and the coordinate grid.

## 4.0.11 (2023-06-07)

### Features

* Added typing for the ColumnInput.

## 4.0.10 (2023-06-01)

## 4.0.9 (2023-06-01)

### Features

* Improved test engine.

## 4.0.8 (2023-05-25)

### Features

* Added normalized matrix calculation.
