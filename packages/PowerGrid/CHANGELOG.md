# Power Grid changelog

## v.next

* core#3479: Tags: Fixed an error for a legend item of a viewer whose table is not open in a view
* core#3479: Forms: The tooltip of a field shows again on hover
* core#3505: Forms: Cards show edited values, and a pinned row stays pinned after its value is edited
* core#2407: Forms: Sized a string column by its category count, creating its strings only when it has fewer than 50
* core#2594: Image URL, Binary image: Fixed "Cannot read properties of null" when an image loads for a cell drawn outside a grid (a tooltip, a form)
* [core#1914](https://github.com/datagrok-ai/core/issues/1914): Pie chart, VlaaiVis: Fixed "Null check operator used on a null value" on every render of a subsector from a legacy layout saved without a desirability line

## 1.9.0 (2026-11-27)

* core#1765: Detectors: Declared the column types the semantic type detectors check, so the platform no longer calls them for other columns
* [core#637](https://github.com/datagrok-ai/core/issues/637): GPU scatter plot: Made markers take the alpha of their colors (marker opacity and category colors), as the core draws them
* [#3924](https://github.com/datagrok-ai/public/issues/3924): Scatter plot: Switched to the canvas renderer while a string axis has a category order (`xCategoryOrder`, `yCategoryOrder`)
* WebGPU: On Windows, when the browser computes on an integrated GPU, a one-time tip says how to move it to a dedicated GPU, if the computer has one (Windows Settings > System > Display > Graphics > High performance): Chrome ignores WebGPU's high-performance request there
* Tests: Added `Forms viewer` 'A pinned row stays pinned under a filter that hides it and leaves the pinned pane once deleted', moved from BDD
* [public#4452](https://github.com/datagrok-ai/public/issues/4452): Forms: Fixed a layout naming a removed column throwing an error on every render
* VlaaiVis: Fixed the settings growing wider than the Context Panel when Columns lists many columns, which hid the columns' gear icons and scrolled the panel sideways
* [public#4378](https://github.com/datagrok-ai/public/issues/4378): Summary columns: Fixed a source column brought back by Ctrl+Z not returning to its summary column (a Tags column stayed blank)
* [public#4431](https://github.com/datagrok-ai/public/issues/4431): PowerGrid: Pie Chart summary column throws an error on hover when all its source columns are removed
* Tests: Added BDD regression scenarios for an empty integer cell on the Forms card ([#3561](https://github.com/datagrok-ai/public/issues/3561)) and a Sparklines summary column surviving hidden and shown columns ([#1093](https://github.com/datagrok-ai/public/issues/1093))
* [public#4411](https://github.com/datagrok-ai/public/issues/4411): PowerGrid: Radar summary column throws errors when all its source columns are removed
* Tests: Added BDD claims for Ctrl+Z bringing a removed source column back to its place (GROK-19942) and a known-failure scenario for the Tags column left blank after that Ctrl+Z ([#4378](https://github.com/datagrok-ai/public/issues/4378))
* Tags: Made a Tags column as wide as its widest cell when the renderer takes over, instead of 80 px that shortened the tags
* [core#644](https://github.com/datagrok-ai/core/issues/644): Skip rendering the Forms viewer while it has no table
* [core#656](https://github.com/datagrok-ai/core/issues/656): Migrate legacy pie chart subsectors without functionType when reading settings
* Scatter plot: Made hovering a GPU-drawn plot cheaper: the check the core runs on every mouse move reads only what it needs and no longer rebuilds the viewer's info map, and hit tests answer for the frame on screen without re-reading the plot (about 40% less PowerGrid time per mouse move)
* Scatter plot: Made the GPU renderers draw marker shapes up to 40× faster when most rows are in view (2M circles: about 200 ms a frame down to 7 ms), so zooming and panning a large plot from its overview stays at the display's frame rate on WebGPU and WebGL; the markers look exactly as before
* [public#438](https://github.com/datagrok-ai/public/issues/438): Binary Image: Decodes each image once and draws it in the same paint, instead of decoding every visible image again after each repaint
* [public#438](https://github.com/datagrok-ai/public/issues/438): Binary Image: Byte columns that are not images (PDFs, hashes) are no longer shown as empty image cells
* [public#438](https://github.com/datagrok-ai/public/issues/438): Binary Image: Double-click previews the image, with Replace... to load another one, and no longer opens a text editor showing the byte count
* [public#4233](https://github.com/datagrok-ai/public/issues/4233): Fixed the Color, Tags and Multi Choice renderers drawing the first row's value for every item in viewer legends and pie chart labels
* Scatter plot: Fixed "Failed to autostart: viewers is not iterable" logged at startup when a non-table view (a script, a Diff Studio model) was open
* Tests: Added package tests for the summary columns and the Forms viewer through a layout and a project, and for the Tags renderer marking only flagged rows without painting the grid over (GROK-20888); the bdd features keep the UI gestures
* Scatter plot: Added a WebGL renderer for plots over 50K rows where WebGPU is unavailable or blocked: dots, all marker shapes (also per row, by a Markers column), sizes, colors, opacity, borders, selection, filtered-out rows and hit testing, matching the CPU renderer
* Scatter plot: Rewrote the WebGPU renderer to draw what the WebGL one does: it matches the CPU renderer (dots pixel for pixel, sharp on high-DPI screens), draws per-row marker shapes, borders and opacity as the canvas does, compiles its pipelines once instead of every frame, and draws in the same frame as the axes; a lost device or a validation error falls back to WebGL
* Scatter plot: The GPU renderers leave plots with labels next to the markers, a datetime axis by a time unit, or a non-numeric, non-string axis column to the CPU renderer, which draws them right
* Scatter plot: A large plot drawn on the CPU before the package loaded switches to the GPU when it does
* Forms: Fixed the mouse-over card keeping a row after the pointer left the viewer, when the card under the pointer had been re-rendered (in `@datagrok-libraries/utils`)
* Tests: Added `bdd/features/grid/summary-columns.feature` (14 tests), translating the summary-column scenarios of the TestTrack grid specs: every renderer item of Add > Summary Columns with its renderer read from the grid, the top-panel remove icon (GROK-18256), a Tags column whose source column is removed (GROK-19942), a renamed source column, the columns across a layout and a project, and what a Tags column draws (GROK-20888)
* Summary columns: Fixed the autostart failing with "Cannot read properties of undefined (reading 'dataFrame')" when it landed while a table view was still being built
* Summary columns: Fixed the source-column rename and remove handler skipping Tags columns — it looked the settings up under the grid's lower-case cell type, where the Tags renderer keeps them under `Tags`; a removed source column now leaves the Tags column's settings
* Forms viewer: Fixed the viewer drawing no cards at all when the leading card has no row (after a grid-header sort clears the current row, or with Show Current Row off and nothing hovered): a card for no row now keeps a real card's size, so the record cards stay laid out
* GROK-20888: Fixed the Tags and Bar summary columns painting the whole grid body in the chip color (a canvas path leak: `roundRect` without `beginPath`)
* Tests: Added the `bdd` project with five Forms viewer features (30 scenarios) on the `viewers` tier, and gave the viewer its automation surface (`isRenderPending`, `onRendered`, `getWidgetStatus` with cards, fields, labels and sort indicators as hit areas)
* GROK-20380: Fixed the Forms viewer ordering its cards by the spreadsheet's sort with Use Grid Sort off

## 1.8.4 (2026-09-03)

* [#3765](https://github.com/datagrok-ai/public/issues/3765): Forms viewer: Added the ability to pin rows via the context menu; pinned forms stay in place when scrolling
* Vlaaivis manager: Fixed the `mpo-line-editor` import path, which broke the build after the editor moved into `mpo/editors/`
* Vlaaivis: Fixed the build against the MPO desirability union — `Subsector` is an intersection now (an interface cannot extend a union), and `VlaaivisColumnMetadata` is typed on the numerical member it has always been
* VlaaiVis: Redesigned the configuration editor

## 1.8.3 (2026-07-09)

* [#3781](https://github.com/datagrok-ai/public/issues/3781): Forms viewer: Added font size control
* GROK-20367: Forms viewer: Number formatting does not match grid in some cases

## 1.8.2 (2026-05-07)

* Introduced SVG cell renderer with content-based LRU caching for canvas rendering
* Added SVG semantic type auto-detector
* Tags cell renderer: Tags are colored consistently with the Colors panel — explicitly assigned category colors apply, and default colors follow the categorical color editor's value order instead of first-seen order
* Tags cell renderer: Fixed missing return in `getColor` that left first render of a new tag with an undefined color
* Tags cell renderer: Fixed empty cells painting a zero-width chip (empty tokens are dropped after the split)
* Pie chart sparkline: Filter null columns in hit-test so hovering with stale/missing column names no longer throws
* Forms cell renderer: Scoped per-cell scene via WeakMap keyed on grid (removes cross-grid contamination) and debounced tooltip shows (no more flicker)
* Vlaaivis manager: Migrated drop handler to the new `doDrop(args)` signature in `ui.makeDroppable`

## 1.8.1 (2026-03-17)

## 1.8.0 (2026-03-13)

### Features

* Cell Renderers:
  * [#3654](https://github.com/datagrok-ai/public/issues/3654): Introduced 'Confidence interval' cell renderer
  * [#3653](https://github.com/datagrok-ai/public/issues/3653): Introduced 'Stars' cell renderer
* Sparklines:
  * [#3524](https://github.com/datagrok-ai/public/issues/3524): Added axis scale options to radar plots (normalize by column or by filtered data)
  * Added Tags renderer to summary columns
  * Added additional column properties to the column grid
* GROK-19588: Smartform: Improved layout for boolean columns with tag-style rendering
* GROK-1255: Pinned columns feature removed from PowerGrid — column freezing is now natively available in the platform Grid
* Removed gridext library dependency
* Reduced bundle size by making MPO/Konva imports dynamic
* Updated WebGPU cache invalidation logic

### Bug Fixes

* GROK-19810: Smartform preview rendering issues
* GROK-19769: Summary columns no longer throw an error when applying a saved layout
* GROK-19203: Smartform incorrect structure display; select columns now show selected items first
* Fixed async issues

## 1.7.20 (2025-12-15)

* GROK-19378: Forms viewer: Non-molecule semantic type is incorrectly treated as Molecule

## 1.7.18 (2025-12-07)

* #3546: Forms viewer: support sorting by specific columns
* #3561: Forms: empty int value displays incorrectly
* Forms: Synchronize color, background color, horizontal alignment, and font with grid 

## 1.7.15 (2025-11-01)

* Raw PNG Renderer

## 1.7.10 (2025-10-21)

* GROK-19073: Forms Viewer: display incorrect row coloring when scrolling grid with pinned rows

## 1.7.9 (2025-09-23)

* GROK-18814: Forms Viewer: Add substructure highlighting support

## 1.7.8 (2025-09-23)

## 1.7.7 (2025-08-28)

## 1.7.6 (2025-08-15)

## 1.7.5 (2025-08-14)

* Summary columns: Added `onDetached` for viewers and some improvements on events with summary columns
* Smartforms: Show only first 10 columns by default

## 1.7.4 (2025-08-08)

* Made correct restoring of pinned columns

## 1.7.3 (2025-08-07)

* Fixed pinned columns issues

## 1.7.2 (2025-07-29)

* GROK-18597 Smart form: can't add categorical columns from the Context Panel
* GROK-18596 Smart Form: incorrect rendering on column resize

## 1.6.2 (2025-04-18)

* Removed dependency from datagrok=tools

## 1.5.5 (2025-03-07)

* GROK-17680: ImageUrl: Supported images with Datagrok paths, added docs

## 1.5.4 (2025-03-03)

### Features

* Made pinned columns apply the same column header style as the standard grid
* GROK-17292: Implemented normalization for sparklines (row/column/global) with backward compatibility
* GROK-17359: Enabled renderer to define context values for sparklines in the context panel
* GROK-17600: Added zeroScale to sparklines, allowing them to be based at zero or a minimum value
* Allowed cross-origin images in canvas
* Tags cell renderer:
  * Added support for boolean columns
  * Minor rendering improvements
* Vlaaivis renderer:
  * Ensured no borders or filled segments for cells smaller than 40x40
  * Render only a light border

### Bug Fixes

* Fixed pinned columns not applying grid cell styles
* GROK-14428: Fixed duplicated row numbers in pinned columns
* GROK-16985: Fixed text not visible when editing in pinned columns
* [#3229](https://github.com/datagrok-ai/public/issues/3229): Fixed incorrect order in pinned columns after reordering by another column
* GROK-17599:
  * Different normalizations applied to all sparklines
  * Proper rendering in the context panel.
  * Fixed number formatting
  * Added margins and column name in the context panel
  * Fixed cases where `currentRow = -1`
* Fixed NaN errors in sparklines
* Fixed cases where the column is null in sparklines settings
* GROK-17550: Fixed error when saving to a project in some cases
* Fixed alignment in summary column tooltips
* GROK-17303: Fixed column name and value misalignment
* GROK-17293: Fixed invisible text in SmartForm when the column text is colored

## 1.4.10 (2024-11-18)

* Grid scrolling and current row fixes for pinned columns

## 1.4.5 (2024-10-25)

* WebGPU colors and different marker types for ScatterPlot

## 1.4.3 (2024-10-11)

* Fix webGPU Sc for non 4-divisible rows

## 1.4.2 (2024-10-11)

* Add webGPU ScatterPlot support

## 1.3.1 (2024-07-24)

### Features

* Introduced segments in PieChart

### Bug Fixes

* Added light gray circle border and fixed rendering when width is smaller than expected in PieChart
* Fixed name null in createTooltip in sparklines

## 1.3.0 (2024-02-20)

### Features

* [#2673](https://github.com/datagrok-ai/public/issues/2673): Implemented MultiChoice cell renderer.
* [#2681](https://github.com/datagrok-ai/public/issues/2681): Implemented Tags cell renderer.

## 1.2.6 (2023-11-30)

### Bug Fixes

* Forms viewer: Fixed indicator margins.

## 1.2.5 (2023-11-29)

### Features

* Forms viewer:
  * Updated viewer layout.
  * Added styles for updated molecular input.
  * Click on input makes row current.
  * Made column label clickable.
  * Added tooltip on value.
  * Added close button for column labels.
  * Added indicators for current and mouse over row.
  * Added default bottom position for Forms viewer.

### Bug Fixes

* [#2509](https://github.com/datagrok-ai/public/issues/2509): Fixed pinned columns in multiple views for the same table cause performance issues in some cases
* [#2528](https://github.com/datagrok-ai/public/issues/2528): Fixed row headers are lost after pinning and un-pinning columns in some cases
* Forms viewer: Fixed setting input text color.

## 1.2.4 (2023-11-27)

### Features

* Forms viewer:
  * Handled color coding changing, columns removing, input values changing.
  * Made inputs read-only.
  * Set default limit for columns number.
  * Added reaction to Ctrl, Shift, and Ctrl+Shift-click.
  * Added help link.
  * Updated viewer layout.
  * Added Forms viewer icon.

### Bug Fixes

* Forms viewer:
  * Fixed styles.
  * Fixed removing several columns at once.
  * Fixed freezing when mouse enters form.
  * Fixed rendering when showCurrentRow is unset.
  * Fixed rendering in case showCurrentRow and showMouseOverRow are both switched off.
  * Fixed text color coding.
  * Fixed showSelectedRows and checkboxes height.

## 1.2.3 (2023-11-24)

### Features

* Added image to context panel on current row.

### Bug Fixes

* Fixed double-click popup window.

## 1.2.2 (2023-11-20)

### Features

* Added Forms viewer.

### Bug Fixes

* Fixed molecules rendering in smartforms.

## 1.2.1 (2023-11-07)

### Bug Fixes

* Fixed adding summary columns not taking columns into account.
* Added old summary column format support.
* Fixed support for bigint type.
* Fixed exception thrown onHit.

## 1.2.0 (2023-11-02)

### Features

* [#2208](https://github.com/datagrok-ai/public/issues/2208): Implemented SmartForms.
* Added image rendering on double clcik in ImageUrl.

### Bug Fixes

* Removed URL rendering in ImageUrl.
* Fixed sparklines visualizations and made them configurable.

## 1.1.33 (2023-08-04)

### Bug Fixes

* Fixed scroll on pinned columns.
* [#2117](https://github.com/datagrok-ai/public/issues/2117): Pinned columns are not displayed properly with some row source options for the table (MouseOverRow, FilteredSelected, Selected, SelectedOrCurrent).

## 1.1.32 (2023-08-02)

### Bug Fixes

* Added tests for pinned columns

## 1.1.31 (2023-08-01)

### Bug Fixes

* [#2117](https://github.com/datagrok-ai/public/issues/2117): Pinned columns are not displayed properly with some row source options for the table

## 1.1.30 (2023-08-01)

## 1.1.29 (2023-07-31)

### Bug Fixes

* Fixed mouse wheel handler for pinned columns

## 1.1.28 (2023-07-28)

### Bug Fixes

* Fixed undefined is not iterable problem

## 1.1.27 (2023-07-17)

### Features

* Added structure editing support for pinned columns.

### Bug Fixes

* [#1912](https://github.com/datagrok-ai/public/issues/1912): Can't edit values in pinned column.
* GROK-13348: Can't edit data via a single click for pinned boolean column.
