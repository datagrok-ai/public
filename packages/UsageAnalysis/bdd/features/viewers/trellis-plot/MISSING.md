# Trellis plot — what is still missing

The gap round of 2026-10-07 over TestTrack `Viewers/TrellisPlot/` (six md cases, their specs and
`trellis-plot-ui.md`) against the nine features already in this folder. Its features are the seven
added that day: `use-in-trellis`, `viewer-filter-and-menus`, `selectors-and-full-screen`,
`curves-table`, `click-gaps`, `scales-and-paging`, `pick-up-color-and-scroll`. Triaged with the lead on
2026-10-11: what is not planned is under "Won't do", with the reason.

On 2026-12-12, after the canvas rewrite of the trellis chrome, the 21 features were consolidated into eight
journeys: `grid-and-inner-viewers`, `labels`, `paging-and-keyboard`, `clicks-and-filters`, `axes-and-zoom`,
`cells-full-screen-legend`, `layout-and-chrome`, `persistence-and-export`. The claims they leave out are below.

## Still open

- Show Empty Bars off gives every inner bar chart its own categories (public#3616): the trellis reports a cell's picture,
  not its bars; needs a per-cell `bars of <cell>` reading from the inner bar chart's status.
- Global Scale's shared range moves after a re-sync (found 2026-12-12): with Global Scale on, an all-rows filter card, a
  category scroll there and back, or a double-click on the shared X slider leaves the cells on another scale than the
  first render and Reset View give, and a zoom shifts (its max handle 28 px). `axes-and-zoom` keeps "a zoom survives a
  filter" as its `@known-failure` last scenario; once fixed, also claim that the double-click and the scroll there and
  back give the remembered picture back (they now only "differ from before"), and that Global Scale is independent of
  scroll history.
- Global Scale with Show X / Y Axes = Never changes no cell (suspected; may be by design): claim "every flip redraws
  every cell" with the axes hidden once decided.

### Missing steps and readings (consolidation of 2026-12-12)

- The trailing (+) split selector adds a column: `user picks {string} in the column selector at the "add x column"
  area` reads back the selector now under that area, which after a successful add is the new empty (+), so it fails
  by construction; needs the step to read the axis's columns (or the selector before the last) after a (+) pick.
- `File > Save > CSV and PNG as ZIP` (the zip carries `<table>_trellis_plot.png`): the shell's top menu shows no File
  group in simple or full mode on this stand (Edit | View | Select | Data | ML); needs the place the command lives now.

- The columns a split selector offers (only categorical columns under 10,000 categories): needs a step listing what the
  column selector at an area offers, e.g. `the column selector at the {string} area of {widget} should offer {string}`.
- A split column's own category order ordering the labels and cells: no step sets a column's category order, e.g.
  `user orders the categories of {string} column as {string}`; the inner viewer's order is claimed in `grid-and-inner-viewers`.
- An inner column removed from the table is re-picked: needs `{string} inner property of {widget} should not be {string}`
  (the scenario claims the other inner column kept and the cells drawn instead).
- A newline inside a category drawn as a space: no data step writes `\n` into a cell.
- No two labels overlap and every line fits its box: needs a `labels overlapping` / `labels overflowing` count in the
  trellis status (the lane probe `measure.cjs` computes it from `label layout`).
- The label tooltip opens at the pointer: needs a geometry step `tooltip should be within {int} px of the pointer`.
- The hover outline goes when the pointer leaves the labels, also straight out of the viewer (TB-37): needs a
  `hovered label` reading.
- A molecule label's tooltip draws the molecule: no area names a molecule label; needs `x label <n>` by position, as
  `cell <c>,<r>` names cells.
- The `(no value)` label selects exactly the rows with an empty value: needs `only rows where {string} is empty should
  be selected`.
- The pointer cursor over labels and enabled glyphs: needs a cursor read over a canvas region.
- The grid lines close the grid's right and bottom edge: needs a pixel read along an area's edge.
- The category scroll arrows step one category: needs `x scroll arrow` / `y scroll arrow` areas.
- Dragging an end of the category scroll handle narrows the window: needs `x scroll min handle` / `x scroll max handle`
  areas, as the inner range sliders report.
- A horizontal wheel pages X (TB-21): the wheel step takes `up` and `down` only.
- Three quick arrow presses move three cells, a held key walks (TB-20): needs a key step that does not settle between
  presses, and a held key.
- More than 100M combinations are refused ("Too many categories to combine"): needs a generated table with four
  100-category columns.
- On macOS Control+click opens the menu and toggles nothing: the harness maps Control to ControlOrMeta; needs a key name
  for the real Control key.
- The status bar "Filtered: N" › Reset Filter drops the trellis filter: the status bar counter is not a registered element.
- Under None a hovered marker in a cell is the table's mouse-over row with the row tooltip, and a clicked one becomes the
  current row: needs "the marker of row {int} in the {string} area" gestures. The same is needed to claim a cell's own
  tooltip under None and none under Select.
- Sync Mouse Over Row and cells starting at the table's current row: needs `cell current row <cell>` / `cell mouse-over
  row <cell>` readings from the inner viewers.
- Hovering a legend item highlights its rows: needs a legend hover reading.
- The legend's own right-click menu (Visibility, Position): needs a legend-background area in the trellis status.
- Axis strip tick texts and picture sizes (TB-25, TB-32) and strip tooltips: needs a reading of the strip's tick texts
  and pictures.
- Controls Font enlarges only the selector strips: the trellis look has no Controls Font default to put back.
- The exported pictures: the PNG's and the clipboard image's pixel size, a region compare with the screen, and the
  pictures inside PPTX and XLSX: needs image-size and image-compare steps over a download and the clipboard.

### Defects out of this round (claim once fixed)

- TB-23: Summary inside a one-column trellis draws its bars — `X Column Names` RACE, no Y, Summary: `cells drawn` 4,
  `blank cells` 0.
- TB-31: an X range-slider handle dragged past the other stops at the minimum range — `blank cells` stays 0.
- TB-26: a narrow trellis's vertical bars keep their category axis.
- TB-34: Control+Z right after an inner type change does not remove the trellis.
- Fixed on the stand on 2026-12-12 (about 22:00) but not claimed for want of a step: TB-28 (the pie re-picks a category
  the splits took: needs `{string} inner property of {widget} should not be {string}`), TB-29 (the box plot strip shows
  Category 1: needs an inner-strip property reading), TB-24 (the Stack axis on every row) and TB-25 / TB-32 (tick
  labels and molecule pictures on the strips: need a reading of the strip's ticks and pictures).

## Won't do

- **The (+) column picker's hover preview, Escape and blank entry** (GROK-19673, `trellis-plot-split-and-pick-inner.md`
  section 1 steps 5-7): needs a picker-opened signal on the (+) and a hover step inside an open column picker — a
  core signal and a library step for one case; the split itself is claimed through the selectors.
- **Pick Up / Apply step 8** (a range slider moved on the second trellis leaving the first alone): needs the area
  steps to resolve hover-revealed sliders of a second trellis; the copy itself is claimed.
- **The Row Source ladder through the property list** (`trellis-plot-click-to-filter.md` section 2 step 5,
  GROK-13205): `trellis-plot-clicks-and-filters` walks all eight rungs through the API and sets Row Source and On Click
  in the panel for the correction between them.
- **A (+) click at the end of its range**: a "nothing happened" claim has no signal to wait for;
  `trellis-plot-paging-and-keyboard` claims the `x plus disabled` reading instead.
- **A floating viewer after a layout is applied, undocking, browser zoom** (`trellis-plot-ui.md`): no step undocks
  a viewer into a floating window or zooms the page, for one checklist line.
- **The ribbon Save and the Layout menu** (`trellis-plot.md` "Layout and Project save/restore"): the persistence
  features save through the API, and what a layout stores is an API test's claim; applying a saved layout from the
  Layout menu is the layouts features' subject.
- **Pie chart "Marker Color"** (`trellis-plot-ui.md` "Inner viewer color coding"): the pie chart has no such
  property; its slices are coloured by its Category, which `grid-and-inner-viewers` sets.
- **Multi Curve steps 5-7** (curve X/Y, paging, zoom slider inside the cells): the case itself leaves them manual
  for want of a recon of the curve viewer's controls.
- **core#1057's edge cases** (a label click under a filter, the arrow keys after a table switch, Tiles Per Row 0, an
  inner viewer type in another case, the leaks): xamgle `d4 | Viewers | Trellis plot | …` and `d4 | Viewers | Table swap |
  Trellis plot…`; Tiles Per Row past its bounds: core#1200's clamp tests (`../MISSING.md`).
- **The removed SVG labels and icons** (`x-axis-icons`, label `text` elements, the four `… icon` elements and their
  `aria-disabled`): the chrome is painted on canvas since 2026-12-12; the `x plus disabled` … readings, the `x label
  <cat>` / `title <cat>` areas and the `label layout` reading claim the same.

## Traps found

- A cell already current is not clicked again by a scenario that expects a selection: pick another cell.
- Pick Up / Apply, inner color, scroll: `x label <category>` / `y label <category>` areas are the way to
  tell which categories a scroll brought into the window.
- A journey scenario that needs a trellis of its own closes the journey's trellis and adds it back as the Background
  made it; one that removes a column works on a calculated copy, so the table ends as it started.
- A journey scenario that fails stops before its restore, and every later scenario fails on the state it left: each
  scenario sets in its first table every property it relies on (Pack Categories, Global Scale, the axes).
- On Click = Filter moves Row Source to All, and On Click back to None leaves it there: restore both, or the next
  scenario's trellis ignores the table's filter (a RACE filter card then repacked nothing).
- A reading's `should contain` is list membership after a comma split; a message is claimed with `should include
  the text`. `only rows where X is Y should be selected` means exactly those rows, not a subset of them.
- The scroll strip shows on an axis of six categories or more even while all are in view (`minScrolledCategories`,
  since 2026-12-12); the `x scroll handle share` reading, not the strip's presence, tells whether some are hidden.
- The category scroll slider's svg box is 17 px tall in a 15 px strip: compare label strips with `x scroll handle`.
