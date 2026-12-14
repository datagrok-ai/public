# Grid — what the features cannot say yet

## Resolved

- **core#1195, core#1194 (Allow Row Selection)**: fixed in this round; a blank group name ungroups
  (`grid-column-groups.feature`), Shift+Enter selects nothing while Allow Row Selection is off (`grid-rows.feature`).
- **core#1137 (Pin / Unpin Column), core#1191**: fixed in this round; Dart tests "d4 | Viewers | Grid | Pin and Unpin
  Column work with Frozen Columns above the column count" and "… | Rows pinned past the cap leave no values for a layout".

## Still open

- **Header histogram and stats rows** (`grid-ui.md` "Column Stats"): need `header histogram <col>` areas and
  `text of <stat> of <col>` readings from the grid (`grid_special_rows.dart`).
- **Form designer field positions** (`grid-ui.md` "Summary Columns — Form Designer"): the field boxes need names and
  positions in the designer's status.
- **The column popup's categorical filter** (`grid-ui.md` "Column Hamburger Menu Inline Filter"): needs
  `category <label>` areas like the panel's card.
- **public#989, public#996**: a cut-off cell's tooltip is empty again (core#441); claim in `grid-viewer.feature`.
- **core#369**: nested linked-table sub-columns need `cell <r> of <table>/<col>` hit areas.
- **core#1198**: Format > Custom... takes a malformed pattern (0.0.0) and the cells fall back silently; claim when fixed:
  `Custom input in Format AGE dialog should be invalid` in `grid-appearance.feature`'s custom-format scenario.
- **core#1196**: a pinned row deleted and brought back by Control+Z is no longer pinned; claim when fixed in
  `grid-pinning.feature`: Pin Row, Shift+Delete, Control+Z, then `pinned rows` 1.
- **core#1197**: Default HTML Form's column dialog takes OK with no column ticked; claim when fixed:
  `OK button in "Select columns..." dialog should be disabled`.
- **core#1137 (typed values)**: Frozen Columns declares no minimum, so -1 typed in the panel is kept; claim in the Dart
  test "d4 | Viewers | Fixed issues | A property keeps a value inside its declared bounds" once `min: 0` is declared.
- **core#1193**: Shift+Delete removes the rows of a grid with Allow Edit off — awaiting a product decision.
- **core#1194 (the filter)**: Shift+Enter also selects the matching rows the filter hides — awaiting a product decision.
- **GROK-19288** (still failing on 13 Dec 2026; in the BDD round the `@known-failure` scenario of `grid-columns.feature`
  lost its context-panel claim and kept the popup's own path as "A coloring picked in the column popup's Colors pane
  colours the column"): with the Context Panel on AGE and its Colors pane open, Linear picked in the column popup's
  Colors pane colors the column, but the panel's Type still reads Off, and a click on the AGE header does not refresh it
  (the panel drops a change to the object already current; the Colors pane does not listen to the coloring). Claim when
  fixed, in that scenario: header AGE clicked and the Colors pane expanded first (Type "Off"), then after the pick and a
  click on the AGE header → `Type input in context panel should have value "Linear"`.

## Won't do

- **Header height dragged to 0, a row resizer dragged past 500 px**: no source says what the drag may reach.
- **Edge cases of the 2026-10-26 round dropped in review**: Row Height clamped to 1..500 (Dart "A property keeps a
  value inside its declared bounds"); empty values last in a sort (ddt `sorted_order_keys_test.dart`); the sort, a
  pinned row and a column group following a renamed column (Dart "d4 | Viewers | Grid | Sort and pinned rows follow a
  column rename"; a group is the column's own tag); an html summary column after its source column is removed
  (PowerGrid `summary-columns.feature`, GROK-19942); a value refused in the last row (no source says what it should do).
- **core#417, the Sort dialog after a rename**: Dart "d4 | Inputs | Column input | Renamed column"; no user can rename a
  column while the dialog is open.
- **public#3787, the column-menu and settings icons overlapping**: cosmetic.
- **public#2691, an image renderer in a pinned column**: a renderer's drawing, for Curves' package tests.
- **public#1812 part 2, no source row selected**: not reachable, the selection-to-filter link stops filtering.
- **Design a Form... closed by its tab's cross, Editable by as a user picker, a layout over a table missing its sort,
  pinned or frozen columns, a multi-line external paste**: not planned.
- **Edit Helm... on a right-clicked cell of a scrolled grid** (BDD round 13 Dec 2026): the scroll is
  `grid-context-menu.feature`'s first scenario on demog-1000, Edit Helm... on a cell other than the current one Helm's
  `editor/open.feature` (GROK-20962); Copy as SMILES is claimed without the 200-notch scroll.
- **Linear and Categorical from the header menu in `grid-appearance.feature`** (BDD round 13 Dec 2026): the same picks
  and cell-colour claims are the colour coding editor features' first scenarios (`color-coding-editor-linear`,
  `color-coding-editor-conditional-and-categorical`); AGE is still made Linear at the start of the grid-wide Color
  Coding scenario, which now also claims All on the boolean CONTROL (was `color-coding-text-extract-and-grid-all`).
