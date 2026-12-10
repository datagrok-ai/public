# Datagrid

A viewer that shows the rows of a table as cards: the structure, the ID under it and the columns you choose, to
review compounds side by side, pick some, put them in an order and export them to PowerPoint.

**Browse > Apps > Demo > Cheminformatics > Compound cards** opens 360 compounds with a configured viewer. The
structures come from Datagrok's public SPGI demo set; every other value is invented.

## The cards

Add the viewer from the Viewers pane of the table view's toolbox or from the viewer gallery (**Datagrid**), or in
code: `grok.shell.tv.addViewer('Datagrid')`. With nothing configured it shows the table's default columns (see
Settings), or, for a table that has none, five columns of its own.

- **Cherry pick** mode (the default): the cards are the selected rows that pass the filter, in table order; a click
  picks cards in this viewer only. **Select** mode: the cards are the rows that pass the filter, in the order of the
  view's grid (a grid sort reorders them); a click selects rows in the table.
- A card shows the structure, the ID (hover it to copy) and one value per line, in the column's format and colour
  coding; a joined line reads `A / B`. A structure column that names a scaffold column (Chem's **Rendering** >
  **Scaffold column**, the column tag `%scaffold-col`) aligns each structure on its row's scaffold, as the grid does.
  Hovering a value shows its full text, a molecule's drawing or a curve's image; a dot marks a value dated in the last
  7 days, and its tooltip names the date column and when ("IC50 Date: 3 hours ago"; see the settings below).
- A status line above the cards counts them and names their order while there is one; a message shown instead of
  the cards takes the whole viewer.
- Up to 100,000 cards, the grid drawing only those near the scroll position; past that a message asks for fewer rows.
  A narrow viewer of tall cards may hold fewer: when the rows of cards would be taller than the browser can scroll,
  a message asks to widen the viewer or show fewer rows.

## Interactions

- **Click** picks only that card (on the only picked card: clears) and makes its row the current one, as a click in
  the grid does; **Cmd/Ctrl+click** adds or removes one; **Shift+click** picks the run from the last clicked card. A
  pick lasts while its row is in the table: a card filtered out or deselected comes back picked.
- **Drag a card** to another place: a line marks where it lands, the caption below the pointer names the card. A
  picked card (Select: a selected one) takes every picked card along, in their order; Escape cancels (and an Escape
  pressed again just after does nothing more); near the top or bottom edge the cards scroll. The cards are then in a
  custom order, as after a move.
- **Double-click a label** sorts the cards by that line: ascending, descending, then back. Numbers sort by value, `<`
  before `=` before `>` at one value; text comes after numbers and empty values last either way.
- **Right-click** opens the platform's viewer menu with the cards' items first: the moves, Order by and Reset order,
  PowerPoint and Extract, and in Cherry pick **Deselect picked rows**, which deselects them in the table. The
  platform's items follow (Pick Up / Apply copies the settings between viewers, Properties... opens them). An item that
  is off says why on hover. Escape closes the menu and does nothing else. On a Mac, Ctrl+click toggles a card instead.
- **Export to PowerPoint** saves `Datagrid.pptx`: as many cards per slide as fit at the viewer's widths, each
  structure with its molblock as the alt text, linked to a page of the compound when a structure link is set. Past
  1000 cards it asks first.
- **Extract to new table** opens the picked cards (Select: the selected ones), or all the cards, as a new table: every
  column of the viewer's table with its format and colour coding, the rows in card order. It is named after the
  table: `SPGI (picked)`, `SPGI (selected)`, `SPGI (cards)`.
- **Order by...** sorts by any column, or (**By IDs**) puts the cards of the typed IDs first, in the typed order (any
  case; spaces, commas, semicolons or new lines between them), naming the IDs no card has.
- A custom or sorted order shows on the status line above the cards, whose ✕ resets it; the cards stay where they
  are when an order starts or ends. Picks and the order last the session; layouts don't keep them.

## Settings

In the property grid (the viewer's gear), under Data, Layout, Format and Export:

| Property | In code | Default |
|---|---|---|
| Structure | `structureColumnName` | `Structure` if it is a molecule column, else the first molecule column |
| Header | `headerColumnName` | a column named `ID` (any case), else the first column that is neither a molecule nor `~`-hidden |
| Columns | `columns` | empty: the table's default columns (Default Columns), else five automatic ones (below) |
| Mode | `mode` | `Cherry pick`, or `Select` |
| Auto Scroll To Current Row | `autoScrollToCurrentRow` | off |
| Label Column Width, Card Width | `labelColumnWidth`, `cardWidth` | 260 and 160 px (40 to 500) |
| Header Font, Label Font, Value Font | `headerFont`, `labelFont`, `valueFont` | `bold 12px Roboto` (at least 6 px, any unit) |
| Export In Black And White | `exportInBlackAndWhite` | off |
| Structure Link | `structureLink` | empty: the package's Structure link |

`columns` holds the lines as JSON:
`[{"columns": ["pIC50"]}, {"columns": ["Species", "Route"], "label": "PK", "export": false}]`. Several columns make
one joined line; `label` replaces the default one (`Species / Route`); `export: false` leaves the line out of
PowerPoint. Columns the table lacks are skipped; a renamed column is followed. The Columns row's **...** button opens
the Columns dialog: **Find and add columns** adds a line, a line dropped onto another joins them and ⋮ splits it
again; **Use the table's defaults** brings the default columns back, and OK then empties `columns`.

A table that Default Columns lists nothing for gets up to five columns automatically, shown in table order:
measurements first (qualified numbers such as `<0.1`, then decimals), then integers, and text only when the numbers
run out. Left out: IDs (a column named `id`, or ending in ` id`, `_id` or `ID`, or integers all different), 0/1
flags (booleans, integers of at most two values), dates, empty columns, molecules, the Header column and columns
hidden by `~`. SPGI shows its five assay results; cars its wheel base, length, width, height and curb weight. A table
listed with an empty list (`{"SPGI": []}`) shows only the structure and the ID. Like the default columns, the automatic ones follow the table: they change when its columns
or the Header do, until the Columns dialog's OK stores a choice.

A width under 40 px is taken as 40 (the label column still gives way, down to 80 px, in a viewer too narrow for it
and a card); one over 500 as 500.

### Package settings

Conventions of your data are package settings, set once where the platform lists its plugins (the package's
settings). Each is also a viewer property of the same name: a viewer's own value wins, an empty one means the
package's. Only Structure link shows in the property grid, as a link target can differ per table; the others are set
per viewer from code or a saved layout (`viewer.props.freshnessTag = 'measured-on'`).

| Setting | What it does | Empty |
|---|---|---|
| Default columns (`defaultColumns`) | JSON: a table name to the columns its cards show while a viewer's Columns is empty, e.g. `{"Compounds": ["IC50", "LogD"]}`. Names in any case, each column once, those the table lacks skipped. The table's default columns follow the names, so a renamed listed column leaves them | the automatic columns |
| Column group tag (`columnGroupTag`) | A column tag whose values group the columns in the Columns and Order by pickers; a column without a value is under "Other" | one flat list |
| Freshness tag (`freshnessTag`) | A column tag a value column shares with the datetime column of its values (the same tag value on both): a value dated in the last 7 days gets a dot that says when | no dots |
| Curve semantic type (`curveSemType`) | The semantic type of the columns holding curve ids | no curve columns |
| Curve image URL (`curveImageUrl`) | The URL of a curve id's image, `{id}` standing for the value: the image shows in the value's tooltip | no images |
| Structure link (`structureLink`) | The link of each structure picture in PowerPoint, `{id}` standing for the card's ID, e.g. `https://reports.example.com/compound/{id}` | no links |

A viewer reads the package settings when it opens and whenever it reads its own settings again (a property, a
column, the table's name or a tag changing). The platform announces no change of package settings, so one saved
while a viewer is open reaches the viewers opened afterwards, and an open one at its next such change; reopening the
view or the layout applies it everywhere.

The demo sets its own: its columns carry a `group` tag and its IC50 values and dates a `measurement` tag, and its
viewer names them; its Structure column names `Primary Scaffold` as its scaffold column.

## Requirements

- Datagrok 1.28.0 or later (its u2 engine: `DG.U2.version` 1.2.0 or later). On an older platform the package does not
  load, and a balloon says so.
- Chem: it draws the structures, aligned on their scaffold column, and their PowerPoint pictures. Without it the
  cards show no structures, and a warning says so.
- For the demo: the Demo app (the Tutorials package).

## Development

```bash
pnpm run build                            # grok build
grok publish <server>
grok test --host <server>                 # the package tests; they need System:DemoFiles/chem/SPGI.csv
pnpm exec grok-bdd run                    # the bdd features (bdd/), against DATAGROK_URL
python3 tools/make-demo.py --spgi <SPGI.csv>   # files/demo/compounds.csv
```
