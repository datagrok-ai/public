# Datagrid: demo clips

Filmed with `pnpm exec grok-bdd guide features/demos/*.feature --out <dir>` from the package folder (`@guide @demo`:
1920×1080, the set-up and the uncaptioned checks off camera); `BDD_FILMS=1 pnpm exec grok-bdd run generated/demos`
runs them as tests. In this order:

| # | Feature | What it shows |
|---|---|---|
| 1 | 01-open-the-demo.feature | Browse > Apps > Demo > Cheminformatics > Compound cards; the selected rows as cards; a fresh result's dot and when it was published |
| 2 | 02-columns-dialog.feature | The Columns dialog: a column found by name and added, LogD dropped onto pIC50 to join them; the cards after OK |
| 3 | 03-cherry-pick-and-move.feature | Click and Cmd+click pick two cards, Move to top, "Custom order" on the status line and its ✕ |
| 4 | 04-select-mode.feature | Mode Select in the property grid: every filtered row a card, a grid sort reordering them, a click selecting a row |
| 5 | 05-order-by-ids.feature | Order by > By IDs: typed IDs first, an unknown ID listed under the box |
| 6 | 06-powerpoint.feature | Two picked cards exported to PowerPoint: Datagrid.pptx downloaded |
| 7 | 07-label-sort.feature | A label double-clicked: ascending, descending (">10000" first), back to the table's order |
| 8 | 08-drag-cards.feature | A card dragged after another; two picked cards dragged together to the front, still picked |
| 9 | 09-extract.feature | Two picked cards extracted: a new view of a table with every column, the rows in card order |
