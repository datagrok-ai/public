# Datagrid changelog

## 1.0.0 (2026-12-09)

* Added the Datagrid viewer: a table's rows as cards (structure, ID and the chosen columns), virtualized, laid out by the viewer's width, up to 100,000 cards
* Added Cherry pick and Select modes with click, Cmd/Ctrl and Shift gestures; a pick lasts while its row is in the table, and a plain click makes the row current
* Added the card order: moves, drag and drop of a card or every picked card, Order by a column or typed IDs, label sort, and a status line with the card count and the order
* Added auto scroll to the current row
* Added the card content: structures aligned to the scaffold column their column names (Chem's Rendering > Scaffold column), values in the column's format and colour coding, molecule and curve-image tooltips, freshness dots naming their date column, copyable IDs
* Added the Columns dialog: columns found by name or group, lines reordered, joined by a drop, split, renamed and left out of PowerPoint, the table's default columns brought back
* Added the settings as viewer properties, and package settings for default columns, the column group tag, the freshness tag, curve images and PowerPoint structure links, each overridable per viewer
* Added five automatic columns for a table without default columns, the table view's toolbox entry, and card and label column widths from 40 to 500 px
* Added the cards' items to the platform's viewer menu: PowerPoint export of all or the picked cards (asking first past 1000), Extract to new table, Deselect picked rows
* Added the Compound cards demo: 360 compounds with invented data (Browse > Apps > Demo > Cheminformatics > Compound cards)
