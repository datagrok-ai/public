# Plates changelog

## v.next

* core#3138: Autostart: Fixed the failure at each login of a non-admin user before the plts schema is set up
* Plates: The plate cell renderer builds its heat map on the first plate it draws instead of at startup, when it is registered
* Plates: Added `plateWidget(table, rows, cols)`, which draws a plate from a table of wells, for packages that read plates of their own
* Plates: Fixed a plate read from a table or a reader with a well in row I or column 13 getting the 96-well size; `fromTableByRow` also takes an explicit size
* Search: Fixed a numeric range criterion (`10-20`) searching for its first number only, and an emptied numeric input of Search Plates or Search Wells showing as invalid
* [core#1146](https://github.com/datagrok-ai/core/issues/1146): Search Plates: no second, identical search 1.5 s after opening, which could replace the results of a search started meanwhile
* GROK-21054: Fixed the Plates app crashing when opened before demo plates are created
* GROK-17637: DRC: Follow the statistics library's `new-fit-API` module rename to `fit-engine`
* Plates: Fixed a crash loading the package's test suite in DevTools Test Manager.
* GROK-20854: Plates: Fixed the context panel intermittently showing the previous row's plate when clicking plate cells
* GROK-20853: Plates: Fixed unhandled grid errors while the app loads
* core#3506: Templates: Fixed no way to add plate properties to a new template, whose list starts empty
* core#3506: Templates: Added editing of the choices of a new or renamed string property, and fixed a renamed copy losing its choices
