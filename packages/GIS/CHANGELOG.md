# GIS changelog

## v.next

<<<<<<< HEAD
* core#3227: Map: Heatmap layers are now disposed when a layer is deleted or the map is closed, which stops their WebGL buffer worker
=======
* core#3226: Map: Fixed `At least 4 arguments were expected, got 2 instead` when the color column has categorical color coding without categories or conditional color coding (markers now get the fallback color)
>>>>>>> 31bda89155 (Map: fall back to one color with no color coding pairs (core#3226))

## 1.4.1 (2026-12-23)

* core#2407: Detectors: The address detector no longer reads all the categories of every string column: it checks the column name first, then 50 evenly spaced values
* core#2574: Map: Fixed `Cannot read properties of undefined (reading 'ol_uid')` on filtering when the loaded markers no longer match the table (rows added, no latitude/longitude columns)

## 1.4.0 (2026-11-27)

* core#1765: Detectors: Declared the column types the semantic type detectors check, so the platform no longer calls them for other columns

## 1.3.3 (2026-10-13)

* GROK-18101: Map: Fixed `Cannot read properties of undefined (reading 'length')` on row selection when the table has no latitude/longitude columns
* Map: Fixed `isRenderPending` never clearing under Render Type = heatmap - the hidden WebGL marker layer keeps `renderer.ready === false` and OpenLayers never renders it again, so every settle waited out its cap
* Map: Added the automation surface — `getWidgetStatus` reports `view`, `layers panel`, `layer "<name>"`, `layer "<name>" visibility`, `zoom in` / `zoom out` and `point <row>` hit areas plus `layers`, `visible layers`, `layer "<name>" visible`, `zoom`, `centre`, `markers`, `rows shown` and `render type`; added `isRenderPending` / `onRendered`, settled on the marker layer rather than on base-map tiles
* KML/KMZ: Fixed `SyntaxError: Unexpected end of JSON input` in `GisAreaGridCellRenderer` when the gisObject cell is empty (style-only KML rows or unsupported geometries)

## 1.3.2 (2026-05-19)

* Fixed crash on closing Map viewer caused by pointer events firing after disposal
* Layers panel: Fixed page freeze when toggling layer visibility (e.g. Markers GL) — caused by exponential re-subscription of `onCurrentCellChanged` on every layers list refresh

## 1.3.1 (2025-03-30)

* Fixed build issues

## 1.2.1 (2024-03-20)

* Remove JSON handling leaving only geo/topo json. 

## 1.1.5 (2024-03-01)

### Bug Fixes

* Fixed 'Cannot read properties of null (reading 'hasOwnProperty')' error when closing a viewer.

## 1.1.4 (2023-07-24)

### Bug Fixes

* Fixed the test dataset location in the package.

## 1.1.3 (2023-06-13)

### Breaking change

* Removed zipcode detector since it's not used.
