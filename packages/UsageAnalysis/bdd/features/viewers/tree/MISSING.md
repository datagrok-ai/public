# Tree — what the features cannot say yet

## Won't do

- Initial Tree Depth and Font Size typed past their maximum: core#1200's clamp tests (`../MISSING.md`).
- A removed Size or Color column (public#4423, fixed), a renamed or removed hierarchy column, a layout naming a missing
  one, no rows, 500 categories: the rules every viewer shares (`../MISSING.md`) and Charts `Viewers: no rows`.
- The `(empty)` branch under Include Nulls: the sunburst claims its twin.
- The settings through a project saved with the ribbon and reopened from Dashboards, and the grid's row-header
  selection at the end of "On Click sets Row Source" (removed 2026-12-13): the settings through Clone View stay in
  `tree.feature`, every option through a layout is Charts `Viewers | Tree` (`testViewer`), the project walk is
  `radar.feature`'s, and the row-header selection is `grid/grid-editing.feature`'s.
