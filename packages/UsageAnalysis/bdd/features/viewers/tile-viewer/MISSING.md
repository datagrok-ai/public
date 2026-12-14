# Tile viewer — what the features cannot say yet

Written during the viewer-gaps round of 23 Oct 2026, against
`files/TestTrack/Viewers/TileViewer/tile-viewer-ui.md` and the viewer's "Automation surface"
(`core/client/d4/lib/src/viewers/tile_viewer/CLAUDE.md`). New this round:
`tile-viewer-designed-rebind.feature` (a card designed on spgi-100, then Table → demog-1000).

## Still open

- GROK-20912 — closing a viewer docked beside the tile viewer resets a scrolled lane to the top. Claim once fixed, in
  `tile-viewer-persistence.feature` "A scrolled lane keeps its first tile…", after `user clicks on close icon of histogram
  viewer`: `And the "first tile of lane Black" reading of tile viewer should be as remembered`. (It was a feature of its own,
  `tile-viewer-lane-scroll.feature`, a `@known-failure` file, removed 2026-12-13; its dock half is that scenario's.)
- On a view restored from a project, docking a viewer beside the tile viewer resets a scrolled lane to the top (noted in
  `tile-viewer-persistence.feature` until 2026-12-13): to be filed; the claim is the same "as remembered" after the dock.
- Colour coding on tiles: a card field takes its column's colour as the input's background; needs a `background of
  <COL> of row <r>` reading, as the forms viewer's `background of <COL> of <label>`.
- core#1151 — a value the card cuts off shows no tooltip (public#1593, the value half; the caption half is claimed in
  `tile-viewer-mirroring.feature`).
- A card dragged between lanes while a tile viewer is open in another view logs `NullError: method not found: 'cZ' on
  null` (2026-11-03): to be filed.

## Won't do

- Lanes picked in the Context Panel: the property grid's column picker is generic, claimed on the scatter plot
  (`sunburst.feature`) and the trellis plot (`trellis-plot-viewer-filter-and-menus.feature`).
- The lane of an empty value titled "(no value)" (core#1217): xamgle `d4 | Viewers | Fixed issues | Tile viewer titles the
  lane of an empty value`.
- Escape in the form designer: a view, not a dialog; Escape changing nothing is no claim.
- A removed or renamed lanes column, Row Source Selected with nothing selected, a one-row table: the rules every viewer
  shares (`../MISSING.md`).
- The configuration through a project saved and reopened through the API (removed 2026-12-13): the project stores the
  same view layout (ApiTests `Shell: ViewLayout`, `Dapi: projects: viewers`); `tile-viewer-persistence.feature` claims it through
  the layout.
