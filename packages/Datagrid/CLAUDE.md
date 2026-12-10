# CLAUDE.md

`Datagrid` (`@datagrok/datagrid`): a viewer that shows table rows as cards, built on u2. What users see and the
package settings: README.md.

## Where things are

| | |
|---|---|
| `src/package.ts` | the viewer function (`Datagrid`), the Columns editor (`editColumns`), the demo |
| `src/package-instance.ts` | `_package` and the package settings, re-exported by `package.ts` and `package-test.ts` |
| `src/model.ts` | the property names (`PROPS`), the package settings, `Settings` |
| `src/settings/` | properties to `Settings` (`settings.ts`), default columns (else automatic ones) and header, the `columns` JSON, the Columns dialog |
| `src/viewer/` | the `JsViewer` (`data-grid-viewer.ts`), its live state (`card-state.ts`), pure logic (`card-rows`, `picks`, `sorting`), the cards and their status line (`card-view`, `label-column`), the cards' items in the platform's viewer menu (`menu.ts`), Extract (`extract.ts`), Order by |
| `src/cards/` | values and colours, structures (through Chem), curve image URLs, freshness |
| `src/export/pptx.ts` | PowerPoint; pptxgenjs and jszip load on the first export |
| `tools/make-demo.py` | writes `files/demo/compounds.csv` (its docstring says how) |
| `bdd/` | Gherkin features, their bindings and the generated specs (committed) |

## Commands

```bash
pnpm run build                                   # grok build
pnpm run typecheck
grok publish <server>
grok test --host <server> --category "Viewer"    # a category is a prefix: "Settings" runs every Settings: one
pnpm exec grok-bdd compile                       # after a feature changed; from the package folder
DATAGROK_URL=<url> pnpm exec grok-bdd run        # every feature
```

A behaviour change comes with a package test. `grok check` runs u2's consumer check
(`public/libraries/u2/scripts/check-consumer.mjs`), which publishing needs clean.

## Platform traps

- The property grid labels a viewer property by its name (camel case split) and ignores `friendlyName`, hence
  `autoScrollToCurrentRow`.
- A package setting is read per viewer: `effectiveSettings` takes the viewer's own value of the same name, else the
  package's (`packageSettings()`); an empty viewer property means "the package's". The platform fires no event when
  package settings are saved, so an open viewer sees a change at its next `_readSettings`.
- A package viewer shows in the table view's toolbox (Viewers pane) only with `meta.toolbox: 'true'` on its function.
- `editor: '_Datagrid:editColumns'`: the property grid calls `Datagrid:editColumns` with two `dynamic` inputs, the
  viewer's look and the property. The viewer is found by that look (`viewerOf`, `columns-dialog.ts`), since a detached
  property grid is not `grok.shell.o`; the dialog writes once, `prop.set(source, json)`, and only a change (`''` for
  the table's defaults). A viewer has one Columns dialog: its "..." again calls `show()` on the open one.
- Two 404s for a help page while the package loads come from the platform's stand-in viewer, before any package code
  runs; `helpUrl` (the README) applies once the viewer is made. Only core can change that.
- While a column is being renamed, `df.columns.toList()` holds a null in its place: list columns with `columnsOf(df)`.
- `onRowsAdded` / `onRowsRemoved` say neither where nor which rows. Picks and a custom order hold row indexes, so
  `card-state.ts` finds them again by key (`remapRows`) when the row count changes.
- What the viewer builds for its table is owned by `attachment` (`_attached`, a `Scope.root` made in
  `onTableAttached`, disposed in `detach`), not by the viewer's own scope: the platform detaches a viewer before
  attaching it to another table (`viewer.dataFrame = ...`), and `JsViewer.detach` ends the viewer's scope for good.
  Build, subscribe, run tasks and give dialogs their `owner` through `attachment`, never `this.build` or a bare
  `.subscribe()`. Closing must leave nothing live (Viewer › "closing the viewer leaves no live scope...").
- The platform keeps every JS viewer made by its function after it closed (its widget registry, `Widget.widgets`).
  `detach` therefore lets go of everything the viewer holds for its table (cards, settings, DOM, menu, dialogs, an
  export in flight, render listeners): Viewer: lifecycle › "closed, the viewer keeps nothing of its table...".
- The platform's dock saves every scrolled element of the shown panels before a dock change (a viewer closing is
  one) and never forgets a closed panel's (`DockManager._savedScrolls`, core `dock_spawn`). The cards' grid scrolled
  is one: `_release` takes it out of the cards' DOM, empties it and drops its control link
  (`Symbol.for('u2.control')`, `Control.forElement`'s key), or it would keep the cards and the table. Viewer:
  lifecycle › "closed while its cards are scrolled...".
- `tv.addViewer('Datagrid')` first returns a stand-in while the package loads; the `DataGridViewer` is
  `DG.toJs(handle.dart)` once made (`viewerOf`, `src/tests/viewer-utils.ts`).
- The right-click menu is the platform's viewer menu (`PopupMenuMixin`): the cards' items go in through
  `onContextMenu`, and it renders a task later (`openMenu` in the tests waits). The platform's Escape (a window
  shortcut) clears the selection, which in Cherry pick is every card: `_addCardItems` stops the Escape that closes
  the menu, and u2's drag swallows one pressed again just after a drag. `user.pick` takes a `select` the menu embeds
  (Properties...): the tests pick with `pick` (`viewer-utils.ts`).
- The structures align on the scaffold column the structure column names, under Chem's tags `%scaffold-col` (its
  Rendering panel) or `scaffold-col` (`SCAFFOLD_COLUMN_TAGS`); a change of either reads the settings again.
- Automation waits on `isRenderPending` / `onRendered` and reads the `cards` status provider: new async drawing goes
  through `track` in `card-view.ts`, or they report the cards done too early.
- `@datagrok-libraries/test` adds a category `Demo` that runs every `demoPath` function: no package test category
  may be named `Demo` (hence `Demo data`).
- The function generator of `grok build` reads a `//` comment shaped `word: text` as an annotation ("Unknown header
  tag"): no colon after the first word of a `//` comment in `src/`.
