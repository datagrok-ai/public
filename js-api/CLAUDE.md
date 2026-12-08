# CLAUDE.md

## Overview

This is `datagrok-api`, the JavaScript/TypeScript API for the Datagrok platform - a data analytics and visualization 
platform. The API provides TypeScript bindings that communicate with a Dart backend via an interop layer.

## Build Commands

```bash
pnpm install            # once, at the root of public/ (js-api is part of the pnpm workspace)
pnpm run build          # grok tsc (TypeScript 7, emits dist/ with declarations) && grok build --skip-check && smoke test
pnpm run build-docker   # browser bundle only (grok build --skip-check --only=browser)
pnpm run build-node     # Node bundle only
pnpm run typecheck      # tsc --noEmit
pnpm run lint           # ESLint over the TypeScript sources
pnpm test               # Node unit tests over the built bundle
pnpm run check-links    # every ApiSamples link in the JSDoc must resolve
pnpm run inventory      # surface inventory ratchet (see CI/CD below)
pnpm run api-report     # the committed API report matches the build (see CI/CD below)
pnpm run api-report-update  # rewrite the API report after an API change
```

## Architecture

### Entry Points (Three Main Namespaces)

The API is organized into three main namespaces that packages import:

- **`grok`** (`grok.ts`) - High-level APIs: shell access, functions, events, data operations, server API, user settings, AI
- **`ui`** (`ui.ts`) - UI components: elements, dialogs, inputs, menus, accordions, forms, viewers
- **`dg`** (`dg.ts`) - Re-exports all types, constants, and classes from the entire API

### Core Modules (in `src/`)

| Module          | Purpose                                                                        |
|-----------------|--------------------------------------------------------------------------------|
| `dataframe.ts`  | Barrel export for `src/dataframe/` - DataFrame, Column, Row, BitSet            |
| `entities.ts`   | Barrel export for `src/entities/` - User, Group, Project, Package, etc.        |
| `widgets.ts`    | Barrel export for `src/widgets/` - Widget, Dialog, Menu, InputBase, etc.       |
| `viewer.ts`     | Viewer base class and built-in viewers (ScatterPlot, Histogram, etc.)          |
| `grid.ts`       | Grid viewer, cell rendering, GridCell, GridColumn                              |
| `dapi.ts`       | Server API (Dapi class) - HTTP data sources for entities, queries, files, etc. |
| `shell.ts`      | Shell class - access to views, tables, windows, settings, current objects      |
| `functions.ts`  | FuncCall, function registration, parameter handling                            |
| `events.ts`     | Event system - rxjs Observable-based platform events                           |
| `views/view.ts` | ViewBase, View, TableView - application views                                  |
| `const.ts`      | Enums and constants (TYPE, COLUMN_TYPE, AGG, JOIN_TYPE, VIEWER, etc.)          |

### Module Directories

Large modules are split into focused sub-modules for maintainability. The main files (`dataframe.ts`, `entities.ts`, `widgets.ts`) are barrel exports that re-export everything from their directories, preserving backward compatibility.

#### `src/dataframe/` - Core Data Structures
| File                | Contents                                                    |
|---------------------|-------------------------------------------------------------|
| `types.ts`          | Type aliases: RowPredicate, Comparer, ColumnId, etc.        |
| `qnum.ts`           | Qnum class for qualified numbers (with comparison operators)|
| `bit-set.ts`        | BitSet (Dart-backed); bridges `fromBitArray`, `toBitArray`, `copyFrom(BitArray)` |
| `stats.ts`          | Stats class, GroupByBuilder for aggregations                |
| `column.ts`         | Column and typed variants (FloatColumn, DateTimeColumn)     |
| `column-list.ts`    | ColumnList collection class                                 |
| `column-helpers.ts` | ColumnMetaHelper, ColumnColorHelper, ColumnMarkerHelper     |
| `row.ts`            | Row, Cell, RowList, RowGroup, RowMatcher, ValueMatcher      |
| `data-frame.ts`     | DataFrame class and helper classes                          |
| `formula-helpers.ts`| DataFrameFormulaLinesHelper, DataFrameAnnotationRegionsHelper|

#### `src/u2core/` - Platform-free layer
Dependency-free code that runs without the Dart runtime (u2 core, Web Workers, headless Node tests). Bundled as the `DG.U2` external; importable as `datagrok-api/u2core`.

| File                | Contents                                                    |
|---------------------|-------------------------------------------------------------|
| `bit-array.ts`      | BitArray — pure-JS bit array with the BitSet vocabulary; also `DG.BitArray`. Workers that must not reference `DG` import `datagrok-api/src/u2core/bit-array.js` |

#### `src/entities/` - Platform Entities
| File                | Contents                                                    |
|---------------------|-------------------------------------------------------------|
| `types.ts`          | PropertyGetter, PropertySetter, DataConnectionProperties    |
| `entity.ts`         | Base Entity class                                           |
| `user.ts`           | User, UserSession, Group (kept together for circular deps)  |
| `property.ts`       | IProperty, Property, EntityProperty                         |
| `func.ts`           | Func, Script, ScriptEnvironment                             |
| `data-connection.ts`| DataConnection, DataQuery, TableQuery, DataJob, Credentials |
| `table-info.ts`     | TableInfo, ColumnInfo, FileInfo                             |
| `logging.ts`        | LogEventType, LogEvent, LogEventParameter                   |
| `schema.ts`         | Schema, EntityType, HistoryEntry                            |
| `project.ts`        | Project, ProjectOpenOptions                                 |
| `view-layout.ts`    | ViewLayout, ViewInfo                                        |
| `reports.ts`        | UserReport, UserReportsRule, UserNotification               |
| `misc.ts`           | Model, Notebook, Package, DockerContainer, ProgressIndicator|
| `search-provider.ts`| SearchProvider types                                        |

#### `src/widgets/` - UI Widgets
| File                | Contents                                                    |
|---------------------|-------------------------------------------------------------|
| `types.ts`          | RangeSliderStyle, SliderOptions, IMenu* interfaces          |
| `base.ts`           | Widget, DartWidget, DartWrapper, ObjectPropertyBag          |
| `filter.ts`         | Filter abstract base class                                  |
| `func-call-editor.ts`| FuncCallEditor abstract class                              |
| `inputs-base.ts`    | InputBase, JsInputBase                                      |
| `code-editor.ts`    | CodeEditor                                                  |
| `inputs.ts`         | DateInput, ChoiceInput, TypeAhead, CodeInput                |
| `markdown-input.ts` | MarkdownInput (separate for Quill lazy loading)             |
| `forms.ts`          | Dialog, InputForm                                           |
| `containers.ts`     | Accordion, AccordionPane, TabControl, TabPane, ToolboxPage  |
| `menu.ts`           | Menu, Balloon                                               |
| `tree.ts`           | TagEditor, TagElement, TreeViewNode, TreeViewGroup          |
| `data-widgets.ts`   | RangeSlider, HtmlTable, ColumnComboBox, Legend, PropertyGrid|
| `specialized.ts`    | FilesWidget, FunctionsWidget, Favorites, VisualDbQueryEditor|
| `progress.ts`       | TaskBarProgressIndicator                                    |
| `tooltip.ts`        | Tooltip and the `ui.tooltip` singleton (re-exported by `ui`)|

### Dart-JavaScript Interop

The API wraps a Dart backend. Key patterns:

- **`api` object**: `window` cast as `IDartApi` — all `grok_*` functions are Dart handlers
- **`.dart` property**: every wrapper class holds the Dart handle — always pass `x.dart` to `api.grok_*`, never the wrapper itself
- **`toJs(dart)`**: wrap Dart results on the JS side for `reg`-based (sync) calls — `ra*` async calls do it automatically
- **`toDart(x)`**: extracts `.dart`, calls `.toDart()`, converts `dayjs`→DateTime, plain `{}`→Map

```typescript
// sync — needs toJs()
get columns(): ColumnList { return toJs(api.grok_DataFrame_Columns(this.dart)); }

// async — toJs() already applied
async find(id: string): Promise<Entity> { return toJs(await api.grok_MyClass_Find(this.dart, id)); }
```

### Generated API Files (in `src/api/`)

Files ending in `.api.g.ts` are auto-generated from Dart code:
- `grok_api.g.ts` - IDartApi interface (main Dart function bindings)
- `grok_shared.api.g.ts` - Shared types and enums
- `d4.api.g.ts`, `ddt.api.g.ts` - Additional generated types

Do not manually edit `.g.ts` files - they are regenerated from the Dart codebase.

### Bundles

`tsc` (TypeScript 7 via `grok tsc`) emits the npm package's JavaScript and declarations into `dist/`;
consumers resolve `datagrok-api/dg`, `datagrok-api/src/...` through the `exports` map in `package.json`.
Two rspack bundles in `rspack.config.js` (swc, no ts-loader):
1. **Node target** - Outputs `datagrok.js` (CommonJS) for Node.js/server-side use
2. **Browser target** - Outputs `js-api.js` to `../../core/client/xamgle/web/js/api` for browser use,
   downlevelled to Chrome 50 (Dartium)

### Regenerating after a JS API change

After editing TypeScript sources here, regenerate the bundle Datagrok ships:

1. Make sure your `core/` working copy has the matching branch checked out.
2. From the root of `public/`, run `pnpm install` once (or after dependency bumps),
   then `pnpm run build` in `public/js-api/` (or `grok build` there).
3. The browser target writes `js-api.js` and `js-api.js.map` into
   `core/client/xamgle/web/js/api/`. Commit both the autogenerated files in
   `core/`.

On Windows, autogenerated files may show as modified purely because of CRLF/LF
line-ending differences — diff the file content (not the raw bytes) before
re-committing.

### CI/CD

`public/.github/workflows/js-api.yml` triggers on changes under `js-api/**`.
The workflow builds js-api, runs `check-links`, `inventory`, `lint` and `test`, version-checks
`package.json`, and publishes to npm when the version was bumped (it must install through the pnpm
workspace and pack with `pnpm pack`, which rewrites the `workspace:`/`catalog:` specifiers; see
`public/.github.md`). TypeDoc-based reference docs are generated by the Docusaurus pipeline
(`public/.github/workflows/docusaurus.yaml`), not by this workflow.

**Surface inventory ratchet.** `scripts/inventory.cjs` walks the hand-written and generated
sources with the TypeScript compiler and counts documented / tested (ApiTests) / sampled
(ApiSamples) members, `any` in signatures and "dark" members (none of the three). `pnpm run
inventory` fails when any count in `scripts/inventory-baseline.json` grows, so a new member
must arrive documented and typed; when a PR improves a number, commit the new baseline
(`node scripts/inventory.cjs --update-baseline`). `--out <dir>` writes the per-file and
per-class tables and the samples-per-member index (a sample's optional first line
`//api: DG.Class.member, ui.fn` names what it demonstrates). `grok-core audit js-api` runs
the same check from the monorepo. The audit that produced it: `core/docs/reviews/js-api-audit/`.

**API report.** `etc/datagrok-api.api.md` is the public surface as one reviewable file, written by
[API Extractor](https://api-extractor.com/) from the declarations in `dist/` (`api-extractor.json`;
no docs model, no `.d.ts` rollup). Its entry, `etc/api.d.ts`, has one namespace per entry point:
`DG` (with `DG.U2` = `datagrok-api/u2core`), `grok`, `ui`, `node` (`datagrok-api`) and `nodeApi`.
After a change of the surface, hand-written or generated (`*.g.ts`), run `pnpm run build && pnpm run
api-report-update` and commit the file; the diff is what a reviewer reads. The `API report` CI job
fails a pull request whose report is out of date and prints the diff; it is advisory and never
rewrites the file. Limits:

- Types only: a behaviour change behind the same signature, and private members, do not show.
- Deep imports through the `datagrok-api/*` wildcard (`datagrok-api/src/...`) are not tracked.
- A type the surface uses but no entry point exports is listed like an exported one; only the
  `declare namespace` lists say what is importable. `Name_2` is a rename of a colliding name.
- `(undocumented)` is part of the text, so a first doc comment on a member changes the report.
- A direct push to master is only warned about (`.github/workflows/js-api-report.yml`), so a
  stale report can reach master and then fails the next pull request that touches js-api, the
  TypeScript ranges (`pnpm-workspace.yaml`, `build-config/`) or `pnpm-lock.yaml`.
- API Extractor 7.60 reads the TypeScript 7 declarations with its own TypeScript 6, and fails on a
  class with a private field named like one of its type parameters (`class C<V> { private V }`):
  rename the type parameter, as in `LruCache`, not the field, which callers may read at runtime.

## Quick Lookups

For JS API method questions, check these files first:

| Looking for...                  | Check first                        |
|---------------------------------|------------------------------------|
| Expression/formula evaluation   | `src/functions.ts` (eval, call, scriptSync, Context) |
| Function calls, FuncCall        | `src/functions.ts`                 |
| DataFrame operations            | `src/dataframe/data-frame.ts`      |
| Column operations               | `src/dataframe/column.ts`          |
| UI components, dialogs, inputs  | `src/widgets/`                     |
| Filter panel                    | `src/viewer.ts` (`FilterGroup`)    |
| Server/HTTP API                 | `src/dapi.ts`                      |
| Viewers                         | `src/viewer.ts`                    |
| Grid                            | `src/grid.ts` · [usage guide](src/grid.md) |
| Events                          | `src/events.ts`                    |
| Shell (views, tables, windows)  | `src/shell.ts`                     |
| Constants and enums             | `src/const.ts`                     |

## Calling functions (`grok.functions.call`)

`await grok.functions.call(name, params)` resolves to a value whose **shape depends on the number of declared outputs** (decided Dart-side in `grok_CallFunc`):

- **exactly one output** → the awaited output value itself (e.g. a `DataFrame`).
- **more than one output** → an **object keyed by the declared output names** — `{result1, result2}` for a func annotated `//output: dataframe result1` / `//output: dataframe result2`. Read them as `res.result1`, `res.result2`; there are **no** separate per-output variables.
- **no outputs** → `undefined`/null.

So a code generator emitting `let r = await grok.functions.call('F', …)` must read a multi-output func's results as `r.<outputName>`.

## Filter Panel (`FilterGroup`)

Access via `tv.getFiltersGroup()` on a `TableView`. Use `{ createDefaultFilters: false }` in plugins to avoid adding unwanted default filters.

```typescript
const fg = tv.getFiltersGroup({ createDefaultFilters: false });
fg.updateOrAdd({ type: DG.FILTER_TYPE.HISTOGRAM, column: 'age', min: 20, max: 60 });
fg.updateOrAdd({ type: DG.FILTER_TYPE.CATEGORICAL, column: 'sex' }, false); // false = defer filtering
await DG.delay(200); // wait for the filter to be applied
```

- `fg.filters` — mixed array: built-in filters are **opaque Dart handles**, custom JS filters are `DG.Filter` instances — don't introspect built-in ones directly, use `fg.getStates(colName, filterType)` instead
- `fg.setEnabled(f, false)` — disable one filter; `fg.setActive(false)` — disable the whole group
- `column` is the canonical state field (`columnName` is a backwards-compat alias)
- Use `DG.delay` for timing

## Menu (`DG.Menu`)

Source: `src/widgets/menu.ts`. Option interfaces: `src/widgets/types.ts`.

```typescript
DG.Menu.popup()
  .item('Action', () => grok.shell.info('clicked'))
  .separator()
  .group('Sub').item('Inner', () => {}).endGroup()
  .items(['A', 'B'], (s) => use(s), { radioGroup: 'grp', isChecked: (s) => s === cur })
  .show();
```

- All methods return `Menu` (fluent chain) — read `menu.ts` for the full API
- Viewer context menu: `viewer.onContextMenu.subscribe((menu) => { menu.item(...); })`
- Samples: `ApiSamples/scripts/ui/components/popup-menu.js`, `menu-customization.js`, `menu-advanced.js`

## Server API Usage (grok.dapi)

Plugin code accesses the server via `grok.dapi` (instance of `Dapi` class from `src/dapi.ts`).

Key sub-objects: `users`, `groups`, `connections`, `queries`, `tables`, `projects`, `scripts`,
`packages`, `files`, `docker`, `permissions`, `layouts`, `views`, `functions`, `log`, `spaces`.

Most sub-objects extend `HttpDataSource<T>` providing: `list()`, `find(id)`, `save(entity)`,
`delete(entity)`, `filter(query)`, `order(field)`, `page(n)`, `by(pageSize)`.

For external HTTP requests from plugins, `grok.dapi.fetchProxy(url, params)` proxies through the
server to avoid CORS. Raw `fetch()` should never be used in plugin code.

See samples: `packages/ApiSamples/scripts/dapi/`

## Conventions

New or changed surface follows [CONVENTIONS.md](CONVENTIONS.md): options object after two parameters, no
positional booleans, `(row, column)` order, most-specific return types with `| null` where null happens, no
`any`/`Function` on exports, `/** */` JSDoc only (never `///` or trailing `//`), one `@example` per non-trivial
member, `@see {@link https://public.datagrok.ai/js/samples/<path>}` sample links, and `@deprecated Use {@link X}`
instead of prose. [README.md](README.md) is the package map for consumers.

## Canonical code samples

See [API usage samples](../packages/ApiSamples/scripts) 

Each sample can be executed with `eval` in plain JavaScript within the running Datagrok in the browser.

When new important functionality is created, a sample needs to be added as well.
