# CLAUDE.md - Flow Package

## Overview

Flow (FuncFlow) is an interactive visual function chain designer for Datagrok. It uses **Rete.js v2** to let users compose Datagrok functions, queries, and scripts into executable JavaScript scripts via a node-based graph editor.

The renderer is React-based (`rete-react-plugin`), but React is contained to the canvas: the rest of the package — view, panels, ribbon, status bar — is plain TypeScript on top of the Datagrok UI helpers, exactly as KetcherSketcher mounts Ketcher inside a `ui.div`.

## Rules — always follow

- **No page-global mutable state.** Several Flow views and editors can be alive in one page at
  the same time — file previews, Browse entity previews, the creation-script dialog, detached
  compile editors, multiple open tabs. Anything stored on `window`/`globalThis` is shared by all
  of them: a newer instance rebinding it, or a destroyed instance deleting it, silently breaks
  the others. (This exact bug once detached collapsed-node sockets and killed collapse carets —
  the old `window.__ff_editor` bridge.) Keep state on the owning instance and reach it through
  back-references (e.g. `FlowNode.editorBridge`). UI that belongs to a view must live **inside
  that view's root** (the bottom output panel is a splitter pane of the view — never a
  `grok.shell.dockManager` dock, which outlives and overlaps views).
  The one sanctioned global is `globalThis.__ffFlowLive`, the live-value registry the *emitted
  script* writes to (it runs outside any view). It is keyed by node id — unique per editor — and
  must only ever be cleared per-flow (`ExecutionController.clearLiveRegistry` deletes this flow's
  node ids, never the whole object).

## Architecture

```
src/
├── package.ts                    # Entry: @grok.decorators.app + @grok.decorators.fileViewer
├── funcflow-view.ts              # DG.ViewBase host: 2-panel layout, ribbon, status bar
├── rete/
│   ├── sockets.ts                # TypedSocket extends ClassicPreset.Socket — DG type → compatibility
│   ├── scheme.ts                 # FlowNode / FlowConnection / FlowScheme
│   ├── node-component.tsx        # React Node + Socket components (rendered to DOM by ReactPlugin)
│   ├── flow-editor.ts            # NodeEditor + AreaPlugin + ConnectionPlugin + ReactPlugin wiring
│   ├── node-factory.ts           # Type registry: createNode(typeName), DG.Func discovery
│   ├── graph-layout.ts           # Shared layered/banded layout (importer + Clean Layout ribbon)
│   └── nodes/
│       ├── input-nodes.ts        # 13 input types — //input: lines
│       ├── output-nodes.ts       # Table & Value (with auto-type detect)
│       ├── utility-nodes.ts      # 9 helpers + 5 constants (ConstString has inline InputControl)
│       ├── comparison-nodes.ts   # 10 ops
│       ├── breakpoint-node.ts    # Debug pause node
│       ├── viewer-node.ts        # Manual viewer nodes (table.plot.fromType + setOptions)
│       └── func-node.ts          # Dynamic node factory per DG.Func, builds pass-through outputs
├── compiler/
│   ├── topological-sort.ts       # Kahn's, component-by-component (top-y first), y/x-stable
│   ├── graph-utils.ts            # Thin shim around FlowEditor
│   ├── graph-compiler.ts         # FlowEditor → CompiledStep[]
│   ├── script-emitter.ts         # CompiledStep[] → JS source (clean + instrumented modes)
│   ├── creation-script-emitter.ts # FlowEditor → grok-language creation script (inverse of the importer)
│   ├── validator.ts              # Pre-compilation checks
│   └── self-call.ts              # Flows that call themselves (directly or through saved flows), by entity id
├── execution/
│   ├── execution-state.ts        # NodeExecStatus enum, NodeExecState (string node IDs)
│   ├── execution-visualizer.ts   # Sets node.dgStatus → CSS handles all visuals
│   ├── execution-controller.ts   # Run lifecycle, event subscriptions, breakpoints
│   ├── value-inspector.ts        # Context panel runtime-value section
│   └── output-preview.ts         # In-view bottom output panel (a pane of the view's splitter)
├── panel/
│   ├── function-browser.ts       # Left sidebar catalog
│   ├── property-panel.ts         # Side-panel node properties editor
│   └── column-picker.ts          # Column/columns selector menu seeded by the upstream table
├── views/
│   └── output-views-manager.ts   # Output-view tabs: status-bar strip + per-output TableView panes
├── serialization/
│   ├── flow-schema.ts            # .flow v2 type definitions (Rete-native, no LiteGraph payload)
│   └── flow-serializer.ts        # serialize / deserialize / download
├── import/
│   └── creation-script-importer.ts  # Table-creation script → flow graph (reverse of the compiler)
├── ops/
│   └── data-ops.ts               # Flow's own row/column/aggregation verbs (see below)
├── types/
│   └── type-map.ts               # DG type → slot color, role color, type compatibility
└── utils/
    └── dart-proxy-utils.ts       # Safe Dart proxy property access
```

## Package Entry (`package.ts`)

Uses `@grok.decorators` (TS decorator API):
- `@grok.decorators.app({name: 'Flow', tags: ['app']})` → `funcflowApp(path?)` returns `FuncFlowView`. `path` is the
  address tail (`meta.url`): `/apps/Flow/script/<id>` arrives as `/script/<id>` and opens that saved flow through
  `FlowEntityHandler.editorView` (the view's own path stays `/script/<id>`, so the bar keeps a reloadable link); a
  link to a missing, unshared or non-flow script warns and opens the start screen. `unbind()` clears the path.
- `@grok.decorators.fileViewer({fileViewer: 'flow'})` → `viewFuncFlow(file)` opens `.flow` files
- `@grok.decorators.func(...)` → `flowFromCreationScript(script)` builds a flow from a table-creation
  script, adds the view to the shell, and returns it

Both entry points hide the toolbox/help and show the context panel.

## Creation-Script Import ([import/creation-script-importer.ts](src/import/creation-script-importer.ts))

The reverse of the compiler: takes a **table-creation script** (the cascade of function calls Datagrok
records for reproducibly-created tables — `df.getTag(DG.Tags.CreationScript)`, used by project data
sync) and rebuilds it as a flow graph.

```
Mol1K = OpenFile("System:AppData/Chem/mol1K.csv") //{"timestamp": …}
Chem:addChemPropertiesColumns(Mol1K, "molecule", true, …)
AddNewColumn(Mol1K, "${HBA}+${HBD}+${LogP}", "sumOfSome", subscribeOnChanges = true)
```

- Each line parses via `grok.functions.parse(line, false)` into a `DG.FuncCall` (falls back to
  stripping the trailing `//{…}` metadata comment, quote-aware so URLs survive).
- **Assignments** are `SetVar`-shaped calls carrying a string `variableName` + non-null `value`
  (`asAssignment` validates *those two inputs*, **not** the input count — the platform's `SetVarFunc`
  also has optional `outputName` / `outputIndex` for multi-output binding, so an assignment surfaces
  up to four inputs; gating on `=== 2` silently dropped every assignment);
  the value call's primary output is recorded in a variable table. The *first* variable is the
  script's result and gets wired to a Table/Value Output node at the end. Assignments do **not**
  advance their inputs (they produce a new variable, they don't mutate inputs).
- **Plain (bare) calls** become `FuncNode`s (via `ensureFuncNodeType` in `node-factory.ts`, which
  registers catalog-excluded funcs on the fly). They are treated as in-place mutators.
- **Inputs by type**: a primitive on an *editable* slot (`string`/`int`/`double`/`num`/`bool`) goes
  into `node.inputValues` (shown/edited in the panel). A primitive on any other slot — notably the
  `dynamic` `value` of `ResolveColumn` (a column name) — gets a **Constant node** wired in, because
  those slots aren't editable in the panel and need an explicit producer. `FuncCall` inputs connect
  recursively; `GetVar` inputs resolve through the variable table.
- **Column arguments** parse to `ResolveColumn(value:dynamic, parentTable:dataframe)`. The platform
  `ResolveColumn` misbehaves at runtime, *and* a Select Column node per column argument clutters the
  graph — so the importer **inlines the column name into `node.inputValues[paramName]`** (the
  `column`/`column_list` slot is editable in the panel, seeded by `FuncNode`). `ResolveColumnList` →
  a **comma-separated** value string. At compile time the value becomes `table.col('name')` /
  `[table.col('a'), …]` (see the compiler note below). These never advance variables.
  - **Which table** a column resolves against is stored explicitly in the func node's
    `properties['columnTables']` (`{columnParam → dataframeParam}`), seeded by `FuncNode` to the
    dataframe input sharing the param's numeric suffix (`keys2`→`table2`) else the first dataframe
    input (`defaultTableParam`). The panel shows a table-choice combo when the func has **≥2**
    dataframe inputs (unambiguous for one). The compiler reads this association (falling back to the
    same suffix/first heuristic for older saves).
  - **Marginal case**: a column input on a func with **no** dataframe input can't resolve a table —
    `FuncNode` doesn't seed it (stays connection-only) and the importer falls back to a real
    **Select Column / Select Columns** node (the older behavior, still wired by `parentTable` / the
    enclosing call's table). Arrays of plain primitives still become a **List** constant.
- **Table-name strings** parse to `ResolveTable(value)` calls — substituted with the **Select Table**
  utility (`grok.shell.tableByName(name)`, also broken platform-side), titled `table: <name>` so
  collapsed nodes stay readable.
- **Constant nodes** are titled after their value (`const: <value>`, via `constLabel` in
  utility-nodes.ts; empty → the type name). Because labels are user-editable, anything semantic must
  NOT read `node.label`: utility emission dispatches on `dgTypeName` (`utilityKind` in
  graph-compiler.ts), and the Value Output auto-typing checks `dgTypeName` too.
- **Outputs / variables**: there are **no Output nodes**. *Every* script variable
  (`BuiltGraph.outputVariables`, first-assignment order) feeds a real **`SetVar(variableName, value)`**
  func node (labeled `set: <name>`) — the single terminal per variable — wired from the variable's
  final ref. Running the flow registers each value in the context under its original name, so
  downstream consumers (a Select Table in a lower disjoint path, other scripts) can resolve it.
- **Inferred order edges**: a Select Table reads its table at runtime by name
  (`grok.shell.tableByName`) with no data edge back to the producer, so nothing *forces* the producer
  to run first. After all `SetVar`s are wired, `inferOrderEdges` matches each Select Table's
  `tableName` against the script's variable names — **normalized** (`normalizeName`: lowercase, drop
  non-alphanumerics) so the name↔friendlyName convention resolves (`Mol1KLocal` ↔ `"mol1K local"`) —
  and adds an **order edge** (exec-out → exec-in, see Execution-Ordering Edges) from that variable's
  `SetVar` to the Select Table. Creation scripts are linear/acyclic (a line references only
  already-created tables), so the edges never form a cycle. They are **excluded from the layout** (the
  `order` flag on `BuiltConnection`) — banding still relies on `orderedComponents`' name match — but
  they do constrain the topological sort, so reordering nodes can't break run-order.
- **Ordering**: after a *bare* call consumes a variable (a direct `GetVar`), the variable ref
  advances to that node's `<input>__pt` pass-through output. The next consumer connects there, so the
  topological sort reproduces the script's sequential line order (critical for in-place mutators like
  `addChemPropertiesColumns`), while the compiler still resolves the pass-through to the same
  expression — no spurious variables in the generated script.
- **Layout**: all imported nodes start **collapsed** (title bar only — expand per node as needed).
  The arrangement itself lives in [rete/graph-layout.ts](src/rete/graph-layout.ts) (`layoutGraph`), shared
  with the **Clean Layout** ribbon action so both produce the same result. Layered left-to-right with
  **one horizontal band per disjoint path** (weakly connected component):
  - Columns are **global** — shared x per layer, width = widest estimated node in that layer — so every
    edge points right and same-depth nodes line up across bands. The importer feeds its incrementally
    assigned layer map (`max(source layers)+1`); `FlowEditor.autoLayout` derives layers from the
    connection structure via `computeLayers` (longest-path).
  - Each component is a contiguous band; within a band/column, nodes order by predecessor barycenter
    and greedily stack (`max(nextFreeY, barycenter-h/2, bandTop)`) so chains read as straight lanes,
    branches fan out, and nothing overlaps.
  - Bands are stacked in **dependency order** (`orderedComponents`): a path that produces a table
    (its `SetVar` variable) is placed **above** the path that reads it through a `Select Table` node
    (matched by normalized name), with ties broken by node order. Because the execution topological
    sort ranks components by topmost-node `y`, this band order *is* the execution order — producers run
    before the consumers that read their tables.
  - `estimateNodeWidth`/`estimateNodeHeight` live in `graph-layout.ts` (re-exported from the importer
    for the layout-invariant tests: edges-point-right, no-overlap, producer-above-consumer).

The core is a **pure, synchronous, DOM-free** `buildCreationScriptGraph(script): BuiltGraph` — it
constructs `FlowNode` instances + connection records but touches no editor, so it is the unit-test
entry point. `applyGraphToEditor(graph, flow)` pushes it into a live editor;
`buildFlowFromCreationScript(flow, script)` does both.

UI: `File > Import Creation Script...` in the ribbon menu opens a dialog with a script textarea and a
"From table" picker prefilled from open tables that carry a creation script.
`FuncFlowView.loadFromCreationScript(script)` clears the canvas, builds, and zooms to fit.

## Creation-Script Emit ([compiler/creation-script-emitter.ts](src/compiler/creation-script-emitter.ts))

The **inverse** of the importer: `emitCreationScript(flow): {script, warnings}` compiles the graph back
into a grok-language creation script. Unlike [script-emitter.ts](src/compiler/script-emitter.ts) (pure,
DOM-free JS), it uses the platform's **own** serializer — `DG.Func.prepare(params).toString()` (Dart
`toConsole`/`valueToString`) — as the single source of truth, so it needs a **live backend** (tests run
on a local stand). The serialization contract (verified against the Dart source):

- `SetVar.prepare({variableName, value}).toString()` → `Name = <value>`; a `FuncCall` value recurses
  inline. `GetVar.prepare({variableName}).toString()` → the **bare** identifier — the *only* way to render
  a dataframe argument as a variable reference (a plain string or a real `DataFrame` both render as a
  *quoted name*).
- `column` arg → quoted column **name** (not JS `table.col(...)`); `column_list` → `[...]`; scalars/bools
  handled by the serializer; **optional params equal to their default are omitted** (so the importer's
  seeded `''` must be dropped — see `isEmptyLiteral` — or `sheetName = ""` leaks).

Graph → script mapping (walks `topologicalSort`, exec/order ports filtered by `isExecKey`):

- **Producer** = a func whose *real* (non-`__pt`) output is **consumed or anchored** → `X = f(...)`
  (assignment), downstream uses a bare `X`. The test is whether the real output is *used*, NOT whether the
  func declares one: `AddNewColumn` declares a real output but threads its table through a pass-through, so
  it stays a **bare call**.
- **In-place mutator / side-effecting call** = no consumed real output → bare `f(...)`; its `__pt` outputs
  forward the same variable (`forwardPassthroughs`).
- **SetVar node OR Output node** = the variable-name anchor (an Output's `paramName` IS its variable
  name — SetVar and Output are the same concept); `computeAnchors` walks the anchored value back through
  the `__pt` chain (`walkToProducer`) to name the producer at the head, so an imported chain re-emits as
  `Mol1K = OpenFile(...)` / bare mutators / (no redundant `Mol1K = Mol1K`), and a flow terminated by a
  Table Output emits `T = OpenFile(...)` with no intermediate variable.
- **Select Table** → table-name string; **Select Column(s)** → column name(s); **Constants** → literals;
  **Input** node → bare `GetVar(paramName)` ref; **order edges** → ordering only, no line.
- **Warn & skip**: JS-only nodes (comparisons, ToString, FromJSON, ToJSON, Log/Info/Warning, Add Table
  View) have no grok-language form → a warning is collected and the node is skipped; consumers resolve to
  `skip`, so the rest still emits.

Round-trips faithfully: import → emit reproduces the chem/join example scripts (incl. qualified column
names, namespaced funcs, bare refs), and `emit → import → emit` is idempotent.

UI: the **Compile to Creation Script** ribbon action (`stream` icon, and `Script > Compile to Creation
Script...`) opens a dialog with the script, a copy button, and a warnings strip (`compileToCreationScript`
in [funcflow-view.ts](src/funcflow-view.ts)).

### Per-table split + Save (`creationScriptEditor`)

When the view edits *specific tables'* creation scripts — the `openCreationScriptFlowDialog`
(`meta.role: creationScriptEditor`) entry point passes `tableIds`, loaded into `DG.TableInfo[]` and
handed to `new FuncFlowView(tableInfos)` — the combined cascade must be split back into **one creation
script per table** and written to each.

- `emitCreationScriptsForTables(flow, tableVarNames)` (in [creation-script-emitter.ts](src/compiler/creation-script-emitter.ts))
  walks the graph **once** (shared with the single-script `emit()`), tagging every emitted line with its
  **owner** — the table variable it builds/mutates: a producer's anchor/assignment name, or, for a bare
  mutator, the variable resolved on its **first dataframe input** (`primaryTableOwner`). Lines are then
  bucketed by owner; a line whose owner isn't a requested table goes to `unassigned`. For an imported
  flow every line's owner is a real table variable, so the split is a clean partition.
- **Owner ↔ table** match key is the table's `.VariableName` tag (`tableInfo.tags[DG.Tags.VariableName]`,
  fallback `tableInfo.name`) — which equals the importer's `SetVar` variable names.
- Each line is stamped with a `//{"timestamp": <ms>}` comment from a **single global counter**
  (`Date.now()`, +1 ms per line) advanced in topological order across *all* tables — never per-table —
  so the value also encodes which table Datagrok builds first (an earlier-built table's lines carry
  smaller timestamps than a table that depends on it).
- UI: a primary **Save** ribbon button (`ui.bigButton`, only present when `tableInfos` is non-empty)
  opens `saveCreationScriptsDialog` — a horizontal `ui.tabControl`, one tab per table showing its
  standalone script, and a Save (OK) action that calls `TableInfo.saveCreationScript(script)` for each.
  An empty per-table script is legitimate (a table updated locally) and is shown plainly, not warned;
  only genuine emitter warnings (JS-only nodes, serialization failures) surface in the dialog.

## Tests ([src/tests/](src/tests))

`package-test.ts` imports the suites; run with `grok test --host localhost`. `test-utils.ts` provides
`makeEditor`/`destroyEditor` (a detached, off-screen `FlowEditor` whose data layer is populated
synchronously) and `BuiltGraph` query helpers (`nodesByFunc`, `sourceOf`, …).

CI runs the suites on a fresh stand holding only Flow and its `grok.testDependencies` (package.json, read by
`.github/workflows/packages.yaml`). A test that needs another package (Helm's editor, PowerPack's Add New Column
dialog, a Charts viewer in a template) lists that package there; one that needs what a server keeps (Chem's saved MPO
profiles) uses a fixture of `package-test.ts` instead (`Flow:ffTest*`).

| File | Category | Covers |
|---|---|---|
| `type-map-tests.ts` | Flow: type-map | `areTypesCompatible` matrix, `dgTypeToSlotType`, colors, **`domainSection`/`domainCategory`/`isDomainOperation` chem/bio routing (operations only, not sources), disjoint package sets** |
| `node-factory-tests.ts` | Flow: node-factory | `createNode`, registry, `ensureFuncNodeType` idempotency, pass-throughs, leading (table, column) pair forced required despite nullable annotations, suggestion-menu labels (friendly name + `funcCategory`, no "Uncategorized"), suggestion ranking (domain-in-play tier, exact-over-wildcard, used-func float), reverse suggestions (`findNodeTypesProducingOutput`: matching Input node leads, real-output-over-passthrough, domain boost) |
| `compiler-tests.ts` | Flow: topological sort / script emitter / validator / func wrappers | order, cycles, emitted headers + body, instrumented mode, validation rules, Select Table fail-fast guard, Output ⇄ SetVar same-contract emission, untouched optional scalars omitted from calls (OpenFile: no `sheetName` unless the path is xlsx; a live sdf Open File run completes end-to-end); FUNC_WRAPPERS: node exposes wrapper inputs, compile folds them into the real call args (plain + instrumented), the reshaped call runs on the platform, creation-emit warns and skips |
| `serializer-tests.ts` | Flow: serializer | serialize shape + round-trip topology, unknown-type skip |
| `slot-visibility-tests.ts` | Flow: slot visibility | `isPrimitiveSlotType` classification, primitive input rows + pass-throughs default-hidden on the card (data layer untouched), `setInputShown` reveals/hides row + pass-through and keeps `properties['shownSlots']` tidy (back-to-default removes the key), wired primitives render regardless, save/load + duplicate carry overrides, the node context menu offers the "Shown inputs" checkbox submenu, the ⋯ indicator renders only for hidden *toggleable* inputs (OpenFile's panel-only ones don't count), pops the checkboxes on click, and disappears once everything is shown |
| `minimap-tests.ts` | Flow: minimap | node rects + viewport drawn, `setMinimapCollapsed`, header-click collapse, hidden on empty canvas / shown once a node exists, click-to-pan centers the exact clicked graph point (no `+min` double-count) |
| `order-edge-tests.ts` | Flow: order edges | type isolation, exec ports on every node, order overrides `y` in the sort, sequenced-but-data-free emission, cycle detection, serialization round-trip |
| `layout-tests.ts` | Flow: layout | `computeLayers` (chain/diamond longest-path), `FlowEditor.autoLayout` (edges-point-right, no-overlap, producer-above-consumer in the editor) |
| `chem-phase-tests.ts` | Flow: choices from a function / choice defaults / mpo column mapping / func wrapper parity / hidden outputs / sketcher input / chem nodes | `choices: Pkg:func(args)` parsing against core's first-char-and-`)` truncation (`parseChoiceFuncRef`/`resolveChoiceFunc`/`choiceValuesFrom`) + a live input ending up with real items; a wrapped node's sockets and panel form describe the SAME parameters (`effectiveFuncInputs`) and no wrapper invents an input that never reaches the call; `impliedChoiceDefault` seeds a required choice input with the value its combo shows (never a reference), so no fresh node reports it missing; the MPO mapping heuristic (`guessColumnFor` exact → normalized → containment, `autoMap` fills blanks only, `pruneMapping` drops the previous profile's entries, `mappableColumns` keeps numeric only), its JSON round-trip, the blocked (no profile / no table) state rendering a notice and ZERO combos, a profile change rebuilding the rows through `ctx.watch` without a panel re-render, and completeness enforcement (`unmappedProperties` + `FUNC_NODE_VALIDATORS` → `nodeMissingRequirements`: a partial mapping makes the node unready and names what's unmapped, an unknown property list fails open, and the editor caches the list on the node so the check survives a reload); `HIDDEN_FUNC_OUTPUTS` keeps the slot but drops the socket row; Sketcher Input is a `semType: Molecule` string input, `inputValueProperty` carries the qualifier, and a bare string drag still leads with String Input; the node body hosts a real inplace sketcher (`buildInlineSketcherEditor`: `ed.sketcher` present, panel editor stays compact, `hostsInlineSketcher` routed by semType) whose compact preview expands into the inplace sketcher on click with NO dialog (Done folds back; the sketcher is lazily built), whose sketch gesture writes single-line SMILES + reports exactly one edit, whose programmatic loads/syncs/echoes stay silent (the touched flag) with the amber missing-value cue tracking `resolveInputValue`, and whose expand snaps the canvas to native zoom, shows the whole fixed 500×500 box inside the viewport (live `getBoundingClientRect` vs the canvas rect after clicking from zoom 0.5 on a bottom-right node), and folds back to the compact preview when the user zooms away (compact never lifting the card cap); each chem (table, column) twin has a semType-filtered column bound to its table with a working picker, and `filterBySubstructure` / `similarityTo` actually run |
| `bio-curves-phase-tests.ts` | Flow: bio nodes / helm input / bio functions / curves nodes | the void / same-frame bio entries are off the allowlist and their column-returning twins on it; every twin leads with a table its column resolves against (`columnTables`), is semType-filtered, and both are required; Tag as Macromolecule is the one that must NOT be semType-filtered; `targetNotation` / `scheme` / `statistic` / `aggregation` are literal choice lists rather than free text; the panel renders a working column picker; Helm Input is a `semType: Macromolecule` string input whose qualifier survives into `inputValueProperty`, a bare string drag still leads with String Input, and an editor reporting a rich value object (Helm's `SeqValueBase`) still lands the HELM string in the configured value with exactly one reported edit (the dialog-OK path: `stringValue` set + `fireChanged`), and a HELM value runs END TO END — the brace-carrying default stays out of the emitted header (first-`{`-to-last-`}` is the platform's options block), the `{semType: Macromolecule}` qualifiers survive `DG.Script.create`, and the prepared call round-trips the value; the Helm node hosts its editor in a resizable in-card box (no portal; HELM defaults, resize persists + drives estimates, and the materialized editor host actually FILLS the resized box instead of staying pinned at its built-in 250×250); a value already in `defaultValue` when the editor is built (what a loaded flow leaves behind) reaches the editor once the async proxy binds (the sync retry — it used to render empty); the curve twins take a real `column {semType: fit}` slot while the name-addressed originals stay out; Fit Dose-Response Curves binds all seven mandatory columns; and Convert Sequence Notation / Motif Search / Tag as Macromolecule / Split to Monomers actually run. The Add Curve Statistic run is skipped — with a warning naming the cause — when the stand serves a Curves bundle older than the registered metadata (the catalog knows the function and the package executes, but the export is absent) |
| `data-ops-tests.ts` | Flow: data ops / data op nodes / data op editors | the row/column/aggregation verbs compute what they claim against a live backend (condition masks, the complement, subsetting, reproducible sampling, group-by, pivot, unpivot) and refuse rather than guess — a non-boolean condition, a blank one, deleting every column, an aggregation over no column, an unpivot with nothing to merge; every offered aggregation actually runs (incl. `concat unique`, a `STR_AGG` the TS signature does not admit); the nodes lead with a non-nullable table, expose real `column_list` slots bound to it, mark exactly the mandatory lists required, title themselves in words, and carry the registered editor on every expression parameter; the `FuncCall`-typed originals they replace stay out of the catalog; and the editors degrade correctly — the aggregation editor blocks with a notice instead of unfillable combos (distinguishing unconnected from uncomputed, keeping the stored list readable), rows add/remove, a column-less aggregation drops its column combo, blank-column rows survive pruning while stale ones do not, and the expression editor falls back to an editable string input, mounts the real CodeMirror formula editor once a table exists, and releases its subscription on detach |
| `panel-tests.ts` | Flow: property panel | `stringChoiceOptions` (choices/nullable/current-preservation) + `propertyChoices` reading live func-input choices; input overrides: hidden inputs stay data-carrying but render nowhere, a registered custom editor replaces the default input (storage/`isValid` routing), OpenFile's `fullPath` file picker round-trips a path, panel-only inputs (`PANEL_ONLY_FUNC_INPUTS`: OpenFile `fullPath`/`sheetName`) keep their slot + required check but render no node socket/pass-through row while the panel still edits them, editor-shortcut inputs carry the inline open-editor pencil (gated on `onEditFuncParams`, off-list inputs stay bare) |
| `creation-script-import-tests.ts` | Flow: creation script import | exact `BuiltGraph` checks incl. the chem-properties example (column arg → Select Column wired to the table, pass-through ordering, output wiring), inferred order edges (friendly-name match, no-match, live-editor sort) + editor integration (emits `table.col(...)`, no `ResolveColumn`) |
| `function-browser-tests.ts` | Flow: function browser | allowlist-based inclusion (**known funcs on the list are in, dev/test pkgs and denylist-era helpers stay out; `shouldIncludeFunc` precedence: `includeInFlow:false` > `true` opt-in > workflow > `INCLUDED_FUNC_NQNAMES`; widgets KEPT**), `categorizeFunc` placement (JoinTables→Combine, OpenFile→Data Sources, **Chem/Bio operations→domain sections, chem/bio sources stay out, flow scripts→Workflows in every mode**), Cheminformatics section rendered, category order, `statusLabel`, queries grouped per-connection + kept out of the categories |
| `files-tree-tests.ts` | Flow: files tree | name-based test-ids on connection/folder/file rows; lazy expand loads + stamps a connection's files (Demo → demog.csv); a dropped file's Open File node is titled with the file name |
| `uploaded-file-tests.ts` | Flow: uploaded files | pending registry (add/read/remove, 100 MB cap asserted without allocating), csv parse + table naming, sdf parse through the registered `file-handler` func (discovery by tag-or-role — a pending sdf runs through `readUploadedFile` too), the server-file contract `OpenFile(path)` opens an sdf, `readUploadedFile` from memory (no server round-trip), actionable lost-pending error, catalog registration via `meta.includeInFlow: true`, server blob round-trip (persist → `readAsBytes` → node function → entity cleanup), creation-script import/emit round-trip |
| `property-input-tests.ts` | Flow: property input / to semantic value | the node starts `dynamic` and leads `findNodeTypesProducingOutput` only for a function-input drag (`targetIsFuncInput`; the exact-matching Input node still leads plain drags); connecting to Gasteiger's `mol` adopts string + `semType: Molecule` (sketcher hosting, seeded declared default, auto param name/title); re-routing to `contours` re-picks int (string qualifiers dropped, numeric ones appear, the stale SMILES replaced by the int default) and user renames survive the next re-adoption; a Macromolecule param routes to the HELM box; a utility target adopts nothing and the manual `applyPropertyInputShape` path works; the panel renders Type + exactly the adopted family's qualifier rows (and no Type row on dedicated inputs); the emitted header carries the mimicked lines/qualifiers and `DG.Script.create` parses them (semType survives); save/load and duplicate restore the adopted shape; adopting Biologics' assaysByOrganism `organism` keeps its `query("…")` choices reference + connection — in the plain AND the JSON-escaped (`uery(\"…\"`) form the platform hands out — and the value editor resolves the live organism list with zero reported edits (header omits `choices:`); a mangled func-call reference (`low:ffTestChoices(`, the fixture) on a plain String Input resolves in the editor too; To Semantic Value: shape (dynamic in, `semantic_value` out, `Molecule` default, `semType` required), Value Output auto-types on connect, emission carries `DG.SemanticValue.fromValueType` with the configured semType, and the emitted script runs end to end |
| `choices-tests.ts` | Flow: input choices | `literalChoiceItems` (quotes/brackets), `checkChoices` (literal → `a, b`, function refs spelled with the real nqName, unknown/wrong-package/too-many-args errors, `a:b` stays literal), the Choices field commits on blur/Enter (not per keystroke) and rebuilds the card + panel Value as a dropdown, an invalid ref is flagged and not stored, a function ref (the `Flow:ffTestChoices` fixture) fills the card's dropdown and rides the header (`DG.Script.create` reads it as a reference) |
| `annotated-editor-tests.ts` | Flow: editor annotation | `editorAnnotation`/`customEditorFor` on a parsed `{inputEditor: ...}` param; the editor is the function's `InputBase` (PowerPack's cron input) with stored value in and edits out; unknown editor / uncomputed tables (Run up to here) / unwired table notices; a Property Input wired into an annotated input is edited in the function node's panel and keeps the value, and carries the editor into the header |
| `dependent-inputs-tests.ts` | Flow: dependent inputs | fixtures `Flow:ffTestPickerEditor` / `Flow:ffTestSuggestions` (declared in package-test.ts): an input's own editor reads the flow's other inputs by name, names an unset one by its title, is rebuilt when it changes (the pick kept, no edit reported) and never by its own edits, shows in the panel and rides the header; a flow used as a step: the inputs wired into it adopt its editor, bound through the wires (an unwired source is unset again); own suggestions bind the flow's inputs and the typed text, typeahead on the card and in the panel, header; a Chembl query's suggestions reach a wired Property Input and the query node's own panel; Chembl ATC level 2 choices follow level 1 (evaluated in the query's call, the card rebuilt); `checkFuncRef`; own editor kept across a reload, dropped for another parameter; a Property Input feeding two functions keeps its parameter, also when a document restores the other wire first; the editor box fits fixed content and stops following content 100%+30px, 100%+30.5px or 112% wide; Tag Table |
| `run-failure-tests.ts` | Flow: run failures / self-calling flows / missing functions / app address / save dialog / view restore | a failed step skips exactly its downstream (a sibling sharing its upstream and an independent branch scheduled after it run), each skipped step names its cause, the end balloon counts them; a Breakpoint outside Debug passes a failure on and an independent one is not blamed; autorun goes past a failure silently; a failure thrown as a plain string (fixture `Flow:ffTestFail`) reaches the card (first line), tooltip (full, capped at 600 chars) and the Execution callout; Stop and `dispose` start no further step (fixture `Flow:ffTestSlow`, counted via `onBeforeRunAction`) and the running step says Stopped; self-calls direct and through another saved flow are validation errors, a headless call fails within seconds, the view refuses the self-step; a missing-function placeholder keeps wires/settings, saves back verbatim and survives Duplicate, runs skip it and its cone, the clean script throws naming it and `compileToJs` refuses before running, a renamed node type (and a package-less `:Name`) resolves by function name, the view warns; `funcflowApp('/script/<id>')` opens the flow; Save As hides the Publish choice, the Space row names a bound flow's space; `saveStateMap` → new view `loadStateMap` restores the graph |
| `link-tests.ts` | Flow: table links | instrumented emission links via `grok.data.linkTables` and stashes `__link`, a clean script calls `LinkTables`; a real run: outputs and the link node's preview are the linked instances (selection filters), a rerun replaces the old link, removing the node detaches it |
| `input-value-tests.ts` | Flow: input values | `resolveInputValue` per type (scalars/lists/map/dataframe by name + `transientValue` priority), `inputBlockReason` wording, header emission guard (table names stay out, scalar defaults stay, a brace-carrying default stays out — the param line survives bare), `runAutorun` unconfigured-skips / configured-runs-silently (no dialog), explicit Run with configured scalar needs no dialog, `autorunBlockers`, the node-body DG editor renders + panel→node sync, editor edits report `params-changed` exactly once (guarded) |
| `toolbox-tabs-tests.ts` | Flow: toolbox tabs | the five top tabs (Files/Spaces/Queries/Workflows/Favorites) with icon-only headers (Browse-tree glyphs, no text, aria-label keeps the name), the Spaces tab lazily mounts the content-mode SpacePicker, Workflows tab lists saved flows (and they're out of the accordion), favorites store toggle/persistence/notifications, row-star → Favorites tab round-trip (star, list, dblclick-create, unstar in place), search badges (>0 count pill, 0-match dim, cleared with the query), group-by catalog-header button (label + persistence), DG-func favorite resolves back to its FuncInfo |
| `execution-preview-tests.ts` | Flow: execution preview | widget/viewer outputs render their live `.root` and are renderable; context-panel meta names the kind (not `[object Object]`); a rootless widget is not renderable; panel state machine (hidden → expanded on first renderable output; minimize remembered — content updates never pop it up; `clear()` hides but keeps the preference; caret click toggles + fires `onStateChanged`, header body does not; disabled panels never show); same node + same state → no preview rebuild (new state / other node → rebuild); **pin**: pinning gates `showForNode` to the pinned node (others ignored), the pinned node still updates in place, the pin survives `clear()`, `unpin()` releases, user-unpin fires `onUnpinned`, `markUpdating`/`clearUpdating` overlay/release the recalculating indicator over kept content; the panel is a pane of the view splitter, disabled in embedded views; **opening the panel minimizes the overview minimap** (one-shot, hidden → visible edge) |
| `inline-preview-tests.ts` | Flow: inline preview | `supportsInlinePreview` (viewer/widget/graphics outputs only), new viewer nodes on + size fallback, save/load round-trip of choice+size, the title-bar ⊞ toggle (capable nodes only, flips property, container appears at 300×300, off deletes the property), the context-menu item, live-root mounting through the bridge (claim marker, collapse/toggle-off release, placeholder without content), drag-resize persistence via ResizeObserver, layout estimates including the preview, the bottom panel's hosted-note handoff (`buildPreview` never steals a claimed root), `OutputPreviewPanel.refresh`, controller ownership (`inlinePreviewRoot`/`syncInlinePreviewOwnership`, stale keeps the last root), graphics outputs (SVG/PNG element built + cached per summary, no ownership marker, panel copy coexists, mounted in the node), the portal (content mounts once — no transformed ancestor, hover changes nothing, portal tracks the container across zoom/pan, grip present; collapse/toggle-off/no-content release), the overlap-interleave regression (portal DOM order follows node paint order; the covered portal carries an evenodd clip hole, the top one none, and elementFromPoint in the overlap hits the covering card — click-through), the fixed-position repro+fix (a fixed probe inside the node lands far from its viewport coords — the popup bug — while in the portal it lands exactly, at k=1 and 2), right-click routing (no node menu over preview content, node menu still on the card), a live Select Table → Scatter Plot run mounting the real viewer with client geometry unscaled at k=0.5/2, a live shell-attached run clicking the REAL axis selector (`d4-column-selector-column`) asserting its popup opens next to the viewer and is visible at k=1 and 1.5 and that plot right-click opens the viewer's menu, a live Gasteiger Partial Charges run rendering its graphics in the node (skips with a warning when JKG is down, probed via Chem:TestPythonRunning), autorun persistence (`metadata.settings.autorun` serializes; a flow saved live reopens with the scheduler on and the bolt lit, without it off; the toggle records/removes the setting), and the run-pending feedback (`inlinePreviewPending` truth table; an empty preview swaps its hint for a loader while pending and back; a kept preview gets/loses the recalculating overlay) |
| `start-template-tests.ts` | Flow: start templates | the home-screen cards are exactly Workflow demo + Interactive viewers + Blank canvas (the Sequence demo card is asserted absent); the deployed Workflow Demo script carries `autorun`; every carded template has a card (`ff-start-template-<slug>`); the deployed Interactive Viewers script entity parses (canonical name + sketcher `//input` line, `metadata.settings.autorun` carried) and fully deserializes (19 nodes / 15 wires, and no load-report missing step — a function the stand lacks would now be a placeholder that keeps the counts, so the report is the check); the card click loads the whole flow, hides the start panel, and re-enables autorun — that half probes AppData file serving first (reads the pre-existing Workflow Demo.flow) and skips with a console warning when the stand cannot serve files, since the DB-backed test still covers the graph |
| `render-molecule-tests.ts` | Flow: render molecule | `Flow:renderMolecule` is registered + catalog-opted-in and runs through the platform; the widget's canvas keeps a full-resolution square backing store (>= 800, dpr-scaled by Chem) while CSS scales the display size to the container (styles are applied AFTER `grok.chem.canvasMol`, which pins `style.width/height` and rewrites the backing size — set-before is silently undone), inline styles not a funcflow.css class (the widget renders where Flow's stylesheet may not be loaded); an empty molecule yields a blank widget without throwing; the node's widget output supports the in-node preview and the `molecule` input is `semType: Molecule` (sketcher-compatible) |
| `node-icon-tests.ts` | Flow: node icons | the icon per kind (file by type, viewer, function, category, chem, input/constant types, missing step), platform renderers (csv/xlsx/sprite) and the package `meta.icon` fallback (Charts' Chord), the icon on cards and collapsed pills following the file type, Open File titled with its file name (drop, import), older `Open File: <file>` titles shortened on load, new viewer nodes on / loaded and duplicated ones keep their state, `addNodeAtCenter` places big viewer nodes clear of the others |
| `viewer-tests.ts` | Flow: viewers | core viewer node types registered; a viewer node's table input / viewer output / type+specs; emits `plot.fromType` + `setOptions` (clean + instrumented); no table → no emission |
| `column-picker-tests.ts` | Flow: column picker | `column`/`column_list` inputs render a `ff-prop-pick-columns-<param>` icon; the request resolves the right dataframe input per column (JoinTables `keys1`→`table1`, `keys2`→`table2`); **viewer** axis options and **Select Column(s)** utilities get the picker too (resolving their `table` input); the request carries the icon as its menu `anchor`; `buildColumnMatchFilter` gates by `semType` / `columnTypeFilter`; no icon without an `onPickColumns` handler |
| `connect-interaction-tests.ts` | Flow: connect interaction | `soleCompatibleInput` (drop-on-node decision): one compatible free input → its key, several/zero → null, taken inputs excluded; `soleCompatibleOutput` (reverse drop): real output wins over passthroughs, sole-passthrough fallback, ambiguous/incompatible → null |
| `rerun-node-tests.ts` | Flow: rerun node | full run stashes each node's live outputs (`__ff_stash`, incl. passthrough table); a single-node re-run resolves external connections to `_ffLive(...)` (no `//input:`, no upstream call); a viewer re-plots the passthrough table; `canRerunNode` gating (required inputs + captured connection values; input nodes excluded); **Run from here** (`runDownstream`: the node's cone only, other branches read from the registry, uncaptured upstream computed first) and its context-menu item |
| `string-list-tests.ts` | Flow: string-list inputs, Flow: plain-list inputs | `string_list` inputs are seeded editable, render a text field, compile to a trimmed JS array, and omit when empty (`isStringListType`/`stringListToArrayLiteral` covered in `type-map-tests`); plain `list` inputs (incl. `list<string>` params) are seeded as arrays, render a DG List input via `forProperty`, compile to a JSON array literal, and omit when empty |
| `func-editor-tests.ts` | Flow: func editor | `shouldUseFunctionEditor` routing (allowlist / `editor:` meta / plain majority), `editorValueToPanelValue` conversions (column→name, lists, dataframe rejected), `tableParamForColumn` ladder, `applyEditorResult` (connected inputs win, column→name write-back), the full launcher ladder live (gate refuses unconnected → captured table opens the function's own dialog → close → write-back), **the dialog-hijack race** (a concurrent same-function call while the dialog is open — the autorun scenario — must execute uncanceled and must NOT resolve the round-trip; validated by disabling `ignoreEvent` → the concurrent call gets canceled), the header icon gating (needs a live backend) |
| `inspect-tests.ts` | Flow: inspect / slice | `sliceUpTo` (target + ancestors, excludes downstream/unrelated), `emitScript` `onlyNodeIds` filtering, `missingRequiredInputs` |
| `invalidation-tests.ts` | Flow: invalidation, Flow: autorun, Flow: in-place isolation | **In-place isolation**: instrumented emission snapshot-clones dataframe inputs (`__ff_clone`; the snapshot feeds the call, pass-through, and stash) while clean emission doesn't; a real Select Table → AddNewColumn run leaves the shell table + upstream capture pristine, previews show at-node state, and an autorun slice re-run is idempotent (validated by disabling `cloneDataframeInputs` → the shell table gets mutated). `sliceDownFrom` (forward closure), `applyGraphEdit` per-kind semantics (node-added → nothing; connection change → target+downstream stale, source + its live value kept; params-changed → node+downstream; node-removed → state forgotten), the editor's classified `onGraphEdited` stream (incl. `notifyNodeParamsChanged`, delete = connection-removed then node-removed, clear), **the user-side click guard** (opening the panel 3× per value-bearing node — Constants, Select Table/Column, Output, Int Input, OpenFile — emits zero `params-changed`; a real textarea edit reports once, same value again nothing; validated by disabling the guard → 3 spurious edits), `pendingNodes` (never-run/stale + downstream; fresh flow → empty), `expandToLiveBoundary` (captured boundary vs full ancestry), `isAutorunByDefault` (built-in lists + the `meta.autorun` opt-in, bool/string forms), a run completing on the sole selected node opens its preview, `AutorunScheduler` (debounce coalescing + dirty union, disabled/non-invalidating edits never run, `kick` on enable, busy → retry with kept set, skipped → wait for next edit, toggle-off cancels, re-entrant `hold`/`release` suspends firing and fires the backlog) |
| `creation-script-emit-tests.ts` | Flow: creation script emit | round-trips (producer assignment, bare-call mutators in order, bare variable refs, join-by-name, friendly-name ref, no leaked optionals, full chem), `emit→import→emit` idempotency, an Output node anchors the producer like a SetVar, warn-and-skip for JS-only nodes (needs a live backend) |
| `clipboard-tests.ts` | Flow: clipboard | `duplicateNodes` (nodes + internal connections copied, copies selected, originals not, output `paramName` deduped, 30px offset), single-node duplicate keeps label/description, `copySelection`/`pasteClipboard` round-trip (repeat pastes fan out 30px·n, latest paste is the selection), the Ctrl+C/Ctrl+V keyboard path, empty copy leaves the clipboard untouched, right-click keeps the multi-selection (real pointer dispatch), Escape clears the selection |
| `annotation-tests.ts` | Flow: annotations | annotation drag carries the nodes inside it (center-inside, captured at drag start — real pointer dispatch), a node dragged out detaches from the next drag, fully-contained annotations move along while partially-overlapping ones don't, waypoints of connections between carried nodes travel too, strip-pinned output rows are never carried, Delete removes the last-clicked annotation (clicking elsewhere disarms; with nodes selected the nodes win); styling: the 13-color palette is unique and border-matched (a post-expansion color resolves its own border, not the blue fallback), the title font size defaults to 13 / applies as px / falls back on malformed values / stays out of `toDoc` at the default, color+size round-trip through serialize/deserialize, the `setAnnotationColor`/`setAnnotationFontSize`/`setAnnotationPinned` editor setters apply and fire `onGraphChanged` exactly once per real change, the right-click menu offers Color and Title size radio groups plus the Pinned checkbox, and a pinned annotation stays put (direct drag inert, resize handle inert, a carrier leaves it behind) and round-trips through serialize/deserialize (`pinned` omitted when false) |
| `group-tests.ts` | Flow: groups | `createGroup` wraps members in a frame (output rows and already-grouped nodes filtered; frame refits to the member bbox), frame drag carries the members (frame follows via the nodetranslated→refit path), minimize hides member views + internal wires and renders per-boundary-socket card dots with the boundary wire's path endpoint re-anchored to the dot (SVG-path assertion), card drag moves the hidden members + wire anchors, maximize restores views/wires/frame wherever the card traveled, ungroup keeps nodes+wires and un-hides, member deletion shrinks → dissolves the group, Ctrl+G / Ctrl+Shift+G, Ctrl+A skips hidden members, the card's aggregate `data-status` (running > errored > stale > all-completed), serialize/deserialize round-trip (memberIds remapped via idMap, minimized state re-applied) |
| `output-views-tests.ts` | Flow: output views | status-bar tab strip (Canvas + one per table output; scalar outputs stay out; SetVar-with-table gets a tab, scalar SetVar doesn't — Q2); add/remove/rename tracking + fallback-to-Canvas; empty state (run message + Run button, canvas restore); lazy TableView creation on activation, refresh rebinds the SAME tv (root identity), stale dot keeps the table; ribbon/toolbox swap + restore (containment assertions — the Dart toolbox getter wraps); layouts persist by paramName through `entityBodyText` → `parseFlowBody` → `loadFromDoc` across node-id remapping (scatter plot re-created); a completed Open File run restamps the node title from its path (typing alone doesn't); the tab strip follows the outputs-strip order (`outputOrder` ranks, Canvas chip stays first) |
| `unsaved-changes-tests.ts` | Flow: unsaved changes | what counts as unsaved (a loaded flow and one whose node panels were opened have none; an added, moved or edited node is one until undone; an empty canvas has none), `unsavedWork.save` updates a saved flow in place and answers false when the save dialog is cancelled, `newFlow` / `openRecentFlow` / `loadTemplate` / the history import ask first (cancel, save, discard), a template unbinds the script it replaced |
| `output-strip-tests.ts` | Flow: output strip | no orphan outputs (last-wire removal and feeding-node removal both remove the row; unrelated removals don't); strip column mounts OUTSIDE the canvas viewport (vertical label, ≤50px); an output node renders as a 40×24 chip INSIDE the strip (one-letter type, tooltip names output + source, no canvas card); chips are screen-space (pan/zoom change neither size nor position); analytic wire endpoints stay at the canvas edge across pan/zoom (`listenChipSocket`); chip click selects the node; a ≥5px chip drag reorders the outputs (rank persisted as `outputOrder`, `//output:` emission follows, sub-threshold press stays a click); `bindOutputToStrip` (dataframe → wired Table Output named after the slot + unique suffixing, scalar → Value Output auto-typed, chip letter follows); `.ff-strip-droptarget` during an output drag; minimap/zoomToFit exclusion; destroy removes strip + wrapper |

## Rete Pipeline

```
NodeEditor (data layer — nodes & connections, signals via addPipe)
  └─ AreaPlugin (DOM container, NodeView/ConnectionView per element, transform)
        ├─ ConnectionPlugin (interactive connection drawing — pointerdown on socket DOM)
        │     └─ ClassicFlow with custom canMakeConnection (TypedSocket compatibility)
        └─ ReactPlugin (renders React components into element AreaPlugin provides)
              └─ ClassicPreset with custom Node + Socket components
```

The four plugins are composed in `FlowEditor` ([rete/flow-editor.ts](src/rete/flow-editor.ts)). All other code in the package consumes the `FlowEditor` public API and never imports Rete plugins directly.

### Why React inside the canvas?

`rete-react-plugin` is the official, well-maintained renderer. Writing a vanilla DOM renderer would mean reimplementing socket position-watching, connection SVG paths, mount/unmount lifecycle, and StrictMode handling. The React surface is contained to one component file ([rete/node-component.tsx](src/rete/node-component.tsx)) — no React state outside it, no JSX in the rest of the package.

## Data Flow

```
User double-clicks function in FunctionBrowser   (or drags DG.Func / FileInfo onto canvas)
  → FuncFlowView.addNodeByType(typeName)
  → createNode(typeName) — instantiates a registered FlowNode subclass
  → flow.addNodeAtCenter(node)
  → User connects nodes by dragging between sockets (ClassicFlow validates types)
  → Run / View Script:
      validateGraph(flow) → compileGraph(flow) → emitScript(flow, settings, options)
      → JavaScript source with //input: //output: annotations
```

## Drag-and-Drop

The canvas container accepts drops via `ui.makeDroppable()`:
- **`DG.FileInfo`** (files) → creates an `OpenFile` function node with `inputValues['fullPath']` pre-set.
- **`DG.Func`** (queries, scripts, functions) → finds the matching registered node type and adds it.

## Node Types

All nodes extend [FlowNode](src/rete/scheme.ts) which extends `ClassicPreset.Node`. Per-node metadata: `dgNodeType` (`'input'` / `'output'` / `'utility'` / `'func'`), `dgOutputType`, `dgFunc`, `dgFuncName`, `dgRole`, `passthroughCount`, `properties`, `inputValues`, `pos`, `dgTypeName`, `description` (KNIME-style annotation rendered under the title; for input/output nodes it also becomes the `[description]` suffix in the generated `//input:` / `//output:` line), optional `dgStatus`.

### Input Nodes ([rete/nodes/input-nodes.ts](src/rete/nodes/input-nodes.ts))

Become `//input:` annotation lines.

**Configured values** ([utils/input-values.ts](src/utils/input-values.ts)): every input node carries a
value editor **on the node body** (the `value` Rete control → `InputValueControl` →
`DgControlComponent` mounts a real DG input, built once and re-attached across React re-renders so
focus survives) and, via the same `buildInputValueEditor`, as the **Value** row of the panel's Input
Configuration pane — the two sync through `notifyNodeParamsChanged` (bridge method
`notifyParamsChanged`; panel edits call `control.sync()`, node edits trigger
`refreshShownNode`). The value lives in `properties['defaultValue']` (serialized; scalars keep the
classic `//input: int n = 5` header emission — `NON_HEADER_DEFAULT_TYPES` keeps
dataframe/file/map/blob values OUT of headers). A Table Input uses `ui.input.table` (open tables +
live tracking + the built-in open-local-file folder icon); a table opened that way exists only inside
the input, so the picked DataFrame is also kept in the runtime-only `FlowNode.transientValue` —
after a reload the serialized name re-resolves from the workspace (`resolveInputValue`). Scalars use
`ui.input.forProperty` over a `DG.Property` built from the node's qualifiers (choices/min/max/
nullable); column/list/map/dynamic edit as strings; blob has no inline value.

**Semantic specializations of String Input.** Sketcher Input and Helm Input are String Inputs whose `semType` qualifier is pre-set to `Molecule` and `Macromolecule` respectively. That qualifier is the whole mechanism: `inputValueProperty` passes it into the `DG.Property`, and `ui.input.forProperty` matches it against the `valueEditor` funcs packages register on (propertyType, semType) — Chem's sketcher, Helm's HELM web editor. Do NOT hand-build such an editor; tag the property and let the registry supply it. They emit an ordinary `//input: string … {semType: …}` line, so everything downstream is unchanged. `isSpecializedInput` (node-factory) reads the `semType` property generically, so a bare `string` drag still leads with the plain String Input and any new specialization is ranked correctly for free.
  - **The one sanctioned exception is the NODE body of Molecule/Macromolecule string inputs** (`hostsInlineSketcher` / `hostsHelmEditor` in scheme.ts — read the `semType` property, so a user-tagged String Input qualifies too; `buildInputValueEditor(…, {host: 'node'})` is what `InputValueControl` passes — the panel's Value row keeps the standard editors). Editors mount **inline in the card, never in a portal** — that was tried and scrapped: sketcher chrome is not built to be zoomed OR to live in a screen-space overlay.
    - **Sketcher Input** (`buildInlineSketcherEditor`, `ff-inline-sketcher`): a **compact molecule preview** (`ff-sketcher-compact` — `grok.chem.canvasMol` render, or a "Sketch" invitation when empty) that **expands in place into an inplace `DG.chem.Sketcher` on click — no dialog** (`ff-sketcher-full`, a fixed **500×500** box — `INLINE_SKETCHER_SIZE`, mirrored in funcflow.css; lazily built; a Done button folds back). **The sketcher exists only at native zoom** — its chrome is not built to be scaled (a constant-screen-size variant and a screen-space-portal variant were both tried and scrapped): expanding calls `editorBridge.focusNodeForEditing(id, w, h)` (`FlowEditor` — snaps zoom to 1 and pans so the box is fully visible, 16px margin, top-left wins when the viewport is smaller), and a light 200ms poll watching `editorBridge.getZoom()` folds it back the moment the user zooms away (or the control unmounts). It stores the **molfile** (it keeps the drawing: coordinates, wedges, query features), while `buildInputLine` writes the header default as SMILES (`headerDefault`, `DG.chem.convert`; a molfile is multiline and would corrupt the line, and no default is written when Chem can't convert it); edits are detected on the SMILES. The sketcher echoes programmatic sets back through `onChanged` asynchronously and canonicalized, so edits report only after a real user interaction (a `touched` flag armed by pointer/key/paste events, reset on every `sync()`) — without it, merely loading a flow marked it dirty. Sync uses `setSmiles`/`setMolFile`, never `setMolecule` (its SMARTS sniff is a sync Chem call that throws until Chem loads). Compact is row-sized, so the sketcher input never affects layout estimates.
    - **Async-bind retry** (scalar branch of `buildInputValueEditor`): a semType-routed editor materializes asynchronously — a `stringValue` set on the still-unbound proxy THROWS, so the load-time sync of a stored value was silently lost and a loaded flow's helm rendered (and edited from) empty. `syncValue` now retries the application on a 200ms interval until the editor binds (skipped for empty values; each attempt under the `syncing` guard so it never reports an edit).
    - **Helm Input** (`wrapInHelmBox`, `ff-helm-box`): the registry-built HELM editor sits in a **resizable in-card box** (native CSS `resize: both`; default `INLINE_HELM_*` 300×250; size persists in `EDITOR_BOX_SIZE_PROP` via a ResizeObserver — cosmetic, no params-changed — and serializes with the flow; `editorBoxSize` feeds the `estimateNodeWidth/Height` branches). The HELM input pins its editor host to a fixed 250×250 with inline styles and never tracks a container on its own — `wrapInHelmBox` stretches `getInput()` to `100%` with inline `!important` styles (the documented consumer pattern; the input's own `onSizeChanged` then re-fits the canvas), retried on a 200ms interval until the asynchronously-materialized editor proxy binds.
    - `.ff-node:has(.ff-sketcher-expanded)` / `:has(.ff-helm-box)` lift the 280px card cap.
  - **Rich value editors report objects, not strings**: Helm's input `value` is a `SeqValueBase` — the scalar branch of `buildInputValueEditor` stores `input.stringValue` whenever a string input's changed event carries a non-string (storing `v` raw serialized as `[object Object]`). The Helm editor dialog's OK firing `onChanged` at all is a Helm-package fix (`HelmInput.showEditorDialog` routes through `setStringValue` + `fireChanged`) — before it, a sketched HELM read back empty.

**Runs and autorun**: `ExecutionController.configuredInputValues` resolves each script param from
its input node and feeds `func.prepare(values)` — the parameter dialog appears only for params still
missing (prefilled otherwise), and `runAutorun` skips only when an input in the run set has
`inputBlockReason(node) != null` (was: any input node). Instrumented emission reports a
`node-complete` for input steps (`emitInputStepComplete`) with the param's value summary, so a
configured input shows "Done · 200 × 11", its wire gets the count label, clicking it previews the
parameter, and its stash feeds slice re-runs. When autorun is ON but blocked,
`ExecutionController.autorunBlockers()` (validation errors + unconfigured pending inputs) drives the
ribbon bolt's **amber pad + corner dot** (`.ff-autorun-blocked`, `updateAutorunIndicator`) and the
bolt tooltip lists the exact blockers. Empty/unresolvable editors get an amber underline
(`.ff-value-missing`, toggled in the shared builder) so the two cues read as one. AI tools:
`getFlowNodeDetails` exposes `value`/`valueBlocks` for input nodes; `setFlowNodeInputs` accepts
`{value: …}` on them.

| Node | DG Type | Qualifiers (in `node.properties`) |
|------|---------|-----------------------------------|
| Table Input | `dataframe` | — |
| Column Input | `column` | typeFilter, semTypeFilter |
| Column List Input | `column_list` | typeFilter, semTypeFilter |
| String Input | `string` | nullable, choices, caption, semType |
| Sketcher Input | `string` | as String Input, pre-tagged `semType: Molecule`; the node body shows a compact preview that expands into an inplace sketcher (see above) |
| Helm Input | `string` | as String Input, pre-tagged `semType: Macromolecule`; the node body hosts the HELM editor in a resizable in-card box (see above) |
| Number Input | `double` | nullable, min, max, showSlider, caption |
| Int Input | `int` | nullable, min, max, showSlider, caption |
| Boolean Input | `bool` | nullable, caption |
| DateTime Input | `datetime` | nullable, caption |
| File Input | `file` | nullable, caption |
| Map Input | `map` | nullable, caption |
| Dynamic Input | `dynamic` | nullable, caption |
| String List Input | `string_list` | — |
| Blob Input | `blob` (slot type `byte_array`) | nullable, caption |
| Property Input | starts `dynamic`, then whatever it mimics | derived per adopted type (see below) |

**Property Input** ([input-nodes.ts](src/rete/nodes/input-nodes.ts), `PROPERTY_INPUT_TYPE`) is the
universal input: it **mimics the function input it connects to**. On every `connectioncreated` whose
source is a Property Input and whose target is a DG-function node's parameter
(`FlowEditor.maybeAdoptPropertyInput`, wrapper-aware via `effectiveFuncInputs`),
`adoptInputProperty` copies the target `DG.Property` onto the node: `properties['propertyType']` +
the type family's qualifier keys (semType/choices for strings, min/max/showSlider for numerics,
typeFilter/semTypeFilter for columns — `QUALIFIERS_BY_TYPE`, kept in exact lockstep with the
dedicated input nodes so the panel rows and header qualifiers just work), the declared default
(seeded only when the node holds no value, and **reset when the adopted type changes** — a SMILES
riding into an int would emit a broken header), and the param name/title (auto-followed via the
`mimicParam` marker until the user renames them — renames survive re-adoption). Everything downstream
is the ordinary input-node machinery reading those properties: `inputValueProperty` →
`ui.input.forProperty` (so a Molecule string gets the sketcher, a Macromolecule the HELM box —
`hostsInlineSketcher`/`hostsHelmEditor` fire on the adopted semType), header emission, run gating.
`applyPropertyInputShape` re-derives the live shape (dgOutputType + output socket + qualifier keys)
from `propertyType` — idempotent, and called from every path that assigns properties
post-construction: adoption, the panel's Type combo, `deserializeFlow`, `materializeClip`
(duplicate/paste). After a shape change `FlowEditor.rebuildValueEditor` throws the cached inline
editor away so the next render builds one for the new type. **Non-function targets** (utilities,
viewer options) adopt nothing — the panel's Input Configuration pane shows a **Type combo**
(Property Input only) for manual setup; picking a type applies the same shape function. In the
**reverse drag-out suggestion menu**, Property Input ranks **first** when the dragged input belongs
to a function node (`SuggestionContext.targetIsFuncInput`, rank −1 in
`findNodeTypesProducingOutput`) — pick it and the wire's `connectioncreated` adopts the parameter;
for non-function drags it ranks with the built-ins and the exact-matching Input node still leads.
**One input, several functions**: a Property Input still wired into a parameter named like its `mimicParam` does not
re-adopt when wired into another one (a project input that also feeds Tag Table's `value` stays the project, choices
and name kept); once that wire is gone, the next connection is mimicked. `deserializeFlow` restores each Property
Input's mimicked wire first, so a document listing the other wires first loads the same. `suggestions` and `inputEditor`
(`OWN_OPTION_KEYS`) are copied only when the parameter declares them: a value the user set survives re-adopting the
same parameter (a reload) and is cleared for another parameter. Input nodes saved before a qualifier existed get its
default on load (`deserializeFlow` merges the constructor's properties under the saved ones), so the panel offers it.

**Choices references** (this applies to EVERY input node, not just Property Input): a `choices`
qualifier that is a **reference** — a mangled `Pkg:func()` call or a `query("…")` string
(`isChoicesRefString` in [choice-refs.ts](src/utils/choice-refs.ts); core strips the first char and
trailing `)`, e.g. Biologics' Assays by Organism `organism` param; the platform can additionally
hand it **JSON-escaped** (`uery(\"SELECT …\"`), so detection tolerates `\"`, adoption unescapes
BEFORE detecting, and `resolveChoicesRef` unescapes at entry — an escape-blind detector read the
live query ref as a literal list and never captured the connection) — is stored (unescaped) in
`properties['choices']` and resolved **live by the value editor**: `inputValueProperty` passes the
reference as the combo's single item, and the scalar branch of `buildInputValueEditor` swaps in the
resolved list via `loadChoicesRefItems` (in
[choice-input-processor.ts](src/panel/choice-input-processor.ts), whose core `resolveChoicesRef` is
shared with the func-node panel's `processChoiceInput`) — under the `syncing` guard, so the swap
never reads as a user edit. A **query reference needs a connection to run on**: Property Input
adoption captures the owning `DG.DataQuery`'s connection id in `properties['choicesConnection']`
(serialized; deleted whenever `choices` is dropped or replaced by a non-reference), and the resolver
looks it up via `grok.dapi.connections.find`. A **function reference rides the emitted header** spelled
with the function's real nqName (`headerChoicesRef`: `{choices: Samples:getProjects()}`), so
the run dialog shows a dropdown; one that resolves to nothing, has more than one argument (the platform
splits a `choices:` value on commas) or is a query reference is left out, and the editors still resolve
it live. Literal items go through `literalChoiceItems` everywhere (quotes and brackets stripped:
`"AA", "BB"` and `["AA", "BB"]` are `AA`/`BB`).

**The Choices field** (`createChoicesRow` in the panel) commits on Enter or when it loses focus, never
per keystroke. `checkChoices` turns what was typed into the stored text (a literal list as `a, b`; a
function reference, with or without `()`, as `<nqName>(...)`) or an error: an unknown function, one
outside the package named, wrong argument count, no outputs. An error is shown on the field (an
`addValidator` reading the last commit's verdict, cleared on the next keystroke) and nothing is stored;
a valid commit rebuilds the card's value editor (`rebuildValueEditor`) and re-renders the panel so the
Value row is a dropdown too.

### Output Nodes ([rete/nodes/output-nodes.ts](src/rete/nodes/output-nodes.ts))

Become `//output:` annotation lines.

| Node | Notes |
|------|-------|
| Table Output | Fixed `dataframe` type |
| Value Output | Configurable `outputType`. On connect, `FlowEditor.maybeAutoTypeValueOutput` copies the source slot's `dgType` into `properties.outputType` (skipping `dynamic` / `object`). |

**Outputs strip**: output nodes never sit on the canvas. The `FlowEditor` splits its host into
`[.ff-canvas | .ff-output-strip]` inside an absolute `.ff-canvas-wrap` (the host's own normal-flow
children — the view's start panel — are untouched): the AreaPlugin mounts on the inner
`canvasEl`, and the strip is a thin (48px) column **outside the canvas viewport** with a vertical
"Outputs" label — pan/fit can never put graph content behind it. Each output node renders as a
**screen-space 40×24 chip inside the strip** (plain DOM built by `FlowEditor.buildChip`, NOT a
rete node view — zoom/pan never touch chips): socket dot + one-letter type badge; param name,
declared type, what feeds it, and run status live in the chip tooltip. The rete node view is an
empty hidden placeholder (`OutputRowComponent` in
[node-component.tsx](src/rete/node-component.tsx) renders `display:none`), so node *positions* are
irrelevant and the whole pin/translate machinery is gone. The **data model is unchanged** — real
nodes, real connections (serialization, compiler, creation-script round-trips all untouched):

- **Wire endpoints are analytic**: the constructor wraps `getDOMSocketPosition` — sockets on
  output nodes resolve via `chipSocketPos` to the canvas' right edge at the chip's row (the wire
  runs to the edge and visually plugs into the adjacent chip), pushed to subscribed wires by
  `notifyChipSockets` on every pan/zoom/resize/reorder (`scheduleStripSync(false)`, microtask-
  coalesced so endpoints never lag a pan). Chips are **vertically centered as a group** (flex
  `justify-content: center` — the group's center of mass sits at the strip middle, each added
  chip re-balances the rest; the "Outputs" label sits at the top); the chip geometry constants
  (`STRIP_CHIP_GAP/H`) must match the `.ff-output-strip-chips` / `.ff-output-row` CSS.
- **Chips carry node identity** (`.ff-node`, `data-node-id`, `data-node-type-name`,
  `data-selected`, the `socket-input` test-id): guides, connect hints, and the drop-on-node branch
  address chips exactly like nodes. Click selects the node (property panel, Delete key);
  right-click opens the node context menu; chips rebuild on graph edits, selection changes,
  and `updateNode` of an output node (`scheduleStripSync(true)`).
- **Drag a chip up/down to reorder the outputs** (`beginChipReorder`): a ≥5px vertical pull
  lifts the chip (`.ff-output-row-dragging`, body cursor `grabbing`) and makes it **ride under
  the pointer** — a `translateY` relative to its current slot (`staticTop`, re-measured
  untransformed after every re-insertion) — while neighbors re-slot live via `insertBefore`;
  release writes each chip's index into the node's
  **`outputOrder` property** (`commitChipOrder`) — properties serialize, so the order survives
  save/load. `getOutputNodes()` (public) sorts by `outputOrderRank` (unranked → end, stable) and
  is the single source of order for chip stacking, `chipSocketPos` wire endpoints, the view's
  `tableOutputs()` tab order (`syncTabs` re-appends chips when the order differs), and the
  emitted `//output:` header lines (`buildHeaderLines` sorts output steps by the same rank —
  unranked flows keep topological order). A sub-threshold press stays a click; a real drag
  suppresses the release's `click` via a self-clearing `suppressChipClick`.
- Dropping a data-output drag on the strip (`stripContains` rect test) calls `bindOutputToStrip`:
  dataframe → Table Output, else Value Output, `paramName` derived from the source slot key
  (unique-suffixed); dropping **on an existing chip** binds that chip's free input via the normal
  `soleCompatibleInput` node-body branch. During an output drag the column lights up
  (`.ff-strip-droptarget`, set in `beginConnectHints`).
- Output nodes are excluded from: minimap boxes (the minimap itself lives in `canvasEl`),
  `zoomToFit` bounds, `autoLayout`, and snap targets (`computeSnap`) — their `node.pos` is
  meaningless (wherever they were dropped).
- **No output node without a connection, ever**: rows are auto-created by publishing a value, so
  losing the last wire auto-removes the row (`scheduleOrphanOutputCheck` on `connectionremoved` —
  covers direct wire deletion AND the feeding node's removal). The check is **deferred and held
  during a connection drag** (`connectionDragActive`): picking an existing wire's endpoint removes
  it before the re-route drop re-adds it, and an eager check would kill the chip mid-gesture; a
  drag dropped nowhere flushes the check and the orphan goes. A still-connected output is never
  touched by unrelated wire removals.

**Output ⇄ SetVar unification**: an Output node and a `SetVar` func node compile to the same
thing (`isSetVarNode` in [scheme.ts](src/rete/scheme.ts)). The emitted JS gives an Output node a
run-context registration (`grok.functions.call('SetVar', {variableName: <paramName>, …})` plus the
dataframe-runtime-name variant) and gives a SetVar node a script output (`//output: <type> <name>`
with the type inferred from the connected source socket — `setVarAsOutput` in
[script-emitter.ts](src/compiler/script-emitter.ts) — plus the `<name> = <value>;` assignment;
skipped when the variable name isn't a literal valid JS identifier). The creation-script emitter
anchors producers through Output nodes exactly as through SetVars (`computeAnchors`), and the
post-run auto-preview (`autoSelectFirstOutputNode`) treats SetVar terminals as outputs.

### Utility Nodes ([rete/nodes/utility-nodes.ts](src/rete/nodes/utility-nodes.ts))

| Node | Generated Code |
|------|----------------|
| Select Column | `let v = df.col('name')` |
| Select Columns | `let v = [df.col('a'), df.col('b')]` |
| Select Table | `let v = grok.shell.tableByName('name') ?? grok.shell.getVar('name') ?? …` (tries the exact, no-spaces, and lower-camel name variants), then **throws** `Select Table: no open table or variable named "…"` when all resolve to null — fail fast at the node instead of a cryptic downstream error |
| Add Table View | `let v = grok.shell.addTableView(df)` |
| Log | `console.log([label,] value)` |
| Info | `grok.shell.info(msg)` |
| Warning | `grok.shell.warning(msg)` |
| ToString | `(value).toString()` |
| To Semantic Value | `let v = DG.SemanticValue.fromValueType(value, '<semType>')` — semType is a string property, default `Molecule`; output socket type `semantic_value`; no creation-script form (warn & skip) |
| FromJSON | `JSON.parse(json)` |
| ToJSON | `JSON.stringify(value)` |
| Constants (String / Int / Double / Boolean / List) | inline literals |

`ConstStringNode` is the only node with an inline widget — a `ClassicPreset.InputControl` for fast text editing. All other property editing happens in the side panel.

### Comparison Nodes ([rete/nodes/comparison-nodes.ts](src/rete/nodes/comparison-nodes.ts))

`==`, `!=`, `>`, `>=`, `<`, `<=`, `Contains`, `Starts With`, `Ends With`, `Is Null`. **Hidden from the
toolbox for now** (still registered so saved flows load).

### Viewer Nodes ([rete/nodes/viewer-node.ts](src/rete/nodes/viewer-node.ts))

Manual nodes that build a Datagrok viewer from a wired table — **replacing the default viewer
*functions*** (which need a `TableView` lifecycle). A `ViewerNode` is `dgNodeType:'utility'` (so the
compiler's utility path resolves its `table` input) carrying `properties.viewerType` (a `DG.VIEWER`
value), `properties.viewerLook` (the accumulated options, look keys minus `#type`), and
`properties.viewerOptionSpecs` (the curated fields the panel renders). Output socket type is `viewer`.

- **Registration** ([node-factory.ts](src/rete/node-factory.ts)): `CORE_VIEWER_SPECS` register
  synchronously in `registerBuiltinNodes` (so saved viewer flows always deserialize); non-core package
  viewers (`DG.Func.find({meta:{role:'viewer'}})`, by `friendlyName ?? name`) register in
  `registerAllFunctions` via `registerDiscoveredViewers`. Both populate `VIEWER_NODE_TYPES` (the
  Viewers pane). Type name = `Viewers/<label>`.
- **Emit** ([script-emitter.ts](src/compiler/script-emitter.ts) `emitViewerStep`, dispatched in the
  utility branch on `properties.viewerType`): `let v = await <table>.plot.fromType('<Type>', {});` then
  `v.setOptions(<cleanViewerLook>)` (empty values dropped). Async `fromType` is **awaited**; the
  instrumented path summarizes `v` as a `'viewer'`. No table wired → emits nothing.
- **Live editing**: the preview's **“Edit settings”** button (added by `buildPreview` when an
  `onEditViewer` callback is threaded through `OutputPreviewPanel`) calls
  `FuncFlowView.editViewer(nodeId, viewer)` → `grok.shell.o = viewer` + a `DG.debounce(viewer
  .onPropertyValueChanged, 300)` subscription that writes `getOptions().look` (minus `#type`) back into
  `node.properties.viewerLook`. The property panel's `addViewerNodePane` edits the curated subset
  directly. (Empirically: `fromType`/`scatter` are async; passing a look to `fromType` throws —
  `setOptions` is the only reliable applier.)
- **In-node preview** (viewer nodes AND any func whose output socket is `viewer`/`widget`/`view`/`graphics`
  — `supportsInlinePreview` in [scheme.ts](src/rete/scheme.ts); a `view` is captured like a widget,
  `{type: 'widget'}` with the live `DG.View`, and its `.root` is what mounts): a title-bar **⊞ toggle** (and a node
  context-menu item) sets `properties['inlinePreview']` (a new `ViewerNode` is constructed with it ON; a
  loaded node's saved properties replace the constructor's, so a flow saved with it off, or before the default,
  stays off — off deletes the key), which reserves a container box at the
  bottom of the node body (size persisted in `properties['inlinePreviewSize']`, default 300×300)
  showing the **captured live root** (`ExecutionController.inlinePreviewRoot`, reached through
  `FlowEditorCallbacks.getInlinePreviewContent`). Both keys live in `properties`, so
  save/load/duplicate carry them; the toggle is **cosmetic** (like collapse — never
  `params-changed`). **Screen-space portal with paint-order clipping**
  (`FlowEditor.syncInlinePreview`/`releaseInlinePreview`, reached from the React component via the
  bridge): DG viewer popups (axis/color selectors, context menus) are `position: fixed`, and a CSS
  transform on ANY ancestor becomes their containing block — inside the zoom/pan canvas subtree a
  popup lands far from the viewer or outside the clipped canvas (even at zoom 1, from the pan
  translate); there is no CSS opt-out, so interactive preview content must render OUTSIDE the
  transformed subtree. Each preview mounts ONCE into a `.ff-node-preview-portal` (in a
  `.ff-preview-layer` inside `canvasEl`, like the minimap — clips at the canvas edge, never covers
  the Outputs strip) and **never moves or resizes on hover** — from the user's perspective the
  preview simply is card content (an earlier hover-lift variant visibly re-laid-out the viewer on
  every pointerenter and was rejected). Portals track their in-card containers with left/top on
  every pan/zoom/drag/resize (`syncPreviewPortals`, rAF-coalesced; host + canvas ResizeObservers).
  A permanent above-everything layer cannot z-interleave with overlapping cards (previews painted
  over foreign cards — a reported artifact), so `syncPreviewPortals` (1) keeps portals in their
  nodes' PAINT ORDER (rete raises a picked node's view — the `nodepicked` pipe branch resyncs; the
  sort uses `compareDocumentPosition` of the view wrappers) and (2) cuts each portal with a
  `clip-path: path(evenodd, …)` HOLE wherever a card painted above its node overlaps it
  (`applyPortalClip`, walking `nextElementSibling` view wrappers; `wrapperCard` finds `.ff-node`
  by DESCENDANT search — a React mount div sits between the wrapper and the card): the hole
  reveals the covering card beneath the layer AND is click-through, so looks and hit-testing both
  interleave. Untransformed content → canvas hit-testing true at any zoom, fixed popups land at
  the viewer; pointer events are stopPropagation-ed so the canvas never pans/zooms/menus over the
  preview — **right-click on the preview reaches the viewer's own context menu** (belt-and-braces:
  `installContextMenu` also skips the node menu when the target is mounted preview content; the
  empty placeholder box still gets the node menu). Resizing uses a custom `.ff-node-preview-grip`
  in the portal (the native CSS handle would sit under it); it writes the host's layout size
  (screen deltas ÷ zoom) and the component's ResizeObserver persists it.
  `FlowEditor.setZoom(k)`/`getZoom()` are public for tests. **Run feedback**: while a run in
  progress still has the node ahead of it (`ExecutionController.inlinePreviewPending` — part of the
  run set, neither completed nor errored; reached via `isInlinePreviewPending` on the callbacks +
  bridge), an EMPTY preview shows `ui.loader()` instead of the "Run the flow" hint
  (`data-empty="loading"`, `data-loading` on the placeholder — a fresh full run clears the captured
  value, which used to read as a blank box), and a KEPT (stale) preview gets a
  `ui.setUpdateIndicator` "Recalculating..." overlay on the portal; both resolve on the node's
  completion re-render. One live DOM root cannot be in two places: whoever hosts it stamps
  `data-ff-inline-hosted` on the root (`INLINE_HOSTED_DATA_KEY`; the controller stamps at
  `node-complete` *before* any panel build, `syncInlinePreviewOwnership`; the portal claims on
  mount, releases on unmount — toggle-off, collapse, node removal), and `buildPreview` renders a
  **note** instead of stealing a claimed root. **Graphics outputs** (e.g. Chem's Gasteiger Partial
  Charges — `#output: graphics`) are data (SVG markup / base64 PNG), not a live object:
  `inlinePreviewRoot` builds an element via the shared `graphicsElement` (value-inspector), cached
  per captured summary in a `WeakMap` so re-renders re-attach the same element; no ownership
  handoff — the bottom panel keeps its own copy. Toggling fires `onInlinePreviewToggled` BEFORE the
  re-render so the view re-stamps ownership and `OutputPreviewPanel.refresh()`es a panel currently
  showing that node. Layout estimates (`estimateNodeWidth/Height`) include the preview, and
  `.ff-node[data-inline-preview="true"]` lifts the 280px card cap.
  Tests: [tests/inline-preview-tests.ts](src/tests/inline-preview-tests.ts).

### Node icons and file titles ([rete/node-icons.ts](src/rete/node-icons.ts))

Every card and collapsed pill shows an icon left of its title (`nodeIconSpec` → `buildNodeIcon`, mounted by a ref
callback in node-component and rebuilt only when `nodeIconKey` changes). Platform things get the platform's own
icon: a file by its type (`ObjectHandler.renderIcon` of `DG.FileInfo.fromString(name)`, the Files tab's icon), a
viewer (`DG.WidgetDescriptor.createIcon`, drawn 18px since the sprite is padded; a class the platform doesn't
define falls back to the package's `meta.icon`, then a chart glyph), a script or query (`renderIcon` of the
func). The rest: `FUNC_ICONS` by function name, then chem/bio, then the toolbox's `SECTION_ICONS` by the node's
`dgCategory` (set by `FuncNode`); inputs and constants by value type. `estimateNodeWidth` includes the icon.
Open File is titled with the file name alone (`fileNameOf`), on drop, import and after a run
(`refreshOpenFileTitle`, which restamps only `isStampedFileTitle` labels); `deserializeFlow` shortens the older
`Open File: <file>` stamp when it names the node's own file.

### Function Nodes ([rete/nodes/func-node.ts](src/rete/nodes/func-node.ts))

`FuncNode` is built dynamically per `DG.Func`. Header uses `func.friendlyName` (split by `|`, last segment). Color comes from `ROLE_COLORS` map. Generates `await grok.functions.call('Pkg:funcName', {...})`. **Function wrappers** (`FUNC_WRAPPERS` in [utils/func-input-overrides.ts](src/utils/func-input-overrides.ts), `{[nqName]: {inputs, mapInputs}}`) reshape an awkward signature into Flow-friendly node inputs: the node (sockets, pass-throughs, seeds, `requiredInputs`, panel, suggestion matching/auto-wiring) is built from the wrapper's `inputs` — turned into real `DG.Property`s by `wrapperProperties` (`nullable: false` unless `optional`, else the base Property defaults nullable and would kill the "Needs input" gate) — while the graph compiler runs the resolved input expressions through `mapInputs` into `CompiledStep.callInputs`, which both script emitters pass to `grok.functions.call` (`step.inputs` stays keyed by the exposed slots for pass-through/stash resolution). Registered: `core:AppendTables` (`tables: dataframe_list` is unwirable) exposes `table1`/`table2` → `tables: [table1, table2]`. Wrapped nodes have **no creation-script equivalent** (the creation emitter warns and skips them). **Hidden inputs** (`HIDDEN_FUNC_INPUTS` in [utils/func-input-overrides.ts](src/utils/func-input-overrides.ts), `{[nqName]: {[inputName]: true}}` — e.g. AddNewColumn's `subscribeOnChanges`/`errorBehavior`) are read onto `node.hiddenInputs` and hidden **visually only**: the node component skips their (unconnected) socket rows + pass-throughs and the property panel skips their editor rows, but the slot, seeded value, compilation, and creation-script import/emit stay untouched — data-sync scripts legitimately carry `subscribeOnChanges = true` and must round-trip. Only hide inputs with a declared default. Primitive inputs seed `inputValues` with the **declared default** — `getParamDefault(prop)` = `defaultValue ?? initialValue`, read defensively, with one pair of wrapping quotes stripped (`unquoteDefault` — annotation defaults arrive double-encoded like `"'inner'"`), string-encoded bools/numbers coerced to their declared type (`'false'` must not compile to `true`) — else the type's zero value. At compile time an **untouched optional scalar** (blank string / null on an input the func declares optional) is **omitted from the call** so the function's own default applies — passing `''` where the default is null changes behavior (OpenFile forwards ANY non-null `sheetName` to the importer as a second argument, crashing one-arg importers: "importSdf 1 input parameters, 2 passed"); additionally OpenFile's `sheetName` is only ever emitted for `.xlsx` paths. In the panel, every DG input is initialized from the stored value via the guarded `stringValue` setter (`PropertyPanel.initInputValue`) because `ui.input.forProperty` / the `value` init option don't reliably load the editor.

#### Writing a Flow-friendly function — metadata traps

Learned the hard way while building the phase catalogs; every one of these fails at publish time or silently produces the wrong parameter.

- **A column output must not declare a `semType`** unless it also declares `{action: join(...)}`. The platform's output handler builds its frame only for a column WITH an action, then does `for (var column in df?.columns)` to stamp the semType — iterating null and throwing on every call (`xamgle/lib/src/features/functions/functions.dart`). Tag the column in code instead; the declared output semType only exists to stamp it.
- **`options.type` on a column parameter is not a filter unless `type: 'column'` is also declared.** `@param({options: {type: 'numerical'}})` generates `numerical concentrationCol` — the parameter's own type — turning a column slot into a plain value. Always pair it with `@param({type: 'column', ...})`.
- **No `;` or `{` in a `description`.** `;` separates options, so everything after one is parsed as a bogus option of its own.
- **Never spell an `input:` / `name:` annotation inside a code comment in `package.ts`.** The server scans that file for those lines and tries to parse the comment as a real parameter; a `numerical` in prose is enough to reject the whole package with `Wrong parameter type`.
- **`choices` must be a literal array.** The generator only reads literals: an enum reference emits `["dynamic","dynamic"]`, anything else emits nothing, and an empty `choices:` makes the server reject the package with `RangeError: Value not in range: 1`.
- **`initialValue`, not the TypeScript default,** is what the generator emits as `= <value>`.
- **A `column_list` output has no detached form** — returning `DG.Column[]` makes the result handler throw on `ColumnList.iterator`. Return a `dataframe` of the created columns instead.
- **A column parameter defaults to nullable**, which reads as optional and lets a half-configured node run. Say `nullable: false` on every one the implementation actually dereferences.
- **A `dataframe` parameter is nullable by default too.** The `leadingTableColumn` override in `FuncNode` only force-requires a leading (dataframe, **column**) pair — a (dataframe, **string**) function like a row filter falls through, and its table lands outside `requiredInputs`, so an unwired node reads as runnable. Say `nullable: false` on it.
- **`//friendlyName:` does not survive publishing.** Verified against a live stand: Flow's own `readUploadedFile` registers with `friendlyName == name`, and so does every function declared here. Don't count on it for the node title — `getFuncDisplayName` humanizes a camelCase name instead (`filterRows` → `Filter Rows`), the same treatment `getParamDisplayName` gives parameters.
- **A script's name falls back to its filename**, so a `foo.py` with `#name: Foo` and a sibling `foo.md` collide, and the server silently renames one to `Foo_1`. Verify an nqName against the live catalog before allowlisting it.

#### Pass-Through Outputs

Every func node automatically gets **pass-through output slots** mirroring each input. They solve the execution-ordering problem for mutating functions:

- **Problem**: `addNewColumn(table)` and `doSomething(table)` both consume the same table — topological sort can't determine order without an edge between them.
- **Solution**: Connect `addNewColumn`'s pass-through output to `doSomething`'s input. Compiler treats the pass-through edge as an ordering edge only.
- **Encoding**: Pass-through output keys are `<inputName>__pt`. The visible label is the input's display caption plus an arrow (`Table →`) — an anonymous `→` made users hunt for where the table exits. A pass-through row renders exactly when its input row does (see "Slot visibility" below) — a hide-by-wiring experiment was rejected in favor of the type-based default + per-node checkboxes. `FuncNode.passthroughInputName(key)` extracts the original input name. `node.passthroughCount` records how many pass-through slots are at the start of the outputs map.
- **Compile**: `graph-compiler.ts` resolves a pass-through output to the same expression as the corresponding input — no new variable is generated.
- **Visual**: dashed border on the socket, faded italic label.

#### Slot Visibility (default-hidden primitive inputs)

Primitive-typed input rows (`isPrimitiveSlotType` in [types/type-map.ts](src/types/type-map.ts):
string/int/double/num/bool/datetime/bigint/qnum) and their pass-throughs are **hidden on the card by
default** — they're edited in the context panel. Structural inputs (dataframe, column, column_list,
file, lists, …) and every real output always render. The single predicate is `hiddenSocketRow`
([scheme.ts](src/rete/scheme.ts)), shared by the node component, `estimateNodeHeight`, and the
connection-endpoint refresh — a **wired** slot always renders so the connection keeps its endpoint
(same rule as `HIDDEN_FUNC_INPUTS`/`PANEL_ONLY_FUNC_INPUTS`, which stay force-hidden and are NOT
listed in the menu). Per-node overrides: the node context menu's **"Shown inputs"** checkbox submenu
calls `FlowEditor.setInputShown`, which stores only deviations from the type default in
`node.properties['shownSlots']` (`{name: boolean}`) — living in `properties` so save/load, duplicate,
and copy-paste carry it for free; the creation script (code, not layout) does not. Checking an input
shows its row **and** its pass-through; the data layer (slot, seeded value, compile, import/emit,
`requiredInputs`, suggestions/auto-connect) is never affected by visibility — a drop-on-node
auto-connect can legally land on a hidden input, which then renders because it's wired. An expanded
card with hidden *toggleable* inputs (force-hidden keys don't count) shows a **⋯ indicator** below
the input rows (`tid('node-more-inputs')`, tooltip via `ui.tooltip.bind`) that pops the same
checkboxes (`FlowEditor.showShownInputsMenu`, reached through the editor bridge).

## Execution-Ordering ("order") Edges

A second, **data-free** connection type that expresses pure run-order — "node1 (and everything before it) must run before node2" — so users don't have to rely on vertical node position. Where pass-throughs are func-specific and tied to a data input, order edges work between **any** two nodes.

- **Ports**: `createNode` appends one **exec-in** (`__exec_in`, accepts many predecessors via `multipleConnections`) and one **exec-out** (`__exec_out`) of socket type `order` to *every* node — defined in [scheme.ts](src/rete/scheme.ts) (`EXEC_IN_KEY` / `EXEC_OUT_KEY` / `ORDER_SOCKET_TYPE` / `isExecKey`). They render as gray squares at the node's **top corners** (KNIME flow-variable style); the data-port rows exclude them. **Visibility**: the squares are always in the DOM (edges must keep their endpoints — hidden via `opacity`, never `display:none`) but only *visible* when the node's exec row is **wired** (`data-wired`, recomputed on every node re-render via `editorBridge.isSocketConnected`), the **node is hovered**, or an **order drag is in progress** — `beginConnectHints` adds `.ff-connecting-order` to the container when the picked socket is an exec port (so the source square can't vanish mid-drag and every target square is visible), removed in `endConnectHints`. Invisible squares also drop `pointer-events`, so a click near the title corners can't silently start an order drag. Tooltips are plain-language ("Run order: drag a wire from here to another node's order square…"), not just "order".
- **Type isolation**: `areTypesCompatible` returns `false` whenever either side is `order` (checked *before* the `dynamic`/`object` wildcards), so a data port can never connect to an exec port and vice-versa.
- **Topological sort**: zero changes — the sort already works at the node level over `getConnections()`, so an order edge is just another dependency. Vertical position (`y`) degrades to a tiebreaker between genuinely-unordered nodes.
- **Compiler**: ignores exec ports — every port-iterating loop in `graph-compiler.ts` filters `isExecKey`, so order edges produce no variable, no data, and never leak `__exec*` into the output.
- **Layout**: **Clean Layout** (`FlowEditor.autoLayout`) **includes** order edges — it recomputes layers from scratch with `computeLayers`, so an order edge is just another forward dependency: the "after" node lands in a higher layer (further right) and explicit run-order shapes the layout left-to-right. The **importer** is the one exception: it reuses a *stale incremental* layer map (a `Select Table` was assigned layer 0 at creation, before its producer's `SetVar` existed), so feeding order edges to that map would draw a backward wire — the importer therefore **excludes** them (the `order` flag on `BuiltConnection`) and keeps its `orderedComponents` producer-above-consumer banding, with the order edge drawn as a diagonal between bands. (Click Clean Layout after import to re-flow it left-to-right.)
- **Visual**: static gray dotted edge (no data-flow march); `FlowEditor.tagConnectionElement` stamps `data-order="true"`, CSS does the rest.
- **Serialization**: free — order edges use the existing connection schema (`sourceOutput: __exec_out`, `targetInput: __exec_in`).

## Function Filtering ([rete/node-factory.ts](src/rete/node-factory.ts))

The catalog is **allowlist-based** (`shouldIncludeFunc`): a function enters only when **any** holds — **`meta.includeInFlow: true`** declared on the function (the author opt-in; meta surfaces as `func.options.includeInFlow`, honoured as boolean or string); it is a **saved flow** (`isWorkflowFunc`) or a **query** (`DG.DataQuery`, except from a `DEV_TEST_PACKAGES` package — Dbtests alone ships ~290 test queries) — user artifacts included by kind, with their own toolbox panes; or its `nqName` ∈ [`INCLUDED_FUNC_NQNAMES`](src/rete/included-funcs.ts), the curated, hand-editable include list (~264 package/core functions). **`meta.includeInFlow: false` opts out unconditionally** (checked first, wins over the list — Flow's own `openCreationScriptFlowDialog` uses it). A zero-signature func (no inputs and no outputs) is skipped regardless. The list was frozen on 2026-07-20 from the catalog the previous deny pipeline (structural + role/tag rules + a denylist, ~2,357 → ~285) produced on a live server — see [docs/func-catalog-snapshot.md](docs/func-catalog-snapshot.md) for how that shape was derived. **For a function you own, prefer declaring `meta.includeInFlow: true` in its own metadata over editing the list.** New user-authored scripts need the meta tag to appear (saved flows and queries don't).

`registerBuiltinNodes()` populates the `FACTORIES` map with all built-in types. `registerAllFunctions()` discovers DG functions via `DG.Func.find({})` and registers a per-func factory under name `DG Functions/<role>/<funcName>` (or `DG Functions/<role>/<pkg>:<funcName>` on collision). It ends with `registerVariableFuncs()`: **SetVar / GetVar are force-registered** (via `ensureFuncNodeType`) even though the primitive-only rule excludes them from the catalog scan — every imported creation script terminates in SetVar nodes and Flow treats SetVar as an output, so a saved `.flow` containing them must deserialize without a prior import having registered them as a side effect. `ensureFuncNodeType` finds a func's registered twin by **entity id**, falling back to the qualified name only when a side has none (core funcs): the qualified name ignores namespaces, so a fresh `DG.Script` named like a saved script in a space would otherwise get that script's node type.

`createNode(typeName)` looks up the factory and stamps `dgTypeName` on the new instance — this is what the serializer persists.

## Flow-native data operations ([ops/data-ops.ts](src/ops/data-ops.ts))

The row/column/aggregation verbs a pipeline needs, written because the platform
originals cannot be wired on a canvas.

**Why they exist.** `core:FilterRows`, `SelectRows`, `DeleteRows`, `ExtractRows`,
`Subset`, `DeleteColumns`, `TagColumns` and `selectCols` all take a
**`TableRowFilterCall` / `ColFilterCall`** — a nested *function call* describing the
predicate (`ddt/lib/src/functions/rows_predicates.dart`). That type has no editor, no
socket anything can produce, and no useful default, which is why the whole family sits
commented out in [included-funcs.ts](src/rete/included-funcs.ts). `core:Aggregate` is
the same problem one level up (`List<GroupAggregation>` / `List<TableJoin>` /
`List<FieldPredicate>`), and `core:Unpivot` takes bare `string_list`s where a column
picker belongs.

The replacements take **primitives only**: a table, real `column`/`column_list` slots
(which get the column picker for free), literal `choices`, and a condition as a plain
string edited with the platform's own formula editor. Nothing here reimplements an
engine — conditions are evaluated by `core:AddNewColumn`, aggregation is
`DataFrame.groupBy`, unpivot delegates to `core:Unpivot`.

| Node | Signature | Notes |
|---|---|---|
| Filter Rows | `(table, condition) → dataframe` | rows matching the condition (core's `Subset`, row half) |
| Delete Rows | `(table, condition) → dataframe` | the exact complement |
| Extract Rows | `(table, condition, columns?) → dataframe` | rows **and** columns — core's `Subset` in full; blank `columns` keeps them all |
| Select Rows | `(table, condition, clearSelection) → dataframe` | sets `table.selection`, passes the table on |
| Filter Random Rows | `(table, count, seed) → dataframe` | reproducible sample as a new table |
| Select Random Rows | `(table, count, seed, clearSelection) → dataframe` | the selection counterpart |
| Delete Columns | `(table, columns) → dataframe` | refuses to leave the table with none |
| Tag Table | `(table, tag, value) → dataframe` | a tag on the table itself (what a later reader keys on: a package's ribbon action) |
| Tag Columns | `(table, columns, tag, value) → dataframe` | tags are column metadata — the mutation IS the result |
| Expression To Column | `(table, expression, name, type) → column` | `AddNewColumn` with the inline formula editor and no reactivity plumbing |
| Aggregate | `(table, groupByColumns, aggregations, pivotColumns?) → dataframe` | a pivot column turns the group-by into a pivot table — also findable as "pivot" |
| Unpivot | `(table, copyColumns, mergeColumns, categoryColumnName, valueColumnName) → dataframe` | wide → long |

Design rules these follow, all of them learned from the originals:

- **Everything returns a NEW table.** Core's are in-place because they drive a grid;
  a pipeline step whose result is "the input, but different now" gives the canvas
  nothing to wire onward and makes a re-run non-idempotent. The two exceptions are
  Select Rows / Select Random Rows (selection is table state) and Tag Columns (so is a
  tag) — they hand the same table back.
- **Conditions run through `core:AddNewColumn` with `aux.addColumn = false`** — the
  flag its own `applyFormula` path uses to compute a formula column without appending
  it (`ColumnFunctionsUtils.AddColumnAuxParam`). The user's table is never touched and
  the expression grammar is exactly what the editor autocompletes. The column is
  computed as **`auto`, never `bool`**: asking for `bool` *coerces*, so `${score} + 1`
  would come back as a column of nulls and silently match nothing; inferring the type
  is what lets the type check refuse a non-condition.
- **Sampling is seeded** (mulberry32, `randomIndices`). `Math.random` would make a node
  return different rows on every re-run, which breaks invalidation — a node re-runs and
  its downstream no longer agrees with it.
- **Declared in `src/package.ts` as one-line delegates.** The server scans a fixed file
  list for annotations (`src/package.ts`, `detectors.ts`, `package-test.ts`,
  `package.g.ts` — `packages_service.dart`), so a separate module registers nothing.
  Bodies live in `ops/data-ops.ts`.
- `meta.includeInFlow: true` on each, so no allowlist entry is needed, and their
  signatures route them to the right browser category on their own.

### Expression editor ([panel/editors/expression-editor.ts](src/panel/editors/expression-editor.ts))

The `condition` / `expression` parameters above — **and `core:AddNewColumn`'s own
`expression`** — are edited with the **Add New Column editor**, mounted inline. Core already reuses it as a *property* editor — every Dart
viewer's `filter` property opens it through `PropertyViewFormulaEditor`
(`xamgle/property_grid/editors`), flagged `aux.filterFormulaEditor` so it drops the
name/type inputs, validates as `bool` and never appends a column. This is the same
mechanism, reactive instead of behind an ellipsis button.

- PowerPack exposes it as **`PowerPack:expressionEditorWidget(call)`**: an
  `AddNewColumn` `FuncCall` in, a `DG.Widget` out. Two aux flags drive it —
  `expressionEditorOnly` (no Apply button, no preview, publish the debounced text back
  onto `call.expression`) and `filterFormulaEditor` (constrain to a boolean formula).
  The host reads edits through `call.inputParams['expression'].onChanged`.
- **The table gates it.** Until one is available the parameter is an ordinary, still
  *editable* string input with the reason spelled out — a flow loaded from disk must be
  readable and fixable without running anything. Unconnected and
  connected-but-uncomputed are different messages; the second offers a **Load it**
  action running the same slice the column picker uses. The table is only ever *read*
  from what was already captured; computing on a panel render is never allowed.
- Absent PowerPack → the plain input. That is the only dependency, and it degrades to a
  state the editor already has.
- **A custom editor beats the pencil.** `AddNewColumn:expression` used to be an
  `EDITOR_SHORTCUT_INPUTS` entry (an inline pencil opening the function's dialog); the
  panel branches to a custom editor *before* it builds the DG input those options hang
  off, so the two cannot coexist — the entry was removed rather than left dead. The
  affordance survives as the widget's own "Edit in dialog", and the pane's "Open editor"
  header button is unaffected (`EXPLICITLY_SUPPORTED_EDITABLE_FUNCTIONS`).
- **Formula mode uses the panel's 90px label column** (label beside the field, +8px gap —
  what a DG input leaves between its label and editor), so the row lines up with the
  plain-input fallback and with the ordinary inputs under it. Verified by measurement in
  the harness, not by eye.
- **Validity is asynchronous, and the editor is where it is decided.** Whether a formula
  is a *condition* can only be answered by EVALUATING it (the platform infers a formula's
  type from its result), so PowerPack computes it on its preview frame and publishes each
  verdict on the widget's own root — `data-expression-error` plus an
  `expression-validated` event. That DOM channel is the only one that survives the
  package crossing: a widget arrives here as a fresh JS wrapper around the same Dart
  handle, so a field set on the PowerPack side is simply not there. The host caches the
  verdict per node (a `WeakMap`, never `node.properties` — those serialize) and
  `expressionRequirements(param)` turns it into a `FUNC_NODE_VALIDATORS` entry, so an
  arithmetic condition blocks the node instead of failing mid-run.
  - It **fails open** on anything it hasn't verified — no verdict, or a verdict for text
    the user has since edited. A verdict needs the upstream table, which only an open
    panel has; failing closed would make a flow loaded from disk permanently unrunnable.
    (The opposite choice from the MPO mapper, which fails closed — there, running with an
    unverified mapping produces a wrong NUMBER rather than a clear error.)
  - A verdict that matches the previous one must NOT report a parameter edit. Every mount
    validates, so treating the first clean answer as a change made merely opening the
    panel an edit — which invalidated downstream results and rebuilt the panel, and that
    rebuild is what destroyed the `FuncCall` behind an open "Edit in dialog".

**Never rebuild the context panel under an open modal** (`PropertyPanel.refreshShownNode`
skips while any `.d4-dialog` exists). A dialog launched from the panel — this editor's
"Edit in dialog", the function editor — holds live objects the rebuild throws away; the
user then edits, presses OK, and their work lands in a call nothing is listening to. Same
family as the `d4-before-run-action` race the func-editor launcher holds autorun for.

The "Edit in dialog" child shares the **same FuncCall**, so it sees `expressionEditorOnly`
too — but a dialog HAS a preview grid and must build it (`isWidgetExpressionEditor` in
PowerPack draws that line). Its OK publishes the formula back onto the call rather than
appending a column. The whole round-trip is driven end-to-end by the scratchpad harness
`flow-dialog-scenarios.js` (focus survives typing, the preview follows the formula, OK
reaches the node, a non-boolean condition is refused and clears when fixed).

### Aggregation editor ([panel/editors/aggregation-editor.ts](src/panel/editors/aggregation-editor.ts))

"Which columns, aggregated how" is a **list**, the one shape a function signature cannot
express with primitives — which is exactly why `core:Aggregate` takes
`List<GroupAggregation>`. Stored as a JSON string, edited as rows of two combos: an
aggregation and a column, both picked, never typed. The column choices are filtered by
what the aggregation can consume (no averaging a string column), and `count` drops the
column combo entirely because it counts rows. Same blocked-state contract as the MPO
column mapper: with no table it renders a notice, not a row of empty combos, and keeps
the stored list readable as text. A row whose column is still blank survives pruning
— that is an unfinished row, not a stale reference, and dropping it made the Add
button look broken.

Readiness is a `FUNC_NODE_VALIDATORS` entry (`Flow:aggregate`): the generic
required-input check only sees whether the string is blank, and
`[{type:'avg',column:''}]` is not blank while still saying nothing. It **guards on the
connection first** — a validator reading `inputValues` alone would flag a slot fed by a
wire. Nothing similar is needed for `unpivot` / `deleteColumns` / `tagColumns`:
`nullable: false` puts those in `FuncNode.requiredInputs`, which already knows about
wiring.

### Custom editor context

`CustomEditorContext` (in [utils/func-input-overrides.ts](src/utils/func-input-overrides.ts))
gained `table(param)`, `isConnected(param)` and `produceTable(param)` alongside the
existing `columns` / `inputValue` / `watch`. `table` and `columns` are **captured-only**
reads (`ExecutionController.cloneForNode`) under the standing rule that a panel render
never starts work; `produceTable` is the explicit-action counterpart
(`produceTableForNode`, the column picker's slice run) and may only be called from a
user gesture. `CustomInputEditor` gained an optional `detach()`, run by the panel
before it throws the editors away (`showNode` / `clear`) — without it a hosted widget's
subscription outlives the element it was feeding.

### Editor annotation (`{inputEditor: Package:func}`) — [panel/editors/annotated-editor.ts](src/panel/editors/annotated-editor.ts)

Any function input may name an editor function in its options: `//input: list<string> groups {nullable: true;
inputEditor: Pkg:groupsEditor}`. The annotation is Flow's alone, so the platform's run dialog keeps the plain input for
the type. **Never `editor`**: the platform already reads `{editor: Pkg:func}` on a parameter (`FuncParamOptions.Editor`,
`addParametersToDialog`): the parameter's value becomes a call of that function, whose inputs the run dialog adds as
fields, and a creation script prints the call as `[object Object]` (Flow 1.0 used `editor` and hit exactly that once a
flow carried it in its header). `customEditorFor` falls back to it after the
registered `CUSTOM_FUNC_INPUT_EDITORS`. The editor function returns a `DG.InputBase`; its own inputs are matched
**by name** to the other parameters of the call and get their values (see "Options that read other parameters"
below), tables through `ctx.table` (captured only). Until the tables are captured the row is a notice with **Run
up to here** (`ctx.produceTable`, a user gesture); an unwired table input asks to connect it; a required
(non-nullable) scalar input still blank is named ("Set Project first", by the flow input's title through
`ctx.inputLabel`) instead of calling the function; an unknown editor says it isn't registered. A list parameter
stores the input's `value` (the array itself, since items may hold commas); any other type its `stringValue`.
Setting the value the editor already shows is a no-op: syncing it back from inside the editor's own change event
made the platform throw "Cannot fire new event".

**An input node's own editor.** String, String List and Property Inputs carry an `inputEditor` qualifier (panel row
**Editor**, committed on Enter/blur and checked by `checkFuncRef`: the function must exist and return an input).
It rides the emitted header (`{inputEditor: <nqName>}`), so a flow used as a step in another flow carries it to the
inputs wired into it, and a Property Input adopts it from the parameter it mimics. With no function input that
declares an editor to defer to, `FlowEditor.wiredEditor` builds the node's own, bound in the flow: the editor
function's inputs take the flow's other inputs by parameter name. Picker inputs whose list depends only on another
flow input (a project) work this way without running anything.
**A flow input wired into an annotated input** (`source.node.dgNodeType === 'input'`) is edited in the
FUNCTION node's panel with that editor, instead of the "connected" row: `createCustomInputRow(..., valueHost)`
writes the value into the input node's `defaultValue`, rebuilds its card editor and reports params-changed on
the INPUT node — it and its downstream go stale; with autorun off nothing reruns until Run / Run from here.
Such a value is a list, so `string_list` inputs accept an array value (`resolveInputValue`,
`stringListToArrayLiteral`, the card shows it joined), and a list default never rides the header (the
platform reads none); the prepared call gets it from `configuredInputValues`.
**The input node shows that editor too**, on its card and in its own panel's Value row (any input node, any
function input with an editor, registered or annotated): `FlowEditor.wiredEditor(nodeId)` (on the bridge) finds the
first function input it feeds that has one and builds the function node's context (its captured tables through the
view's `getUpstreamTable` / `runUpstreamNode` callbacks); `buildWiredEditor` in input-values.ts stores the value in
the input node and, on the card, puts the editor in a resizable `ff-editor-box` (`resizableBox`, shared with the helm
box): `INLINE_EDITOR_WIDTH` (440) wide and as tall as the editor, wider if the editor needs it (measured from the
box's scroll size as the editor builds), until the user drags the handle, which stores `editorSize`. **A side whose
overflow after a growth is at least as large as the growth follows the box** (a 100%-wide part beside another, a part
in percent; at a fractional zoom the overflow wobbles by a pixel, which is how the boxes once grew forever): it goes
back to its size before that growth and stops following. A side also stops after `MAX_FIT_STEPS` growths and never
grows past the box's CSS max size. A (dis)connection rebuilds the source input node's editor; what an editor reads
changing rebuilds it: `WiredEditor.deps` (the other parameters' values and captured tables) against what it was
built from (`InputValueEditor.stale`, `sameDeps`), checked by `refreshWiredEditors` after a run and, debounced
(`DEPENDENT_REFRESH_MS`), after every params-changed and wire change (`scheduleDependentEditorsRefresh`); an edit
in the function's panel syncs the card (`notifyNodeParamsChanged`), never rebuilds it, and a rebuild is no edit.

### Options that read other parameters — [utils/param-context.ts](src/utils/param-context.ts)

Choices that depend on another parameter (`Query("… WHERE level1 = @level1")`, `Pkg:f(level1)`), suggestions
(`{suggestions: Pkg:names}`) and editors read other parameters of the call. Flow binds them **as the platform binds a
choices function**: `FlowEditor.paramHost(inputNodeId, option)` returns the host:
- an input node feeding a function parameter that **declares the option itself** is evaluated in that function's
  call: `funcParamHost`, whose `value(name)` is the function node's input as its call gets it (`funcInputValue`:
  the wired input node's resolved value, a wired node's captured live value through `getLiveValue`, else the value
  set on the node). Choices and suggestions then come from the platform itself, `func.prepare(callValues(host))`
  + `FuncCall.evalParamChoices` / `evalParamSuggestions` (query choices run on the query's connection; the call's
  other parameters bound by name). The function node's own panel uses the same host for its parameters, refilling
  dependent choices when a sibling is edited there.
- otherwise the option is the input node's own and is evaluated **in the flow**: `value(name)` is the flow's input of
  that parameter name. A suggestions function's inputs bind by name; a lone input the flow has no parameter for, or
  the parameter itself, gets the text typed (`bindArgs`, the platform's rule).
Suggestions turn the value field into a typeahead (`ui.typeAhead` with a callback source, `ff-suggestions-input`) on
the card and in the panel; they are read at each keystroke, so nothing is rebuilt for them. String inputs carry a
`suggestions` qualifier (panel row **Suggestions**), adopted by Property Input and emitted into the header, which
the platform's run dialog honors. Choices evaluated in a host whose values they read rebuild with them (`depsOf`).
Choices win over suggestions, as in the platform. A query reference resolved on its own (no host) keeps its SQL's
case: only the `query(` prefix is matched case-insensitively.

## Uploaded Files — local file → node ([utils/uploaded-files.ts](src/utils/uploaded-files.ts))

Dropping a file from the OS onto the canvas adds an **Uploaded File** node — `Flow:readUploadedFile(fileId, fileName)`, a regular package function opted into the catalog via `meta.includeInFlow: true`, so it round-trips through creation scripts and `.flow` with zero special-casing.

- **Unsaved flow**: the bytes live in an in-memory pending registry (`pending:<uuid>` id, 100 MB cap — `MAX_UPLOAD_SIZE`); `readUploadedFile` checks it first, so runs need no server.
- **On save** (entity save, creation-script save, `.flow` export): `persistPendingUploads` uploads each file as a **connection-less `DG.FileInfo`** — bytes land in the server's GUID-addressed blob store (`files/data/{id}`, the same mechanism Compute uses for replayable file inputs) — and rewrites the node's `fileId` to the real id. Registering the FileInfo *entity* needs two datlas fixes in `files_service.dart#saveFileInfo`: the connection null-guard, and `addToUserProject: true` for connection-less files (without the user-project relation the author can't find/share the entity they created). On older servers this degrades to blob-only (replay works, permission sync is skipped with a console warning).
- **Sharing**: `syncFlowFilePermissions(script)` parses the flow body (`uploadedFileIdsFromFlowBody`) and grants read on each file entity to the script's view/edit grantees. It runs **globally** from the `flowShareSync` **autostart** function in `package.ts` (subscribed to `grok.events.onEntityShared`, js-api exposure of `d4-entity-shared`) — so sharing a flow from Browse with no Flow view open still syncs — and after every save from the editor. A sharer without rights on someone else's file gets a per-file warning, the rest still grant.
- **Drop routing**: while the Flow view is active, `grok.events.onFileDragEnter` (js-api exposure of `d4-file-drag-enter`) is `preventDefault`-ed, which suppresses the platform's "drop to open" overlay so the canvas `drop` handler receives `dataTransfer.files`.
- **Parsing**: CSV/TSV/TXT natively, `.d42` via `DataFrame.fromByteArray`, everything else through registered `file-handler` functions (xlsx, sdf, …); multi-table files yield their first table. Importers are discovered with the platform's own matching — `DG.Func.find({meta: {role: 'file-handler'}})`, which resolves the kebab-case name against tag OR camelCased role (`fileHandler` is what packages actually register); `find({tags: ['file-handler']})` finds none of them. Server files never come through here — the Open File node's `OpenFile(fullPath)` runs the full platform handler stack for any extension (tested with sdf).

## Type System (`types/type-map.ts`)

- `DG_TYPE_MAP`: DG type string → `{slotType, color}`. The slot color paints the socket chip's letter + ring. The seven column-data types (bool/string/int/bigint/qnum/datetime/double) mirror core's `Color.typeColors` (categorical palette indices 0–6, color.dart:336) so socket letter+color pairs match the Column Manager.
- `getSlotLetter(dgType)`: the single letter inside a socket chip — Column Manager style (`col.type.substring(0, 1)`, column_grid.dart:892), with overrides `dataframe → t` and `dynamic`/`object → ?`; unknown types get their first letter and the gray fallback color.
- `categoricalColor(i)` + `CAT` (hue-name → index): node identity colors are picked **from the platform's categorical palette** (`DG.Color.categoricalPalette` — the colors users see on every categorical coloring across Datagrok), cached on first use with core's Standard `category20` list as the fallback. All the tables below and the builtin `COLOR_*` constants in `rete/nodes/*` resolve through it — never hardcode a node hue.
- `FUNC_NAME_COLORS`: per-function title-bar color, keyed by simple function name (case-insensitive). `getNodeColors(role, funcName, category?)` checks this **first** (e.g. `SetVar` → palette red, `GetVar` → palette light red). Add an entry to pin any function.
- `ROLE_COLORS`: DG role → title-bar color (white body always).
- `CATEGORY_COLORS`: task-category → title-bar color (incl. **Cheminformatics** pink / **Bioinformatics** deep-purple), the **fallback after role** so the role-less majority (JoinTables, AddNewColumn, chem properties, …) is colored by what it does instead of all gray. `FuncNode` computes the category as `domainCategory(pkg, inputTypes) ?? categorizeBySignature(...)` (same routing as the browser's `categorizeFunc`) and passes it to `getNodeColors`. Precedence: func-name → role → category → default gray.
- `CHEMINFORMATICS_PACKAGES` / `BIOINFORMATICS_PACKAGES` + `domainSection(pkg)` / `domainCategory(pkg, inputTypes)` / `isDomainOperation(inputTypes)`: the by-package domain routing (gated to operations that consume data), shared by node coloring and the toolbox grouping.
- `pastelize(hex, ratio = TITLE_WHITE_RATIO)`: mixes an identity color 60% toward white. **All color tables keep the vivid hue** (`node.color` stays vivid — minimap, tests); only the rendered title bar (`node-component.tsx`) paints the pastel. The four CSS fallback stripes in `funcflow.css` are pre-computed pastels of the same hues — keep them in sync if the ratio changes.
- `areTypesCompatible(out, in)`: source-of-truth for connection validity. Used by `TypedSocket.isCompatibleWith`. Permissive for `dynamic` and `object`; explicit pairs for `int↔double↔num` and `list↔string_list`.

`TypedSocket` ([rete/sockets.ts](src/rete/sockets.ts)) is one-instance-per-DG-type (cached), so reference equality holds. Its `isCompatibleWith` method is consulted at connection-pick time by `ClassicFlow.canMakeConnection`, which rejects incompatible drops before they enter the editor's data layer.

## Script Generation

Pipeline ([compiler/](src/compiler)):

1. **Topological sort** — Kahn's algorithm over `editor.getConnections()`, made deterministic and
   layout-aware: **disjoint subgraphs** (weakly connected components) run one after another, ranked by
   their topmost node's `(y, x)` — a path placed above another finishes completely before the lower
   one starts (lower paths may implicitly read what upper ones produced, e.g. a Select Table reading
   a table an upper path opened). **Within** a component, ready nodes are picked top-to-bottom
   (`y`, then `x`, then insertion order). `y` is only a *fallback* ordering — an explicit
   **order edge** (see Execution-Ordering Edges) makes "A before B" a real graph edge, so users aren't
   forced to encode run-order through vertical position.
2. **Compile** — every node becomes a `CompiledStep` with `inputs: Map<key, expr>`, `outputs: Map<key, expr>` (the value expression a downstream connection reads, **not** always a bare variable — see below), `properties`, `inputValues`. Variable names: camelCase of node label + first real output; collisions deduplicated by suffix; a **leading digit or a reserved word is prefixed with `_`** (`uniqueVarName`) since `toCamelCase` keeps digits and makes `class` of a node titled "Class": `let 2xFlow…` and `let class…` are syntax errors. **Multi-output funcs**: `grok.functions.call` returns the value directly for a single-output func but an **object keyed by the declared output names** for a multi-output one — so `outputs`/`outputVarMap` store `<callVar>` for a lone output and `<callVar>.<outputName>` (`propertyAccessor`, bracket-quoted if not an identifier) for each of several. The old `<var>_<key>` scheme referenced variables that were never declared (2nd+ outputs came out `undefined`). The instrumented per-node output summary is keyed by the **slot key** (`"result1": __ff_summarize(<callVar>.result1)`), matching `labelOutgoingConnections`/`__ff_stash`. Func input resolution runs in two passes: ordinary inputs (connections, primitive `inputValues`) first, then unconnected **`column`/`column_list`** `inputValues` — these inline to `table.col('name')` / `[table.col(…), …]`, where the table comes from the node's `properties['columnTables']` association (so column args need no Select Column node; `tableExprForColumnParam`/`columnSelectionExpr`).
3. **Emit** — steps become JS lines; dataframe inputs first; `//input:` / `//output:` headers from properties + qualifiers.

This pipeline targets **JavaScript**. For the alternate **creation-script** target (grok-language cascade, via the platform's own serializer), see **Creation-Script Emit** above — it walks the same topological order but emits `prepare().toString()` lines instead of JS.

### Validation ([compiler/validator.ts](src/compiler/validator.ts))

- Empty graph → warning
- Cycles → error
- Column input without Table input → error
- Disconnected non-input nodes → warning
- Output node with no incoming connection → warning
- Empty / invalid JS-identifier `paramName` → error
- A reserved word as `paramName` (`isReservedName`, utils/naming.ts; the list was found by running each word through
  the platform's script wrapper, strict-mode-only words work) → error. Names the editor derives itself never are one:
  a strip drop falls back to `result` (`uniqueOutputParamName`), a Property Input keeps its name, a SetVar named after
  one is no script output (`setVarAsOutput`). A script that still cannot start rejects the call without a single
  node event: `startCall` then says `Run failed: …` and ends the run
- Duplicate variable name across input/output nodes **and SetVar `variableName`s** (one shared
  namespace — a SetVar doubles as an output) → error

### Input qualifier emission

Compiler reads `node.properties` and emits `{type:..; semType:..; nullable: true; caption: ..; choices: [..]; min:..; max:..; showSlider: true}`. Description appended as `[description]`. Default values inlined as `//input: type name = <value>` — but ONLY when header-safe (`headerSafeDefault`): the platform's ScriptParser (`_validateParamLine`) takes the span from the line's FIRST `{` to its LAST `}` as the options block, with no string-awareness or escaping, so a brace-carrying default (a HELM string) corrupts the whole line — it eats the `{semType: …}` qualifiers and fails validation; every run path goes through `DG.Script.create`, so this broke Run/autorun/save alike. Unsafe defaults (braces, newlines) are omitted from the header; runs still feed them via `configuredInputValues`, only the saved script's dialog prefill is lost.

### Auto Semantic-Type Detection

After every function step, the emitter writes
`if (varName != null) await varName.meta.detectSemanticTypes();`
for each non-pass-through dataframe output (clean *and* instrumented modes).

### Instrumented Mode (`EmitOptions`)

```typescript
interface EmitOptions {
  instrumented?: boolean;     // false = clean script, true = try/catch + events
  runId?: string;             // UUID for this run (required when instrumented)
  enableBreakpoints?: boolean; // emit breakpoint pause code (debug mode)
  haltOnError?: boolean;      // true (default): end the run at the first failure; false: skip only its dependents
}
```

Each step is wrapped in try/catch and fires `funcflow.exec.<runId>` events: `run-start`, `node-start`, `node-complete`, `node-error`, `node-skipped`, `breakpoint-hit`, `run-complete`.

**Guarded steps (#4895, #4828)**: every instrumented step is emitted as `let <decls>;` (kept in body scope —
later steps read them) followed by `__ff_s<i>: if (__ff_ready('<id>', [<direct predecessors in this script>])) {
…step… }`. `__ff_ready` throws when the run was stopped (`__ffAbortedRuns`, set by `stopRun`; a JS call can't be
interrupted, so Stop/close end the run before the NEXT step), and returns false + emits `node-skipped {cause}` when a
predecessor is in `__ff_failed` (failed or skipped, mapped to the root failure — so a skip names that branch's own
failed step). The controller passes `haltOnError: false`: a step's `catch` calls `__ff_fail(id, title, err)`
(records the failure, `console.error`s it with the text, emits `node-error` with `__ff_errText(err)` — platform
failures arrive as raw strings or Dart exceptions, never assume `.message`) and `break`s out of its labeled block, so
nothing after its `try` runs. What runs once a step succeeded (an Output's SetVar calls, a SetVar's registration and
output assignment, semtype detection, the stash) is emitted into a separate `after` list that `guardStep` wraps in its
own try: a failure there fails that step, never the run. A step with no code of its own (a Breakpoint outside Debug)
still gets an empty guard, so a failure passes through it. `run-complete` carries `success: no failures`; the
controller's end-of-run sweep marks only unreached steps downstream of a failure. Dependencies are connections whose source is emitted in the same script (data, pass-through,
order edges); values read through `_ffLive` were captured and never fail. Clean (headless) scripts are unchanged: they
stop at the first failure, which is the function-call contract. Autorun and live runs pass `background: true` — no
balloons; manual runs end with `"X" failed — N steps after it were skipped`. A script that cannot start is always
`console.error`ed and, unless the run is an incremental (preserveState) slice, says `Run failed: …`. Output values are summarized by an inline `__ff_summarize(value, declaredType?)` (DataFrame → row/col + clone, Column → name + 5-element sample, graphics → raw, primitives, etc.).

**Variable hoisting**: when wrapping `let x = ...`, the declaration is hoisted before `try` and only the assignment goes inside, so downstream nodes can reference `x`.

**Dataframe input snapshots (in-place isolation)**: instrumented emission compiles with `CompileOptions.cloneDataframeInputs` — every **connected dataframe input of a func step** is snapshot-cloned before the call (`<snapVar> = __ff_clone(<srcExpr>)`, declared hoisted / assigned inside `try` since a `_ffLive` source can throw). The call args, the pass-through outputs, the `__ff_stash` entries, and inlined `table.col(...)` args (the compiler rewrites the input expression **before** column pass 2) all use the snapshot. Why: many platform functions transform tables **in place**; without the clone they'd mutate the very instance stashed as the *upstream* node's live value — upstream previews would show downstream columns, a shell table picked via Select Table would get modified, and an autorun slice re-run would apply the transform twice (non-idempotent). The mutated snapshot flows on through the passthrough, so downstream sees the transformed table; the upstream capture stays "the state at that node". Clean scripts don't clone (they run once from scratch; platform in-place idiom preserved). Viewers/utilities/SetVar don't clone (non-mutating; SetVar's `value` slot is `dynamic`, and its registered output should be the live final instance).
**Previews and outputs are the instances themselves**: `__ff_summarize` puts the table itself in a dataframe summary's
`clone` field (the name stayed), not a copy — the snapshots above already keep it the state at its node. So a
node's preview, an output tab (`OutputViewsManager.setValue`) and the live registry hold the SAME instance, and a
link made in the flow (below) is visible in all of them.

**Table links** (`core:LinkTables` nodes): an instrumented run links through `grok.data.linkTables` (`linkTablesCall`;
the platform function hands nothing back) and stashes the returned `DG.TableLink` under `LINK_STASH_KEY` in the
node's registry entry. `ExecutionController.links` keeps each link node's latest link: `adoptLinks` (at
run-complete and `stopRun`) detaches the previous one when the node made a new link — every run links fresh
snapshots, so links never accumulate. A stale link node keeps its link (its tables are still shown); deleting the
node (`forgetNode`) or closing the view (`dispose`) detaches it. A clean script still calls `LinkTables`. A
server without the handle (`linkTables` returns nothing) links as before and cannot unlink. The link joins the
instances it is given, so put it last, right before the outputs: a later func step works on its own snapshot.

**In-place / threaded table capture**: when a func node has a dataframe input but **no real *dataframe* output**, the wrapper emits a synthetic entry `'<inputName> (modified)': __ff_summarize(<inputExpr>, 'dataframe')` so the post-execution table is previewable — one per **every** connected dataframe input (a two-table mutator with no output previews both). This covers both a pure in-place mutator (no outputs at all) AND a node whose real output isn't a table but still threads one through its passthrough — e.g. AddNewColumn returns a *column*, yet a viewer / the column picker wired to its `table →` passthrough needs that modified table (it's keyed off `!hasDataframeOutput`, not zero-outputs, so `cloneForNode` finds it).

**SetVar preview**: `SetVar` declares no output, but the instrumented wrapper captures its incoming `value` as a synthetic output keyed by the variable name (`'<varName>': __ff_summarize(<valueExpr>)`), so clicking a SetVar node opens the bottom output panel and renders the stored value by type (table → grid, column → sample, …) — same as any output-bearing node.

**Live-value registry (single-node re-run)**: every instrumented step also stashes its live outputs into a tab-global registry — `__ff_stash('<nodeId>', {<outputKey>: <value>, ...})` (real outputs → their variable, dataframe passthroughs → the threaded post-execution value), keyed by output socket key. **“Rerun this node only”** ([`ExecutionController.rerunNode`](src/execution/execution-controller.ts)) runs a *one-node* slice with `EmitOptions.liveExternalInputs`: `compileGraph(flow, liveBoundary)` resolves any connection whose source is outside the slice to a `_ffLive(nodeId, outputKey)` registry read (defined in the preamble) instead of an in-script variable — so nothing upstream re-executes. It's `preserveState` (other nodes untouched) and opens the node's preview on completion. Gated by `canRerunNode(nodeId)`: a func/viewer/utility node whose required inputs are all satisfied AND every connected input has a captured value (`hasLiveValue`). The registry is cleared on any non-preserve run (fresh full/slice run) and on structural graph change, so stale values never drive a re-run. Menu wiring: `FlowEditorCallbacks.onRerunNode` / `canRerunNode` → `showNodeContextMenu`.

## Execution Visualization

KNIME-inspired live feedback. The script runs in the same browser tab and communicates back via custom events.

### Architecture

- **ExecutionController** ([execution/execution-controller.ts](src/execution/execution-controller.ts)) — orchestrates runs. Subscribes to `funcflow.exec.<runId>`, updates `ExecutionState`, drives `ExecutionVisualizer`, pushes outputs into `OutputPreviewPanel`. Exposes callbacks `onBreakpointHit`, `onRunEnd`, `onNodeStateChanged`. On `node-complete`, besides the pinned-node re-show, an **unpinned** preview is fed the completed node when it is the **sole selected** node — a run (autorun included) of the node the user is looking at opens/updates its preview exactly as clicking it would, no unselect/select round-trip — except a node with its **in-node preview on** (`showRunResult`): a run never pops the panel open for it (the result is already on the node), it only updates a panel already showing that node; the autorun preview restore follows the same rule. The view's `onNodeStateChanged` handler mirrors this for the context panel: `PropertyPanel.updateExecState(nodeId, state)` swaps in the fresh state (focus-guarded rebuild), so the Execution section tracks the run live while the node stays selected.
  - **Run readiness gate**: no run (autorun or manual) executes an **unready** node — one with a missing requirement per `nodeMissingRequirements` (see below) — nor anything downstream of it. `invalidNodes()` returns `{roots, cone}` where `cone = ⋃ sliceDownFrom(root)`; `runnableNodes()` = all nodes − `cone`. The full run (`executeFull`, behind `runInstrumented`/`debugInstrumented`) validates hard errors, then runs `runSet = allNodes − cone` (via `onlyNodeIds`), `warning`-ing which roots it skipped (or `error`-ing when nothing is ready). `runAutorun` prunes `cone` from its slice (or the would-be full set) and skips silently when the result is empty. Pruning the *whole downstream cone* keeps the emitted set closed under ancestors (no surviving step references a dropped one). Note a table-less viewer already emits nothing (`emitViewerStep` returns `[]`), but a table-less **Add Table View** / **Select Column** would emit `addTableView(undefined)` / `undefined.col(...)` and fault — the gate is what stops those.
- **ExecutionState** ([execution/execution-state.ts](src/execution/execution-state.ts)) — per-node status tracking (`idle` / `running` / `completed` / `errored` / `stale`) keyed by string node IDs.
- **ExecutionVisualizer** ([execution/execution-visualizer.ts](src/execution/execution-visualizer.ts)) — sets `node.dgStatus` and calls `flow.updateNode(id)` to re-render. The React Node component reads `dgStatus` and writes it to a `data-status` attribute. CSS does the rest (status circle color, pulse animation, body tint).
- **ValueInspector** ([execution/value-inspector.ts](src/execution/value-inspector.ts)) — runtime-value section in the side panel. DataFrame summaries embed a full `DG.Viewer.grid` preview. **"Add to workspace" (`addWorkspaceButton`, `data-testid="ff-add-to-workspace"`) is overlaid top-right on every rich preview** (dataframe, column, viewer), not only the context-panel meta row: dataframe/column → `grok.shell.addTableView(df.clone())`; viewer → `addViewerToWorkspace` opens a table view over a clone of the viewer's `dataFrame`, recreates the viewer on it (`plot.fromType(type, {})` + `setOptions(getOptions().look)` — a **new** viewer) and docks it `DG.DOCK_TYPE.RIGHT` of the view. On a viewer preview the button sits at `right:32px` (left of the gear) when the gear is present, else `right:6px`. A **column** output previews as a **one-column DataFrame grid**: `__ff_summarize` captures `clone: DG.DataFrame.fromColumns([col.clone()])` and `buildPreview` renders it as a grid (falling back to a small text sample if no clone was captured). **In-place column outputs preview the whole table, scrolled to the produced column**: `__ff_col_summary(col, inputTable, type)` (used by the func wrapper only when the step has **exactly one** connected dataframe input) tests, **by Dart-handle identity** (`.dart ===`, since each wrapper access is a fresh JS object), whether the output column is one of `inputTable`'s columns; if so it adds `tableClone` (a clone of the whole table) + `scrollToColumn` (the name), and `buildPreview` renders the table grid and `grid.scrollToCell(name, 0)` (deferred a frame — the grid isn't attached yet). When a node outputs a column, `buildValuePreviews` **suppresses** the threaded `"<input> (modified)"` passthrough dataframe preview — that table is still captured in the state (the column picker / inspect read it), just not shown, since the column preview (table-scrolled or one-column grid) is the meaningful result. **`buildValuePreviews` renders every renderable output, not just the first**: it collects each `buildPreview` block and, when there is more than one (a multi-output func's two dataframes, or a no-output mutator's several modified input tables), lays them out side by side in a `ui.splitH` with draggable dividers; a lone value fills the panel directly. A **widget/viewer** output keeps the live object (`{type:'widget'|'viewer', value}`, captured by reference during the in-tab run by `__ff_summarize`) and `buildPreview` mounts its `.root` directly; the property-panel meta names the kind (`widget`/`viewer`) instead of `[object Object]`.
- **OutputPreviewPanel** ([execution/output-preview.ts](src/execution/output-preview.ts)) — the bottom output panel, a **real pane of the view**: `FuncFlowView.initUI` mounts `panel.root` as the second item of a `ui.splitV([canvasBox, panel.root], …, true)`, so it is resizable via the splitter divider and can never linger over other views (no `grok.shell.dockManager` involvement — see Rules). The canvas pane is `flex: 1 1 0`; the panel pane is `flex: 0 0 auto`, making its explicit `height` the single source of truth (min/max clamps keep `splitV`'s own resize handling from drifting a minimized strip). Three states (`panelState`): **hidden** (start, and after `clear()` on graph change / new run), **expanded**, **minimized** (slim header strip; **only the caret** at the right edge of the header toggles — a fully clickable header would swallow near-miss clicks aimed at the splitter divider right above it). It is **not closable**: the first renderable output (clicking a completed node, or a run's focus node) expands it; once the user minimizes it the choice is **remembered** — later content updates in place and never pops the panel back up; only an explicit caret click restores it. `onStateChanged` lets the view show the divider only when expanded **and** minimize the overview minimap (`flow.setMinimapCollapsed(true)`) the first time the panel opens (hidden → visible edge only; the two share the bottom corner). Embedded hosts (the creation-script dialog) construct the view with `{outputPanel: false}` → the panel is disabled and never shows; `enableOutputPanel()` re-enables it (Open In Editor). **Re-render is identity-gated**: `showForNode` remembers the last `(nodeId, NodeExecState)` pair and skips rebuilding when both match and the panel is visible — `ExecutionState.setNodeStatus` always builds a fresh state object, so state reference identity IS value identity (re-clicking a node doesn't re-mount its grids; a re-run's new state does rebuild). The cache clears on `clear()`. **Pin** (`ff-output-panel-pin` thumbtack in the header, visible once content exists): pinning freezes the preview on the shown node — `showForNode` ignores other nodes while `pinnedNodeId` is set, and the controller re-shows the pinned node on its `node-complete` (so a pinned chart updates live while the user edits an upstream node with autorun on). The pin survives `clear()` (invalidation / new run); `unpin()` is called when the pinned node is deleted (`forgetNode`) or the graph is replaced (`resetVisuals`). A user unpin (icon click) fires `onUnpinned` — the controller re-shows the single currently-selected node, since re-clicking an already-selected node fires no selection event. **No hide/re-dock while pinned**: invalidation and fresh-run starts skip `clear()` for a pinned preview (the stale content stays — `invalidateDownstream` and `executeInstrumented`'s non-preserve branch both check `pinnedNodeId`); the pinned node's `node-start` overlays `markUpdating()` (a "Recalculating…" `ui.setUpdateIndicator` on the content pane, which is `position: relative` for the `.d4-update-shadow` anchor), and the next render / `node-error` / `run-complete` releases it (`clearUpdating`).

### Visual States (CSS, in [css/funcflow.css](css/funcflow.css))

| State | `.ff-node-status` | `.ff-node` body |
|---|---|---|
| idle | white circle + gray outline | white |
| running | blue, `@keyframes ff-pulse` | light blue |
| completed | green + checkmark via `::after` | white |
| errored | red + `!` via `::after` | light red |
| stale | gray, 65% opacity | light gray |
| skipped | gray with a white bar (`::after`); collapsed cards get a dashed left edge | light gray |

The status circle is part of the title bar; CSS keyframes drive the pulse animation — no JS animation timer needed.

### Execution Modes

- **Run** — instrumented script with live visualization. Breakpoints skipped. A failure skips only its dependents.
- **Stop** (ribbon/menu → `ExecutionController.stop()`, and closing the view via `dispose`) — `stopRun()` marks the
  run aborted; the script ends before its next step; a step that was running is marked "Stopped" (`markStopped`;
  `dispose` skips the visuals). Whoever waits on the run is settled (`settleWaiter`: a `produceTableForNode` slice
  resolves, else `onRunEnd(false)`), and so is the waiter of a run superseded by a new one.
- **Debug** — same as Run but breakpoint nodes pause via `await new Promise(...)` resolved on `funcflow.exec.<runId>.continue`.
- **Run from here** (node context menu, `runDownstream`) — the node and its downstream cone
  (`sliceDownFrom`), grown upstream to the captured boundary (`expandToLiveBoundary`): every other input is
  read from what earlier runs captured, so a branch that doesn't depend on the node never reruns; an
  uncaptured (never run, stale) upstream result is computed first. Offered on every node but outputs,
  input nodes included (a changed second input reruns only its own branch and what it feeds).
- **Run Script (Classic)** — clean (non-instrumented) script run via `DG.Script.create(script).prepare()`, outputs piped into the same `OutputPreviewPanel`.
- **View Script** — opens a dialog with the generated source; buttons: Copy / Export `.js` / Open in ScriptView / Run.

### Invalidation (classified, downstream-only)

The editor emits a **classified `GraphEdit`** (`onGraphEdited` callback in [flow-editor.ts](src/rete/flow-editor.ts): `node-added` / `node-removed` / `connection-added` / `connection-removed` / `params-changed` / `cleared`) for every result-affecting change; the coarse `onGraphChanged` stays as the "refresh UI" hook (status bar, hints, minimap) and also fires for cosmetic changes (annotations). `ExecutionController.applyGraphEdit(edit)` invalidates **only the downstream cone** (`sliceDownFrom` in [graph-compiler.ts](src/compiler/graph-compiler.ts) — forward mirror of `sliceUpTo`, follows data/pass-through/order edges alike) and returns the affected node-id set:

- `node-added` → invalidates nothing (not wired yet); returns the node itself only when it is **ready as dropped** (`readyForLiveRun` — e.g. a script whose inputs all have defaults — and not an input node without a value, which would only block the run), so autorun-on runs it; `node-removed` → forget its state/visuals/live values (its connections' removal events already invalidated downstream).
- `connection-added/removed` → the **target** and downstream go stale; the source keeps its completed result (and its captured live value — still eligible for slice-boundary reuse).
- `params-changed` → the node and downstream. Reported by the **property panel** from every semantic editor helper — but only through a per-editor **`changeReporter`** guard (DG inputs fire `onValueChanged` on initialization, so an unguarded report would make every node click an "edit"; see the Property Panel section) → `PropertyPanel.paramsChanged()` → `FlowEditor.notifyNodeParamsChanged(nodeId)`. **Title/Description are cosmetic** and don't report. The function-editor dialog writeback reports from the view.
- Invalidation touches: `ExecutionState.markStale`, `ExecutionVisualizer.markStale` (node + incoming edges), outgoing-wire labels of invalidated nodes, their `__ffFlowLive` entries, and the output preview **only if it shows an invalidated node** (the node id is remembered so autorun can re-open it fresh).

There is no graph-version counter anymore — invalidation is entirely event-driven.

### Autorun ([execution/autorun.ts](src/execution/autorun.ts))

Ribbon **bolt icon** (`data-testid` ribbon/autorun; `.ff-autorun-toggle` = off: 0.8 opacity, default weight (outline glyph); `+ .ff-autorun-on` = on: blue + **font-weight 600**, which renders the FA bolt filled — the weight must NOT apply to the off state; dynamic tooltip) toggles `AutorunScheduler` (view-owned, off by default). **The mode persists with the flow**: `toggleAutorun` records it in `flowSettings.autorun` (→ `metadata.settings.autorun` in the `.flow`; deleted when off, so saves stay tidy) and marks the flow dirty; `doLoadFromDoc` re-applies it via `applyAutorunSetting`, which drives the same toggle path — so a flow saved live reopens live (and kicks its pending nodes exactly like a ribbon click). **Turning it on immediately schedules `ExecutionController.pendingNodes()`** (every node without a completed result — never-run/stale/errored — plus downstream) via `AutorunScheduler.kick(dirty)`, so a fresh flow runs at once instead of waiting for the first edit. The scheduler accumulates the invalidated ids from `applyGraphEdit` and, `AUTORUN_DEBOUNCE_MS` (1 s) after the last edit, calls `ExecutionController.runAutorun(dirty, settings)`:

- **Live-by-default nodes**: `AUTORUN_FUNC_NAMES` (`['OpenFile', 'AddNewColumn']`, case-insensitive simple names) and `AUTORUN_NODE_TYPES` (`['Viewers/*']`, `dgTypeName` patterns, trailing `*` = prefix) at the top of autorun.ts — **edit these lists to change what's live** — plus the author opt-in **`meta.autorun: true`** declared on the function itself (surfaces as `func.options`, value may arrive as a string; e.g. Flow's own `readUploadedFile`, so a dropped local file parses at once). `isAutorunByDefault(node)` consolidates all three (+ a `properties.viewerType` fallback). With the toggle OFF, `onEdit` admits an edit only when its affected cone touches a live node, and the dirty set collects **only the live node ids** (never the cone); the fired run goes through `ExecutionController.runLiveNodes`, which executes **exactly those nodes**, each gated on satisfied inputs (`readyForLiveRun`: no missing requirements — which, since `requiredInputs` covers every non-optional no-default input, includes an Open File with a blank `fullPath`, so a bare toolbox/suggestion drop never live-runs `OpenFile('')` — + every connected input fed by a captured live value **or by another node of the same run**, which is why `runLiveNodes` walks the topological order: an edit drops the captured values of all it affects, so a live node behind another live one is ready only once that one is in the run set) — nothing else on the canvas ever runs uninvited, and there is NO full-run fallback. The scheduler's run callback gets a `liveOnly` flag (true = toggle off) so the view routes to `runLiveNodes` vs `runAutorun`. Entry points beyond edits: **`node-added` schedules** — toggle on: the node when `applyGraphEdit` reports it ready as dropped (a dropped Gasteiger Partial Charges runs at once); toggle off: a live node (a file dragged from the files tree creates a ready Open File; readiness is re-checked at fire time so a bare toolbox drop quietly no-ops), and **`kickLive(ids)`** is called by `loadFromDoc` so a freshly loaded flow's Open Files run at once (viewers with uncaptured upstream drop out at the readiness gate). `addOpenFileNode` also reports its programmatic `fullPath` write via `notifyNodeParamsChanged` — any programmatic param write must.
- `expandToLiveBoundary(flow, dirty, hasLive)` grows the dirty set upstream past nodes whose outputs are **not** captured; if the boundary is fully captured, only the slice runs (`onlyNodeIds` + `liveExternalInputs` + `preserveState` — same machinery as single-node rerun), else full run.
- Outcomes: `'started'` (dirty consumed) / `'busy'` (run in progress → retry next interval, set kept) / `'skipped'` (validation errors, or the run would prompt for script inputs — an input node **without a resolvable configured value** inside the run set → wait for the next edit, set kept; configured inputs feed the prepared call and never block — see Input Nodes).
- Silent by design: no toasts, no dialog, no `autoSelectFirstOutputNode`; the UI side effects are re-opening the output preview (content only, no selection change) if invalidation had closed it, and — like every run — the `node-complete` of the **sole selected** node feeding its preview (see Execution Visualization), so an autorun of the node the user is looking at shows its output without an unselect/select round-trip.
- `FuncFlowView.detach()` resets the scheduler (and disarms auto-pin) so nothing fires into a closed view.
- **Save button state** (`saveAvailability` / `updateSaveButtonState`): the ribbon Save button greys **and goes non-clickable** (class `ff-ribbon-btn-disabled` → `pointer-events: none` + steel colors) only while the canvas is **empty** — Save is also the dashboard-publish gateway, so an unchanged (freshly opened) flow keeps it clickable and the tooltip carries the dirty/clean state instead. The baseline is a serialization recorded by `markSaved()` on save, on `bindScript`'s load (a server entity is already saved), on `newFlow`, and once the editor is ready (empty scratch flow). **`currentSnapshot()` strips `created`/`modified`/`author`** — `serializeFlow` stamps fresh timestamps every call, so without that every comparison reads "changed" (Save never greys; same flow saveable back-to-back). `updateSaveButtonState` runs on **both** `onGraphChanged` (structural: add/remove/clear + annotations) **and** `onGraphEdited` — the latter is the *only* signal for **parameter edits** (`notifyNodeParamsChanged` fires `onGraphEdited`, not `onGraphChanged`; node *drags* fire neither). The "why" tooltip lives on a wrapper `div.ff-save-btn-wrap` (a disabled button fires no hover; `pointer-events:none` passes the hover to the wrapper). The click handler also no-ops when disabled (keyboard-activation belt-and-braces). Only the non-creation Save button is tracked (`this.saveButton`).
- **Unsaved changes** (`hasUnsavedChanges`, #4677): `currentSnapshot()` against `cleanSnapshot`, which every load and save sets (a template, an imported file and a restored project state included — `savedSnapshot` knows only saved scripts) and which is null while a load runs. An empty canvas has none; a viewer rearranged in an output tab is none (layouts are not in the snapshot). What the editor changes by itself must not count: `refreshOpenFileTitle` re-bases a clean flow, and a panel row writes only a value that differs from the one it shows (setting an input fires `onValueChanged`). Two askers: the **platform** on a user's close, through `ViewBase.unsavedWork` (core `CloseGuard`; a close from code and Close All never ask), and **`confirmReplace()`** (Save / Discard / Cancel) before anything that replaces the canvas — a new such path must call it, and `unbind()` when what it loads is no version of the bound script, or a save overwrites that script and its dashboard. Both save through `saveChanges()`: a saved flow in place, another through `saveDialog()`, which resolves to whether the flow was saved once both of its dialogs are done
- **Auto-pin the preview** (`setupAutoPin` / `teardownAutoPin`): a flow app/script opens as an unpinned *preview* view (Dart concept — the toolbox stays hidden until pinned). A one-shot capturing `pointerdown`/`keydown` listener on `this.root` pins the view on the first interaction **iff it's the current view** (`grok.shell.v.dart === this.dart`), via `DG.View.fromDart(this.dart).pin()` (ViewBase itself has no `pin`); then it removes itself. Skipped for embedded hosts (`!outputPanelEnabled`), which are never `grok.shell.v`.
- **`hold()` / `release()`** (re-entrant): suspend firing while a modal interaction is in progress — the view holds around the whole function-editor round-trip. Why this MUST happen: the editor dialog intercepts the global **`d4-before-run-action`** event, which fires for **every client funccall** (verified: `grok.functions.call(...)` and script `fc.call(...)` both fire it), and the interception matches **by func** — an autorun re-running the same function mid-dialog gets its call canceled and resolves the dialog round-trip early with the wrong funccall (stale values; the user's OK writes nothing — the "works the second time" race). Belt-and-braces beyond the hold: `FuncEditorLauncher.open` awaits `waitForRunIdle()` before opening, and passes `ignoreEvent: () => exec.state.isRunning` to `createFuncCallEditor` so events fired by an executing Flow run are never mistaken for the dialog's run action (the `onClose` fallback still resolves with the dialog `fc`, which holds the edited values).

## Output views (internal tabs) — [`src/views/output-views-manager.ts`](src/views/output-views-manager.ts)

Spotfire-style pages inside the Flow view: the status bar leads with a **tab strip**
(`.ff-view-tabs` — Canvas first, then one tab per **table output**: Table Output,
dataframe-typed Value Output, or a SetVar terminal whose connected `value` source socket is
`dataframe`), and the view root's content host (`.ff-view-content`) stacks the canvas layout plus
one display-toggled pane per tab (never unmounted — hosted TableView DOM must persist). Design doc
with full research trail: [docs/OUTPUT-VIEWS-PLAN.md](docs/OUTPUT-VIEWS-PLAN.md).

- **Lazy TableView hosting**: a tab's `DG.TableView.create(df, false)` (detached — the df is never
  registered in the workspace; `grok.data.detectSemanticTypes` is called manually) happens on first
  **activation with a value**, when the pane is visible and laid out — so `tv._onAdded()` (idempotent,
  the deferred grid/dock init) never runs against a zero-size root (GROK-13828 corrupts dock layouts
  docked at 0×0; this is why no `setTimeout` hack is needed). **Never** call `tv.initDock()` on a live
  TableView (wipes it); cleanup is `tv.detach()`, not `close()` (a no-op for detached views).
- **Values** come from the view's `onNodeStateChanged` fan-out (`updateOutputViewValue`): a completed
  output/SetVar node's `NodeExecState.outputs` carries a dataframe `ValueSummary` whose `clone` is a
  real DataFrame — the same instance the output preview shows, so selection is linked for free.
  Refresh is `tv.dataFrame = newDf` (full rebind; viewers survive by column matching) on the SAME tv.
  Invalidation keeps the last table and turns the tab dot amber (`data-state="stale"`); tab states:
  `empty` (italic, centered "run the flow" message + Run button) / `ready` / `stale`. Tab label =
  `df.name`, falling back to the paramName. Tabs shrink with ellipsized labels when crowded (no
  scrolling). Chips are updated **in place** (`data-*`), never rebuilt — the click-survival rule.
- **Ribbon/toolbox swap** (`FuncFlowView.onOutputTabChanged`, the `DG.MultiView.currentView` recipe):
  a tab with a tv gets the tv's panels + `this.toolbox = tv.toolbox`; Canvas (or an empty tab)
  restores `flowRibbonPanels` — kept by reference, because `setRibbonPanels` **moves** elements.
  Two adjustments to the raw copy: (1) core inline-hides the TableView's own Save button for a table
  not in the workspace (`_refreshSaveButton`), which would leave a vestigial empty leading panel —
  items whose unwrap target has inline `display:none` are dropped; (2) **Flow's Save pill leads the
  swapped strip** (same element reference — saving the flow is what persists the tab's layout).
  `PowerPack:ConfigViewerGallery` is called once per tv, guarded (PowerPack may be absent), BEFORE
  the first ribbon copy (it mutates the panels). The view's name and ribbon menu stay Flow's —
  TableView's top-menu groups gate on `shell.v is TableView` and would render disabled.
- **Persistence**: `.flow` gains an optional `outputViews: {[paramName]: {layout}}` section
  (`tv.saveLayout().viewState`), written by `entityBodyText()` via `flowScriptText(..., extras)`.
  Keyed by **paramName** — node ids remap on every load. Loaded layouts stash as `pendingLayout` and
  apply once the tab's tv exists **and the pane is visible** (`loadLayout` on a hidden embedded view
  defers forever). Never-opened tabs keep their loaded layout verbatim across saves. `outputViews` is
  deliberately EXCLUDED from the dirty-tracking snapshot (`currentSnapshot` uses plain
  `serializeFlow`) — viewStates aren't canonical, so including them would keep Save permanently lit;
  the flip side (v1): rearranging viewers alone doesn't light Save.
- **Save dialog + dashboard publish**: the ribbon **Save** pill always opens the combined
  `saveDialog()` — name (with a one-line reserved duplicate-name advisory under it; a fresh flow
  pre-uniquifies its template name), description, a **Space** form row (value + "Choose…"/"Change…"
  link toggling a framed `SpacePicker`, × clears; the picker's footer link reads "New space…" or
  "New subspace…" depending on selection; for a bound flow living in a space — found from its namespace by
  `spaceOf` ([utils/space-of.ts](src/utils/space-of.ts)), asynchronously; an answer after Save was pressed is ignored,
  a pick made meanwhile stands — Save shows that space with "Move…" and no × (nothing here takes a flow out of a
  space) and only a different pick moves it, while Save As pre-picks it so the copy lands next to the original (and
  the duplicate-name advisory counts the original); a flow whose saved script was deleted is re-created in the space
  it lived in), and a run-aware **Dashboard** section below with a
  stable min-height (no computed outputs → a "Run the flow" button; while the run goes the section
  shows a loader and **Save is disabled**; `saveDialogRunEnd(success)` then renders outputs, a
  "run failed" notice, or a "produced no result tables" notice with "Run again" — never the initial
  hint again; outputs → icon rows + a "Create dashboard" toggle, plus, when a dashboard is already
  bound, a "Publish: update existing / as new" choice applied only at Save time — on Save As a note instead
  (`ff-save-dash-copy-note`): a copy always gets a new dashboard, #4911). OK saves the
  script (updating the bound entity in place; `Save As…` passes
  `{asNew: true}`), then opens the **platform's standard Save-project dialog** —
  `DG.Project.showSaveDialog({tables, views, layouts, name, description, project})`, new js-api
  backed by `grok_Project_OpenSaveDialog` → `ProjectMeta.publishTables` (core,
  `core/client/xamgle/lib/src/meta/project_meta.dart`) — which handles data-sync toggles,
  script-dependency scanning, layout linking (each tab's detached TableView ships as the project's
  ViewInfo; a tab never opened this session ships its stored layout viewState as a **synthetic**
  TableView ViewInfo instead — layouts apply on the dashboard without visiting the tab), upload
  ordering, and sharing. **Project binding**: the saved project's id persists in the `.flow`
  (`dashboard.projectId`, written silently right after the first publish) and is passed back on
  the next publish — core replaces the bound project's table/view children (table ids kept stable
  by `.VariableName`, so entities update server-side in place) instead of creating a new project
  per save. Cleared by `unbind()` (New, Save As, whatever replaces the canvas). "As a new dashboard" passes no
  project and rebinds only once the new one is saved, so cancelling keeps the old one; core then gives the tables
  and views ids of their own (`ProjectMeta.publishTables`), as a table that keeps its id moves out of the dashboard
  that has it. Before opening it, `stampCreationScripts` tags each
  output df: `.VariableName` = paramName, `.script` =
  `<param> = <FlowNqName>(<defaults>)[.<param>] //{"timestamp": …}` — **the output accessor is
  appended ONLY when the flow declares more than one output** (`flowOutputCount()`); identical
  producing calls dedup on project open, so the flow runs once and every table binds its own
  output. **The producing call must be namespace-qualified** (`user:FlowName(...)`, not
  `FlowName(...)` — an unqualified name resolves only for its author and breaks on share): the dapi
  UPDATE path (`scripts.save` with an existing id) returns the entity WITHOUT its namespace, so
  `saveToServer` re-fetches the saved entity (`scripts.find`) before rebinding `boundScript`, and
  `ensureBoundScriptQualified` re-checks (`nqName` contains `:`) right before stamping. Saving into a space
  (`spaces.addEntity`) changes the script's namespace, so the save dialog re-fetches it once more: the tables must
  call it by the space's name (#4676).
  Stamping is skipped (static snapshots) when the flow is unsaved or takes inputs without a
  literal default (`NON_SYNCABLE_INPUTS`) — the core dialog then simply offers no sync. Because
  Save is also the dashboard gateway, `saveAvailability()` disables the button only on an EMPTY
  canvas — a freshly opened (unchanged) flow must still open the dialog to publish; the tooltip
  tracks the dirty state.

## File Format

`.flow` v2 — Rete-native. A v1 → v2 migrator lives at `tools/migrate-ffjson-v1-to-v2.py` (run with `py tools/migrate-ffjson-v1-to-v2.py path/to/flow.flow`); the demo files in `files/` were converted with it. The runtime loader rejects anything other than `version: '2.0'`.

```typescript
{
  version: '2.0',
  name, description, author, created, modified,
  nodes: [{id, typeName, label, pos, properties, inputValues}],
  connections: [{id, source, sourceOutput, target, targetInput}],
  annotations: [{id, pos, size, text, color, fontSize?}],            // optional (back-compat)
  groups: [{id, title, description, memberIds, minimized, pos}],     // optional (back-compat)
  metadata: { settings: { scriptName, scriptDescription, tags } }
}
```

`serializeFlow(flow, settings)` produces the doc; `deserializeFlow(doc, flow)` clears, rebuilds and returns a
`FlowLoadReport`. An unknown `typeName` is first resolved by its function's name (and package, when the type name has
one; `:<name>` is a package-less collision — `resolveFuncNodeType`: the client catalog, then the server's scripts and
queries with their params; only a single match counts, several are reported as such), which covers
functions off the catalog, renamed roles and flows saved after the page built its catalog. Otherwise the step becomes a
**`MissingStepNode` placeholder** ([rete/nodes/missing-step-node.ts](src/rete/nodes/missing-step-node.ts),
`node.missingFunc`): a `utility` with `dynamic` sockets for exactly the ports its wires use, its original `typeName`,
properties and inputValues (so it saves back verbatim and the step returns once the package is installed), a red dashed
card ("Missing function: X"), a Missing function pane, an `extraValidator` that makes it unready (runs skip it and its
cone), a validator warning, and a clean-script `throw` naming it; `FlowEntityHandler.compileToJs` refuses such a flow
before anything runs. Duplicate/paste keep a placeholder (`materializeClip` falls back to `createMissingStepNode`); a
placeholder never offers an in-node preview, and its saved `viewerType` does not make it a viewer step. A wire whose
slot key no longer exists is dropped and counted. The view turns the report into one warning balloon
(`loadReportMessage`, advice text from `missingStepAdvice`) on every load path except Browse previews
(`forScript(script, {preview: true})`, which keep it on the canvas); Import .flow… and templates skip their success
balloon then.

**Self-calls** ([compiler/self-call.ts](src/compiler/self-call.ts)): `selfCallChain(stepFuncs, owner)` follows saved
flows' bodies (step type names → functions via `funcForNodeType`, bodies parsed once per text) and compares by entity
id; `FlowEditor.ownerFlow()` is the bound script (set by the view). The validator reports a cycle as an error, the view
refuses adding a step that would close one (`refusesSelfStep`), and `FlowEntityHandler.run` throws
`selfCallMessage(chain)` before compiling.

### Bundled demos: `files/*.flow` vs `scripts/*.flow`

Two forms of each of the three demos — **Workflow Demo**, **Sequence demo**, and **Interactive
Viewers** (a live-viewers showcase: sketcher input, chem properties, seven in-node-previewed
viewers, saved with autorun on so it opens live) — ship in the package:
- **`files/*.flow`** — raw flow JSON docs, loaded by the Start panel's template cards (`FLOW_TEMPLATES` in [funcflow-view.ts](src/funcflow-view.ts), read via `_package.files.readAsText`; cards: Workflow demo and Interactive viewers — both saved with `autorun: true` so they open live; Sequence demo ships but has no card).
- **`scripts/*.flow`** — the same graphs as **first-class flow scripts** (the platform auto-registers everything in `scripts/`; the `flow` scriptHandler declares `extensions: flow`). Each file is a `.flow` body: the annotation header (`//name` / `//language: flow` / `//tags: flow` / execution-ordered `//output:` lines) followed by the flow JSON document — exactly what `flowScriptText` writes. They are **hand-committed** (generated from the files/ JSON demos), so they can drift; the **Flow: bundled flow scripts** test category regenerates the canonical body from each `.flow` via `flowScriptText` and asserts the header/output-ordering the committed files carry. If a future change alters that output (e.g. header ordering), the test fails — regenerate the `.flow` files to match. **Size cap**: a script body is a 256KB DB column — an oversized `scripts/*.flow` (e.g. a Biostructure viewer look embedding its structure) fails the WHOLE package publish with `value too long for type character varying(262144)`.

## Guide system (tutorials + how-to) — [`src/guide/`](src/guide)

Interactive, in-app onboarding. A non-invasive floating help button (`ff-help-fab`, bottom-left of
the canvas), a ribbon icon, and the Start panel's **“Take a 2-minute tour”** button all launch
guides: **tutorials** (multi-step) and **how-to questions** (single-answer). Each step highlights a
**concrete** UI element (a browser item, a canvas node, a context-panel input row, a ribbon icon —
never "the whole canvas") and **waits for the user's real action** before advancing — this is why
the [Test IDs](#test-ids-data-testid) matter: targets are addressed by `data-testid`/`data-*`.

The instruction card is **our own popup** (not `ui.hints.addHint`, whose injected ✕ collided with our
Exit link and whose placement never flips to the side with room). `computePlacement` (pure,
unit-tested) picks the best side, clamps fully on-screen, and **avoids covering the highlighted
elements** (an `avoid` rect list — highlights + open dialog + a step's optional `avoid` resolver, so
e.g. a "status dot" step's card can't sit on the node it describes); the card re-anchors on a timer
and the target gets a pulsing `.ff-guide-target` outline. Runner invariants learned from the 33-guide
screenshot audit (2026-07): the **start panel is hidden** for the whole guide (`host.hideStartPanel` +
`updateStartPanelVisibility` checks `guideRunner.isRunning`); big targets (> 30 000 px²) get
`ff-guide-target-large` (outline only — the orange fill washes over every row of a whole pane, and the
`background-color` rule must not match a large target at all: a dialog would lose its own background, #4682); a
clipped-in-a-scroll-pane anchor is `scrollIntoView({block: 'nearest'})`-ed once at step start (nearest,
never center — full-page jerk was the reason it was removed before); `skipIf`-skipped steps **don't
leave holes in the "Step i of n" numbering** (shown-count + live re-estimate of the remaining
non-skipped steps); a target-less step while a dialog is open anchors **beside** the dialog (the card
z-drops below dialogs, so centered it would hide underneath); stale platform tooltips are hidden on
every step boundary; and the toolbox search prefill is cleared on finish/stop.

| File | Role |
|---|---|
| `guide-model.ts` | Types (`Guide`/`GuideStep`/`GuideContext`/`GuideHost`; a step may set `highlights` for multiple pulse targets and `skipIf` to skip a satisfied prerequisite) + DOM-light helpers: `poll`, `waitForClick`, `untilClick`, `untilNodeType`/`untilFuncNode`, `untilMore{Nodes,Connections}`, `untilMoreCollapsed`(delta), `untilSectionExpanded`, `untilValueContains`/`untilValueMatches`(space-insensitive)/`untilValueNonEmpty`, `untilNodeSelected`/`untilNodeSelectedOfFunc`, `untilNodeRightOf`, `untilExists`; **Files-tree** resolvers `byFileTreeConn`/`byFileTreeConnTri`/`byFileTreeFile` + gates `untilFileTreeConnExpanded`/`untilScrolledIntoView`/`untilFuncNodeWithInput`/`untilColumnCountAtLeast`(comma-separated pick count); predicates `hasFuncNode`/`hasNodeType`/`nodeCount`; target resolvers `byTid`/`bySel`/`byNodeFunc`/`byNodeFuncNth`(n-th identical node)/`byNodeType`/`byBrowserFunc`/`byParam`(+`paramFieldSelector`)/`socketOf`; **dialog-aware** `openDialogEl`(top `.d4-dialog`)/`preferDialog`(re-anchor the card to an open dialog so it isn't hidden behind it — the runner also drops the card below z-index 3000 while a dialog is open); `copyToClipboard`/`prefillSearch`; and the pure `computePlacement`. |
| `guide-runner.ts` | `GuideRunner` — runs one guide at a time: highlight → own positioned card → `Promise.race(action, exit)` → re-anchor timer + cleanup; single ✕ exits; Skip; completion card. |
| `guide-content.ts` | The 6 tutorials (flagship `load-data-add-column` first — the Start-panel tour, now ending on the result tab; `publish-dashboard` — run → result tab → Save → Create dashboard → the core Save-project dialog; `interface-tour` walks every toolbox/ribbon/canvas/context-panel control, auto-adding a sample node as a prerequisite for the canvas/panel steps) + how-to questions (`TUTORIALS`, `QUESTIONS`). How-tos include `how-visualize` (demog → Scatter/Bar/Pie viewers, editing columns), `how-join` (two demog tables → Join Tables → output, filling keys via the column picker), and post-launch feature coverage pinned by the content test: `how-autorun` (bolt toggle, incremental reruns), `how-out-of-date` (downstream-only invalidation, amber tab dots), `how-func-editor` (the “Open editor” dialog round-trip, gated on `.d4-flow-function-funccall-editor`), `how-reuse-flow` (saved flows → Workflows section), `how-rerun-node` (single-node rerun from captured values), `how-open-result` (result tabs), `how-table-layouts` (layout persistence), `how-publish-dashboard`, `how-update-dashboard` (project binding / publish-as-new). The interface tour includes Autorun, the output panel, and the result tabs; Save/Open steps describe the combined save dialog with its Dashboard section (`.flow` import/export lives in the Flow menu). Output-tab steps gate on chip attributes: `.ff-view-tab[data-state="ready"]`, `[data-param="canvas"][data-active="true"]`. |
| `guide-launcher.ts` | `createHelpButton` + `openGuideMenu` (DG.Menu with Tutorials / How do I…? groups). |

The view ([funcflow-view.ts](src/funcflow-view.ts)) implements `GuideHost` (`getFlow`,
`showFunctionBrowser`, `showToolboxTab`, `hideStartPanel`, `anchorEl = helpButton`), mounts the
button, and wires the Start-panel tour to `TUTORIALS[0]`. Conditions, placement, and a live
playthrough are tested in [tests/guide-tests.ts](src/tests/guide-tests.ts). **Adding a guide**:
append a `Guide` to `TUTORIALS` or `QUESTIONS`; reuse the `until*` helpers and target a concrete
element via `byTid`/`byNodeFunc`/`byBrowserFunc`/`byParam`. Concrete targets (params, demo file)
should be verified empirically (e.g. `grok test --host localhost`) before being hard-coded.

Content rules distilled from the persona audit — follow them for every new step:
- **Gate on the RIGHT state, not just any state**: `untilNodeSelected` (any panel content) was
  satisfied by a stale panel — use `untilNodeOfTypeSelected`/`untilNodeSelectedOfFunc`; `untilExists`
  is fooled by mounted-but-hidden hosts — use `untilVisible`.
- **Every "drag it clear" step needs a matching `skipIf`** (`nodeIsApart`/`nodeIsRightOf`) — since
  `addNodeAtCenter` finds a free spot (`findFreeSpot` in flow-editor), nodes rarely overlap and the
  step usually self-skips.
- **Table Output is a strip chip**, not a floating node: never ask the user to move it; connect
  steps say "the dot in the OUTPUTS strip at the right edge" and use `position: 'left'`.
- Steps that point at Run/Save must ensure the canvas isn't empty first (empty ⇒ Save disabled,
  empty script, input-request dialog on Run).
- Give each action step a one-line success cue ("a line appears", "the nodes snap into a row") and
  don't celebrate unconditionally — gate dialog narration on the dialog actually being there
  (e.g. publish-dashboard's Save step waits for `.ff-save-dash` to close).

## Auto-summaries (U12) — [`src/summary/`](src/summary)

Plain-language captions so a flow documents itself. `summarizeNode(node)` returns a short caption via,
in order: a built-in type summary (`BUILTIN_SUMMARIES`, keyed by registered type name) → a **curated**
function summary (`CURATED_FUNC_SUMMARIES`, keyed by bare lower-cased func name, reading the node's own
`inputValues`) → the function's **`description`** (same text as the context panel's Function pane) → a
deliberately-set **friendly name verbatim** (used whenever it differs from the raw name or contains a
space — never humanized, so acronyms like "InChI" survive) → a humanized identifier. The curated set
([`summary-defs.ts`](src/summary/summary-defs.ts), ~80 funcs) was chosen empirically from the live
catalog. `summarizeFlow(nodes, connections)` groups the graph into **disjoint pipelines** (union-find
over all connections), orders each left-to-right and pipelines top-to-bottom, and renders a numbered
list when there's more than one. Rendered on the node ([node-component.tsx](src/rete/node-component.tsx),
the single `.ff-node-infoline` (`data-kind="summary"`), only when no run status and no manual
`description` claim the line; viewer nodes short-circuit to "Displays a <viewer type>") and via ribbon
**Advanced → Describe this flow…**.
Pure/offline — tested in [tests/summary-tests.ts](src/tests/summary-tests.ts). **Add coverage**: drop a
key into `CURATED_FUNC_SUMMARIES`.

## Test IDs (`data-testid`)

Every Flow UI surface carries a stable **`data-testid`** (the attribute Playwright's
`getByTestId()` reads by default) so the canvas, panels, ribbon, and dynamic lists can be
addressed deterministically from UI tests. Helper: [`utils/test-ids.ts`](src/utils/test-ids.ts) —
`tid(...parts)` builds an `ff-`-namespaced, slugified value; `setTid(el, ...parts)` stamps a plain
DOM element; React components pass `tid(...)` as a `data-testid` prop.

Convention: `ff-<area>-<thing>[-<dynamic-slug>]`. Dynamic parts (a function name, a param name, a
socket key, a node type) are slugified (`tidSlug`: lowercase, non-alphanumerics → `-`).

**Semantic identity attributes** (alongside the generic test-id, for finding a *specific* element by
its raw, un-slugified identity — the test-id `ff-node` is the same on every node):
- **Canvas node**: `data-node-id` (UUID), `data-node-type` (input/output/utility/func),
  `data-node-type-name` (registered type, e.g. `DG Functions/Data Sources/OpenFile`),
  `data-func` (qualified function name), `data-node-label` (current title).
- **Toolbox item / suggestion item**: `data-node-type-name`, `data-func`, `data-package`.
- **Browser section**: `data-section` (raw title).
- **Context-panel input row**: `data-param` (the input/param name).

| Surface | Test ID(s) |
|---|---|
| View shell | `ff-view`, `ff-root`, `ff-canvas`, `ff-statusbar`(+`-nodes`/`-links`/`-validation`) |
| Ribbon icons | `ff-ribbon-<action>` (`run`/`debug`/`continue`/`stop`/`view-script`/`save`/`open`/`undo`/`redo`/`layout`/`zoom-in`/`zoom-out`/`zoom-fit`/`toggle-browser`/`save-creation-scripts`) |
| Start panel | `ff-start-overlay`, `ff-start-panel`, `ff-start-bg`, `ff-start-template-<file>`, `ff-start-blank`, `ff-start-open`, `ff-start-first-flow` (flagship build tutorial), `ff-start-ui-tour` (hint link → interface tour), `ff-start-recent` + `ff-start-recent-item-<name>` (recent-flows section/rows) |
| Function browser | `ff-browser`, `ff-browser-search`, `ff-browser-groupby`, `ff-browser-tree`, `ff-browser-section-<title>`, `ff-browser-item-<typeName>` |
| Files / Queries panes | `ff-browser-files`, `ff-browser-queries`, `ff-browser-query-conn-<conn>` (+ `data-query-conn`); tree rows `ff-files-conn-<name>` / `ff-files-folder-<name>` / `ff-files-file-<name>` (+ `data-conn`/`data-folder`/`data-file`/`data-file-path`) |
| Canvas node | `ff-node` (+ `data-node-id`, `data-node-type`), `ff-node-title`/`-title-text`/`-status`/`-caret`/`-body`; the single info line is `.ff-node-infoline` whose test-id follows its content kind (`ff-node-hint`/`-statusline`/`-description`/`-summary`, `ff-node-infoline` when empty; `data-kind` carries the kind), `ff-exec-in`/`ff-exec-out`, `ff-socket-input-<key>`/`ff-socket-output-<key>`, `ff-socket-<type>`; in-node preview: `ff-node-preview-toggle` (title bar, `data-on`), `ff-node-preview` (the resizable container, `data-empty`), `ff-node-preview-portal` (the screen-space content portal, `data-node-id`) with `ff-node-preview-grip`, `ff-node-preview-placeholder`, and the node root carries `data-inline-preview`; the bottom panel's stand-in for a node-hosted root is `ff-preview-inline-note` |
| Connections | `ff-connection`, `ff-edge-count`, `ff-waypoint-<i>` |
| Property panel | `ff-property-panel`, `ff-property-content`, `ff-property-header`, `ff-property-title-row`, `ff-property-type-badge`, `ff-prop-func-chips` (+`ff-prop-func-fullname`/`ff-prop-func-package` chips), `ff-prop-input-<label/param>`, `ff-prop-pick-columns-<param>` (column picker icon on a column/column_list input) |
| Editor extras | `ff-minimap`(+`-header`/`-toggle`), `ff-guide-overlay`, `ff-suggest-popup`/`-search`/`-list`, `ff-suggest-item-<typeName>`, `ff-hover-docs`, `ff-port-preview`, `ff-output-panel`(+`-header`/`-node`/`-pin`/`-caret`/`-content`), `ff-value-inspector`/`ff-value-previews`/`ff-preview-block-<name>`, `ff-add-to-workspace`, `ff-viewer-edit` |
| Node group | `ff-group` (+ `data-group-id`, `data-minimized`, `data-status`), `ff-group-caret`, `ff-group-title`, `ff-group-desc`, `ff-group-status` |

When adding a UI element, give it a `data-testid` via the helper. Tests live in
[tests/test-ids-tests.ts](src/tests/test-ids-tests.ts) (convention lock).

## UI Architecture

### Layout

```
+--------------------------------------------------------------+
|  Rete canvas container                                       |
|  (AreaPlugin mounts here; FunctionBrowser lives in the       |
|   platform toolbox window — the view sets `this.toolbox =    |
|   functionBrowser.root` and turns `showToolbox` on)          |
+--------------------------------------------------------------+
|  Output panel (splitter pane; hidden → minimized ↔ expanded) |
+--------------------------------------------------------------+
|  Status bar: Nodes / Links / Validation                      |
+--------------------------------------------------------------+
```

Property panel goes into Datagrok's native context panel via `grok.shell.o = propertyPanel.root`. The function browser is the view's toolbox; toggling `grok.shell.windows.showToolbox` shows/hides it (ribbon icon `list-ul`).

The bottom **Output panel** is a pane of the view's vertical splitter (not a dock) and is *lazy*: hidden until the first time the user clicks a node that has captured runtime values from a prior run ([`ExecutionController.showOutputsForNode`](src/execution/execution-controller.ts)); subsequent clicks update it in place, respecting a remembered minimized state. Emptied and hidden when the graph changes or a new run starts. See **OutputPreviewPanel** under Execution for the full state contract.

### Property Panel ([panel/property-panel.ts](src/panel/property-panel.ts))

- **Header block** (`funcflow-panel-header`, one padded container so the editors line up): editable
  Title + node-type badge, then — for func nodes — a **chips row** (`funcflow-chips`: full name
  (muted/dashed), package, role(s), `#tags`; replaces the old Function pane's label+value rows), then
  the **Description** textarea. Description is **combined**: seeded from `node.description` when set,
  else the function's own `description`; an edit stores the override on the node (cosmetic — never
  reports `params-changed`). There is no separate Function pane anymore.
- Accordion with type-specific panes:
  - Func nodes: a pane **titled with the function's display name** (e.g. "Chemical Properties";
    fallback `Parameters`), expanded by default — the per-input editor via `node.inputValues`. **Primitives** (`string`/`int`/`double`/`num`/`qnum`/`datetime`/`bool`, in `PRIMITIVE_INPUT_TYPES`) are edited with **native Datagrok inputs** built from the parameter — `createPropertyInput` → `ui.input.forProperty(param, null, {value, tooltipText, onValueChanged})` — so the control honours the declared type, numeric range, **choices** (a choice-bearing string auto-renders as a combo — no `propertyChoices`/`stringChoiceOptions` wiring; those helpers are retained only for tests), and nullability. The row wrapper (`funcflow-dg-row`), not the DG input root, carries the `data-param`/test-id. `column` → a column-name **`ui.input.string`** (its own native caption), `column_list` → the same field for a comma-separated list, via `createColumnRow` → `createColumnFieldRow`. The picker icon and — for multi-table funcs (≥2 dataframe inputs, writing `properties['columnTables']`) — a table-chooser `<select>` (`funcflow-col-table-select`) are appended **inside** the input as trailing controls via `InputBase.addOptions(el)`; "connected only" label otherwise. (Columns use `ui.input.string`, **not** `forProperty` — a column value is just a name string; `forProperty` would build a live-table-bound column picker we can't back here.) The **picker icon** (`ff-prop-pick-columns-<param>`) — when `onPickColumns` is wired — opens a `ui.input.column(s)` dialog seeded by the upstream table (see Column Picker below). The picker is built by one shared `createColumnFieldRow({nodeId, label, isList, getValue, setValue, tableParam|tableSelect})` whose storage is fully delegated, so it serves **every** node with a column field — func inputs (`inputValues`), **viewer** look options (X/Y/Color/Size → `viewerLook`, table = the viewer's dataframe input), and the **Select Column / Select Columns** utilities (`columnName`/`columnNames` props). `dataframeInputKeys(node)` finds the table input(s) to pick from. Note the test-id slug is lowercased (`X`→`ff-prop-pick-columns-x`); the row's `data-param` preserves case. A `string_list` input renders a comma-separated **`ui.input.string`** (`createStringInput` — `forProperty` on a `string_list` builds the same Text input, so this is just explicit); the compiler runs it through `stringListToArrayLiteral` (trim, drop blanks → JS array) and **omits** an empty value so the function keeps its default. A plain **`list`** input — which is how **`list<string>` params surface at runtime** (`propertyType: 'list'`, `propertySubType: 'string'`; only core funcs like Aggregate report `string_list`) — goes through the **`forProperty` pathway** (`createPropertyInput`): DG builds its native **List** input whose `.value` is a JS **array**. `FuncNode` seeds `string_list` as `''` (`isStringListType`) and `list` as `[]`, so both are editable, not connection-only. The graph compiler emits a `list` value as a JSON array literal (empty → omitted); `creation-script-emitter.resolveInput` passes the array (empty → skip); the importer inlines an imported array-of-primitives `list` arg back into `inputValues` (round-trips) but lets arrays of calls/objects (e.g. column resolvers) fall through to generic resolution.
- **Column Picker** ([panel/column-picker.ts](src/panel/column-picker.ts)) — opens a real column / columns dialog so users pick from a list instead of typing names. Resolves the column's table input (`getTableParam()` — fixed for one dataframe input, the per-row select for multi-table funcs) → `flow.getInputSource()` → the upstream node. If unconnected: a hint to connect a table. If the upstream already ran: `ExecutionController.cloneForNode()` returns its captured `.clone`. If connected but not yet run: confirm, then `ExecutionController.produceTableForNode()` runs a **headless slice** (`sliceUpTo` + `onComplete`) and resolves with the produced `DataFrame`. The slice run uses `preserveState` (additive) — it does **not** `reset()` the run state / visuals, so it only recomputes its own slice and leaves other nodes' captured results intact; `cloneForNode` only reuses a `completed` (non-stale) result, so a second pick against the same table reuses its cached `DataFrame` instead of re-running, while a graph edit forces a recompute. Before the dialog opens, the resolved table goes through **`detectSemanticTypes`** (shared helper in [func-editor-launcher.ts](src/panel/func-editor-launcher.ts), also applied to every editor-seeded table) so semtype-filtered column inputs (Molecule, …) are populated — best-effort, a failure never blocks the dialog. Wired in `funcflow-view` as `propertyPanel.onPickColumns`.
- **Custom function editors** ([panel/func-editor-launcher.ts](src/panel/func-editor-launcher.ts) + [utils/func-editor-utils.ts](src/utils/func-editor-utils.ts)) — a function that ships its **own editor dialog** (`shouldUseFunctionEditor`: an `editor:` meta, surfacing as `func.options.editor`, or the explicit `EXPLICITLY_SUPPORTED_EDITABLE_FUNCTIONS` allowlist — e.g. `core:AddNewColumn`) gets a light-blue **"Open editor" button in the Input Parameters pane header** (`ff-prop-func-editor`, rendered by `decorateEditorHeader` only when the view wired `onEditFuncParams`). Inputs that practically REQUIRE that editor additionally carry an **inline pencil option inside the input itself** (`EDITOR_SHORTCUT_INPUTS` in func-editor-utils.ts, `nqName:inputName` pairs — currently `core:AddNewColumn:expression` and `Chem:descriptorsDocker:selected`, the list grows; `hasEditorShortcut` implies `shouldUseFunctionEditor`): `PropertyPanel.addEditorShortcut` adds it via `input.addOptions` (`ff-prop-input-editor-<param>`), firing the **exact same** `onEditFuncParams` handler as the header button — the pencil is pure discoverability, no separate code path. Clicking it runs `FuncEditorLauncher.open(node)`, which follows the **column picker's table ladder for every dataframe input at once**: all table inputs must be connected (balloon otherwise) → each resolves via `cloneForNode` (captured result) → anything missing gets one confirm dialog, then `produceTableForNode` slice runs. A `FuncCall` is then `func.prepare()`d from: the resolved tables, live captured values for other connected inputs (`ExecutionController.liveValue`, the `__ffFlowLive` registry), and the panel `inputValues` (column names resolved to real columns of their seeded table via `tableParamForColumn` — the same `columnTables`→suffix→first ladder as the compiler; `string_list` split to an array). `createFuncCallEditor(fc)` opens the platform dialog (`fc.edit()`, dialog polled via `pollDialogCreation`; the run action is intercepted by `d4-before-run-action` + `fc.status = 'Canceled'` so the values are saved without executing; the `d4-flow-function-funccall-editor` class locks the table selectors). On resolve, `applyEditorResult` writes values back into `node.inputValues`: **connected inputs are never overridden**, dataframe inputs skipped, only panel-editable slots touched, and columns come back as **name strings** (`editorValueToPanelValue`: column→name, column/string lists→comma-separated names, plain `list` stays an array, dataframes rejected). The view re-renders the panel on completion, holds the autorun scheduler for the whole round-trip, and reports the writeback via `notifyNodeParamsChanged`. **Never let a Flow run execute while the dialog is open**: the dialog intercepts the global `d4-before-run-action` (fired by EVERY client funccall) matching by func — see the Autorun section for the full race; `open()` waits for run-idle and passes `ignoreEvent` to `createFuncCallEditor`. Tested in [tests/func-editor-tests.ts](src/tests/func-editor-tests.ts).
  - Input nodes: **Input Configuration** (paramName, description, defaultValue, nullable, caption, type/semType filters, choices, min/max, showSlider).
  - Output nodes: **Output Configuration** (paramName + outputType combo for ValueOutput).
  - Utility nodes: **Configuration** for non-underscore properties (bool/number/text auto-detected).
  - **Connections** pane: shows **only what's wired** (connected Inputs / Pass-through / Outputs — disconnected slots are visible on the canvas already), each row naming its **far end** — `IN table (dataframe) ← Open File · result` / `OUT result (dataframe) → Join Tables · table1, …` (`endpointText`: node title `·` slot label; a pass-through source renders as its base input name). Exec ports are excluded from those groups and render in a **Run order** group as `runs after/before <node>` rows (`data-conn=__exec_in/__exec_out`). A **Missing** group lists required inputs neither connected nor filled (`missingRequiredInputs`) and required properties left empty (`missingRequiredProps`), amber-styled (`funcflow-conn-missing`, `data-missing`). Collapsed by default, **expanded when something is missing**; "Nothing connected yet" when empty. Connected rows carry `data-conn=<key>`.
- **Per-input overrides** ([utils/func-input-overrides.ts](src/utils/func-input-overrides.ts)), all keyed by `Func.nqName` like the exclusion denylist: **`HIDDEN_FUNC_INPUTS`** skips the row entirely (see Function Nodes — visual-only, data layer untouched); **`PANEL_ONLY_FUNC_INPUTS`** hides the row on the NODE body only (no socket/pass-through row unless wired — `nodeHiddenInputsOf` feeds `FlowNode.hiddenInputs`) while the panel keeps its editor — `core:OpenFile`'s `fullPath` + `sheetName`, so the node is a compact "this file" card; **`CONDITIONAL_FUNC_INPUTS`** (`{[nqName]: {[input]: (node) => boolean}}`) gates a PANEL row on the node's current values — OpenFile's `sheetName` renders only for an `.xlsx` path (the compiler applies its own matching guard at emission); **`FUNC_INPUT_CAPTIONS`** (`{[nqName]: {[input]: caption}}`) replaces implementation-flavored display captions ("Keys1" → "Left keys" on JoinTables) on the node sockets, pass-through labels, and panel rows — purely cosmetic, slot keys/values/compilation stay on the real names (`inputCaptionOf`); **`CUSTOM_FUNC_INPUT_EDITORS`** (`{[nqName]: {[inputName]: factory}}`) replaces the default editor with a bespoke one — the factory returns `{element, getValue, setValue, isValid?, onChanged?}`, the panel assigns `onChanged` (routed through the same `changeReporter`, gated on `isValid()`), calls `setValue(stored)`, and storage stays `inputValues[name]`, so compile/required-input checks see no difference. Registered: `core:OpenFile` `fullPath` → `ui.input.file` (`filePathEditor`) storing the picked `FileInfo.fullPath` **string**; its `setValue` rebuilds a `FileInfo` via `DG.FileInfo.fromString(path, '')` (synchronous) rather than `stringValue`, whose async server resolution validates hand-typed paths (that path needs core's `FileInput._setString` null-connection guard, fixed in d4 `file_input.dart`).
- Editor helpers: **every** editor row is a native DG input — no hand-rolled textareas/selects/
  checkboxes anywhere in the panel. Func primitives via `createPropertyInput` (`forProperty`);
  ad-hoc `properties` rows (Title, Input/Output config, Utility/Constants) via the DG-backed
  helpers `createTextarea` (ui.input.string — the name is historical), `createTextAreaRow`
  (ui.input.textArea, Description only), `createNumberInput` (ui.input.int/float), `createToggle`
  (ui.input.bool), `createCombo` (ui.input.choice); the multi-table column row's table chooser is a
  caption-less compact `ui.input.choice` inside the name input's `addOptions` area
  (`.funcflow-col-table-select`). All resolve tooltips through `propTip` (explicit → shared
  `PROP_TOOLTIPS`). Rows keep their `data-param` identity via `dgRow`/`propRow` — tests and guides
  address fields as `[data-param="X"] input|textarea|select` (see `paramFieldSelector`). Since the
  rows are standalone inputs (not one `ui.form`), the panel CSS provides the shared form geometry:
  a fixed 90px label column and full-width editors (`.funcflow-property-panel .ui-input-root >
  label.ui-input-label` / `> .ui-input-editor` in funcflow.css) — without it every editor starts
  wherever its label ends and the pane reads ragged. Long captions go in via the `caption` arg
  (identity stays the long name — e.g. 'Choices (comma-sep)' shows as "Choices").
- **Every semantic editor reports edits through a per-editor `changeReporter(initial)`** — NEVER call `paramsChanged()` directly from a handler. Creating/initializing a DG input (`ui.input.forProperty`, `initInputValue` setting `stringValue`) can fire `onValueChanged` immediately (not guaranteed for every input type, so "skip the first event" is wrong too); unguarded, merely clicking a node (which rebuilds the panel) counts as an edit — invalidating results and, with autorun on, rerunning the flow per click. The reporter keeps the last-seen value and reports only a REAL change (`sameValue`: scalars by string form — `5`≡`'5'`, `null`≡`''` — arrays/objects by JSON). Any new input wired into the panel must follow this pattern. Title/Description are cosmetic and never report. User-side regression test: `invalidation-tests.ts` opens the panel 3× per value-bearing node (incl. OpenFile with a fullPath) and asserts zero `params-changed`.
- After each property change, calls `flow.updateNode(node.id)` to re-render visible state (label, etc.).

### Function Browser ([panel/function-browser.ts](src/panel/function-browser.ts))

Zones top-to-bottom: **global search** (filters the catalog AND the collection tabs) → the
**collections tab strip** (on a grey `--grey-1` tray with a soft inset recess under it, painted by
the catalog header — the tint difference is the zone boundary) → a labeled **Functions catalog**
(micro-header `FUNCTIONS` + a compact `by: <mode> ▾` group-by popup button, `ff-browser-groupby` /
`setGroupBy(mode)`; group-by scopes only the accordion, which is why it sits on that zone, not next
to the search) → the **Suggestions** strip (appended by the view). Section headers get a muted grey
FA icon (`SECTION_ICONS` / `sectionIcon()` — bare name → `fal`, or a full `fas fa-…` override;
`fa-dna` is avoided — it reads as an hourglass at 12px, Bioinformatics uses `microscope`); each
query-connection row gets a uniform `fa-database` glyph + a smaller 12px header so the Queries tab
doesn't read as more categories. During a search each of Queries/Workflows/Favorites headers gets a blue
match-count badge (`funcflow-tab-badge`, only when >0) and a 0-match tab dims (`funcflow-tab-dim`) —
`updateTabBadges()`; Files isn't searched and stays neutral.

- **Top tab strip** (`ff-browser-tabs`, a platform `DG.TabControl` keyed `TOOLBOX_TABS_KEY =
  'funcflow.toolbox.tab'` so the selected tab persists): the item *collections* — **Files / Spaces /
  Queries / Workflows / Favorites** (`TOOLBOX_TABS`). Headers are **icon-only** — the SAME FA glyphs
  the platform Browse tree uses for these concepts (`TOOLBOX_TAB_ICONS`: folder / brackets-curly /
  database / sitemap / star, from core's `browse_panel_tree.dart`) — which is what frees the strip
  for five tabs; the name survives as the pane name, `aria-label`, and the tooltip (which leads with
  it: "Workflows — saved flows…"). Tab headers carry `ff-browser-tab-<name>` + `data-tab`;
  `showTab(name)` activates one programmatically (the guide host's `showToolboxTab`). CSS neutralizes
  the platform tab host's fixed 400×300 default (`min-width/min-height` → 0, width 100%) **and its
  `flex-shrink: 0`** (`flex: 0 1 auto !important` — without shrink the host keeps its full content
  height inside the clamped strip and the pane can never scroll); height is content-driven, capped at
  32% with the pane content scrolling, headers share the strip evenly (`flex: 1 1 0`, centered icon;
  inactive grey, active blue + underline; the TabControl's built-in `HighlightBack`/`HighlightForward`
  scroll chevrons are hidden — nothing ever overflows), and the accordion keeps a `min-height: 40%`
  floor.
- **Files tab** (`ff-browser-files`): a hint line (`funcflow-tab-hint`, "double-click or drag a file
  to load it — or open a local one:") sharing its row with the **open-local-file button**
  (`ff-browser-upload`, `buildUploadButton`; icon-only `fa-folder-open` — the platform's "Open local
  file" vocabulary): a hidden `<input type="file">` whose `accept` is computed **at click time**
  from `supportedUploadExtensions()` (csv/tsv/txt/d42 + registered `file-handler` exts — lazy
  packages count); picked files flow through the `onLocalFilesPicked` callback → the view's
  `addUploadedFileNodes`, the same pending-store pipeline as dropping OS files onto the canvas. The
  chip lives inside the hint row (flex; the text wraps first), so it costs no vertical space. Below,
  the KNIME-style file browser
  ([utils/files-browser-tree.ts](src/utils/files-browser-tree.ts), `getFilesBrowser`) listing every
  file connection + its folders/files. Built **once** on first tab activation and reused (so expanded
  folders / scroll survive a search keystroke). **Double-click or drag a file → an `OpenFile` node**
  pre-set to that file (`onFileDoubleClick` callback → `addOpenFileNode`; drag uses the existing
  `DG.FileInfo` droppable). Every row carries a name-based `data-testid` (`ff-files-conn-<name>` /
  `ff-files-folder-<name>` / `ff-files-file-<name>`) plus raw `data-conn`/`data-folder`/`data-file`/
  `data-file-path` attributes.
- **Spaces tab** (`ff-browser-spaces`): the [SpacePicker](src/ui/space-picker.ts) in **content mode**
  (`showContent: true`), built lazily on first activation and reused across renders. One SpacePicker
  class serves two modes: the **Save dialog** browses spaces only (a save-target chooser, with the
  "New subspace…" button), while content mode also lists each space's content — entities (flows,
  scripts, queries) and stored files — as rows with `ObjectHandler` entity icons, and hides the
  create button. One lazy `children.filter('', true).list()` per expand returns subspaces + entities
  + the space's stored files (empty `types` = everything, linked included); `DataConnection` rows are
  skipped (every space carries its own "<name> Files" storage connection — plumbing, and not
  actionable on a canvas). Rows: subspaces first, then entities, files last, each alphabetical;
  test-ids `ff-space-<name>` (groups) / `ff-space-item-<name>` (content). Double-click / Enter fires
  `onEntityActivated` → `FunctionBrowser.activateSpaceEntity`: files → `onFileDoubleClick` (OpenFile
  node), functions → the registered `FuncInfo` (matched by id) or `ensureFuncNodeType` on the fly (a
  script filed into a space is explicit intent, like an imported creation script — the canvas
  `addFuncNode` drop path uses the same fallback). Rows are `ui.makeDraggable` with the entity as
  the drag object, so the existing canvas droppable (`DG.FileInfo` / `DG.Func`) accepts them.
  Judge-driven CSS (funcflow.css, Spaces-tab section): item rows drop the platform's 20px item
  indent so content rows share their sibling subspace's left edge (otherwise they read as children
  of a COLLAPSED sibling), nested space levels get a 14px step (the d4-toolbar surface compresses
  tree indent to an illegible 6px), and space rows carry the brackets-curly glyph
  (`funcflow-space-icon`) like every other row type.
- **Queries tab** (`ff-browser-queries`): the query catalog is loaded **async from the server** —
  `loadQueryFuncs()` in node-factory.ts, backed by `grok.dapi.queries.list()` (the `DG.Func.find({})`
  registry scan does not reliably return every query; the dapi list is slower but authoritative and
  carries populated connections). Loaded once per session (cached promise; a failed load clears the
  cache for retry), each query registered via `ensureFuncNodeType`; the tab shows a loader until the
  list resolves, and the search badge counts from the same catalog. Queries **without a connection
  object are skipped**; dev/test-package queries (`DEV_TEST_PACKAGES`) stay out. Grouped into one
  sub-accordion **per connection** (`queryConnectionName` = `connection.friendlyName ??
  connection.name`; `ff-browser-query-conn-<name>` + `data-query-conn`), **regardless of the
  group-by mode**, and kept out of the category list.
- **Workflows tab** (`ff-browser-workflows`): the saved flows (`isWorkflowFunc`), excluded from the
  accordion categories in every group-by mode; empty state explains that saved flows appear here.
- **Favorites tab** (`ff-browser-favorites`) + row stars ([panel/favorites.ts](src/panel/favorites.ts)):
  every catalog row (`makeToolboxItem`: `funcflow-item-label` + trailing `funcflow-item-star`) shows a
  ★ on hover — click stars the node type into `localStorage['funcflow.favorites.v1']` (`{type, label}`
  entries; gold `funcflow-item-star-active` everywhere once starred). `onFavoritesChanged` →
  `syncStars()` repaints stars **in place** (no re-render, tree scroll survives) + `renderFavoritesTab`.
  Favorite rows resolve a live `FuncInfo` by `nodeTypeName` when available (dblclick routes through
  `onFunctionDoubleClick`, else `onBuiltinNodeDoubleClick`) and are draggable like any catalog row.
  `FunctionBrowser.destroy()` (called from the view's `detach`) unhooks the module-level listener.
- **Viewers pane** (`ff-browser-viewers`): the manual **viewer nodes** (`VIEWER_NODE_TYPES`, core charts
  first, then discovered package viewers) — see [Viewer Nodes](#viewer-nodes-retenodesviewer-nodets).
- **Widgets pane** (`ff-browser-widgets`): functions whose output is a `widget` (`funcOutputsWidget`),
  also kept out of the categories.
- Search input (top of the toolbox, with a **clear ✕**, `ff-browser-search-clear`; placeholder advertises the cross-tab scope) + the catalog-header group-by button. **Default mode is `category` ("what it does")**; other modes are `role` / `tags` / `package`. While searching, the browser root carries `data-searching` and CSS collapses the Suggestions strip to a dimmed header (context, not results). Narrow/zoomed toolboxes: tab labels (`funcflow-tab-label` wrap) ellipsize before a count chip can clip, and a `@container` query on `.funcflow-top-tabs` compacts headers+chips (<330px while searching, <240px always). The tab pane is the single scroll container — `d4-tree-view-root` gets `overflow: visible` inside it so the files tree never nests a second scrollbar; and because `d4-tree-view-sticky` hardcodes **white** on sticky folder rows (they must cover content while stuck), the tab CSS re-colors that background to the tray's `--grey-1` — otherwise folder rows paint a white patchwork on the grey collections tray.
- **`categorizeFunc(func, role, packageName?)`** buckets by **domain then signature** (validated against the live catalog — see [docs/func-catalog-snapshot.md](docs/func-catalog-snapshot.md)). `FUNC_CATEGORIES` is also the **tree order** (Data Sources first):
  - **Domain wins (for operations only)**: a function from a `CHEMINFORMATICS_PACKAGES` / `BIOINFORMATICS_PACKAGES` package (in [type-map.ts](src/types/type-map.ts)) groups under **Cheminformatics** / **Bioinformatics** — via `domainCategory(pkg, inputTypes)`, which routes it there **only if it takes a dataframe/column input** (`isDomainOperation`); a chem/bio *source* (produces a table from scalars — a DB fetch, generator, or query) falls back to its signature category (Data Sources). It gets the matching title-bar color (pink / deep-purple). `DG.DataQuery` instances are filtered from the tree entirely into the **Queries pane**. Everything else falls through to the signature categories:
  - **Data Sources** — outputs a table, **0 table inputs** (OpenFile, DB queries). A join is *not* a data source.
  - **Combine Tables** — **≥2 table inputs** (JoinTables, LinkTables).
  - **Transform Tables** — 1 table in → table out, or table in → no output (Aggregate, Unpivot, FilterRows).
  - **Column Operations** — outputs column/column_list (AddNewColumn, descriptors).
  - **Compute Values** — outputs a scalar. **Visualize** — viewer/view/widget/graphics (or role `viewer`). **Other** — the rest.
  - **Workflows** — saved flows (`DG.Script` with language `flow`, `isWorkflowFunc` in
    [node-factory.ts](src/rete/node-factory.ts)); checked before everything else (their signature
    would misfile them under Data Sources) and forced in **every** group-by mode, not just
    category — a flow's role/tags/package say nothing useful.
- **Section order** (fixed in `render()`; Files/Queries/Workflows live in the top tabs, not here): **Cheminformatics / Bioinformatics** (`DOMAIN_CATEGORIES`, the science first), the task categories ordered by `FUNC_CATEGORIES` in category mode / alphabetical in other modes (**minus `Other`**), Viewers, Widgets, the built-ins **Inputs / Outputs / Constants / Utilities**, then the **Other** catch-all, and **Debug last** (`renderBuiltinNodes(acc, titles)` takes the section titles so Debug can be emitted separately). Every section shows an item-count badge (`addCountPane`); all start collapsed. Searching "chart"/"plot"/"graph"/"viewer" (≥3 chars) surfaces the whole Viewers pane (synonym match in `renderViewersSection`). (The **Comparisons** group is currently hidden from the toolbox — its nodes stay registered so saved flows still load.)
- **Parameter descriptions**: `FuncNode` captures each slot's description (`getParamDescription` → `inputDescriptions`/`outputDescriptions`) and the source package (`dgPackageName`) from the live `DG.Func`. The node component shows them as socket-row `title` tooltips; the property panel's input rows use `buildFuncInputTooltip` (which reads the same description) and the header chips row shows a **Package** chip (`ff-prop-func-package`).
- **Parameter captions (display only)**: `getParamDisplayName(prop)` resolves an input's **display label** — its declared `caption` (`options.caption`, else a `friendlyName` that **differs from the raw name** — the Dart getter is `friendlyName ?? name`, so an equal value is just the fallback), else the **humanized name**: `propertyNameToFriendly` in [utils/naming.ts](src/utils/naming.ts), a **TS mirror of core** (`capitalizeWords(camelCaseToWords(n.replaceAll('.', ' ')))`, helpers from `prop_gen_annotation.dart`; no digit-splitting; ONE deliberate deviation: all-caps acronym words are preserved — `'MW'` → `'MW'`, `'maxMW'` → `'Max MW'`, where core would fold to `'Mw'`) so a caption-less `maxNumOfSomething` reads `Max Num Of Something` exactly as `ui.input.forProperty` shows it. Additionally `createNode` runs `humanizeSlotLabels`: any slot whose **label still equals its raw key** (built-in nodes' `table`/`value`/…, func real outputs) gets the humanized label — declared captions and the `→` pass-through markers are untouched, and exec-port labels (`before`/`after`) differ from their keys anyway. Used for the **node slot labels** and the **context-panel** field labels: the "(connected only)"/"connected" info rows, the `ui.input.string` caption for `column`/`column_list` (`createColumnFieldRow` `caption ?? label`) and `string_list` (`createStringInput`'s `caption` arg), the utility **Configuration** rows (display `caption` args on `createTextarea`/`createNumberInput`/`createToggle`), and the Connections-pane row/endpoint names. `ui.input.forProperty` (primitives + `list`) already reads the caption itself. **Identity is never affected** — `inputValues`, connections, `data-param`/test-ids, and compiled args all stay keyed by `prop.name` / the slot key.
- Item tooltips: built-ins use `<description>. Double-click to add`; DG functions show `func.description (packageName)`.
- **Sections are a platform `ui.accordion`** (`FunctionBrowser.accordion`, rebuilt each render): the keyed accordion (`TOOLBOX_ACCORDION_KEY = 'funcflow.toolbox'`) restores/persists expanded pane state **itself** in `localStorage['Accordion:funcflow.toolbox']`, keyed by **pane name** — no manual expand bookkeeping. Pane content builds **lazily on first expand** (`addSection`'s `getContent`); category counts use `addCountPane` badges (the pane name stays the bare title). Per-connection query groups are a **nested accordion** (`FunctionBrowser.queriesAccordion`, key `funcflow.toolbox.queries`). Pane headers keep `data-section` + `ff-browser-section-<title>`; an expanded header carries the `expanded` class (what `untilSectionExpanded` polls). **Search forces all panes open on an *unkeyed* accordion** so forced states never persist. Only the group-by mode still lives in `funcflow.browser.v1`. Headers pass `allowDragOut: false` (pane drag-out would fight item drag-to-canvas). Tests must **expand a pane before querying its items** (lazy content).

### Suggestions pane ([panel/suggestion-pane.ts](src/panel/suggestion-pane.ts) + [suggest/suggestion-engine.ts](src/suggest/suggestion-engine.ts))

The bottom 25% of the toolbox (`ff-suggest-pane`, appended after the browser tree) — styled as a distinct **assistant surface** (accent top edge, blue-tinted body, lightbulb header) so it doesn't read as another catalog section. Items are **thin one-line rows**: the action label + the inline muted reason (CSS `— ` lead-in; the reason span needs `flex: 1 1 auto !important` — core css forces `flex-shrink: 0` on spans in ui-div flex rows, which would hard-clip instead of ellipsizing). With zero suggestions the pane shrinks to its hint text (`data-empty`); the caret minimizes it to the header strip, state in `localStorage['funcflow-suggestions-collapsed']`. Shows the ≤10 (`MAX_SUGGESTIONS`) next steps ranked from the **full canvas context**. Items behave like toolbox catalog rows: **double-click** creates the node next to its (first) source, and they are **HTML5-draggable onto the canvas** — the whole `Suggestion` travels as JSON under `FF_SUGGEST_MIME` (its own DataTransfer type; the browser's `FF_DRAG_MIME` carries only a typeName), so a drop still applies the wiring and prefill, just at the drop point. Both paths land in `FuncFlowView.applySuggestion(s, at?)` — prefills its inputs and wires the suggested connections; prefills report via `notifyNodeParamsChanged`, so live-by-default nodes autorun.

- **Two halves**: `collectSuggestContext(flow, exec, focusNodeId, cell)` (async — reads the live editor + captured `__ffFlowLive` values into a plain `SuggestContext`) and `computeSuggestions(ctx)` (pure rule pipeline — unit-testable with hand-built contexts, [tests/suggestion-tests.ts](src/tests/suggestion-tests.ts)).
- **Context signals**: the selection (fresh from `flow.getSelectedNodeIds()`), the **focus node** (last clicked — outlives a deselect), each candidate node's **dataframe output** (real output first, else the first dataframe **pass-through**; captured live value → columns → **semantic types**, running `detectSemanticTypes` once if none set), scalar outputs, the **preview cell last clicked** (`setPreviewCellFocusHandler` in [value-inspector.ts](src/execution/value-inspector.ts) — every preview grid reports `onCurrentCellChanged` with the column's semType + value), canvas packages/domains/func-names, and the **existing wiring** (`wiredTargets` — a suggestion whose every source already feeds a node of that type is suppressed). With nothing selected the scan falls back canvas-wide, so the pane fills right after a run.
- **Rules are data-driven from catalog signatures** (no per-package lists): R1 — a column with semType *S* + a catalog func declaring `column {semType: S}` and a dataframe input → suggest, wire the table, **prefill the column param** (Molecule → Chem descriptors/properties/…, Macromolecule → Bio toAtomicLevel/MSA/…, PDB_ID → structure fetch; `FEATURED_FUNCS` float the canonical ops). R2 — the clicked preview cell's semType matches a scalar input (`string {semType: Molecule}` → Chembl/SureChembl searches) → suggest with the **value prefilled**. R3 — ≥2 selected table-bearing nodes → every func with ≥2 dataframe inputs (Join/Link boosted), **wired to both**; selecting two tables is the most explicit intent signal, so `SCORE.twoTables` (115) outranks even a fully-boosted semType hit (100 + 6 + 2 + 3) — combiners always lead the list. R4 — a single table → the top `COMMON_NEXT_ORDER` steps (capped at `COMMON_NEXT_CAP` so plumbing never swamps the 10 slots) + viewers picked by column stats (≥2 numeric → Scatter Plot, categorical → Bar Chart, always Grid) + Table Output. R5 — scalar-only focus → Value Output. Empty canvas → Table Input / Open File. Scores in the exported `SCORE` map; domain-continuation and selected-table bonuses on top; dedup by typeName keeps the max.
- **Refresh triggers** (debounced 250 ms in the pane): node select/deselect, **`onSelectionChanged`** (the editor callback for selection changes that bypass `nodepicked` — marquee, Ctrl+A / Ctrl+Shift+A, modifier-click removals, programmatic selects; required because the marquee's release is swallowed by `stopImmediatePropagation` before any container listener sees it), `onGraphChanged` + `onGraphEdited` (params), `ExecutionController.onNodeStateChanged` (fresh captured values), canvas `pointerup` (empty-canvas-click deselects), and preview-cell clicks.

### Catalog inclusion ([node-factory.ts](src/rete/node-factory.ts))

`shouldIncludeFunc(func)` admits a function into the catalog when **any**: `meta.includeInFlow: true` on the function (opt-in); it is a **saved flow** (`isWorkflowFunc`) or a **query** (`DG.DataQuery`, unless its package ∈ `DEV_TEST_PACKAGES`) — included by kind; or `func.nqName` ∈ [`INCLUDED_FUNC_NQNAMES`](src/rete/included-funcs.ts) — the curated, hand-editable include list frozen from what the old deny pipeline produced live (~2,357 raw → ~264 listed package/core functions). `meta.includeInFlow: false` wins over everything. Everything not listed and not opted in — dev/test packages, panels, sketchers, dialog wrappers, scalar helpers — simply stays out. Locked in by [tests/function-browser-tests.ts](src/tests/function-browser-tests.ts); the shape of the original list is documented in [docs/func-catalog-snapshot.md](docs/func-catalog-snapshot.md).

### Theme (CSS)

Spotfire-inspired light theme:
- White nodes with pastel title bars (per `dgNodeType` or per-role identity hue, softened by `pastelize` — vivid originals survive on the minimap and sockets).
- Soft drop shadow (`box-shadow: 0 3px 10px rgba(0,0,0,0.1)`), rounded `border-radius: 8px`.
- Selection: blue 1.5px border + outer halo.
- Background: `#ebedf2` with subtle dot grid (programmatically generated PNG data URL, applied inline by `FlowEditor`).
- Sockets: 14px white chip with a Column Manager-style single type letter (`t` table, `s` string, `i` int, `d` double, …) and ring, both in the type color (`--socket-color` var set inline by `FlowSocketComponent`; letter from `getSlotLetter`); hover scales 1.25×; compat highlight turns the chip green with a white letter. Order/exec squares stay bare gray squares.
- Pass-through sockets: dashed white border, faded label.
- Connections: cubic Bézier SVG path, 2.5px wide. **Stroke color is set per-connection from the source slot's DG type** — `FlowEditor.styleConnectionElement` runs on every `rendered` signal and writes the color into the `<path>` attribute. This way every connection visually carries its data type.
- Connection states (`data-status="active"`/`"completed"`/`"errored"`/`"stale"`): `active` adds the marching-dashes `@keyframes ff-flow-march` animation to show data flowing through the edge; `errored` overrides the stroke to red; `stale` dims and dashes the path.

### Interaction

- **Selection — mirrors the platform's `selectRows` / `areaSelector` (d4 `viewer_utils.dart`)**: plain click selects a node exclusively; **Shift+click adds** to the selection; **Ctrl+click toggles**; **Ctrl+Shift+click removes**; **Shift+drag** on empty canvas draws a marquee (platform look: black stroke, lightBlue 50% fill) that **adds** every intersecting node — **Ctrl held at mouse-up removes** them instead; the marquee never replaces the selection. **Ctrl+A / Ctrl+Shift+A** select / deselect every node. Empty-canvas click clears (rete default). Implementation: rete's `nodepicked` can only ADD, so `accumulating.active()` admits any modifier (plus clicks on an already-selected node — group drag must keep the group) and the removal half (Ctrl toggle-off, Ctrl+Shift remove, plain-click collapse of a multi-selection) runs in a capture-phase window `pointerup` tracker on a clean release (< 4px movement — a drag keeps the group). The marquee's `onUp` calls `stopImmediatePropagation()` so the AreaPlugin's always-on window pointerup listener doesn't count the release as an empty-canvas click and `unselectAll` what was just selected. **Re-click dedupe is host-state-aware**: re-picking the already-selected node (click again, grab to drag — `nodepicked` and the strip-chip click both) skips `onNodeSelected` only while the host's `isNodeContextCurrent(node)` callback says its panels still show the node; the view's implementation returns false when the context panel isn't the shell's current object anymore (a tab switch replaced it), when it shows a different node, or when the node has a renderable captured output the unpinned preview isn't showing — so a re-click *restores* a stale context instead of being swallowed by "already selected". No callback (headless/test editors) → same-pick never re-fires. Tests: [selection-tests.ts](src/tests/selection-tests.ts).
- **Collapse / expand**: click the **caret** (`▾`/`▸`) at the right of the title bar. The status dot is now **display-only** (U7 — so clicking the run indicator never folds the node out from under you). Sets `node.collapsed`; the React component re-renders. Collapsed nodes still expose their socket DOM in a hidden absolute-positioned row at the title bar's left/right edges so existing connections keep their endpoints.
- **Plain-language node status** (U5): below the title, completed/running/errored/stale nodes show a short line — `node.statusText`, set by `ExecutionVisualizer.statusLabel(status, detail)` (e.g. *Running… / Done · 1,204 × 8 / Error / Out of date*). The row/col detail comes from the captured `ValueSummary` via `summarizeOutputs` in the controller. Shown collapsed too. Idle → empty.
- **"Needs input" hint** (U6/U5b): when a node is idle/stale and a *requirement* is unmet, an amber hint line ("Requires: table, molecules") replaces the status line and the status dot turns amber (`data-attention="true"`). Requirements are two kinds: **required inputs** — **any** non-optional input with no declared default, neither connected nor filled (`FuncNode.requiredInputs`; optionality = Dart `FuncParam.isOptional` read reflectively via `grok_Property_Get` / `nullable` / options `{optional: true}` — see `isInputOptional`; bools and list-likes are exempt since they always hold a value, and a required numeric seeds `null` rather than 0 so "unset" stays detectable; viewers list `['table']`; **annotation override**: a leading **(dataframe, column)** input pair is forced required even when declared nullable — platform mis-annotation is rampant (Chem:bitbirchClusteringTopMenu marks both `table` and `molecules` nullable) and such a function is meaningless without its data) — and **required properties** (`FlowNode.requiredProps`: panel values that must be set, e.g. Select Column's `columnName`, Select Columns' `columnNames`, Select Table's `tableName`; Add Table View adds `requiredInputs:['table']`). Computed at render time by `nodeMissingRequirements(node, isConnected)` = `missingRequiredInputs` ⊕ `missingRequiredProps` ([scheme.ts](src/rete/scheme.ts)) — the **same** predicate the run-readiness gate uses (a hinted node is exactly one the run skips). `FuncFlowView.refreshNodeHints()` re-renders all nodes on `onGraphChanged` **and on a `params-changed` edit** (which does NOT fire `onGraphChanged` — without it, filling a required value left the hint up until something else happened to re-render the node), so it tracks both wiring and values live. **Adding a required input/prop to a new node type automatically flags it in the hint and excludes it from runs.** A requirement the generic checks can't express (e.g. "this JSON must cover every property of the chosen profile") goes in **`FUNC_NODE_VALIDATORS`** ([utils/func-input-overrides.ts](src/utils/func-input-overrides.ts)), keyed by `nqName` and returning the labels of what's missing; `FuncNode` stamps it on the node as `extraValidator`, so `scheme.ts` never imports the panel. Such a validator must be **synchronous** (it runs on every render and in the run gate). When readiness depends on something only an async lookup can answer, **fail closed and resolve in the background**: return a "reading…" requirement, start the lookup (deduped in a `WeakMap` keyed by node identity — the validator runs on every render), and on completion cache the answer and call `node.editorBridge?.notifyParamsChanged(id)` so the hint and the run gate recompute. Failing *open* on the unknown is what let an unconfigured MPO node run: a flow never opened in the panel and never run had nothing cached, so the check waved it through. Cache such answers in a module-level `WeakMap`, **not** in `node.properties` — those serialize, so a lookup landing would dirty a flow nobody edited.
- **Data counts on wires** (P0.2): after a run, each data connection is labelled at its midpoint with what flowed through it — tables read **"N × K"** (rows × cols), columns the bare count (`_count` stuffed into the payload, rendered as `<text class="ff-edge-count">` by `FlowConnectionComponent`; set by `ExecutionController.labelOutgoingConnections` / `connectionCountLabel`, cleared on edit/re-run via `FlowEditor.clearConnectionLabels`). Works for **every table-carrying port, pass-throughs included**: `emitFuncStepInstrumented` adds a dims-only `"<in>__pt": __ff_dims(...)` entry (rows/cols, no clone) per dataframe pass-through to the node-complete outputs, and utility/viewer summaries are keyed by their output **slot key** (not the variable name — the same key `labelOutgoingConnections` and the port-preview lookup use). `__pt` entries are bookkeeping only: `value-inspector.ts` skips them (and tolerates nulls) in the context-panel meta and the docked previews.
- **Inspect anywhere** (P1.1, the slice-compile keystone): right-click an output port → **"Run up to here & preview"** runs only the slice up to that node and opens its data. `sliceUpTo(flow, targetId)` ([graph-compiler.ts](src/compiler/graph-compiler.ts)) = the target + all transitive predecessors; `EmitOptions.onlyNodeIds` filters the emitted steps to that set (the set is closed under ancestors, so no surviving step references a dropped one); `ExecutionController.previewNodeData` runs it (skips global validation) and focuses the node on `run-complete` via `pendingPreviewNodeId`.
- **Context menu (right-click on a node)**: Run up to here & preview (when `onPreviewNode` is wired — same slice-compile as the output-port menu, just more discoverable) · **Rerun this node only** (when `onRerunNode` is wired AND `canRerunNode(id)` — re-executes just this node from captured upstream values, see the live-value registry above) · Collapse/Expand · Duplicate · Copy (fills the same clipboard as Ctrl+C; a node inside a multi-selection copies the whole selection) · Delete. Right-click on a connection: Delete connection. Built with `DG.Menu.popup().item(...).separator().show({causedBy: ev})` so the platform handles positioning, dismissal, and styling. Trigger comes from `area-plugin`'s `contextmenu` signal — `data.context` is `'root'` / a `FlowNode` / a `FlowConnection` and we branch on it.
- **Delete key (or Backspace)**: removes every selected node and all connections touching it. With no nodes selected, it removes the **last-clicked annotation** instead (`activeAnnotationId` — armed on any pointerdown inside an annotation, shown as the same blue ring nodes get via `.ff-annotation-active`, disarmed by a press anywhere else or Escape; node selection always wins). The handler is registered on `window.keydown` and skips events whose target is an `<input>`/`<textarea>`/`<select>` or contenteditable (the annotation title) so typing never deletes things.
- **Arrow keys** (same keydown handler): nudge every selected node by `NODE_NUDGE_STEP` (10 canvas units); **Ctrl/Cmd+arrow pans the canvas** by `CANVAS_PAN_STEP` screen px instead (content shifts opposite to the arrow so the view "moves" with it). Nudges raise `suppressSnap` around their `area.translate` calls: the drag snap applies to any *picked* node and a clicked node stays picked, so without it a 10px step got re-rounded to the 20px grid (537 → 547 → 540) or captured by an alignment guide — the node looked stuck. Minimized-group members and strip-pinned output rows are excluded from the nudge.
- **Copy / paste / Esc** (same keydown handler): **Ctrl+C** snapshots the selected nodes — deep-copied payloads plus every connection whose both endpoints are selected (data, pass-through, and order edges) — into the per-editor clipboard (`GraphClip`; skipped when a live text selection exists, so copying text still works); **Ctrl+V** materializes it offset 30px·pasteCount down-right, dedupes output `paramName`s / SetVar `variableName`s against the shared variable namespace (`dedupeVariableName` — the validator would flag duplicates as errors), and selects the copies so they're immediately draggable as a group; **Escape** clears the selection. The context menu's **Duplicate** goes through the same `duplicateNodes(ids)` — right-clicking a node inside a multi-selection duplicates the whole selection with its internal connections. This relies on the non-primary-button guard (`guardNonPrimary` in `installPointerDownTracker`) swallowing BOTH pointerdown and pointerup of right/middle clicks on nodes and sockets in the capture phase: the node view ignores non-left buttons, so the gesture would otherwise bubble to the area, whose selectable extension counts pointerdown→pointerup with <4 moves as an empty-canvas click and unselects all (its pointerup listener is on `window`, hence both halves). The `contextmenu` DOM event is separate and still opens the menu.
- **Annotations carry their contents** ([rete/annotation.ts](src/rete/annotation.ts) + `annotationCargo` in [flow-editor.ts](src/rete/flow-editor.ts)): dragging an annotation body also moves every node whose **center** sits inside the rect (output rows excluded), annotations **fully contained** in it, minimized group **cards** whose center is inside (their hidden members travel too — a card must never separate from its members), and the waypoints of connections between carried nodes. The cargo is computed at **drag start** (stateless capture — nothing persisted, nothing to go stale): a node dragged out simply isn't inside at the next grab. Carried nodes go through `area.translate`, which skips the snap interception (only *picked* nodes snap), so relative geometry is preserved. **Styling** lives in the annotation's right-click menu: a 13-color palette (`ANNOTATION_COLORS`, Material 100-level bg / 700-level border pairs — `borderForBackground` falls back to blue for unknown colors) and a **Title size** group (`ANNOTATION_TITLE_SIZES`, 11–26px; default 13, `ANN_DEFAULT_FONT_SIZE`). Both are **radio groups** (`radioGroup` in `IMenuItemOptions` — bare `check` renders independent checkboxes; use `radioGroup` for one-of-many menu choices). The menu also has a **Pinned** checkbox: a pinned annotation cannot be moved (body drags fall through to the canvas pan — the point: navigating a zoomed-in view full of annotations) or resized (handle inert + hidden via `[data-pinned]` CSS), and a carrier annotation leaves pinned ones behind (`annotationCargo` skips them); title editing and Delete-arming still work. All three go through public `FlowEditor.setAnnotationColor`/`setAnnotationFontSize`/`setAnnotationPinned`, which fire `onGraphChanged` (a restyled note is an unsaved change). `fontSize` (omitted at the default 13) and `pinned` (omitted when false) serialize in the annotation doc — same tidy-save pattern as `autorun`.
- **Node groups** ([rete/node-group.ts](src/rete/node-group.ts) + the `node groups` section in [flow-editor.ts](src/rete/flow-editor.ts)): select ≥2 nodes → **Ctrl+G** or context-menu *Group selected* wraps them in a titled frame; **Ctrl+Shift+G** / *Ungroup* dissolves it (members stay). **Editor-level like annotations — the graph stays flat**: members remain real nodes/connections, so compiler, execution, invalidation, autorun, and script emission are untouched. The **expanded frame** (background element behind the nodes, like annotations) auto-fits the member bbox (`fitGroupFrame`, rAF-coalesced refits on `nodetranslated`) and drags by title bar or body — the editor translates the members (+ internal waypoints) and the frame follows via the refit path. The **caret** (or double-press on the card) minimizes: member views and fully-internal connection wrappers get `.ff-group-hidden` (the wrapper element persists across React re-renders), boundary wires re-anchor to **card-edge dots** (one per distinct boundary socket; `listenGroupableSocket` wraps the DOM socket watcher — same pattern as the output strip's `chipSocketSubs` — swallowing DOM positions while the node hides and pushing `groupSocketAnchor` card anchors instead, refreshed on card drags via `notifyGroupSockets`), and the card shows title + description + an **aggregate status dot** (running > errored > stale > all-completed; refreshed from `updateNode`, which every `ExecutionVisualizer.highlightNode` goes through). Card drags translate the hidden members live, so **maximize simply un-hides** — contents track the card's travels; `area.update('node', …)` on each member makes the DOM watcher re-measure and release the card anchors. Double-press detection is pointer-based in the drag handler (`preventDefault` on pointerdown suppresses the browser's compatibility `dblclick`): title → rename, description → edit, elsewhere on a minimized card → maximize. Membership is explicit (drag members freely inside; *Remove from group* on the node menu); a member's `noderemoved` shrinks the group, empty dissolves it; *Tidy layout* re-runs `layoutGraph` over just the members anchored at the bbox top-left. Consistency: Ctrl+A / rect-select / snap targets skip hidden members, `zoomToFit` switches to a manual model-coordinate fit when a minimized group exists (hidden views measure at 0,0), the minimap draws the card instead of hidden members, `autoLayout` maximizes all groups first, `guardNonPrimary` covers `.ff-group`/`.ff-annotation` so right-clicks don't clear the selection, and empty-`.flow`-load groups re-apply minimized state (`createGroup` with `opts.minimized`, late-mounting internal wires hidden by the `tagConnectionElement` hook). Persisted as the optional `groups` field (memberIds remapped through the loader's idMap). Tests: [group-tests.ts](src/tests/group-tests.ts).
- **Drag from toolbox**: `ui.makeDroppable` on the canvas container — accepts `DG.FileInfo` (creates an `OpenFile` node with `inputValues['fullPath']`, titled `<label>: <fileName>` so several stay tellable apart — cosmetic, mirrors the Uploaded File node's `file.name` title; a later **completed run restamps** the title from the current path (`refreshOpenFileTitle` in the `onNodeStateChanged` fan-out) — but ONLY while the title is still machine-stamped (`<display name>: <file>`); a user-renamed node keeps its name (restamping unconditionally silently erased custom titles on every run)) or `DG.Func` (looks up the registered factory by func name). The node is placed **at the drop pointer** (`args.dropEvent` → `addNodeByTypeAtDrop` → `addNodeByTypeAt(typeName, clientX, clientY)`), matching the native-drag behavior; only double-click / programmatic adds fall back to center. Native HTML5 drag from the FunctionBrowser carries the typeName via the `FF_DRAG_MIME` data type; the canvas drop handler reads it and calls `addNodeAt` with the drop point.
- **Snap-to-grid + alignment guides**: `nodetranslate` is intercepted in `FlowEditor.wireEvents` — `computeSnap` returns either an alignment-snapped position (when an edge/center is within `alignThreshold` of another node's edge/center) or a 20px grid-snapped position. While dragging, dashed guide lines on a screen-space overlay (`.ff-guide-overlay`) mark the alignment axes; hidden on `nodedragged`.
- **Pan-to-new-node**: `addNodeAtCenter` calls `panToNode(id)` after one rAF, translating the AreaPlugin so the freshly-added node is at viewport center.
- **Overview minimap** (bottom-right): a screen-space SVG overlay built by `FlowEditor.installMinimap` (sibling of the guide overlay in `this.container`, *not* in the transformed canvas). Draws each node as a small rect (title color) plus the current viewport rectangle; click/drag pans (centers the viewport on the clicked graph point — the nav mapping is the exact inverse of the draw transform, `(mm - offset) / scale` with NO extra `+min`: `offsetX/offsetY` already fold in `-min*scale`, and double-counting it panned targets down/right by the graph origin). Redraws are rAF-coalesced via `scheduleMinimapRedraw`, hooked into the area pipe (`translated`/`zoomed`/`render`/`nodetranslated`) and graph-change events. **Clicking anywhere on the header** minimizes it to the title bar (`data-collapsed`; the chevron is just an affordance). It's always present — there's no hide-entirely option. `FlowEditor.setMinimapCollapsed(bool)` sets the state programmatically; `FuncFlowView.setMinimapCollapsed(bool)` queues it until the (async) editor exists — used by `openCreationScriptFlowDialog`, which opens minimized in the dialog and expands on **Open In Editor**. The fit transform is stashed on the svg `data-*` so click→canvas mapping reuses it. rect-select and double-click-to-fit skip `.ff-minimap`.
- **Connect-mode highlighting** (`beginConnectHints`/`endConnectHints`): on `connectionpick`, the container gets `.ff-connecting` (dims every `.ff-node`), the drag origin gets `.ff-node-source`, and each opposite-side socket that's type-compatible (via `TypedSocket.isCompatibleWith`) gets `.ff-socket-compat` with its node `.ff-node-compat` (green glow). Symmetric: output picks light compatible inputs, input picks (existing-connection tail) light compatible outputs. Exec-order ports are excluded from *data*-drag hints — but an **order drag** (pick on an exec port) takes its own branch: every other node gets `.ff-node-compat` and its **opposite exec square** gets `.ff-socket-compat` (any node is a legal run-order neighbor), plus the container gets `.ff-connecting-order` so the normally hover-only squares stay visible for the whole gesture. Cleared on `connectiondrop` and on a safety `pointerup` (covers Esc-cancel).
- **Drop-on-node shortcut**: an output drag that misses every socket but lands on a node body connects to that node's **sole** compatible, unwired input (`soleCompatibleInput` → `addConnectionByKeys`) — no pixel-hunting for the dot, and it works on collapsed nodes whose pins aren't drawn. Zero/several candidates → no-op (aim at a pin); only empty-canvas drops fall through to the suggestion menu. The node under the drop is found via `document.elementsFromPoint`. **Reverse direction too**: an *input* drag (a fresh drag out of an input socket — tracked as `dragInSource` on `connectionpick` side `input`) dropped on a producer node's body connects from that node's one obvious output via `soleCompatibleOutput`: the **sole compatible real output wins**; only when no real output is compatible does the **sole compatible pass-through** qualify (e.g. a table drag onto AddNewColumn → its `table__pt`, since its real output is a column). Zero or several candidates in the winning group → abort; already-wired outputs stay eligible (outputs feed many consumers). Empty-canvas input drops open the **reverse suggestion menu** (`openReverseSuggestionMenu` → `findNodeTypesProducingOutput`): every node type with a compatible **output or pass-through** (probed via `getOutputTypesForType`, split real vs `__pt`), ranked with the same context heuristics but with the terminals swapped — **Property Input leads outright when the dragged input sits on a DG-function node** (`targetIsFuncInput` — it will mimic that parameter on connect), then tier 0 the **matching Input node** (Table Input for a table drag), tier 1 the science in play, tier 2 **Data Sources** funcs + `COMMON_NEXT_FUNCS`, then built-ins, then the rest; within a tier **real-output matches precede pass-through-only threaders** (`realOutput`), then exact-over-wildcard, used-func float, alphabetical. Picking one creates the node at the drop point and wires its first compatible output (real over pass-through) into the dragged input. **Order drags get the shortcut too**: an exec-out drag dropped on a node body connects to that node's `__exec_in` (always present, accepts many predecessors — unambiguous), an exec-in drag dropped on a body connects from that node's `__exec_out`; exact duplicates are skipped (`hasConnection`) and empty-canvas order drops are a no-op (no suggestion menus — nothing "produces" an order signal).
- **Drag-out suggestion menu**: pointerdown on `.ff-socket-row-output .ff-socket` records the source slot; if pointerup lands on empty canvas (not a node, not a socket) AND no connection was created in between, [`openSuggestionMenu`](src/rete/flow-editor.ts) opens a searchable popup of every node type whose first input is type-compatible with the dragged source. **Ranked by canvas context** (U9; `findNodeTypesAcceptingInput(sourceType, SuggestionContext)` — the context carries the drag-source's package, all canvas packages, and all canvas func names, built in `openSuggestionMenu`): tier 0 Value Output; tier 1 **the science in play** — Cheminformatics/Bioinformatics funcs (by `funcCategory`) when the drag source's package is of that domain (`domainSection`), falling back to any domain already on the canvas for domain-less sources (OpenFile, utilities); tier 2 common next-step funcs (`COMMON_NEXT_FUNCS` — Join, AddNewColumn, Aggregate, Filter, …); tier 3 other built-ins; tier 4 remaining DG funcs. Within a tier: **exact type match** (an input slot equals the dragged type, vs a `dynamic`/`object` wildcard — the `exact` flag) → **already-used-on-canvas** funcs → alphabetical. **Labels match the toolbox**: a DG func shows its **friendly name** with the **"what it does" category** in parentheses (`funcCategory(info)` — the cached domain→signature routing, so `Add New Column  (Column Operations)`, never the raw `funcName (Uncategorized)` role segment from the typeName); built-ins show their plain name. **On top of the heuristic tiers, the toolbox suggestion-engine's picks for the drag-source node lead the whole list** (`FlowEditorCallbacks.getSocketSuggestions`, wired by the view to `collectSuggestContext`/`computeSuggestions` filtered to suggestions wired *from* that node; time-boxed 600 ms so a slow context read never delays the popup): they appear in engine order with the pane's reason inline (`.ff-suggest-item-suggested`/`-reason`, `prioritizeCandidates` in node-factory.ts) and picking one also applies the suggestion's **prefill** (column names etc., reported via `notifyNodeParamsChanged`) — the menu and the Suggestions pane must agree on "what's next". **The popup search covers the same fields as the toolbox search** (`candidateMatchesQuery` over each candidate's `searchText`: names/friendly name, `typeName`, description, tags, role, package — whitespace-insensitive on the whole haystack), so "remove column" finds Delete Columns by its description; built-in node descriptions come from the shared [`rete/builtin-catalog.ts`](src/rete/builtin-catalog.ts) (the same defs the toolbox sections render — edit them there). Selecting an item creates the node at the drop point and auto-connects the source to its first compatible input. Compatible-types lookup is cached per node type — see `findNodeTypesAcceptingInput` / `_sampleInputTypesCache` in `node-factory.ts`.
- **Start panel** (U1): an overlay over the empty canvas ([`buildStartPanel`](src/funcflow-view.ts)) — template cards (bundled `files/*.flow` via `_package.files.readAsText`), a Blank-canvas card, a **Create your first flow** button (runs the flagship `load-data-add-column` tutorial), an **Open a flow…** button, a **Recent flows** section (`refreshRecentFlows`: the 10 most recently updated flow scripts via `grok.dapi.scripts.list({pageSize: 10, pageNumber: 1, filter: 'language="flow"', order: '!updatedOn'})`, each row the platform's one-line entity markup — `ui.render(script)` — with a capture-phase click that re-finds by id and `bindScript`s it; reloaded on every hidden→shown edge, empty/erroring silently), and a discovery hint whose inline link launches the **interface tour**. (Importing a table's creation script is still available from the ribbon's Flow menu.) `updateStartPanelVisibility()` shows it whenever the canvas has neither nodes nor annotations (annotations count as content — the overlay sits over the canvas and swallows clicks, so re-showing it over a note made the note unclickable); hooked into `onGraphChanged`, `initEditor`, `newFlow`; the ribbon **Flow › Templates…** re-opens it. Never face a blank page.

## Key Dependencies

- `rete` ^2.0.6 — core data layer
- `rete-area-plugin` ^2.1.5 — DOM container, NodeView/ConnectionView, transform
- `rete-connection-plugin` ^2.0.5 — interactive connection drawing + ClassicFlow type validation
- `rete-react-plugin` ^2.1.0 — React renderer with Classic preset
- `rete-render-utils` ^2.0.3 — `getDOMSocketPosition`, `classicConnectionPath`
- `react` / `react-dom` ^18.3 — for the renderer (NOT used outside `node-component.tsx`)
- `styled-components` ^5.3 — peer dep of `rete-react-plugin`
- `datagrok-api` ^1.27.0 — platform API (external, not bundled)

`react`, `react-dom`, `styled-components`, and all `rete-*` packages are in `dependencies` (not `devDependencies`) — they're runtime-required.

## Development Guidelines

1. **Adding a new built-in node**: subclass `FlowNode` in the appropriate `rete/nodes/*.ts` file, set `dgNodeType` and slot definitions in the constructor, then register a factory in `node-factory.ts` `registerBuiltinNodes()`. Add it to the appropriate `*Nodes` array in `function-browser.ts`. If it generates code, add a case to `emitUtilityStep()` in `script-emitter.ts`. Property tooltips go in `UTILITY_PROP_TOOLTIPS` in `property-panel.ts`.
2. **Adding a new DG type**: add to `DG_TYPE_MAP` in `type-map.ts` (slot type + color); extend `COMPATIBLE_TYPES` if needed.
3. **Modifying script emission**: JS code generation lives in `script-emitter.ts`. The `EmitOptions.instrumented` flag toggles the try/catch + event path. New step kinds need handling in both clean (`emitFuncStep` / `emitUtilityStep`) and instrumented (`emitFuncStepInstrumented` / `wrapInstrumented`) paths. A new **utility** node that should also appear in **creation scripts** needs a branch in `emitUtility` of [creation-script-emitter.ts](src/compiler/creation-script-emitter.ts) (resolve its output to an `ArgValue`); otherwise it falls into warn-and-skip.
4. **Adding execution visual states**: extend `NodeExecStatus` in `execution-state.ts` and add a CSS rule `.ff-node-status[data-status="newstate"] { ... }`. Then update `ExecutionVisualizer` to set the status, no JS animation needed (CSS keyframes handle it).
5. **Adding output preview types**: extend the union in `OutputPreviewPanel` and add a case to `classifyOutput` / `buildPreview`. Make sure `getOutputTypeHints()` propagates the right declared type.
