# @datagrok-libraries/bdd — behavioral automation (Gherkin → Playwright)

Feature files bound to the u2/platform vocabulary, compiled deterministically into Playwright specs
that packages own. Authoring guide: `README.md`. Design record and rulings:
`core/docs/features/ui2/automation/BRAINSTORM.md`; the round-by-round history and the postmortems:
`core/docs/features/ui2/automation/VIEWERS_ROUND_2026-09.md`; the u2 selector contract:
`core/docs/features/ui2/AUTOMATION.md`. A viewer's areas and readings are in its own
`core/client/d4/lib/src/viewers/<viewer>/CLAUDE.md` "Automation surface". Translating old specs is
the `/bdd-translate` skill.

## Layout

```
bin/grok-bdd.js         launcher: the package-local install first, else this one; runs dist/src/cli.js
src/project.ts          a project = a dir with features/ (a package's bdd/, or the library root); bdd.config.json {tiers, audits}
src/discover.ts         imports binding modules (library: this build's bindings/; project: .ts through tsx), maps step fn → export
src/gherkin.ts          @cucumber/gherkin → flat model (And/But resolved, outlines expanded, rule backgrounds folded)
src/registry.ts         Given/When/Then, element(), context(), kind(), dataset(), defineParameterType(); one global registry
src/u2-vocabulary.ts    the manifests' kind entries → one kind per noun, merged with bdd's overrides (registerU2Kinds)
src/nouns.ts            phrase (+ context) → NounRef (pure; shared by compiler and runtime)
src/match.ts            cucumber-expressions matching + specificity
src/compile.ts          FeatureModel → *.test.ts (feature(test) session, test() per scenario, @journey = one test)
src/states.ts           the {state} list, shared by the assertions, the parameter type and init's VS Code settings
src/init.ts, src/cli.ts init | compile [--check] | lint | list-steps | run [playwright args] | guide <features> | link
src/runtime/            args, locate (R9 order, item reveal, BDD_RESOLVE_TRACE), gestures, assertions, u2-state (DG.U2.state
                        reads), layout (the layout audit, geometry claims), operability (DG.U2.operability: the audit and
                        the claim), audit (the automatic audits),
                        harness (session, journey, resetShell, error floor, audits),
                        viewer-runtime (in-page window.__bdd), viewers (readers over it), viewer-pixels,
                        viewer-menus, viewer-legend, menus (top menu), events, functions, patience, failure,
                        server (endpoints the JS API lacks, layouts, fixture families), memory (BDD_MEMORY_LOG),
                        guide (BDD_GUIDE: per-step screenshots, located element or the hit area a gesture aims at, menu stops (hop), the page's own pointer events per stop,
                        pictures taken while typing, dragging and wheeling, a `# caption:` comment's caption, a frame (frameTo) → steps.json; full shell,
                        no test styles; a window under 1600 px at device scale 2; BDD_GUIDE_HELP: the bare shell of a help GIF;
                        BDD_GUIDE_DEMO: a demo clip's shell, the sidebar only; `say`: a `the video says` note;
                        BDD_GUIDE_HIDE: names of entities a film never shows — tree nodes, gallery and item cards)
tool/guide-render.py    steps.json → guide.mp4 / step-NN.png / steps.md / audit.png (+ --gif: guide.gif from the lossless frames,
                        guide-thumb.png of the result, guide-sheet.png; --help: no title, strip, dimming, zoom or Given steps;
                        --demo: 1080p, a wrapped title card, notes over the page, no Given or uncaptioned check, review-sheet.png,
                        timeline.json; --tutorial (`@tutorial`): a demo with the pressed element outlined, and notes as
                        callouts beside their action's element, read at twice a demo's time, up through every action
                        until the next note (timeline.json `notes`, a warning for one gone before its action); a file
                        dropped from disk drawn coming from a small window; --reel: demo clips cut into one video, with
                        its index)
tool/gen-u2-kinds.mjs   the u2 and EMS manifests → bindings/common/u2-kinds.g.ts (npm run vocab; vocab:check compares)
tool/snapshot-kinds.mjs the built kind table → tests/fixtures/kinds-before.json (the compat test's reference)
tool/audit-summary.mjs  a run's report.json (+ BDD_MEMORY_LOG files) → audit findings by rule, feature, scenario; heap per worker
bindings/common/        parameter-types, u2-kinds.g (generated), kinds (registers the u2 nouns with what only bdd knows: Dart
                        selectors and names, legacy aliases, parts, strategy pins; the Dart shell's kinds), steps, u2-steps
                        (claims through DG.U2.state), geometry, session — always loaded
bindings/platform/      the shell: elements, datasets, steps (views, projects and the Save dialog, server fixtures, the second
                        account and signing in as another), data (rows, filter, links between tables), columns, commands,
                        functions, events, workspace (open tables and views, direct links, files in the user's files or a
                        space, a dropped or chosen file), browse (the tree's loading state, favorites,
                        moving by address) — always loaded
bindings/tiers/viewers/ opt-in: steps (properties, menus, areas, pixels, legend, layouts, events, floor), widgets (shared
                        per-viewer steps, the grid, docking and tabbed panels), formula-lines (the Formula Lines dialog and
                        what a viewer draws of its lines), filter-panel
bindings/tiers/molecules/ opt-in: crux (Chem's Crux sketcher wherever a host opens it: its widget, its controls by test
                        id), molecules (a reading or a cell read as a molecule through Chem's engine in effect, a
                        table's semantic types detected) — for the suites whose features draw or read molecules, Chem's and the hosts'
tests/                  node:test via tsx: nouns, compile, project, init, failure, vocabulary (drift, coverage, compat), audit;
                        locate, addressing, u2-state, layout (Chromium over a static page)
playwright.config.ts    the one config every project runs with (BDD_ROOT → testDir/outputDir/storageState; 4 workers);
                        a suite run leaves out the films (@guide with @demo or @tutorial) unless BDD_GUIDE or BDD_FILMS=1
```

## The principle

We test our own platform, not a black box. **When a test would wait, sleep, scan pixels or retry,
a signal or a name is missing in the core, and the fix goes there** (`d4` viewers, `xamgle`, the
js-api) — never a `waitForTimeout` in a step. A signal is computed when it is asked for: a
`getWidgetStatus` or a status provider reads what the widget already holds, and nothing is recorded
per render or watched in the DOM for a test's sake. What was added that way: `viewer.immediateRendering`
and `isRenderPending`, `onContextMenuShown/Closed`, `getWidgetStatus().hitAreas/values/parts`,
`aria-disabled` on menu items, property rows and dialog buttons, `Func.topMenu`,
`d4-balloon-shown`, `grok.shell.autostartsCompleted`, `Resizer.isResizePending`, `data-legend-*`,
`DG.Widget.addStatusProvider` (a package's own areas and readings on a native widget, e.g. the
WebLogo glyphs Peptides draws in grid headers), the annotation regions' `region "<title>" title`
hit areas and `title strip top` / `title strip right` / `region titles shown` readings
(`AnnotationRegionsMixin.addStatus`), `aria-busy` on a gallery grid from a search keystroke until its latest refresh
has drawn (`data_source_card_view.dart`; a gesture on a gallery card or link waits for it).

## What never becomes a feature — hard rule

A feature tests what a user does and sees in the browser. Two kinds of test never go in one — not
when translating, not when looking for gaps, not when a TestTrack case asks for it (lead's ruling,
2026-09-23):

- **Anything that runs a server-side script or compute container, or reaches an outside web
  service**: Python/R/Julia scripts, Jupyter kernels, Docker containers, third-party lookups.
  Examples: Chem Curate, Mutate, IUPAC Name, Generate Conformers, Butina, Synthon Search, the 3D
  Structure and Gasteiger panes (Python); Descriptors and Map Identifiers (the chem-chem
  container); the Identifiers pane (UniChem and PubChem lookups); Bio Molecules to HELM and its 3D
  embedding. The outcome depends on the stand's kernel, containers and network (a cold kernel after
  a restart hangs past any budget; a late error from a lookup fails the next scenario's "no errors"),
  so the suite reports the environment, never the UI. Test the script with a package test. Check the
  code path, not the menu name: a JS-looking command or pane can call
  `grok.functions.call('<Pkg>:<PythonScript>')`; the package's `scripts/` folder lists the scripts.
  A pane builds when expanded, and the expanded state persists in `localStorage` (`Accordion:<key>`);
  the shell reset clears it, but within a journey a scenario that expands a server-backed pane makes
  it build in the later scenarios too.
- **Anything an API test can check** (lead's ruling, 2026-10-06): a function called and its result
  checked, a server outcome no UI shows, a permission or sharing matrix, the cases of a parser or a
  search syntax, the rows a query returns, the numbers an analysis computes, a model's predictions, a
  file's content, what a layout or a project stores. That is an `ApiTests` test
  (`public/packages/ApiTests/src/`), the package's own test (`src/tests/`, `grok test`) or a datlas
  test (`core/server/datlas/test/`). A feature claims the UI part once — the dialog's OK made it, the
  view shows it — and a server read-back stands as the proof of a gesture, never as the subject.
  Before writing, or keeping, a scenario whose Thens are mostly "on the server", or an Outline whose
  Examples permute one rule, find the API test; where there is none, write it there and keep the
  feature to the gesture. A UI scenario an API test already covers is deleted, not kept "for safety";
  the moves still waiting for their test are listed in `API_TESTS_TO_WRITE.md`.
- **What a grid cell renderer draws** (an oligonucleotide duplex, a sparkline, a molecule picture).
  A renderer runs for every visible cell on every paint and also outside the grid (forms, tooltips,
  exports), so it stays fast and keeps nothing for a test; a status provider fed from it costs every
  paint and goes stale when the column is removed or a second column of the type shows. The package
  tests the renderer (`src/tests`, `grok test`); a feature claims what the platform reports around
  the cell — its value, semantic type, menus and panes (ruling of 2026-10-06).
- **Edge cases that permute one rule** (lead's ruling, 2026-11-08). The rule is tested once where it
  lives; a feature claims a dialog's or viewer's use of it once, as steps of an existing scenario:
  - a name that is empty, blank, digits only or has odd characters, in any Save, Rename, New or
    Properties dialog (`friendlyNameToName`, `Validators.notEmpty`, `getRenameDialog`);
  - CANCEL or Escape changing nothing (every dialog writes on OK or SAVE only);
  - a property value out of its bounds (`Property` clamps it: prop_gen and xamgle tests);
  - a viewer with no rows, rows deleted, a column removed or renamed, non-finite values, or a layout
    naming a missing column (the loops over every viewer in xamgle `viewers_test.dart`, ApiTests
    `AI: Viewers: Shared rules`);
  - search or filter syntax (the matcher and filter-grammar tests).
  What a round removes gets one line under `## Won't do` in its folder's MISSING.md. A known failure
  is a last resort: fix the defect, or record it as one `## Still open` line with the claim to add
  once it is fixed; never a new feature file of known failures.

One exception, by the lead's ruling: the Scaffold Tree features stay. The viewer's tree comes from
the Python `GenerateScaffoldTree`, but what they test is the viewer's own UI (checking, colouring,
filtering, editing and removing nodes), which no package test reaches. Similar things should stay/be translated as well, as long as they actually test ui.

A UI walk that an outside dependency interrupts halfway (a tutorial whose last step runs SQL on an
outside host) keeps its UI part: a capability gate (`the stand runs the {string} service`, `the stand
can reach the database of the {string} connection`) goes right before the step that needs it and skips
the rest of the test where the stand has not got it (`test.skip`; `isSkip` in `failure.ts` lets it
through the harness; a journey that skips after a failed scenario reports that failure). Python in
Jupyter stays out even behind a gate (the lead, 2026-10-01): the Scripting tutorial ends before its
run. The service gate reads the health the stand reports (`serviceGap` in `server.ts`); a dev stack
reports none (datlas runs without `checkHealth`), and that lets the test go on rather than skip — a
tutorial, which itself refuses to start on such a stand, gates with the Tutorials project's strict copy. A third gate, `the {string} package is
installed`, is for a package a feature needs but does not test (a Chem demo on a stand without Chem,
as the minimal CI stack is); it may sit in the Background when every scenario needs that package, and
never names the package under test, whose absence is a failure. Two more, agreed 2026-09-30: `the stand has
a reachable {string} connection` for a connection a package brings (its absence skips, unlike the feature's
own fixture connection), and `the stand serves the help pages` before a claim on the help panel (a dev stack
serves none). Nothing else skips, but a test the lead set aside: `@skip` (compiled to `test.skip`), with a
`TODO:` paragraph in the feature's description. A `@known-failure` is pinned to the step it describes
(`@known-failure:<line>`, the feature line): a failure elsewhere fails the test.

A TestTrack case marked `target_layer: manual-only` or `apitest` is never translated. In a
`playwright` case, a scenario of either kind is skipped, and the feature description says so in
one line. A gap hunt counts these as covered elsewhere, not as gaps.

## Everything a feature puts on the server goes — hard rule

A feature leaves the stand as it found it (lead's ruling, 2026-09-24). Whatever it adds or changes
on the server is removed or restored at feature end (`atFeatureEnd`), and swept again when the
feature starts, since a killed run never reached its end; the cleanup reads the server back to
prove it is gone. That covers:

- entities it creates: projects, tables, layouts, queries, scripts, connections, spaces, groups,
  files it uploads, rows or tables it writes into a database;
- what the UI makes on the side: the layout and project a query or script save writes, the chat a
  Chats pane post creates, the grant a Share dialog adds, the picture a Save dialog or the Layouts
  pane stores (`<pictureId>.png`, which the server keeps when the project or the layout goes — the
  library's project and layout sweeps delete it, and the harness deletes every picture the page uploaded
  during the feature at its end, since a project deleted through the UI takes its picture's id with it; the thumbnails the server cuts from it,
  `<pictureId>_<width>.png`, have no delete and stay), the notification a share sends (made with
  Send notifications off unless it is claimed);
- changes to things the feature does not own: a connection's identifiers configuration, a catalog's
  comment, a shared connection's parameters, the account's settings — put back as they were.

A feature that cannot undo what it does (a user cannot be deleted) works on a fixed fixture it makes
once and reuses, never one per run. A change nothing can undo does not go in a feature.

## A feature is fast — hard rule

The whole suite runs on every change, so every second a feature waits is paid on every run (lead's
ruling, 2026-10-06). A feature spends its time on the gestures it tests:

- **Nothing waits a fixed time.** A step waits for the signal that the work is done; a negative
  reads once the source is quiet. A wait that has no signal to end on is a missing signal in the core.
- **Round trips are the expensive steps** — a reload, a sign-in as another account, a project saved,
  closed and reopened, a server computation (a query over a remote database, a model trained, a
  script run): a few seconds each. One is used when it is the subject, never as a proof another
  claim gives (a server read-back proves a save; a reload does not need to).
- **Fixtures go in through the API** (`… is on the server`, `a … named … is on the server`), and are
  put back the same way at feature end; the UI walk that makes them is another feature's subject.
- **Scenarios that share their setup are a `@journey`**: a Background that opens three tables runs
  once, not once per scenario.
- **The smallest table that shows the behaviour**: cars (30 rows), iris (150), demog-1000, not
  demog (5850) or spgi-full, unless the size is the point.
- **`@serial` only when features collide on a shared fixture** — it takes the feature out of the
  parallel lanes.
- **Read the run's JSON report**: a scenario over 10 s or a feature over 30 s is looked at, and its
  slowest step explained (a missing signal, a round trip, a large table, a server computation).

## Invariants — what must not regress

- **One registry, through `dist/`.** Specs import the library by package subpath, project bindings
  by relative path; never mix `src/` and `dist/` in one run. ESM everywhere. One `@playwright/test`
  per run: a package of the pnpm workspace depends on `workspace:^` and resolves the library's copy
  with nothing to link; one outside it depends by path (`file:…`) and `grok-bdd link` makes its
  Playwright the library's copy (redo after `npm ci`). A package's `grok-bdd` loads `dist/`, so it
  stops while a source is newer than its build (`staleBuild` in cli.ts): an "unknown kind" or "no step
  matches" right after a pull is a stale build, and a kind is defined in `bindings/`, not `src/`.
- **One page per worker** (`harness.ts`): `feature(test)` reuses the worker's page, `afterEach`
  resets the shell (first waiting up to 60 s for the command the scenario armed and up to 25 s until the task bar has no progress entry — an
  analysis a scenario left running reopens its closed table and makes it current in the next feature;
  a menu command's `onAfterRunAction` can come before its work ends — then Escape for dialogs and
  menus, `ui.tooltip.hide`, notices removed, `closeAll`, the context panes' expanded state
  (`Accordion:*` in `localStorage`) and the galleries' view modes (`card-view-render-mode-*`) cleared, the Browse tree's groups collapsed, Home current), `afterAll` runs all the feature's `atFeatureEnd` cleanups and fails if any fails. Never open several
  Datagrok pages in one browser. The renderer keeps what every feature left (closed views and their
  viewers stay reachable, ~60 MB a feature; a Chem feature starts Chem's worker pool, Crux's or RDKit's by
  the engine setting, of a worker per core but two, at most 16), so after `BDD_PAGE_MAX_FEATURES` features (25) or once the renderer,
  workers included, holds more than `BDD_PAGE_MAX_MB` (3000, read from the OS every third feature at
  ~0.2 s a reading; 0 turns either off) the page is closed
  and the next feature opens a new one in the same context (a new renderer process; the storage
  state and HTTP cache stay, the boot is ~3 s); `BDD_MEMORY_LOG=<file>` writes each feature's process
  and heap memory (`src/runtime/memory.ts`, `BDD_MEMORY_GC=1` adds the readings after a forced
  collection). A page whose renderer crashed stays open to Playwright (`isClosed()` is false, every
  call fails): the harness marks it on `crash`, skips its feature-end cleanups (they call into it;
  the feature fails naming how many did not run) and replaces it in a new context, since a feature
  may have signed the old one in as another account. A journey
  scenario that fails closes its dialogs and menus (Escape) before the next scenario starts, and signs
  the running account back in when it stopped as another one (`atScenarioStop`), as `afterEach` does after a test
  that failed or is a known failure.
- **`user is logged in` only resets when the page is in the shell**; it sets `simpleMode` (view
  tabs hidden — switch views by name), clears the error and balloon floors, installs the in-page
  runtime. It waits for the PowerPack Home widgets to finish loading first, so what a widget logs
  (GROK-20891) stays out of the scenarios. Package autostarts land 3 s after boot; a feature that needs one awaits
  `the package autostarts have completed`. The first shell load of a page waits 180 s and warns
  past 30 s: a starved `pub serve` hands out the 32 MB bundle in a minute, and that is a delay
  once per page, not the feature's failure.
- **A row test is checked before the rows are scanned** (`viewer-runtime.ts` `checkTest`): a
  value the column does not hold (a typo) fails naming the values it has, a range over a text
  column fails; an empty result is legal for a filter or a selection (a range that keeps no row
  empties a chart on purpose), and a claim about rows none of which exist fails.
- **A dataset is read once per page and every feature gets a clone** (`platform/steps.ts`
  `openTable`): the clone keeps the semantic types, so the platform's detection on it skips the
  typed columns; the step still ends on `ddt-semantic-type-detected` for that frame, and makes
  row 0 current itself so the table view's 1 s timer does not repaint every viewer mid-step. It then
  waits for the grid to settle: a renderer a package brings (Chem's, seconds on a fresh page) is pending
  grid work (`grid_core.dart` `detectRenderers`), and the rows it grows moved a cell aimed at before it
  one row up — a click "on cell 2" made row 1 current. Claim the current row after a cell click.
- **`expect` comes from `src/runtime/patience.js`** in every check — package bindings included, through
  `@datagrok-libraries/bdd/runtime`: a `@known-failure` scenario narrows it to 3 s, a check that names its own
  timeout wraps it in `pollMs`, and `expect.poll` reads every 100 ms, then every 250 ms, instead of Playwright's backoff to 1 s
  (a state at 0.9 s was seen at 1.85 s).
- **A throw inside an `expect.poll` callback ends the poll.** A read the viewer may be between
  layouts of returns `false` and keeps the reason for the failure message.
- **Every check is one sentence naming the alternatives** (`has no "x" area; it has: …`); a
  `StepFailure` carries the feature line, the step, the reason and what the page shows instead
  (`failure.ts`, `locate.ts` `explain`). Notes print only for `lint` / `--verbose`.
- **`@journey`**: one test, Background once, scenarios as soft steps that restore what they
  change, each owning its error and balloon floor; budget = the test timeout + 20 s per scenario.
- **Snapshots are lazy** (`viewer-runtime.ts` `snapshot`): a change keeps the bitmap, the areas,
  the readings, the range, the scale and the legend; the histogram and the per-area ink are
  computed on the first "than before" read. Every property set, menu pick, area gesture, resize
  and data step takes one; **no check moves it**, so several can follow one change.
- **A settle ends when the viewer says nothing is pending** (`isRenderPending`) and a render has
  landed — through every pass it announces; 10 s pending is a platform failure; a viewer without
  the signal falls back to a 300 ms cap. The resizer includes the first layout: otherwise a grid
  can report ready with its interactive overlay still 300×150. Settles are armed before the change. Negative checks
  (`not repainted`, `same range`, `same reading`) read after `quiet`.
- **A gesture aims where the viewer has finished putting the thing**: `hitArea(…, beforeChange)`
  settles first; `menuPoint` also waits for the anchor's box to hold for two frames; hit areas are
  polled for up to 5 s like elements. A context menu opens on `{element}` (a tree node too):
  `menuPoint` skips the viewer waits for a non-viewer.
- **Typed text is verified and retyped** (`typeVerified`); an editor that already has the focus
  is not clicked; a hit area typed into must end up owning the focus (`typeIntoArea`).
- **Platform keys are normalized in the shared gesture helpers.** `Control` / `Ctrl` becomes
  `ControlOrMeta`, including held modifiers for drags and legends; typing and clearing also
  select all with the platform modifier. `Delete` / `Del` follows `d4/shortcuts.dart`
  (Backspace on macOS, Delete elsewhere). Physical keys are `ControlLeft` / `ControlRight`,
  `ForwardDelete` and `Backspace`; the grid's custom current-cell copy requires `ControlLeft+Shift+C`.
- **Every Dart column picker goes through `pickInColumnGrid`**: the first letter is pressed on the
  selector, the name retyped until the box holds it, Enter pressed on the box, and a popup still
  open afterwards is the failure.
- **Baselines and resizes wait for a finished viewer**; a size a step asks for is held by a
  `MutationObserver` until `restores the size` or the feature ends.
- **An in-page step returns nothing it does not read** — a platform object serializes for
  seconds (Bio's SeqHelper, 10 s per call).
- **Roundtrips are the cost**: a step is locate + one action; `onViewer`/`evaluate` bundle the
  install check with the call; traces keep no DOM snapshots and no per-action screenshots.
- **Names are global and unique; platform names are reserved**; app names live on a
  `context()`. Context switching is compile-time tracked (`enters`) and runtime explicit
  (`enter(page, …)`); every runtime parse goes through `refOf(page, target)`.
- **Noun resolution**: whole registered phrase → ordinal → split at the first scope word (`of`
  names a part) → registered element, else kind by every matching suffix, longest first. Kinds
  try their `match` strategies in the R9 order (`effectiveOrder`): what the user sees — label,
  `accessible` (the name the browser associates, right after the label), title, text, placeholder,
  item key, in the kind's own order — then `data-u2-name`, and `dart` where the kind declares it;
  a scope that is not on the page is not waited for. `BDD_RESOLVE_TRACE=<file>` logs every
  resolution that order decides by another strategy than the declared one (`same: false` = another
  element).
- **Items are found by what they show, then by key**: an item kind (`items: true` — item, tree node,
  table row, tab, wizard step, menu item, breadcrumb, chip) tries `item` (`data-u2-item`) after its
  visible strategies and before `name`/`dart`; a control is no item kind (button, checkbox and tag
  are pinned `items: false`). A gesture or a state claim whose phrase names the collection
  (`X in Y`) and finds no visible match asks `DG.U2.revealItem` first (`locateActionable`), whose
  rejection ("2 items match …") is the failure; `visible`/`hidden`/`present`/`absent` and
  `enabled`/`disabled` never reveal.
- **Gestures act on the visible match** (`locateActionable`); `enabled`/`disabled` read every
  match and prefer the visible ones; `visible`/`hidden` over several matches = any/none. An
  ordinal counts the visible matches: the Home page keeps its own viewers in the DOM, hidden,
  under a table view, so "first line chart viewer" must not land on one of them. Several visible
  matches fail a click (Playwright's strict mode, a wait failure) naming the candidates by label and
  container (`describeCandidates`); typing still takes the first match's editor (`editorOf`).
- **Value, state and text reads prefer the visible match**: a value or a state reads the first
  visible match, else the first — a tab panel not shown keeps its own copy first in the DOM;
  `contain`/`have text` over several matches reads the visible ones when there are any, else all:
  any for a positive claim, none for a negative. A hidden match never satisfies a claim while a
  visible one exists. Several visible matches keep their rule: a u2 phrase fails naming them, a value
  reads the first visible, a flag state keeps every/any.
- **Status reads only on a control root** (`u2-state.ts`): a state or value claim reads
  `DG.U2.state` only when the located element is the root of a u2 control; a part, a wrapper and a
  Dart widget keep their DOM reading, and a key the control does not report falls back to the DOM
  (absence is not a value). When both answer and disagree, the claim follows the status and
  `bdd: u2 contract: …` is printed once per phrase and page — a u2 finding, not a binding to patch.
- **New library binding modules register no nouns.** A module that calls `kind()`, `element()`,
  `context()`, `dataset()` or `defineParameterType()` is a side-effect import of every spec of every
  project that loads it (`compile.ts` `sideEffects`), so a new one makes every committed spec stale:
  nouns go into `bindings/common/kinds.ts` (u2's into the manifests), new modules hold steps only
  (`u2-steps.ts`, `geometry.ts`).
- **The vocabulary is regenerated after a manifest change.** The u2 and EMS nouns are
  `u2-kinds.g.ts`, generated from `libraries/u2/manifest.json` and `libraries/ems/manifest.json`;
  after any change to either, `npm run vocab`. u2's and EMS's `npm run manifest` regenerate it too, and their
  builds fail while it is stale: CI runs bdd's own checks only when bdd changes. `vocab:check`, `npm test` and the vocabulary test in
  `test:unit` fail on a stale table, and the compat test fails when a kind loses a selector,
  strategy, part or Dart name the hand-written table had (`kinds-before.json`) unless `REPLACED`
  lists the narrowing.
- **Audits run before the reset, leaks after** (`audit.ts`, `harness.ts` `afterEach`): a scenario
  that passed as expected on a page showing u2 gets the layout audit, the console-error floor, the
  balloon floor (error and warning balloons no balloon step took off the record) and the operability
  audit (`operability.ts`, the engine's `DG.U2.operability` with hit-testing) on its final state — the
  last two also when only a step showed u2: every u2 dialog, popup and menu is probed after the step that
  opened it (`auditAfterStep`, kept until the scenario's audit), so one opened and closed is checked too
  — then the shell reset, then the leak check against the baseline taken when it
  started (`markLeakBaseline`, last in `resetShellAfterLoad`; none on a page not yet in the shell).
  A journey audits layout and errors at each scenario's end and leaks once at the test's end; a test
  carrying `@known-failure` skips its end-of-test audits, leaks included; a failed, skipped or crashed
  scenario is not audited; an audit that cannot run warns and never fails. `__U2_DEBUG__` is set
  only in pages of a project whose leaks audit is not `off`; `__U2_STRICT__` in every page (`strictU2`:
  u2 throws on a misuse; `U2_STRICT=report` logs instead).
- **Labels are found first, items second** (`byLabel`, `:scope >` labels); menu items match
  their own label, not their children's.
- **The context panel renders the current object (`grok.shell.o`) and nothing else**
  (`property_panel.dart` on `onCurrentObjectChanged`; `grok.shell.windows.showContextPanel`
  shows it). The setter drops a change to the object already current, one within 2 s of a
  property edit and one while the object is frozen (`grok.shell.o` freezes it for a second, or until the next pointer
  press: a sketcher's drawing no longer swallows a header clicked right after it). An explicit click in a top-level grid or on a
  gallery card (`ui.setUpSelection`) releases the property-edit guard, so a cell or a card clicked
  just after expanding a pane still becomes current:
  `the context panel is open` is the Given, `the context panel should show "X"` names the object
  before any pane is read, and a failure inside the panel reports the current object and the
  panes in the DOM but not shown (`explain`). The header's name is read from the page by `the title of
  context panel should be "X"` (it can lag the object after a rename); an entity's Details rows are the
  `details field` kind (`Name details field`, `edit icon of Tags details row`, the pencil showing only
  under the pointer). **A context pane that counts its items is hidden while the count is 0**
  (`accordion.css`, `.grok-prop-panel .d4-accordion-pane[d4-info="0"]`), and the count arrives asynchronously: Activity on a space created a second ago is `present`,
  not `visible`, until the server has logged the creation.
- **A navigation leaves the page as a person who chose to**: the harness accepts `beforeunload` ("Warn on
  unsaved changes" asks once the scratchpad is dirty, and Playwright's default dismissal cancels the reload, which
  then waits out 180 s) and dismisses every other native dialog, since a listener ends Playwright's own dismissal.
- **The Browse tree is built once and settled**: `the browse panel is open` builds the panel only when it is not
  on the page — a rebuild reopens its groups, whose rows arrive under the next gesture — and waits for the groups
  still fetching children (`settleBrowseTree`, shared with the Refresh); `user expands` waits for the children of a
  group it finds open too. A double click and a context menu still check what they reached and aim again at a
  row that moved (a Recent group taking the view just closed), and the menu aims at the match a pointer can
  reach (`onReachable`): Favorites under My stuff repeats a space's row under the My stuff row.
- **A query run from a link or an icon is awaited to its end** (`user clicks on … and the query it runs completes`,
  `armQuery`): Run query... shows its result view at once and opens it again when the call ends if no view shows it,
  so a view closed in between comes back.
- **Escape goes to the topmost dialog** (`press`): the dialog closes on a keydown inside its own
  root, and the focus is not reliably there (the grid's 1 s timer, a menu that just closed).
- **A gesture is dispatched once; the target is decided before it** (`pickMenuPath`): a click
  whose handler rebuilds a viewer synchronously (the tile viewer, 0.9 s idle for 1000 rows, past
  3 s under four workers) outlives a short cap with its work done, and a fallback click undoes
  the toggle. Never `click().catch(() => otherClick())`.
- **Hover is two pointer events and never sleeps**; it waits in-page for the element's own
  `mouseenter` and repeats the pair when a coalesced move swallowed it.
- **An area hover settles the viewer after moving the pointer.** Grid cell tooltip requests use
  the tracked debounce, including in nested correlation grids. Negative tooltip text checks count
  visible matching tooltips; a hidden or absent tooltip has no displayed text.
- **Step specificity**: more literal text wins, then fewer parameters; a tie is a compile error.
  Viewer steps take `{widget}` (a phrase ending in viewer/widget, `grid`, `filter panel`).
- **Playwright scopes inner selectors to the element**: a `labelSelector`, a part or a `has:`
  filter is evaluated from the outer element (`span:first-child`, not `.x > span:first-child`).
- **Headless and headed rasterize canvases differently**; the config launches with
  `--disable-accelerated-2d-canvas`, so a repaint check reads the same pixels either way.
- **Codegen emits names, never selectors**; `\n` endings, no timestamps; orphans removed on
  compile and reported by `--check`.

- **Server fixture names may include `{run}`, `{time}` and `{login}`** (the login of the account the run
  started as, global-setup's `DATAGROK_RUN_LOGIN`; for names the product makes per user): the compiler resolves strings, element
  phrases, tables and doc strings through the feature session. One UUID and one start time per
  feature instance keep workers and repeated runs independent; never generate either at compile time.
- **Spaces cleanup verifies IDs against every page of the root listing.** Spaces smart filters
  can return an empty list for an existing ID, so a filtered result cannot prove deletion. Match
  the captured IDs locally, delete by exact ID, and retain unrelated roots. Include a fixture's
  parent root in its cleanup names because the listing does not include child spaces.
  After setup cleanup, refresh an open Browse tree: API deletion leaves cached nodes behind,
  so recreating the same name otherwise targets a stale node or resolves to two nodes.
- **A killed run never reaches its feature-end cleanup**: a fixture named with `{run}` or `{time}`
  is also swept by family — the same name with any run suffix, older than an hour — whenever a
  `no … named` or `a … named` step runs, by `the layouts named … are deleted when the feature ends`, by `the Sticky Meta schema … and entity type … are
  removed now and at feature end` (a schema has no creation date: the name's own suffix dates it)
  (the server stamps `createdOn` when it saves an entity, whatever the client set, so a claim about
  what was made since a step compares with the server's clock, `serverNow`, less a margin for the
  proxy's clock), by the project save (`isStaleFixture`, platform/steps.ts), and once per worker
  and view family by `saves the layout of the current table view to the server`, whose own layout
  goes by id at feature end. Fixed names (the spaces, most projects) are swept by their exact name. The `… named "a, b" should be on the server` counts take a list, from one listing.
- **Groups and roles are cleaned like spaces** (the complete listing, never a name or ID filter —
  `grok.dapi.groups.filter('name = …')` missed a group that existed). Their global permissions are
  revoked before `grok.dapi.groups.delete`, which refuses a role that holds one (GROK-20904). Never
  delete a group as an entity: that leaves its grants behind with no group, and the Global
  Permissions pane of every role shows "error" (GROK-20901).
  **A group's chats go first**, found by the group's id (`/api/chats/with_groups?ids=`, as the
  client's Chat does) and deleted through `DELETE /api/chats/{id}` (the JS API has no chats): Chat on
  a group makes a private chat in a hidden group. Deleting that hidden group, or the group, first
  leaves a chat the server can no longer delete and that throws in every user profile's chat
  listing (`forum.dart` `_refreshChats`) for that account — it happened once on dev.
- **A translated stack trace is not a second error**: the platform logs "… Look below, ID = X" and,
  seconds later, "Stack trace X"; the floor joins it to its error, or drops it once reported.
  `no errors should have been logged` and the scenario-end errors audit wait for the stacks of what they are about to report (`stacksLogged`, 30 s at most); an audit finding is the error's first line, then the first 30 lines of that stack.
- **Model cards are not completion signals.** The Train Model preview reports `aria-busy` before
  debounce/queued training and `aria-invalid` for unavailable or failed results. `model preview
  should be ready` requires the latest completed training, predictions, charts and history.
- **Nested viewers resolve by their own root.** A scatter plot inside a JS viewer must not resolve
  to the enclosing viewer merely because that viewer contains its element.


## Facts that cost a run each

- A step that times out with no page error may have a client exception the floor never read: the platform auto-reports
  them, so `select created_on, error_message, error_stack_trace from reports order by created_on desc` gives the stack with
  the time. Nginx's log has each request's upstream time; a request that never came is the page's, not the server's.
- Chrome's HTTP cache lock: identical concurrent GETs wait for the first, up to 20 s. One hung request (a connect through
  Docker Desktop timing out after 60 s, 1 in 175,000 on 2026-11-05) stalled every later file listing of the page by ~20 s, past
  a 15 s step. A group filled without `loadChildren` has no `data-state` for `settleBrowseTree` to wait on (Files had none).
- Dart names: viewers `viewer-<Type>`, inputs `input-host-<Caption>`, sections
  `div-section--<Name>`, on-canvas selectors `div-column-combobox-<bound property>` (hover-revealed,
  `X:AGE` with no space), menu items `div-Group---Item` with `aria-checked`, the close icon
  `name="Close"`, `camelCaseToCss` single-dashed. `Property.caption` is the raw name unless
  `@Prop(name:)` set one; two properties sharing a caption must be named. `annotate` prefixes the
  element's tag (`div-`, `span-`, `icon-`…) and turns `:_; *\[]{}|` into dashes — the `dart` match
  tries that form; a sketch box's name sits on its `.d4-host`, not on `.d4-sketch-item`.
- A balloon claim takes the balloon it matched (the read is destructive; the others go back): a second claim on
  the same balloon fails. Claim a balloon once.
- A reload reopens the view its address names (a script, a project) and that view can land after the shell
  reset's `closeAll`: `resetShellAfterLoad` closes a non-Home view that becomes current while it waits for Home,
  where it used to wait out 60 s (projects-lifecycle-script, 2026-10-30).
- A context menu of a non-viewer element is opened at a point of its visible part that
  `elementFromPoint` gives back to it: a tree row runs past its panel's edge, and a panel docked a
  moment ago (the console) covers part of a gallery. `scrollIntoView` is the last resort — it moves
  overflow-hidden ancestors too, and the page with them — and `block: 'nearest'` leaves a row under a sticky
  header where it is (the browse tree's Spaces over its first space once the tree is scrolled a row): then `center`.
- A session minted in the page for another account (`sessionOf`) is fetched with `credentials: 'omit'`: the dev-key
  login answers with a Set-Cookie of the new session, and the browser took it, so the page went on as the running
  account while its next reload, features later, signed in as the second one (sticky-meta came up as bddsecond).
- An entity saved through the JS API gets its first Activity entry late, and a counting pane hides
  at 0: claim its count (`should count at least`), never the pane's presence right after the save.
- A guide films without the `selenium` body class, so the page looks as a person's does: a panel's title
  bar shows its icons only while the pointer is over the panel (`dock-manager.css`), and a guide feature
  hovers the panel in a step of its own before clicking one (a step's first picture is taken before its
  gestures, so a hover inside the clicking step never shows the icon). Typing through a locator (`fill`, `pressSequentially`) or the keyboard is
  pictured as it goes (`beat` in `guide.ts`, at most six pictures). A wheel turn is the one event a test sends, pictured
  after it: split into notches on film, Bio's MSA header (a position per event) scrolled to the end where the test moved it once.
- A guide takes the pointer from the page, not from `page.mouse`: a locator's `click()`, `hover()`,
  `dragTo()` never pass through it, and a recorder that wrapped only the mouse had 60 of 80 clicks
  with no place (drawn unmarked, at the element's centre). `guide.ts` logs trusted pointer events
  in the page (capture listeners on every document) and drains them into the stop of the step they
  belong to; `page.mouse` is wrapped only to picture a drag and a wheel turn.
- A guide's stop (`guide.hop`) is pictured as the pointer sets off for it, before the gesture; the next
  stop's picture is what the pointer's arrival led to, and the renderer cuts to it on arrival. Played as
  taken, every menu item lit and opened one stop late and the clicked one never lit (the reel of
  2026-11-09). A menu's leaf is a stop twice (`hopLeaf`: once the pointer is on it); a run of moves is
  logged as its last point, so a corner the pointer has to go round is kept with `guide.waypoint`; a
  native select's list is drawn by the page and pressed on film only (`pressShown`), headless Chromium
  painting no open popup into its pictures. A locator's click on a row as wide as its panel (`CAPTIONED`:
  an accordion pane's header, a tree node, a menu item) is aimed at its caption while filming — at its
  middle it landed 250 px right of "Explore" — and a dialog's close starts with an unfilmed move onto its
  title (`moveUnfilmed`), so Bio's magnifier lens is not left frozen on film.
- Package tools that decorate a view on `onViewAdded` (DevTools' Signature Editor icon) attach in
  the package's autostart; a view opened before it runs used to miss them (fixed in DevTools
  2026-09-24 by decorating the open views too).
- Menus: a Dart group opens on the first pointer move; the popup mirrors every property under a
  zero-size "Properties..." group, so labels occur twice — `openGroup` waits on the first visible
  candidate and tries every one; the top menu bar folds into a "more" group under 1920 px, its
  vertical groups are entered with two moves inside the item, Escape does not close it. The bar
  rebuilds when a package's entries arrive, with no signal that it is done: a pick can find its
  leaf and then click a collapsed group, so `pickTopMenu` makes the whole pick once more from the
  bar (a core "menu settled" signal would remove that). A checkable item (On Click > Filter, a
  radio) leaves its menu open (`menu.dart` `shouldCloseOnClick`): a gesture after the pick comes
  after `user closes the context menu`, or it lands on the menu wherever the menu covers its target.
- The Dart property grid's choice editor is lazy: its `<select>` enters the value cell only once
  that cell is clicked (`select` clicks it first). The Save project dialog's name field is a bare
  `<input>` (aria-label "Name"), which `text input` reaches. Typing into a column picker's search
  box used to toggle the scatter plot's regression line on every "r" (the R shortcut listened on
  the plot's root) — fixed 2026-09-21 in `regression_line.dart`; the box plot's T (p-value) and the
  line chart's R had the same hole until 2026-09-24 (picking "HEIGHT" hid the p-value). A
  single-key shortcut on a viewer's root ignores keys whose target is an input or a text area. A
  column selector named after a property with a space is reached without it (`"Category 1"` is
  `div-column-combobox-category1`).
- Filters: `user filters rows where …` writes the filter bitset, and anything that calls
  `requestFilter` (a histogram on every menu pick) recomputes it — hold a filter across viewer
  interaction through a filter card. `getFiltersGroup` creates a panel when there is none. A click
  on a categorical card's category name applies "only this one" from a 1 ms debounce that reads the
  card's current row when it fires (`grid_filter_base.dart`); Chrome runs queued input before timers,
  so a checkbox click on the same card right after it can move that row first and the card keeps
  the wrong category — claim the count after the name click before the next click on that card.
- Readings: `rows shown` is `combinedFilter.trueCount` except where the viewer means "what the
  frame drew" (scatter plot, PC plot under a transformation, density plot); demog-1000 has 128
  blank HEIGHTs, so a plot on HEIGHT draws 872; its auto-picked category is DIS_POP; a calendar at
  1920×1080 shows about 12 weeks; a hierarchical node is `partially checked` when its children
  disagree. The grid reports colours lowercase; `current row` is 1-based, 0 for none.
- `RowSet.SelectedOrCurrent` is the selection when it has anything, else the current row;
  `MouseOverGroup` is `dataFrame.highlight`, which a hover elsewhere leaves standing.
- A viewer that reports `parts.root` and no canvas (the trellis plot, the filter panel) is read as
  every canvas shown inside that root, drawn at its place (`composite`, viewer-runtime.ts): its
  areas are relative to the root, and reading them on its first canvas (one trellis cell) read
  pixels from the wrong place — a color claim on the trellis's "view" passed or failed by layout.
- `painted in at least N colors` groups by hue: a linear scale is one colour. `repainted`
  measures the whole canvas; `the "x" area … should have repainted` one area. A hover highlight
  can be gone by the time a later step reads it: repaint checks right after the gesture.
  `should show a/no selection highlight` reads the canvas as it is, so a viewer no gesture touched
  (a histogram that shows a selection made in the WebLogo) needs no snapshot; `more`/`less …
  than before` compare with the snapshot.
- An area phrase can name a part of a hit area: `left edge of x axis` (a 16 px strip along that
  edge — the axis away from the column selector in its middle), `top left corner of region Older`
  (a 16 px square), `overlap of region Tall and region Heavy` (the rectangle two areas share), and
  they nest (`left edge of overlap of …`). Resolved in-page by `edgeOf`, through `findArea` and
  `quietAreaRects`, so every gesture step, `should have a … area`, the menu steps and the checks
  that compare areas with each other or with a remembered place take them; the ink readings and
  `taller/wider than before` (`areaRectChange`) do not.
- A marker under the pointer takes precedence over an annotation region: the scatter plot hit-tests
  its regions only while no marker is hovered (`navigation.dart`), so a region gesture aims at a
  marker-free point (half-integer AGE on demog, small `markerDefaultSize`) and a title click is
  preceded by a hover. A right-click over a region opens the region's own menu (Edit… | Show
  Annotation Regions | Title Font), not the viewer's; `mouseOverRegions` is not cleared by hiding
  the regions, only by the pointer leaving the viewer. The histogram hit-tests a region only where
  no bin is under the pointer and its bins slider sits at the top centre of the plot; the scatter
  plot's Color and Size selectors cover the top-right corner; the bar chart hit-tests between the
  bars, and a band on its aggregated axis selects the rows of the bars whose value lies in the band,
  not rows by their own value. A line chart binds a region to its aggregated caption
  (`y: "avg(WEIGHT)"`).
- A JS viewer joins by `getWidgetStatus()` (canvas under `parts`, `hitAreas` in CSS px,
  `values`), `get isRenderPending()` and `onRendered`; a package viewer's surface reaches the
  stand only when the package is republished, and a library viewer only when the package's
  `node_modules/@datagrok-libraries/<lib>` points at the checkout. A package's widget outside any
  viewer (Chem's Crux sketcher in a dialog) joins the same way: with no viewer round the element,
  `findViewer` takes the nearest `[data-widget]` up from it that `DG.Widget.find` knows and that
  reports a status (`addStatusProvider` registers the widget); its areas are in px of its root.
- The u2 side: `ChoiceInput` is a native `<select>`; comboboxes open on a keystroke; a tree row
  click selects and the twistie toggles; popups are portaled under `.u2-overlay` with
  `data-u2-part="popup"`, `data-u2-owner` = the nearest named ancestor and `data-u2-owner-id` = the
  owning control's root id, while dialogs are direct children of `body` (in the platform's dialog
  z-band); plain `button()` carries `data-u2="button"`, toolbar buttons and tab headers carry
  `data-u2-item` (the label, the tab id). The u2 and EMS nouns are generated from their manifests'
  `kinds` (`npm run vocab`); `kinds.ts` holds only the overrides. A `funcForm` number field loses a
  typed leading "-" (unreported u2 bug).
- A u2 name is one token: the locator tries the phrase without spaces and with dashes.
- The Dart column picker ("Select columns...") is a grid viewer: `text of cell N of __name` names
  a row's column, `cell N of x` is its checkbox, its Search input filters without renumbering. A
  Dart property grid category (`tr.property-grid-category`) has no aria state, only its icon
  (`property-grid-icon-minus` open, `-plus` folded), which `readExpanded` reads. The 2 s drop of the
  Invariants (`AppEvents.propertyEdited`) used to reach across features: the shell reset's
  `closeAll` came within 2 s of the last property edit, its own "nothing is current" was dropped,
  and the closed viewer stayed current, its properties in the panel, for the next feature's gear
  click to miss. `closeAll` clears the guard (`PropertyPanel.reset`, 2026-10-06); a viewer's
  "Properties..." command forces the change (since 2026-09-23).
- Users, groups, roles: a login takes `[a-z0-9._-]` only (`grok_user.dart` `validateLogin`). A user
  cannot be deleted: a feature takes the `bddviewed` fixture user to look at, or `bddmanaged` to
  join, disable and favorite (the `@serial` features, never at the same time), both made once per
  stand as `bddsecond` is; only users-create adds users, the two it tests. A group
  saved through the JS API without a friendly name is listed by `camelCaseToWords(name)`
  ("BDD-probe" shows as "BD D-probe"), so `a group named` sets both. A role is a group the JS API
  cannot flag, so a feature makes one in the New Role dialog. The users search is fuzzy (a login
  brings up every login sharing its letters), and a gallery counter reads `N`, `N of M` (M is the
  list, only N rendered) or `shown / total`, with `...` before it knows — an item outside a search
  is no claim, the counter is. A view-mode icon says it is current with `d4-current`, which
  `selected` reads inside the gallery toolbar only (elsewhere it marks the current card); the gallery itself carries `mode="Brief|Card|Grid"`.
  Sort list keeps the chosen order in the browser (`OrderMenu.savePersonal`), so a feature that sorts
  ends on Default; "Apply for all users" writes the order for everyone — never a step. While the
  gallery reloads after an order pick the counter reads "..." and the first item is empty, which is
  not "another item". A user's personal group (friendly name = login) is not listed by the Groups
  view; `user.tag()` throws on a User, so no feature can tag one.
- A JS `tags` bag (`TableInfo.tags`, `ColumnInfo.tags`, `df.tags`) is a map proxy whose own methods
  shadow tags of the same name: `tags['values']` is the `values()` method, not the Database meta
  Values — read a tag with `tags.get(name)`. A database table's `TableInfo.name` is its friendly name
  ("Categories"); a table's and a column's tags mix Datagrok's annotations with what the platform
  reads off the database (row counts, min/max), so "nothing stored" is claimed on the annotations only.
  `grok.data.db.getInfo(conn)` lists every database the server holds as a catalog: pick the one named
  by `conn.parameters.db`.
- A space made through the API is not revealed in the Browse tree as one made through Create Space
  is: expand Spaces after the fixture, and name a root space by its path (`Spaces---BDD-X`) — My stuff >
  Recent lists a space of the same name from an earlier run. A renamed node keeps its old `name`
  attribute until the tree is rebuilt, so a claim on a renamed node goes by its label.
- The table view's Search box applies `NumericMatcher` / `StringMatcher` / `DateTimeMatcher` to each
  column of their type; its syntax is ddt's `matcher_test.dart` claim, not a feature's.
- A Dart choice input's phrase can resolve to its `<select>` itself; `select` handles both. The Share
  dialog fetches the entity's project after it opens, and its OK waits for that (since 2026-10-12;
  before, it threw "Not initialized"). Its own grant row is kept hidden, and `contain text "Full
  access"` reads it: claim the visible parts, and the sharing user's row by its access level.
- A viewer outside a table view (a function view's docked chart, a facet's small multiples) is
  reached through `DG.Widget.find(root)`; the function view's tabs are dock-spawn-ts handles in a
  shadow root (`.dockspan-tab-handle`, a CSS locator pierces it), and the viewers of its other
  tabs stay in the DOM with no rectangle — a claim names the tab it reads.
- A compute form's parameter switch is a Dart `SwitchInput` (`role="switch"`, `aria-checked`)
  that is not inside the input it governs: the sensitivity form puts it in the input's host, the
  fitting form before it as a sibling — `switchOf` looks in the element, then back over the
  siblings. Switching a parameter on replaces its input with a min and a max.
- The platform's script view is CodeMirror 5 (`.CodeMirror`), the packages' editors CodeMirror 6
  (`.cm-editor`); a document is not an input value, the text goes in at the caret. The Model Hub
  gallery is on the page and empty for seconds after `Compute2:modelCatalog` returns: wait for
  cards, not the element.

## Claims that cannot fail — what every audit finds again

Each of these passed green while the thing it named was broken (audits of 2026-09-21 and
2026-09-23). Read every Then of a new feature against this list before running it.

- **A page function sees only its own source.** A Node-side helper named inside `page.evaluate` /
  `waitForFunction` is a `ReferenceError` in the page, and a `.catch` around the call turns the
  check into a no-op: the shell reset's task-bar wait never waited from the day it was written.
  Pass the function itself, or its source as text (`` `(${fn})(…)` ``). Under `tsx` (the unit
  tests, a package's bindings) a named function inside one — `const add = (e) => …` — is wrapped
  in a `__name` call the page does not have: keep inner functions anonymous, passed inline.
- **Absence is not a value.** A throw ends an `expect.poll`, so a reading or a column a computation
  adds late fails the claim at once — the reading steps return `MissingReading` and the column
  polls the missing column's text instead; neither may ever satisfy a negative.
- **A negative, a zero or "unchanged" right after an async gesture reads the state before it.**
  Two search types in a row that both keep 0 rows, a header that echoes the property just set while
  the cards re-render 200 ms later, "no new column" read once while the analysis runs: pair every
  such claim with one the gesture must change (a remembered reading that must differ, an end signal
  first — a balloon, a column, `… should have finished updating`).
- **`the top menu command should have completed` is the menu function's call.** A package command
  whose function only builds and shows its own dialog has ended before OK; the step now fails after
  that OK (`waitCommand`), and the claim is what the OK produces.
- **Coarse where the number is known.** `fewer than N`, `at least 1`, `lower than before` all pass
  on 0; "split differently" on label text passes for the same partition renumbered. Write the exact
  count the description states — measured in a run, never guessed.
- **Echoes.** A property, tag or header read back right after the step wrote it, a setting-derived
  count (`regions shown`, `formula lines` = active, not drawn): claim what the frame drew (its hit
  area) or what the change caused downstream.
- **Name resolution lands on journey leftovers.** A second `mutations` table, an `R1` column from
  the first run: close what a scenario made, or claim the new name (`R1_1`).
- **Text and pixel matchers are wide.** `contain text` is case-insensitive textContent over the
  whole element, hidden children included; a list reading's `contain` is membership after a comma
  split (an item with a comma is refused); white is the blank the colour steps skip (refused), grey
  gridlines are ink (`painted` skips a 2 px border) — a cell claim needs a hue or a reading.
- **Fixtures that cannot tell the semantics apart**: Shift-adding a region nested in the one already
  selected gives the same rows as a replace; pick a pair whose union differs from either.
- **State the harness or an earlier feature left**, stated as the product's: `openTable`'s current
  cell, the context panel or toolbox open, a custom-event count (reset by `listens for`), a per-account
  setting toggled through the UI (pin it with a Given that restores it at feature end).
- **Package bindings take `expect` and `pollMs` from `@datagrok-libraries/bdd/runtime`**, never from
  `@playwright/test`: the `@known-failure` narrowing and `BDD_EXPECT_TIMEOUT` go through them.
- **A reload as the proof of a save** rebuilds whatever the page kept, and with it the bug a person meets
  without reloading: the Database meta pane deleted nothing cleared after a save in the same pane
  (its baseline was the values it opened with) and every reload-based check passed. Prove a save on
  the server and keep using the same pane.
- **Titles and descriptions that promise more than the Thens claim** ("…and dropping the tree
  removes it", "builds a ball-and-stick view" checked as "shows no error") — trim the text or add
  the claim.

## Environment

- Stand: `http://localhost:8888` (nginx over datlas `:8082`), dev key `admin`; a dev stand's
  `pub serve` recompiles after a Dart edit and `global-setup.ts` fetches the client once before a
  browser does. When every login hangs, the hand-started Postgres container died: `docker start
  affectionate_einstein`.
- `grok-bdd run` defaults to 4 workers (`PLAYWRIGHT_WORKERS` overrides); the installed
  `@datagrok-libraries/test` base config is older than the checkout's and says one.
- Budgets a slow stand may raise: `BDD_EXPECT_TIMEOUT` (every check, 15 s), `BDD_COMMAND_TIMEOUT`
  (the columns a top-menu command adds, 180 s). `BDD_FRESH_PAGE` reloads the shell before every
  feature instead of resetting it: a feature that fails only after another one, and passes with
  the variable set, is failing on state the other left behind.
- `BDD_MOLECULE_SKETCHER=<name>` pins that sketcher for the whole run: `the molecule sketcher is …` pins it instead of
  the feature's own (the account's choice still comes back at feature end), so a package's suite runs with a new
  sketcher. A feature about one sketcher's own controls (Chem's Ketcher template toolbar) carries `@sketcher-controls`
  and skips, saying why, under an override that names another (`sketcherPin`, platform/steps.ts).
- `BDD_EXCLUDE_PACKAGES=<names>` (comma-separated) adds the platform's `excludePackages` startup parameter to every
  document of the shared context (`excludePackages`, src/runtime/harness.ts): those packages never load, a feature
  gated on one (`the "<name>" package is installed`) skips, and their autostarts and handlers stay out of the others.
  The handlers include semantic types other packages' features rely on (Chem's floating pane needs Chembl's `molregno`
  type: without Chembl the context panel stays on the row's molecule), so a full round keeps every package; ChEMBL's
  own features skip through `the stand has a reachable "…" connection` on a stand that cannot reach it.
- Every run leaves its JSON report in the project's `test-results/report.json`, with the stand and
  the machine in `config.metadata` (a `--reporter` on the command line gets `json` added; one that
  names `json` itself, `--reporter=list,json`, sends the report to stdout and the old file is gone,
  unless `PLAYWRIGHT_JSON_OUTPUT_FILE` is set). The run
  history in `packages/UsageAnalysis/bdd/history` records such reports **only when the user asks
  for it** — never as part of a run, a review or a fix (`node history.mjs record --note …`, then
  `html`; see that package's bdd README).
- A sharing feature shares with `DATAGROK_SHARING_LOGIN` or, unset, with the `bddsecond` user
  `global-setup.ts` creates through `POST /public/v1/users` with the dev-key token (a missing
  login answers 200 with an `ApiError` body; users cannot be deleted, so it stays). A feature signs
  in as another account on its own page (`user signs in as the sharing user`, `… as "<login>"`,
  `… as themselves again`): a session minted from the account's dev key replaces the page's, the
  client's function cache is cleared as a sign-out clears it, and the account the feature started
  with signs back in first thing at feature end (`atFeatureEnd(…, first)`), so the cleanups
  registered before the switch run as it. `the sharing user has no notifications, …` deletes the
  second account's notifications, and refuses an account that is not a bdd fixture. A share that
  claims nothing about its notification is made with Send notifications off.
- `pub serve` degrades under a run: the direct port (`:63343`) has served the bundle in 46 s
  while nginx at `:8888` answered from cache in 3 s; a run started while it is starved fails every
  feature at the shell load. `curl -o /dev/null -w '%{time_total}' localhost:63343/login.dart.js_1.part.js`
  under a few seconds first.
- Junctions, not `mklink /J`, from Git Bash (`New-Item -ItemType Junction`); `grok-bdd link` again
  after any `npm link`/`npm ci` in a package.
- Bash tool: cwd persists across calls, long heredocs fail — write files with the Write tool.
- Node 18 is what the libraries CI runs, and `@playwright/test` 1.62 exits at load below Node 20:
  the library pins `~1.61` (the last that runs on 18) until CI moves on; `npm test` there is the
  build, the vocabulary check, the drift check of the library's own project and the unit tests, with
  the locator tests skipping themselves where no Chromium is installed.
- A run started in the background is polled with `pgrep -f "[l]ibraries/bdd/bin/grok-bdd.js run"`:
  without the brackets the pattern also matches the command line of the shell that runs `pgrep`, and
  the run never seems to end.
- Audits fail a scenario by default (leaks `off`). `BDD_AUDIT=<mode>` (`fail`, `report`, `off`) overrides a project's
  audits for a run, `BDD_AUDIT_LAYOUT|ERRORS|BALLOONS|OPERABILITY|LEAKS` one of them; `node tool/audit-summary.mjs <report.json>
  [memory.jsonl …]` sums the findings of a run up.

## Conventions

TS strict, 2-space, single quotes, `.js` suffixes on relative imports (NodeNext), comments only
for a non-obvious why. Every step is an exported const with a one-line `description` where the
phrase alone does not say what is checked. A step for one viewer that a second viewer could want
goes to `bindings/tiers/viewers/widgets.ts` and takes `{widget}`; a step that reads a status key
shape only that viewer publishes stays in the package. Nothing is committed without the lead's
order; stage by explicit path.
