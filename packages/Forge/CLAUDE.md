# Forge

Predictive modeling (train, apply, catalog) behind the platform's `ML | Models` when installed. Design: [ARCHITECTURE.md](ARCHITECTURE.md).

## Entry points

- `src/package.ts` — annotated functions only, each delegating: `forgeApp` (no `app` tag: the view is not an app),
  `forgeModels`, `forgeTrain`, `forgeApply`
  (no menus: the core's `ML | Models`, Browse node, `/models` and view type `models` call `forgeApp`, `forgeTrain`,
  `forgeApply`; `forgeModels` opens or focuses the Models view for BDD and API callers), the API `applyModel`,
  `trainModel`, `deleteModel`, `listMethods` (`training/train-api.ts` over
  `engines/method-list.ts`), `listModels`, `getModel`, `updateModel` (`catalog/list-models.ts`,
  `get-model.ts`, `model-edit.ts`), `evaluateModel` (`training/evaluate-api.ts`), `shareModel` (`openShareDialog` in
  `ui/model-actions.ts`), `_initForge` (autostart), the column panel
  **Predicted by** and the table panel **Models** (`ui/table-models-panel.ts`).
- `src/ui/`: `train-view.ts` (+ `runs-panel.ts`, `train-panes.ts`: the Train view's context panes, `tune-settings.ts`:
  Settings and the ⚙ Search options, `find-settings.ts`: the Find best model block of Method `Auto (find best)`, the ⚙ next to Method
  over Tune's static builders (`searchOptions`, Metric row): Metric, the limit and the multi-choice Candidates; no
  Strategy, always an equal split), `limit-inputs.ts`: both blocks' Limit
  and Max time / Max trials rows (platform int inputs with `min`/`max`, the platform's validation) and the
  stored-limit migration, `preparation-inputs.ts`: the Preparation group, `output-inputs.ts`: the Output group,
  `validation-inputs.ts`: the Validation group, `model-grid.ts`: the ranked model grid of Compared models (the
  Compare checks, their header checkbox, Ctrl and Shift clicks), `run-info.ts`: a run's settings, kind, origin,
  metrics and quality as the grid, the heading and the panes show them, `model-cards.ts`: the Compared models group
  (the "+" rows and each Find's found rows, shown on the data it searched, their checks and names (given at add, Rename)), the ribbon's "+" and
  the current model's heading above the results (`Comparing <N> models` with its verdict; for a shown model the breadcrumb `Comparing <N> models` back to the comparison),
  `search-results.ts`: the
  context panel's Best model search (the chart and the Leaderboard), `model-charts.ts`: the charts of several models
  it is built on (`CurvesChart`: ROC and REC curves with hover, fade, filter and a leader's emphasis; `HoverLink`: one
  model's highlight over a chart and grids, shared with the comparison; the frames `CurvesChart.rocFrame` and
  `recFrame`; `heatMapFrame`; `narrowHeader`),
  `comparison-pane.ts`: the comparison of the checked Compared models on the main area (chart, metrics grid, data,
  insights)),
  `evaluation-view.ts` (on `results-*.ts`), `forge-app.ts` (the Models
  view at `/models`: the catalog gallery), `gallery.ts` (search, list/cards/table, sort and count over a frame),
  `train-launcher.ts` (the empty catalog's **Train a model...**), `apply-model-dialog.ts`, `model-*.ts`; their
  readiness attributes: ARCHITECTURE.md, "Automation surface".
- `src/training/` (`train-api.ts`: `Forge:trainModel`; `training-queue.ts`: one at a time; `target-task.ts`: the
  target rules (ID-like, `MAX_CLASSES` for text, `MAX_INTEGER_CLASSES` for integers, `MAX_LIVE_CLASSES`) and the
  tasks a target allows (`targetTasksOf`, shown as the Train view's Task radio, `ui/task-input.ts`);
  `measure-column.ts`: the measure names (`measureOf`) that make an integer target a regression; `search.ts`: the
  Tune and Find best model (equal split or successive halving) searches, their record and continuation (`canContinue`,
  `continueSearch`);
  `browser-search.ts`: its trials; `finalists.ts`: the found models of a Find best model and their chart data
  (`metrics/search-charts.ts`); `kept-validation.ts` and `comparison.ts`: a run's kept validation and the comparison's
  paired test and insights; `find-progress.ts`: Find's one task-bar progress over both phases; `evaluation.ts`: records
  nothing, `storedTrainingTable` is the data Run Evaluation and `evaluateModel` default to), `src/apply/`, `src/preparation/` (`pipeline.ts`: steps and their replay; `Eda:knnImpute`), `src/catalog/`.
- `databases/forge/schema.json` — the EMS schema; `src/generated/db.ts` is its generated typed client `forgeDb`.
- `agents/` — Datagrok AI (Grokky) knowledge, published with the package: `package-knowledge.yaml` and the
  self-contained `skills.md` (ARCHITECTURE.md, "Grokky knowledge (agents/)").

## Glossary

| Term | Code | Meaning |
|---|---|---|
| Model | `forge.model`, `ModelRow` | A trained model: what is needed to apply it, plus the training summary |
| Engine (Method in the UI) | `Engine`, `engine_*` columns | Functions sharing `meta.mlname`, roles by `meta.mlrole` |
| TrainingRun | `forge.training_run` | One recorded training: completed, failed or cancelled (a superseded one is not) |
| Application | `forge.application` | One application of a model to a table; secured by the model |
| DatasetFingerprint | `DatasetFingerprint` | Row count, column stats and a hash, kept instead of the training data |
| StorageMode | `model.storage_mode` | `none` / `reference` / `copy`: what a model keeps of its training data |

## Conventions and traps

- Comment annotations only; a `// Words: text` comment right above any function is read as an annotation tag.
- Logic folders (all but `ui/`) never import `ui/`, log or call `grok.shell`; expected failures throw `ForgeError`.
  Catches: `applyAndRecord`, `runTrainModel`, `saveTrainedModel` (record or clean up, rethrow), `runEvaluateModel` (a
  cancel becomes `Evaluation was cancelled.`), `TrainingQueue.run`, `trainFinalists` (keeps a failed found model's
  error, rethrows a cancel).
- Pass column lists, never frames: the engine calls, the imputer and the copy upload run on a `sharedFrame` through
  `onFrame`, which gives it back with `releaseFrame` (a frame gets its columns' events). Never write into a user's column.
  `ResultsPane` keeps frames and viewers until `clear()`, a hint or other data; `ui.empty` kills widgets (`close` needs a view).
- A masked `clone` of a text column keeps every source category (the empty one too): copy rows with `columnRowCopy`,
  never compact a user's column; the k-fold copies keep the full list on purpose.
- The method gets `TrainingRequest.prepared`; its target is the task's target (`taskTargetOf`): the selection's column,
  or for a classified integer target its class column (`preparation/class-column.ts`). `request.target` keeps the
  user's column; metrics, reports and thresholds read `prepared.target`. `features`/`target` are the selection
  (feature list, fingerprint). Replay: `oneHotCategories`; `skippedColumns` are not needed at apply.
- Predict probability is post-processing (`class-probabilities`): every label comes from `replayPostprocessing(prediction,
  options, probabilities)`; a toggle or a threshold change re-cuts (`recutResult`) without retraining. A method's
  probability input (`meta.mlprobabilities` naming a `train` input: SVM's `probability`) is hidden from the form
  (`visibleHyperparametersOf`) and always on (`withProbabilityInput`), so a toggle never retrains.
  `binary-classification` is the former regression mode: replayed for old models, never recorded.
- A plan has ONE limit, `budgetMs` or `maxTrials` (`searchPlanOf` refuses both). The trial cap counts every trial
  launched. An equal split runs the methods one after another and waits for a method's trials before the next share
  starts. A search is continued only through its `SearchResult.state`
  (in memory: its plan holds the columns); the executor's `resume` keeps each candidate's stream position, so a
  continued Tune or halving search draws the points one longer run would (an equal split splits the new limit
  equally again).
- A loop of awaited engine calls must `yieldToEventLoop` (microtasks hold back a cancel click and the repaint).
- Every `isApplicable` / `isInteractive` call ends within `CHECK_TIMEOUT_MS` (`NoAnswerError`); the Train view awaits
  only browser checks (`isServerCheck`) and merges the rest in `joinLate` under the same `checkNumber`;
  `TrainView.create(table, method, engines)` lets a test add a stub server method (`stuckEngine`).
- `ignore-missing` / `impute-missing` are recorded in `options`, never replayed. Prediction columns carry `predictive.model`
  (`PREDICTION_TAG`; `predictRows` adds none; an old model's markup is recognized by `apply/prediction-tag.ts`). Inserts of applications and runs need explicit `source`, `status`.
- Header defaults (`= 20`) are in `Property.initialValue`, strings in quotes (`'RBF'`): use `defaultValuesOf`.
- API lists are frames, one-model results objects; `object` outputs describe their keys in the output description
  (the generated API types them `any`). `agents/skills.md` repeats the API annotations and holds the API's error sentences (the README only names the functions):
  a change of an API function's name, inputs, result keys or error sentences updates it too.
- `deleteModel` deletes only Forge's own: a blob's `forge/model/<uuid>/` folder, a table named `<x> (training data)`.
- Validators read the form's problems, not their argument, and run only on non-empty values. A dialog validates every
  input it was given (hidden and folded too), focuses the last one on `show()` and re-checks Enter only on an input
  change: the Apply dialog reuses one row input per feature name, resets hidden inputs and adds its rows first.
- User-facing text says "method", never "engine". Every schema column declares a `friendlyName`. Never edit generated
  code: `src/package.g.ts`, `src/package-api.ts`, `src/generated/`.
- Schema change: bump `version`, `grok publish local` (destructive diffs applied; a `promotion` change is refused:
  publish a placeholder-only manifest first, which drops the data; a column `description` over 1024 characters fails
  the publish). `json` columns hold objects only; deletes are soft.
- Quality is one state per model from `metrics/quality.ts` (`qualityOf`; `storedQualityOf` and, for a session run, `runQualityOf` in `training/stored-quality.ts`); the verdict
  above the results, Insights, the grids, the balloon and the API only show it ([MODEL-QUALITY.md](MODEL-QUALITY.md)).
- `model` and `training_run` are eager: every insert (tests too) creates an entity, which a delete leaves with its
  grants (EMS bug); since the 2026-10-20 build the entities API no longer returns a newly deleted model's entity.
- `model.tags` is comma-separated text (EMS refuses a list in a single-row write): convert through `tagsText`/`tagsOf`.
- `renderProperties` of the handler replaces the platform's whole panel of a `forge.model` row (History is
  `auditPane`; no Chats); param funcs only add commands. A catalog row's `DomainRow` carries the catalog columns only.
- The context panel follows `modelsChanged` only through `ForgeModelHandler.followChanges` (subscribed once by
  `_initForge`; a gone model empties the panel, a new `version` rebuilds it). `modelsChanged` is per bundle: a test
  that writes from the test bundle and checks the panel starts its own `followChanges` and unsubscribes it.
- `grok.dapi.permissions.get` reads the wrapper project; a `grant` on a row is refused in tests (`shareRow`, `grok s`).
- Tables of data are grids (`readOnlyGrid`), never `ui.table`; the exceptions are the Compared models grid's tooltips and
  the Train view's Method settings name/value table (`ui.table`, the platform's `d4-item-table` look; the user's decisions of 2026-11-05
  and 2026-11-23). A plain `grok.shell.o =` freezes the panel for a
  second and ignores the next plain set: the catalog sets with `setCurrentObject(x, true, true)`.
- Tests type a tag chip into `input.d4-tags-selector-input` (`typeTag`); assigning the Tags `value` skips Enter.
- The core calls `forgeTrain`, `forgeApply`, `forgeApp` and `applyModel` (inputs by name) by name: renaming one or its
  inputs removes `ML | Models`, Browse > Platform > Predictive models (and `/models`) or breaks `grok.ml.applyModel`
  (core#1518). Forge has no `view`-tagged function: `/models` and the view type `models` are the core's. An `app` tag
  would prefix every view path the call creates with `/apps/Forge`.
- A tooltip that names an ML term goes through `ui/term-tooltip.ts` (`termTooltip` for an element, `termHtml` for
  `tooltipText`/`setTooltip`, `termText` for an `option`'s `title`, `describeOptions` for a whole select, `bindTerm`
  for a hover); no inline term texts. A Train view input without a term uses `INPUT_TEXTS` with `inputHtml` /
  `inputTooltip`; a method setting in the Train view's form `describeSetting` / `bindSetting` (its description is never
  a term); its grey line is at most 8 words: a longer rest gets a note in `SETTING_NOTES` (by the `train` function's
  `nqName` and the setting's name), never an edit of the method's package. Nothing follows a term's lines: data a place has to say
  is a tooltip of its own without a term. A new term goes into
  `TERMS` and the core feature folder's `tooltip-glossary.md` together. A grid header tooltip that is an element is given as a function
  (`() => termTooltip(...)`, `GridTooltips.headers` in `ui/data-grid.ts`) that builds it on each hover, so no
  element is shared between grids.
- `readOnlyGrid`/`bindTooltips`: a cell function returning `null` means no tooltip at all, `''` the cell's text. The
  gallery keeps its mode and sort in `grok.userSettings` (`Gallery.storage`, key `models`); tests switch it to
  `Forge view tests` (`useTestGalleryStorage`). A gallery's frame is its state (filter,
  current row, selection): the owner calls `rebind()` after replacing the grid's frame; `ui.empty` would kill the grid,
  the gallery moves nodes with `replaceChildren`.
- A panel function's widget is never detached: a pane holds no subscription. `grok s functions list --filter
  'name = "X"'` matches the friendly name. A JS `ui.bind` row gets only **Properties...**: use `ui.contextActions(row)`.
- A row reaches a Space only by the platform's drag of a model element (`ui.bind` / `ui.makeDraggable` with the row).
  Column inputs keep a removed column: the Train view drops it on `onColumnsRemoved`.
- UI tests switch `Gallery.storage` through `testStorageHooks()` in `ui-tests.ts`: a UI category that opens a Train
  view or a Models view calls it (one `category` block per name: a later `before` replaces an earlier one, and the Test
  Manager runs `before` and `after` around every test, so they stay light). Tune's and Find's search options live only
  in the view's `searchStore` (`SearchStore`, one key per method and `Find best`), gone when the view closes; a test of
  a block outside a view passes its own `Map`.
- Test layers: `grok test` keeps logic, form logic without a view, stub scenarios (`slowEngine`, `stuckEngine`,
  `instantEngine`: a fit at once with class probabilities, for Train view flows without a real training; a failing
  viewer), invariants (subscriptions, released frames; `ResultsPane` fed `ResultsData` built in code), registration and
  API functions, numbers and `restoreRun`; the user flows, the tooltips and the layout are BDD's (`bdd/`). UI tests
  never assert tooltip texts, pixels or CSS, and wait for a state (`awaitTrained`, `retrain`: a change drops
  `lastTraining` at once, `aria-busy` false; `waitUntil` with 20 s or more), never a fixed delay. Forge's `test()`
  declares `skipToCategory`, `skipToTest`, `returnOnFail` and `exclude`, so the CLI retries a failed run on a fresh
  page.
- Method `Auto (find best)` (`AUTO`, a caption) is a view state (`userChoice`), not an
  engine: `this.engine` stays the suggested method, and `Forge:trainModel` takes `method: 'auto'`; tests pick it with
  `AUTO`; the winner's engine must reach both the selection and the request.
  Choosing it, or the user choosing Auto-tune, drops `lastTraining` (`requestCheck()`): the heading shows `Best method`
  Not searched yet (`Already searched` while a Find's results are kept for the form's data: `foundSearches` by
  `searchDataKey`; the hint follows through `idleText`, its Compared models line only while found rows are listed) or the method Not tuned yet (read the state from `data-forge-quality="not-trained"`), Save
  and "+" are disabled until the search's winner is shown. A programmatic switch to Manual
  (`restoreRun`, a winner) goes through `TuneSettings.setManual`, which requests no check.
- Platform inputs (`BoolInput`, `RadioInput`, `ChoiceInput`, number inputs) fire `onChanged` when set to the value they
  already hold; a programmatic set reached from `setWinner` / `fillMethod` must check that the value differs, or it
  requests a check (Find's winner was trained twice). A set that must never check (the Missing values reset and
  `restore`) runs with the input's `notify` off (`TuneSettings.silently`).
- The current model and each Compared models row keep their run's `Training` in `TrainView.keptModels` (`training/kept-models.ts`, one store per tab). A restore
  sets the form under `isRestoring` (no input requests a check), then `requestCheck(true)`; `applyCheck` trains nothing
  while `lastTraining` is set, and trains `pendingRestore` at once. A test that needs kept models replaces
  `TrainView.keptModels` and puts it back (a fresh store isolates it from the tab's; `maxEntryBytes: 0` keeps nothing).
- Each run's validation for a comparison (`KeptValidation`, `training/kept-validation.ts`: out-of-fold predictions,
  folds, table rows) is kept in the view's own `TrainView.validations`, outside the `KeptModels` budget, only for the
  current run and the listed rows: filled in `completeRun` and on the restore of a kept model without one
  (`restoreRun` → `keepValidation`, e.g. a found model's), deleted with a dropped row, pruned after Find, cleared in
  `detach`. Per-fold metrics are not stored; `foldMetricsOf` computes them from it (a test reads `validatedRuns`).
- The comparison of checked Compared models rows (`ui/comparison-pane.ts`, `ComparisonPane`; its logic in
  `training/comparison.ts`) mounts through `ResultsPane.showComparison`, in place of the one-model rows: it releases
  the shown result's frames (Wrong predictions shows none), and leaving rebuilds the one-model viewers. It leaves first
  in `showResults`, `showHint` and `showTraining` (`TrainView.leaveComparison`, which `detach`es the pane), so any
  restore or training ends it. Its clicks restore and rank in a microtask: the rebuild detaches the grid or plot whose
  event is running. A test reads `TrainView.comparison` and `data-forge-comparing`, and checks rows through
  `ModelCards.click` (the user's path that fires `checksChanged`, in a microtask: await one), never `setChecked`;
  removing a checked row only changes an open comparison.
- The view continues a search only through its kept `SearchState` (`searches`, per mode, Tune per method) while
  `searchInputs` match; a repeated `startSearch` in a test continues the earlier one (the limit adds up). It starts
  nothing while Tune's or Find's problem holds (an invalid limit included), whatever `choice` it is given.
- A Find best model trains its found models (`training/finalists.ts`, `trainFinalists`) in the same queue job as the
  search; their numbers and chart data are computed there once and only read afterwards (Compared models, Best model
  search, Performance). A cancel in either phase throws, records nothing and shows only `Search cancelled.`. The
  task bar shows one task, `Finding best model (<n>%)`, over both phases (`training/find-progress.ts`: the search
  0-90%, the found models the last 10% in equal parts; no time left, never backwards). A test tells the phases apart
  by `TrainView.findPhase` (`search` / `finalists`; it exists for tests), not by the task-bar text.
  A Find without a found model (no leader, or every found model failed) shows its error and, like a cancel, keeps the
  last search's rows and Best model search.
- A completed Find lists its found models in Compared models (`ModelCards.showFound`), in place of the previous Find's
  found rows on the same data; the rows added with "+" stay, and "+" on a found row makes it one of them (`pin`). A
  found row differs only by its Model tooltip's `Found by the best model search`. `ModelCards` is the one `KeptOwner`
  of the view in `keptModels`: the winner keeps its model with `keep`, the other found models with `keep(...,
  {evicts: false})`, all uncounted (`ModelCards.isCounted`: outside `maxCount`, inside the byte budget) and protected
  while they are shown found rows; a new Find on the same data drops its found rows (the current model counts again,
  `KeptModels.refit`, the rest released); a change of the data searched (`TrainView.searchDataKey`: target, the set
  of features, preparation, validation, seed — not the method, its settings or the cut) hides the found rows
  (counted in the kept models from then on) until the data is back, when they show again and, under Auto, the
  winner is restored (`followSearchedData`, from `requestCheck`; a restore in a microtask); a Table change drops them.
  A cancelled Find changes no row.
  `ui.css` `div.ui-div > div.ui-box` is 400 x 300 px and accordion.css gives a `.ui-box` in the context panel's
  accordion `min-width: 250px` (a viewer root narrows to it): a fill rule must be more specific
  (`.grok-prop-panel .d4-accordion div.ui-div.forge-search-results > .ui-box.forge-search-results-plot`), and the
  pane's host needs `forge-pane-fill` (the expanded pane content is a flex box).
- The hover link between the Best model search chart, Leaderboard and heat map (never Compared models) goes through
  `mouseOverRowIdx` (debounced 50 ms, set only when it differs, never back to the source; an event of the run already
  hovered is dropped; `SearchResults` holds the subscriptions and `TrainPanes` `detach`es it on a refill); a grid
  hover filters the chart's own frame to the model's curve (fixed axes, `zoomAndFilter: 'no action'`; the legend
  then lists only that model), a chart hover only fades. A formula line with the title `' '` draws no label (an empty
  title shows the formula).
- Call `resultsPane.layout()` after the result rows change; never `ui.empty` the rows host without taking its box out
  first.
- The context panel kills every widget it holds on each change of the current object: `TrainPanes` keeps data only and
  builds its grids per render, refreshing the newest render's hosts while `isConnected`; set it with
  `setCurrentObject(panes, false, true)`; a pane grid has `allowChangeCurrentObject` false.
- A method's `meta.mlsemtypes` (`featureSemTypesOf`) makes columns of that semType pass every preparation step as they
  are (`isSemTypeFeature`; the `semTypes` parameters default to `[]` = today's behavior); `checkSelection` asks only the
  methods that take every such feature and gives the selection's method rule 7c; the Train view computes its
  `semTypes` once and passes the same list to Preparation and `checkSelection`. Forge Check (molecules)
  (`engines/check-method.ts`, tests named "Forge Check:") is temporary.
- Test rows are `forge-test-*`, deleted in `finally`; `expect(x, undefined)` checks against `true`; close a Train view
  with `closeTrainView` (waits for `isTraining`); `openTable` records no creation script (use `openIrisFromFile`).
- No test dataset has more than 10 000 rows, and SVM gets 1000 rows or fewer (it always fits class probabilities): a
  small table (`twoClassTable` in `src/tests/test-data.ts`) or the stub `slowEngine` (with an `EngineGate`, a training or, with role
  `'apply'`, an application stops at a known point; `cancelAtGate` cancels it there) where a test needs a slow or a
  cancelled training, application or evaluation.

## Commands

```bash
grok build --typecheck   # runs `grok api` first: regenerates src/generated/db.ts and package-api.ts
pnpm run lint            # excludes src/generated/
grok publish local       # debug publish; deploys the schema
grok test --host local   # --category <Area> --skip-build (publishes the last build: `grok publish local` first)
npx grok-bdd run         # bdd/: the user flows (login env: bdd/README.md); bdd/generated/ comes from `grok-bdd compile`
```
