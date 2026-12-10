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
  stored-limit migration, `search-panel.ts`: the Search bar chart
  and leaderboard in a splitter, `preparation-inputs.ts`: the Preparation group, `output-inputs.ts`: the Output group,
  `validation-inputs.ts`: the Validation group, `model-cards.ts`: the Compared models group with its grid, the ribbon's "+" and the current model's heading above the results), `evaluation-view.ts` (on `results-*.ts`), `forge-app.ts` (the Models
  view at `/models`: the catalog gallery), `gallery.ts` (search, list/cards/table, sort and count over a frame),
  `train-launcher.ts` (the empty catalog's **Train a model...**), `apply-model-dialog.ts`, `model-*.ts`; their
  readiness attributes: ARCHITECTURE.md, "Automation surface".
- `src/training/` (`train-api.ts`: `Forge:trainModel`; `training-queue.ts`: one at a time; `search.ts`: the Tune and
  Find best model (equal split or successive halving) searches, their record and continuation (`canContinue`,
  `continueSearch`);
  `browser-search.ts`: its trials; `evaluation.ts`: records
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
  cancel becomes `Evaluation was cancelled.`), `TrainingQueue.run`.
- Pass column lists, never frames: the engine calls, the imputer and the copy upload run on a `sharedFrame` through
  `onFrame`, which gives it back with `releaseFrame` (a frame gets its columns' events). Never write into a user's column.
  `ResultsPane` keeps frames and viewers until `clear()`, a hint or other data; `ui.empty` kills widgets (`close` needs a view).
- A masked `clone` of a text column keeps every source category (the empty one too): copy rows with `columnRowCopy`,
  never compact a user's column; the k-fold copies keep the full list on purpose.
- The method gets `TrainingRequest.prepared` (its target is always the selection's); `features`/`target` are the
  selection (feature list, fingerprint). Replay: `oneHotCategories`; `skippedColumns` are not needed at apply.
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
  Not searched yet or the method Not tuned yet (read the state from `data-forge-quality="not-trained"`), Save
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
- The view continues a search only through its kept `SearchState` (`searches`, per mode, Tune per method) while
  `searchInputs` match; a repeated `startSearch` in a test continues the earlier one (the limit adds up). It starts
  nothing while Tune's or Find's problem holds (an invalid limit included), whatever `choice` it is given.
- The bar chart fires `onCategoryClicked` only for a stack segment: the Search chart (no stack) selects its row
  (`onClick: 'Select'`) and the panel restores on a one-row selection of the shared frame. `ui.box` returns a viewer's
  root itself (it is a box), and ui.css `div.ui-div > div.ui-box` is 400 x 300 px: a fill rule must be more specific
  (`div.ui-div.forge-panel-fill > div.ui-box`); a grid keeps its own inline height unless a flex column sizes it.
- Search is the only bottom block of `ResultsPane` (one `splitV` with the result rows): call `resultsPane.layout()`
  after showing or hiding it; never `ui.empty` the rows host without taking its box out first.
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
