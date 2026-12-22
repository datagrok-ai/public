# Forge architecture

How Forge works now. Forge is predictive modeling as a package: engines that live in other packages, models stored in
an EMS schema owned by Forge, and the UI on top.

## Key decisions

- **Own schema instead of the platform model entity.** Models, training runs and applications are rows of the EMS
  schema `forge`. That gives typed storage, row security and an audit trail without core changes.
- **Engines stay in their packages.** Forge calls them through the `mlname`/`mlrole` contract and copies no engine code.
- **"Method" for users, "engine" in code.** Captions, messages and docs for users say method; code, the `engines/`
  folder, the `engine_*` columns and the `mlname` contract keep engine.
- **The platform's entry points open Forge.** On a server with Forge, the core's `ML | Models` menu, **Browse >
  Platform > Predictive models**, the address `/models` and `grok.ml.applyModel` call Forge's functions by name;
  without Forge the platform shows no predictive modeling tool (see "Core entry points"). Forge registers no menu, no
  app and no view function of its own: its view **Models** is the core's `/models`; its prediction columns carry the
  platform's `predictive.model` tag. Its storage stays its own (schema).
- **Training data never leaves the browser without consent.** Only the `copy` storage mode, chosen in the Save
  dialog, uploads it; `none` keeps a fingerprint of the data and `reference` a link to its source.
- **Every training attempt is recorded.** Completed, failed and cancelled runs are `training_run` rows, from the Train
  view (`source: ui`) and from `Forge:trainModel` (`source: api`, saved or not); a model row appears only on Save. A
  training superseded by a newer one (`TrainingQueue`) is not an attempt the user finished and is not recorded.
- **Every application is recorded.** Completed, failed and cancelled applications are `application` rows; a mapping
  the model cannot use is refused before any work and not recorded.
- **Application records inherit the model's security.** A record is visible to whoever can see its model. It can be
  written by anyone the `model` table lets insert, which today is every user through the table's Edit grant, so
  applications by users who can only view a model are recorded too.
- **No copies of the user's data.** Training and application pass lists of the user's columns themselves; a column
  is copied only where Forge would otherwise change it (see "Missing values" and "Application pipeline"), and the
  preparation steps add only Forge's own columns. A function that takes a table gets a frame of the columns
  (`preparation/shared-frame.ts`: `sharedFrame`) for the length of the call: every engine call
  (`engines/engine-calls.ts`), the imputer (`preparation/missing-values.ts`) and the training-copy upload
  (`storage/dataset-copy.ts`). A frame stays a parent of its columns and receives their events, so each runs its call
  through `onFrame`, which gives the frame back with `releaseFrame` (its columns removed) when the call ends, whatever
  happens.
- **Missing values reach only a method that handles them.** Rows with gaps are skipped or the gaps are imputed before
  the engine is called, unless the method has `meta.mlnativenans` (see "Missing values"); dates and very large whole
  numbers (bigint) are not numerical features.
- **An integer target with few values can be classified.** For an integer target with 2 to 20 values that are not
  almost all different and not named like a measurement the user chooses the task (two values: classification by default); the classifier learns a
  text class column and predicts integers again (see "Training pipeline").
- **The current model and the Compared models grid keep their models in the browser session, within a memory budget** (see "Kept models"); nothing of it
  reaches the server or survives a reload.
- **Later:** more engines, MLflow models and the migration of existing models.

## Components and data flow

```
package.ts ──> ui/forge-app.ts ───> storage/, generated/db.ts    (catalog query, modelsChanged)
           │                    ├─> catalog/                     (Applicable to, Compare)
           │                    ├─> ui/gallery.ts, ui/train-launcher.ts
           │                    └─> ui/model-actions.ts, ui/model-handler.ts, ui/model-comparison.ts,
           │                        ui/apply-model-dialog.ts, ui/data-grid.ts
           ├─> ui/train-view.ts ──> training/ ──> preparation/, engines/, metrics/, apply/ (evaluation.ts)
           │                    ├─> ui/results-pane.ts ──> training/insights.ts (qualityInsights, evaluatedLine),
           │                    │                      │   training/stored-quality.ts (insightContextOf),
           │                    │                      │   ui/metrics-table.ts, ui/results-layout.ts,
           │                    │                      │   the method's visualize (preparation/shared-frame.ts)
           │                    │                      └─> ui/results-viewers.ts ──> metrics/, preparation/shared-frame.ts,
           │                    │                                                    apply/ (scatteredColumn, copyInto), ui/data-grid.ts,
           │                    │                                                    ui/results-layout.ts
           │                    ├─> ui/runs-panel.ts ──> metrics/, ui/data-grid.ts, ui/results-viewers.ts (resultsTitle),
           │                    │                       engines/, preparation/, training/, generated/db.ts (types),
           │                    │                       ui/tune-settings.ts (TuneStatus)
           │                    ├─> ui/comparison-pane.ts ──> training/comparison.ts (comparisonInsights, comparisonVerdict ──>
           │                    │                        training/kept-validation.ts, training/search.ts, metrics/,
           │                    │                        training/insights.ts (Insight, ModelOrigin, uncertainAction),
           │                    │                        sci-comp stats), training/kept-validation.ts, metrics/search-charts.ts,
           │                    │                        metrics/dummy.ts, ui/model-charts.ts, ui/model-grid.ts, ui/run-info.ts,
           │                    │                        ui/results-viewers.ts (curve constants), ui/data-grid.ts
           │                    ├─> ui/model-cards.ts ──> ui/model-grid.ts, ui/run-info.ts, ui/metrics-table.ts
           │                    │                        (metricIdsOf), ui/runs-panel.ts, ui/tune-settings.ts (TuneSettings),
           │                    │                        ui/collapsible-group.ts, ui/button-gate.ts, ui/rich-tooltip.ts,
           │                    │                        metrics/, training/k-fold.ts, training/kept-models.ts (types)
           │                    ├─> ui/model-grid.ts (the ranked grid of Compared models) ──> ui/run-info.ts,
           │                    │                        training/search.ts (compareRanked,
           │                    │                        directionOf), metrics/, ui/data-grid.ts (pickableGrid, cssColor,
           │                    │                        numberColumn), ui/runs-panel.ts (isSameModel), ui/term-tooltip.ts,
           │                    │                        columns.ts
           │                    ├─> ui/train-panes.ts ──> ui/search-results.ts ──> metrics/search-charts.ts,
           │                    │                        training/finalists.ts (types), training/search.ts,
           │                    │                        ui/model-charts.ts (CurvesChart, heatMapFrame, narrowHeader ──>
           │                    │                        ui/results-viewers.ts (CURVE_LOOK), metrics/search-charts.ts),
           │                    │                        ui/results-viewers.ts (FPR,
           │                    │                        THRESHOLD, BASELINE), ui/data-grid.ts, columns.ts
           │                    ├─> ui/run-info.ts (RunInfo: a run's settings, kind, metrics and quality tooltips) ──>
           │                    │                        ui/metrics-table.ts (metricIdsOf, valueColumns), metrics/, engines/,
           │                    │                        training/stored-quality.ts, ui/tune-settings.ts (TuneStatus)
           │                    ├─> training/finalists.ts (trainFinalists) ──> training/search.ts, training/train-model.ts,
           │                    │                        metrics/search-charts.ts, metrics/dummy.ts
           │                    ├─> training/find-progress.ts (FindProgress: Find's one task, 90% search, 10% found models)
           │                    ├─> training/kept-models.ts (KeptModels: the current and the rows' trained models, trainingBytes,
           │                    │                           isMemoryError)
           │                    ├─> training/kept-validation.ts (KeptValidation: the out-of-fold predictions, folds and
           │                    │                               rows a comparison reads) ──> metrics/, preparation/pipeline.ts
           │                    ├─> ui/preparation-inputs.ts ──> preparation/, ui/missing-values-inputs.ts
           │                    │                               (ui/tune-settings.ts: TuneSettings.silently),
           │                    │                               ui/collapsible-group.ts
           │                    ├─> ui/output-inputs.ts ──> metrics/, preparation/pipeline.ts, ui/collapsible-group.ts,
           │                    │                          ui/tune-settings.ts (TuneSettings, CUSTOMIZED)
           │                    ├─> ui/tune-settings.ts ──> training/search.ts (searchSpaceOf, rangeProblem), engines/, metrics/
           │                    ├─> ui/validation-inputs.ts ──> training/k-fold.ts, ui/collapsible-group.ts
           │                    ├─> ui/task-input.ts ──> training/target-task.ts (targetTasksOf), ui/limit-inputs.ts
           │                    │     training/target-task.ts (targetTasksOf) ──> training/measure-column.ts (measureOf)
           │                    ├─> ui/button-gate.ts (Train, Tune)
           │                    ├─> training/search.ts (tuneSearch) ──> training/k-fold.ts, training/train-model.ts, engines/
           │                    ├─> training/browser-search.ts (browserSearch: the trials) ──> training/search.ts,
           │                    │                                                            training/train-model.ts, metrics/
           │                    ├─> ui/save-model-dialog.ts, ui/apply-model-dialog.ts, ui/forge-app.ts (the balloon)
           │                    └─> storage/  ──> generated/db.ts  (grok.dapi.domains -> EMS schema forge)
           │                                  ├─> grok.dapi.files  (System:DomainFiles/forge/model)
           │                                  └─> grok.dapi.tables (training data copies)
           ├─> ui/apply-model-dialog.ts ──> apply/, engines/, preparation/, generated/db.ts (model query),
           │                                constants.ts (MAX_MODELS)
           ├─> apply/ (runApplyModel) ──> preparation/, engines/, storage/ (findModelRow, blob path),
           │                              generated/db.ts, grok.dapi.files (blob read)
           ├─> training/train-api.ts (runTrainModel) ──> training/, preparation/, engines/,
           │                                             storage/ (saveTrainedModel, the run record)
           ├─> storage/model-store.ts (runDeleteModel: findModelRow, then deleteModelRow)
           ├─> training/train-api.ts (runListMethods) ──> engines/method-list.ts (methodList), training/
           ├─> catalog/list-models.ts (runListModels) ──> generated/db.ts, catalog/ (applicableTables, metricColumns),
           │                                              apply/ (featureSchemasOf), grok.dapi (entities)
           ├─> catalog/get-model.ts (runGetModel) ──> storage/ (findModelRow, ownBlob, dataset-ref), catalog/
           │                                          (applicableTables, loginsOf, model-activity), apply/, metrics/,
           │                                          training/
           ├─> catalog/model-edit.ts (runUpdateModel) ──> storage/ (findModelRow, modelsChanged), generated/db.ts
           ├─> training/evaluate-api.ts (runEvaluateModel) ──> training/ (evaluation.ts, insights.ts, metricsRecordOf,
           │                                                  stored-quality.ts: storedQualityOf), metrics/,
           │                                                  apply/ (loadedModelOf, apiMapping), engines/,
           │                                                  storage/ (findModelRow, dataset-ref)
           ├─> ui/model-handler.ts ──> ui/rich-tooltip.ts (the tooltip), generated/db.ts (features read once),
           │                       apply/ (featureSchemasOf),
           │                       storage/model-store.ts (modelsChanged, followed)
           │                       └─> ui/model-panes.ts (modelAccordion, modelIcon, userOf, isShownVersion) ──>
           │                                                  apply/application-store.ts (applicationRecorded),
           │                                                  catalog/, generated/db.ts, grok.dapi (users,
           │                                                  entities, permissions), DG.DomainObjectHandler
           │                                                  (audit, sharing), ui/data-grid.ts,
           │                                                  ui/save-model-dialog.ts (writeModelInfo),
           │                                                  ui/metrics-table.ts (MetricsTable, storedSummary),
           │                                                  ui/evaluation-view.ts ──> training/evaluation.ts
           │                                                  (storedTrainingTable), apply/, catalog/ (applicableTables),
           │                                                  engines/, ui/metrics-table.ts, ui/results-pane.ts,
           │                                                  ui/button-gate.ts
           ├─> ui/model-actions.ts ──> catalog/, storage/, ui/model-handler.ts, ui/apply-model-dialog.ts,
           │                           ui/edit-model-dialog.ts, DG.DomainObjectHandler (openShareDialog: shareRow)
           ├─> ui/model-comparison.ts ──> catalog/, ui/data-grid.ts, ui/model-panes.ts (modelIcon),
           │                              PowerGrid's Forms viewer
           ├─> ui/prediction-column-panel.ts ──> apply/prediction-tag.ts, ui/model-handler.ts (the card)
           └─> ui/table-models-panel.ts ──> catalog/ (modelsFor), constants.ts (MAX_MODELS), generated/db.ts,
                                            ui/model-handler.ts (the tooltip), ui/apply-model-dialog.ts (openApplyDialog),
                                            ui/train-view.ts
```

- `ui/term-tooltip.ts` (used by every UI module that names an ML term, over `ui/rich-tooltip.ts` and
  `metrics/` ids) holds `TERMS`, one entry per term key (the metric and statistic ids and the keys of `OTHER_TERMS`): a title,
  what the term is and how to read it, the texts of the approved tooltip glossary. Three builders give one format for
  each binding kind: `termTooltip(key)` an element (grid headers and cells, `ui.tooltip.bind`), `termHtml(key)` an
  HTML string (`tooltipText`, `setTooltip`; it escapes the term itself) and `termText`
  plain lines (an `option`'s `title`, set for a whole select by `describeOptions(select, keyOf)`); `bindTerm(element,
  key)` binds `termTooltip` on hover. The term's lines come first, the how-to-read line in grey when the term has one (`howToRead` is
  optional: `target`, `q1`-`q3`, `methodView`, `classHeatMap`, `rankBy` and `searchLimit` have none;
  `forge-tooltip-minor`; plain
  in `termText`); nothing follows the term's lines: no rule, no value lines; data a place has to say goes into a
  tooltip of its own without a term. Logic folders keep no texts of terms: `Insight.term` (`training/insights.ts`) names one as
  an `InsightTerm` (one of `INSIGHT_TERMS`) and `results-pane.ts` builds it in the plain form: `termLines(key)`, the
  term's lines without its title, every line in the normal text style, as the Insights items' other tooltips (the
  user's decision of 2026-12-22), followed only by the grey `See <Panel>.` pointer of a mounted panel; every other
  place shows the term block.
  The same file holds `INPUT_TEXTS`: the texts of the Train view inputs that name no term (only its Table), in the
  term format but not terms and not glossary texts; the inputs of the other dialogs keep their plain tooltips.
  `inputTooltip(text)` and `inputHtml(text)` build that format from a `Term` without the `forge-term`
  class; `termTooltip` and `termHtml` delegate to them. A method setting's tooltip is built from its description:
  `settingText(caption, description, choices, note)` collapses the whitespace, drops paired backticks, and splits at the
  first sentence end (`.`, `!` or `?` before whitespace and an uppercase letter or a digit, not after `e.g`, `i.e`,
  `etc`, `vs`, `cf`, `approx`): the first sentence black, the rest grey; a description that starts with one of the
  setting's choices and a colon stays whole; an empty one gives no tooltip. A setting whose rest runs long gets
  Forge's own grey line from `SETTING_NOTES` (by the `train` function's `nqName`, any case, and the setting's name; at
  most 8 words; the engines' descriptions are not changed): `note` replaces the rest. `settingTextOf(caption,
  property, func)` gives a setting's text with its note; `describeSetting(input, property, func)` sets it on an input
  (hyperparameters, Impute's Neighbors and Distance), `bindSetting(element, text)` binds a text computed once per row on
  hover (Tune's search options); `func` is the function the property belongs to (required, so every place passes it);
  the Method settings pane keeps the plain description. Spacing is CSS on
  `forge-tooltip`: 4 px under the title (`forge-tooltip-title`, `forge-cards-tip-head`, `forge-quality-tip-state`) and
  before the first grey line of a run.

- `package.ts` holds the annotated functions only: `forgeApp` (the Models view; no `app` tag, so not in
  `Browse > Apps`; see "Models view"), `forgeModels` (opens or focuses the view; no menu), `forgeTrain` and `forgeApply` (no menu of their own: the core's `ML | Models
  | Train Model...` and `Apply Model...` call them, see "Core entry points"), the API functions `applyModel`, `trainModel`, `deleteModel`, `listMethods`, `listModels`, `getModel`,
  `updateModel`, `evaluateModel` and `shareModel`, the autostart `_initForge` (registers
  the model handler with the model commands and the context panel's follower, the comparison handler and the Train
  view handler),
  `isPredictionColumn`, the column panel
  **Predicted by** (function `predictedByPanel`) and the table panel **Models** (function `tableModelsPanel`).
  They delegate to `ForgeApp`, `TrainView`, `openApplyDialog`, `runApplyModel`, `runTrainModel`, `runDeleteModel`,
  `runListMethods`, `runListModels`, `runGetModel` (with `grok.shell.tables`), `runUpdateModel`, `runEvaluateModel`,
  `openShareDialog`, `ForgeModelHandler.registerOnce`, `registerModelActions`, `ForgeModelHandler.followChanges`,
  `ModelComparisonHandler.registerOnce`, `TrainPanesHandler.registerOnce`, `isForgePrediction`, `predictedByPane` and `tableModelsPane`. `_initForge` reads the registered handlers' names once
  (`DG.ObjectHandler.list()`) and every `registerOnce` call skips a handler already there, so a second `_initForge` (or
  the test bundle) registers nothing twice; the model commands and the follower are set up only with a newly
  registered handler.
- Every table of data in the UI but the Compared models grid's tooltips and the Method
  settings pane's table (plain `ui.table` by the user's decisions of 2026-11-05 and 2026-11-23, see "Compared models")
  is `readOnlyGrid`
  (`ui/data-grid.ts`):
  `DG.Viewer.grid` without editing, row header, current-row indicator and new-row icon, as wide as its host and as tall
  as the rows its filter leaves, up to `maxRows` (15 by default, 10 for **Training runs**, 5 for the **Wrong
  predictions** pane), then it scrolls: an inline height of the header plus `rows * rowHeight` px plus the horizontal
  scroll bar's `offsetHeight` (0 while hidden; the grid takes it off the rows' height, so exactly `rows` full rows show
  and no vertical bar for a short table), the header one row high until the grid draws, then `colHeaderHeight` (20 px,
  less than a row: taking the larger of the two showed a sliver of a sixth row), checked after each
  `onAfterDrawContent` and set only when the filtered rows, the header, the row height or the bar (its inline
  `display`; its height read once it is laid out) changed, so a filter or row change refits it (a header whose names wrap, as the Training runs metric
  columns', is taller). It is also fitted on `onDataFrameChanged`, so a new frame has its height before its first draw:
  a frame first drawn at the old, lower height scrolled to its current row and stayed so once the grid grew (the
  Compared models grid after a second "+" whose model ranks second showed only that row and a vertical bar). A scroll
  back inside `onAfterDrawContent` is no way out: it throws `Cannot fire new event. Controller is already firing an
  event`. After a width change (a draw whose `root.clientWidth` differs from the last draw's) every read-only grid
  scrolls back to its first column, in a microtask out of the draw's event: with the row header hidden a grid could keep a
  horizontal scroll that cut its first column (the Performance grid after a training in a narrow slot showed `tric` for
  `Metric`; the platform's box plot stats grid scrolls back the same way). A height change (a fit) keeps the user's
  horizontal scroll. A grid hidden (its group
  collapsed or hidden) keeps its last height while its rows change; the
  show resizes it, and the draw that follows refits it, so it never stays collapsed (checked on 2026-12-08 for the
  Compared models grid: the first "+", collapse and expand, rows added while collapsed, all rows removed and added again,
  a Target away and back; the `UI: Compared models` ranking test checks the shown grid's height against its header and rows).
  Tooltips come from `{headers, cells}` (by column name; the cells as functions of the row)
  through `bindTooltips` (`onCellTooltip`: a cell function's `''`
  or none shows the cell's value, `null` no tooltip at all, as the metric values without a finding; an element is shown
  as it is).
  `pickableGrid(df, tooltips, onPick, {maxRows, isFixed})` is a `readOnlyGrid` whose rows are picked by a click: the
  current-row indicator on, no current object set, every cell click hands `onPick` its table row (null off the rows);
  `isFixed` turns sorting and row selection off. Training runs, Compared models, the Leaderboard and the heat map use
  it. `cssColor(token)` reads the canvas colour of a CSS custom property (`--grey-3`) once.
  `numberColumn` builds the grids' float columns (format `0.000`); `textColumn`, `intColumn` and `boolColumn`
  (`columns.ts`, not UI, also used by `catalog/`, `engines/method-list.ts` and `training/train-api.ts` for the API
  lists) their string, int and bool columns.
- `ForgeApp`, the view **Models** (see "Models view" for its address and gallery), shows the catalog. Its
  `aiDescription` (the view's briefing for the platform's AI assistant) describes the address, the search, the modes,
  **Applicable to**, the context panel, the menu, the refresh icon and the empty catalog's **Train a model...**, and names the API functions and `agents/skills.md` (see "Grokky knowledge (agents/)").
  `ForgeApp.loadModels()` queries the catalog columns and sets the captions; the refresh icon, the toolbar's only
  action, reloads the catalog (the subscriptions to the current frame are replaced on reload and dropped in
  `detach()`). Applying, deleting and comparing are the model's menu items (below) and the context panel's. The menu's
  **Compare** (`compareSelected`) opens `openComparisonView` (`ui/model-comparison.ts`) of the selected rows, read with
  `COMPARE_COLUMNS` and kept in catalog order: the table view **Compare models** of `compareModels` with the PowerGrid
  **Forms** viewer added (without PowerGrid, a balloon says to install it). **Applicable to** is a `ui.input.table` (empty = every model; the
  platform's input tracks the open tables and keeps its Open file icon) and filters the catalog's rows in the browser with
  `requiredFeaturesOf` and `isSuggested`, as `applicableTables` does, once per distinct required feature list in a pass; the input empties itself when its table is closed but
  reports no change, so the catalog filters again on `onTableRemoved` when the table it filters by closed, and treats
  a closed table as none. A new current row becomes the current object
  (`grok.shell.setCurrentObject(ForgeModelHandler.rowOf(...), true, true)` of the row's values, the `features` text
  parsed; forced, since a plain set within a second of the previous one is ignored); no current row, two or more
  selected rows, or the model the panel already shows, leave the context panel as it is. A selection change, debounced
  300 ms, makes a `ModelComparison` of two or more selected rows the current object (read with `COMPARE_COLUMNS`; a
  sequence number drops a slower, older read); with fewer it shows the current row's model, without a current row the
  one selected row's, and with neither it empties a comparison (`setCurrentObject(null)`, the platform's empty panel,
  `property_panel.dart:116-118`); `detach()` outdates a read still running. A reload (the refresh icon or
  `modelsChanged`) replaces the grid's frame, so `refresh()` reads the current row and the selected rows when the new
  frame arrives and finds them again by id (a sequence number drops an older reload that ends later); a deleted row is
  simply gone. The panel keeps the object it shows, unless that is a comparison with a model the reload no longer has
  (`isStaleComparison`, a delete): then it shows the selection again by the rule above (once: a restored selection does it
  through its change event), and is emptied rather than left on the comparison. A single model the panel shows follows
  its changes and its delete by itself, catalog or not (`followChanges`, see "Model handler and panels").
  Right-clicking a model (`fillMenu`: a card or a list row through the gallery's own popup, a table row through
  `extendMenu` on `grok.events.onContextMenu`) gives `CATALOG_ACTIONS` (`addModelItems`, with **Applicable to** as the
  preferred table: Apply... through `openModelApply`, Edit model..., Share..., Download, Delete model through
  `confirmDeleteModel`, all in `ui/model-actions.ts`) and, with two or more selected rows, a separator and **Compare**;
  the platform's model commands are not in it. The toolbar holds the refresh icon left of the search box
  (`forge-gallery-actions` in `css/forge.css`), in `--blue-1`, the blue of an input's own icons (ui.css); **Applicable
  to** is the gallery's line under it. The
  table mode's grid takes the full width and height of the view (inline sizes). The grid's `onCellTooltip` shows the
  model's rich tooltip (`modelTooltip(cell)`: `forgeModelHandler.renderTooltip` of the row's catalog values, as the
  Domains card and the panel title) for a **Name** cell, the column's meaning (`MODEL_HEADERS`) for a header, and
  nothing of its own for any other cell, which keeps the grid's tooltip. An empty catalog shows `emptyHint`:
  `No models yet.` and **Train a model...** (`launchTraining(null)`).
- `modelsChanged` (an rxjs `Subject` in `storage/model-store.ts`) fires after every successful `saveModel`,
  `updateModelInfo` and `deleteModel`, whoever calls them; every open `ForgeApp` subscribes in `this.subs` and reloads
  itself, 300 ms after the last of a burst (tag chips written one by one reload it once); the context panel follows it
  too (`ForgeModelHandler.followChanges`, subscribed once by `_initForge`).
- `TrainView` (tab **Predictive model** with the core's model icon, `ui.iconSvg('model')` returned by `getIcon()`)
  holds the form, the live validation, the live training and the results. `TrainView.openFor(table)` opens it on a
  table (the boundary of the table pane's **Train**); `TrainView.open()` (`forgeTrain`, the core's `ML | Models | Train Model...`) calls it with the
  current table, or says "Open a table first.". The form is one `ui.form`, so the platform
  aligns every label in it: the group **Data** (Table, Target, Task, Features), the group **Preparation**
  (`PreparationInputs`, below; hidden while none of its inputs applies), the group **Model** (the input Method, whose
  first item is `Auto (find best)`, and the method's `TuneSettings`, see "Search": **Settings** with its ↺ reset in Manual or its ⚙
  in Auto-tune, then the hyperparameters in Manual or the ⚙'s **Search options** in Auto-tune; under Auto the form's
  `FindSettings`, `form.find`, instead: the ⚙ next to Method shows its **Search options**: Metric, Limit, Max time or
  Max trials and Candidates), the group **Output** (`OutputInputs`, below; hidden for a target with fewer than two
  classes) and the group **Validation** (`ValidationInputs`, below; collapsed at the start), the others expanded at the
  start, then the action row `actionRow` (`forge-train-row`, a `ui.buttonsInput` of three `ui.bigButton`s:
  `trainButton`, `tuneButton`, `findButton`, at most one shown by `showActions`: **Find** under Auto, **Tune** in
  Auto-tune, **Train** for a method that does not retrain live, none (the row hidden) for a live one;
  `position: sticky; bottom: 0` on the `--white` background, so it sits right under Validation on a short form and
  stays at the bottom edge while a taller form scrolls), and last the
  **Compared models** group (`ModelCards.group`, see "Compared models"). The view is a
  resizable split (`ui.splitH(..., true)`): the left box starts 400 px wide (`FORM_WIDTH`) and holds the form's panel
  (`forge-train-form`), which scrolls by itself; the results take the rest (`forge-train-results`, scrolling), with the
  training loader (`resultsStatus`) in the **Performance** header with a result, under the heading with a hint. `splitH` sets each box's
  `flexGrow` inline at its first layout (and again on a splitter drag), so a view opened narrow would give the form most
  of any later growth: `css/forge.css` overrides it with `!important` on the boxes' classes (`forge-train-form-box`:
  `flex-grow` and `flex-shrink` 0; `forge-train-results-box`: `flex-grow` 1), so the form keeps its width (the
  splitter's) as the window grows or shrinks and the results take or give up the difference.
  The ribbon holds **Save** (`ui.bigButton`), then the "+" of the current model; the results panel starts with the
  current model's heading (see "The ribbon and the heading" under "Compared models"). The platform's column inputs keep a column removed from the
  table until their dialog is opened again, so the form listens to the table's `onColumnsRemoved` (in `formSubs`) and
  empties **Target** or unchecks the **Features** that are gone (`dropRemovedColumns`), each a change as any other. A
  Table change rebuilds the form; the groups'
  subscriptions (`formSubs`) are dropped then and in `detach()`, the hyperparameter inputs' (`methodSubs`) on every
  Method change too. The view keeps the latest training in `lastTraining`: `result`, `runId`, the method, the table and the user's feature and target
  columns, the `datasetName` and `fingerprint` taken at training time, `isSaved`, the `run` it was recorded as and the
  `sourceVersions` of the user's columns (each `Column.version` when the data was prepared); any change drops it at once. The same object is
  what the current model and a row keep (`TrainView.keptModels`, see "Kept models"): a restore of a kept model makes it
  `lastTraining` again.
  **Save** is disabled until a training result exists, while a training runs, and once that result is saved: OK in
  `ui/save-model-dialog.ts` (Name, prefilled, Description, Tags and **Data storage**, see "Saving") calls
  `saveModelAs(info, choice)`, which marks the training saved before it writes (`saveTrainedModel`, see "Saving"), so
  one training becomes at most one model; a failed write enables **Save** again and shows the write's error. A
  failure of the run's link comes after the row is written, so it also enables **Save** again and a second Save
  makes a second model of the same training. **Name** is not nullable and its validator refuses a blank name ("Enter
  a name for the model."), so OK is disabled with that tooltip and the dialog's own validation blocks Enter too. The
  same form (`modelInfoDialog`; `saveModelDialog` adds the storage block to it) is **Edit model**. After a save the balloon `Model "<name>"
  saved.` has the links **Apply...** (`openApplyDialog` on the training table, the new model preset) and **Show in the
  catalog** (`ForgeApp.open()`, which focuses an open catalog view instead of opening a second one). The results are
  a `ResultsPane` (`resultsPane`, see "Results"); `Training.request` keeps the `TrainingRequest` the
  result was trained on (the prepared columns, the selection's target, `keptRows`) for it. The Performance panel's grid is a
  `MetricsTable` of `ui/metrics-table.ts`, shared
  with the model's **Performance** pane (it builds one there). The pane keeps one while results come (a training,
  a threshold re-cut): `update(summary)` rewrites the values in place, refills the bullet list and repaints the marks when
  the metric rows and the value columns are the same, so the grid neither flickers nor loses its column widths; other
  rows (task, AUC-ROC, the Crux ids) build a new one (the rows are the ids with a validation value or an evaluation
  value, in `METRIC_IDS` order: `balancedAccuracy`, `mcc`, `averagePrecision`, `logLoss` and `brier` after `auc`; a
  model saved before AUC-ROC, the Crux ids or the probability ids existed gets those rows with Train and Validation empty when evaluated; a change of the
  Test or Evaluation column builds a new one too); a hint shown in between detaches the grid and keeps it. It is a frame of **Metric**, **Train**, **Validation**,
  with `metrics.test` **Test** and, with `MetricsSummary.evaluation`, **Evaluation** (format `0.000`) in a
  `readOnlyGrid` with the column terms as header tooltips (`MetricsTable.headers()`) and each metric's term
  (`termTooltip(id)`) on its **Metric** cell (a value's tooltip is
  `metricTooltip(value, findings)`: its findings' texts, led by `tinyValueText` (`3.2e-05.`) only for a non-zero value
  shown as `0.000`; no tooltip at all, `null`, otherwise), then a
  bullet list (`ul`): `Missing values: kept (the method handles them)` (only under `keep` when the training features
  had gaps), `Rows: <used> used, <skipped> skipped (missing values)` (only when rows were skipped),
  `Validation: <folds>-fold cross-validation on <rows> rows` or `Validation: hold out of <p>% (<n> rows)` (from
  `MetricsSummary.splitting`, `splittingOf(model.splitting)` for a stored model; `, stratified` after it when
  `isStratified`; `heldOutCount` of the stored `trainFraction`), `Split seed: <seed>` (absent when `isShuffled` is
  false; an older splitting without it counts as shuffled) with the seed in a selectable
  `forge-seed` span and the copy icon right after it (**Copy the seed**, balloon `Split seed <seed> copied.`),
  then, with `MetricsSummary.search` (the training's `search`, or `storedSummary`'s `searchRecordOf(model.search)`),
  `Search: <Tune> by <metric>, <limit>: <N> trials of <M> method(s), chosen by the one-standard-error rule` (Find
  best model: `chosen by the highest <metric>`, `the lowest <metric>` for a minimized one; for a found model
the search did not choose, `MetricsSummary.method`: `…, the best settings of <Method> (the search chose <Chosen>)`)
  (`limitCaption`: `limit 5 min` (`<n> s` for seconds that are not whole minutes) or `limit 100 trials`, both joined
  by ` + ` for a continued search of both kinds, then `, Focus on leaders` for successive halving; `<N> trials of ` is
  left out without a time in the limit, as the limit gives the count: `limit 100 trials: 3 methods`) and either
  `Test: <rows> rows held out before the search` or `Validation after a search is optimistic: the best of the trials
  was chosen on it`, `Positive class: <class>` (two classes only), `Classification threshold: <t>`
  (`MetricsSummary.threshold`: the result's `binaryClassificationThreshold` in the view, `storedSummary`'s for a
  model whose options record `class-probabilities`; with `thresholdMetric`, the view's result's
  `options.thresholdMetric`, the optimized variant, see "The threshold in the view") and `Evaluation: <table> (<rows> rows[, <n> skipped
  (missing values)])` (with an evaluation). The `qualityFindings` of `MetricsSummary.quality` (the view's
  `runQualityOf(result.metrics, result.search)`, `storedSummary`'s `storedQualityOf(model)`) mark one cell for an orange
  or red state: the primary metric's value on the evaluated split (Validation, or Test after a search when its rows are
  enough; Train for Weak by the training fit); `onCellPrepare` paints it `DG.Color.failure` for a red state and `DG.Color.orange` for an orange one, and its
  tooltip is the state's `qualityText` (`No better than always answering 'Caucasian'.`), without the value or the
  column's phrase (the header keeps that). A green state marks nothing.
- `CollapsibleGroup` (`ui/collapsible-group.ts`, classes `forge-group*` in `css/forge.css`) is the folding block of
  the Train view groups and of the Apply dialog's **Columns** and **More options**: a header with a chevron, the
  caption and an optional summary (red with `forge-group-invalid`), in Diff Studio's style; the chevron sits in a
  fixed-width box (`forge-group-chevron`), so captions line up whether a group is open or folded.
  `expandOnError(inputs)` opens the group when one of its inputs is validated with an error; the state is not
  remembered. The header carries `aria-expanded` and the summary `aria-invalid` (see "Automation surface").
  `CollapsibleGroup.showInput(input, isShown, default)` sets the platform's `input.visible` and gives an input that
  hides its default back (Preparation and Output; both groups hide their inputs once before the first update, so that
  update resets nothing).
- Table carries `INPUT_TEXTS.trainTable` (`inputHtml`); Target, Features and Method carry their terms (`termHtml` through
  `tooltipText`, the caption's tooltip; Target adds its skipped-rows line). Hyperparameter
  inputs come from `ui.input.forProperty`; their caption tooltip is `describeSetting` over the `train` input's
  `description` and the `train` function (its grey line from `SETTING_NOTES` where Forge has one). For an
  invalid input the platform shows the tooltip text with the validator messages in red below it.
- **Missing values** (`ui/missing-values-inputs.ts`, `MissingValuesInputs`, used by the Train view and the Apply
  dialog) is a radio of **Skip rows** / **Impute** with its options on one line (`forge-inline-radio`), shown only
  when its columns have gaps, with the `missingValues` term alone as its tooltip; the **Skip rows** / **Impute** options carry the `skipRows` / `knnImpute` terms. **Impute** is offered
  only when `Eda:knnImpute` exists; choosing it shows the function's own inputs (**Neighbors**, **Distance**, from
  `imputeSettingsOf` with `defaultValuesOf`, their tooltips by `describeSetting`) right under it. Hiding them puts their defaults back, so a hidden invalid
  value cannot block the form; that reset and `restore` set the inputs that differ with `notify` off
  (`TuneSettings.silently`), so they never
  call the owner's `onChanged`: `restore` shows the inputs as they then apply itself, and its callers check the form
  when they need to (`restoreRun` and the Apply dialog do; `startSearch` must not). A user's change of
  the radio, **Neighbors** or **Distance** still calls it. `setKeeps(true)` (the Train view, for a method with
  `handlesMissingValues`) and `restore` of a `keep` setting (the Apply dialog) hide it all and make `settings()`
  `keep`, with or without gaps.
- **Preparation** (`ui/preparation-inputs.ts`, `PreparationInputs`, Train view only) owns its `CollapsibleGroup`:
  **Missing values** (the `MissingValuesInputs` above), **One-hot encoding** (shown while a checked feature
  is text or yes/no; checked when it appears if every such feature, the all-unique ones aside while Skip unique
  categories is checked, has at most `ONE_HOT_MAX_CATEGORIES` (20) categories (`defaultOneHot` in
  `preparation/pipeline.ts`, also `Forge:trainModel`'s default), else unchecked: a deviation from the
  built-in tool, which always starts unchecked; it follows that default until the user toggles it, `isOneHotChosen`,
  set only when it differs, as the platform fires `onChanged` on an equal value; hiding resets it), **Skip unique
  categories** (checked; shown while a checked feature has `hasUniqueCategories`;
  both leave out the semantic-type features of the constructor's last argument `semTypes`, which the view passes as
  its `semTypes` (`featureSemTypes(engines)`, computed once when it opens and passed to `checkSelection` too), so a
  molecule feature alone hides the group). `update(features)` runs on every Features change; a hidden input gets its
  default back (`CollapsibleGroup.showInput`), so it reappears as it first appeared, and the group is hidden while
  nothing in it is shown (no missing values and no text feature). `steps()` gives `oneHot` and `skipUniqueCategories`
  (Skip unique categories, checked while hidden, is sent only while it is shown); `restore(steps, missingValues)` sets
  Missing values with the impute settings (`restoreMissingValues`: `MissingValuesInputs.restore`, then the group's
  visibility again; silent, as above), then Skip unique categories, then One-hot encoding, setting only the step
  inputs whose value differs, so an unchanged input requests no check.
- **Output** (`ui/output-inputs.ts`, `OutputInputs`, Train view only) owns its `CollapsibleGroup`, between Method and
  Validation, shown while the target has two or more classes:
  **Predict probability** (unchecked; shown while the target is categorical with two or more `classesOf` classes;
  `setProbabilityReason(reason)` from the view's `probabilityReason(form)` (`<Method> gives no class probabilities`
  when the method gives none; under Auto the Find block's reason, `No checked method gives class
  probabilities`, see "Search"): with a reason it is unchecked, `enabled = false` and its tooltip is its caption in
  bold and the reason (`inputHtml`, no term), otherwise the term alone; while the form is locked `fillMethod` keeps that `enabled` for the unlock and disables
  it again; its own callback `onProbabilityChanged`), under it **Classification threshold**
  (`ui.input.float` 0..1, step 0.01, with a slider, `DEFAULT_THRESHOLD`, `format: '3 significant digits'`: the
  platform's `FloatInput` keeps the full value and only shows it formatted, `0.520` for 0.5201..., `0.0423`, but `0.9`
  and `0.5` as they are, since the formatter drops the digits a value does not have (kept by the user's decision); a
  typed value is parsed in full; its tooltip, the `classificationThreshold` term alone, is the input's own (`setTooltip`
  with HTML, set once in the constructor): the platform binds its caption and editor to the input's tooltip, and those
  bindings win over one on the root, which therefore never showed while hovering them; a
  validator and `thresholdProblem` refuse an empty value or one outside 0..1; its own callback `onThresholdChanged`),
  and under that **Best threshold by** (`thresholdMetric`, a `ui.input.choice` of the `BEST_THRESHOLD_METRICS` labels,
  `DEFAULT_THRESHOLD_METRIC` `f1`, labelled `F1 score`; its `tooltipText` is `termHtml('bestThresholdBy')`, each `option`'s `title` the metric's term (`describeOptions(input, metricOfLabel)`); `metric` maps the label back to the id with `metricOfLabel`) with the button **Set** (`setThresholdButton`, a `ui.button`, appended to the
  input's root after the select, not to its options, whose box would underline it and shrink its font; the root has
  `forge-threshold-metric`, whose rule drops the button's right margin and padding, so its letters end at the row's
  right edge). The order is `inputs`'. Both are shown
  while Predict probability is checked and the target has exactly two classes, and hide together. The show conditions
  count the classes `update` takes from a categorical target with `classesOf` (`metrics/metrics.ts`): Predict
  probability two or more, the threshold and its metric exactly two. The threshold's hand-edit state `isThresholdEdited`: a value change not made
  by `setThreshold` (which sets the value with the input's `notify` off, `TuneSettings.silently`) sets it and calls `onThresholdChanged`; `setThreshold(value,
  metric?)` sets the value (and the metric) without telling the view and clears it, or sets it without a metric.
  Hiding keeps the metric, the threshold and the hand edit (the user's decision): checked again, the view's re-cut
  optimizes an unedited threshold for the kept metric, and a hand edit stays. `update` resets them
  (`setThreshold(DEFAULT_THRESHOLD, DEFAULT_THRESHOLD_METRIC)`) when the target's `classesOf` classes change (another
  target column, or none). `steps()` carries `thresholdMetric` (the chosen metric) unless the threshold was edited
  by hand, and `predictProbability` as the checkbox's value (a locked form, disabled, keeps it; a hidden input or a
  method without probabilities has it unchecked). The view's `bestThreshold(metric)`
  callback gives the best value, undefined without one; `updateSet` (called on a metric change, by `setThreshold`,
  on a visibility change and from the view's `updateControls`) shows **Set** only while a best exists and the input
  differs from it (hidden, not disabled, by the user's decision; its tooltip, bound with `ui.tooltip.bind`, is `Set the
  threshold that maximizes <metric> on the validation rows.`), and the status `thresholdStatus` under the threshold
  (`OutputInputs.statusLine()`, an italic line: `forge-tune-status-text` in a
  `ui-input-root forge-tune-status` row) only while a best exists: `Best for <chosen metric>` while the value is its
  best, else `Customized` after a hand edit, else `Best for <optimizedFor>`, the metric
  `setThreshold` last set the best of. A click
  (ignored while the form is locked) calls `setThreshold(best, metric)` and `onThresholdChanged`, which re-cuts.
  `restoreThreshold(steps)` sets a shown threshold from a run's steps (with their metric, else as a hand edit).
  `update(classes)` runs with the task's classes (`classesOfTask`) on every Target or Task change (`applyTask`); a
  hidden Predict probability gets its default back. `steps()` gives
  `predictProbability`, `threshold` and `thresholdMetric`; `restore(steps)` sets a shown Predict probability, then
  `restoreThreshold`. The view merges both groups' `steps()` into the selection's `PreparationSteps`.
- **Validation** (`ui/validation-inputs.ts`, `ValidationInputs`, Train view only) owns its `CollapsibleGroup`
  (collapsed): **Scheme** (`K-fold, stratified` | `K-fold` | `Hold-out`; `update(task)` on every Target or Task change
  (`applyTask`) lists the stratified one only for a classification, turns it into `K-fold` for a regression; a switch to a
  regression remembers the classification's scheme (`classificationScheme`; the one the switch set follows from it),
  and the next classification target gets the remembered scheme back while the scheme is still the one the switch set,
  else keeps the user's pick made meanwhile; the rule reads no input event, so a late `onValueChanged` cannot change
  it), **Folds** (`ui.input.int` 2..20,
  shown for the K-fold schemes), **Hold-out fraction** (`ui.input.float` 0.05..0.5, shown for Hold-out; `holdOutFraction`, stored as
  `ValidationSettings.testFraction`), **Shuffle** and
  **Split seed** (`ui.input.int` 0..`MAX_SEED`, 42, `showPlusMinus: false`, enabled while Shuffle is checked, no icons
  after it: the user removed the dice and the copy icon). Every input carries its term (`termHtml` through
  `tooltipText`: `validationScheme`, `folds`, `holdOutFraction`, `shuffle`, `splitSeed`); each Scheme option's
  `title` is its scheme's `termText` (`describeSchemes`).
  `settings()` is the `ValidationSettings` (`training/k-fold.ts`; Hold-out is stratified, which a regression ignores),
  `seedValue` the split seed, `usedInputs` the inputs `problem()` checks (Folds or Hold-out fraction, the seed while
  shuffled), `restore(validation, seed)` sets them as a user would (a **Training runs** row). A Table change builds a new form
  whose `ValidationInputs` takes the old one's values (`createForm(table, previous)`).
- **Task** (`ui/task-input.ts`, `TaskInput`, `form.task`, in **Data** under Target): the radio **Task**
  (`Classification` | `Regression`, `forge-inline-radio`), shown only while `targetTasksOf(target).isChoosable` (an
  integer target with 2 to `MAX_INTEGER_CLASSES` (20) values, not ID-like, not a measure name; see "Training pipeline"), hidden, never disabled, for any
  other target. `update(target)` on every Target change sets it silently (`TuneSettings.silently`) to the target's
  default (two values: Classification, otherwise Regression), so a Target change resets the task; `task` is the chosen
  task, or the target's only one while hidden; `restore(task)` sets a run's task silently (`setRunInputs`, after the
  target); each update sets the visibility; the caption's tooltip is the `task` term alone; each option's tooltip is its term (`classification`, `regression`, through
  `LimitInputs.bindOptionTooltips`). A Target or Task change calls `applyTask()`: Output follows the task's classes
  (`classesOfTask(target, task)`) and Validation the task (`TrainView.updateTask`, also used by `createForm`), then
  `applyRules`. The task is part of `selection()`, `formKey`, the
  run's inputs (`SessionRun.task`, `inputsKey`), `searchInputs`, `searchDataKey` and `TuneContext`.
- **Settings the method ignores** (`meta.mlenabled`, see "Engine contract"). `applyRules(form)` runs at the end of
  `fillMethod`, on every hyperparameter change and on every Target or Task change (`applyTask`): it
  evaluates `isEnabled(enabledRules(engine), name, values, task)` per hyperparameter, with the task the method trains
  (`form.task.task`, unknown without a target), sets `input.enabled` (never
  hides) and passes the ignored names to `form.tune.setInactive` (read back by `isActive`; in Auto-tune with the tuned
  settings free and the target's task, see "Search"). `problem()` and `revalidate()` skip the inactive inputs
  (`activeHyperparameters()`), so a disabled invalid value blocks nothing; `selection()` still sends every value. A
  malformed `mlenabled` logs one warning per method (`loggedFailures`) and enables everything.
- UI entry points and handlers are the only error boundaries (`ui/report-error.ts`): `ForgeError` becomes a warning,
  anything else an error balloon plus `_package.logger.error`. API functions do not catch: the error reaches the
  caller.
- Logic folders (`engines/`, `preparation/`, `training/`, `metrics/`, `storage/`, `apply/`, `catalog/`) work without
  the DOM, throw instead of catching, and never import `ui/`. The same logic serves the UI, API functions and tests. The
  catches in them are `applyAndRecord` and `runTrainModel`, which record a failed or cancelled application or training
  and rethrow, `saveTrainedModel`, which deletes the copy of a failed save and rethrows, `runEvaluateModel`, which
  turns an error after a cancel into `Evaluation was cancelled.`, and `TrainingQueue`, whose answer is the outcome
  with the error in it. `catalog/` (see
  "Catalog logic") builds on `apply/`, `storage/`, `metrics/` and `training/`.

## Training pipeline

`training/train-model.ts`. A `TrainingSelection` is what the user chose: the engine, the checked feature columns
themselves (a list, no frame), the target column, the hyperparameters, the split seed (`seed`), the validation
(`validation`, a `ValidationSettings` of `training/k-fold.ts`: `scheme` `kfold` | `holdout`, `folds`, `testFraction`,
`stratified`, `shuffle`; the view's **Validation** group, `DEFAULT_VALIDATION` for the API), the
missing-value handling and the preparation steps (`steps`, a `PreparationSteps`, see "Preparation"; the Train view
merges `PreparationInputs.steps()` and `OutputInputs.steps()`) and the `task` (undefined: `selectedTask` gives the
target's default). `prepareTraining(selection)`
handles the missing values (see "Missing values"), then applies the steps (`prepareFeatures`) to the features and the
task's target, and returns the
`TrainingRequest`: `features` and `target`, the selection's columns with the missing values handled (the user's own
columns where nothing changed; the model's feature list, target schema and data summary describe them), `keptRows`
(the selection's rows they hold, a `BitSet` over the table, or `null` when no row was skipped), and
`prepared` (`PreparedFeatures`), what the method is trained on, with the `options` that record the whole preparation
(`options.missingValues.skippedRows` is the one record of the skipped rows). No frame is built: the engine calls
build their own. After preparation fewer than `minimumRows(validation)` rows (`2 * folds`, or two held out rows:
`ceil(2 / testFraction)`) is a `ForgeError` ("After skipping rows with missing values, N rows remain; training needs
at least 10.").

**Task.** `training/target-task.ts`: `targetTasksOf(target)` gives the tasks a target allows. A text or yes/no target
is classified, a decimal one (float, qnum) a regression. An integer target with `n` distinct non-empty values over `m`
non-empty rows may be either (`isChoosable`) when `2 <= n <= MAX_INTEGER_CLASSES` (20) and `n <= UNIQUE_SHARE·m` (0.8,
not ID-like); its default is classification for two values, otherwise regression. Any other integer target is a
regression, with the `reason` it cannot be classified (in this order: one value, every value different, more than
20 values, almost every value different, named like a measurement (from three values)), which only the API's
refusal of `classification` reads. `distinctValues` counts a text target's classes, else `stats.uniqueCount`;
`uniqueShare` (distinct non-empty values over non-empty rows) is also the Insights rule for features.
`classesOfTask(target, task)` is the class list without building a column (the sorted values of a classified integer
target as text, a categorical target's classes, else none). `taskTargetOf(target,
task)` is the column a model of the task learns: for a classified integer target its class column (`classColumnOf`,
`preparation/class-column.ts`: a text column of the same name built with `DG.Column.fromIndexes`, one category per
value ascending by number, `''` last for the empty cells, tagged `.forge-class-column`, which clones keep), else the
target itself. The invariant: the method gets `TrainingRequest.prepared`, whose target is the task's target;
`request.target` keeps the user's column (the model's target schema keeps its name and type, the categories are the
class column's); `checkSelection`, the stratified split, the positive class, `actual`, the target proxy, the search,
the found models and the results read `prepared.target`. The positive class of two classes is `twoClasses(col)[0]`
(`preparation/class-column.ts`): the first category, or for a class column the larger value (`1` of 0/1);
`positiveClassOf(actual)` there is the default positive class the metrics, the report and Insights use.

**Measurement names.** `training/measure-column.ts`: `measureOf(column)` reads only the name: chunks of letters and
digits (and `%`, `$`, `€`, `£`), their letter pieces, the pieces split at case borders, plus a word glued to a unit
(`HEIGHTCM`); any blocker among them (`group`, `class`, `level`, `code`, `id`, 39 in all) cancels the match; else the
first word or unit in any case, code as written (`HR`, `MAP`, `pM`, 12) or phrase of two adjacent pieces (`heart
rate`, 9) is the entry; 261 English entries; a dose is not a blocker (`Dose (mg)` matches through `mg`, `EXDOSE`
matches nothing).

**Missing values in the view.** **Missing values** (see Components) is the first input of **Preparation** and follows
the checked features; `fillMethod`, which every method change goes through, hides it for a method that handles
missing values (`PreparationInputs.setKeepsMissingValues`), and every training of it records `keep`, with or without
gaps, unless a search's winner, a found model's row or a **Training runs** row set `Skip rows` / `Impute` (see "Search"); the next
method change hides it again. After a training with skipped rows,
**Performance** lists `Rows: N used, M skipped (missing values)` first in the bullet list under the metrics grid;
after a training under `keep` whose features had gaps, `Missing values: kept (the method handles them)` comes before
it (`keepsMissingValues` of the summary: the recorded mode and `featuresHadGaps` of the training's fingerprint, the
feature columns' `missingCount`; a saved model's Performance pane, `storedSummary`, reads the same from
`options.missingValues` and `dataset_fingerprint`). The Training runs cell says `keep missing values` likewise only when the
features had gaps (`SessionRun.featureGaps`, from `missingColumnsOf` of the selection: a run that failed before
its data was prepared has no fingerprint).

**Defaults in the view.** Target: the table's last column. Features (`defaultFeatures`): every column the methods
read as numbers (`isReadableNumber`: numerical, not dates, not bigint) except the target and integer columns without
missing values whose values are all different
(row numbers and ids, such as the `col 1` row-number column of `iris.csv`, which is sorted by species). Float columns
are never excluded. Hyperparameters: `defaultHyperparameters(engine)`, read from the `train` inputs' initial values.
Changing the target leaves the features as they are.

**Problems.** `checkSelection` (below) returns the messages per input (`target`, `features`, `missingValues`,
`method`). "Numerical" means `numerical_no_datetime`: dates are not numbers for Forge. Rules 1-7 and 9 are cheap
checks on the column list (rule 7 on the columns `prepareFeatures` gives: the selection's preparation steps applied,
as a method would get them); rule 8 calls the engines on those prepared columns, and runs only when
1-7 pass (`hasDataProblems` is false):

| # | Condition | Input |
|---|---|---|
| 1 | no feature | Features |
| 1b | Skip unique categories leaves no prepared feature: `Skip unique categories leaves no feature. Check more features.` | Features |
| 2 | the target is also a feature | Features |
| 3 | fewer rows with a target value than `minimumRows(validation)` (`2 * folds`, 10 by default; `ceil(2 / testFraction)` for a hold out) | Target |
| 4 | a bigint target (`'<t>' holds very large whole numbers, which no method can read. Convert the column to a decimal type or choose another target.`, `bigIntProblem` in `training/default-features.ts`) | Target |
| 5 | a classification target with fewer than two values | Target |
| 5b | a text or boolean target whose values are almost all different (`targetProblem` in `training/target-task.ts`: distinct non-empty values above `UNIQUE_SHARE` 0.8 of the non-empty rows, a semantic type included): `Almost every value of '<t>' is different, so a model cannot learn to predict it. Choose another target.` | Target |
| 5c | a text target with more than `MAX_CLASSES` (100) classes: `'<t>' has <n> different values: too many to be classes (at most 100). Choose another target.` | Target |
| 5d | the selection's task does not fit the target (only through the API's `options.task`; the view offers only the tasks that fit): `The task '<task>' does not fit '<t>'. '<t>' holds text or yes/no values, so it can only be classified.`, `... '<t>' holds decimal numbers, so it can only be a regression.`, or for an integer target `The task 'classification' does not fit '<t>'. <reason>` (the reason of `targetTasksOf`) | Target |
| 6 | the target is neither numerical, text nor boolean (dates included): `'<t>' (type <type>) cannot be a target. Choose a numerical, text or boolean column.` | Target |
| 7 | a prepared feature is text or yes/no, which happens only while One-hot encoding is off: `Features must be numerical. Check One-hot encoding in Preparation, or uncheck: SEX, RACE.`; any other prepared feature that is not numerical (dates included): `Features must be numerical. Uncheck: <names>.` Semantic-type features (`isSemTypeFeature`, see "Preparation") are left out | Features |
| 7b | a bigint feature, one message per column: `'<f>' holds very large whole numbers, which no method can read. Convert the column to a decimal type or uncheck it.` | Features |
| 7c | the selection's method does not take every semantic-type feature present (`takesSemTypes`): `XGBoost cannot learn from Molecule features. Uncheck: smiles.` (the distinct semantic types as the columns have them, the names); only the methods that take them all are asked | Method |
| 8 | the engine's `isApplicable` says no: `<Method> cannot learn from this selection. It needs numerical features and a numerical, text or boolean target.` | Method |
| 9 | Impute chosen but not available, a yes/no feature with gaps, a semantic-type feature with gaps (`isSemTypeFeature`: "Impute cannot fill the Molecule column 'smiles'. Choose Skip rows."), or fewer than two features to impute from | Missing values |

Rows with a missing target are skipped by `prepareTraining`, never refused.

**Choosing the method.** `checkSelection(selection, engines, options?)` is the check for a view that offers the methods
of `engines` (the view passes its own list, to keep its `Engine` objects). It runs rules 1-7 and 9; while a target or
features rule fails it asks no method and returns no engines (`failedCheck(problems)`, the shape of every check that
lists no method). It prepares and runs rule 7 with `CheckOptions.semTypes`, by default `featureSemTypes` of the
complete methods (the union of their `meta.mlsemtypes`; the view passes the union of all its methods, silent ones
included, as its **Preparation** does), so a non-numerical feature of a declared semantic type passes as it is; the prepared features of
such a type are the check's `semTypeFeatures` (`ColumnSchema`s, empty from `failedCheck`). Otherwise it asks every
complete method that takes every one of them (`takesSemTypes`; all of them without such a feature) at once
(`applicableEngines`, see "Choosing a method" under the engine contract) about the prepared
columns and target (the selection's target: Predict probability lists the same classifiers), each check at most
`CheckOptions.timeoutMs` (`CHECK_TIMEOUT_MS`, 30 s, by default). With `waitsForServer: false` (the view; the API keeps
the default `true`) the methods whose check runs on the server (`isServerCheck`) are not asked but returned in
`pending`. Rule 7c comes first: a selection's method that does not take the `semTypeFeatures` gets its sentence as the
`method` problem (not a Features one, so the view switches to a method that takes them). Rule 8 becomes: no problem
while the selection's method is listed or pending; its own
`The method '<name>' did not answer in 30 s.` when its check timed out (`NoAnswerError`); else the rule 8 text, or,
when nothing is listed or pending, `No method can learn from this selection. Check the features and the target.`
`withLateEngines(check, late, engine, discovery)` merges the late answers of the pending methods into a check: the
methods in discovery order, nothing pending, the failures appended, rules 7c and 8 recomputed for `engine` (7c from the
check's `semTypeFeatures`), `best` kept (the first listed when there was none). The result (`SelectionCheck`) also has
`best` (`selectBestEngine` over the listed methods, the prepared columns (one-hot copies count as numerical features)
and the selection's target; the molecule rule reads the selection's features, as preparation drops or one-hot encodes
a molecule column while no installed method declares `Molecule`), `failed` (the methods whose check threw, for the caller to log),
`isInteractive`: the selection's method is listed and `trainsOnChange` (a classification target has at most
`MAX_LIVE_CLASSES` (50) classes, `hasTooManyLiveClasses`, and `retrainsLive`: its `isLiveUpdate` is on and its
`isInteractive` says yes on the prepared columns; Find's quick candidates read `retrainsLive` alone, so the cap never
empties Find), `prepared`, those columns and target (none from
`failedCheck`), and `insights`, the data insights of the prepared columns and the selection's target (see "Insights";
empty from `failedCheck`), and `pending` (empty everywhere but the view's check). A method's `isInteractive` that
throws or does not answer in time makes the whole check throw.

The view adds a validator to **Target**, **Features**, **Method** (the `method` messages) and **Missing values** that
returns the view's current problems for that input. Every change of Table, Target, Features, a **Preparation** input
but Predict probability (see "The threshold in the view") and the threshold, Method or a hyperparameter (`requestCheck`) numbers a new check, clears the problems, drops
`lastTraining`, supersedes the running training (`TrainingQueue.supersede()`), disables **Train** (a tooltip
already shown on it then reads "Checking the selection...") and schedules the check `CHECK_DELAY_MS` (200 ms, the
built-in tool's delay) after the last change; one timer serves the check and the live training. A check that finishes
after a newer change is discarded. The check (`revalidate`) calls `checkSelection` with the view's own list of
complete methods but the silent ones, `waitsForServer: false` and the view's `checkTimeoutMs`, and logs a method whose
check threw once per view (`noteFailures`, `_package.logger.error`); a method whose check did not answer
(`NoAnswerError`, also from the method in force's `retrainsLive` through `failCheck`) goes to `silentMethods` and is
not asked again in this view (a new view asks again). Right after
the browser check `revalidate` asks the `pending` methods (`applicableEngines`, the prepared columns are held by that
request until it settles, at most the timeout) and shows the browser check at once (`applyCheck`); after the check
is shown, before a live training starts, `applyCheck` starts `joinLate`, which waits for the answer and merges it (`withLateEngines`) under the
same `checkNumber` (a newer check, or closing the view, discards it). When the method in force was listed before,
only **Method**'s items and Find's Candidates with the Predict probability reason (under Auto) change: nothing
retrains, no balloon. When it
was pending (a chosen server method) or nothing was listed, the merged check is applied as a fresh one (`applyCheck`):
listed, it is asked `trainsOnChange` and trains or shows **Train**; refused or silent, the balloon of `mismatchText`
and the suggested method. While the method in force is pending, `waitingFor()` gives
`Waiting for <Method> to check the data...`, the view's problem (Train and Tune disabled with it, the results' hint);
**Method** keeps showing that method, not red. The pending and silent methods are not named in the UI. Then
**Method** (`methodOf`): while a target or features rule fails, or no method is listed, the method stays; otherwise the user's
choice (`userChoice`, set when the user picks a method) while it is listed, else the suggested one (`best`), with the
balloon of `mismatchText` (`<Method> cannot learn from this selection; <suggested> is chosen for now.`, or with the
method's check error after a colon; for a method that does not take the check's `semTypeFeatures`, the rule 7c
sentence of `semTypeProblem`: `XGBoost cannot learn from Molecule features. Uncheck: smiles. <suggested> is chosen for
now.`) when it replaces the user's choice, which
is then forgotten; for a changed method, which is listed, only `trainsOnChange` is asked again, on the check's
`prepared` columns; the method in force while it is pending stays. **Method** then lists the methods by name, and the
method in force while it is pending (empty with the
`No method can learn ...` problem); a failing target or features rule leaves the list as it is. Hyperparameter inputs
are rebuilt on a Method change from the defaults overlaid with `hyperparameterValues`, the values per method name
kept for the view's session (filled on every hyperparameter change; a Table change keeps them). After the check the
inputs, the hyperparameters' own range validators included, are validated again (red input, messages in its tooltip).
An invalid **Neighbors** or hyperparameter (`<caption>: <message>`, e.g. `Iterations: Value must be less than 100`) is
a problem like the check's own: nothing trains, live or on **Train**, and nothing is recorded. **Train** is shown only
for a method known not to be interactive on this table (`interactivity`, kept per method from the last check that
could ask, that is one without a data problem, and not under Auto, whose Find candidates keep their own
`retrainsLive`; cleared on a Table change; an unknown method hides it), never for an
interactive one, a problem or not. For a shown **Train**, the tooltip is `Train the model on the current selection.`
while enabled, and it stays
disabled with the first problem as its tooltip, while a training runs ("Training is in progress.") and after a
completed or failed training of the selection until an input changes ("The model is trained on this selection. Change
an input to train again."). A `ButtonGate` (`ui/button-gate.ts`, shared with the Save and Apply dialogs' OK) builds
one tooltip overlay per disabled period (`ui.setDisabled` adds an overlay and a timer per call, both living until
the button is enabled or leaves the document) whose content is a reusable element holding the reason: a new reason
only changes its text (a function would show as its source), and a new overlay is built only when the last one is
gone. The gate marks its overlay `forge-gate-overlay` (`z-index: 1`): the platform's overlay has none, so the sticky
action row (`z-index: 1`) lay over it and a disabled Train, Tune or Find showed no tooltip on hover. The disabled reason is also bound as the button's own tooltip (the last binding wins), so on enabling the gate
writes the enabled tooltip into that element instead of binding another listener (Train and Tune), and the last
disabled reason does not stay on it; a gate without an enabled tooltip (the dialogs' OK) binds none on enabling, since
an emptied element would still show as an empty box. `update(reason)` takes a reason computed by the caller (the view computes `problem()` once
for both gates); `release()` enables a hidden button and forgets the reason, so no overlay timer polls for it. A check that fails shows **Train** disabled with
the error as its tooltip and shows each distinct error once. Platform validators do not run on empty values, so an empty
Features shows the platform's "Can't be empty". A rejected selection writes nothing.

**Live training.** A check without problems starts a training at once when `isInteractive` is true (`startTraining`
live); otherwise the results show only the hint `<Method> takes a while on <N> rows, so it does not retrain on every
change. Click Train.` (N, the target's length), or for a target with more than `MAX_LIVE_CLASSES` classes `'<t>' has
<n> classes, so the model does not retrain on every change. Click Train.`, under the heading (`<Method>` `Not
trained`), with no **Performance** title. **Train** (`train()`) starts one when the selection has no problem and nothing
trains. Every training runs through the view's `TrainingQueue` with a task-bar indicator `Training <Method> model`,
created when the training starts (a request superseded while waiting shows none; cancellable: the indicator's cancel
stops it at its next check; a superseded training's indicator closes at once, before its training stops); a loader without text
stands next to the **Performance** header over the previous results (live), else under the heading in place of the
hint (**Train**) or before it (a live training with no previous result). The
queued function prepares the data, builds the run record from the request and trains. Before the first check and after
a failed training, the hint reads `Choose the target and the features; the model trains as you change them.` (also
shown before a live training starts while a hint is shown); when the check finds a problem it reads the form's first
problem (`problem()`: `Waiting for <Method> to check the data...` while a chosen server method checks, else the first
target, features, missing-values or method message, the text the disabled **Train** / **Tune** / **Find** tooltip
shows); after a cancel, the idle hint (`idleText`: Click Find under Auto, Click Tune in Auto-tune, Click Train for a method
that does not retrain live, else `Choose the target ...`); there is no **Performance** title in either case. When the
only problems are invalid settings (missing-values settings, the validation inputs **Folds**, **Hold-out fraction** or
**Split seed**, hyperparameters (none under Auto) or the **Classification threshold**), the hint reads
`Fix the settings.`. `isTraining` is true from the start of a training until its run is recorded; **Save**
waits for it. A result
that arrives after a newer change is recorded but not shown. A change of Target, Task or Validation (scheme, folds, hold-out
fraction, stratification, shuffle, the seed while shuffled: `formKey`, the key `ModelCards.keyOf` reads) clears the
shown results at once (`requestCheck` compares it with `shownKey`, the key of the shown results, and shows the hint
`Choose the target ...`); any other change keeps them until the new ones arrive.

**Task.** A decimal target is regression; text and boolean targets are classification; an integer target with few
values is either, by the selection's task (see "Training pipeline", Task). The task and the target's categories follow
the prepared target (`trainingSetupOf`), the target's name and type the selection's (Predict probability changes no
target since 0.1.20).

**Validation.** `validationSplit(request)` gives every row's fold by the request's `validation` and split `seed`
(`splitRows` in `training/k-fold.ts`), stratified by the selection's target when `validation.stratified` and that
target is a classification (a regression never is).
`kFold(rowCount, folds, seed, stratify?, shuffle = true)` shuffles the rows with a mulberry32 generator
(Fisher-Yates) and deals them round-robin into the folds, so fold sizes differ by at most one and every row is
validated exactly once. With `stratify` the shuffled rows
are grouped by class and each class is dealt in turn with one running counter, so every fold holds each class's share
(a class's counts differ by at most one across the folds). Without `shuffle` the rows keep their order and the seed is
unused: contiguous folds (`floor(j * folds / n)`), or each class dealt round-robin in row order. `holdOutFold(rowCount,
testFraction, seed, stratify?, shuffle)` marks `heldOutCount` rows (`round(testFraction * n)`, at least one, one row
left) 0 and the others -1: the last ones of the (shuffled) order, with `stratify` each class's share by `groupQuotas`
(the largest remainders round up; shared with the search's own hold out) from its own rows. For each predicted fold
(`validationFolds`: k, or the one hold out) the engine trains on the other rows and
predicts the fold's rows (`foldPrediction`); the predictions form one out-of-fold column (`outOfFoldColumn`; a row of
fold -1 is null there, and `FLOAT_NULL` in `outOfFoldProbabilities`), and the **Validation** metrics are computed once,
on the held out rows' clones for a hold out (so the EDA report never sees a null). `outOfFold` keeps that column and
the out-of-fold probabilities with their nulls; `recutResult` measures them with `metricsOf`, which skips rows
without a prediction, and the threshold optimization reads only the rows with a probability. The **Train** metrics come from the final model, trained on all rows
and applied to them. A class with fewer rows than folds still misses some folds. The split seed is the view's **Split
seed** (42 by default, the API's `options.seed` too); the seed and `splitting` (`trainingSetupOf`: `{scheme: 'kfold',
folds, isStratified, isShuffled}` or `{scheme: 'holdout', trainFraction: 1 - testFraction, isStratified, isShuffled}`;
the schema's column description since 0.1.18) are saved; `splittingOf` reads a stored one. A request with `holdOut`
(a search's, see "Search") also applies the final model to the held out rows: `metrics.test` (`measure`, without
per-class values or curves).

**Progress and cancel.** `trainModel(request, progress?)` (a `LoopProgress`, the cancel flag and `update` of a
progress indicator, in `engines/engine-calls.ts`) reports "Fold i of k" (a hold out: "Hold out") after each fit,
"Final model" before the final fit and "Measuring" (100%) after the final model's prediction, and throws
`ForgeError('Training was cancelled.')` when the progress indicator was cancelled: before every fit, after the final
model's prediction, after the reports (train, validation and test) and after the quality facts. Before that check it
gives the event loop a turn (`yieldToEventLoop` in `engines/engine-calls.ts`): an engine call that finishes without
I/O resumes as a microtask, so without the turn a click on the progress's cancel (and the progress repaint) would wait
for the whole training. The turn is a `MessageChannel` message, which a background tab does not throttle the way it
throttles timers (to about one a second). A running fit cannot be interrupted.

**Training queue.** `TrainingQueue` (`training/training-queue.ts`) runs one training at a time for a view that
retrains as the user changes the form. `run(train, indicator?)` waits until the trainings before it
have settled, then, unless superseded meanwhile, creates the indicator (`indicator` is a factory of a
`QueueIndicator`, a `LoopProgress` with `close()`, so a request that never starts has none) and calls `train` with a
`LoopProgress` whose `canceled` is true once the request is superseded or the indicator is cancelled, and whose
`update` goes to the indicator until the request is superseded. The queue closes the indicator at the moment the
request is superseded, so a superseded progress never waits for its fit to end; otherwise the caller closes it (the
view's `startTraining`, `retrainFound` and `startSearch` leave a superseded one alone; a Find or Tune of a closed view
stops at its next trial check). A newer `run` supersedes the running training,
which stops before its next fit (`trainModel`'s check), and every waiting one, which never starts; `supersede()` does
the same without a newer request (the view's change that may not lead to a training). It resolves, never rejects,
with a `QueuedTraining`, a union on `outcome`: `completed` with `result`; `superseded` whatever the training did;
`cancelled` (the indicator was cancelled) or `failed`, each with `error`. A superseded training is not recorded; the
other outcomes are the run statuses below.

**Run records.** `TrainView` writes the `training_run` row (`source: ui`) right after the queue settles: `completed`
with the metrics, `cancelled` (the yellow `Training was cancelled.`), `failed` with the error message; a `superseded`
training writes nothing, and neither does a failure before the data was prepared (too few rows left). `model_id` is set by
`linkTrainingRun` when the model is saved; deleting the model keeps the run (`setnull`).

**Training runs.** Each settled training that is not superseded also becomes a `SessionRun` (`ui/runs-panel.ts`) put first in
`TrainView.runs`: its number in the view, the status, the method (the `Engine`), the target and feature names, the hyperparameters, the missing-values settings, the preparation steps, the
record's row count (0 when nothing was recorded), the validation settings and the split seed, the settings status
(`settingsStatus`: `form.tune.status` read when `startTraining` starts, so a search's winner is `Auto-tuned`), and the
metrics or the error. A training of a table the view has left adds nothing
(`createForm` replaces the list, the training compares it). `RunsPanel` holds them as data for the context pane
**Training runs** (see "Train view context panes"): `update` builds a new `frame` over a copy of the list (null for an
empty list; `detach()` empties it) with the header and cell tooltips, and `grid()` builds a new `pickableGrid` over that
frame for every render of the pane, with the current-row indicator on and `allowChangeCurrentObject` false (a header
click keeps the panes current), its click subscription on the grid (`grid.sub`), so it dies with the grid; the
current row lives in the frame, so every grid shows it. The columns: **#**, **Method**, **Target**,
**Features** (the count), **Preparation** (`impute (<n> neighbors, <distance>)`, `one-hot`, `skip unique
categories`, `probability (threshold <t>, best <metric>)` for two classes (`SessionRun.twoClasses`, from
`twoClasses(target)` in `runInputsOf`) of a completed run whose steps carry `thresholdMetric`, `probability (threshold
<t>)` without it, `probability` for more, joined by commas), **Rows**, **Status**, **Split seed** (null when the run
was not shuffled), then `<metric>
(validation)` for every metric of `METRIC_IDS` any run's validation has, with header tooltips (term blocks,
`termTooltip(id)`, Split seed `termTooltip('splitSeed')`, no value lines;
`RunsPanel.headers(metricIds)` gives functions that build the element on each hover, so no element is shared) and cell tooltips (the hyperparameters without the method's `probabilityInput`, the feature
names, the error or `Stopped from the task
bar.`, for a metric `Train <0.000>`, the value the cell does not show, `tinyValueText` for a non-zero value shown as
`0.000`, `-` for a missing value). The newest row is current; a click on a
row (`grid.onCellClick` on a table cell, the current row too) calls `restoreRun`, while code that moves the current
row restores nothing (the read-only grid moves nothing with the arrow keys): a run whose target or a feature the
table no longer has warns `The table no longer has the columns of this run: <names>.` and sets nothing; a run whose
inputs equal the form's (`isSameInputs` of `ui/runs-panel.ts` over `runInputsOf` of the current selection: method, target, features,
hyperparameters, missing values, preparation steps but Predict probability, the threshold and its metric, the
validation and the split seed, the same values a run keeps)
while the view shows the completed result of the same model (`lastTraining`, which any change but those drops, whose
`run` is `isSameModel` with the clicked one: the same inputs and the same search hold out, so a search's winner and a
training of its inputs on all rows are two models) on the data it was trained on (no user column's `version` changed
since its `sourceVersions`) trains
nothing: it sets the run's Predict probability when it differs and its threshold with `restoreThreshold` (with the
run's metric, else as a hand edit), then re-cuts the shown result. Otherwise `setRunInputs` sets the form with
`isRestoring` on, so no input requests a check (`requestCheck` returns at once; a platform input fires on an equal
value too): it stores the run's hyperparameters for its
method, makes that method the user's choice and the current method (its inputs rebuilt with those values), sets
**Target** and **Features**, then `PreparationInputs.restore`
(Missing values with the impute settings, then Skip unique categories, One-hot encoding), then `OutputInputs.restore`
(Predict probability and the threshold with its metric), each only while shown (a hidden input keeps its default),
then `ValidationInputs.restore` (the run's
validation and split seed). A run whose model is kept (`TrainView.keptModels.get(run)`, see "Kept models") on the data it
was trained on (`isSourceEdited` false: no user column's `version` changed since its `sourceVersions`; a value edit,
added or removed rows bump it, so do a few non-value changes such as a text column's sort order, which only train
again) is shown at once: that training becomes
`lastTraining` (`isTrained`), `requestCheck(true)` runs one check that keeps it, `modelCards.setCurrent(run)` and
`runsPanel.setCurrent(run)` (the frame's current row, restoring nothing) make it the current model and Training runs
row, and
`recut()` shows it with the run's Predict probability and threshold; nothing trains, no run row or `training_run` row is
written, and **Save** writes that training (one training, at most one model, as before). A shown or kept model of data
changed since is not shown: the run's kept entry is released, `Retraining: the table changed since this model was
trained.` shows (once, `oneTimeKey`), and the run trains again as below. Any other
run requests a check and waits in `pendingRestore` (any later change clears it): `applyCheck` without a problem calls
`trainRestored(run)` instead of a live training or the not-interactive hint, which trains it at once under the form
lock, as **Train** does, live method or not: a search's winner through `reproducedSearch(run)` (see "Find best model in
the view"), any other with `startTraining(false)`; the new training is a new first row. A check of a selection whose
`lastTraining` is set (after a kept restore) trains nothing outside Auto either. While the form is locked (`locked`: a
**Train** training or a search, see "Search") `restoreRun` sets nothing. A found model's run (its Compared models row,
Best model search) whose kept model went trains through `retrainFound` instead (see "Found models and Best model
search").

**Compared models.** `ModelCards` (`ui/model-cards.ts`, `TrainView.modelCards`) owns the `CollapsibleGroup` **Compared
models** (`group`, collapsed at first, hidden while no row of the form's data is listed, so also again once the last
row is removed) at the end of the `ui.form`, after the action row (`formRoot.append(...groups, actionRow,
modelCards.group.root)`; its grid is a `ModelGrid`, `ui/model-grid.ts`): **Rank by** (`rankBy`, a `ui.input.choice`, tooltip
`termHtml('rankBy')`) and right under it, with no gap, the grid of the models added to the comparison (`grid`, in a `forge-cards-grid`
host): the found models of each completed Find (`rowEntries` with `isFound` and `searchKey`), shown while the form is
on the data it searched (see "Found models and Best model search"), and the rows added with "+" (the other `rowEntries`). The first model added (`pin`, from the ribbon's "+": no training or Tune adds
itself) expands the group once per Train view (`isAdded`); after that the group keeps whatever the user sets, except
that each completed Find expands it (`showFound`).
The grid takes the form's width (`ui.css` caps a `.ui-form` at 700 px), so its right edge is the inputs' and the
Settings reset's / ⚙'s in any pane width. The sticky action row is held at the pane's bottom edge only while its
place is below it, then scrolls away above the group. There is no card of the current model (the user's decision of
2026-12-07): the current model is `current` (`setCurrent`), shown by the heading above the results.

**The ribbon and the heading.** `setRibbonPanels([[saveButton, modelCards.addButton]])`: **Save**, then the "+"
(`addButton`, `ui.icons.add`, `forge-ribbon-add`). The "+" adds
the current model to the grid (`addCurrent` -> `pin`); a `ButtonGate` (`addBlocker`) keeps it disabled with the reason
as its tooltip: `Train a model first.` while there is no current model of the form's data (`shownCurrent`: the current
model's key is the form's), while the form's result is not the shown model (`canAdd`, the second argument of
`update(key, canAdd)`: the view passes Save's rule, `lastTraining` set and no training running) or while the heading
shows no model, `The model is already in the comparison.` while a row added with "+" has its model (`isSameModel`),
else its tooltip is `Add the model to the comparison`, or, while the current model is a found row (`isFound`),
`Keep the model in the comparison: the next best model search will not replace it` (the `ButtonGate`'s enabled
tooltip is a function read on hover). The heading (`heading`, a `ui.divH` `forge-model-heading`:
`align-items: baseline`, so the name and the verdict's word share a baseline, the status 20 px after the name
(`margin-left`; the heading has no flex gap); `padding: 0 0 7px 8px`,
so the name's text starts at the viewer titles' (their header's 8 px padding), the hint's and the insights'; a 1 px `--grey-2`
`border-bottom`, the separator, as wide as the results' rows; `margin: -2px 0 -10px`, so the name's text top is 12 px
under the panel's top, the baseline about 10 px above the line, and the line 10 px above the text of the first
title or of the hint (the margins of the rows and of the hint host take the bottom margin back); sticky while the
results scroll, in one model's results and in a comparison alike (`.forge-train-results > .forge-model-heading`:
`position: sticky`, `top: -2px`, its resting place in the panel's content box; `z-index: 10`; the `--white` background
and a `--white` shadow 10 px up over the panel's top padding; a sticky box stays in flow, so the comparison's fit, which
measures the rows host against the area plus `scrollTop`, is unaffected); the `h2` without its platform margins, 18 px (the
15 px regular viewer titles below), weight 500, `line-height: 18px`, `--text-color`; the verdict `forge-card-status` at 15 px with
`align-items: baseline`, its mark scaled with it) is the first child of the view's results panel
(`ui.panel([modelCards.heading, resultsPane.root])`), outside the results' `splitV`, so the rows keep their px heights
and the panel scrolls; it holds the current model's name (its row's in Compared models, else the method's) as the
platform's `ui.h2` (tooltip `headingTooltip(run, name)`, two lines: the name bold (`forge-tooltip-title`), then `headKind(run)` or `This method has no settings.` in the
tooltip's own text colour and weight, like the verdict tooltip's second line; no Best, no settings table) and, on the
same line, the verdict `statusOf(quality)` (the status below, with `data-forge-quality`, hidden without a
quality; tooltip `statusTooltip(run, true, quality)`, the short one: the state line and `qualityText` only, no table,
notes or estimated-counts note; the user's decision of 2026-12-08: the grid's cells keep the full tooltips). `quality`
is the shown result's (`setShownQuality(run, quality)`, from `TrainView.showResults`: the quality the Insights items
use, which a re-cut by Predict probability or the threshold changes), else `qualityOfRun(run)` until the first show;
`setCurrent` forgets it. `qualityOf(run)` gives it, and the context pane's quality under its title reads it too
(`TrainPanesSource.quality`), so the heading, the pane and Insights agree after a re-cut; the grid's Quality cell keeps
the run's recorded quality (it sits next to Score, the record's). With two
shown rows
checked or more, a breadcrumb comes first (`comparisonCrumb`, `forge-heading-crumb`: the `h2` `Comparing <N> models`, the comparison
heading's size, `forge-compare-link` (`--blue-1`, pointer, underlined on hover), which calls `hooks.compare()`, and the
platform breadcrumbs' `chevron-right`, `forge-heading-separator`; the chevron 10 px bold `--grey-3`, 12 px apart and
from the name). While the
results
show a hint instead of a model (`setNotTrained(name, status)`, from the view's `showHint` through `showNotTrained`,
refreshed by `updateControls`; `showResults` sets null) it holds a name and a grey status (`forge-card-status
forge-card-none`, `data-forge-quality="not-trained"` for all three, no tooltip): under Auto `Best method` / `Not
searched yet`, or `Already searched` while a Find's results are kept for the form's data (`isSearched()`:
`foundSearches` has the form's `dataKey`, `TrainView.searchDataKey`; not kept across a Table change, gone with the
view; a cancelled Find or one without a found model adds nothing; other preparation, validation or seed reads `Not
searched yet`), in Auto-tune the method / `Not tuned yet`, else the method / `Not trained`, the same while a
training runs; while a search and its winner's training run (`searchMode`) it keeps the search's `Not searched yet`
(or `Already searched`) / `Not tuned yet` until the verdict, though the winner sets the method in Manual. The idle hint
(`idleHint`: `Click Find` (or, on data whose Find results are kept, `Click Find to run the search again.`, after `The
best model is in the Compared models list.` while Compared models lists found rows; with every found row of that data
removed by hand, `Click Find to run the search again.` alone),
`Click Tune`, `Click Train` for a method known not to retrain live, else `RESULTS_HINT`) is computed from the same
state (`idleText`, by the view's `action()`, which also picks the action row's button), is not shown again while it is
shown, and `updateControls` refreshes it with the heading, so a method or Settings change never leaves the hint of the
one before; a shown idle hint is also refreshed when found rows appear or the last one goes (removed, kept with "+"
or cleared), through `ModelCards`'s `onFoundChanged`, fired last by `render()` (after the grid and the heading, since
the view may render again from it) when `found.length > 0` changes; "+" is disabled. It is rebuilt by every `render()` and
hidden (`style.display` `none`) while it shows neither a current model of the form's data nor a not-trained name
(`ModelCards.notTrained`); so it follows the current model (a training, a row's restore, the
Find / Tune winner, all through `setCurrent`) and a Target or validation change (`update`).
`addRun` of a completed run calls `setCurrent(run)`; a failed or cancelled run leaves the current model. The status
(`forge-card-status`) is in `--green-3` (ok) / `--orange-3` (warn) / `--forge-quality-bad` (bad: `#CE2C31`, the user's
colour, declared on `:root` in `css/forge.css` and used by `.forge-card-bad`). The comparison heading's verdict
(`.forge-card-status.forge-verdict`, `RunInfo.verdictOf`) looks the same: the mark (a check for green, else `!`) and
the text in one of the three classes; `.forge-verdict` only marks it.
`kindLine(run)` is `run.settingsStatus` as
`Default settings`, `Customized settings` or `Auto-tuned settings`, except `Auto-tuned model` when `run.search` is a
Find best model (`mode` `best`) whose `methods` lists two or more — the rule of the earlier cards' `CARD_CAPTIONS`,
narrowed to the methods count; an `Auto-tuned` retrain without a search record reads `Auto-tuned settings`. A method
without visible settings (`settingsOf(run)` empty) has no kind (`headKind`). The settings themselves are listed by the
context pane **Method settings** of the shown model (see "Train view context panes"). The status
(`forge-card-status`, 14 px, `statusOf(quality)`, hidden without a quality; `qualityOfRun(run)`,
`runQualityOf` of the run's record and search, see "Metrics > Quality": one state whatever **Rank by** shows) has the
colour class of
`COLOR_CLASSES`, `forge-card-ok` for a green state, `forge-card-warn` (orange) or `forge-card-bad` (red), and
`stateMark(quality)`: `ui.iconFA('check')` for a green state, else a plain-text `!` span (the status's colour, size
and weight; the FA exclamation glyph looked like an outlined emoji), either in a `forge-card-mark` of the mark's
own width (no fixed slot: the line is alone, nothing aligns with its word, and a 1em slot left a hole after the narrow
`!`), 4 px before the word, in the heading, the context pane's title and the quality tooltip's state line alike; the word
`QUALITY_LABELS[state]`: `Reliable`, `Decent`, `Overtrained`, `Unreliable`, `Weak`, `Ineffective`, `Suspicious` or
`Uncertain`; `data-forge-quality` holds the state id.
`metricsTooltip(run, metric)` is a **Metric** / **Train** / **Validation** table of
`metricIdsOf` over `valueColumns` without its `Test` column, the metric's row `forge-card-tip-selected`;
`statusTooltip(run, isShort = false, quality = qualityOfRun(run))` (`forge-tooltip forge-quality-tip`): the state line (`forge-quality-tip-state`:
`stateMark` in the state's colour class, weight 500) and the state's `qualityText` (only these two when `isShort`,
the heading's; no line names the judged split, the table's bold row shows it), the table of the `qualityRows` without a `note`
under a header row of the primary metric's label (no colon, flush left with the text above; **Validation**, **Test** after a search with a hold out,
**Train**, **Naive guess**, indented 8 px under the header; the judged split's row `forge-card-tip-selected`, the
header being `table.rows[0]`), then one plain line per note of the other rows, in their order:
`Less <a> for the search.` after a search judged on Validation, `Keeps <k>% of its gain over a naive guess on new rows.` for
a gap of 0.1 or more, `May be off by up to <margin>.` for too few rows, `'<feature>' alone gives it away.` for a target
proxy (the Score stays the Validation one), then, for a record whose counts were recovered or whose split has
no stored dummy (`isEstimated`), the grey `ESTIMATED_COUNTS` (`Row counts estimated from the saved model.`,
`forge-tooltip-minor`); null without a quality; all bound with `ui.tooltip.bind`, hover only. The tooltips' plain
`ui.table`s (`forge-card-tip-table`, `align-self: flex-start` and `width: auto`, not stretched; the values
right-aligned), the settings table of a row's Model tooltip and the Method settings pane's table are the exceptions to
"tables of data are grids" (the user's decisions of 2026-11-05 and 2026-11-23).
The current model and the rows are entries (`Entry`: the run, its key, its metric ids, `isFound` on a found row,
`isChecked` on a checked row; `entryOf`): the current model is `currentEntry`, the rows `rowEntries` (`RowEntry`: an
`Entry` with its `name` and `isRenamed`, see "Names"), the found ones first, then those added with
"+", newest added first (`pinned` and `found` give their runs; a "+" on a found row moves it to the front of the
added ones). Every mutator
(`setCurrent`, `pin`, `unpin`, `replacePinned`, `update`, `clear`) ends with `render()`: the heading and the "+" follow
the current model, the rows of the form's key are listed (the others kept, hidden); **Rank by** lists the
`METRIC_IDS` a listed row has by their `METRIC_LABELS` (no direction mark; `directionOf` still orders the rows; each
`option`'s `title` its
term text, `termText(id)`, through `describeOptions(rankBy.input, metricOfLabel)` when the items change, a pick read back with `metricOfLabel`); unless the user picked a metric that is still
listed (`isMetricChosen`), the metric is `defaultMetricOf` (`metrics/metrics.ts`) of the current model of the form's
data, else of the first listed row (its `search.metric`, else Balanced accuracy, else R2, else the first listed; a
pick survives a moment without a listed row). **Rank by** never changes a state: the heading's verdict and Insights
& Tips read the same `qualityOf`. `showRankBy` sets the items and the value with `notify` off (`TuneSettings.silently`), so
a programmatic set is never the user's pick, and sets the value only when it differs (a set while the input fires its
own change throws on the platform). Every number a row shows is the metric's validation value
(`run.metrics.validation[metric]`, the Score column), the same as the heat map's main column, the Leaderboard's metric
column, Performance and the heading / balloon; the order follows the same value, as the search ranks.
`ModelGrid.ranked` orders the listed rows by `scoreOf` (the validation value) at three decimals through
`compareRanked` (`roundTo3`, so the order follows the shown precision; ties by the method's name, `isKeyBefore`),
then as given (stable: the pin order), a row without the value last. `isBest` is exactly one row, the first of that
order: a tie is broken as the search breaks one between leaders (`isKeyBefore`, which `isRankedBefore` uses); none for
fewer than two rows or when the first has no value. It is read only by `isProtected` (the kept models): no value is
bold and no tooltip says `Best` (the user's decision Q3 of 2026-12-18); the Find's winner (the balloon, the current
model) is the same rule's first. The Score header's tooltip is the metric's term block (`termTooltip(metric)`, no value lines); Rank
by's is `termHtml('rankBy')`. The current run is protected whether
or not a row has it (`isProtected`: `currentEntry.run`). The rows go to `shownRows` in their rank (`run`,
`isCurrentModel`: `isSameModel` with the current model's run, `isBest`, `quality`, `qualityOfRun` worked out once
for the cell's text and colour, and `score`, the Score's validation value); `rows` gives them. `update` with the same key
does nothing.
The grid (`ModelGrid.fill`, through `show` on every `render()` with a listed row) is a `pickableGrid` (`ui/data-grid.ts`:
a `readOnlyGrid` with the current-row indicator and a click handler, shared with Training runs and the Best model
search grids; at most `MAX_MODEL_ROWS` 20 rows
tall, then it scrolls: a Find over every installed method, 17 with Chemprop, fits with a few "+" rows; the fit counts
the header and the horizontal scroll bar, so the last row is whole) over a new frame each time: **Compare** (`COMPARE`,
a bool column of the rows' checks, the platform's checkbox cells), **Model** (`MODEL`, `textColumn`, the row's name,
`names` of `show`'s `ModelChecks`, else `run.engine.name`; edited in place only on the current model's row, see
"Names"),
**Quality** (`qualityCellText`: `✓ <word>` for a green state, `! <word>` otherwise, '' without a quality) and **Score**
(`SCORE`, the chosen metric's validation value; `numberColumn`, `0.000`, empty without a value): the frame's column
names are the headers, fixed whatever the metric. Its props: the current-row indicator on, `allowChangeCurrentObject`,
sorting, row / block / column selection, column reordering and resizing off, no column grid lines, no current-cell
outline, `showContextMenu` and `allowContentPanning` false (no platform popup, and a right mouse-down never moves the
current row); `allowEdit` on with `showReadOnlyNotifications` off, every column `editable = false` but the current
model's Model cell (see "Names"). Compare is 32 px, Quality 110 px and the value 90 px (`COMPARE_WIDTH`, `QUALITY_WIDTH`,
`VALUE_WIDTH`), set after each frame; Model takes the rest, at least 60 px (`fitModelColumn`, on each fill and on the
grid root's `ui.onSizeChanged`, minus the vertical scroll bar's width while it shows), so on a narrow pane Model
shrinks first and the grid scrolls sideways below 32 + 60 + 110 + 90 px. The frame comes in Forge's rank, with no grid sort and so no sort arrow on a header (the user's
decision of 2026-12-07); the frame's current row, set before the frame goes to the grid, is the current model's row
(`currentModelRow`), else -1, and -1 while the main view compares (`isComparing`). `prepareCell` (`onCellPrepare`) draws a Quality cell in its state's colour
(`--green-3`, `--orange-3` and `--forge-quality-bad`, `#CE2C31` in `css/forge.css`, read once from the document's
computed style: the verdict's three colours)
at weight 500 (`500 13px "Roboto"`); no value is bold. The Compare header shows no name: `onCellRender` draws, for
its header cell (`drawHeaderBox`, then `preventDefault`) a centred checkbox the size of the rows' bool glyphs
(`HEADER_BOX` 12 px, `HEADER_RADIUS` 2 px, `boxPath`), no shadow: by
`headerState()` filled `--blue-1` with a white tick (`all`) or dash (`some`), else white with a `--grey-4` border
(`none`); a click checks all rows, or none when all are. Tooltips
through `readOnlyGrid`'s (an element is shown as it is, a function builds one on each hover): `ModelGrid.headers()`
gives Compare `richTooltip` titled `Compare` with the grey `Check to compare on the main view.`, Model `The model's
name. Hover it for its settings; right-click a row to rename or remove it.` and Quality `() => termTooltip('quality')`;
`show` sets Score's `() => termTooltip(metric)`; a Compare cell has none; a Model cell `modelTooltip(run, name, isCurrent)`
(`forge-tooltip forge-cards-tip`, also the comparison's metrics grid's: the row's name bold; then in the normal text
colour, by `RunInfo.originOf(run)` (`found` for a run of a Find, `tuned` for a Tune's or any `Auto-tuned` one, else
`hand`), `Found by the best model search` for a found model (no column of its own; a found row kept with "+" keeps
it), `Found by the settings search` for a tuned one, else `headKind(run)`, then
`settingsTable` of `settingsOf(run)` with the descriptions blanked, so no tooltip inside it; for a method without
settings, `This method has no settings.` (or the origin line) instead of both); last, in grey (`forge-tooltip-minor`),
`Click to set current.`, except on the current model's row while not comparing (a plain click restores every other
row); a Quality cell `statusTooltip(run)`
(none without a quality); a value `metricsTooltip(run,
metric)`, for a `found` or a `tuned` run (both chosen by the one-standard-error rule) followed by the grey
`The simplest settings within one standard error of the best found.` (`scoreTooltip`).
A `pin` whose model a row has (`isSameModel`) adds nothing. Every cell click (`onCellClick`, through `pickableGrid`'s
`onPick(row, cell)`) reads the modifier keys a capture-phase `mousedown` listener on the grid's root recorded
(`{ctrl: ctrlKey || metaKey, shift}`, cleared on read) and calls `click(row, column, modifiers)`: a Compare cell or a
Ctrl click toggles the row's check; a Shift click checks every row from the anchor (the run of the last row click of
any kind, kept as a run so a re-rank keeps it) to this one, never clearing, or toggles the row without a shown
anchor; any other click is `restoreRun` of its run (its guards apply). A check goes to the
constructor's `onCheck(runs, value)`, never to `onRestore`; the grid's current row then goes back on the current
model's row. A click on the Compare header (`clickHeader`) checks every shown row unless all are, else clears them;
it never sorts (`isFixed`). A synthetic canvas click does not reach `onCellClick`, so tests drive `click` and
`clickHeader`. A right-click on the grid
(`showRowMenu`, a `contextmenu` listener on the grid's root: `preventDefault` and `stopPropagation`, so never the
browser's menu) finds the row by `grid.hitTest` in the overlay's coordinates (`rowAt`) and, on a row, shows a
`DG.Menu.popup()` with two items, each with a tooltip through `item`'s `description` option: `Rename...` (`Rename
this model.`, `ModelCards.openRenameDialog(run)`) and `Remove...` (`Remove this model from Compared models.`), which
opens
`ModelGrid.confirmRemove(name, onOK)` (title `Remove model`, `Are you sure you want to remove the model "<name>"?`;
OK -> `unpin` of the run the menu was opened on; nothing on the server changes); a header or the empty area shows
none.
Each entry has a key (`ModelCards.keyOf`: the target, its task, the scheme, the folds or the hold-out fraction, stratified, shuffle
and the seed when shuffled); `updateControls` calls `update(key)` with the form's key (undefined while there is no
form or target). `clear()` runs in `createForm` before `ui.empty(formPane)` and in `detach`; `createForm` takes the
group's root out of the old form first, since `ui.empty` kills the widgets under it and the kept grid would never resize
its canvas again (one row and a scroll bar after a Table change). Nothing is written: the
current model, the rows and the Rank by pick live with the view.
The current model and every row keep their run's trained model (see "Kept models"): `ModelCards` takes the store's
release as its constructor's `onDropped(...runs)` and the store's `refit` as its `refit()`, and is the owner
of its runs' keys (`KeptOwner`): `isProtected(run)` holds for the current model's run, the shown found rows' runs and
the run of the first row (`isBest`; `shownRows`, rebuilt by every `render()`); `isCounted(run)` is false for a shown
found row's run (a hidden one, of another search's data, is unprotected and counted, as a "+" row). `onDropped` (the view releases the keys in one `release`) is called when a run is neither the current
model's nor a row's (`dropIfUnlisted`): `setCurrent` for the previous current run when no row holds it, `unpin` and
`replacePinned` for a run that is not the current one, `clear()` once for every run of the current model and the rows.
`replacePinned(previous, run)` puts `run` in the row of `previous`, so a row always shows the latest run of its model;
and its check; `render()` then ranks again. A row's status is `TrainView.keptModels.status(run)`. A row that will
train again has no sign of its own (the user's decision of 2026-11-30).

**Checks.** A row's check lives on its entry (`isChecked`), so it survives a key change that hides the
row, or a found row's search data hiding it (`setSearchKey`), and comes back with it; it goes with the entry (`unpin`, `clearFound`, `showFound`'s new found rows), follows the
row in `replacePinned` and a found row kept with "+". `setChecked(runs, value)` sets them and renders; the grid's
`onCheck` (a click or the header) calls it and then, in a microtask (the view's rebuild swaps the grid's frame inside
its click), `hooks.checksChanged(true)`; the removal of a checked row (`unpin`) calls `checksChanged(false)`, which
only changes an open comparison. So only a user change reaches the view, never a render. `checked` gives the checked
runs of the listed rows ranked as the grid ranks them (`ModelGrid.ranked` by Rank by), whatever the grid last showed.
No hint is shown under the grid.

**Names.** A row's name is stored on its entry (`RowEntry.name`, `isRenamed` once the user renamed it), given once when
the row is added and changed only by a rename: a removal never renames another row. `freeName(base, taken)` gives
`base` (the method's name) when no row has it, else `<base> (k)` for the smallest free k >= 1. `taken` is the names of
every row of the same data (`namesOf(key)`: `e.key === key`), hidden found rows of another search included, so a found
row kept with "+" never meets a row of its name later; rows of another key are never listed together. `pin` of a new
row gives `freeName`; `pin` of a found row ("+") and `replacePinned` keep the row's `name` and `isRenamed`;
`showFound` drops the replaced found rows first (their names, renames too, are free again), then names each new found
row in the given order against the rows of its key, kept ones and those named before it (`namesOf`, the same rule as
`renameProblem` and `pin`); `unpin`, `clearFound` and
`clear` take the name with the row. `nameOf(run)` is the name of the shown row of `run` (`e.run === run`, else
`isSameModel`), else the method's (the heading's; `TrainView.showComparison` gives it to the comparison's legend,
Insights and metrics grid as `ComparisonModel.name`); `render` gives the grid the shown rows' names in
`ModelChecks.names` (its Model cells, tooltips and row menu, through `ModelGrid`'s own `nameOf`). `renameProblem(run, name)`: the trimmed
name empty -> `Enter a name for the model.` (`NO_NAME`), another row of the same key has it -> `Another model in
Compared models has this name.`, else null (its own name included; case-sensitive). `rename(run, name)` refuses a
problem (false, nothing rendered), else stores the trimmed name with `isRenamed`, renders and calls
`hooks.namesChanged()` when the name changed; the view rebuilds an open comparison from it (`refreshComparison`, as
for `rankChanged`). The row
menu's **Rename...** opens `openRenameDialog(run)` (title `Rename model`, **Name** not nullable, `renameProblem` as its
validator and as OK's `ButtonGate`; it holds the run, so a re-rank does not retarget it, and a row gone meanwhile makes
OK do nothing). The grid also edits in place: `allowEdit` is on with `showReadOnlyNotifications` and
`addNewRowOnLastRowEdit` off (an edit of the last row appends no row), `fill` sets
every grid column's `editable = false`, and the capture-phase `mousedown` listener sets the Model column's `editable`
to `canRename(row)` of the row under the pointer: the current model's row while not comparing. Only there, because a
double click is two row clicks first: a row click restores its model, and one that is not kept trains again, whose end
re-renders the grid and closes the editor. A double click (or Enter, or a typed letter) on the current model's Model
cell opens the platform's editor; `onCellValueEdited` hands the row and the text, in a microtask (the render swaps the
grid's frame inside the grid's event), to `edit(row, value)` -> `rename` only while `canRename(row)` (the arrow keys
move the open editor to another row: that edit is refused, and the Model column is not editable until the next mouse
down); a refused edit (that, or `rename` returning false) fills the grid again, showing the old name with no message. The heading (with or without the breadcrumb) shows the name of the current model's shown row (`e.run ===
run`, else `isSameModel`), else the method's, and its tooltip is titled the same. `renamedNameOf(run)` is that row's
name when `isRenamed`: `TrainView.saveName()` gives it to Save's **Name**, else `Predict <target> by <features>`.

`setRankBy(metric)` is the user's pick
(as the Rank by input, which goes through it) and calls `hooks.rankChanged()`; `rankMetric` reads the metric.
`setComparing(heading)` (`ComparingHeading`: `{count, verdict}`; null to stop) makes the heading the `h2`
`Comparing <count> models` and, when `verdict` is defined, the verdict, styled as a model's status (`RunInfo.verdictOf`, no pill), and leaves the grid
without a current row; it renders again on any change of the whole value (a new verdict at the same count too);
otherwise, with two
shown rows checked or more, the heading of the current model starts with the breadcrumb link `Comparing <N> models`
(`forge-compare-link` in `forge-heading-crumb`) that calls `hooks.compare()`. The hooks (`ModelCardsHooks`, the fifth
constructor parameter: `checksChanged`, `compare`, `rankChanged`, `namesChanged`) default to no-ops.

**Kept models.** `KeptModels<K, V>` (`training/kept-models.ts`, no DOM) keeps values under keys within limits; the
view's one store for the browser tab is `TrainView.keptModels` (static, `KeptModels<SessionRun, Training>`, limits
`keptLimits(navigator.deviceMemory)`; tests replace it), shared by every open Train view, each view's `ModelCards` the
owner of its keys. A completed training of the current selection is offered as its run's (`keepTraining`, after
`addRun`): `keep(run, training, {bytes: trainingBytes(...), costMs: durationMs}, modelCards)`, `durationMs` the time
from the start of the preparation to the result, the one the `training_run` row records. Whether or not it is
kept, the row of every compared run of the same model (`isSameModel`) whose own is not kept (large,
released, or released as stale) shows the new run instead (`modelCards.replacePinned`; the old run loses its row and
its key), so a row always shows the latest run of its model, at once on the next click when that run is kept;
the ribbon's "+" stays disabled. `detach` releases the view's keys (`clear()`, then `releaseOwner`). Nothing of it is written or survives a reload.
- **Limits** (`keptLimits(deviceMemoryGiB?)`): a budget of 32 MiB per GiB the browser reports, at least 128 and at most
  512 MiB, 256 MiB where it reports none (`navigator.deviceMemory` exists only in Chromium); one value at most half the
  budget (`maxEntryBytes`); at most 20 counted values (`maxCount`). The found rows' models are uncounted while they
  are shown found rows (the owner's live `KeptOwner.isCounted`, read by `counted` and the eviction): every one stays
  while it is a shown row of the Find of the form's data, past the count cap but within the byte budget; when a found
  run stays without its search (a found row added with "+", or a found run that is still the current model when a new
  Find on the same data drops the search's rows) or its rows hide (a change of the searched data, `setSearchKey`) it
  counts and `ModelCards` calls `refit()`, which may evict it; a released one trains again on its row's click or on
  the winner's restore. A dropped found row that is not current is released. `counted` is the number counted.
- **Admission** (`keep`): every value is measured (`bytes`); over `maxEntryBytes` the key's status is `large`, not
  stored; else the value is stored with the priority `inflation + costMs` and the store evicts (`refit`); with
  `{evicts: false}` it is stored only when it fits beside the kept values, else its key reads `released`. A model however fast to
  train is kept: a click always shows it at once (the user's decision of 2026-12-08); among unprotected values the
  cheapest go first.
- **Eviction** (GreedyDual): one entry per key (a `Map` in insertion order); while over the budget or the count, the
  unprotected value of the lowest priority goes (of equal ones the first kept; over the count only, a counted one), `inflation` becomes its priority and its
  key reads `released`. A hit (`get`) sets the priority to `inflation + costMs` again, so a model clicked lately
  outlives a cheaper idle one. A value is protected while its key is (`KeptOwner.isProtected`: the current model's,
  the shown found rows' and the first row's runs; hidden found rows are not); with only protected values left the store stays over the budget.
- **Sizes** (`trainingBytes(result, request, table, sharedColumns = [])`): the model file, each column reachable from
  the result and the request once (by its Dart column) but the columns of the table (the user's own, shared) and
  `sharedColumns` (a found model's, the winner's request columns it shares), each its raw buffer and, for
  text, twice the length of its categories (a bigint column counts 0: it has no raw buffer), plus the kept rows' bits.
- **Statuses** (`status(key)`): `kept`, `large`, `released`, undefined for a key never offered or released by
  its owner (`release(...keys)`, `releaseOwner`).
- **Memory errors** (`isMemoryError`): a `RangeError` of an allocation or an array length, or any error or text of out
  of memory or an allocation size overflow (not a stack overflow). A training, or a **Tune** or **Find** search, that
  fails with one (`releaseOnMemoryError`) releases every unprotected value (`releaseUnprotected`) and, when one went,
  warns once `The browser ran low on memory: the kept models were released. A model trains again when its row is
  clicked.`
  (`oneTimeKey`); the error is reported as any. A trial that fails with one is marked `Trial.isMemoryFailure` (in
  memory only, never in the search record; only its message is kept, as for any failed trial); after a completed search with such a trial
  they are released the same way, once.

**Kept validation.** `KeptValidation` (`training/kept-validation.ts`, no DOM) is what a training keeps of its
validation for a comparison: references, no copies, to the result's `actual`, out-of-fold `prediction`,
`probabilities` and `fold`, its options as recorded, the request's `validation` scheme and folds (1 for a hold out),
the skipped rows, the positive class and `tableRows`, the table row of each request row (the kept rows' indexes; null
when every table row is a request row). `keptValidationOf(result, request)` builds it, undefined without the folds of
the rows. On demand, cached by value (`WeakMap`): `validationLabelsOf` (`replayPostprocessing` of the out-of-fold
prediction at the kept cut), `evaluatedRowsOf` (the rows of a fold where both the target and the label have a value,
in table order: their table rows, folds and request rows), `foldMetricsOf` (one `metricsOf` per fold, with the score
metrics when there are probabilities; the per-fold metrics `standardError(foldScores(...))` reads) and
`requestRowsOf`. Each Train view keeps them in `TrainView.validations`
(`Map<SessionRun, KeptValidation>`): filled in `completeRun` (and on `restoreRun` of a kept training), deleted for the
runs `ModelCards` drops, pruned after **Find** to the current, the rows' and the found runs, cleared in `detach`.
They are not in the `KeptModels` budget: a value holds the result's columns (about the request rows times
16 bytes plus 4 per class), and keeps them after its training is released. `validationOf(run)` reads it.

The result (`TrainingResult`) carries the blob, the task, the metrics, the target and feature schemas, the
preparation options, the splitting, the seed, the hyperparameters, the row count (the prepared rows the model
learned from; the skipped rows are in `options.missingValues`) and `prediction`, the final model's prediction of
those rows as the method returned it; `trainPredictionOf(result)` gives its labels (`replayPostprocessing(prediction,
options, probabilities)`: with Predict probability those of the class probabilities; for a result `recutResult` built,
the train labels it built, kept in a `WeakMap` by result). The run and model rows record
that row count, and the dataset fingerprint is computed on the request's `features` and `target` (before the
preparation steps). It also keeps `actual` (the selection's target the predictions are measured against), `outOfFold`
(`{prediction, probabilities?, fold?}`: the out-of-fold column, null for a row of no fold, the out-of-fold
probabilities and each row's fold, -1 for none; the per-fold metrics are computed from it on demand, see "Kept
validation"), `validationCurves?` (the validation rows' ROC and PR curves, only when `request.keepsValidationCurves`: two classes,
Find's found models) and, after a search with a hold out, `test` (`{actual, prediction, probabilities?}` of the held out
rows). When the method returns class probabilities (`proba_<class>` columns after its prediction, see "Engine
contract") the result keeps the final model's ones of the training rows as `probabilities` (`ClassProbabilities`
`{classes, columns}`); the out-of-fold ones are gathered by class name (`outOfFoldProbabilities`, named as the final
model's columns; `positionsOf(fold)`, each row's index in its fold, is computed first and passed to both it and
`outOfFoldColumn`). `trainModel` returns the
plain classifier's result, put through `recutResult` only when the prepared options record `class-probabilities`.
`recutResult(result, {predictProbability, threshold, thresholdMetric?})` (synchronous, no Crux call) applies or
removes the step without retraining: the options lose the id, the three two-class keys and `thresholdMetric`, then
with `predictProbability` get the id back and, for two classes (`twoClasses(actual)`), `positiveClass`,
`negativeClass` and `binaryClassificationThreshold`: with `thresholdMetric`, `bestThresholdOf(result, metric)`
(`bestThreshold` of the out-of-fold probabilities of `metrics.positiveClass`, see "Metrics"; computed once per
training and metric, cached in a `WeakMap` by the result's `outOfFold`, which every re-cut keeps, so the re-cuts and
**Set** read the same value) and `thresholdMetric`
itself, or `threshold` without a metric or when there is no best (no out-of-fold probabilities, one class on the
validation rows); `trainModel`'s own re-cut passes the prepared options' `thresholdMetric` (recorded by
`prepareFeatures` from the steps), so a training through the view, the API or a search's winner returns the optimized
threshold. The labels of train, `outOfFold` and `test` are
`replayPostprocessing(prediction, options, probabilities)`, and the result gets the TS metrics of those labels
(`metricsOf` per split; per class `classLabelMetrics`: precision, sensitivity, F1), the probability values
(AUC-ROC, average precision, log loss, Brier: `SCORE_METRIC_IDS`, overall and per class) kept from the trained
result; the result's `curves` stay. A result without `probabilities` gets no step: it is returned as it is, or
without the step when its options had it (a method that declares `mlprobabilities` but returned none for this data,
such as EDA on classes that differ only in case), so Apply then adds nothing. Each split is one `measure(task, actual, predicted, positiveClass?,
probabilities?, curves)` call (see "Metrics"; the two run together): the train split with `curves`, whose `curvesOf`
becomes `TrainingResult.curves` (two classes with a positive class), both splits' reports giving `metrics.classes`
(`classMetricsOf`; both in `recordOf`).

**The threshold in the view.** A **Classification threshold** change requests no check: it fires the same
`CHECK_DELAY_MS` timer (`isCheckRequested` tells the two apart; a check wins), and `recut()` replaces
`lastTraining.result` with `recutResult(result, steps())` (the merged steps of both groups) and shows it, without a training or a run row;
**Save** then writes the re-cut `options` and metrics. A **Predict probability** toggle (`onProbabilityToggled`)
does the same for every method: a method with a probability input (`probabilityInput(engine)`, SVM) always trains
with it on (`withProbabilityInput` in `selection()`, `bestCandidates` and the API), so runs, searches, compared models and
the API carry `probability: true` in `hyperparameters`; the form never shows the input: `fillMethod` and `TuneSettings`
read `visibleHyperparametersOf`. A completed training is re-cut at
the current steps before it is shown (they may have changed while it trained); its run row keeps the steps it trained
with, the threshold and its metric as the training resolved them (below). An invalid threshold (`thresholdProblem`) computes nothing: `recut()` keeps the old result out of sight and
shows `Fix the settings.`, **Save** is disabled, and `problem()` blocks **Train** and the live training (`Classification
threshold: <problem>`), as for any invalid setting. When the timer fires with no result to re-cut, no training running
and no finished training of the selection (another input changed while the threshold was invalid), it runs the check
instead, so a valid threshold then trains as any fixed setting does.

**The optimized threshold.** While the threshold is not edited by hand, `output.steps()` carries the
**Best threshold by** metric as `thresholdMetric`, so every `recut()` (Predict probability checked, a completed
training, **Set**, a restored run) and every training (its prepared options) resolve the threshold to that metric's best on
the result; `recut()` then writes the resolved value back into the input with `setThreshold(value, metric)` (no
`onThresholdChanged`, no hand edit). A hand edit drops the metric from the steps, so re-cuts and trainings keep the
typed value until **Set**; the state lives in `OutputInputs` and survives `requestCheck` and the hiding of the
inputs (unchecking Predict probability), and goes only when the target's classes change. The input shows the value
with 3 significant digits (its `format`), while `value`, the steps, the options, the texts and **Set**'s comparison
use the full value. A metric change only
updates **Set** and the status: the threshold moves at the next re-cut or training. The view's
`bestThreshold(metric)` gives the best value of `lastTraining` (`bestThresholdOf`), undefined without a training,
validation probabilities or two classes in the validation rows; `updateControls` calls `updateSet()`. `showResults` passes `threshold` and
`thresholdMetric` from the result's options, so **Performance** reads `Classification threshold: <t>, the best <metric>
on the validation rows: its validation values are optimistic` while the result's threshold is the optimized one, and
`Classification threshold: <t>` after a hand edit; `storedSummary` passes the saved options' `thresholdMetric`, so a
saved model's **Performance** pane reads the same line through the same `MetricsTable.fillList`. A completed
training's run row and its `training_run` record get
the result's options and the resolved `threshold` / `thresholdMetric` in their steps (a failed or cancelled run keeps
the steps it was started with; its Preparation text shows no metric).

## Search

**Tune** searches the settings of the current method, **Find best model** (mode `best`: **Method** `Auto (find best)`, or
`Forge:trainModel` with `method: 'auto'`) several methods; the search is Forge's own loop and every trial is a regular
fold training (`foldPrediction` through the method's `train` / `apply`), so a trial sees the same preparation, split
and metrics as a training. The logic is `training/search.ts` (types, spaces, sampling, hold out, candidates, plan,
leaders, record), `training/browser-search.ts` (the executor) and `training/finalists.ts` (Find's found models); the
UI is `ui/tune-settings.ts` (Settings and Search options), `ui/find-settings.ts` (the Find best model block),
`ui/model-cards.ts` (the found models' rows), `ui/search-results.ts` and `TrainView`.

**Spaces.** `searchSpaceOf(engine)` reads `meta.mlspace` of the method's `train` function (`searchSpaceText`; see
"Engine contract"): the `ml.tune` `space` JSON (`{"<input>": {"type": "int" | "float" | "categorical", "low", "high",
"log"?, "step"?, "choices"?}}`, shorthands `[low, high]` and a list of choices) plus an optional `simpler: "low" |
"high" | "first"`. It checks every name against the train inputs (`The search space of <Method> names no setting
<name>.`), numeric bounds by `rangeProblem` (below; `The search space of <Method> gives <name> an invalid range:
<problem>.`), the choices against the input's, and `simpler` (`first` only for a categorical); a malformed space throws.
`tuneCandidate(engine, start, tune?, space?)` is the one candidate of Tune (`<Method> declares no search space, so it
cannot be tuned.` without a space; `space` is the parsed one the view already has, read from the engine when absent). With the user's `tune` (`{space: TuneSpace, task}`, from Search options;
`SearchChoice.space`, which the API never sets) its space is `userSpace(space, tune, rules, start, task)`: the pinned
dimensions (`TuneSpace.pinned`) left out, and those whose `meta.mlenabled` rule fails with the fixed values and the
task whatever the tuned ones are (`isEnabled(..., free)`: a clause on a free, tuned setting may hold); the others with
the user's bounds or choice subset (`TuneSpace.ranges`: `TunedRange {low?, high?, choices?}`), their type, `log`,
`step` and `simpler` kept, so `simplicityOf` measures within the user's bounds. The candidate keeps `pinned`.
`rangeProblem(dim, property, low, high)` is the UI's check of a range (two numbers, whole for an int, `low < high`
(`FROM_BELOW_TO`), inside the input's `min` / `max`, `low > 0` on a log scale, `>= 1` for a log int).

**Sampling.** `drawnPoints(space, start, seed, name)` yields the candidate's draws one after another from its own
stream `mulberry32(seed ^ fnv1a(FNV_OFFSET, utf8(name)))` (the FNV-1a of `storage/dataset-fingerprint.ts`), every
dimension drawn in space order, one `u` each (`sampled`: int `low + floor(u (high - low + 1))`, log int rounded from
log-uniform, float uniform or log-uniform rounded to `FLOAT_DIGITS` (3) significant digits (`toPrecision`) and clamped
to `[low, high]`, so the model trains on the value the form shows, categorical uniform; `step` rounds ints; the start
is never rounded), the other settings kept from `start` (the form's values, or
the method's defaults with the API's `hyperparameters`), so the i-th point of a method does not depend on the
interleaving. `trialPoints(candidate, seed, task)`, built once per search, yields the trials' points: each passes
through `activePoint(space, point, rules, defaults, task)`: each dimension whose `meta.mlenabled` rule
(`enabledRules`, `isEnabled`) fails for the drawn point, with the task the trials train (the search request's prepared
target), takes the method's default (`defaultHyperparameters`; not the form's value, so the leaderboard shows the
value the method documents; a dimension without a default keeps its draw), so points that differ only in ignored
settings collapse. The rules, the defaults and the start's place are read once. The first point is `start` only when
`isInsideSpace(space, start, rules, task)`: each value the method uses (by its rule) lies inside its dimension (a
choice of a categorical, within the bounds and whole for an int); otherwise the draws start at once, so every trial
lies inside the space (XGBoost's default `alpha` 0 is outside its range). Without a space the start is the only point.
A point already tried is skipped; `MAX_DUPLICATES` (20) in a row exhaust the candidate (the rounding makes every
space finite: a float range narrower than its rounding, `[0.1, 0.1001]`, draws one value).

**Hold out.** `holdOutSplit(request, seed)`: with at least `HOLD_OUT_MIN_ROWS` (500) prepared rows,
exactly `searchHoldOutRows(n)` = `clamp(round(0.2 n), 100, 2000)` rows, `testRows`, become
`HoldOut {columns, target, rows, fraction}`: the first `testRows` of the rows shuffled by `seed + 1` (`shuffledRows`);
for a classification each class (`classGroups`) gives its first `share * testRows` rows, the quotas floored and the
largest remainders rounded up so they sum to `testRows`
(each class within one row of its share) (clones of the prepared columns and target); the
search request holds masked clones of the rest with the whole table's preparation (`oneHotCategories`, options) and
`keptRows` mapped to the table's rows (`maskedKeptRows`), so the results' viewers still link to the table. Below 500
rows the request is returned as it is.

**Plan and executor.** `searchPlanOf(mode, request, candidates, choice, seed)` checks the metric against the task
(`SEARCH_METRICS`: regression `r2`, `rmse`, `mae`; classification `balancedAccuracy`, `accuracy`, `f1`, `mcc`, `auc`, `logLoss`, `brier`;
the first is the default; `The search metric '<id>' does not apply to a <task>. Choose one of: ...`), sets the
direction (`directionOf`: -1 for `MINIMIZED_METRICS`, the errors), the ONE limit (`budgetMs` from `budgetSeconds`, or `maxTrials`;
both throw `COMBINED_LIMITS`, `The search options 'budgetSeconds' and 'maxTrials' cannot be combined: choose one
limit.`; neither gives `DEFAULT_BUDGET_SECONDS`, 60), for `best` the `strategy` (`equal` by default, `halving`; an
equal split by fewer trials than candidates throws `At least one trial per method: <N>.`) and the split (`validationSplit` of the
request with the plan's seed: the **Validation** group's folds, stratification and shuffle, or its one hold out; the
same split the winner's training gets), and `parallelism = PARALLEL_FITS` (`max(1, min(4,
floor(hardwareConcurrency / 2)))`, EDA's pool size) when every candidate's `train` declares `meta.mlparallel: 'true'`
(`isParallel`), else 1. `runSearch(plan, progress, executor)` runs `SearchExecutor.run(plan, progress)` and then the
leaders and the choice: the executor is the seam where a Crux-side search (or another scheduler) can replace the
browser one without touching the plan, the record or the UI. `BrowserSearchExecutor` (`browserSearch`) launches
trials while slots are free (a `Semaphore(parallelism)` gates fold fits; each fit gets its own masked clones, so
concurrent fits never share a column): a trial runs folds 0-1 together, then the checks, then the other folds
together; each wave waits for all its fits (`Promise.allSettled`) before its first error is rethrown, so `run()` never
returns with a fit in flight; once a fold of a trial fails, its folds still waiting for a slot skip their fits. The
fold masks (`foldMasks`) and the held out targets are built once per search. Abandon (a time limit only): once a
trial has completed (an equal split: once a trial of its own candidate has), a trial whose first two folds forecast
`elapsed + forecast` past the deadline (`budgetMs`; an equal split: its candidate's share end) stops (`abandoned`), where `forecast = fitMs / 2 * rest / min(parallelism, rest)` (`fitMs`: the
sum of the first two fits' times, `rest`: the other folds, fitted up to the parallelism at once; other trials' fits
sharing the slots are not counted). Pruning (as `ml.tune`'s median pruner), per candidate: trial `n` of a candidate
(`Trial.number`, the candidate's own count; 0 is its first trial, never pruned) is judged only against the
candidate's trials numbered below `n` that passed their first folds: each trial publishes `early[candidate][n]`, a promise of its first
`PRUNE_AFTER_FOLDS` (2) fold scores once it goes on to its other folds, or undefined when it was pruned, abandoned or
failed there (resolved in `finally`, so it always settles), and keeps the passed scores in `passedScores`; from
trial 5 on a trial waits only for the `early` of the earlier trials still in flight (`inFlight`; not for them to
complete), then reads the passed ones' scores from `passedScores`, and with at least `PRUNE_MIN_TRIALS` (5) of them passed, a trial whose
mean of its first two fold scores (signed by the direction) is below their median is `pruned`. So the prune decisions
do not depend on the finish order, and a parallel search gives the same trials, states and leaderboard as a sequential
one; the 30-trial iris test runs in about 1160 ms one
fit at a time and 480 ms with four. With no folds left after the first ones (a hold out, or 2 folds) nothing is
pruned. A complete trial's `score` is the metric of the pooled out-of-fold predictions (as
`trainModel`'s Validation, with the out-of-fold probabilities for `auc`, `logLoss`, `brier`, passed to `metricsOf`
only for a metric of `SCORE_METRIC_IDS`; with a hold out, the held
out rows only, the TS metrics skipping the nulls); `foldScores` are the per-fold values (one with a hold out). Both
score the labels `replayPostprocessing(prediction, request.prepared.options, probabilities)` gives, so with Predict
probability a trial is scored at the form's threshold (or the most probable class); the winner's training then
optimizes the threshold again through its prepared options' `thresholdMetric` (absent after a hand edit or an API
`threshold`, see "Training"). A
metric the method cannot give (`auc`, `logLoss` or `brier` without probabilities) fails the trial (`The metric <label> needs class
probabilities; <Method> gives none.`), and so does any error of a fit (`failed`, with `error`). Stops: `cancelled`
(`progress.canceled`, read before every fit: fits in flight finish, nothing new starts, a cancel between fits marks
the trial `abandoned`), `budget` (checked before every launch), `trials` (`maxTrials` trials launched, whatever their
state: complete, pruned, failed or abandoned, so the candidates' trials never add up to more and parallel and
sequential runs launch the same trials), `failed` (`MAX_FAILED_WITHOUT_COMPLETE` (10)
failed trials while none has completed; launches are capped meanwhile, so such a search has exactly 10 trials; not
for an equal split, where the same count of one candidate's own failures ends its share, and a split where every
share ended without a complete trial stops `failed`) and `exhausted`. Trials are kept in launch order;
`progress.update(percent of the time, or of the trials settled in this run, text)` follows every launch and every
settled trial (counts, not a pass over the trials), at most once per `REPORT_MS` (250 ms; one within it is sent when
it ends), and once more when the last trial settled. The text is short so the task bar never cuts it: `Finding best
model` (`mode: 'best'`) or `Tuning <Method>` (the candidate's `engine.name`), then in parentheses, with a trial limit,
`settled/maxTrials` (this run's finished trials, as the bar's share, so it moves until the last running trial
settles), with a time limit `N s left` (whole seconds, under a minute) or `N min left` (rounded up), and once the time
is up while trials still run `finishing N trials` (`finishing 1 trial`; launched minus settled, falling as they
settle); no score and no mark of a continued search. The first update replaces the indicator's title (`searchTitle`: `Tuning <Method>` or
`Finding best model`, the executor's action too; `Continuing: …` set by the view).

**Continuing.** `run(plan, progress, previous?)` continues `previous` (an outcome of a plan `canContinue` accepts):
its trials come first in `trials`, `elapsedMs` adds up, and the limit and the failed-trials count
apply to the new trials only, while `completed` (for the abandon rule) counts all. The
outcome's `resume` (`ExecutorState`) is what the executor needs for that, per candidate: `drawn` (the points taken
from its stream, duplicates too, so a continued stream goes on where it stopped), `exhausted`, and `passed` (each
trial's first fold scores when it passed them, else null: the pruning's `passedScores`); with
successive halving also `halving` (an equal split keeps nothing more: a continued one splits its new limit equally
again over the candidates not exhausted). The tried keys and each candidate's trial count come from the trials. So a
halving or Tune search
continued after N trials with a cap of M launches the same trials, states and points as one run with a cap of N + M
(a trial abandoned at the end leaves its point tried and its halving slot free).

**Leaders and the choice.** `leadersOf` applies the one-standard-error rule within each candidate: among its complete
trials whose score is within one SE of its best trial's (`se` = the sample standard deviation of `foldScores` over
`sqrt(folds)`), the smallest `simplicityOf` its point (the distance from each `simpler` end, 0..1 per dimension, in log
space for a log dimension, index / (n - 1) for a categorical `first`; dimensions without one count 0), then the
earlier trial. That trial is the leader (its `hyperparameters`, `score`, `se`, `foldScores`; `trials` counts all of
the candidate's, pruned and failed ones too); leaders best first. `chooseLeader` takes, across the leaders, the
first by `isRankedBefore`: the best `score` at three decimals (`roundTo3`; the highest, the lowest for a minimized
metric), a tie by the method's name in code-unit order (capitals first; `isKeyBefore`, the order the Leaderboard and
Compared models sort by through `compareRanked`, so the chosen one is the Leaderboard's first row) and marks it
`chosen`; the SE plays no part across methods; Find then chooses again among the trained
found models by their own numbers (`trainFinalists`, see "Found models and Best model search"); with one candidate (Tune)
its leader, the one-SE rule's within the method, is chosen. A continued search chooses again over all its trials. `searchRecordFrom` makes the `SearchRecord` saved with the run and the model (`search`, see "JSON column
shapes"); for Tune it keeps `space: {searched, pinned}` (the candidate's dimensions as searched and its pinned
settings). `searchRecordOf` narrows a stored value (undefined for anything malformed; a malformed `space` alone is
dropped, as is a missing one). `tuneSearchPlan(request, engine, start, choice, seed, space?)` gives Tune's
`PlannedSearch {plan, holdOut?}` (`holdOutSplit`, `searchPlanOf('tune', ...)` with `tuneCandidate`) and
`bestSearchPlan(request, candidates, choice, seed)` Find best model's; `tuneSearch(request, engine, start, choice,
seed, progress, executor, space?)` and `bestSearch(request, candidates, choice, seed, progress, executor)` run them
(`runSearch`) for the view and the API and make the record; `failedSearchMessage` gives `No trial completed: <the
first failed trial's error>` when a trial failed. Both return a `SearchResult {plan, holdOut?, outcome, leaders,
chosen?, record, state}`; `state` (`SearchState {plan, holdOut?, outcome, fingerprint}`, in memory: the plan holds
the columns) is what continuing needs. `canContinue(previous, plan)` (pure) accepts a plan of the same mode, strategy, seed,
metric and validation, the same candidates in order (each its engine name, space, pinned names and its start's values
outside the space: Tune's searched values may differ, as the form shows the last winner) and the same search rows
(`requestFingerprint`: the selection's feature and target names, the prepared columns' and target's
`datasetFingerprint` hash, the row count and the prepared options); the limit (its kind too), `topK` and the
parallelism may differ. `continueSearch(previous, planned, progress, executor)` refuses another plan (`The search
cannot be continued: the data, the validation or the search settings changed.`) and runs `planned` on top of
`previous.outcome`: the leaders, the choice and the record over all trials, the record's `budgetSeconds` and
`maxTrials` each the sum of the runs' of that kind (so are the state's `plan.budgetMs` and `plan.maxTrials`; a record
of runs of both kinds holds both), `trials`, `completed`, `pruned`, `failed` and `elapsedMs` cumulative.
`Forge:trainModel` does not continue searches.

**Find best model.** The candidates: `searchableEngines(applicable, discovery)` keeps the browser methods of a check
(`!isServerEngine`) sorted by `costRankOf` (the place in `COST_RANK`, from Linear Regression to RealMLP, the cost order
of fitting; an unknown method after it in discovery order); `quickEngines(engines, columns, target)` asks each
`retrainsLive` at once and, for a classifier, drops a method whose probabilities are a train input (`probabilityInput`:
SVM; `isQuickMethod(isLive, probabilities, isClassification)`), as its fits with them are several times slower; at a
time limit of `QUICK_BUDGET_SECONDS` (60) or less, or with a trial limit, the default methods are the quick ones, above
it every searchable one. Independent of the limit, `isUncheckedByDefault(name, rowCount)` leaves SVM out of the
defaults on a table of more than `SVM_DEFAULT_MAX_ROWS` (1000) rows, any task: the table's own row count (known before any
check, the same in the view and the API), in `FindSettings.defaultCheck` (the view's `createForm` passes
`table.rowCount` through `FindSettings.setRowCount`) and in `autoEngines` (without `methods`); a user's check or a
named method still searches it.
`bestCandidates(engines, discovery)` gives each method its full space (`searchSpaceOf`; a
malformed one becomes `note` and the method is tried with its defaults only), `start` = its defaults with the
probability input on (`withProbabilityInput`; the input is outside the visible space, so every
drawn point keeps it) and `costRank`, cheapest first; no method throws `No method can take part in the search. Check
the features and the target.` `bestSearch(request, candidates, choice, seed, progress, executor)` is `tuneSearch`'s
sibling with `searchPlanOf('best', ...)` (`topK` = `choice.topK ?? TOP_K`, 3). With `strategy: 'equal'` the
executor runs the candidates not exhausted one after another in plan (cost) order, each from its first point (its
defaults when inside its space): with `maxTrials`, a quota set when the candidate starts, `ceil((cap - launched) /
(candidates left))` (so the remainder goes to the first ones, and the sum reaches the cap while any candidate has
points: `trials` stops it); with `budgetMs`, a share that starts when the candidate does and lasts `(budgetMs -
elapsed) / (candidates left)`; so trials or time a candidate leaves unused (exhausted, finished, failed) go to the
ones after it, and a trial of it forecast past its share end is abandoned (never its candidate's first
complete one). A share also ends after `MAX_FAILED_WITHOUT_COMPLETE` own failures without a complete trial; the next
share starts only once the current candidate's trials settled (`nextTrial` returns null meanwhile, a wait). With
`strategy: 'halving'` the executor runs successive halving
(`Halving {round, pool, given, eliminated, finalists?, next}`, part of `resume`): round `r` gives each candidate of
the pool `2^r` trials, round 0 (the pool: every candidate in the plan's cost order) one each, its first point;
`nextTrial` serves the pool member with the fewest trials of the round below the quota (ties in pool order, so a
round goes round-robin), each its next untried point from its own stream (`drawOf` over its state: `trialPoints`, the
tried keys, its own counter); `given` counts a member's trials of the round (an abandoned one gives its slot back).
Once every member has its quota or is exhausted, nothing (`null`, the loop awaits a running trial) until the round's
trials have settled (`pending`); then `closeRound` ranks the pool members that have a non-empty space, are not
exhausted and have a complete trial by their best complete score so far (ties by index), keeps `min(n, max(topK,
ceil(n / 2)))` of them as the next round's pool, best first, records the round in `eliminated` for the others and
starts the next round. A member without a space (it gets its one start), exhausted, or without a complete trial (all
failed) leaves without being ranked or eliminated. A pool of `topK` or fewer becomes `finalists`, tuned in turn from
`next` as before (a candidate whose stream is exhausted leaving the cycle). A null while a round's trial is in flight
is a wait, never exhaustion (the loop stops with `exhausted` only when nothing runs). One candidate (Tune) draws in
turn and never waits. The budget, the abandon rule (every trial, round 0's too, once any trial completed), `maxTrials`
(the trials of all methods launched) and `MAX_FAILED_WITHOUT_COMPLETE` are global and stop the search in any round;
the choice is then made over the leaders as always. The trials are scored at the prepared request's threshold as
Tune's; the needs-probabilities failure names the trial's method. The order inside a round is fixed, a round is
closed only after all its trials settled and each candidate draws and prunes on its own, so a parallel search gives
the trials and leaderboard of a sequential one. The record's `methods` (`best` only, `candidateOutcomes(plan,
outcome)`): per candidate in cost order `{method, trials, outcome, note?, eliminatedRound?}`, `complete` when one of
its trials completed, `failed` when none did and one failed (`note` its first error), `abandoned` when its trials were
abandoned or pruned only, `unstarted` without a trial; a malformed-space note is kept otherwise; `eliminatedRound` the
round it was eliminated after (from `resume.halving.eliminated`), absent for a finalist or a candidate that left
otherwise; `searchRecordOf` drops a malformed `methods` list alone.

**Settings and Search options.** `fillMethod` builds a `TuneSettings` (`ui/tune-settings.ts`, `form.tune`) per method
over the method's own hyperparameter inputs. **Settings** is a `ui.input.radio` (`forge-inline-radio`; Manual / Auto-tune,
Manual by default; a change shows the mode's layout, saves, and calls the view's `onChanged(true)`: `applyRules`,
`showActions` and `updateControls`; a change the user makes also calls `onModeChosen`, the view's `requestCheck()`,
which drops `lastTraining`: in Auto-tune the results show the hint `Click Tune to search the settings of <Method> on
this data and train the best.` with the heading's `<Method>` `Not tuned yet` at once (under Auto and in Auto-tune
`requestCheck` shows the idle hint itself, not after the check's delay), nothing trains on a change, Save and "+" are disabled;
back in Manual the check trains as usual. A programmatic switch to Manual (`setManual`: `restoreRun`, a winner) runs
under `isSettingMode` and requests no check. Choosing Auto-tune also closes its Search options). The radio's options
(`forge-tune-icons`) hold the reset button (`resetButton`, a native `button` with `fa-undo`, shown in Manual) and the
⚙ (`gear`, shown in Auto-tune); there is no status line under Settings. The settings' status (`status`, which a run
records as `settingsStatus`) is computed from the values: the view's `lastTuned` of the method (the values a tune set
with its `TuneContext`, the table, the target's name, its task and the features' names, and `isFound` for Find best
model's, in memory like `hyperparameterValues`) when the host's `context()` is the same (`isSameContext`: the table by
`dart`, the target by name, the task, the features as a set of names; the preparation and the validation are not part of it) ->
`Auto-tuned`, unless the values are the method's defaults (`isDefault`, their text kept from the constructor) and a
Tune set them; else the defaults -> `Default`, else `Customized`, the values compared as text over every setting.
The reset button follows `isDefault` (`updateReset`: its `aria-disabled` and label, the same as its tooltip:
`<Method> settings are already default` / `Reset <Method> settings to defaults`). Reset sets each own input to its
default at once under `isResetting` (the settings' own error pass runs once at the end), so the usual change flow
(check, live retrain) follows. A method without a space (`noSpaceReason`: `<Method> declares no search space.`, or the malformed
space's error) has its Auto-tune option (`autoItem`, found once) disabled with that tooltip, at construction and on
every `setLocked` (the lock owns the mode: `mode.enabled` re-enables its options); the Settings label and the other options share `How the settings
are chosen: by hand or by a search on this data`. A method without settings (no hyperparameter inputs: Naive Bayes)
lays out no Settings row at all (no radio, reset or ⚙) and is always Manual (`load` refuses a stored Auto-tune
for it), so its Train shows as for any method. Both layouts are built once in the constructor (the radio, the own
inputs, and the Search options block with one `forge-tune-cell` per row: Metric, Limit, Max time
and Max trials first, then the settings' rows in the method's order); a mode switch only shows Manual's own inputs
or Auto-tune's ⚙ and, while expanded, its block (`showMode`, `ui.setDisplay`). **Tune** is the view's, in the action row (see the view section).
**The ⚙** (`TuneSettings.searchOptions(grid, showText, items)`, shared with `FindSettings`): a 30 px `forge-tune-icon
forge-search-gear` button around `ui.icons.settings`, `aria-controls` the block and `aria-expanded`, shows or hides
the block (`forge-search-options forge-tune-auto`: an `h3` **Search options**, `forge-search-heading`, then the grid);
collapsed at
first and each time Auto-tune (or Auto) is chosen, opened by an error (`updateErrors`); the state is not saved. Its
tooltip (the same text, one line, is its `aria-label`) reads `showText` while the block is hidden (Tune's `Click to
show the options of the search for the best settings of <Method>.`, its method's name, as a `TuneSettings` is built
per method; Find's `Click to show the options of the search for the best model.`), else `Click to hide the search
options.`; `refresh()` (after every change and every show / hide) gives it
`forge-search-customized` (`--blue-1`) and a second tooltip line `Changed: <items>` while `customizedItems()` lists
anything (`Metric: <label>` against the task's default, `LimitInputs.changes()`: `Max time: N min` / `Max trials: N`
against the block's defaults, then per setting `<Caption>: pinned`, `<Caption>: a, b` for fewer choices or
`<Caption>: from–to` for a changed range), joined by `; `. The
radios' editor drops the padding the platform gives it for its options (the reset button or the ⚙ follows the radios
in the row), so Auto-tune stays on the radios' line, and the ⚙ takes the reset's place.

**The Search options block is plain DOM, by the user's decision** (2026-11-04): platform inputs there were laid out
wrongly by the platform form (it measures every `ui-input-root` for its label width and its switch to labels above the
inputs, and nested inputs broke both), so the block follows the reference prototype
with native controls in its own CSS grid (`forge-tune-grid`: the label column, then `minmax(0, 1fr)`, so nothing
overflows at any width). The label column is the form's: `TuneSettings.alignLabels` copies the width the platform
gave the Settings label (`captionLabel`, followed by `ui.onSizeChanged`; Find best model's block follows **Method**'s)
into `--forge-tune-label`, with the labels' 8 px gap. The ⚙ block (`searchOptions`) and the Metric row (`metricRow`,
`setMetrics`) are static builders that `FindSettings` shares, and so are the limit rows (`LimitInputs`,
`ui/limit-inputs.ts`): **Limit** (`ui.input.radio`, `Time` / `Trials`, `forge-inline-radio`), then **Max time**
(`ui.input.int` in whole minutes, `min: 1`, `max: 60`, `nullable: false`, `step: 1`, `showPlusMinus`,
`addPostfix('min')`, the platform's unit) or **Max trials** (`ui.input.int`, `min: 1`, `max: 10000`, `nullable:
false`, `showPlusMinus: false`, since a range would add the clicker); the platform validates both (an integer, the range, not
empty: `'abc' is not an integer.`, `Value must be greater than 1`, `Value must be less than 60`, `Can't be empty`), marks
an invalid editor `d4-invalid` (a red underline) and shows its messages in the input's tooltip under its description
(`tooltipText`; a `ui.tooltip.bind` on the editor would hide them). Find's own rule is one `addValidator` on Max
trials, run only on a count in range; these platform inputs (and Find's Candidates) sit in grid cells with
`forge-tune-input`: their own labels hidden, the caption a `forge-tune-label` in the grid's label column
(`LimitInputs.row`), an int editor as wide as its cell (ui.css caps it at 150 px) and at the bottom of the 30 px row
(`align-self: flex-end`): ui.css puts the options (clicker and unit) there, each with its own underline, so the
editor at the top drew a second line 2 px above theirs. The platform form sets its label width a while after such an input shows, so a test
that measures the labels waits for them to settle; when the
platform switches the form to `ui-form-condensed` (a form narrower than its labels and widest input: the Train form at
400 px sits near that line, so a resize such as opening Search options can switch it), the grid puts its labels above
the fields too. Every input of a row shows the
setting's Manual tooltip, `bindSetting` of its `settingTextOf` (computed once per row from its `Property.description` and the method's `train` function; nothing without a description): the label, the range fields, the
pinned / fixed value, the choices button and its checkboxes. A pin's tooltip is `Fix this value: the search does not
change it`, a pinned one's `Search this setting in its range` (its `aria-label` keeps the state; a fixed one
`<Caption>: Fixed, can’t be tuned`); the Metric label and select carry the `searchMetric` term and each Metric option
its metric's term as its `title` (`setMetrics` → `describeOptions`), Limit (label and options) the `searchLimit`
term, Max time (label and field) `maxTime`, Max trials `maxTrials`. What
the user sees ends on one vertical line, the block's right edge: the reset, ⚙ and pin glyphs (their 30 px buttons put
the glyph at the right, `justify-content: flex-end`, the hit area extending left), the selects' underlines with their
chevrons. The fields, selects and choices button
share `forge-tune-control` (the underline, focus, `aria-invalid` and disabled rules, scoped to the grid so they beat
the platform's `select.ui-input-editor`). The selects are `ui-input-editor`s with the platform choice input's chevron
and no focus frame; focused, they underline in `--blue-1`. The chevron rule (`url('/images/chevron.svg')`) is in
`css/forge-platform-images.css`, listed in `package.json` `sources`: the platform loads it with the package, unbundled,
so the path stays the platform's (the bundled `forge.css` would have the build resolve it). `togglePin` swaps only its
row's slot and pin state, and hides the tooltip first: the pin's tooltip text changes with the click, and a hovered
element that leaves the document gets no `mouseleave` (the stale `Rate` over Max Depth). Per setting in
the train order (`TuneRow`, `row(name)`): a label, then on one line (`forge-tune-row`) the value and the pin, and the
error line (`forge-tune-err`, `role="alert"`) under them. A tuned numeric setting is its range: two text fields
(`forge-tune-field`, `from` / `to`, `aria-label` `<Caption> from` / `to`) around a dash; a tuned categorical one a
`forge-tune-select`-looking button listing the checked choices that opens a list of checkboxes (`choices`; closed by a
click outside or Escape); a pinned one, or one outside the space, its own value (`value`: a native `select` for a
choice setting, a checkbox for a yes/no, a field otherwise) kept in step with the setting's input both ways
(`own.stringValue` as typed, then `own.validate()`; `own.onChanged` writes it back), so its value is the setting's.
Each line ends with its pin, a native `button` (`forge-tune-icon forge-tune-pin`, `fa-thumbtack`: `fal` `--grey-4`
when tuned, `fas` `--blue-1` with `forge-tune-pinned` when pinned, `fas` `--grey-3` and `aria-disabled` outside the
space; `aria-pressed`, `aria-label` `<Caption>: will be tuned` / `<Caption>: pinned,
excluded from tuning` / `<Caption>: Fixed, can’t be tuned`). Before them, first in the grid, **Metric** (a native `select` of the
task's `SEARCH_METRICS`, values the metric ids, set by `setTask` from `applyRules`; the chosen one kept while it
applies, else the stored one, else the default) and the limit rows (`limit`; only the input Limit chooses is
shown; both are validated, only the shown one counts). The colours are the platform tokens (`--text-color`, `--text-color-light`,
`--grey-1..5`, `--blue-1`, `--red-3`), 13 / 12 px. `updateErrors` (after every change, in Auto-tune only; entering
Auto-tune runs it) writes each row's problem (`rowProblem`: the tuned range by `rangeProblem`, `Choose at least one`,
or a pinned / fixed value's own `validity`; none for a setting the method ignores), keeps it on the row, validates
the limit (`LimitInputs.validate`: `validate()` of both inputs, the shown one's result; `problem()` is the shown
input's first `validationResults` message captioned, `Max trials: Value must be greater than 1`), marks the fields
`aria-invalid`, and opens the grid on a problem. `setInactive` (one set, from
`applyRules`, which the view's `activeHyperparameters` reads too through `isActive`) disables the value controls of a
setting the method ignores, so it is not checked; `setLocked` disables every control and the mode. In Auto-tune
`applyRules` evaluates the rules with the tuned settings free and the target's task. `TuneSettings` reads
`visibleHyperparametersOf(engine)`, so SVM's hidden `probability` neither shows nor makes it read `Customized`.
The view's `applyRules` runs only when the values, the task, the mode or the pins change (`onChanged(affectsRules)`),
not on a range, the choices, Metric or the limit, and sets an input's `enabled` only when it differs; the rules are read
once per method (`fillMethod`). `problem()` is the Tune part of `tuneBlocker`, from the rows' problems as
`updateErrors` left them: `Fix the highlighted range`, `All settings are fixed` (no tuned setting the method uses),
the limit's (`Max time: <problem>` / `Max trials: <problem>`). `choice()` is the `SearchChoice` (metric, the one limit:
`budgetSeconds` = the minutes · 60 or `maxTrials`, `space` = pins and ranges). Everything but the values is kept after
every change in the view's `searchStore` (`SearchStore`, a `Map` the view owns: the search options live while the
view is open, a new Train view starts from the defaults; key = method name, the record
`{mode, pinned, ranges, metric, limit, minutes, trials}`, an invalid value kept as its default), so a method chosen
again gets its options back; `TuneSettings.load` checks each item (a pin or a range of a setting no longer in the space, a range `rangeProblem`
refuses, a choice subset that is empty, a mode the method cannot have) and falls back to its default;
`LimitInputs.load` reads the limit: the kind (`Time` or `Trials` as stored; an old record's `seconds` is `Time`; else
the default, `Trials`), the minutes (1..60) or else an old record's `seconds` as whole minutes rounded up and clamped to
1..60, the trials (1..10000), else the defaults (Trials, 1 min, 50 trials; Find best model's 100); a metric of the other task falls back in `setTask`.

**In the view.** The **Tune** button (a `ui.bigButton` in the action row, shown in Auto-tune only;
`startSearch('tune', form.tune.choice())`, gated by `tuneBlocker`: the
selection's problem, a training, `noSpaceReason`, or `TuneSettings.problem()`; a trained selection can be tuned; its
tooltip `searchTooltip('tune')`: `Find the best settings`, or `Continue the search: <N> trials so far` while a kept
search would be continued). `startSearch(mode, choice)` runs through the view's `TrainingQueue` like a training (it counts in `activeTrainings`, so **Train**,
**Save** and `aria-busy` behave as during one; `SHOWN_RUN` goes with the hint), on the selection as the form has it
(`searchSelection`: Predict probability and its threshold included) and the form's missing-values setting: `prepareTraining`, the `datasetFingerprint` of all its rows,
the search with the queue's progress (`Tuning <Method>`, cancelable, closed in a `finally` before the winner's
training starts). **Continuing.** The view keeps the last `SearchState` of each mode (`searches`, keyed by
`searchKey`: `best`, or `tune <Method>`; in memory, as the plan holds the columns; a Table change clears it) with the
`searchInputs` it ran on (JSON of the target, the task, the feature names, the preparation steps with the threshold and its
metric, as `requestFingerprint` keeps them in the options, `selectedMissingValues`, the validation, the seed, the
metric, the strategy, the checked methods, Tune's space and the values of the settings not tuned; not the limit), so
the tooltip promises a continuation only for a search `canContinue` accepts (a Predict-probability threshold moved by
the winner's training starts the next search afresh). `startSearch` starts nothing while `tuneBlocker` / `findBlocker`
holds (an invalid limit included), whatever `choice` it is given. `keptSearch` gives the state while the inputs are the
same; the run plans the search once (`tuneSearchPlan` / `bestSearchPlan`) and calls `continueSearch` when
`canContinue(state, plan)`, the progress then reading `Continuing: <title>`, else `runPlanned` starts it afresh. Either way the result's `state` replaces the kept one for its key. The leaders, the trials
and the record are cumulative (the record's limits the sums), so the **Leaderboard** shows them all. The split seed is the form's **Split seed**. Until the search and the winner's training end, the
form is locked: `lockForm()` keeps each form input's `enabled` (Table, Target, Features, the Preparation and
Validation inputs, Method and the hyperparameters) in `locked` and disables it, and `TuneSettings.setLocked(true)`
disables Settings and every Search options control (`controls`: the reset button, the fields,
choices, values and pins, Metric; and the limit's inputs; the ⚙, in Settings' options (Method's under Auto), is locked
with that input) until
`setLocked(false)` (`fillMethod` under the lock locks the new settings too), **Train** and **Tune** wait as during a
training, `restoreRun` (the **Training runs** and Compared models row clicks) sets nothing, and `applyRules` under
the lock records a rebuilt input's state (`setWinner`) instead of enabling it; `unlockForm()` in the `finally` gives
every input its state back and applies the rules again, whatever the end (completed, failed, cancelled, an error).
Cancel stays in the task bar. `train()` (the **Train** button) takes the same lock around its `startTraining(false)`
and gives it back in its `finally`; a live retrain (`startTraining(true)`) does not lock the form. Locks never nest:
both callers start only while nothing trains (`isTraining`, `tuneBlocker`). Then (Find: see "Found models and
Best model search" below for a search with a chosen leader) without a chosen leader the warning `No trial completed: <error>` when a trial
failed, else `No trial completed.`, and the hint (`idleHint`; Find: `showBefore()`); else `setWinner` (`setMethod`: the method's values set to the chosen ones,
the inputs rebuilt by `fillMethod` and **Settings** to Manual; **Method** set under `isSettingMethod`; the form
inputs it rebuilds or re-sets fire nothing, because an equal value is never set, and the impute inputs `setKeeps(true)`
hides go back to their defaults silently), **Missing values** set to the search selection's
(`preparation.restoreMissingValues(selectedMissingValues(selection))`, silent), so no check runs and the
winner's training is the last one and `lastTraining`; `lastTuned` of the method = the form's values with the search's table, target and features (Compared models
then names the settings `Auto-tuned`), the balloon (`Optimal settings for <Method> found.` or
`Search cancelled; the best so far is trained.`) and `startTraining(false, {selection, prepare})` (a
`TrainingOverride`, built by `searchWinner`, as the restore of a winner's row: `prepare` resolves to `{request, fingerprint}` and runs inside the queue, so a reproduction's
preparation is cancelled and superseded as a training's): the
override skips `prepareTraining`, records the fingerprint of all the selection's rows (as the API) and trains the search request with the chosen hyperparameters, `holdOut` and `search`, with the
search's seed and split, so the model's Validation equals the leader's score. `trainModel` measures `metrics.test` on
the hold out and returns `search`; the run record, the `SessionRun` (`Found by Tune: <N> trials` in the Training runs Method
tooltip), the Performance bullets and the saved model carry it. The results pane has no bottom block: `ResultsPane`
lays out the result rows only (`layout()` after they change).

**Found models and Best model search** (Find best model). The queue job of a Find runs the search through a
`FindProgress` (`training/find-progress.ts`; `TrainView.findPhase` reads its phase), throws `ForgeError('Search
cancelled.')` when the loop is cancelled (so the queue gives `cancelled`, whether the search found a leader or not),
and with a chosen leader calls `trainFinalists(search, find.finalists)` (`training/finalists.ts`) in the same job, then
checks the cancel again. `trainFinalists` trains each method's leader (`leaderEngine`, `searchedRequest`: the search
rows, the leader's settings, the hold out as Test, `keepsValidationCurves` for two classes) one by one, reporting the order
(`start`) and each one's share done (`step`); a failed one is kept with its error (`failed`) and the others go on, a
cancel rethrows. It orders the found models by their own
validation value of the search metric (`compareRanked`: at three decimals, ties by the method's name), keeps each
one's `se` (the standard error of the metric over its folds, `foldMetricsOf` of its `keptValidationOf`, for the
Leaderboard's SE), marks the first `chosen` in a copy of the record and computes each one's `chart` (`chartOf`: ROC curves for two classes, the sorted absolute errors for a regression,
`classBreakdown` for more classes) and, for a regression, the mean model's errors (`meanErrors`). These numbers are
computed once here and only read afterwards: Compared models, Best model search, Performance and the balloon show the
recorded runs' values, the same on every click. A cancel in either phase shows only the warning `Search cancelled.`
and `showBefore()` (the last training at the form's cut, or the hint); nothing is recorded and Compared models stay as
they were; the search state is kept for a continuation. A completed Find's `showFinalists` records each found model as
a completed `Auto-tuned` run (`completeRun(..., makeCurrent = false)`, the winner last, so it is the newest Training
runs row), sets the form to the winner (`setWinner`, the search's missing values), `lastTuned` of each found method
(`isFound`), stores the `FoundSearch` (kept for one found model too) in `TrainView.foundSearches` under its
`dataKey`, sets the view's `dataKey` to it and calls `modelCards.showFound(runs, dataKey)`: every found model, the
winner too, goes straight into **Compared models**. The `FoundSearch` keeps its plan without the request
(`FoundPlan`: the candidates, the metric, the strategy and the validation), so the kept searches of other data hold
no prepared columns. Only a Find with a found model replaces the previous Find's on the same data
(`modelCards.clearFound()` right before, then `showFound` replaces the `rowEntries` with `isFound` and that
`searchKey`; other searches' found rows stay, hidden); the rows added with "+" stay, and a found model a "+" row
already has (`isSameModel`) is not listed again. The rows are
ranked by Rank by's validation value like the others, Score that value; a found row differs only by its Model tooltip's line
`Found by the best model search`. "+" on a found row (the current model; its tooltip is then `Keep the model in the
comparison: the next best model search will not replace it`) moves it to the "+" rows (`pin`): the next Find keeps it,
and the line and the row's name stay. The group expands at each Find. Then the winner is made current. The winner's training is kept
with `keep`, the others' with `keep(..., {evicts: false})` sharing the winner's columns (`keepTraining`'s
`sharedColumns`), all uncounted while they are shown found rows (`ModelCards.isCounted`; `isProtected` holds for
them, so none goes while the search is shown); a row the next Find on the same data drops is released, but the
current model, which counts again (`refit`); a row hidden by a change of the searched data counts and may be evicted.
One found
model shows no Best model search. A Find without a found model (no leader, or every found model failed) reports its
error (the first failure) and, as a cancel does, `showBefore()`: the last search's rows and Best model search stay. The
winner is shown with the balloon `Best model: <Method> (<Metric>
<value>): <Quality>.`. A found model's row click restores its run: a kept model shows at once, else `retrainFound`
trains it again as Find did (`reproducedSearch`), records nothing and keeps it under `modelCards` (uncounted while it
is a found row); at its recorded cut `recut` shows the run's recorded metrics, so Performance, the
heading and the verdict read the numbers Find recorded. The Leaderboard's and the heat map's current row follows the
current run (`TrainView.foundShown`) only while the form's cut is the recorded one (`SearchResults.isRecordedCut`).
The searches are kept per data: `foundSearches` by `TrainView.searchDataKey(selection)`, the JSON of the
target, the task, the feature names sorted (a set), the preparation steps without the cut (Predict probability, the
threshold and its metric), the missing values as Find takes them (`searchMissingValues`), the validation and the
seed; a change of the method, its settings or the cut keeps the data. `TrainView.foundSearch` is a getter, the search
of the form's `dataKey`. Every `requestCheck` calls `followSearchedData()`: with a search kept and the form's
`searchDataKey` changed, it sets `dataKey`, `modelCards.setSearchKey(key)` (the found rows of that data show, the
others hide with their checks and count in the kept models, `refit`) and refreshes the panes, so Best model search
follows the data; then, only under Auto and while the winner (`models[0]`) still has a row (`modelCards.rowRuns`:
found, or kept with "+"), it restores the winner (`restoreRun`) in a microtask (the input's own change event is
firing), unless the data changed again, Auto was left or the form is locked: a kept winner shows at once, a released
one trains again (`pendingRestore` -> `retrainFound`), nothing recorded. Choosing Auto on the same data is no change
of data, so it restores nothing (`Already searched` and **Find** stay). Found rows removed by hand never come back. A
Table change (`createForm`) and `detach` forget every search (`forgetFound`: `foundSearches`, `dataKey`,
`setSearchKey(undefined)`; the rows went with `modelCards.clear()`, their models and validations released); a cancel
or a Find without a model changes nothing. The "+" rows stay in every case but the Table change.
`pruneValidations` keeps the validations of every row, hidden ones too (`rowRuns`), and of the current run.

**One task for Find.** The task bar shows `Finding best model (<n>%)` from start to end, never a separate training
phase or a time left: the found models' training time is too uneven to estimate. `FindProgress` maps the search's own
percent (of its Time limit or its trials) to 0-90% of the bar and its text away, then gives each found model an equal
part of the last 10%, advanced by its `step` share; the bar never moves back. The search's Time limit still covers
the search only.

The context pane **Best model search** (`TrainPanes`, before Training runs, shown while `TrainView.foundSearch` has two found models or more) is
built anew at each render by `SearchResults` (`ui/search-results.ts`) as a nested `ui.accordion`: the chart pane
(`ROC curves` for two classes, `REC curves` for a regression, `<Cell metric> by class` for more classes: `cellLabelOf` of the breakdown's cell metric, `Recall` for the accuracies
and MCC) and
`Leaderboard`; the chart pane starts open, the Leaderboard folded (`TrainPanes.leaderboardPane`). Each header has a
tooltip (`bindHeaderTooltip`, as the other Train panes), a term block without value lines: the group the
`bestModelSearch` term; the chart the term of `SearchResults.chartTermOf` (`rocCurve`, `recCurve` or `classHeatMap`);
the Leaderboard the `leaderboard` term. The accordion's key
(`forge.train.search-results`) keeps the panes as the user left them, across refills, renders and Finds; its grid is
built folded too, so the hover link works either way. The chart mechanics live in `ui/model-charts.ts`, shared with
the comparison on the main view: `CurvesChart<K>` (the curves' plot, keyed here by the found model's run: colours and
category order, the anchor rows' filter, `fade`, `showOnly`, the optional leader's emphasis (the comparison's Rank by
leader and, here, the search's winner: `emphasizedKey`, below), the chart's own hover by `followHover`, and the statics
`addMeanModel`, `curveLabel` and the frame builders `rocFrame` (with the dashed baseline) and `recFrame` (with the two
anchor rows and, here, `At this tolerance`)), `heatMapFrame` (the per-class frame, its class order and the class
columns' tooltips; `schemeOf`, `scaleNote`) and `narrowHeader`; `SearchResults` builds the curves, the labels and the
search's own tooltips. The ROC and REC charts are scatter plots over one frame (`colorColumnName` Model, `linesOrderColumnName`
Order: one line per model, the categorical colours) in the Results ROC Curve's look (`CURVE_LOOK` of
`ui/results-viewers.ts`, shared with `curvePanel`: lines of width 3, 1.5 under a leader, each point a one-pixel dot, here by `markerType` dot (a comparison with a labels-only point uses circles, see
"Train view: the comparison"); a hover fades the other
curves to an opaque mix with white (`CurvesChart.faded`, `FADED` of the colour): the plot draws a dot opaque whatever
its alpha, and translucent points of a dense curve add up to the full colour), on the columns' own ranges (no `xMin`/`xMax`: a custom range keeps the axis range sliders shown; with
`zoomAndFilter: 'no action'` a filter does not move the axes; the REC frame ends with two anchor rows, (0, 0) and
(the axis end, 100), so its Y axis runs 0-100: they carry the first model's label (no legend entry) and stay filtered
out, by `filter.init` and an `onRowsFiltering` handler, so they are never drawn, hovered or counted by `showOnly`),
labels `<Method> (AUC x)` / `<Method> (MAE x)` (`CurvesChart.curveLabel`; the REC
row tooltip lists `<Method> (x%)` at its tolerance). Both legends sit in the plot's bottom-right corner
(`legendPosition: 'RightBottom'`, the user's requests of 2026-12-11 for ROC and of 2026-12-21 for REC: no useful curve
runs there): the platform overlays it without taking space, caps it at 40% of the chart's width and height
(`LegendPlacementPolicy.maxDockedFraction` in d4), cuts long labels with an ellipsis and scrolls more models than fit;
the pane's chart is `PLOT_HEIGHT` (300 px, set in `search-results.ts`; `CurvesChart` has no height, so the
comparison's fills its panel). The ROC diagonal and the REC mean
model are drawn dashed grey (formula-line segments; only the mean model's segment at 20% of the X range
(`MEAN_LABEL_AT`) is titled, in the plot's left part, where the curve is low and clear of the legend; the ROC
diagonal's label sits mid-diagonal; the others get
the blank title `' '`, which draws no label). No chart has notes under it: the REC curves' row tooltip at the axis
end gives each model's share within it. The per-class view is a grid (Method and the metric frozen, no `#`). The class cells share one linear scale of the platform's blue-white-red scheme (`[DG.Color.blue,
DG.Color.white, DG.Color.red]`, the correlation plot's and the grid's default), red the best value, reversed for a
lower-is-better cell metric; the metric column is a plain number (no colour, normal font), and no class cell is
marked. The metric column is narrow (`narrowHeader`: its header's width, its words split over two lines when that
narrows it, or its values' width, plus the grid's 25 px header padding, measured on a canvas in the grid's fonts); a
two-line header makes the header row two of the grid's 18 px header lines tall. The header tooltips carry what notes did: the metric's header its term block alone; a class header `<Cell metric> of <class> (n = <rows>). Colours: <min> (blue) -
<max> (red), red is better.`. The Leaderboard (Method, `<Metric> (CV|hold-out)`, SE (the found model's `se`),
Trials; its rows in rank order, no `#`; the Method header `The method, ranked by <Metric> (CV|hold-out), and, in the
cell's tooltip, its found settings and the space searched.`) reads the runs' values; failed found models and methods
without a trial are grey with their reason in the tooltip. A row click restores the run as a Compared models row click does. The chart
and the grids fill the pane's width: the host is `forge-pane-fill`, and `forge.css` overrides accordion.css's
`min-width: 250px` on `.ui-box` in `.grok-prop-panel .d4-accordion` for the plot (`forge-search-results-plot`).

**Hover link.** A hover over a found model in the chart, the Leaderboard or the heat map highlights it in all of
them: `SearchResults.highlight(run | undefined, isInChart)` sets `mouseOverRowIdx` of the Leaderboard and heat map
frames to the run's row. The state and the guard are `HoverLink` (`ui/model-charts.ts`), shared with the comparison:
each pane gives it its chart and its grids' rows of a run. Compared models are not linked to the chart in either direction (the user's decision of
2026-12-10): a hover over their grid changes neither the chart's filter nor its colours. A hover from a grid shows only
the run's curve: `showOnly` filters the chart's own frame to its rows (`ChartCurve.rows`, the curve's `[start, end)`;
hidden rows take no pointer) and an unfiltered
frame comes back when it leaves; a row without a curve (a failed or not started method) shows them all. A hover over
the chart itself (`isInChart`) filters nothing and fades the other curves (an opaque mix with white, `CurvesChart.faded`; `fade`
recolours only when the faded label changes), so the plot does not flicker under the pointer. The axes stay fixed (the columns' own ranges with `zoomAndFilter: 'no
action'`, and the REC anchor rows). The ROC diagonal and the mean model's formula lines stay;
the platform's legend lists only the categories of the filtered rows, so it shows the hovered model alone. The sources
(`followHover` on the chart, Leaderboard and heat map frames) are debounced 50 ms (`DG.debounce`), set only a
differing value, never write back to the source frame; a debounced event of the hovered run (the one the link itself
raised) is dropped. The chart frame's `rows.highlight` / `mouseOverRowFunc` are not used. Every hover, filter and
click subscription is the `SearchResults`' own (`subs`); `TrainPanes` calls its `detach()` (the subscriptions ended,
the grids and the chart detached) before a fill replaces it and on a new render or close (`reset`).

**Find best model in the view.** `AUTO` (`Auto (find best)`, a caption only: nothing stores it, and the API's method
is `auto`) is the first **Method** item (`createForm`, `showMethods`);
`userChoice` holds it while chosen (`isAutoMethod`), and `this.engine` stays a real method, the suggestion (`methodOf`
returns `best ?? engines[0]` under Auto, with no balloon), so the hidden settings belong to it. `chooseMethod(AUTO)`
refills the Model group on entering Auto (its Search options closed) and requests a check with `requestCheck()`,
which drops `lastTraining`: the results show `AUTO_HINT` (`Click Find to get the best model.`), the heading `Best method` with `Not searched yet` (on data whose Find results
are kept: `Already searched` and the hint `The best model is in the Compared models list.` (only while found rows are
listed) `Click Find to run the search again.`), Save and "+" disabled, and nothing trains until the
search's winner; a method name leaves it. Under Auto a change of the data back to data with kept Find results restores
that search's winner (`followSearchedData`, "Found models and Best model search"), which leaves Auto for the
winner's method as a row's click does. `fillMethod` appends `form.method`, `form.tune` and
`form.find` and shows the tune root or, under Auto, the find root; under Auto **Missing values** never hides
(`setKeepsMissingValues(false)`), Predict probability follows `probabilityReason(form)` (`form.find.probabilityReason`
under Auto, else whether the method gives probabilities, through `OutputInputs.setProbabilityReason`) and the Method tooltip is `termHtml('autoFind')` (else `termHtml('method')`). `form.find` is one `FindSettings` per form
(`ui/find-settings.ts`), laid out as Auto-tune's block from the same builders (requirement: switching between a method
and Auto changes nothing visible but the rows): its ⚙ (`TuneSettings.searchOptions`, as Tune's) sits in **Method**'s
options (`methodInput.addOptions`, the input `forge-method-input`, its editor keeps its width and the options take no
underline, which the platform draws under an editor's options), shown under Auto only;
it shows or hides the Search options block with its heading and one `forge-tune-grid` (label column aligned
to **Method**'s caption through `alignLabels`, its subscription in `find.subs`, which the view keeps in `formSubs`):
`metricRow`, the limit rows (`LimitInputs`: 100 trials by default, Max time 1 min; its `trialsProblem` validator of
Max trials, `At least one trial per checked method: <N>` while the trials are fewer than the checked methods; every
caller of `rebuild` then calls `updateErrors`, which opens the options on an invalid limit) and **Candidates**,
a `forge-tune-label` and the platform `ui.input.multiChoice<string>('Candidates')` (`forge-tune-input
forge-find-candidates`: its own label hidden, every check shown, the first level with the caption). **Find**
(`findButton`, a `ui.bigButton` in the action row, shown under Auto only, gated by `findGate` / `findBlocker`: the
selection's problem, a training, or `FindSettings.problem()`: `Check at least one method`, else the limit's
(`Max time: ...`, `Max trials: ...`); tooltip `searchTooltip('best')`: `Find the best model`, or `Continue the search:
<N> trials so far`) searches with what the block shows: the Metric select, the limit and the checks.
`customizedItems()` adds `Candidates: <checked>` while a toggle differs from its default (an `overrides` key among the
listed methods). A change validates, saves and tells the view (`onChanged`: the view's `searchInputs` then compare the
new metric and methods). `choice()` is always an equal split (`strategy: 'equal'`): the UI has no Strategy, the API's
`options.search.strategy` keeps `halving` (focus on leaders).
`setMethods(entries)` takes `MethodEntry {name, isLive, isServer, probabilities: always | input | none}`; `rebuild`
lists only the entries that can take part (`isExcluded` leaves out a server method, one with `none` while Predict
probability is on and one with `none` under a score metric: `exclusionOf`, shared with `Forge:trainModel`; the Candidates caption's tooltip is only the term's title and `The recommended
methods are checked.`, the user's decision at the check of 2026-12-11), and checks
them by the user's toggle (`overrides`, kept only against the default and in the view's `searchStore`: the toggles
survive rebuilds and a new block of the same view, never a new Train view) or the default (`defaultCheck`: never a method
`isUncheckedByDefault` on the table's `rowCount`, set by `setRowCount`; else not a quick limit, `isQuickLimit`, or
a quick method, `isQuickMethod`: live and, for a classifier, not a probability input);
it clears the value first (the platform keeps a checked item it no longer lists) and ignores its own value changes
(`isRebuilding`). A change of the metric rebuilds, validates, saves and tells the view; one of the limit rebuilds only
when the limit becomes quick or stops being quick (`isQuick`).
Kept in the view's `searchStore` (key `Find best` = `FIND_KEY`): `{metric, limit, minutes, trials, overrides}`
(`metric` the select's), each item checked by `FindSettings.load` over `TuneSettings.storedRecord` (`overrides` keeps
only the yes/no values; the limit by `LimitInputs.load`, an old `seconds` migrated as Tune's). The Candidates
caption's tooltip (`FindSettings.candidatesTooltip`) is the `candidates` term's title and `The recommended methods
are checked.` (`CANDIDATES_HINT`). `inputs` (Limit, Max time, Max
trials, Candidates) join `formInputs()` (the lock) and the Model group's `expandOnError`; `setLocked` disables them
and Metric. `revalidate` under Auto clears `problems.method` while
a method can learn, asks each browser method `retrainsLive` at once (into `interactivity`), lists them
(cost order) then the server ones, sets Predict probability's reason, validates the find inputs and, instead of
training, shows `AUTO_HINT` through `idleHint` (after a Find that trained nothing, `showBefore()`: the last training
at the form's cut, or the hint); `showActions` shows **Find**
alone, `problem()` skips the hidden settings, `updateControls` gates **Find** and releases **Tune** (and the
other way round outside Auto); `onProbabilityToggled` only tells `form.find`
(`setPredictProbability`). `startSearch('best', form.find.choice())` (`choice()`: metric, strategy, the one limit,
`methods` the checked names; the plan's `topK` is `TOP_K`) runs the same flow as Tune with the selection's missing
values by `searchMissingValues` (`impute` kept, else `skip`: every method gets the same folds), `bestSearchPlan` over
`bestCandidates(candidateEngines(choice.methods), ...)` (the last check's browser methods so named) and the progress
`Finding best model`; the leaders are trained in the same job (`trainFinalists`) and shown by `showFinalists` (see
"Found models and Best model search"): each found model recorded with `completeRun(..., false)`, the form set to the
winner (`setWinner`: Method leaves Auto), the winner made current with the balloon `Best model: <Method> (<Metric>
0.000): <State>.` (the word of `RunInfo.qualityOfRun(run)`, with the search allowance; `Best model: XGBoost (Balanced
accuracy 0.252): Ineffective.`; the text ends `0.000).` without a quality), the others found rows of Compared models;
"+" keeps one there, and `isSameModel` keeps a found model a "+" row already has from a second row. A cancel shows only
`Search cancelled.`. The
form then shows Find's `skip` / `impute` under **Missing values**, also for a winner that handles gaps (only the
search's hold out has no input). Showing the winner again (its row once added, or its Training runs row) goes through `restoreRun`, which only re-cuts while the view shows the winner's model
(not a training of its inputs on all rows: `isSameModel`), shows its kept model at once, and otherwise trains it again
exactly (`trainRestored`): `reproducedSearch(run)` is the form's selection with the run's method, settings and
missing values (through `searchWinner`), whose `prepare` runs `prepareTraining`, splits the search's hold out off it again with
`holdOutSplit(request, run.seed)` (deterministic in the seed) and trains `{...search, engine, hyperparameters,
holdOut, search: run.search}` with the fingerprint of all the rows, as `startSearch` did, so its Rows, Validation and
Test equal the run's; its row, if added, then shows the new run (`replacePinned`). A found model's run (its Compared models
row or the Leaderboard) trains through `retrainFound`: the same reproduction, but it records nothing and shows the result
as that run (see "Found models and Best model search"); a superseded retrain's progress closes at once.

**API.** `Forge:trainModel` with `options.search` (`searchChoiceOf`: keys `metric`, ONE limit `budgetSeconds` (whole,
>= 1) or `maxTrials` (whole, >= 1), both refused with `COMBINED_LIMITS`, neither: `budgetSeconds` 60; with `method:
'auto'` only `strategy` (`equal` or `halving`, else `The search option 'strategy' needs equal or halving.`), `methods`
(a list of names) and `topK` (whole, >= 1); any of the three with a method: `The search options 'strategy', 'methods'
and 'topK' need method auto.`; `searchPlanOf` refuses an equal split by fewer trials than methods) tunes the chosen or suggested method in `trainAndSave` before its training,
with Predict probability as the call sets it, as in the view (the trials score the labels its threshold gives, and
the winner's threshold is optimized for `thresholdMetric` unless `threshold` was given; the selection's `hyperparameters` carry the method's probability input): `searched` runs the same `tuneSearch` (or, with `method: 'auto'`,
`bestSearch` over the candidates of `autoEngines`, see "`Forge:trainModel`") with `browserSearch` and the call's progress
(`searchTitle`: `Tuning <Method>` or `Finding best model`, then a new `Training <Method> model`), and trains the request with the
winner's method (`request.engine`, which also names the saved model and the result's `method`), the chosen settings,
the hold out and the record; no completed trial throws `No trial completed: <the first failed trial's error>` when a trial
failed, else `No trial completed within the budget. Give the search more time.` (or `The search was cancelled before a
trial completed.` first), and records nothing. `options.seed` (42 by default) is the one seed (the split, the
search's hold out, sampling); `options.scheme`, `folds`, `testFraction`, `stratified` (ignored for a regression) and
`shuffle` make the `ValidationSettings`, used by the search as by the training. The run's `duration_ms` includes the
search.

## Missing values

`preparation/missing-values.ts`. `prepareMissingValues(features, target, settings)` returns `PreparedData`: the
features (and target) to use, `keptRows` (the input rows kept, or `null` when every row was kept), `skippedRows`,
`imputedColumns` and `failedRows`. Rows with a missing target are always skipped, and the target is never imputed.
`settings.mode` is one of `MISSING_VALUES_MODES`:

- **`skip`** (Skip rows): rows with a missing value in any feature (or the target) are skipped. Only then are the
  features and the target copied (`columnRowCopy` in `preparation/row-copy.ts`); with nothing to skip the input
  columns themselves are returned. A masked clone of a text column keeps every category of the source, the empty
  one included, so the copies drop the categories no kept row has: otherwise the method would count a class for the
  skipped empty cells, and the saved target and data summary would list it. The imputed text copies are compacted the
  same way. The k-fold copies in `trainModel` are not: they keep the target's full category list, so every fold model
  has the classes of the final model.
- **`impute`** (Impute): the rows with a missing target are skipped first; then the feature gaps are filled by EDA's
  `Eda:knnImpute` (k nearest neighbors, in place). Because it writes in place, it gets a frame whose gapped columns are
  copies and whose other columns are still the user's (no extra copy when the target skip already made one), given
  back when the call ends. Cells it
  cannot fill (a row whose features are all missing) stay empty; those rows are then skipped and counted in
  `failedRows` and `skippedRows`. `settings.impute` holds `neighbors` and `distance`; `imputeSettingsOf(func)` lists
  the function's own inputs for them, and `defaultValuesOf` reads their defaults.
- **`keep`**: only the rows with a missing target are skipped; the features go to the method with their gaps. It is
  the default for a method with `meta.mlnativenans` (`handlesMissingValues(engine)`), with or without gaps: in the
  Train view and in `Forge:trainModel` (resolved after the suggestion may have replaced the chosen method). An
  explicit `skip` or `impute` (the API's `missingValues` option) is still honoured for such a method; `keep` for any
  other method is refused ("<Method> needs rows without missing values. Choose Skip rows or Impute.",
  `needsRowsWithoutGaps`). The Train view hides **Missing values** for such a method, unless a search's winner, a
  found model's row or a **Training runs** row set `Skip rows` / `Impute`; a method change (`fillMethod`) gives the default back. Only when the training features
  had gaps do the Performance list (after training and of a saved model) say `Missing values: kept (the method
  handles them)` and the Training runs cell `keep missing values` (see "Missing values in the view").

A model is applied (the Apply dialog, `Forge:applyModel`) and evaluated (Run Evaluation, `Forge:evaluateModel`) in the
mode it was trained with, `missingValuesOf(model)` in `apply/apply-model.ts`: the recorded `skip`, `keep`, or `impute`
with the recorded neighbors and distance; a model that records no mode gets `keep` when its method handles missing
values, else `skip`. The Apply dialog hides **Missing values** only when that mode is `keep`; otherwise it shows the
choice preset to the model's mode (`MissingValuesInputs.restore` when the model is chosen).

It takes and returns column lists; the returned `features` may be the user's own columns.

`missingValuesProblems(columns, settings)` refuses Impute when the function is missing ("Imputation is not
available: the EDA package has no knnImpute function."), for a yes/no column with gaps ("Impute cannot fill the yes/no
column 'X'. Choose Skip rows.") and with fewer than two features the imputer can read ("Impute needs at least two
features. Choose Skip rows or check more features."); it says nothing for Skip rows or for features without gaps.
Both functions take an optional last `semTypes` (default `[]`, today's behavior): a semantic-type feature of it
(`isSemTypeFeature`, see "Preparation") with gaps is refused ("Impute cannot fill the Molecule column 'smiles'. Choose
Skip rows.", the semantic type as the column has it) and is never an imputer feature. `checkSelection` passes the
union of the methods' types, `prepareTraining`, `predictRows` and the Apply dialog the model's method's own
(`featureSemTypesOf`). Skip rows copies such a column with its semantic type.
`missingColumnsOf(columns)` lists the columns with gaps and their counts. Both take column lists, so the UI checks
build no frame.

At training, `prepareTraining` records the handling in `options`: `preprocessingInfo` gains `impute-missing` when
imputation ran and `ignore-missing` when a feature has gaps under Skip rows, or imputation left rows unfilled (the ids
of the built-in tool), and
`missingValues` is `{mode, neighbors?, distance?, skippedRows}`. `preprocessingInfo` is information only: an
application never replays it; `missingValues` sets the mode a model is applied and evaluated with (`missingValuesOf`,
see above). Imputing before cross-validation lets the held-out rows' values take part
in the imputation, as the built-in tool did; a later version may impute per fold.

The methods' own handling of gaps matters only for `mlnativenans` methods: the Training tests `<Method> trains and
applies with missing values under Skip rows and Impute` train and apply every other EDA method on iris with two gaps
in both modes and check that no table or column passed to `train` or `apply` has a missing value; `<Method> trains and
applies on the rows with missing values under keep` train XGBoost, Random Forest, Extra Trees, Hist Gradient
Boosting, CatBoost, Decision Tree and TabM on all 150 rows, check that the gaps reached `train` and that every row gets a
prediction; and an explicit Skip rows or Impute for XGBoost still keeps the gaps from it.

## Preparation

`preparation/pipeline.ts`. The steps after the missing values, in the built-in tool's order: skip unique categories,
one-hot, predict probability. `PreparationSteps` is `{oneHot, skipUniqueCategories, predictProbability, threshold,
thresholdMetric?}` (`DEFAULT_THRESHOLD` 0.5; `thresholdProblem` refuses a value outside 0..1; `thresholdMetric`, a
`BestThresholdMetric` with `DEFAULT_THRESHOLD_METRIC` `f1`, asks for the threshold that maximizes it, resolved by
`recutResult`; absent, `threshold` is used as it is).

`prepareFeatures(columns, target, steps, options)` (training) returns `PreparedFeatures` `{columns, target, options}`:
`options` is a copy of the given ones with each step that changed something recorded; a step that does not apply
changes nothing and is not recorded. Only Forge's own columns are created; the user's columns are never copied or
changed, and those no step touches are passed on as they are.

A method takes columns of a semantic type as they are when its `train` declares it (`meta.mlsemtypes`, see "Engine
contract"). `isSemTypeFeature(col, semTypes)` (`preparation/semtype-feature.ts`, apart so that `missing-values.ts` and
`pipeline.ts` do not import each other through `preparation-options.ts`) is true for a non-numerical column whose
semantic type is in the lower-cased `semTypes`. `prepareFeatures`, `defaultOneHot`, `missingValuesProblems` and
`prepareMissingValues` take an optional last `semTypes` (default `[]`: today's behavior for any caller that passes
none); no step touches such a column: Skip unique categories keeps it, One-hot neither encodes it nor counts it for its
default, Impute refuses it (see "Missing values"). Callers pass the union of the methods they offer
(`featureSemTypes`: `checkSelection`, `Forge:trainModel`'s and `Forge:listMethods`' One-hot default, the Train view's
**Preparation** inputs) or the trained method's own (`featureSemTypesOf`: `prepareTraining`, `predictRows`, the Apply
dialog). For a trainable selection both agree on the columns present: a method that does not take such a feature is
refused by rule 7c and never trained.

- **Skip unique categories**: drops the text and yes/no columns whose values are all different (`hasUniqueCategories`:
  `categories.length` equals the length), such as ids; `preprocessingInfo` gains `skip-unique-categories` and
  `options.skippedColumns` records the dropped names.
- **One-hot**: every remaining text or yes/no column becomes one int 0/1 column `<column>=<category>` per category, after
  the other columns, in the order of the columns and their categories; `preprocessingInfo` gains `one-hot`, and
  `options.oneHotCategories` records `{<column>: [categories]}` in that order.
- **Predict probability**, for a categorical target with two or more classes (`classesOf`, the empty one aside): the
  target is not changed (the method trains the classifier it is); `postprocessingInfo` gains `class-probabilities`
  (`CLASS_PROBABILITIES`), and for two classes `positiveClass` (`twoClasses`: the first class, or the larger value of a
  class column), `negativeClass` and
  `binaryClassificationThreshold` (the threshold) are recorded, the keys of the built-in tool's models, so
  `preparationOptionsOf` reads them as before, plus Forge's `thresholdMetric` when the steps carry one (`recutResult`
  keeps it only when it found the best; `preparationOptionsOf` keeps a known metric id only). Since 0.1.20 Forge never records `binary-classification`, the former
  regression mode (a float 0/1 target, `targetType`); its models still replay. The labels come from the method's class
  probabilities in `replayPostprocessing` (below); a result without them drops the step (`recutResult`, see
  "Training").

`replayPreprocessing(columns, options)` (application) replays `options.preprocessingInfo` on the mapped columns and
returns the columns the method gets (the given list itself when there is nothing to replay): `ignore-missing` and
`impute-missing` are skipped, any other unknown id is refused ("The model uses the preparation step 'X', which Forge
cannot replay yet."). With `oneHotCategories`, `one-hot` encodes exactly the recorded columns and builds exactly their
recorded columns (a value training never saw is 0 in each, a category the table lacks is a column of zeros), and passes
any other column on (a molecule column a method took as it is; a column is recorded only as the record's own key,
`Object.hasOwn`, so a numerical feature named `constructor` or `toString` is passed on too); the record lists every column training encoded, so
this is the same for every model saved before; with `skippedColumns`, `skip-unique-categories`
drops exactly those columns by name, whatever their values (the application does not map them, see "Application
pipeline", so they are there only when passed directly); without it (the built-in tool's models) it drops the
all-unique columns (the core's rule); without `oneHotCategories` one-hot uses the applied data's categories.
`replayPostprocessing(prediction, options, probabilities?)` (also in `pipeline.ts`) is the one place that turns a
method's output into labels, for training (`recutResult`, `trainPredictionOf`), the search trials, Apply and
Evaluation: `binary-classification` cuts the raw score into the two classes (`binaryClasses`, see "Application
pipeline"); `class-probabilities` takes the labels from `probabilities` (`probabilityLabels`): without them the
prediction itself; with the two-class keys and the positive class's column, `positiveClass` where its probability is
at least `binaryClassificationThreshold`, else `negativeClass`; otherwise the most probable class (ties: the first
column). A row without a prediction stays empty, a row without probabilities keeps the prediction's label; the column
keeps the prediction's type and name and is compacted (no stray empty category).

## Metrics

`metrics/metrics.ts`, ported from the built-in tool's definitions; labels are the built-in ones (but
`R2` for the built-in "R squared", `Recall (Sensitivity)` for "Sensitivity" and `Negative Predictive Value` for
"Negative Predicted Value"), each metric's explanation is its term in `ui/term-tooltip.ts`, values are shown with 3
decimals.

- Regression: `mse` = mean of squared errors, `rmse` = its root, `mae` = mean of absolute errors (new),
  `r2` ("R2") = 1 - SSres / SStot; for a constant target (every paired value equal) 1 if the predictions
  equal it in single precision, else 0.
- Classification: labels compare as text (a boolean `true` equals the label `'true'`). `accuracy` = correct / n.
  When at most two labels occur, the shares are computed for the positive class, the target's first category (the
  larger value of a class column, `twoClasses`):
  `sensitivity` = TP / (TP + FN), `specificity` = TN / (TN + FP), `precision` = TP / (TP + FP),
  `npv` ("Negative Predictive Value") = TN / (TN + FN); a share whose denominator is 0 is left out, as the built-in
  tool hid it. `f1` (new): of the positive class for two classes, the macro average over the classes otherwise.
  For a two-class target (`classesOf`: its empty category aside) the positive class (`twoClasses(target)[0]`: the
  first class, or `1` of a 0/1 integer target's class column) is saved as `metrics.positiveClass`.
- Rows where the actual or the predicted value is empty are skipped; no rows left is a `ForgeError`.
- `auc` ("AUC-ROC"): `aucOf(actual, score, positiveClass)`, the trapezoid over the rows
  sorted by score, highest first, the rows of one score taken as one step (one diagonal segment, as scikit-learn; the
  built-in ROC curve stepped row by row, so tied scores counted in their row order); undefined (left out) when the
  rows hold one class only. For any classifier with probabilities, `metricsOf(task, actual, predicted,
  positiveClass?, probabilities?)` adds `auc` from `aucOfProbabilities(actual, probabilities, positiveClass?)`: the
  positive class's column for two classes (`probabilityOf`), the macro average of the
  one-vs-rest AUCs otherwise (scikit-learn's `multi_class='ovr', average='macro'`) over the classes whose rows hold
  both classes; the train value on the final model's probabilities, the validation value on the out-of-fold columns
  gathered by class name (a class a fold model never saw is 0 in its rows). With probabilities `metricsOf` also adds
  `probabilityMetrics(actual, probabilities, positiveClass?)` (TS, over the rows where the actual value and every
  probability column have a value, classes compared as text): `logLoss` ("Log loss") = the mean of -ln of the actual
  class's probability, clipped to [1e-15, 1 - 1e-15] (0 for a class without a column, so about 34.5 for that row);
  `brier` ("Brier score") = for two classes with a positive class the mean of (p_positive - y)^2, otherwise the mean
  over the rows of the sum over the columns of (p_k - y_k)^2. A Predict probability training measures the labels of
  the probabilities (`recutResult`), the probability metrics as without the step.
- `bestThreshold(actual, probability, positiveClass, metric)` (the optimized threshold, through `bestThresholdOf` in
  `training/train-model.ts`): the paired rows sorted by probability,
  highest first; each distinct probability is a candidate (`p >= t` positive) whose TP / FP accumulate (TN / FN from
  the totals) and whose metric of `BEST_THRESHOLD_METRICS` (`f1`, `balancedAccuracy`, `mcc`, `accuracy`;
  `BestThresholdMetric`) comes from the counts (`f1Of` of the positive class; the others from `countMetrics`, the
  per-class counts core `classificationMetrics` uses too, on the two classes' counts); the best candidate wins, a tie
  the one nearest 0.5; the value is the midpoint between it and the next lower distinct probability (the candidate
  itself when it is the lowest), rounded to 3 decimals when the rounding stays in that gap; the gap is checked with
  `isAtThreshold(p, t)` (`p >= Math.fround(t)`: single precision), the predicate the `class-probabilities` replay cuts
  the float32 probabilities with (so a typed 0.7 keeps a row stored as 0.699999988 positive); undefined when the rows
  hold one class only.
- `balancedAccuracy` ("Balanced accuracy": the mean recall over the actual classes) and `mcc` ("MCC": the multiclass
  formula of scikit-learn, which is the usual one for two classes) are `classificationMetrics`' too, from the same
  label counts, for any number of classes; `averagePrecision` ("Average precision") comes from Crux (below). They
  follow `auc` in `METRIC_IDS`, then `logLoss` and `brier`. `classLabelMetrics` gives each label's precision, sensitivity and F1 (the re-cut's
  per-class values); `classesOf(target)` the target's classes, its empty category aside. `CLASS_METRIC_IDS` (`precision`, `sensitivity`, `f1`, `auc`,
  `averagePrecision`) are the ids of the per-class values: `ClassMetrics` `{label, rows, train, validation}` of a
  training (`MetricsRecord.classes`), `ClassValues` `{label, rows, values}` of an evaluation. `Curves` holds the
  positive class's ROC (`fpr`, `tpr`, `threshold`) and PR (`precision`, `recall`, `threshold`) curves as float arrays.

**Crux metrics** (`metrics/report.ts`). `Eda:classificationReport` (found by `DG.Func.find`, `reportFunction()`) runs
the Crux (scikit-learn) metric functions; `classificationReport(actual, predicted, positiveClass?, probabilities?,
curves)` calls it through `func.apply` with the standalone `actual` and `predicted` columns and a shared frame of the
probability columns (`onFrame`; `null` without them), and resolves to the report (`ClassificationReport`, mirroring
EDA's type) or undefined when EDA has no such function or the call throws (Crux not loaded, a Crux error; caught
there, not logged). `measure(task, actual, predicted, positiveClass?,
probabilities?, curves, score?)` = `metricsOf(...)` for a regression; for a classifier, `metricsOf` of the labels plus
`probabilityMetrics` (with probabilities), then `auc` and `averagePrecision` (with probabilities, or with `score`, the
positive class's score of a model of the former regression step, which the report gets as that class's only
probability) are the report's, and the report itself is returned (the positive class defaults to `twoClasses`' positive
one, else the target's first class, `classesOf`); without the report `auc` is `aucOfProbabilities`', as in `metricsOf` (`aucOf` of the `score`). `SCORE_METRIC_IDS` (`auc`, `averagePrecision`, `logLoss`,
`brier`) are the values no threshold changes, which a re-cut keeps. The report gives the per-class values (`classMetricsOf(train, validation)` by label from both
splits' reports, a label of one report only with empty values for the other; `classValuesOf(report)` for an
evaluation; the report's recall is `sensitivity`) and the curves (`curvesOf`: float arrays, the PR's null last
threshold becomes Infinity; undefined without curves: three classes, a missing positive class, one class only).
Parity rule: the TS ids other than `auc` stay the source of their values (balanced accuracy and MCC included);
`auc` is the report's when there is one; the `Training` and
`Metrics` tests compare them with the report's at 1e-9. Without EDA's function (version skew), or when it fails, Forge
measures the TS ids only (no average precision), with no per-class values and no curve panels.

**Statistics** (`metrics/statistics.ts`). `statisticsOf(actual, predicted)` gives a `StatisticRow` per id of
`STATISTIC_IDS` (`min, max, med, avg, stdev, variance, skew, kurt, q1, q2, q3`, the built-in tool's order; `q2` is the
median again) from `DG.Stats` of each column; the ids are shown as they are, their tooltips are the statistics'
terms in `ui/term-tooltip.ts`. `residualsOf(target, prediction)` is a float column `residuals`, prediction minus target per
row, empty where either is.

**Search charts** (`metrics/search-charts.ts`, the numbers of **Best model search**; no DOM).
`sortedAbsoluteErrors(actual, prediction)` gives a regression's absolute errors ascending; `recCurves(models, mean)` the
REC curves at `REC_POINTS` (300) tolerances from 0 to `recAxis` (the largest 95th percentile of the models' errors,
capped by the mean model's largest); `classBreakdown(metric, ...)` a classifier's metric by actual class, the cells
showing `cellMetricOf(metric)` (recall for the accuracies and a metric without a class split), named by
`cellLabelOf`; log loss and Brier per class use `rowLogLoss` / `rowBrier`, the row terms
`probabilityMetrics` sums too.

### Quality

Every trained or saved model gets one of eight states, decided in one place and only shown elsewhere (the verdict above the results,
the Compared models grid's Quality, Insights & Tips, the Performance grid's marked value, the Find balloon, the API's `quality`, the **Quality** column).
The method and its sources: [MODEL-QUALITY.md](MODEL-QUALITY.md). Code: `metrics/quality.ts` (the types, the
constants, `qualityOf`, the texts and the evidence), `metrics/dummy.ts`, `metrics/proxy.ts`,
`training/stored-quality.ts`; no DOM.

**The record's facts** (`trainModel`, since schema 0.1.26; `recutResult` keeps them through its spread):

- `dummy` (`SplitValues`: `train`, `validation`, `test?`): `metricsOf` of a model that ignores the features, fitted
  with the model's protocol: one `dummyFit(task, target)` on every training row predicts Train and, after a search,
  the search rows for Test (`dummyOf(task, target, rows)` is one such prediction); `dummyOutOfFold(task, target, fold, isKFold)` for Validation, one dummy per fold on the same
  `fold` array the model used (k-fold: the other folds' rows, from the totals less the fold's, O(n K); a hold out: the
  rows of fold -1). A classifier's dummy answers its fit rows' most frequent class (a tie to the earlier class of
  `classesOf`) with their class shares as probabilities (scikit-learn's `prior`), a regressor's their mean (`mean`).
- `rows` and `classRows` (`measuredRows(task, actual, predicted)`: the paired rows, per actual class as text) per split;
  `majorityClass` (the train dummy's label); `proxy` (`targetProxyOf(features, target, positiveClass, semTypes)`: the
  feature with the highest single-feature skill when it reaches `PROXY_SKILL`: Pearson r² for a numerical feature and
  target, `|2 AUC - 1|` for a numerical feature and two classes, the in-sample skill of each category's majority class
  or eta² for a text or yes/no feature with fewer categories than a tenth of the rows; three or more classes skip a
  numerical feature, a method's semantic types are skipped; about 10-60 ms on demog and winequality).
- `r2Se` (`SplitErrors`: `validation`, `test?`; a regressor, since 0.1.27): `r2StandardError(actual, predicted)` of the
  validation and test rows, the standard error of R2 by the delta method on the per-row squared error and squared
  deviation (sample variances; undefined under 3 rows or without variance; the key only with a validation value).
- `baseline` (0.1.25 only) is still read, never written.

**The state.** `qualityOf(facts, context?)` reads a `MetricsRecord` (or any `QualityFacts`); `QualityContext` holds
what an old record lacks and what the record does not carry: `rows` (`validation?`, `test?`: the evaluated rows),
`classes` (the target's) and `searchTrials` (the completed trials of the search that chose the model). Every value is
rounded with `roundTo3` before it is compared, so a shown value at a threshold is judged as shown:

- the primary metric (`PrimaryMetric`): `balancedAccuracy` when the train values have it, else `r2`, else no state;
- the naive value: for Balanced accuracy `1/K` on every split, whatever dummy is stored (a measured dummy on
  unstratified folds is below 1/K; K: the classes of `classRows.train`, else `classes`, else the target's categories;
  no state for fewer than two classes); for R2 `dTrain` from `dummy.train`, else `baseline`, else 0, and `d` per split
  from `dummy.<split>`, else 0;
- per split (validation, test) the value, the rows (`rows.<split>`, else the context's), the class rows
  (`classRows.<split>`, else scaled or equal, see "Old records") and
  the half-width of the skill's 95% interval: `1.96 / (2 (K - 1)) * sqrt(sum 1 / m_k)` over the training classes'
  evaluated rows `m_k` (the worst case, recall 0.5; Infinity for a class without one), for a regression `max(1.96 * se /
  (1 - d), 1.96 * sqrt(16 / 27) / sqrt(n))` with `se` the stored `r2Se` of the split (the formula, the normal-residuals
  maximum, alone without it); unknown rows give none;
- the evaluated split: `test` when it has the metric and its half-width is within `HALF_WIDTH_LIMIT`, else
  `validation` (`isTestTooSmall` when Test values were rejected for a known half-width over the limit; with the test
  rows unknown it is not set);
- `raw = (v - d) / (1 - d)`; on Validation after a search of two or more completed trials the allowance `halfWidth /
  1.96` (one standard error) is taken off: `skill = raw - allowance`; the training skill likewise without one;
  `gap = 1 - skill / trainSkill` (when the training skill is above 0 and the skill below it; never negative), shown
  (`isGapShown`) when `trainSkill - skill` exceeds the half-width.

The half-width limit 0.2 is one band of the scale (the bands are 0.2 apart; the interval, twice it, spans two). `LOW`
0.4 is about AUC-ROC 0.77 and `HIGH` 0.6 about 0.88 under the binormal model; R2 0.3 and 0.6 correspond to a two-class
skill of about 0.37 and 0.56 for a latent normal score. The first rule that fires:

| Rule (`QualityRule`) | State | Colour | Fires when |
|---|---|---|---|
| `notChecked` | `uncertain` | warn | no evaluated value |
| `constantTarget` | `uncertain` | warn | R2 with a perfect dummy (`d >= 1` or `dTrain >= 1`; `regressionMetrics` gives a target of one value R2 1 when every prediction equals it in single precision, so a float64 target whose summed mean misses the value by a rounding still fires) |
| `rowsUnknown` | `uncertain` | warn | the evaluated rows are unknown (no half-width) |
| `fewRows` | `uncertain` | warn | half-width > `HALF_WIDTH_LIMIT` (0.2) |
| `proxy` | `suspicious` | warn | `proxy.skill >= PROXY_SKILL` (0.99) |
| `tooGood` | `suspicious` | warn | `raw` (without the allowance) >= `TOO_GOOD` (0.999) |
| `noGain` | `ineffective` | bad | skill < max(`MIN_GAIN` 0.1, half-width) |
| `lowTrain` | `weak` | bad | skill < `LOW` (0.4; R2 0.3) and training skill < `LOW` |
| `largeGap` | `unreliable` | bad | skill < `LOW`, gap >= `GAP_HIGH` (0.4), shown |
| `lowLevel` | `weak` | bad | skill < `LOW`, the rest |
| `moderateGap` | `overtrained` | warn | skill < `HIGH` (0.6), gap >= `GAP_MID` (0.2), shown |
| `level` | `decent` | good | skill < `HIGH`, the rest |
| `high` | `reliable` | good | the rest |

So the level decides the colour band; the gap only chooses inside a band. `QUALITY_LABELS` gives the words,
`QUALITY_COLORS` the colours. The `Quality` also carries the numbers the texts show (`evaluated`, `validation`, `test`,
`train`, `dummy`, `dummyTrain`, `skill` (less the allowance when `allowance` is set), `trainSkill`, `gap`,
`isGapShown`, `allowance` (when above 0 and the state is not `uncertain`: a `rowsUnknown` or `fewRows` skill is the raw
one), `halfWidth`,
`rows`, `classRows`, `testRows`, `isTestTooSmall`, `majorityClass`, `proxy`, `accuracy` with the dummy's (the
evaluated split's share of the majority class from its class rows, else the stored dummy's), `mae` with the dummy's,
`auc` with a positive class) and `isEstimated` (no stored dummy or row count for the evaluated split).

**Old records.** `storedQualityOf(row)` (a model or run row) gives `qualityOf(metricsRecordOf(row.metrics), context)`
with the missing facts recovered from the row: `rows.validation` the held-out count of `row_count` and `trainFraction`
(a hold out) or `row_count` (k-fold), `rows.test` the search's `holdOut.rows`, `searchTrials` the search's
`completed`, and the target's categories; the class rows are `classes[].rows` scaled to the evaluated rows, else an
equal split; a record without `r2Se` gets the formula alone; it reads the columns `STORED_QUALITY_COLUMNS`
(`StoredQualityRow`), which the catalog's, `listModels`' and `evaluateModel`'s column lists include. Nothing is
migrated. The in-session callers use `runQualityOf(metrics, search)` (the record with the search's completed trials):
`RunInfo.qualityOfRun`, the Train view's results and Find balloon, `Forge:trainModel`.

**Texts and evidence.** `qualityText(q)` is the state's short text (the quality tooltip, the API's `text`; Reliable has
two by `isFitCloser`, a gap of `FIT_GAP` 0.1 or more; Weak and Suspicious one per rule); `metricMargin(q)` the
half-width on the metric's own scale, `halfWidth * (1 - dummy)`, and `allowanceMargin(q)` the allowance likewise;
`qualityRows(q)` the `QualityRow`s (`caption`, `value`, `isJudged`, `note`) the quality tooltip shows: `Validation`,
`Test` (when the record has it), `Train`, `Naive guess`, the judged split's row marked, then `Search allowance − <a>`,
`Gain kept on new data <k>%` (a gap of `FIT_GAP` or more, whatever the state), `Uncertainty ± <margin>` (`fewRows`) or
`Gives it away <feature>` (`proxy`); each of these four carries the `note` the quality tooltip shows under the table
instead of the row: `Less <a> for the search.`, `Keeps <k>% of its gain over a naive guess on new rows.`, `May be off by up to
<margin>.`, `'<feature>' alone gives it away.`; `ESTIMATED_COUNTS` is the note `Row counts estimated from the saved
model.`; `qualityRowTexts(q)` the rows as `<caption> <value>` text, the judged caption as `<caption> (judged)` when
both Validation and Test are listed (the finding's detail).
`qualityFindings(q)` is the one `MetricFinding` (`id`, `kind`: the state, `color`, `splits`, `text`, `detail`) of an
orange or red state: the primary metric's evaluated value (Train for `lowTrain`); none for a green state.
`percentText(share)` is a share in the items' texts: whole percent rounded down (`percentDown`), `under 1%` below
0.01; `isGapWide(q)` a gap of `GAP_MID` or more; `limitMargin(q)` the largest margin a Quality allows on the metric's
scale, `HALF_WIDTH_LIMIT * (1 - dummy)`.

## Insights

`training/insights.ts`, the built-in tool's tips; an `Insight` is `{text, detail?, items?, note?, panel?, term?}`:
`term` (`InsightTerm`, one of `INSIGHT_TERMS`: `classImbalance`, `correlatedFeatures`, `uniqueValues`, `pairedTest`,
`meanModel`) the concept it names, whose lines (`termLines(term)`, no title) the tooltip gives; an item without one may
give the numbers behind it, `detail` (one line per `\n`); `items` (a list); `note` a grey line after the numbers;
`panel` (`InsightPanel`: `classBalance`, `statistics`, `correlation`, `residuals`, `confusions`, `metrics`) the results
panel that shows what it says, the tooltip's last grey line (`ResultsPane.tooltipOf`, see "Results"); an insight with
none of them has no tooltip. `InsightText` is an insight without its panel and term (`insightText`), as the API
returns it. A share in a text is `percentText` (`92%`, `under 1%`). No DOM: the UI shows them.

`dataInsights({features, columns, target, oneHotCategories})` runs on the selected features before encoding (those Skip
unique categories left out aside), the columns a method gets (the prepared ones, with the one-hot record of
`PreparationOptions.oneHotCategories`) and the selection's target (`SelectionCheck.insights`; with Predict probability
that is the text target, not the 0/1 one, so its classes are checked too):

| Check | Columns | Text |
|---|---|---|
| Unbalanced classes | the target only (a feature's categories are not checked); a class whose rows are more than 20% off the average per class (empty cells and unused categories aside) | `The classes of <target> differ in size: '<largest>' has 40% of the rows, '<smallest>' 9%.` (the largest and the smallest class, equal counts by name); panel `classBalance`, term `classImbalance` |
| Highly correlated | 2 to 99 prepared numerical columns (one-hot columns included, named `<column> = <category>`; not dates, not the target); pairs with \|r\| above 0.9, the one-hot columns of one feature not paired with each other | one insight naming the pair with the largest \|r\| at three decimals (the first in scan order) with its signed r: `<a> and <b> are highly correlated (0.963).` for one pair, `<n> pairs of features are highly correlated; the strongest is <a> and <b> (-1.000).` for more; no items; panel `correlation`, term `correlatedFeatures` |
| Almost unique | the selected text and yes/no features (those Skip unique categories left out aside; never the target: an ID-like target is the Target problem 5b) without a semantic type, more than 80% of the values different | `<column> has a different value in almost every row (<n> values in <m> rows), like an id.` (the distinct values and the non-empty rows; term `uniqueValues`); no detail |

The built-in tool's `<column> is text` tip is gone: rule 7 already reports such a feature, and the insights are
computed only when no target or features rule fails.

`resultInsights({values, target, prediction, positiveClass?, rows, targetName})` (`ResultInput`; `rows`, a
`PredictedRows`: `training` for the final model's training rows, `evaluation` for an evaluation's; `targetName` the
model's target) checks a trained model's predictions of `target`, `values` being the metrics a classifier's item reads
(the validation values in the Train view, the evaluated ones in an evaluation):

- text or yes/no target: with sensitivity and specificity, one ratio of them below 0.6 ->
  `Recognizes 90% of '<negative>' but only 30% of '<positive>' on new data.` (`on the evaluated data.` in an evaluation;
  no `only` before `under 1%`) or the other way round (detail `Recall, the share of a class predicted correctly:
  '<negative>' 0.900, '<positive>' 0.300.`, panel `metrics` in training, `confusions` in an evaluation);
- numerical target: the errors' (predicted minus actual) quartiles, each tail on its own: the top quarter more than
  four times as wide as the middle half -> `Predicts far too high for some rows of its training data: up to 5.200 above
  the actual <target>.`, the bottom quarter -> `Predicts far too low for some rows of its training data: up to 4.100
  below the actual <target>.` (`the evaluated data` in an evaluation; detail `Half of the errors lie between -0.500 and
  0.600; the largest is 5.200.` and `An error is the predicted minus the actual value.`, panel `residuals`, no term);
  then, when the predictions' mean is off the actual one by more than 0.2 of the actual standard deviation (every value
  finite, the deviation above 0): `Its predictions for its training data are on average 0.300 higher than the actual
  <target>.` (`lower`), detail `Mean: predicted 3.300, actual 3.000.` and `Median: predicted 3.200, actual 3.100.`,
  panel `statistics`.

(The built-in tool's accuracy check, `Only 15% of the rows are predicted correctly.`, is gone: the quality replaced
it.) The quality is not part of `resultInsights`: `qualityInsights(quality, targetName, context?)` (`targetName` the
model's target) gives the quality as a few short items, one thought each, no state word and no panel (so no `See ...`
pointer), the numbers in each item's `detail`; an action item has no detail and so no tooltip, except the leak check of a
proxy (`Check '<f>' for a leak, ...`). The advice follows
`context` (`InsightContext`: `scheme`, `origin` (`ModelOrigin`: `found`, `tuned`, `hand`), `predictProbability`,
`thresholdMetric`), which `insightContextOf(source)` (`training/stored-quality.ts`) builds from the `splitting`, the
`search` (none: `hand`; `best`: `found`; `tune`: `tuned`), Predict probability and Best threshold by of a run or a model
row (`storedInsightContextOf(row)` parses a model row's); an unknown fact gives the neutral form:

1. the items of the rule (`ruleItems`), a classification and a regression variant each: the level on new data
   (`levelItem`: `Gets on average 92% of each class right on new data.` / `Explains 72% of the variation of <target> on
   new data.`, `only` for `largeGap` and `lowLevel`, `Predicts <target> worse than always predicting its average on new
   data.` for a regression share below 0; detail `Balanced accuracy 0.927 on the validation rows.`, then `The 100 test
   rows are too few for a reliable measurement, so the validation rows are used.` when the test rows were rejected,
   `Find or Tune chose it as the best of several models, so this value may be too high.` and `Quality counts it as
   0.886 (0.041 less).` with a search allowance, `Always answering the same class gets 0.333, a perfect model 1.000.` /
   `Always predicting the average gets 0.000, a perfect model 1.000.`, and `New data: the validation rows, predicted by
   a model trained without them.` (`New data: the test rows, held out before Find or Tune ran.` on Test)), then the
   rule's own items: for example `Does about as well on new data as on its training data.` (detail `Balanced accuracy:
   train 0.987, validation 0.980.`), `Does slightly worse on new data than on its training data.` (a gap of `FIT_GAP`
   0.1 or more), `Does worse on new data than on its training data, but still well.` (Reliable with `isGapWide`) or
   `..., but the difference is within the error of the measurement.` (Decent with `isGapWide`), each gap item's detail
   then `On a scale from always answering the same class (0) to a perfect model (1): train 1.000, validation 0.891, that
   is 89% of the train value.` (`trainSkill` and `skill`, ` after the correction for Find or Tune` with an allowance);
   `Is off by 4.100 on average on new data.` (a Reliable regressor with MAE; detail `MAE 4.100 on the validation rows,
   in the units of <target>.` and `Always predicting the average: 6.300.`); `Does clearly worse on new data than on its
   training data: it is overtrained.` / `Does far worse on new data than on its training data: it is too overtrained to
   rely on.`; `Even on its training data gets on average only 45% of each class right.`; `Gets on average only 35% of
   each class right on new data: no more than always answering 'Caucasian' (36%).` (`little more` when its percent is
   above the base's; `this may be no more than always answering 'Caucasian' (36%), within the error of the
   measurement.` when the skill is at least `MIN_GAIN`; detail the value, the base's, `Accuracy 0.610; always answering
   'Caucasian' gets 0.640.`, and `The measurement may be off by up to 0.050.` when unclear) and `Could not use these
   features to predict <target>.` with the find advice (both left out when the ranking tip follows); `'PL2' alone predicts Petal.Length almost
   exactly.` and `Check 'PL2' for a leak, a column that contains the answer, and remove it from Features if it is
   one.`; `Measured on new data of only 30 rows, 10 in the smallest class: too few to rate its quality.` (detail
   `Validation rows of each class: 10 'setosa', 10 'versicolor', 10 'virginica'.` (`Test rows ...` on a model rated on
   its test rows; `The five smallest classes:` past five, equal counts by name), `A Quality needs Balanced accuracy known within ± 0.133; here it is ± 0.179.`
   (`limitMargin`), the test rows too few as well, `Saved by an older version of Forge: the row counts are estimated.`
   for recovered counts), `Balanced accuracy 0.933 may be off by up to 0.179.` (`may be far off: a class has no
   validation rows.` for an infinite half-width); the advice by the origin: `To improve it, click Find to try other
   methods, or add features that tell more about <target>.` (Decent), `Click Tune to search for better settings.`
   (`moderateGap`; `..., or add rows to the table.` for `largeGap`; `Add rows to the table.` when Find chose the model,
   `Try another Method, or add rows to the table.` when Tune set the settings), `Add features that tell more about <target>, or click Find to try other
   methods.` (Weak, Ineffective unless the ranking tip follows; a found model gets the features part alone); an Uncertain rule's `uncertainAction(rule,
   scheme)` (also the comparison's): `fewRows` `Add rows to the table.` (K-fold), `Set Scheme to K-fold, so that every
   row is used for validation, or add rows to the table.` (Hold-out), `Add rows to the table; after Hold-out, set Scheme
   to K-fold.` (unknown); `notChecked` `Train it again with Scheme set to K-fold or Hold-out.`; `rowsUnknown` `Train it
   again to get a Quality.`; every rule's items and their details: `ruleItems` in `src/training/insights.ts` and the
   `Training` test `qualityInsights: the items of every state and rule` (MODEL-QUALITY.md lists the states' texts and
   the quality tooltip);
2. for Ineffective or Weak with an evaluated AUC-ROC whose skill `2 AUC - 1` is at least 0.4, unless Predict
   probability is on with Best threshold by Balanced accuracy, the ranking tip `Its probabilities separate the two
   classes better than its predicted classes do: turn on Predict probability and set Best threshold by to Balanced
   accuracy.` (`...: set Best threshold by to Balanced accuracy.` with Predict probability on; detail `AUC-ROC 0.750 on
   the validation rows: 0.5 is a random order, 1.000 a perfect one.` and `A better Classification threshold can raise
   Balanced accuracy.`).

`evaluatedLine(values, target, quality?, targetName?)` is the evaluation's neutral item: `Gets on average 85% of each
class right on the evaluated data.` (detail `Balanced accuracy 0.850 on the evaluated rows.`, `At training: 0.927 on
the validation rows.` when `quality` has the same metric, and `Always answering the same class gets 0.333, a perfect
model 1.000.`, 1/K over the classes of `target` with rows) or `Explains 80% of the variation of <target> on the
evaluated data.` (detail `R2 0.800 on the evaluated rows.`, the training line, and `Always predicting the average gets
0.000, a perfect model 1.000.`); no panel; undefined without either metric. `evaluationInsights(result, quality,
targetName, context?)` joins the stored quality's items (of the model's target, even when the evaluated column is
named otherwise), the evaluated line and `resultInsights(result)` (`rows: 'evaluation'`), in this order, for
`Forge:evaluateModel`; the Results pane builds the same list.
`qualityReportOf(quality, targetName, context?)` is the API's `quality` object (`QualityReport`: `state`, `label`, `text`,
`sentence` (the items' texts joined by a space), `insights` (the items as `InsightText`s, `detail` only when set; the
ranking tip included), `metric`, `split`, `evaluated`, `validation`, `test`, `train`, `dummy`, `skill`, `gap`,
`isGapShown`, `allowance` (on the skill scale), `halfWidth`, `isEstimated`; a missing or infinite number is null,
`dummy` is always a number; null without a quality; `targetName` is the model's target, also in
`Forge:evaluateModel`).

## Comparing session models

The logic of comparing the checked rows of **Compared models** (`training/comparison.ts`, no DOM; the Train view's
side is in "Train view: the comparison"). Key decisions, one line each: the models are ranked by the plain
validation value (the same rule as Compared models); the chart, the per-fold metrics and the test come from each
run's kept validation (see "Kept validation"), never from a training; the test speaks only under k-fold with five folds
or more on identical rows; no multiple-comparison correction (said in the term).
- **Models** (`ComparedModel`: the label, the method, the origin (`ModelOrigin`: `found`, `tuned`, `hand`), the
  recorded `MetricsRecord`, the quality, the kept validation if any) in the ranked order, and `ComparisonFacts` (the
  task, two classes or not, and `targetName`, the first run's target).
- **Testability** (`canTest`): every model has a kept validation of k-fold with `folds >= 5` whose evaluated table rows
  and folds (`evaluatedRowsOf`) equal the first model's. `rowSetsDiffer` compares the evaluated row sets (not their
  counts).
- **Paired test** (`pairedTest(first, other, metric)` over `foldMetricsOf`, through `foldTest(first, other,
  direction, ratio)`): the corrected resampled t of Nadeau & Bengio (2003), one-sided. A fold where either value is
  missing is dropped; fewer than five paired folds give no test. `d_j = direction · (first_j − other_j)`, `ratio` the
  mean of a fold's evaluated rows to the others' (`foldRatioOf`, the first model's folds), `t = mean(d) / sqrt((1/k +
  ratio) · var(d))` with the sample variance, `df = k − 1`, `p = 1 − T_df(t)` (`studentUpperTail`: `studentTCdf` of
  `@datagrok-libraries/sci-comp/src/stats`, the user's decision Q2); with `var(d) = 0`, `p` is 0 for a positive mean,
  else 1. **Not clearly worse**: `p >= 0.05` or `mean(d) <= 0`.
- **Insights** (`comparisonInsights(models, metric, facts)`, `Insight`s as the Results pane shows them), in order
  (the states: R13, reversing decision 7 item 2; red `isRed`, the `bad` colour of `QUALITY_COLORS`: Ineffective, Weak,
  Unreliable; usable `USABLE_STATES` Overtrained, Decent, Reliable; the first-ranked model decides). No item is red
  or starts with `!`:
  0. `stateInsights`, only when every model has a state. Every one Uncertain: one rule for all gives `No model's
     quality can be rated: <cause>.` (`fewRows` `every model was measured on too few rows`, `notChecked` `no model was
     checked on new data`, `rowsUnknown` `the saved models do not record how many rows of new data they were measured
     on`, `constantTarget` `<target> has one value in all rows`), then `uncertainAction(rule, scheme)` (see "Insights";
     the scheme when every model's kept validation shares one, else the neutral form); several rules give `No model's
     quality can be rated.` with the detail `Hover a model's Quality in Compared models for its reason.` and no action.
     Every one red (`redInsights`): all Ineffective `No model is clearly better than always answering '<majority
     class>'.` (`always answering the same class` without one; regression `... always predicting the average.`; term
     `meanModel`), then `None of these models could use these features to predict <target>.`; any other all-red set
     (all Unreliable too) `Every model is rated Unreliable, Weak or Ineffective.` with the same detail as above and no
     term. Then the action: `No method did well on these features: add features that tell more about <target>.` when
     the set has more than one method, else `Add features that tell more about <target>, or try another Method.`
  1. `<first> ranks first by <metric>.`, or for models tied with it at three decimals `<A> and <B> tie for first by
     <metric>.` / `<A>, <B> and <C> tie ...` / `<A>, <B> and <n> more tie ...` (`namesOf`: names a lone third, `<n> more`
     from 2 on); `leadNote` before the full stop when the first model is red
     (`, but it is <State>`, `but <A> is <State>` when tied, `but both are <State>` / `but all are <State>` when every
     tied model has that state, then `; <B> is <State>` of the first usable model) or
     Suspicious (`, but its score may come from a leak`). Without `canTest`, for two models or more, `The differences
     between the models were not tested: that needs the same K-fold split, 5 or more folds, for every model.`. Under
     `canTest`, of the tested models: `<X> may be as good as <first>: the difference is within the error of the
     measurement.` (`differences are` for more than one; `namesOf`) with the term `pairedTest`, then, only while the
     first model's Quality is usable (Reliable, Decent or Overtrained), `Choose between them by speed or simplicity.`;
     then `<X> is clearly worse than <first>: by more than the error of the
     measurement.` (`are` for more than one) with the same term. The first item never has a term.
  3. The models checked on other rows than the first (their evaluated table rows differ from its): `<X> was checked on
     other rows than <first>, so a higher score may come from easier rows.` (`were` for more than one), the detail `The
     rows differ when one of these differs:` with the items `the table or its skipped rows`, `the Scheme, the Hold-out
     fraction or the Split seed`, `the origin: Find and Tune set test rows aside`; then `To compare them, train them
     again on the same table with the same Scheme and Split seed.`. Then, whenever a model is not trained by hand:
     `<names> came from Find or Tune and may score too high: it is the best of several models tried on the same new
     data.` (`each is` for more than one), the detail `Quality allows for this; the ranking by <Rank by> does not.`.
  4. Under `canTest`, the leader by another metric when it is better by it and the first is better by Rank by, both
     significantly (the user's decision Q4), each with the detail `Both differences are larger than the error of the
     measurement.` and no term: a classification ranked by Accuracy, F1, Balanced accuracy or MCC against the AUC-ROC
     leader (`<L> is first by AUC-ROC but not by <Rank by>: its probabilities separate the classes better, its predicted
     classes score lower.`, for two classes then `A better Classification threshold may put <L> first.`); a regression
     ranked by RMSE, MSE or R2 against the MAE leader (`<L> is first by MAE but not by <Rank by>: its typical error is
     smaller, its largest errors are worse.`) and ranked by MAE against the RMSE leader (`<L> is first by RMSE but not by
     MAE: its largest errors are smaller, its typical error is larger.`), both with the note `Choose by what costs
     more: many small errors or a few large ones.`.
  5. Two classes whose smaller class is under 10% of the first model's evaluated rows (its kept validation, else its
     record's validation class rows): `'<x>' is rare: 6% of the new data.`; then, when it is the positive class, Rank by
     is not Average precision and a model has it, `AUC-ROC can stay high while most rows predicted as '<x>' are wrong:
     set Rank by to Average precision.`, else, when the positive class is the other one, `The metrics of one class
     (Recall, Precision, Average precision) describe '<positive>', not the rare class.`.
- **Verdict** (`comparisonVerdict(models)`, `ComparisonVerdict`: `color`, `text`, `reason`), from the same ranked
  models as the insights; undefined without models or when a model has no quality. The colour is the best
  `QUALITY_COLORS` among the models: `good` when any is green, else `warn` when any is amber, else `bad`; the text
  `VERDICT_TEXTS`: `Good model found`, `Good model not proven`, `No good model`. Amber only, `reason` is `<Model>:
  <cause>: <consequence>` (the label as Compared models shows it) of one model: the first-ranked when it is amber,
  else the one whose state comes first in `AMBER_ORDER` (Overtrained, Uncertain, Suspicious), ties to the first in
  the ranked order. `AMBER_REASONS` by rule: `moderateGap` `Overfitting: noticeably worse on new rows than on
  training rows.`, `fewRows` `Too few rows: the score may be far off.`, `notChecked` `Not validated: no score on rows
  it did not see.`, `rowsUnknown` `Row count unknown: the score's precision is unknown.`, `constantTarget` `Constant
  target: the score cannot be judged.`, `proxy` `Possible leak: one feature alone predicts the target.`, `tooGood`
  `Too good to be true: near-perfect on new rows; check for leaks or duplicates.`; a rule without an entry leaves no
  reason.
- **ROC** (`metrics/search-charts.ts`): `rocCurve(actual, score, positiveClass, rows)` gives one vertex per distinct
  score, highest first, from (0, 0) at threshold +Infinity, a row positive when its score is at least the threshold
  (its trapezoid area is `aucOf`'s); `workingPoint(actual, labels, positiveClass, rows)` the sensitivity, specificity,
  TPR and FPR of a model's labels.

## Train view: the comparison

`ui/comparison-pane.ts`, `ComparisonPane`, wired by `TrainView` (`showComparison`, `leaveComparison`,
`syncComparison`) through the `ModelCards` hooks.

- **Enter, rebuild, leave.** A user's check change (`ModelCards.click` / `clickHeader`: `checksChanged(true)`, in a
  microtask after the grid's click) with two shown rows checked or more shows the comparison, as does the heading's
  breadcrumb link `Comparing <N> models` (`compare`); while it is shown, a check change, the removal of a checked row
  (`checksChanged(false)`, which never opens one) or a Rank by change (the input, or a metrics header:
  `rankChanged`) builds it again. Fewer than two checked rows (unchecked, removed, or found rows dropped:
  `onFoundChanged`) leave it for the current model (`showBefore`). `showResults`, `showHint` and `showTraining` leave
  first, so a restore (any click on a model) and any training end it. While comparing,
  `ModelCards.setComparing({count, verdict: pane.verdict()})` makes the heading the `h2` `Comparing <N> models` and,
  when the verdict is defined, its status (`RunInfo.verdictOf`: the mark and the text in its colour class, as a run's
  status, `data-forge-verdict`, the
  amber reason as a one-line tooltip, none on green and red), rebuilt with every rebuild of the comparison (the
  `ComparisonPane` constructor computes it next to the insights); the form grid has no current row; `this.results`
  carries
  `data-forge-comparing="<n>"` (`COMPARING`) and no `data-forge-run-id`.
- **Mounting.** `ResultsPane.showComparison(content)` releases the shown result (its frames, `wrongChanged`), hides
  Performance and mounts `comparisonLayout` (`ui/results-layout.ts`) through `mountRows`: the chart (3) and Insights
  & Tips (1, its slot at least `INSIGHTS_MIN_WIDTH`, 280 px); the metrics grid alone. No data panels (Features,
  Features correlation, Class balance). The chart (`forge-comparison-chart`) fills its panel under the title, the grey
  lines under it (`forge-panel-note`). The heights (`ResultsPane.fitComparison`, `comparisonHeights`): row 2 is the metrics panel's title
  plus the grid's own inline height, which `readOnlyGrid` fits to its header and rows (up to 15, then it scrolls); with
  the heat map (`ComparisonContent.chartGrid`) row 1 is as tall as the taller of the heat map's panel (its title, the
  grid's own height and the grey notes, `fittedHeight` as row 2) and Insights & Tips with every item (`insightsHeight`:
  the title and margins plus the list), with no minimum, so the empty space falls below Metrics and more models make
  the area scroll; with curves row 1 is the rest of the results area's visible height (the pane's parent,
  `forge-train-results`, which scrolls) under the heading, less the 4 px divider, at least 400 px. The fit runs at
  mount, when a fitted grid's `style` changes (`MutationObserver`), when the area resizes and, with the heat map, when
  the insights body resizes (`ResizeObserver`), and writes only when an input changed (the available height, a grid's
  own height, with the heat map the insights body's `offsetWidth`, which includes its scroll bar, so a drag that shows
  the bar changes nothing): none depends on the rows' heights, so the writes (and `splitV`'s `handleResize` and
  `keepSizes`, which only re-record them while shown) never trigger another fit, and a splitter drag stays until one of
  them changes. Hidden, it does nothing (`keepSizes` restores the heights). The comparison's insights replace the
  others until the next show or hint, which rebuilds the one-model rows. Every show and hint first stops the fit
  (`stopFitting`: both observers disconnected, `comparisonFit` dropped; `show` never unmounts, so without it the fit
  wrote the comparison's heights into the one-model rows); the one-model rows after a comparison are new (the
  comparison's unmount emptied the old ones), so they come back at `ROW_HEIGHTS` and a drag made before the comparison
  is not kept.
- **Chart** (from each model's `KeptValidation`, on its evaluated rows; a model without one is left out with the grey
  line `<models>: not in the chart (no validation predictions kept).`). Colours by the model's place in the comparison.
  More than two classes: the Rank by metric split by class (`classBreakdown`, `heatMapFrame`; no metric column),
  titled `<cell label> by class`. Two classes: one ROC curve per model with class probabilities (`rocCurve`, legend
  `<name> (AUC <x>)`, `CurvesChart.curveLabel`, the dashed diagonal), its vertices only: no working-point marks and
  no markers column, so the legend lists the models only. A model without probabilities is one point in its colour
  (`workingPoint` of its labels), named under the chart (`<models>: one point each (no class probabilities or
  scores).`); with one charted, the chart sizes its markers by the `Size` column (`sizeColumnName`, `CIRCLE` markers
  from 1 px to `CURVE_LOOK.markerDefaultSize`, no border: 1 px circles for the vertices, a filled 8 px circle for the
  point) and a hidden anchor row of size 0 at (0, 0) after the curves keeps the sizes' range 0-1. The `Point` column is
  the row tooltip: `<model>: threshold <t>, sensitivity <x>, specificity <y>` for a vertex (`∞` for the first),
  `<model>: labels only, sensitivity <x>, specificity <y> (for '<positive class>')` for a point. Regression: REC
  curves (`<name> (MAE <x>)`) and the first model's mean model (`dummyOutOfFold`, `CurvesChart.addMeanModel`). Both
  curve charts keep the legend in the plot's bottom-right corner. Both emphasize the Rank by leader
  (`ComparisonPane.leader`: the first model, the metrics grid's first row, the grid's tie-break deciding, when it has
  the Rank by value; passed as `CurvesChart`'s `leader`): its curve at `EMPHASIZED_WIDTH` 4, over every other line
  and marker; the others at `THIN_WIDTH` 1.5; every curve and legend entry in its full colour (the user, 2026-12-21:
  no muting); a labels-only point is left as drawn. The plot has one line width for every series (d4
  `lines_order.dart`), so it draws every curve at 1.5 and `drawEmphasized` strokes the emphasized one again at 4 in
  `onAfterDrawScene` (`worldToScreen` per row, through the viewer's combined `filter`, clipped to `viewBox`). Without a leader (no Rank by value, or the leader not in the chart) every curve is in its colour at width
  3. The Best model search pane's ROC and REC charts emphasize the search's winner the same way (`SearchResults.curvesPlot`: `search.models[0]`, the Leaderboard's first row). A Rank by change rebuilds the comparison, so the new first model is the new
  chart's leader.
- **Metrics grid** (`pickableGrid`, fixed order = the checked rows' rank order): the title `Metrics`, without a tooltip; Model (tooltip `ModelGrid.modelTooltip`
  of Compared models: the row's name (`ComparisonModel.name`), the origin or kind line, the settings,
  `Click to set current.`; no judgement text), then one column per
  recorded metric, the Rank by metric first and the others in `METRIC_IDS` order (`Train` / `Test` in the cell
  tooltip; the term alone on the header), then Rows only when the row sets differ (with the skipped rows and the search's hold out in its
  tooltip). No Quality column; a click on another metric's header ranks by it (`ModelCards.setRankBy`).
- **Hover and click.** The chart, the metrics grid and the heat map highlight one model in each other (`highlight(run,
  isInChart)`, as `SearchResults.highlight`): a hover over a grid row shows only that model's curve
  (`CurvesChart.showOnly`), a hover over the chart keeps every curve and fades the others (`fade`); with a leader the
  hovered model is the emphasized one while hovered (`CurvesChart.emphasized`: the chart's hover, else the grid's,
  else the leader): a grid hover's single curve in its colour at width 4; a chart hover's curve in its
  colour at width 4 on top, every other curve, the leader's too, thin and faded (`CurvesChart.faded`, as without a leader); leaving gives it back to the leader. A
  legend entry's hover is the platform's (its rows' mouse-over group, not followed); the grids'
  `mouseOverRowIdx` follow; leaving clears it. The hovers go through `HoverLink.hover`, which skips the highlighted model, so the
  mouse-over rows a chart hover sets do not turn it into a grid hover. A click on a model (a grid row, a curve's
  point) restores it; clicks restore and rank in a microtask, after the event of the grid or plot that the rebuild
  detaches. `detach` ends the subscriptions and closes the chart and the grids.
- **For tests**: `chartKind()`, `chartColumns()`, `chartViewer()`, `highlight(run, isInChart)`, `shownCurves()`, `unfadedCurve()`,
  `emphasizedCurve()` (`CurvesChart.shownKeys` / `unfadedKey` / `emphasizedKey`), `rankBy(metric)`, `insights()`,
  `metricsColumns()`; `TrainView.comparison`.

## Results

`ui/results-pane.ts`, `ResultsPane`: the Train view's results and the content of the `EvaluationView` (see "Run
Evaluation"). The pane holds the insights, the hint and the rows; the viewers and the data under them are built,
refilled and given back by `ui/results-viewers.ts` (`buildShown` with `perClassPanel`, `refillShown`, `markCurves`,
`updateWrongPredictions`,
`releaseShown`, `releaseLinkedFrame`; the panel titles `PANEL_TEXTS`, `resultsTitle`, `resultsPanel`). Its constructor takes the element shown next to the **Performance** title, or before the hint text (the Train view's loader host;
the evaluation passes none) and the option `wrongPredictionsAside`
(the Train view passes `true`: `updateWrongPredictions(shown, false)` keeps the frame, its filter, refill and links but
builds no grid and no panel, so the rows never get a **Wrong predictions** row; the Evaluation view keeps the default,
the row). Two panels are built once and never rebuilt: the **Performance** panel
(`forge-results-panel forge-results-metrics`: its title `forge-results-header` with the status, then the metrics
host `forge-results-body` with the `MetricsTable` root; in the hint state the title is hidden and the host holds the
status and the hint text) and **Insights & Tips** (`forge-insights`: its title, then the body
`forge-insights-body` with one `div.forge-insight` per insight, its text only, each in an `li` of one `ul`
(`bulletList`), a lone one too; the tooltip (`ResultsPane.tooltipOf(insight, mounted)`: `{lines, items, minor}`,
undefined when all are empty), bound on the `.forge-insight` only when there is something to show, is plain lines
without a title: the term's two lines (`termLines`, its how-to-read line in the normal text style) for an insight with
a `term`, else the detail lines; then the `items` (one item as plain text, two or more as a bulleted list) and, last,
in grey (`forge-tooltip-minor`), the `note` and `See <panel title>.` when the insight's `panel` is mounted (a term
gets the pointer too; the quality's items and the evaluated line have no panel, so no pointer; **Recognizes ...** points
to **Performance** in the Train view, to **Confusions** in an evaluation); repeated texts once; hidden in the hint
state, shown with a result whenever it is mounted, which is always). Each viewer of
`Shown.viewers` gets one `description` (`descriptionVisibilityMode: 'Always'`), refreshed with the list:
`ResultsPane.descriptionOf(texts, line)`: the texts of the insights about its panel joined by a space and escaped as
literal Markdown when there are any (they name the rows), else the panel's
`sourceLineOf(source, rows)` (`results-viewers.ts`, no DOM), which says whose predictions it shows: `source` is the
panel's `PanelSource` (`prediction` or `validation`, kept in `Shown.sources`; none for a panel without one), `rows`
is `ResultsData.rows` (`PredictedRows`: `training` from the Train view, `evaluation` from the Evaluation view):

| Panel | `training` | `evaluation` |
|---|---|---|
| **Predicted <target> vs Actual**, **Confusions**, **ROC Curve**, **PR Curve**, **Residuals**, **Distributions ...**, **Statistics**, **Wrong predictions** | `The final model on its training rows` | `On the evaluated rows` |
| **Per-class** (the validation values in the Train view) | `On the validation rows` | `On the evaluated rows` |
| **Class balance**, **Features correlation**, **Features**, the method's own views | none | none |

Every viewer panel (the two grids included) is registered by one function, `addViewer(shown, title, viewer, {source,
name, span})`: the title key (`classifierVsActual` / `regressionVsActual` make the panel `predictedVsActual`), and a
panel with a `source` gets `descriptionPosition: 'Bottom'`, so its insights, or else the line, sit at the bottom
(**Features** asks for it in its own options); **Class balance** and **Features correlation** keep theirs
above the viewer. Every panel's title is the built-in tool's widget title, `ui.div([span], 'd4-dialog-header d4-dialog-title
forge-results-title')`, restyled by `.d4-dialog-header.forge-results-title` as the platform's docked viewer title
(`dock-manager.css`, the user's size): 15 px, normal weight (400), `--grey-6`, padding `0 8px` (the header's 34 px height kept, so the viewers
keep theirs); `PANEL_TEXTS` holds each title (`<name>` for the target's or the method's name) with the panel's
`TermKey`, shown through `termTooltip` as the span's tooltip; **Insights & Tips** has no term and its title no tooltip (the span takes the mouse, `d4-dialog-title` lets it through). The root holds the hint
host (`forge-results-hint`: the two panels while there is no result, only the hint showing) and the rows host
(`forge-results-rows`); in the Train view the rows start 12 px under the heading's line and the hint host (only while
not empty) 20 px, so the hint's text sits 10 px under the line, as the first viewer title's text does; the metrics body has an 8 px padding, so the heading's text, every title's text and the hint
share one left edge. The insights' `ul` (one rule for one model's and a comparison's, `.forge-insights-body > ul`)
draws its own bullet (`li::before`, `list-style: none`) at that edge, 8 px, with the text and its wrapped lines at
24 px (16 px right of the bullet), 6 px between items and no top margin (the 34 px title leaves 8 px under its line).

- `setDataInsights(insights)`: the check's `SelectionCheck.insights`, set after every check (also when a problem or a
  hint follows), shown after the quality's items until the next call (with a result only).
- `show(data: ResultsData)`: `engine`, `table`, `columns` (what the method saw), `target` (the selection's), `prediction`
  (labels or values; the Train view passes `trainPredictionOf(result)`), `score` (only the Run Evaluation of a model
  of the former regression step, `binary-classification`; the Train view passes none),
  `curves` (the result's `Curves` from EDA's report: the positive class's ROC and PR curves for two classes with a
  probability or score), `keptRows`,
  `positiveClass`, `threshold` (Predict probability: the Train view's `binaryClassificationThreshold` of the result, the
  evaluation's of the model, circled as the current **Classification threshold**), `blob`, `summary`, `rows` (whose
  predictions `prediction` holds, `PredictedRows`: the source line under each panel). The grid is the `MetricsTable` in place at once (see "Components");
  the result insights are `resultInsights` of `summary.evaluation?.values ?? summary.metrics.validation` with `rows`
  and the model's target; both they and
  the quality lines are computed once per show (`shownResult`, dropped by `showHint`). `fillInsights` shows, in this
  order, `resultLines(summary, target)` (`qualityInsights(summary.quality, summary.targetName ?? target.name,
  insightContextOf(summary))`, `MetricsSummary.predictProbability` from `predictsProbability(options)`: `MetricsSummary.targetName`
  is the model's target, set by `storedSummary`, so an evaluated column named otherwise does not rename it; with
  `summary.evaluation`, then `evaluatedLine` of its values), the data insights and the result insights: the
  Evaluation view shows the stored model's quality items, then the line; a model without stored metrics only the line
  (the states: [MODEL-QUALITY.md](MODEL-QUALITY.md)). **Insights & Tips** is always one of the mounted panels. A `multiclass` result gets the **Per-class** parallel coordinates plot, built with the other viewers (`buildShown`)
  and refilled with them (see "Keeping the viewers").
  Then the method's `visualize` is awaited, and the rows are mounted in one step: the previous rows stay until the
  whole result is ready, and a show that a newer show or hint outdated (a `version` counter) detaches the views it got
  and mounts nothing. A result of the same data keeps the viewers (see "Keeping the viewers" below); the method's own
  views are new every time.
- `showHint(text)`: the two panels go back to the hint host first (`append` moves without killing, `ui.empty` kills
  every widget under it), then the rows go, the frames are given back, the result insights go (the data insights are
  kept for the next result), the Performance title and Insights & Tips are hidden and the metrics host shows the
  status and the text (`''` for nothing); `show` puts the status back in the title. The grid is detached, not disposed: the next result with the
  same metric rows shows it again. `clear()`: everything goes, the grid disposed. The view calls it on a Table change
  and in `detach()`.
- `frames`: the shared frames of the shown result (tests); kept until `clear()`, a hint or a result of other data.
- `wrongPredictions` (`WrongPredictionsState` of `results-viewers.ts`): `none` without a shown result, `regression`,
  `allRight` (a classifier with no wrong row) or `rows` with the `Mismatches` (the frame, the scattered prediction).
  `show()` resolves to `true` once it mounted the result, `false` when a newer show or hint outdated it while the
  method's views were built; `wrongChanged` (an rxjs `Subject`) fires at the end of every unmount (a hint, `clear()`),
  after the frames are given back, in both modes. The Train view refreshes its panes on both.

`ui/results-layout.ts` (no DOM): `resultsLayout(kind, available, visualizeCount)` gives the rows, each a height, its
panel keys and their weights (the initial shares of the row's width). `kind` (`resultKindOf(target)`) is `regression` for a numerical target,
`binary` for exactly two non-empty classes, `multiclass` otherwise. `metrics` and `insights` are always available; any
other key the result lacks is dropped and an empty row disappears; a row keeps its
template height (`ROW_HEIGHTS` 350 / 350 / 450). Weights in brackets, 1
where none is given:

| kind | row 1 (350 px) | row 2 (350 px) | row 3 (450 px) |
|---|---|---|---|
| `binary` | `predictedVsActual`, `rocCurve`, `prCurve` | `insights`, `confusions` (1.5), `metrics` (1.5) | `features`, `correlation`, `classBalance` |
| `multiclass` | `predictedVsActual`, `confusions`, `perClass` | `insights`, `metrics` (1.5), `classBalance` (1.5) | `features`, `correlation` |
| `regression` | `predictedVsActual`, `residuals`, `distributions` | `insights`, `metrics` (1.5), `statistics` (1.5) | `features`, `correlation` |

Then `visualize:0`, `visualize:1`, ... in rows of at most `VISUALIZE_PER_ROW` (3), `VISUALIZE_ROW_HEIGHT` (350 px),
then `wrongPredictions` alone as the last row (`WRONG_ROW_HEIGHT`, 300 px; in no template), in the Evaluation view
only: the Train view's pane has no such panel (`wrongPredictionsAside`).

`mountRows(layout, panels)`: a row is a `ui.splitH(slots, null, true)` (`forge-results-row`, inline `height`) of slots,
`ui.box(panel)` each, so the splitter's dividers bind the slots themselves. A row whose signature (the keys and the
height) equals a mounted row's is reused: a slot that holds its panel already is left alone, another is emptied and
takes its panel (a panel the new layout uses elsewhere is moved out first, the two stable panels go back to the hint
host, the rest is disposed), so the widths and heights the user dragged survive; another row is built at its initial
sizes, and a mounted row that is not reused is emptied the same way. The rows go into a `ui.splitV(rows, null, true)`,
rebuilt only when the sequence of rows changes (its dividers bind the rows); a single row is mounted as is (a lone box
in a `ui-split-v` gets `flex-basis: 50%`). Platform facts this relies on (`js-api/ui.ts` `splitH` / `splitV`):

- once in the DOM, `splitH` sets each slot's `flexGrow` from the widths it measures (0 px in a hidden view), and on
  every size change of the row writes the rendered widths back as inline widths (`handleResize`), which can keep a
  passing layout; a drag sets both neighbours' widths and re-splits their `flexGrow` by the dragged widths. So the slots
  share the row by `flexGrow` alone (`flex-basis: 0`, `min-width: 0` on `.forge-results-row` slots): each slot is built
  with the growth of its weight and a width of `SLOT_WIDTH` (100 px) per weight unit, so whatever widths the splitter
  finds (the preset ones, or rendered ones in the same ratio) it derives the weights' ratio; a row whose slots all
  lost their growth (measured in a hidden view) gets the weights back;
- `splitV`'s `handleResize` (`ui.ts` ~1947) sets every row's height to `$(row).height()` plus a share of the size
  change, with no check that the root is in the document (`splitH` has one); `cash-dom` measures a detached or hidden
  element as 0 px, so switching to another view zeroed every row. The pane keeps each row's inline height while the
  rows are shown (a `MutationObserver` on the mounted rows' and slots' `style`, observed anew on every mount and
  disconnected when the rows go) and puts it back when it changes while they are hidden; a workaround to drop once
  `splitV` has `splitH`'s guard;
- the rows host is a `ui-div`, and the platform rule `div.ui-div > div.ui-box` (`ui.css`) makes a box in a div 400 x
  300 px: `div.ui-div.forge-results-rows > div.ui-box` sets the split root to the full width and its content's height
  (the sum of the rows), so the scrolling `forge-train-results` panel scrolls the rows and the splitters resize inside;
- `div.ui-box > div.ui-div` makes a panel (a `ui.divV`) fill its slot and scroll, so the title scrolled away with the
  content: Forge's `div.ui-box > div.ui-div.forge-results-panel` keeps the panel from scrolling (`overflow: hidden`,
  `!important` as the platform's); the viewer, the panel's last child (a `ui-box`, so 400 x 300 px by the same platform
  rule), fills the panel's width and the rest under the title (`width: 100%`, `flex: 1 1 0`, a grid's own height
  overridden), and in a row the Performance panel's body and the insights list do the same and scroll inside.

One frame, `sharedFrame([...columns, target, prediction, marks, score?])`, holds the user's columns where the method
saw them (no row skipped, no preparation step) and Forge's own columns: the prediction renamed `Predicted <target>`,
`residuals` (`residualsOf`, a regression) or `correctness` (a bool, right label or not; markers `true` circle border,
`false` cross; a classifier) and `score`. Forge's columns get a name neither the table nor the frame has (` 2`, ` 3`,
... appended). The panels (the built-in tool's titles and conditions):

| Target | Panel | Viewer |
|---|---|---|
| numerical | **Predicted <target> vs Actual** | `scatterPlot`: target by prediction, regression line |
| | **Residuals** | `scatterPlot`: residuals by prediction, regression line, y from `-m` to `m`, `m` the target's largest magnitude |
| | **Distributions of predicted and actual <target>** | `histogram` of Forge's own frame of 2N rows: `targets` (the target, then the prediction), split by `label` (`TARGET` / `PREDICTION`) |
| | **Statistics** | `readOnlyGrid` of **Statistic / Actual / Predicted** (`statisticsOf`, `0.000`), header tooltips, the statistic's term (`termTooltip(id)`) on **Statistic** |
| text or yes/no | **ROC Curve** (two classes: with Predict probability, or a method that returns class probabilities; `ResultsData.curves` present) | `scatterPlot` over Forge's own frame of `Threshold`, `FPR (1 − Specificity)`, `Recall (Sensitivity)`, `Mark` (`curveFrame` of the `rocCurve` entry of `CURVES`, from Crux's exact `ml.roc_curve`: one row per distinct probability or score plus the first `(0, 0)` at threshold Infinity, thresholds decreasing), as EDA's probabilistic MPO: a line (`linesOrderColumnName` `Threshold`, `linesWidth` 3) with the markers column `Mark` (`markersColumnName`; `meta.markers` `point` -> `dot`, one pixel whatever the size, `cutoff` -> `circle`; `markerDefaultSize` 8, explicit so a new frame does not resize them; `showCurrentPoint` draws the circle's outline; `legendVisibility: 'Never'`), automatic axis ranges (no `xMin` / `xMax` / `yMin` / `yMax`, so no range sliders; `autoLayout: false`), the dashed formula line `${Recall (Sensitivity)} = ${FPR (1 − Specificity)}` `Non-informative baseline`, the X and Y column selectors, no size or color selector; the frame's current row is the cutoff's point and its only `cutoff` mark (the last row whose threshold is at least the cutoff, as `replayPostprocessing` cuts `score >= cutoff`; set when the frame is built, `markCurves` then moves it: the previous row back to `point`, the new one to `cutoff`, `CurvePanel.marked`), none (-1, every mark `point`) without a cutoff (probabilities only); more classes: no panel; the panel title `ROC Curve (AUC = 0.912)`, the AUC-ROC of **Performance** (`summary.evaluation?.values.auc ?? summary.metrics.train.auc`), the area under the drawn curve |
| | **PR Curve** (the same cases) | the same scatter plot over `Threshold`, `Recall (Sensitivity)`, `Precision`, `Mark` (`curveFrame` of the `prCurve` entry, from `ml.precision_recall_curve`: thresholds increasing, the last point `(recall 0, precision 1)` at Infinity), automatic axis ranges, with the dashed horizontal `Non-informative baseline` `${Precision} = <pr.precision[0]>` (the lowest threshold predicts every row positive: its precision is the positive class's share of the rows); the current row and the circle the first whose threshold is at least the cutoff; the title `PR Curve (AP = 0.812)` from `averagePrecision` the same way |
| | **Per-class** (more than two classes, with `metrics.classes` or an evaluation's `classes`) | `perClassPanel(shown, summary)` in `buildShown`: `DG.Viewer.pcPlot` over Forge's own frame (`Shown.perClass`) of **Class** and a column per `PER_CLASS_AXES` id with a value (`precision`, `sensitivity`, `f1`, `auc`, named by `PER_CLASS_NAMES`: `Precision`, `Recall`, `F1 score`, `AUC-ROC`; an all-missing axis left out, so a method without class probabilities gets three) of the shown split (`perClassValues`: the evaluation's when there is one, else the validation's; labels: the union, the evaluation's first); **Class** colored with the target's row colors (`classColors`: `DG.Color.getRowColor` of each class's first row, a user color coding kept, `setCategorical`; a class the rows lack gets `getCategoricalColor`), `colorColumnName` **Class**, the plot's own per-axis ranges (`normalizeEachColumn` default), `showCurrentLine: false` (a click on a line draws nothing extra), `showFilters: false`, `showColorSelector: false`, `legendPosition: 'Top'`, `legendVisibility` `Always` when the class names plus `LEGEND_ITEM_CHARS` (3) per class come to at most `MAX_TOP_LEGEND_CHARS` (40) characters - one line in a third of the pane - else `Never`; in `viewers` like **Features** |
| | **Predicted <target> vs Actual** | `scatterPlot` of the first two numerical columns, colored by the target, markers by `correctness` (two or more numerical columns) |
| | **Confusions** | `confusionMatrix`: target by prediction (fewer than 10 classes) |
| | **Wrong predictions** (the Evaluation view; the Train view shows the same grid in its context pane, see "Train view context panes") | when a row is wrong: `wrongPredictionsGrid`, a `readOnlyGrid` of a second shared frame, every column of the table and the prediction spread over its rows (`scatteredColumn`; the same column when no row was skipped), filtered to the wrong rows, with the row header (the table's row numbers); header tooltip `The model's prediction for the row.` |
| | **Class balance** | `barChart` of the same frame: split and stacked by the target, the row count (`count`), so one bar per class in the class's own color (the target column's colors), the Stack, Category and Value selectors hidden; the kept rows only, as every viewer of the frame; no predicted bars |
| both | **Features** | `pcPlot` of the numerical feature columns (neither the target nor the prediction is an axis), colored by the target (2 to 20 numerical columns; with 0 or 1 the **Features** panel holds the grey line of `featuresNote` (`featuresNotePanel`, `forge-panel-note`) in place of both viewers; over 20 neither, no line) |
| | **Features correlation** | `correlationPlot` of the numerical columns (2 to 20, as **Features**) |
| | the method's name | the method's `visualize(df, targetColumn, predictColumn, model)` (on a shared frame of `columns`), one panel per element it returns (EDA's PLS: its viewers' roots), rows 4+; a failure is reported once (`reportError`, repeating) and the other panels are mounted |

The hovered row is linked both ways between each frame and the table: through `keptRows` (the frame's row `i` is the
table's `kept[i]`, the inverse `-1` for a skipped row), directly for the wrong-predictions frame; a value is set only
when it differs, and the events a set fires are not passed back (a skipped table row would come back as none). A
frame's extra parent changes nothing for the user's columns (`Column.parent` is the first one, the table).

Keeping the viewers: the pane keeps the shown result's data (table, kind, `columns`, `target`, `keptRows`), its frame,
Forge's columns, Forge's own frames of **Distributions ...**, **Statistics**, **ROC Curve** and **PR Curve** (each
curve with its viewer and title), the wrong-predictions frame and the viewer panels. A new result whose table and kind
are the same, with or without a score as before, with or without curves as before, the same kept rows
and the same columns and target (the same objects, or copies with the same name, type and values: a skipped row or a
preparation step gives new copies on every training) only refills: the new prediction and score are written into the
old columns in place (`copyInto` of `apply/apply-model.ts`, or `init` for a text column so its categories are rebuilt, then `fireValuesChanged`; only when the type and the length match, otherwise everything
is rebuilt; a score equal to the shown one, as after a threshold change, is not written; curves that are not the shown
object (a retrain: a new report) give the two curve viewers new frames, `viewer.dataFrame = frame` with the axes and the markers column set
again (each new frame has its own `Mark` column, the threshold already circled; `replaceCurves`; the viewers and their panels stay), while a re-cut keeps the result's `curves` object and
the frames), then the marks, the per-class values (each axis column `init` + `fireValuesChanged`, which the plot
redraws on; different classes or axes rebuild everything), the distribution values and the statistics are recomputed
in place, so the viewers redraw with their state (zoom, sizes) kept. A scatter plot recomputes its regression line only when the state of its inputs
changes (its columns, its filter's version, its settings: `getRegressionState`, `d4/.../scatterplot/features/
regression_line.dart`), not when the values of its columns do, so a regression refill fires the frame's filter
(`filter.fireChanged()`, the filter itself unchanged). **Wrong predictions** follows the new prediction: its scattered
column refilled and its filter re-set while a row is wrong, built when one becomes wrong, dropped (and its frame given
back after the mount) when none is. **ROC Curve** and **PR Curve** are on their own frames, so no refill of the
preview frame reaches them: a threshold change or a Predict probability toggle only moves their current rows and the
`cutoff` mark (`markCurves`: `set` of the two rows, then `fireValuesChanged`), and the title, the current row and the marks are set only when they change (on the
platform's ROC curve viewer, which shared the preview frame, every refill of the prediction and the marks redrew the
curve). A hyperparameter, Method, threshold or Predict probability change gives such a result; a change of the
data (Table, Target, Features, other skipped rows or imputed values, another task kind) builds
everything again. A panel that appears or goes (Wrong predictions, the method's own views) changes
only the rows it is in. A mount disposes the viewers it no longer shows with `ui.empty` of their slots and rows (the platform's
`Widget.kill`; `Viewer.close` works only in a table view); after a rebuild the previous result's subscriptions are
dropped and its shared frames given back (`releaseFrame`); a hint and `clear` do the same for the shown result. A
viewer or the **Wrong predictions** grid that fails to build gives its frame and hover links back before the error
goes on (the shown result stays).

## Train view context panes

`ui/train-panes.ts`. While a Train view is in front, the context panel shows its `TrainPanes` (`TrainView.panes`), a
plain object of kind `forge.train.panes` that knows the view only through a source (`title`, `runsPanel`,
`wrongPredictions`, `shownRun`: the Training runs row of the view's `shownModel`, which `showResults` sets with the
method once `resultsPane.show` resolved to `true` (mounted, not outdated) and then refreshes the panes; a hint clears
it, a failed show keeps the model before), rendered by `TrainPanesHandler` (`DG.ObjectHandler`, "Forge Train view
handler", registered once by `_initForge`; `isApplicable` checks the kind `forge.train.panes` (module-local) and a
`render` function, not the class, since the package-test bundle builds panes of its own copy; `getCaption` is
`caption()`, `renderProperties` is `render()`). `close()` drops the source, so a closed view's panes keep nothing of
it; `isClosed` reads that.

- **When it is current.** `TrainView.showPanes()` sets it with `setCurrentObject(panes, false, true)` (forced: a pane
  expanded within 2 s would drop a plain set) unless it is current already: `grok.events.onCurrentViewChanged` when
  the Train view becomes current (it fires during `addView`, so `openFor` needs no call of its own; a hidden context
  panel stays hidden, since the view only sets the current object and never opens the panel: the panes are there
  when the user opens it; switching to another view changes
  no current object), and a `mousedown` in the view. Anything the user makes current afterwards replaces the panes; leaving the
  view leaves them in the panel. `detach()` first calls `panes.close()` (a later render, as from the panel's back
  button, says `The Train view is closed.`) and, when the panes are current, sets the current object to null.
- **The accordion.** `ui.accordion('forge.train.panes')` (its key keeps each pane's expanded state per user). Its title
  area (`addTitle`, so the platform's title style and indent: an 18 px grey label) holds the model icon and
  `<Method>: <table>` (`<table>` while no model is shown) and, under it, the shown run's quality as the results
  heading's verdict shows it: `RunInfo.statusOf(quality)` (the state's check or `!` and word in the state's
  `forge-card-ok|warn|bad` colour) and `qualityText` (the quality tooltip's text), the quality the source's
  `quality(run)` gives (the Train view passes `ModelCards.qualityOf`: the heading's, so after a re-cut it is the shown
  result's; `RunInfo.qualityOfRun` without one), and rebuilt only when the shown run or its quality changes; no
  quality (no model, no
  Training runs row, no state), no lines. The structure follows NCA's context panel
  (`packages/NCA/src/views/nca-mapping-pane.ts`: the title and a status host in one `addTitle(ui.divV(...))`, the
  host's margin `8px 0`), hence `forge-train-status` (that margin, a 4 px gap; the status
  keeps its place at the start) and `forge-train-status-text`
  (wrapping). The title area's platform rule
  shifts every `.grok-icon` 16 px left and makes it 16 px wide (`accordion.css`, `.d4-accordion-title ... .grok-icon`),
  which put the check at the title icon's x and the word past the text's edge; a `forge.css` rule resets it inside
  `forge-card-mark`, so the mark starts at the text's left edge and the word 4 px after the mark.
  Then four panes, `allowDragOut: false` (a dragged-out copy would never be refreshed), lazy: **Method settings**
  (`SETTINGS_TITLE`), `expanded: false` the first time (no stored state for it: older stored states
  hold only the others), filling a new `ui.divV` host; then **Wrong predictions**, **Best model search** and
  **Training runs** (titles: `PANEL_TEXTS.wrongPredictions`, `SEARCH_TITLE` and the module's `RUNS_TEXTS` pair),
  expanded the first time, each filling a new `forge-pane-fill` host. **Best model search** is
  hidden (its pane's root `display: none`) while the source's `found()` gives no search (`hasSearchPane` reads it; see
  "Found models and Best model search"). Afterwards each pane keeps the state the accordion stored. Header
  tooltips (`bindHeaderTooltip`, a text or an element builder; the terms without value lines): the `hyperparameters`
  term, the `wrongPredictions` term, the `bestModelSearch` term and `The trainings of this view,
  newest first; click one to set its inputs again.`; the search's chart pane `termTooltip(SearchResults.chartTermOf(
  search))` and the Leaderboard pane the `leaderboard` term.
- **Method settings.** Hidden (its pane's root `display: none`, so it comes back in place, first, with its expanded
  state) while `RunInfo.hasSettings(shownRun())` is false (the rule a row's `headKind` uses too): no model
  shown, a shown model without a Training runs row, or a method without visible settings; `showPanes` sets it and
  **Wrong predictions** from `render()` and `refresh()`, `hasSettingsPane` reads it. Its content (`fillSettings`) is only the shown run's
  `RunInfo.settingsTable(RunInfo.settingsOf(run))` (the kind stays in a row's Model tooltip): a headerless
  `ui.table` (`d4-item-table`, `forge-settings-table`), one setting a row (`MethodSetting`: the `camelCaseToSentence`
  caption `ui.input.forProperty` gives, the value, defaults included, and the property's `description`, shown as
  plain text on both the name and the value, not in the Manual input's `describeSetting` format), names `--text-color-light`, no wrap, 10 px
  before the value. Not `ui.tableFromMap`: its names take no pointer events (`d4-info-table`), so their descriptions
  would never show. The content is rebuilt only when the shown run changes (`settingsRun`, as the header's
  `headerRun`), so a refresh for the same run never replaces a hovered value; the fill takes `source.shownRun()`, as a
  pane stored expanded fills during `render()`. `settingsLines` reads `<caption> <value>` per row (none while empty).
- **Grids per render.** The context panel kills every widget it holds on each change of the current object, so the
  panes keep data only (the runs frame in `RunsPanel`, the mismatches frame in `ResultsPane`) and every render builds
  new grids (the public `runsGrid` / `wrongGrid`): **Training runs** is `runsPanel.grid()` (up to 10 rows high; null
  without a run) or `No trainings yet.`; **Wrong predictions** is hidden for a regression (`regression`: its pane's
  root `display: none`, so it comes back in place, between **Method settings** and **Best model search**, for a classifier; `hasWrongPane` reads it; with no model
  shown it stays, with its line) and else is one line (`TrainPanes.wrongLineOf(state)`), for `rows` under
  `wrongPredictionsGrid` (up to 5 rows high) with `allowChangeCurrentObject` false: `No model is shown.` (`none`), `No
  wrong predictions on the training rows.` (`allRight`), `<k> wrong predictions on the training rows.` (`rows`, `1
  wrong prediction` for one; `<k>` is the frame's filtered count).
  Every line of the panes is a plain `ui.divText`, as the comparison handler's line under its title (no Forge class).
  A hover in that grid reaches the table through the frame's links.
- **Refresh in place.** The newest render's title and hosts are remembered (`reset(rendered)`, shared by `render()`
  and `close()`); one `refresh()` (after every run the view adds, after a Table change, after a show that mounted,
  and on `resultsPane.wrongChanged`: a hint, a clear) sets the title and the quality, shows or hides **Method
  settings** and refills it in the document for another shown run, refills **Best model search** in the document when
  `found()` changed, else only moves its current rows (`searchResults.setCurrent(foundCurrent())`), and refills each of
  the other two in the document only when its grid is not over the frame it should show (`isOver`, by the frames'
  `dart`: the runs frame, the mismatches frame, or none); a mismatches frame that refills in place keeps its grid (it refits its height) and only
  the line is set again. A failure is reported once at this boundary (`reportError`) and never reaches
  `ResultsPane.show`.

## Run Evaluation

`ui/evaluation-view.ts`. `runEvaluation(model)` (the Performance button; a UI boundary, `reportError`) loads the model
(`loadedModelOf`) and finds data with known targets with `storedTrainingTable` (`training/evaluation.ts`, shared with
`Forge:evaluateModel`): a stored reference (`storedDatasetRef` -> `openDatasetRef`), else the uploaded copy
(`grok.dapi.tables.getTable(dataset_table_id)`); neither adds the table to the workspace. Such a
table is evaluated on its exact column names (`exactMapping`) and its column `target_name` (none: `The data source has
no column '<target>' the model predicts. Choose another table.`). A model that keeps neither gets
`evaluateModelDialog(model, loaded, tables)` over the open tables it fits (`applicableTables`; none: `No open table has
the columns the model needs. Open its training data or a similar table.`): **Evaluate model** with **Table** (the
current table when listed, else the first) and **Target** (the columns `compatibility` accepts for the stored target
schema, `targetSchemaOf(model.target)`, else a `double` for a regression and a `string` otherwise; `target_name`
preset when it passes), refilled on a Table change; OK, kept disabled by a `ButtonGate` (`Choose a table.` / `Choose a
target.`), evaluates with `suggestMapping`.

`EvaluationView` (a `DG.ViewBase`, tab `Evaluation: <model>` with the model icon) holds a `ResultsPane` (`resultsPane`)
in a scrolling `forge-train-results` panel: the same rows as a training, the **Performance** header without a loader.
`EvaluationView.open(model, loaded, table, target, mapping)` adds the view, shows `Evaluating the model...` and runs
`evaluateModel` under the cancellable task-bar progress `Evaluating <model>` (closed when it ends). A cancel
(`progress.canceled`; the batch loop's message is not read) shows `Evaluation was cancelled.` and closes the view;
another failure is reported and closes it. The result goes to `ResultsPane.show` with the stored summary
(`storedSummary`, as Performance reads it) plus `evaluation` (the values, the table's name, the kept rows, the
skipped ones and the per-class `classes`) and the result's `curves`, so the grid has the **Evaluation** column,
**Per-class** shows the evaluation's values, the bullets end with `Evaluation: <table> (<rows> rows)` and
the result insights read the evaluation's values; `rows: 'evaluation'`, so the prediction panels say `On the evaluated
rows` (see "Results"); the positive class is the stored one, else the options'. The view's
`detach()` clears the pane (its frames given back); a result that comes after the view closed is dropped. The evaluated
table is held by the view only; no column is added and no application is recorded.

## Saving

`storage/model-store.ts`. `saveModel(fields, blob)` writes the blob to
`System:DomainFiles/forge/model/<uuid>/model.bin` first and then inserts the `model` row with
`blob = file://<that path>`. A failed insert leaves an unreachable file, never a row without its blob.
`deleteModel(id)` soft-deletes the row; it deletes a folder only when `blob` matches
`file://System:DomainFiles/forge/model/<uuid>/<file>`, and then exactly `System:DomainFiles/forge/model/<uuid>`. Any
other value (a file picked in the generic row editor elsewhere, an empty segment, `..`, no blob) leaves the files
alone. It also deletes the uploaded copy of a `copy` model (`deleteTrainingCopy` of `dataset_table_id`, see "Storage
modes"); both deletes are tried whatever the other does, the first failure is thrown after the row is gone, and
`modelsChanged` fires anyway. `saveTrainedModel(model)` is the save of a training, shared by the ribbon **Save** and
`Forge:trainModel`: `copy` uploads the user's feature and target columns first (`uploadTrainingCopy`) and, when the
save then fails, deletes the copy (`deleteTrainingCopy`; its own failure is dropped) before rethrowing the save's
error; `reference` stores the origin it is given; then `saveModel` and `linkTrainingRun`. Nothing is uploaded
without `copy`. A `linkTrainingRun` failure is thrown after the row is written and keeps the model (and its copy): the
view's **Save** is enabled again, so a second Save makes a second model, and `Forge:trainModel` throws with the model
saved and returns no `modelId`. `findModelRow(idOrName, columns)` resolves a model for the API functions: the visible model with that
id (a uuid) or that name, read in one query of at most two rows ("No Forge model 'X' is available to you." /
"Several models are named 'X'. Use the model id."). In the UI, the ribbon **Save** asks for Name, Description, Tags
and **Data storage**, then calls `saveTrainedModel`; the catalog's delete and **Delete model** call `deleteModel`.
Both storage functions fire `modelsChanged`.

**Data storage in the Save dialog** (`StorageOffer` of `saveModelDialog`): a radio (`forge-inline-radio`, tooltip `What
the model keeps of its training data.`) of `Reference` (only when `datasetRefOf(table)` gives a reference; then the
default), `None` (the default otherwise) and `Copy`, with one `forge-note` line under it that follows the choice:
`A link to <path | query name | a script> is saved; the data stays where it is.` / `Only a summary of the
data is saved.` / `The training columns (<N> rows) will be uploaded to the server.` (N: the table's rows); there are no warnings
about a model file with training rows or a method that runs on the server (a platform setting is planned).
OK passes the choice (`StorageChoice`; `reference` carries the reference the dialog offered, so `datasetRefOf` runs
once per Save) to `saveModelAs(info, choice)`, which saves through `saveTrainedModel` (above).

`model-fields.ts` builds the row payloads: `modelFieldsOf` (the storage mode and its `dataset_ref` or
`dataset_table_id` from a `ModelStorage`, `has_training_rows` from the method (`hasTrainingRows`), feature and row
counts, dataset name, the tags as their column text, see "Tags") and `trainingRunOf`. The json-column types are listed
in "JSON column shapes" below.

**Dataset fingerprint** (`dataset-fingerprint.ts`), the only trace of the training data on the server, computed in
the browser over the features in training order and the target last: `rowCount`, `columnCount`, an 8-hex-digit hash
and per column `name`, `type`, `missingCount`, plus `min`/`max`/`mean` for numerical columns and `categories` for
text and boolean columns with up to 20 of them. The hash is FNV-1a (32 bit) over each column's name and type and
then its data: the raw buffer cut to the column length for numerical columns, the values as text otherwise (bigint
columns as text). It depends on the column order.

## Application pipeline

`apply/apply-model.ts`. `loadModel(idOrName)` reads, in one query (`findModelRow`, see "Saving"), the
`APPLY_COLUMNS` of the model with that id, or of the one visible model with that name ("No Forge model 'X' is
available to you." / "Several models are named 'X'. Use the model id."). `loadedModelOf(row, engines)` then refuses, in this order, a row without a blob ("has no model
file"), a blob outside Forge's own `forge/model/<uuid>/` layout (`ownBlob` in `storage/model-store.ts`), a row
without a `{name, type}` feature list, and an engine that is not discovered or incomplete ("The method 'X' is not
installed. Install the <package> package."). The result (`LoadedModel`) holds the row, the engine, the features a
table must provide (`requiredFeaturesOf`: the row's feature list without `options.skippedColumns`, which the model
keeps as the record of the user's choice but never needs), the options (`preparationOptionsOf`), the blob path and,
for a classifier (`task` `classification`) whose stored target (`targetSchemaOf(row.target)`) is an integer column,
`predictionType` `int`: its method learned the text class column, so its labels are text; the target is the row's
`target_name`.

An `ApplyRequest` is the model, the table, the column mapping, the batch size (`DEFAULT_BATCH_SIZE` 10000) and the
missing-value settings. `applyAndRecord(request, source, progress?)`:

1. Refuses the request when `mappingProblems` reports anything or the table has no rows (`checkApplyRequest`); a
   refusal is not recorded.
2. Takes the feature columns (`featureColumns`, `apply/feature-columns.ts`): the mapped columns of the table in training
   order, the table's own. A column whose name differs from its feature is a renamed copy: renaming the table's
   column would rename it in the user's table, and the engines find features by name.
3. `prepareMissingValues` without a target (see "Missing values"); every row skipped is a `ForgeError` ("Every row
   has a missing value in the columns the model needs, so nothing can be predicted. Fill the missing values or
   choose Impute.").
4. `replayPreprocessing` (see "Preparation") replays `options.preprocessingInfo`: one-hot with the recorded training
   categories, or the applied data's for a model without the record; without steps the columns themselves are used.
5. Reads the blob and calls the engine's `apply`: once on the columns themselves when they fit one batch, otherwise
   once per batch of rows (a copy each, of a range mask built from a word array), the results written into one column
   (numerical predictions through their raw data). Before and after every call a cancelled progress
   indicator stops it ("Application was cancelled."), so a cancel during the only or the last call stops it too;
   after every call the progress shows "Rows a-b of n". At most
   every 50 ms the loop gives the event loop a turn (`yieldToEventLoop`), so a click on the cancel and the progress
   repaint get through: fast engine calls resume as microtasks and would otherwise hold the page to the last batch.
6. `replayPostprocessing(raw, options, probabilities)` (see "Preparation"): `binary-classification` (a model of the
   former regression mode): scores at or above `binaryClassificationThreshold` become `positiveClass`, the others
   `negativeClass`, in a column of `targetType`; `compact()` then drops the unused `''` category the new text column
   starts with; `class-probabilities`: the labels of the class probabilities.
7. With `predictionType`, the labels are converted to it (`convertTo(INT)`: `'0'`/`'1'` become 0/1), so the
   prediction column has the type of the target. With skipped rows, the predictions are spread over a full-length
   column (`scatteredColumn`); skipped rows stay empty.
8. Names the column `predictionName(table, target)`: `<target> (predicted)`, or `<target> (predicted 2)`, ... when a
   column of that name exists (ignoring case); tags it `predictive.model` = the model id (`PREDICTION_TAG` in
   `constants.ts`, the tag the platform's earlier tool wrote too), describes it (`meta.description`, first in the
   column's tooltip, which then lists the tag) `<target> predicted by <model name>` and adds it to the table. A model whose options record `class-probabilities` and whose method
   returned probabilities then adds, after it, the positive class's column (`positiveClass` recorded and among the
   classes) or one per class, each spread over the kept rows as the labels are, named `probabilityName(table, target,
   class)` (`P(<target> = <class>)`, `P(<target> = <class>) 2`, ...; both names come from `freeName`), tagged the same way and described (`meta.
   description`, the grid's header tooltip) `Probability that <target> is <class>, predicted by <model name>`:
   `ApplyResult.probabilityColumns` (empty otherwise). `recordApplication` keeps `column_name` = the label column.

Steps 2-6 are `predictRows(request, progress?)`, which adds nothing to the table: it returns `RowPredictions`, the
columns the method got, its own output (`raw`), the labels (`raw` with the postprocessing replayed, `raw` itself
without a step), `keptRows`, `skippedRows`, the blob read and the class probabilities of the kept rows. `targetSchemaOf(model.target)` reads a stored target
schema with its categories.

**Evaluation** (`training/evaluation.ts`). `evaluateModel(request, progress?)` measures a saved model on a table whose
`target` column holds the actual values (an `EvaluationRequest`: the `LoadedModel`, the table, the target, the column
mapping, the positive class): `checkApplyRequest`, then `predictRows` with the default batch size and the
missing-values mode the model was trained with (`missingValuesOf`, see "Missing values"); the target is the given column, or a copy of its kept rows
(`columnRowCopy`), and for a model with `predictionType` (a classifier of an integer target) of an integer column its
class column (`classColumnOf`), which the text labels are measured against. A model of the former regression step (`binary-classification`) is measured on its scores: the
classification metrics of the labels with the positive class (the request's, else the options') plus `auc` and
`averagePrecision` of the scores (`measure` with no probabilities and the scores as `score`), but no `logLoss` or
`brier` (scores are not probabilities, so they are not passed as probabilities), the scores coming back as `score`; any
other model, one saved with `class-probabilities` too (its labels already cut by the replay), uses `measure(taskOf(target), ..., rows.probabilities,
true)` (`taskOf`: regression for a numerical target; `auc` of the class probabilities when the method returned them:
the positive class's column for two classes, else the macro average). A
row without an actual value is left out by the metrics. The `EvaluationResult` holds the columns, the target and the
prediction of the kept rows, `keptRows`, `skippedRows`, `rowCount` (the kept rows), the metric `values`, the blob,
`positiveClass` (the request's, else the options'), `probabilities` (the class probabilities of the kept rows, when
the method returns them), `classes` (`classValuesOf` of the report) and `curves` (two classes with a probability or
score). Nothing is added to the table and no application is recorded.

No step writes into the table's columns: the engines read their inputs and return new frames, the replay builds new
lists with Forge's own one-hot columns, and the imputer only gets copies of the columns it fills. The pipeline builds
no frame of its own; the imputer's and the engine's frames are given back by the calls that build them. The raw
engine call
(`apply` in `engines/engine-calls.ts`) takes the prediction column out of the engine's result frame, so the user's
table is the column's only parent (`column.dataFrame` is the table). The first column is the prediction; the
`proba_<class>` columns after it are the class probabilities (`EnginePrediction` `{prediction, probabilities?}`, taken
out of the frame too); other columns are dropped. `predictInBatches` concatenates the probabilities of the batches
(the first batch's classes: a model gives the same ones in every batch) and `predictRows` returns them as
`RowPredictions.probabilities`; the application adds the prediction column only.

After the pipeline, `applyAndRecord` writes one `application` row (`apply/application-store.ts`, which then fires
`applicationRecorded` with the model's id): `completed` with
`column_name` and `skipped_rows`, `cancelled` when the progress indicator was cancelled, `failed` with the error
otherwise; always `model_id`, `table_name`, `row_count`, `source` and `duration_ms`. When the pipeline failed and the
record cannot be written either, the pipeline's error is the one thrown. `applyWithProgress(request, source)` runs
`applyAndRecord` under the cancellable task-bar indicator "Predicting <target>", closed when it ends; the Apply dialog
and `Forge:applyModel` (with `showProgress`) use it.

## Column matching

`apply/column-matching.ts`. A `ColumnMapping` maps a feature name to a table column name.

**Compatibility** (`compatibility(feature, col, method)`), one rule for every path: a numerical feature accepts any
numerical column except bigint ("'X' holds very large whole numbers, which <method> cannot read. Convert the column
to a decimal type or choose another column.") and dates or other kinds ("'X' holds dates but 'F' needs numbers.
Choose a column with numbers."), by the same `isReadableNumber` rule and `bigIntProblem` sentence as training (which
says "no method can read" there, since rules 4 and 7b hold for every method); a
semantic type the column lacks is only a hint ("'X' is not marked as <SemType>; check that it is the same kind of
value."). A text, boolean or date feature needs a column of the same type ("'X'
holds numbers but 'F' needs text. Choose a column with text.") and, when the feature has a semantic type, the same one
("'X' is not a <SemType> column, which 'F' needs. Choose a <SemType> column."). Semantic types compare ignoring case;
a feature without one accepts any column of the right kind.

- `exactMapping`: the column named like the feature, ignoring case (`DataFrame.col`, whose name lookup ignores case;
  a table cannot hold two names that differ only in case); without one, every column whose name contains
  `<feature>=` maps to itself (a pre-encoded one-hot column). No compatibility check.
- `suggestMapping`: compatible exact names first; then the Hungarian assignment (ported from the built-in tool's
  `MatchingSolver`) over the remaining features and compatible columns, with `nameDistance` as the cost and no pair
  above `MAX_NAME_DISTANCE` (0.3); when it has no solution, each feature takes the closest free column within the
  threshold. Features without a close column stay unmapped. `nameDistance` is the Jaro-Winkler distance of the
  lower-cased names (Levenshtein for one-character feature names), from `DG.StringUtils`. `isSuggested` is true when
  every feature gets a column.
- `mappingProblems(features, mapping, table, method)`, per feature in order: "Choose a column for 'F'." (unmapped,
  `isUnmapped`), "The column 'X' is no longer in the table. Choose another column for 'F'.", the compatibility error,
  "'X' is also used for 'G'. Choose a different column." (on the later feature).

## Apply dialog

`ui/apply-model-dialog.ts`. `openApplyDialog(table, {modelId?, switchToTable?, preferredTable?})` is the boundary of
`forgeApply` (the core's `ML | Models | Apply Model...`; the current table), of a model's **Apply...** (`openModelApply`: the current
table, else the first open one, and the catalog's **Applicable to** as `preferredTable`; that table's view after
applying) and of the table pane's run icon (the pane's table, also as `preferredTable`);
without a table it says "Open a table first.". It calls `applyModelDialog({table,
modelId?, switchToTable?, preferredTable?})`, which reads up to 10000 visible model rows once (`MAX_MODELS` of
`constants.ts`), only the
columns applying needs (`APPLY_COLUMNS`; no models: "No Forge models yet. Train and save one with ML | Models |
Train Model... first.") and discovers the engines once. With a `modelId` among them, the dialog opens on `presetTable`:
`preferredTable` (the catalog's **Applicable to**) while it is open, else the current table if the model fits it
(`applicableTables`), else the first open table it fits, else `table`; without one (`forgeApply`) on `table`.
The dialog **Apply predictive model** has:

- **Table** (`Table to add the prediction to.`): a change re-orders **Model**, keeps the chosen model and re-prefills
  the rows; the table's column add and remove events re-check the rows while the dialog is open, through a change
  event of **Batch size**, so the dialog's own Enter check (refreshed only on input changes) follows too.
- **Model** (`Saved model to apply.`): labels are unique (`modelLabels`): the model name, with ` (YYYY-MM-DD HH:mm)`
  when models share a name, to the second when they share the minute too, then ` #2`, ` #3`, ... in creation order;
  the dialog keys the models by these labels. The models that fit the table (`isSuggested` over the row's
  `requiredFeaturesOf`, computed once per distinct list) come first, newest first in each group; the default is
  the preset model, else the first. A
  model `loadedModelOf` refuses shows its message instead of the rows, and the same message marks **Model**.
- **Columns** (a `CollapsibleGroup`): the summary `N of M matched` (features without a mapping problem out of the
  model's `LoadedModel.features`, so the columns Skip unique categories left out are neither asked for nor counted) and,
  inside, one column input per such feature, captioned with the feature name, in a block (`forge-apply-rows`) that
  scrolls past 40% of the window height (at least 160 px). It starts collapsed when every feature has a valid column, expanded
  otherwise; the summary turns red while any feature has a problem, and a row validated with an error expands it.
  The list offers only columns `compatibility` does not refuse; the prefill is `suggestMapping`; the tooltip is
  "Table column used as the feature 'F' (<kind>)." plus "'X' has N missing values." and a semantic-type hint when
  they apply. The validator is the row's `mappingProblems` message. The dialog keeps every input it was given, so one
  input per feature name is reused across models; an input of a feature the chosen model lacks is emptied and made
  nullable. Folded rows are still validated by the dialog and still gate **OK**. The rows block opens scrolled to the
  top: the dialog focuses the input it was given last on `show()`, so the rows are given to it before the other
  inputs, and the scroll is reset when the rows are rebuilt or **Columns** opens.
- **Missing values** with **Neighbors** and **Distance** (see Components), following the mapped columns; its validator
  is `missingValuesProblems` for Impute. It stays outside the groups. It is preset to the mode the model was trained
  with (`restore(missingValuesOf(model))` once the model's rows are filled), and hidden when that mode is `keep`: the
  rows with gaps are then predicted.
- **More options** (a `CollapsibleGroup`, collapsed): **Batch size** (10000, 1..100000, tooltip
  `termHtml('batchSize')`); an invalid batch size expands it.

After every change the dialog recomputes the problems, re-validates the visible inputs and disables **OK** with the
first problem in form order as its tooltip (the model refusal, the rows' messages in feature order, then any other
invalid input). The gaps of the mapped columns are counted once per change and feed both **Missing values** and the
rows' tooltips. **OK** closes the dialog at once (its handler only starts the work, as the built-in dialog did) and
runs `applyWithProgress(..., 'ui')` from `applyAndReport`, outside the form, so the running application does not hold
the form; then it shows "Added the column "C" to T." ("...; N rows skipped (missing values)." when rows were
skipped) and, from the catalog, switches to the table's view. Errors go to `reportError` (a cancel is the yellow
"Application was cancelled.").

## `Forge:applyModel`

`applyModel(model, table, columnNamesMap?, showProgress = true) -> table`, for scripts and other packages, never opens
a dialog: `runApplyModel` resolves the model by id or name and, in `apiMapping` (shared with `Forge:evaluateModel`),
maps the features by exact names, overlays the given `columnNamesMap` pairs, and refuses the mapping problems before
any work, the unmapped features in one sentence first
("The table has no column 'a' the model needs. Map it in columnNamesMap." / "The table has no columns 'a', 'b' the
model needs. Map them in columnNamesMap."). Missing values are handled in the mode the model was trained with
(`missingValuesOf`, see "Missing values"); batches of 10000 rows; with
`showProgress` a cancellable task-bar indicator "Predicting <target>". The application is recorded with `source: api`.

## `Forge:trainModel`

`trainModel(table, target, features?, method?, hyperparameters?, options?, name?, description?, tags?, storage =
'none', showProgress = true) -> object`, for scripts, other packages and fixtures, is the Train view's pipeline
without the view (`runTrainModel` in `training/train-api.ts`; the view and the function share, from
`training/train-model.ts`, `trainingEngines`, `problemMessages`, `checkSelection`,
`prepareTraining` and `trainModel`, from `training/k-fold.ts` `DEFAULT_VALIDATION` and `DEFAULT_SEED`, and
`defaultFeatures`, `DEFAULT_STEPS`, `defaultOneHot`, `thresholdProblem`,
`modelNameOf` (`NO_NAME`; the name is written trimmed) and `saveTrainedModel`):

1. The target and the features by name ("The table has no column 'x'." / "The table has no columns 'a', 'b'."); without
   `features`, `defaultFeatures`.
2. The method by name among the complete methods ("No method 'x' is installed. The methods are: ..."); without one,
   the check starts with XGBoost (`PREFERRED_ENGINE` in `train-model.ts`) and takes the method it suggests (`best`), as the view does.
   `auto` (`isAuto`) does the same for the selection's checks; the suggestion is not trained: Find best model
   chooses the method (steps 6-7). `hyperparameters` with `auto` are refused (`The hyperparameters cannot be given
   with method auto: every method starts from its defaults.`).
3. `options`, narrowed key by key (`OPTION_NAMES`; an unknown key is refused with the list) to the view's defaults:
   `missingValues` left unset when not given (the selection's `missingValues` is then undefined and
   `selectedMissingValues` gives the training method's `defaultMissingValues`: `keep` for a method that handles
   missing values, with or without gaps, else `skip`; `impute` with `neighbors` and `distance` checked against
   `Eda:knnImpute`'s inputs, its defaults otherwise; an explicit `keep` for a method that does not handle missing
   values is the check's Missing values problem, `needsRowsWithoutGaps`: when the suggestion replaces the chosen
   method, the selection is checked again against the suggested one), `oneHot` `defaultOneHot`, `skipUniqueCategories` `true`, `predictProbability`
   `false` (kept with `search`; refused unless the task is classification), `task` the target's
   (`targetTasksOf(target).task`; `classification` or `regression`, else `The option 'task' needs classification or
   regression.`; a task the target cannot take is the check's problem 5d),
   `threshold` `DEFAULT_THRESHOLD` (`cutoff` accepted as its old name: the unknown-key check takes it on top of
   `OPTION_NAMES`, which the "Unknown option" list shows, then becomes `threshold` when that is absent, so `threshold`
   wins when both are given; with Predict probability on two classes, 0..1 or the
   view's `Enter a number from 0 to 1.`), `thresholdMetric` `f1` (`DEFAULT_THRESHOLD_METRIC`; one of
   `BEST_THRESHOLD_METRICS`, else `The option 'thresholdMetric' needs one of: f1, balancedAccuracy, mcc, accuracy.`;
   the steps carry it only when neither `threshold` nor `cutoff` is given, so the training optimizes the threshold and
   the run and the model store the metric; a completed run's record takes the result's options), `seed` 42 (`DEFAULT_SEED`), `scheme` `kfold`, `folds` 5, `testFraction` 0.2 (0.05..0.5),
   `stratified` `true`, `shuffle` `true` (`DEFAULT_VALIDATION`), `search` none (`searchChoiceOf`:
   an object of `metric` (a search metric of either task; the task's check is `searchPlanOf`'s), one limit:
   `budgetSeconds` (whole, >= 1) or `maxTrials` (whole, >= 1), never both (`The search options 'budgetSeconds' and
   'maxTrials' cannot be combined: choose one limit.`; neither: 60 s), `strategy` (`equal` or `halving`), `methods`
   (`The search option 'methods' needs a list of method names.`) and `topK` (whole, >= 1), anything else refused with
   that key list; `strategy`, `methods` or `topK` without `auto`: `The search options 'strategy', 'methods' and 'topK'
   need method auto.`). With `auto`: `search` defaults to `{budgetSeconds: 60}`, `missingValues` to `skip`, and `keep` is refused (`The option 'missingValues'
   keep cannot be used with method auto. Use skip or impute.`).
4. The save, checked before any work: a blank name ("Enter a name for the model."), an unknown storage, `reference`
   without `datasetRefOf(table)`.
5. `checkSelection`; every problem goes into one `ForgeError`, target and features first (an ID-like target, or a
   text target with more than 100 classes, is refused there: problems 5b and 5c; nothing is recorded).
6. With `predictProbability`, a final method without `givesProbabilities` is refused (`<Method> gives no class
   probabilities, so Predict probability cannot be used with it.`; not under `auto`). Under `auto`, `autoEngines`
   picks the methods: the pool is `searchableEngines(check.engines)`; each name of `search.methods` must be installed
   (`engineNamed`), in the pool (`<Method> cannot take part in the search: it runs on the server.` / `...: it cannot
   learn from this selection.`), and pass `exclusionOf` (`search.ts`, the rule the Find block's Candidates use, each
   caller with its own words): give probabilities while `predictProbability` is on (the sentence above) and have
   them under a score metric (`isScoreMetric`: `<Method> cannot take part in the search: it gives no class
   probabilities, which <Metric> needs.`; a method with a probability input always has them); without `methods`, the
   pool minus those two kinds and minus what `isUncheckedByDefault` leaves unchecked on the table's row count (SVM above 1000
   rows), and under a quick limit (`isQuickLimit`: a trial limit or `QUICK_BUDGET_SECONDS` or less) `quickEngines` of
   it (`isQuickMethod`); `bestCandidates` of the result. The hyperparameters: `defaultHyperparameters`
   overlaid with the given ones, each checked against its `train` input of `visibleHyperparametersOf` (an unknown
   name with the list of settings, so SVM's `probability` is refused; the kind, a whole number for an int,
   `min`/`max`, `choices`), then `withProbabilityInput(engine, ...)`, so the training, `searched`
   and the run record carry the method's probability input, always on.
7. With `showProgress`, the task-bar indicator `Training <Method> model` (cancellable) is the `LoopProgress` of
   `trainModel`; `prepareTraining`, then `trainModel`. With `search`, `searched` first runs the search on the prepared
   request (see "Search": the indicator `Tuning <Method>` or, with candidates, `Finding best model`, then a new
   `Training <Method> model` of the winner) and `trainModel` gets the search rows with the winner's method
   (`request.engine`: also the saved model's and the result's `method`), its settings, `holdOut` and `search`.
8. The `training_run` row (`source: api`): `completed` with the metrics; `cancelled` or `failed` (with the error)
   before the error is rethrown. A refused input or a failed preparation records nothing.
9. With a name, `saveTrainedModel` with the user's feature and target columns, which links the run; nothing is
   uploaded without `storage: copy`. When the link fails after the row is written, the error is thrown with the model
   saved, so the caller gets no `modelId` for it (the model is found by its name).

It returns `TrainModelResult` (`modelId` or null, `runId`, `name`, `method`, `task`, `target`, `features`, `rowCount`,
`skippedRows`, `seed`, `metrics` with the quality's facts (`dummy`, `rows`, `classRows`, `majorityClass`, `proxy`,
`r2Se`), for a classifier `classes`, and `test` after a search with a hold out, `quality`
(`qualityReportOf(runQualityOf(metrics, search), target, insightContextOf(...))` of the run's splitting, search, Predict
probability and Best threshold by, with `sentence` and `insights`, see "Insights"; null
without a state), and `search` after a search) and adds nothing to the table. Errors are rethrown unchanged (`trainAndSave` records
a failed or cancelled run first): `ForgeError` texts reach the caller as they are.

## `Forge:deleteModel`

`deleteModel(model) -> id` (`runDeleteModel` in `storage/model-store.ts`): `findModelRow` resolves the id or the
unique name with the row's `blob` and `dataset_table_id` (one read), then `deleteModelRow` deletes that row as the
catalog's delete does (`deleteModel(id)` reads the row itself first): the row, its own blob folder, its uploaded copy; the
application rows go with the row (`onDelete: cascade`), the training runs keep their rows without the model
(`setnull`). The server's refusal of a row the caller may not delete passes through unchanged.

## `Forge:listMethods`

`listMethods(table?, target?, task?) -> dataframe` (`runListMethods` in `training/train-api.ts`, which adds the table's
columns to `methodList` of `engines/method-list.ts`) lists the complete methods
(the ones `trainModel` accepts) in discovery order as the frame **Methods**:

1. `methodColumns` gives five columns (Method, Package, Method type, Roles, Hyperparameters). The frame is built at
   once
   (`DG.DataFrame.fromColumns`) in the order below.
2. **Runs on** (`server` when `isServerEngine`, else `browser`), **Semantic types** (`declaredSemTypesOf`: the `train`
   function's `meta.mlsemtypes` in its own spelling, trimmed, each once ignoring case, joined with `, `; empty without
   it), **Keeps training
   rows** (`hasTrainingRows`) and **Retrains live** (`isLiveUpdate`) go after Method type; **Settings** last: per method the json text of
   `methodSettings(engine)`, one `{name, type, default?, min?, max?, choices?, description?}` per `train` input
   (`visibleHyperparametersOf`: a method's probability input is left out, as from the Hyperparameters column; `default`
   from `defaultHyperparameters`, a key the input does not declare is left out).
3. With a `table`: the target column is `target` by name ("The table has no column 'x'.", as `trainModel`), by
   default the table's last column (the Train view's default; no columns: "The table has no columns."); the features are `defaultFeatures(table, target)`.
   Then `trainModel`'s steps without a method: `trainingEngines`, `optionsOf` of `{task}` (`{}` without a `task`) with `featureSemTypes(engines)`,
   `checkSelection` and `engineOf`,
   which throws the check's problems as `trainModel` does. **Applicable** is the check's `engines` (the prepared
   columns, an engine whose check throws is not applicable), **Suggested** the one `engineOf` gives (`best`, else the
   first applicable). Nothing is copied: the checks run on a shared frame of the prepared columns.

`grok.functions.call('Forge:listMethods', {})` is accepted with the optional `dataframe` input omitted (no `nullable`
needed); the body treats a missing `table` or an empty `target` as not given.

## `Forge:listModels`

`listModels(name?, target?, task?, method?, tags?, table?, limit = 100) -> dataframe` (`runListModels` in
`catalog/list-models.ts`) lists the visible models, newest first, as the frame **Forge models**:

1. A `task` other than `regression` or `classification` fails with "The task must be regression or classification.",
   a `limit` that is not a whole number of at least 1 with "The limit must be a whole number of at least 1.". An empty
   text counts as not given.
2. One query of the `model` columns `LIST_COLUMNS`, newest first, at most `MAX_MODELS` (10000, the cap the Apply
   dialog and the table pane share; at most `limit` when no browser filter below is given): `task` and `method` (the
   `engine_name`, exact; a method no longer installed lists its saved models) filter on the server.
3. In the browser, one pass over the rows that stops at `limit` matches: `name` is a part of the name, `target` the
   whole target name, both ignoring case; `tags` (a comma-separated text, `tagsOf`) keeps a model that has every one
   of them, ignoring case; `table` keeps the models that fit it (`applicableTables`; nothing is uploaded).
4. The authors' logins come from `loginsOf`, one `grok.dapi.getEntities` read (a deleted user gives an empty cell). The columns:
   Id, Name, Description, Method, Task, Target, Features (the feature names, comma-separated), Training rows, Data
   storage (`none`, `reference`, `copy`), Tags (the normalized text, `tagsText`), Author, Created, Quality (the word of
   `storedQualityOf`, `qualityColumn` of `catalog/compare-models.ts`; empty without a state; `LIST_COLUMNS` reads
   `splitting`, `search` and `target` for it), then `<Metric> (validation)` for
   every metric a listed model has (`metricColumns` of `catalog/compare-models.ts`, which the Compare view uses for
   both splits).

## `Forge:getModel`

`getModel(model) -> object` (`runGetModel(idOrName, tables)` in `catalog/get-model.ts`; `package.ts` passes
`grok.shell.tables`) reads the model as the Details, Performance and Activity panes show it, in one object
(`ModelDetails`): `findModelRow` with every column but `legacy_id` (`GET_MODEL_COLUMNS`), then `modelActivity` and the
author (`loginsOf`; a deleted or unknown user gives an empty `author`) together. The keys: `id`, `version`, `name`,
`description`, `tags` (a list, `tagsOf`), `method`, `package` (the engine's namespace), `task`, `target`, `targetType`
and `classes` (`targetSchemaOf`; null without them), `features` (in training order) and `featureTypes` (`{name: type}`)
from one `featureSchemasOf`, `applicableTo` (the names of the open tables that fit, `applicableTables`), `hyperparameters`,
`preparation` (`preparationOptionsOf` of `options`), `metrics` (`metricsRecordOf` with `classes`, `test`, the
quality's facts and an old record's `baseline`, null without them), `search` (`searchRecordOf`, null without one),
`quality` (`qualityReportOf(storedQualityOf(row), target, storedInsightContextOf(row))`, from the row's splitting,
search and options, with `sentence` and `insights`, null without a state),
`findings` (`{text, detail}` of
`qualityFindings`: the one evidence of an orange or red state, see "Metrics > Quality"; none otherwise), `seed`, `splitting`, `storage` (`mode`, with a reference
its `source`, `datasetRefCaption`, with a copy its `tableId`), `dataset` (`name`, `rows`, `summary`: the stored
fingerprint), `hasModelFile` (`ownBlob`), `keepsTrainingRows`, `author` (login), `created` and `updated` (ISO texts),
`lastRun` (`{when, status}` of the newest application, null when never applied) and `applications` (the count). The
model is resolved as for `deleteModel`: "No Forge model 'X' is available to you.", "Several models are named 'X'. Use
the model id."

## `Forge:updateModel`

`updateModel(model, name?, description?, tags?) -> object` (`runUpdateModel` in `catalog/model-edit.ts`) writes what
**Edit model...** writes, without a dialog: a `name` blank after trimming fails with "Enter a name for the model."
(`modelNameOf`, as `trainModel`: `NO_NAME`, the name is written trimmed), a call with none of the three with "Give a name, a description or tags to
change.", both before the model is read; `tags` is a comma-separated text that replaces the current tags (`tagsOf`;
an empty text removes them); a field not given stays. `findModelRow` resolves the model, `updateModelInfo` writes the
given fields without a version (the last write wins) and fires `modelsChanged`, so an open catalog reloads itself and
a context panel showing the model shows it again (`followChanges`). It returns `{id, name, description, tags,
version}` after the write. `Forge:deleteModel` fires it too: the panel showing the deleted model is emptied.

## `Forge:evaluateModel`

`evaluateModel(model, table?, target?, columnNamesMap?, showProgress = true) -> object` (`runEvaluateModel` in
`training/evaluate-api.ts`) is Run Evaluation without the view:

1. `findModelRow` reads the `EVALUATE_COLUMNS` (`APPLY_COLUMNS` plus `metrics`, `search`, `dataset_ref`,
   `dataset_table_id`, `target`, `splitting`, `row_count`),
   `loadedModelOf` loads it (its refusals as for `applyModel`) with the discovered methods, or with a test's stubs
   passed as `runEvaluateModel(input, discovered)`.
2. The table: the given one, else `storedTrainingTable` (the reference, else the copy; not added to the workspace),
   else "The model keeps no training data. Pass a table with the actual values."
3. The target: the column named `target`, by default `target_name` (an empty text counts as not given); none: "The
   table has no column 'x' with the actual values. Pass the column's name in target."
4. The features: `apiMapping`, the mapping and the refusals of `Forge:applyModel`.
5. `evaluateModel` with the stored positive class (it falls back to the options' one and returns the class it used
   as `positiveClass`, which the Evaluation view reads too), under the cancellable task-bar progress
   `Evaluating <model>` unless `showProgress` is false (the batch loop relabels it `Rows i-j of n`); an error after a
   cancel becomes "Evaluation was cancelled.".

It returns `EvaluateModelResult`: `id`, `name`, `table` (the evaluated table's name), `target`, `rowCount`,
`skippedRows`, `positiveClass` (when there is one), `metrics` (`train` and `validation` from the stored record, `{}`
each without one, and `evaluation`), `classes` (the evaluation's per-class values, a classifier with EDA's report)
`insights`: `evaluationInsights` of the evaluation (`rows: 'evaluation'`), the stored model's `storedQualityOf(row)`,
the model's target `row.target_name` and `storedInsightContextOf(row)`, computed once
(the quality's items and the ranking tip, the evaluated line `Gets on average 100% of each class right on the evaluated
data.`, then the result insights), as the Evaluation view's Insights & Tips, as `{text, detail?, items?, note?}` (no
`panel`), and `quality` (`qualityReportOf` of the stored model's state with the same context, `sentence` and
`insights`, null without one). No column is added and no application is recorded.

## `Forge:shareModel`

`shareModel(model)` (`openShareDialog` in `ui/model-actions.ts`, a UI function) resolves the model with
`findModelRow` (a missing model rejects the call, no dialog) and opens the platform's Share dialog
(`DG.DomainObjectHandler.shareRow` of `ForgeModelHandler.rowOf` the row), as the Sharing pane's **Share...** does. It
does not wait for the dialog, so a caller such as the AI assistant is not held while the user fills it; a refusal of
`shareRow` before the dialog opens is shown with `reportError`. No headless share exists: a grant on a row from JS is
refused (see "Sharing").

## Grokky knowledge (agents/)

The Datagrok AI assistant (the Grokky package) runs in a container and reaches Forge only through its `datagrok_exec`
tool: JavaScript run in the user's browser, where `grok.functions.call('Forge:<function>', ...)` runs the nine API
functions above. Its server-side function call (`/public/v1/functions/<name>/call`) cannot run a JS package
function, the same limit as `grok s functions run`; its function search reads the `description` of a function and of
its inputs, which is why every API annotation describes its inputs and, for an `object` output, the result's keys (the
generated `package-api.ts` types `object`, `map` and `list` as `any`).

- `agents/package-knowledge.yaml` (the shape of the other packages' files: `packageName`, `description`, `keywords`,
  `overview`, `apiRef`, `docsRef`) says what Forge does, where its UI is and which functions it has.
- `agents/skills.md` is the assistant's skill: a routing table from the user's intent to a function, every signature
  with its result shape and error sentences, `datagrok_exec` recipes and the rules (no upload unless a copy is asked
  for, apply only a model that fits, confirm a delete, where Forge is in the UI). It is self-contained: the runtime
  reads a package's `agents/` in its clone of the public repository's `master` (`workspace/packages/Forge/agents/`)
  and, for an installed package that is not in the clone, syncs the published flat `agents/` files from
  `packages/published/files/<name>/<version>/<buildHash>/<buildNumber>/agents/` as `Forge-package-knowledge.yaml` and
  `Forge-skills.md`, where `apiRef` resolves nowhere.
- `grok publish` uploads `agents/` with the package (`.npmignore` does not exclude it); nothing in the manifest names
  it. No package test reads the published files.
- `ForgeApp.aiDescription`, the catalog's briefing for the assistant, names the API functions and `agents/skills.md`.

`skills.md` repeats the annotations of `package.ts` and is the only full description of the API for users (the README
only names the functions): a change of a function's name, inputs, result keys or error sentences updates it in the
same change.

## Models view

`ForgeApp` (`ui/forge-app.ts`) is the view **Models** (`VIEW_NAME`), of type `models` (`VIEW_TYPE`), no app: its root
is the models `Gallery` itself, no tabs.

**Address.** Forge has no `view`-tagged function: the core's `View.typeFactories['models']` (a restored layout) and
**Browse > Platform > Predictive models** (`urlNodesMapping['models']`, so `/models` highlights the node) call
`forgeApp`. The view sets `path` to `/models` (`VIEW_PATH`), which the platform writes to the address bar, and
`acceptsPath` claims `/models` only (case-insensitive, a trailing `/` ignored); the base `handlePath` keeps the view
as it is. A view made inside an **app** call gets its path prefixed with `/apps/<package>`: hence no `app` tag on
`forgeApp` (Forge left Browse > Apps; `/apps/Forge` shows the platform's "Application not found").

**Gallery.** The view is a `Gallery` (`ui/gallery.ts`) over a frame that stays the single source of state: rows
are the items, `filter` the search AND **Applicable to** (`extraFilter`), `currentRowIdx` the clicked item,
`selection` the Ctrl/Shift picks. The toolbar reuses the platform gallery's classes (`grok-card-view`,
`grok-gallery-search-bar`, `d4-search-bar`, `grok-items-view-commands grok-items-view-toggle`, `grok-items-view-counts`,
`grok-gallery-grid[mode]`, `grok-gallery-grid-item-wrapper`, `grok-items-view-empty`, `d4-current`) and its icons
(`grip-lines`, `grip-horizontal`, `table`, `sort-alt`); the owner's icons sit in `forge-gallery-actions`, the line
under the toolbar in `forge-gallery-below` (the toolbar's 12 px side margins). The search box is `ui.input.search`
with its magnifier (`i.ui-input-icon-left`) hidden by a `forge-gallery`-scoped rule in `css/forge.css`. Cards and
list render the filtered rows in the sort order (`Gallery.sortedRows`: text case-insensitively through
one `Intl.Collator` with `sensitivity: 'base'`, numbers and dates by value, an empty value last; at most `MAX_ITEMS` =
500, then a `forge-note` line); the table mode shows the owner's `DG.Grid` over the same frame (`grid.sort`, the
frame's text sort columns given the same comparer as `valueComparer` in `rebind`; a sort by one sort field in the
grid becomes the gallery's sort). `refilter` filters and renders (no `onFilterChanged` subscription: the gallery owns
the filter), so a new `ForgeApp` renders its cards once (`renderCount`): the constructor only subscribes to the
frame, and `bindCatalog` (a reload) rebinds. The search is a case-insensitive substring of the search columns (the
text without its `#word`s, which must each be a tag of `tagsColumn`, `tagsOf`). A plain click sets the current row
and clears the selection; Ctrl/Cmd toggles a row (the current row counts as selected); Shift selects the shown rows
from the current one. A right-click on an item neither current nor selected clicks it first, then the owner fills a
`DG.Menu.popup()`. Re-render on the filter, the mode and the sort: an item is built once per frame and mode
(`built`, cleared by `rebind` and a mode change), so a search or a sort only moves the built items, and the table
mode sorts the grid only when the sort changed (`gridSortKey`); `d4-current` follows the current row and the
selection without a re-render; `forge.css` tints a marked card blue with a blue frame (the platform marks it only with
its hover shadow), while a marked list item keeps the platform's brief-mode shadow. The sort menu hides itself after a pick (the platform keeps a menu of checked items open). The owner calls `rebind()` after replacing the grid's frame (`ForgeApp.refresh`) and
`detach()` from its view's `detach`; nodes move with `replaceChildren` (`ui.empty` would kill the grid). The mode and
the sort are kept in `grok.userSettings` storage `Gallery.storage` (`Forge view`), key `models`, JSON
`{mode, sort: {column, desc}}`; missing or invalid reads give `cards` and the default sort (`created_on`
descending). Tests switch the storage to `Forge view tests`.

**Items.** Cards are `ForgeModelHandler.cardContent` (the Domains card's lines without `ui.bind`: the gallery
handles the clicks), list items `ForgeModelHandler.listLine` (the name alone, a `label` with the platform's link class
`d4-link-label`, styled as the core's brief lists by `dataset_gallery.css` (`.grok-gallery-grid[mode="Brief"]
.d4-link-label`: 250 px wide, an ellipsis, a shadow when current); a label, so it goes nowhere and the gallery's
click, menu, tooltip and drag handling stay), the tooltip the model's rich tooltip, the drag object the
row (`ui.makeDraggable`, onto a Space), sort fields Created, Name, Method, Target, Task, Training rows.

**Launching training.** `launchTraining(method)` (`ui/train-launcher.ts`) opens `TrainView.openFor(table, method)` on
the current table, else the only open one, else after the dialog **Train a model** (**Train with <method>** for a
method; **Table**, OK gated by `ButtonGate`: `Choose a table.`). The empty catalog's **Train a model...** is
`launchTraining(null)`. `TrainView.create(table, method, engines?)` (`engines` replaces the installed methods: tests
add a stub server method, `stuckEngine`) starts with a given method as the user's choice
(`userChoice`); a method not among the complete ones fails with `The method X is not available.`. When the first check
does not list it, `methodOf` shows `mismatchText`: the rule 7c sentence and `Y is chosen for now.` when X does not take
the semantic-type features, `X cannot learn from this selection: <its check's error> Y is chosen for now.` when its
check failed, else `X cannot learn from this selection; Y is chosen for now.`.

## Catalog logic

`catalog/`, one function per file, for the model catalog and the model's panels:

- `applicableTables(row, tables)` (`applicable-tables.ts`): the tables in which `isSuggested` finds a close column for
  every feature the row needs (`requiredFeaturesOf` of its `features` and `options`); none for a row without a
  feature list. It runs in the browser on the open tables; nothing is uploaded. `featureFit(row, tables)` gives the
  names of every feature (`featureSchemasOf`) with them (Details). `modelsFor(rows, table)` keeps the
  rows that fit one table, in their order (the table pane).
- `modelActivity(id)` (`model-activity.ts`): the model's `application` records, newest first, at most
  `MAX_ACTIVITY_ROWS` (100), the full `count` (the list's length below the cap, a count query at it), and `lastRun`,
  the newest application of any status (`when`, `status`), undefined for a model never applied.
- `compareModels(rows)` (`compare-models.ts`): the table "Compare models", one row per model in the given order, with
  the columns Name, Description, Method, Task, Target, Training rows, Created, Quality (`qualityColumn`: the word of
  each row's `storedQualityOf`, empty without a state), then `<metric> (train)` and `<metric>
  (validation)` (labels of `METRIC_LABELS`) for every metric of `METRIC_IDS` at least one of the models has; a metric
  a model lacks is empty (stored metrics are read with `metricsRecordOf` of `training/train-model.ts`); `metricColumns(rows,
  splits)` builds those columns, shared with `Forge:listModels` (validation only).
  `COMPARE_COLUMNS` are the `model` columns it reads (with `splitting`, `search` and `target` for the quality). Fewer
  than two models: "Select at least two models to compare."
- `readModelFile(row)` (`model-file.ts`): the bytes of a model's blob in Forge's own storage (`ownBlob`), named
  `<model name>.bin` with `\ / : * ? " < > |` replaced by `_`; for any other blob: "The model 'X' has no model file in
  Forge's storage, so there is nothing to download."
- `updateModelInfo(id, version, {name?, description?, tags?})` (`model-edit.ts`): writes the given fields with
  `forgeDb.models.update`; with a `version`, a row changed since is refused with the platform's
  `DomainVersionConflictError`, without one the write wins. The tags (`string[]`) are written as their column text
  (`tagsText`; an empty list clears the column). It fires `modelsChanged` and returns the row's new version. The
  same file holds `runUpdateModel` (`Forge:updateModel`); `list-models.ts` and `get-model.ts` hold the bodies of
  `Forge:listModels` and `Forge:getModel`.

**Tags.** `model.tags` is a `string` column with the tags joined by ", " (`tagsText` in `storage/model-fields.ts`);
`tagsOf` splits the text on commas. Both go through `normalizedTags`: trimmed, without empty ones and repeats, in
their order. A model without tags leaves the column empty (the server stores the empty text as null). A comma typed
inside a tag therefore splits it into two tags. The code works with `string[]` (`modelFieldsOf`, `updateModelInfo`);
only these two helpers see the text. Why not a `string_list` column: on Datagrok 1.28 EMS refuses a list in a
single-row insert or update ("Types differ. Expected: string_list, passed: list": the batch loader special-cases
`string_list`, the single-row validation does not) and reads one back as the PostgreSQL array text (`{a,b}`). Once
the platform fixes that, the column can become a `string_list`. In the UI, **Tags** is the platform's chips input
(`ui.input.tags` with new items allowed, `tagsInput` in `ui/tags-input.ts`, its text box's placeholder `Type a tag and
press Enter`): a tag is typed and confirmed with Enter; `tagsOfInput` reads the list. While the box holds text, the
input keeps that Enter to itself (the dialog's Enter OK never sees it) and adds the chip asynchronously; a test types a
chip into the box (`typeTag`), since assigning `value` skips that path. The platform builds the box without
`autocomplete="off"` (its own text inputs set it, `text_input.dart:10`), so the browser offered its autofill history
there; a pick fills the box with no keystroke, makes no chip and saves nothing. `tagsInput` sets `autocomplete = 'off'`
on the box, as the platform's text inputs do.

## Model handler and panels

`ForgeModelHandler` (`ui/model-handler.ts`, a `DG.DomainObjectHandler` of `forge.model`, named "Forge model handler")
renders model rows wherever the platform shows them: the catalog's context panel, the Domains view, the Browse tree
and the **Predicted by** pane (which reads only the card's columns). The autostart function `_initForge` registers it
once (`ForgeModelHandler.registerOnce`), together with the model commands and the context panel's follower
(`followChanges`, below); the two other handlers it registers are `ModelComparisonHandler` ("Model comparison") and
`TrainPanesHandler` ("Train view context panes"). Its members read only the row's values; a
row made from catalog values (`ForgeModelHandler.rowOf`, through the platform's `rowFrom`, with the system dates as
text) carries the catalog columns only. The Domains view's rows come without the json columns: the card takes the
count from `feature_count`, and the card and the tooltip read `features` and `options` once per model and session
(`withFeatures`), filling the feature list in when it comes.

- Icon: the model icon. Markup: the icon and the name. Tooltip: Forge's rich tooltip (`ui/rich-tooltip.ts`,
  `richTooltip`: a bold title, the main lines, the minor lines in grey, at most 320 px wide; the same file's
  `bulletList` fills a `ul` for the insights' tooltips and the metrics grid's bullets), the same wherever a model shows
  it: the name; `Predicts <target> with <method> from <features>` (`predictsText`: the parts the row has, no line
  without any; the feature names joined by commas, cut to `MAX_FEATURES_TEXT` = 50 characters ending in `…`, filled in
  when a row without them has read them); in grey `Created <YYYY-MM-DD> by <login>` (none without a creation date; the author's login is read through `userOf` (`ui/model-panes.ts`: `grok.dapi.users.find` once per user and session, a failed read retried; shared with Details and the table pane's tooltip) and filled in when it comes).
  Grid header and cell tooltips are a term block (`termTooltip`), or one short line for structural
  columns.
- Card, the built-in tool's in five lines of one height (`forge-model-card`: 90 px of content, each line 18 px, cut
  with an ellipsis; `content-box`, because `ui.card` gives a gallery card 10 px of padding and `div.ui-div` counts it
  into the height): the name (`grok-gallery-grid-item-title`), `Predict <target>`, `by <first five features>...` (`by <N> features` until the
  list is read), `using <method>`, `Created on <YYYY-MM-DD>`; a missing part leaves its line empty. A double-click is the platform's Open (the row's own view).
- `renderProperties` reads the full row once and returns `modelAccordion` (`ui/model-panes.ts`), whose title is the
  one the platform gives a row: the model icon, the favorites star (`ui.star`), the name and the row's commands
  (`ui.contextActions`), added before the panes (`Accordion.addTitle` appends); a row the user can no longer read shows
  "The model is no longer available.". It replaces the platform's whole panel of the row (generic
  Details, Shared with, Chats, History, Actions): the platform has no JS surface for its Chats, and its History is
  hosted as a pane. The accordion's panes are built when first opened; Details and Activity share one
  `modelActivity` query. The newest accordion follows `applicationRecorded` (`apply/application-store.ts`, an
  in-memory Subject fired by `recordApplication` in this session, after a successful insert, whatever the record's
  status; another user's or another tab's application is seen only by a panel built afresh): while the accordion is in
  the page, for its model it drops the query and shows again Details' **Last run** and **Applications** cells and the
  Activity pane if built (a pane not built yet reads afresh when opened). Details' other rows and its Tags input (with
  the version of its last write) stay, as do the current object, the expanded panes and the other panes; an evaluation
  records nothing. The roots of
  Performance and Activity carry `forge-pane-fill` (`width: 100%`, `css/forge.css`): the accordion's pane content sizes
  its children to their content, where a grid's own `width: 100%` resolves to the grid's width, so without it the
  grids stay narrower than the panel; with it they span the panel and follow its resizing:


| Pane | Content |
|---|---|
| **Details** (open) | The description, then **Author**, **Created**, **Updated**, **Table** (`<table> (<rows> rows)`), **Data storage** (`None` / `Reference` / `Copy`), **Data source** (a reference: its `path`, else its query `name`, else `a script`), **Data copy** (a copy: `ui.render` of the uploaded `TableInfo`, `missing` when `grok.dapi.tables.find` gives none), **Last run** (the newest application's time, with ` (failed)` / ` (cancelled)` when it did not complete; `Never` when none), **Applications** (the count), **Features**, **Target**, **Method**, **Task**, **Applicable to** (the open tables it fits; left out when none), then **Tags**: every change is written with `writeModelInfo` (`ui/save-model-dialog.ts`, shared with Edit model; tags only), one write at a time, each against the version the previous one returned, so quick changes are no conflict; a model changed elsewhere meanwhile asks with the platform's conflict dialog to reload (Details is rebuilt from a fresh read) or overwrite |
| **Performance** | `MetricsTable` of the stored metrics (`storedSummary`; the Train view's grid: Metric / Train / Validation, the evidence of an orange or red quality state marked in its colour, and its bullet list of rows, validation, seed with the copy icon, positive class); "No metrics were recorded for this model." without metrics; then the button **Run Evaluation** (`runEvaluation`, see "Run Evaluation"; tooltip `Apply the model to its training data, or to an open table, and show how well it predicts.`) when the model's blob is Forge's own (`ownBlob`), so a row made by hand has none |
| **Activity** | `N application(s)` and a grid of the newest applications (up to 100): **When**, **Who** (login, the authors read with one `grok.dapi.getEntities`, `loginsOf`; empty for a deleted user), **Table**, **Rows**, **Prediction column**, **Status**, **Source**, **Duration (ms)**, with a tooltip per header, the time with seconds on **When**, the meaning on **Status** (`Completed: the column was added.`, `Failed: <error>`, `Cancelled: stopped before the last batch finished, no column added.`) and on **Source** (`The Apply dialog or the catalog.`, `A script, through Forge:applyModel.`); "Not applied yet." without one |
| **Sharing** | The groups the model was shared with (**Can view**, **Can edit**) or "Not shared yet. Only its author and administrators can see this model.", the button **Share...** (`DG.DomainObjectHandler.shareRow`: the platform's sharing dialog; its one `try/catch` reports a refusal before the dialog opens), and "Sharing a model needs the Share permission on this model; ask an administrator." for a user without Share on the row (`~can_share`; only for such a user is a refused read of the shares expected, and it leaves the groups out) |
| **History** | The platform's audit pane (`DG.DomainObjectHandler.auditPane`): one line per change of the row (user, time, `insert` / `promote` / `update`), newest first |

The Sharing pane reads the shares with `grok.dapi.permissions.get`, which reads the grants of the entity's wrapping
project, where **Share...** writes them. The author's own View, Edit, Delete and Share grants, written on the row by
eager promotion, are not visible to it, so a model nobody shared it with reads "Not shared yet". `refreshSharing`
fills the pane, when it opens and again on every `grok.events.onEntityShared` for the model (the sharing dialog fires
it after OK; `shareRow` itself resolves when the dialog opens). The pane resolves the model's entity once; each fill
reads the shares and `~can_share` (a one-column query with access) side by side. There is one subscription: each new
Sharing pane replaces the previous one's (the context panel shows one model). The read is not stale within a
session: a share made elsewhere shows on the next read.

The context panel follows the model it shows (`ForgeModelHandler.followChanges`, subscribed once per page by
`_initForge` with the handler's registration): 300 ms after the last `modelsChanged` of a burst, whoever wrote
(**Edit model**, the catalog's delete, Details' Tags, `Forge:updateModel`, `Forge:deleteModel`), it reads that model
again (`CARD_COLUMNS`). A model gone (deleted, or no longer visible) empties the panel (`setCurrentObject(null)`, as
the catalog does); a model whose `version` differs from the one the newest accordion shows (`isShownVersion` in
`ui/model-panes.ts`; Details' own Tags writes move it, so typing chips rebuilds nothing) is set again, forced, from the
fresh row, and the title and every pane are built anew; a change of another model costs one read and rebuilds
nothing. A panel that moved on during the read is left alone. `modelsChanged` lives per bundle: the package's
follower does not hear the test bundle's writes, so a test of a UI path that writes from the test bundle starts its
own `followChanges` and unsubscribes it.

## Model commands

`ui/model-actions.ts` has two command sets. `MODEL_ACTIONS` (**Apply...**, **Download**) are registered once by
`registerModelActions` as param funcs of `forge.model`: they show wherever the platform shows a model (the Domains
view, the Browse tree, the panel title's `ui.contextActions`), next to the platform's own Open, Edit..., Clone,
Delete, Share..., History, Copy link and Watch (no JS API lists param funcs). `CATALOG_ACTIONS` (**Apply...**, **Edit
model...**, **Share...**, **Download**, **Delete model**) are the catalog's menu (`addModelItems`) on cards, list items
and table rows: the gallery's popup and the grid's menu (which carries a `GridCell`, not the row) get nothing from the
platform.

| Command | Set | Shown | Does |
|---|---|---|---|
| **Apply...** | both | always | The Apply dialog for the model (`modelId`), on the current table or the first open one; from the catalog with **Applicable to** as `preferredTable` |
| **Edit model...** | catalog | always | **Edit model** (`ui/edit-model-dialog.ts`): Name (not blank), Description and Tags, prefilled from a fresh read of those columns; OK writes them with `writeModelInfo` against the read version, a model changed meanwhile asks to reload (the dialog reopens) or overwrite; then the balloon `Model "<name>" updated.`; a context panel showing the model follows the write (`followChanges`, see "Model handler and panels") |
| **Share...** | catalog | always | `openShareDialog`: the platform's Share dialog of the model |
| **Download** | both | the model's file is Forge's own (`ownBlob`) | `readModelFile`, saved by the browser as `<model name>.bin` |
| **Delete model** | catalog | always | `confirmDeleteModel`: "Delete the model "<name>"?", then `deleteModel` (row, file, applications) |

The platform's generic **Edit...** changes every column and its **Delete** removes the row only, leaving the file; a
JS handler cannot remove them. Every command is a UI boundary (`reportError`).

## Model comparison

`ui/model-comparison.ts`. A `ModelComparison` holds the compared rows (`CompareModelRow`, read with
`COMPARE_COLUMNS`); `ModelComparisonHandler` (type `forge.model.comparison`, "Forge model comparison handler")
claims it by its `kind` (not its class: the test bundle has its own copy), captions it `Compare N models` and renders
`comparisonForms`. The context panel shows no caption of its own, so `comparisonForms` starts with the title
`Compare N models` and the model icon, as the platform's accordion title (`d4-accordion-title`, the look of the model
panel's title); then PowerGrid's viewer `DG.Viewer.fromType('Forms', ...)` over `compareModels` with every row selected,
the fields `compareFormFields` (Name, Method, Task, Target, Training rows, Created, Quality and the `(validation)` metric
columns; the viewer shows at most 20), at an inline width of 100% (the panel's width) and height of 160 px per model up
to four. The viewer lays its forms out once, when attached: the root follows a later panel resize, the forms inside do
not (the library viewer has no resize handling). Without PowerGrid (`hasFormsViewer`: no `PowerGrid:formsViewer`)
the panel shows `Install the PowerGrid package to see the comparison as forms.` and the grid. `openComparisonView` is
the Compare view: the table view of `compareModels` with the same Forms viewer added.

## Predicted by

`isPredictionColumn(col)` (`Forge:isPredictionColumn`) is true when the column carries a non-empty
`predictive.model` tag (`PREDICTION_TAG`). `predictionTagOf` (`apply/prediction-tag.ts`) reads it: a value with the
earlier tool's model markup (`#{x.<uuid>."<name>"}`, as that tool wrote it) is `legacy` with the name (null when
empty), any other value `forge` with the value as the model id. The panel function `predictedByPanel` (friendly name
**Predicted by**, `PANEL_PREDICTED_BY`; `meta.role: panel`, condition `Forge:isPredictionColumn(col)`) shows, for a
`forge` tag, the card (with its rich tooltip; it reads the card's and the tooltip's columns) of the model whose id the
tag holds, or "The model that predicted this column is no longer available to you."; for a `legacy` tag the text
`Predicted by "<name>", a model of the earlier predictive modeling tool. Forge cannot show it yet.` (without a name:
`Predicted by a model of the earlier predictive modeling tool. ...`), as a text node. The raw tag stays in the
column's tags.

## Table pane

The panel function `tableModelsPanel` (friendly name **Models**, `PANEL_TABLE_MODELS`; `meta.role: panel`, one
`dataframe` input, no condition, so the platform lists it for every table and builds it only when the pane is
expanded) returns `tableModelsPane(table)` (`ui/table-models-panel.ts`): under `ui.wait`, it reads up to `MAX_MODELS`
rows with the card's columns (`CARD_COLUMNS` of `ui/model-handler.ts`, shared with **Predicted by**) and
`dataset_name`, newest first,
keeps those `modelsFor` the table (in the browser; nothing is uploaded) and shows one line per model
(`forge-model-line`), the built-in pane's look (`table_meta.dart` `renderModelsSection`): the run icon
(`ui.iconSvg('model-run')` with `d4-entity-markup-icon`, 12 px in the built-in row `span.d4-entity-markup-row >
div[data-wrapper=true]` of `d4.css`, inside a `d4-flex-col` list, centred on the name's line by
`forge-model-line`; **Run prediction**: `openApplyDialog(table, {modelId,
preferredTable: table, switchToTable: true})`), the name as a link (`d4-link-label`, no model icon) and the menu arrow
(`ui.contextActions(row)`: the platform's row commands and Forge's **Apply...** / **Download**). The name is not
`ui.bind`-ed, since a bound JS row gets the generic menu (only **Properties...**) and Forge's rich tooltip; instead a
click sets the current object (forced: for 2 s after an accordion pane is expanded the platform drops an unforced
change), a right-click opens the arrow's menu, `ui.makeDraggable` drags the row (onto a Space),
and its tooltip is the model's own (`forgeModelHandler.renderTooltip`, the same three lines as in the Models view).
Without a fitting model the text `No model fits this table.`; then
the big button **Train** (`Train a new model on this table.`, `TrainView.openFor(table)`). The pane holds no subscription: the platform never detaches a panel's widget, so a
subscription would leak; the pane is built again whenever the context panel shows the table again, as the built-in
**Models** pane is.

## Core entry points

The core detects Forge by its presence: when `Forge:applyModel` is registered in the user's browser, the platform's
predictive modeling entry points call Forge's functions by name, and each is absent or does nothing when its function is
missing (a restored `models` view shows a one-line note; `grok.ml.applyModel` reports the model as not found):

| Function | Inputs | The core calls it from |
|---|---|---|
| `forgeTrain` | none (the current table) | `ML \| Models \| Train Model...` |
| `forgeApply` | none (the current table) | `ML \| Models \| Apply Model...` |
| `forgeApp` | none; output `view` | **Browse > Platform > Predictive models**, the URL `/models` (`urlNodesMapping['models']` highlights the node), a restored `models` view (without Forge: a one-line note) |
| `applyModel` | `model`, `table`, `columnNamesMap`, `showProgress`, passed by name | `grok.ml.applyModel(name, table, map, showProgress)` for any name that is not a model of the earlier tool |

The core hides the earlier tool's table pane **Models**, its **Predicted By** row in a column's **Details**, its
**MLFlow** node and its other panes whether or not Forge is installed; models of the earlier tool are shown without
commands. `ML | Models` and the Browse node exist only with Forge (the commands register after the package functions
load). Renaming one of these functions or its inputs silently removes the entry point, or breaks `grok.ml.applyModel`;
`ui-tests.ts` ("the core's entry points exist; Forge has no menu, app or view function of its own") pins them. Publishing or removing Forge
takes effect in a session after a page reload.

## Sharing

Every model and training run is a platform entity from its insert, and its author holds View, Edit, Delete and Share
on it, so the author sees, applies, edits and deletes his models whatever the table's grants. Sharing goes through
the platform: **Share...** opens the sharing dialog (the row is already promoted), which writes the grant on the
entity's wrapping project. A non-administrator author shares his own model too: eager promotion gives him Share, so
GROK-21041 no longer blocks own models (checked as `forge.tester` on the release build). A user a model is shared with
sees it in the catalog, applies it, and the application is recorded (`application` is secured by its model). He
trains, saves and deletes models of his own. Linking a model into a shared Space is another way to share it.

**Spaces.** A model reaches a Space only by the platform's drag-and-drop: a `forge.model` row dropped on a Space node
goes to `DomainSpaceLinks.drop` (`xamgle/.../meta/domain_ui.dart`), which confirms, promotes the row (already eager)
and saves the `ProjectRelation` itself, reusing an existing one, so a second drop links nothing twice; the Space's
members then gain View of the model. Forge's model elements are drag sources: the Domains card (`renderCard`) and
the context-panel title's name are bound with `ui.bind`, the table pane's name is a `ui.makeDraggable` source with the
row as the drag object; either way the drag object is the row's Dart `DomainRow`, the type the drop accepts. No JS surface links a row: `Project.addLink` and
`grok.dapi.spaces.id(x).addEntity(id, true)` both pass `Project.canLink`, which accepts packages, files, domain schemas,
tables, saved filters and func calls but no row, and the server refuses with "Cannot add this entity to the space"
(`spaces_service.dart`); a regular project cannot hold a row at all. So Forge has no **Add to** command.

Observed on the local stand (image 1.28.0): an administrator sees only the `model` and `training_run` rows granted to
him, not every user's (platform observation P3: this checkout's EMS has an admin bypass for row predicates,
`predicate_builder.dart:140-141`, which the stand does not apply), and training runs are not shared with their model.
From JS, `grok.dapi.permissions.grant` on a model row is refused in the package tests ("You don't have a permission
to share this object"), so the tests share nothing; `grok s shares add` (the public API) shares a row.

## What differs from the built-in tool

An integer target with few values, such as 0/1, can be classified (**Task**; the built-in tool made every integer
target a regression). The form starts ready to train: the last column is the target and the numerical columns except row numbers and ids
are the features, where the built-in tool starts with nothing selected. Problems are shown live on the input they
concern and nothing trains until they are fixed. The live retraining and the 200 ms delay are the built-in tool's,
but a method chosen by the user stays chosen while it applies (the built-in tool reset it on every data change), its
hyperparameter values are kept per method, an empty method list is a red **Method** instead of a line of text, the
ribbon holds **Save** and the comparison's "+" (no TRAIN / SAVE switch of one button; a **Train** button right under the inputs appears only
for a method that does not retrain on every change), and the task bar names the method.
Validation uses five folds that cover every row once,
from a seed saved with the model, instead of five overlapping random samples, and it runs from 10 rows instead of
being skipped below 100. MAE and F1 are new; AUC-ROC is measured on the class probabilities of any classifier whose
method returns them (new; the macro one-vs-rest average for more than two classes). Predict probability is not the
built-in tool's regression on a 0/1 target: it keeps the classifier and takes the labels from its class
probabilities, for any number of classes, and the applied model adds the probability columns (new; the built-in
tool's models with `binary-classification` still replay on their scores); the threshold optimized for a metric
(**Best threshold by**, **Set**), log loss and the Brier score are new. Balanced accuracy and MCC are new; average precision, the per-class values (**Per-class**) and the exact ROC
and PR curves come from Crux (new; the built-in ROC curve was the platform's viewer, there was no PR curve). One-hot records the
training categories and replays them (the built-in tool encoded the applied table's categories), and text and yes/no
features are refused while One-hot is off (which starts checked when every such feature has at most 20 categories).
Skip unique categories records the columns it dropped, and applying neither asks for them nor passes them to the
method (the built-in tool re-ran its rule on the applied table). AUC-ROC takes tied scores as one diagonal
segment, as scikit-learn (the built-in ROC curve stepped row by row, so the order of tied rows changed it; the user's
decision). Training and saving are separate steps, and
every completed, failed or cancelled attempt is recorded. The training table is uploaded only when the user chooses
**Copy** (the built-in tool uploaded it on every save); otherwise a model keeps a fingerprint of it, and a
**Reference** to its source when the platform recorded one. The DONE link of the task bar became the **Apply...** link
of the balloon after Save. Scripts train, save and delete models with `Forge:trainModel` and `Forge:deleteModel`
(the built-in tool trained on the server and offered no JS function for it). Rows with a missing
target are skipped instead of blocking training, and dates and bigint columns are refused as features and targets.
Missing values are a **Missing values** choice (Skip rows / Impute) with the imputation settings inline, instead of
two checkboxes and EDA's own dialog, and the target is never imputed.
Molecules: the built-in tool had no Forge-side rule and asked every method's check on the columns as they were, but its
One-hot (offered only while a text feature without a semantic type was checked) and Skip unique categories also
encoded or dropped a molecule column, and its imputation copied a neighbour's molecule. In Forge a method declares the
semantic types it takes (`meta.mlsemtypes`); while one is installed, a column of that type is never encoded, skipped
or imputed and the other methods are not offered for it (rule 7c); the class-imbalance insight skips any feature with
a semantic type, installed method or not, as the almost-unique one always did.

Applying lists every visible model, up to 10000 (those that fit first), instead of only the suggested ones, unfolds
the feature rows in place under a **Columns** summary instead of a sub-dialog, checks every mapped column's kind
before the engine (the API too, which used to check presence only), suggests close names only within a distance
threshold instead of always assigning a column, makes every check a validator with **OK** unavailable until all pass,
skips or imputes rows with missing values at application, checks for a cancel before and after every batch, records every
application, and names the prediction column with Forge's own `<target> (predicted)`, tagged `predictive.model` with the model id
(the built-in tool wrote the model's markup there).

The catalog stays a grid (with **Applicable to** filtering open tables in the browser instead of uploading one), the
card shows in the Domains view. The model's activity comes from its application records, not from log events, and
"Last run" from the newest of them. Performance shows the stored metrics, with the evidence of an orange or red
quality state marked as in the Train view (the built-in tool marked values below its thresholds, only in its
preview). Run Evaluation
opens the model's reference or copy, or asks for an open table, shows the stored metrics with an **Evaluation**
column and the plots in a view of its own, and records nothing. The card has five lines of one height, **Applicable to** an icon on its first line, and the
model's tooltip is a compact rich one with the full information (the built-in cards had three to six lines). The
results are rows of panels in the platform's splitters, with initial heights of 350 / 300 / 450 / 350 px, initial
widths by weight and resizable (the built-in previews were cards of 300 to 600 px wide and 350 px high that wrapped),
kept with their viewers while a retrain keeps the data (the built-in previews were built again), with the
**Performance** title over the metrics panel, a tooltip on every title and a **Class balance** bar chart of the
target's classes (the built-in tool's stacked target and prediction chart was never shown); an insight about a panel
points to it and is that viewer's description, the unbalanced classes of the target are one line with the shares
(a feature's categories are not checked), and the statistics item reports only a shifted average (the built-in tool
listed each deviating statistic); the threshold is tested on both splits (the built-in tool tested the train value), and **Wrong predictions** shows the
table's own columns and the prediction (the built-in tool cloned the target and the prediction); in the Train view it
is a context pane, next to the run history **Training runs** (the built-in Train view put nothing in the context
panel). The panel
has no Chats pane. Two or more selected models show in the panel as forms (the built-in tool compared them only as a
command). Tags are a column of the model, not entity tags. The model file downloads as `<name>.bin` instead
of a zip.

The table's pane is **Models**, as the built-in tool's (which the core hides when Forge is installed); it is a panel
function's pane, so the platform places it after its own panes instead of right after **Actions**. It lists the models that fit the table,
found in the browser by close column names and kinds, instead of the server's suggested models; each line's run
icon (`model-run`) is **Run prediction** as in the built-in pane, the model's menu is the platform's row menu with Forge's
commands (the built-in menu had **Run** and the model's commands), the tooltip has no **Links** row, and the empty
list says `No model fits this table.` above **Train**. The catalog view's `aiDescription` is Forge's own text.

The view's history is the context pane **Training runs** and **Compared models**. **Training runs** has one row per
training that was not
superseded (a cancelled or failed one too, also a failure before any run was recorded), every row side by side; a
click on a row whose inputs differ from the form's sets them again and trains (a click on a row the form already
matches and shows the completed result of only makes it current; a difference of only Predict probability and the
threshold re-cuts). **Compared models** keeps the built-in tool's compare cards' model (the current model with "+",
the compared models below, a click on one setting its inputs again), redesigned after the user's mockups (2026-11-23,
2026-12-07): no card of the current model; the ribbon's "+" adds it, and a heading above the results shows its method and
quality state (one of eight words judged against a naive guess, the one Insights & Tips give, whatever metric ranks);
the **Compared models** group, shown only with a row, with **Rank by** and the compared models as a grid instead of cards (Model, Quality and
Score, ranked best first, how the settings were chosen and the settings in the Model tooltip), removed from a row's
right-click menu instead of a trash, the Find best model winner the current model (added only by "+"), and the
same-data rule: a model is shown only
on the target and validation it was trained with (the core cleared every card on a data change).

The model's menu has no **Add to** (the built-in tool added a model to an open project): a model reaches a Space by
the platform's drag (see Sharing). Forge has no Browse node of its own (no app); with Forge installed, the core opens
Forge's view **Models** from **Browse > Platform > Predictive models** (`/models`); the core no longer has the
**MLFlow** node (see "Core entry points"). The built-in catalog was the core's card gallery (`DG.CardView`-like, with
a filter panel, grouping and smart search); Forge's gallery keeps its look (search, list/cards/table, sort, count)
without those (see "Models view"), and a card's double-click no longer opens Edit.
There is no catalog menu item (the built-in tool had none either). The Domains view of `model` can be filtered by
**Tags** (the built-in catalog's tags filter); its **Author** filter has no counterpart.

**Tune** is new (the built-in tool had no tuning or method search): a seeded random search of the method's
declared settings, set in **Settings** (Manual / Auto-tune) with per-setting ranges, choices and pins, a
one limit (time or trials), the **Best model search** Leaderboard and a held out **Test** measurement. **Find best model** (Method
**Auto (find best)**, `Forge:trainModel` with `method: 'auto'`) is new too: where the built-in tool guessed a method from the data
(`selectBestModelEngine`, ported as Forge's suggestion), it measures the checked methods on the data, trying each
with its defaults, then an equal share of the limit each (or, through the API, successive halving down to the best
three, tuning those), and trains the one with the best score (the Train view trains the best settings of each method
and shows the found model with the best validation value). The **Validation** group is new
too (the built-in tool always validated on five overlapping random samples): the scheme (stratified K-fold by default for a classifier, K-fold, Hold-out), the folds or the hold-out fraction,
the shuffle and a split seed (42 by default); settings a method ignores are disabled (`meta.mlenabled`).

## Automation surface

The views publish their state in the DOM, so a test waits on what a view says instead of on a timer:

- The Train view's results (`.forge-train-results`, `TrainView.publishState`, run by every `updateControls` and when a
  `ResultsPane.show` settles): `aria-busy="true"` while a check is pending (`check` undefined) or the method in force
  waits for its server check (`waitingFor()`; `aria-invalid` is then false: waiting is not a problem), a training is queued,
  running or being recorded (`isTraining`) or results are being shown (`showing`, the `ResultsPane.show` calls not
  settled); `aria-invalid="true"` once checked while the selection has a problem (`problem()`, an invalid setting
  included) or its last training ended `failed` or `cancelled` (`isFailed`, cleared by any change but the threshold and a re-cutting Predict probability toggle, and by
  a training of the current selection that completes, a **Train** click after a cancel too). Ready is
  `aria-busy="false"` without `aria-invalid="true"`; a slow method waiting for **Train** is ready.
- On the same element, `data-forge-comparing` (`COMPARING`) is the number of models the results compare while they
  show a comparison (see "Train view: the comparison"), with no `data-forge-run-id`; leaving the comparison removes it.
- On the same element, `data-forge-run-id` (`SHOWN_RUN`) is the id of the `training_run` row whose result the results
  show. `showResults` sets it when a completed training of the current selection is shown, and a re-cut (a threshold
  change or a Predict probability toggle) sets the same id again. `showHint` removes it: before the first training, for a selection problem or an invalid
  setting, for a method waiting for **Train**, after a failed or a cancelled training, when a **Train** click starts
  one, and on a Table change. A training that runs while a result is shown (a live retrain) leaves the old id until
  its own result is shown, and a superseded training leaves it as it is: it records no run and shows nothing. A new
  training is thus a ready view with an id other than the one before; a "Ready" alone is not one (a method waiting
  for **Train** is ready, and the metrics grid is updated in place).
- The Evaluation view's results (`.forge-train-results` of `EvaluationView`): `aria-busy="true"` from `open` until the
  results are shown or the evaluation ends; a failure or a cancel closes the view, so it has no `aria-invalid`. It has
  no `data-forge-run-id`: an evaluation records no `training_run` (`training/evaluation.ts`), and the view
  shows the one result it opened for.
- The Models view (`ForgeApp`, type `models`, `path` `/models`): its
  constructor adds the class `forge-app` to the view root, so a claim can be scoped to Forge's own view. Its
  gallery (`modelsGallery`) has `.forge-gallery`, `mode` (`list` / `cards` / `table`), `sort`,
  `shownRows()` (the rendered rows in order), `itemOf(row)` (a card or list row) and the count
  `.grok-items-view-counts` (`N` or `x / N`). The gallery's root, `.forge-catalog`, publishes the catalog's
  loads (`ForgeApp.publishLoad`): the
  constructor sets `data-forge-catalog-load="0"` and `aria-busy="false"` once the first catalog is bound. A
  `modelsChanged` and a **Refresh** click each make a new load due at once (`markStale`: the next load number, per view,
  and `aria-busy="true"`), a change before the 300 ms debounce of its reload; a load still running is then superseded and
  publishes nothing, so a load read in between is never taken for the change's. The `refresh()` that follows loads
  under that number and, once the reloaded frame is bound and the current row and the selection are found again, sets
  `data-forge-catalog-load` to it and `aria-busy="false"`; a failed load sets only `aria-busy="false"`, and only while
  its number is the newest. Each change or click advances the number by one. A reload is thus a load number above the
  one remembered with `aria-busy` not true; every open catalog, hidden ones too, reloads on `modelsChanged`.
- Compared models: the group's header label is `Compared models` (`ModelCards.group`, `style.display` `none` while
  no row of the form's data is listed; the header's `aria-expanded` is `false` at first, `true` after the first added
  model, then the user's); Rank by is the input captioned `Rank by` (`ModelCards.rankBy`). There is no `.forge-card`
  in the Train view. The ribbon has **Save** and the "+" `.forge-ribbon-add` (`ModelCards.addButton`; `d4-disabled`
  while it adds nothing, the reason its tooltip). The heading `.forge-model-heading` (`ModelCards.heading`, the first
  child of `.forge-train-results`, `style.display` `none` while it shows neither a current model of the form's data
  nor a not-trained name, `ModelCards.notTrained`) holds, while two shown rows or more are checked, the
  `.forge-heading-crumb` (`h2.forge-compare-link` `Comparing <N> models`, `.forge-heading-separator`), then an `h2`
  with the model's name (its row's, else the method's) and one `.forge-card-status` (`style.display` `none` without a quality) with `forge-card-ok`,
  `forge-card-warn` or `forge-card-bad`, its first child the `.forge-card-mark` (a check icon, or a `!` for the last two), its last
  span the state's word (`Reliable`, `Decent`, `Overtrained`, `Unreliable`, `Weak`, `Ineffective`, `Suspicious`,
  `Uncertain`) and `data-forge-quality` the state id (`reliable`, ...); while the results show a hint the `h2` is the
  selected method (`Best method` under Auto) and the status `.forge-card-status.forge-card-none` reads `Not trained`
  (`Not tuned yet` in Auto-tune, `Not searched yet` or `Already searched` under Auto), always with `data-forge-quality="not-trained"`
  (`ModelCards.notTrained` the name, else null); while comparing the heading holds the `h2` `Comparing <n> models`
  and, when every compared model has a quality, one `.forge-card-status.forge-verdict` with `data-forge-verdict`
  `good`, `warn` or `bad` (no run's status);
  "+" is disabled then and while
  `update(key, canAdd)` got `canAdd` false. The current model is `ModelCards.current`.
  The compared models are the platform grid `ModelCards.grid` (in `.forge-cards-grid`, inside `ModelCards.group`,
  whose `style.display` is `none` while no row is listed; columns `Compare`, `Model`, `Quality` and `Score`, no sorted column); their state is `ModelCards.rows` in the grid's order (`run`, `isCurrentModel`, `isBest`; a row's kept status is `TrainView.keptModels.status(run)`; the grid frame's
  current row is the `isCurrentModel` one, else -1, and -1 while comparing), a row's quality
  `RunInfo.qualityOfRun(rows[i].run)`; `ModelCards.removeRow(row)` does what OK of **Remove...**'s confirmation does;
  `click(row, column, {ctrl, shift})` and `clickHeader()` what a click with those keys and a Compare
  header click do; `checked` (the checked runs), `headerState()` (`none` / `some` / `all`) and `nameOf(run)` read
  the checks and the names; `rename(run, name)` does what OK of **Rename...** does, `editCell(row, value)` what an
  edit of the Model cell does, and `canRename(row)` tells whether that cell is edited in place.
- Insights & Tips: `.forge-insights .forge-insight` per item, in order (the quality's items first), each in an `li` of
  the one `ul` of `.forge-insights-body`, a lone item too. While the results show a hint `.forge-insights` and the
  Performance title `.forge-results-header` are hidden (`style.display` `none`).
- **Found models**: `TrainView.foundSearch` (a read-only getter: the `FoundSearch` of the last Find with a found model
  on the form's data, kept by a cancel or a Find without a found model, undefined on data without one and after a
  Table change, back when the data is) and `foundShown` (the found model shown at its recorded cut); their rows are `ModelCards`' (`found`,
  `isFound(run)`; `ModelGrid.modelTooltip(run, name)` builds the Model tooltip with
  `Found by the best model search`);
  **Best model search**: the pane `[name="pane-Best-model-search"]`, `TrainView.panes.hasSearchPane` and
  `panes.searchResults` of the newest render (`leaderboard`, `chart`, `chartTitle`, `highlight(run | undefined, isInChart)`,
  `isAttached`: false once a new render or fill `detach`ed it)
  and `panes.leaderboardPane` (folded at first);
  a hover is the `mouseOverRowIdx` of the Leaderboard or chart frame; a grid hover's result is the chart
  frame's `filter`, a chart hover's the Model column's categorical colours. `TrainView.keptModels.counted` is the
  number of counted kept values.
- Train view context panes: `[name="pane-Method-settings"]`, `[name="pane-Wrong-predictions"]` and
  `[name="pane-Training-runs"]` in the context panel (the platform's pane names); `TrainView.panes` (`runsGrid`,
  `wrongGrid` of the newest render, `hasSettingsPane`, `settingsLines`), `RunsPanel.frame`,
  `ResultsPane.wrongPredictions`. The results' readiness attributes are unchanged.
- Output's probability inputs (`TrainView.outputInputs`, the group captioned `Output`): the captions **Predict
  probability** (disabled, `enabled` false, for a method
  without class probabilities), **Classification threshold** (its editor's text has 3 significant digits, its `value`
  the full threshold), its status (`OutputInputs.thresholdStatus`, a `.forge-tune-status-text` span with
  `aria-live="polite"` in the `.forge-tune-status` row right after the threshold's root: `Best for <metric>` or
  `Customized`; the row has `style.display` `none` while no best exists), then **Best threshold by**
  (`OutputInputs.thresholdMetric`, its root the next sibling of the status row; a choice of `F1 score`, `Balanced
  accuracy`, `MCC`, `Accuracy`) with the button `Set` (`OutputInputs.setThresholdButton`, a child of that input's root
  `.forge-threshold-metric`, after the select and outside `.ui-input-options`; `style.display` `none` while the
  threshold is the chosen metric's best or no best exists); the inputs hide together (`style.display` `none` on their
  roots), the status with them.
- Find best model: **Method**'s first item is `Auto (find best)` (`AUTO`, exported by `ui/train-view.ts`;
  `TrainView.isAutoMethod` while it is chosen; `findSettings` is the form's `FindSettings`, `findButton` its **Find**).
  The block is `.forge-find` (`style.display` `none` outside
  Auto, as the method's `.forge-tune` root is under Auto); its ⚙ `findSettings.gear` (`.forge-search-gear`, in
  **Method**'s `.ui-input-options`, which has no underline; `aria-expanded`, and an `aria-label` that reads as the
  tooltip, with `Changed: <items>` and `.forge-search-customized` while the options differ from the defaults; Tune's
  `TuneSettings.gear` the same in the Settings row) shows
  `.forge-search-options` (`isExpanded`): the `h3` `Search options` and the `.forge-tune-grid` (`grid`) with the
  `.forge-tune-label`s
  `Metric`, `Limit`, `Max time`, `Max trials`, `Candidates` (`candidatesLabel`, its tooltip the title
  `Candidate methods` and `The recommended methods are checked.`; `Max time` or `Max trials` hidden by Limit), the select `metric`, the platform radio
  `limit.kind`, the int inputs `limit.minutes` and `limit.trials` (an invalid one has a `validity` and
  its editor the platform's `d4-invalid`) and the platform multi-choice `candidates`
  (`.forge-find-candidates`, one `.ui-input-multi-choice-checks > div` with its checkbox per listed method). The
  action row `.forge-train-row` (`TrainView.actionRow`) holds `trainButton`, `tuneButton` and `findButton`, at most
  one with no inline `display: none`.
- `CollapsibleGroup`: `aria-expanded` on `.forge-group-header` follows `setExpanded`; `aria-invalid` on
  `.forge-group-summary` follows `setSummary` (the Apply dialog's red `N of M matched`).
- Every table of data but the Compared models grid's tooltips and the Method settings pane's table (the
  user's decisions of 2026-11-05 and 2026-11-23) is the platform's grid, whose widget status publishes the hit areas `cell <row> of <column>`,
  `header <column>` and `row header <row>` (table rows counted from 1) and the readings `rows`, `rows shown`, `columns
  shown`, `current row`, `current column` and `text of cell <row> of <column>`.

The user flows are Gherkin features on `@datagrok-libraries/bdd` in `bdd/` (`bdd/README.md`), run by Playwright
against a stand. Forge's vocabulary is in `bdd/bindings/`: the kinds `group` and `results panel` over the classes
above, `detail` (a caption-value row of a `ui.tableFromMap`, in the context panel or a tooltip) and `model line` (a line of the table
pane **Models**: its run icon, name and menu arrow), a named table set as the current object (the platform's
corner click does not make it current again), forced and not frozen, the catalog's loads over the
`.forge-catalog` of every open Forge view (a hidden view's root is read through `grok.shell.views`), the captions a grid
draws (the text of the header cell at each column's `header <column>` area), the demo-file opener (`OpenServerFile`
unprocessed, so the table keeps its creation script), the API fixtures (`Forge:trainModel`, a row inserted without a
model file), and the server claims, which run the `grok s` CLI from Node as the page's user (a guard compares the two
logins). A feature that saves data names it
`forge-test-<purpose>-{time}` and sweeps it at its start and end: its models through `Forge:deleteModel` in the
page (with their folders and copies), its tables' training runs through `grok s domains delete`, each read back gone
by the exact names and ids it deleted. A step that claims a training waits for a new `data-forge-run-id` and asks the
server whether that id is the table's newest run, with the method and the settings the step chose; a claim that
nothing trained reads once the view is settled (`aria-busy` not true).

The package tests (`src/package-test.ts`, `grok test`) cover what a user flow cannot check: the logic areas
(`Engines`, `Metrics`, `Training`, `Search`, `Preparation`, `Storage`, `Apply`, `Catalog`; the temporary `Forge Check:`
tests add blocks without hooks to `Engines`, `Training` and `Apply`), one `category` block per name in a file, and in
the `UI*` categories the form logic without a view (`ValidationInputs`, `PreparationInputs`,
`FindSettings`, `TuneSettings.load`, `MetricsTable`, `buildShown` / `markCurves`), the scenarios that need a stub method
(`slowEngine` with a gate, `stuckEngine`, a failing viewer), invariants (the old form's subscriptions dropped, the
frames given back, one `ButtonGate` overlay), the registration of the core's entry points and `restoreRun` called
directly. Every test keeps its datasets at 10 000 rows or fewer; the `UI*` tests assert values and states, never
tooltip texts, pixels or CSS, and wait for the readiness above (a training: a new `lastTraining` with `aria-busy`
false), never for a fixed time. The
user flows, the tooltips and the layout are the BDD features'. `test()` takes `skipToCategory`, `skipToTest`,
`returnOnFail` and `exclude`, so `grok test` retries a failed run on a fresh page from the failed test.

## EMS schema `forge`

Manifest: `databases/forge/schema.json`, version `0.1.28` (0.1.17 added the `search` json column to `model` and
`training_run`; 0.1.18 describes the current `splitting` shape, 0.1.19 the `space` of a Tune `search`, 0.1.20 the
`postprocessingInfo` ids of `options` (`class-probabilities`), the `metrics` ids `logLoss` and `brier` and the
`search` score "by the chosen validation", and 0.1.21 the `methods` of a Find best model `search` and its `test`
(listed ahead of the Test setting that will write it), 0.1.22 the `eliminatedRound` of those `methods`, 0.1.23 the `strategy`, 0.1.24 the `chosen` of Find best model by
the best score - se, 0.1.25 the `baseline` of `metrics`, 0.1.26 the dummy, rows, classRows, majorityClass and proxy
of metrics, 0.1.27 the r2Se of metrics, 0.1.28 the chosen of Find by the best score, description changes that need only the bump; a description stays under the 1024 characters of its
column: a longer one fails the publish with `value too long for type character varying(1024)`). `grok publish` deploys it; a debug publish applies
destructive changes without migration scripts, except a `promotion` change on a row table, which is always refused
(`[promotion-change]`). To change it, publish a manifest with only a placeholder table, then the real one, bumping
`version` both times; the first publish drops the tables with their data and their rows' entities and permissions,
but no files (the blob folders of the dropped models stay). `grok api` generates the typed client
`src/generated/db.ts` (`forgeDb.models`, `forgeDb.trainingRuns`, `forgeDb.applications`). Every table also has the
system columns `id`, `version`, `created_on`, `updated_on` and `author_id`; who and when always come from them.

| Table | Security | Why |
|---|---|---|
| `model` | `row`, `promotion: eager`, `defaultRowVisibility: none`, grants `All users: view, edit` | A model is private until shared, like the old models. Eager promotion makes every inserted model a platform entity at once, with View, Edit, Delete and Share for its author's personal group: under visibility `none` a user sees only rows he holds a grant on (administrators see all by design; the 1.28.0 stand does not apply that, see Sharing), so without it a user would not see his own models. Sharing, favorites and comments work on every model. The table Edit grant lets any user insert models; with visibility `none` it reveals no foreign rows |
| `training_run` | `row`, eager promotion, `defaultRowVisibility: none`, same grants | The trainer's experiment history, including failed and cancelled runs, visible to the trainer for the same reason. `model_id` is optional with `onDelete: setnull`, so the history outlives the model. `source` (0.1.14) is `ui` (the Train view, the default for the rows recorded before it) or `api` (`Forge:trainModel`); inserts pass it explicitly |
| `application` | `master`, `delegate: model_id`, `audit: false`, no grants | Secured by the model (see Key decisions). Master tables refuse grants. No audit: high-churn records. `onDelete: cascade` from the model. `status` is `completed`, `failed` or `cancelled`; `skipped_rows` counts the rows left without a prediction because of missing values. Inserts pass `source` and `status` explicitly |

Deletes are soft: a deleted row stays with `is_deleted` and disappears from queries and counts. Current EMS limitation:
a soft delete does not clean up a promoted row's entity and permissions, so every deleted model (and every model a
test run saves and deletes) leaves its entity until the platform fixes it or the next schema reset drops it; no
client API removes it. Since the stand's 2026-10-20 build (1.28.0) the entities API no longer returns a newly deleted
model's entity, while `grok s shares list` still lists its grants. The generic Domains view offers **New model...** to anyone with the
table's Edit grant; such a row has no engine blob, and Forge lists it and can delete it (the row only, unless its
file sits in Forge's own `forge/model/<uuid>/` layout).

### JSON column shapes

EMS `json` columns hold objects only; a list is wrapped in an object. TS types: `training/train-model.ts`,
`preparation/preparation-options.ts` (`PreparationOptions`), `engines/engine.ts` (`Hyperparameters`),
`storage/dataset-ref.ts` (`DatasetRef`) and `storage/dataset-fingerprint.ts`.

| Column | TS type | Shape |
|---|---|---|
| `model.target` (caption "Target details") | `TargetSchema` | `{name, type, semType?, categories?}`; `categories` for classification targets |
| `model.features`, `training_run.features` | `FeaturesSchema` | `{columns: [{name, type, semType?}]}`, in training order |
| `options` | `PreparationOptions` | Preparation replay, see below and "Preparation"; Forge writes `{preprocessingInfo, postprocessingInfo, missingValues: {mode, neighbors?, distance?, skippedRows}, skippedColumns?: [names], oneHotCategories?: {<column>: [categories]}}`; with Predict probability `postprocessingInfo` holds `class-probabilities` and, for two classes, `positiveClass`, `negativeClass`, `binaryClassificationThreshold` are set; models of the former regression mode (before 0.1.20) hold `binary-classification` with the same keys and `targetType` |
| `hyperparameters` | `Hyperparameters` | `{<train function input>: value}` |
| `metrics` | `MetricsRecord` | `{train: {<metric id>: number}, validation: {<metric id>: number}, test?: {<metric id>: number} (the final model on the rows held out before a search), dummy?: {train, validation, test?: {<metric id>: number}} (a model that ignores the features, fitted like the model on each split's fit rows, `dummyOf` / `dummyOutOfFold`; since 0.1.26), rows?: {train, validation, test?} (the rows each split was measured on), classRows?: {train, validation, test?: {<class>: rows}}, majorityClass? (the training rows' most frequent class), proxy?: {feature, skill} (a feature that alone predicts the target, `targetProxyOf`; the four since 0.1.26), r2Se?: {validation, test?} (a regressor's standard error of R2 on those rows, from their residuals, `r2StandardError`; since 0.1.27), baseline?: {<metric id>: number} (0.1.25 only: a trivial model on the training rows; read for an old record's quality, never written), positiveClass?, classes?: [{label, rows, train, validation}]}`; ids `mse`, `rmse`, `mae`, `r2`, `accuracy`, `f1`, `sensitivity`, `specificity`, `precision`, `npv`, `auc`, `balancedAccuracy`, `mcc`, `averagePrecision`, `logLoss`, `brier` (`auc`, `averagePrecision`, `logLoss` and `brier` for classifiers whose method returns probabilities; a model of the former regression mode has `auc` and `averagePrecision` of its scores; `balancedAccuracy` and `mcc` for every classifier; `classes` from Crux through `Eda:classificationReport`); class ids `precision`, `sensitivity`, `f1`, `auc`, `averagePrecision` |
| `splitting` | `Splitting` | `{scheme: none \| kfold \| holdout, folds?, trainFraction?, isStratified?, isShuffled?}` (`folds` for kfold, `trainFraction` for holdout; `isStratified` when the split kept each class's share; `isShuffled` false for a split in row order, absent in older models: shuffled; read by `splittingOf`); `none` only in older models |
| `search` (`model`, `training_run`) | `SearchRecord` | `{mode: tune \| best, metric, budgetSeconds?, maxTrials? (the limit; a continued one sums its runs'), strategy?: equal \| halving (best), seed, trials, completed, pruned, failed, elapsedMs, stopped: budget \| cancelled \| exhausted \| trials \| failed, holdOut?: {rows, fraction}, space?: {searched: [{name, type, low?, high?, log?, step?, choices?, simpler?}], pinned: [names]}, methods?: [{method, trials, outcome: complete \| failed \| abandoned \| unstarted, note?, eliminatedRound?}], leaders: [{method, hyperparameters, score, se, foldScores, trials, chosen, note?}]}`; absent without a search (`mode` `best` is Find best model, `methods` its candidates in cost order, `eliminatedRound` the round of successive halving one was dropped after); `space` (Tune) is in the schema's description since 0.1.19, `methods` and `test?: auto \| off \| <fraction>` (not written yet) since 0.1.21, `eliminatedRound` since 0.1.22, strategy and the one limit (budgetSeconds or maxTrials) since 0.1.23, chosen by the best score − se (score + se if minimized) for Find since 0.1.24 |
| `model.dataset_ref` | `DatasetRef` | Reference mode: `{kind: file \| query \| script, script, path?, id?, name?}`, see "Storage modes" |
| `dataset_fingerprint` | `DatasetFingerprint` | `{rowCount, columnCount, hash, columns: [{name, type, missingCount, min?, max?, mean?, categories?}]}` |

`options` keeps the keys of the platform's built-in models, so their preparation replays unchanged:
`preprocessingInfo`, `postprocessingInfo`, `positiveClass`, `negativeClass`, `binaryClassificationThreshold`,
`targetType`, `allowNulls` (`allowNulls` is read and ignored). Forge adds `missingValues`, `skippedColumns` and `oneHotCategories`; a
model without `oneHotCategories` replays one-hot, and one without `skippedColumns` skip-unique, as the built-in tool did. `PreparationOptions` and
`preparationOptionsOf`, which narrows a stored value to it, are in `preparation/preparation-options.ts`.

### Model blob

The `model.blob` column (type `file`) stores `file://System:DomainFiles/forge/model/<uuid>/model.bin`, the layout the
EMS row editor uses for file columns. The random path segment makes the file unguessable, and the row security of
`model` protects the pointer. The generic Domains UI shows the column but offers no download of the file.

### Storage modes

`model.storage_mode` (default `none`) records what a model keeps of its training data (`ModelStorage` in
`storage/model-fields.ts`), chosen in the Save dialog (see "Saving"):

- `none`: only `dataset_fingerprint`, enough to check that a new table fits the model.
- `reference`: `dataset_ref` (`DatasetRef`) points to the source; the data is not uploaded.
- `copy`: `dataset_table_id` is the id of an uploaded copy of the feature and target columns (no foreign key).

**Reference** (`storage/dataset-ref.ts`). `datasetRefOf(table)` reads the origin the platform recorded in the
table's tags: the creation script (`.script`, `DG.Tags.CreationScript`; one call per line, the first assigning the
table's variable, each line ending in a `//{"timestamp": ...}` comment, which is dropped). With `.DataQuery.id` it is a
`query` reference (`id`, `name` from `DataQuery.name`); a first line `OpenFile("<path>")` (or `OpenServerFile`) is a
`file` reference with `path`; any other script is a `script` reference. Without a creation script, a `source.file`
tag holding a server path (it has a `:`; a local file's tag holds only the file name) gives a `file` reference with
the script `data = OpenFile("<path>")` (the path escaped as a string literal). Anything else gives null: no reference
to offer. Which tables carry the
script: the platform records it after a function run, with data history on (the default), that is unprocessed or
runs without default result handling (`shell.dart`). **Browse > Files** opens a file that way (an `OpenServerFile`
call without default result handling, `file_editors.dart`), recorded as `<Name> = OpenFile("<path>")`; the tests
reproduce it with an unprocessed `OpenServerFile` call (`openIrisFromFile`). `grok.data.files.openTable`,
`grok.functions.call` and `grok.functions.eval` record nothing, and neither does a table built in code.
`openDatasetRef(ref)` opens a `file` reference with `grok.data.files.openTable(path)`. A `query` reference needs its
query (`grok.dapi.queries.find(id)`; a missing one is a `ForgeError`) and is then replayed like a `script` reference,
since its parameter values live only in the script: as the platform's data sync does, each line is evaluated in a
fresh `DG.Context` (`grok.functions.eval(line, context)`), and the table is the first line's variable. A stored
reference can be edited in the generic row editor, so a script is run only when every line is `<variable> =
<call>(<arguments>)` (an output accessor allowed) whose arguments, quoted strings aside, hold no call and no `;`;
anything else is refused with a `ForgeError`. The table is not added to the workspace. `storedDatasetRef(value)` narrows a stored `dataset_ref` to a `DatasetRef` (null when it is not one).

**Copy** (`storage/dataset-copy.ts`). `uploadTrainingCopy(columns, modelName)` uploads a shared frame of the given
columns (every row) with `grok.dapi.tables.uploadDataFrame` and returns the table id; the frame is named
`trainingCopyName(modelName)`, `<model name> (training data)`. The server keeps that name as the table's
`friendlyName` and makes `name` an identifier (`ForgeTestCopy...TrainingData`), so `grok s tables list --filter
"training data"` finds the copies. `deleteTrainingCopy(id)` deletes the table only when its `friendlyName` ends with
` (training data)`, so a `dataset_table_id` edited in the generic row editor cannot delete another table; a table
already gone is no error (`grok.dapi.tables.find` resolves undefined).

`has_training_rows` marks model files that embed training rows: `hasTrainingRows(engine)`, the method's
`meta.mlhasrows: true` on `train` (EDA's SVM keeps its support vectors). `legacy_id` is reserved for migrated models.

### Captions

Every column of the three tables declares a `friendlyName`, because the platform renders undeclared ones
differently in different places: the Domains **grid** (`Browse > Platform > Domains`) shows the raw name with
underscores ("Engine_kind") and no json columns at all, while the row's **context panel** shows every column with a
caption the client registry derives by splitting the name ("Engine kind") and json values as raw text. The server
drops a declared caption that equals the capitalized name (Name, Task, Features, ...); those render the same anyway.

| Column | Caption | Column | Caption |
|---|---|---|---|
| `name` | Name | `storage_mode` (model) | Data storage |
| `description` (model) | Description | `dataset_name` | Table |
| `engine_name` | Method | `row_count` | Training rows |
| `engine_namespace` | Package | `dataset_ref` (model) | Data source |
| `engine_kind` | Method type | `dataset_table_id` (model) | Data copy |
| `task` | Task | `dataset_fingerprint` | Data summary |
| `target_name` | Target | `blob` (model) | Model file |
| `target` (model) | Target details | `has_training_rows` (model) | Contains training rows |
| `features` | Features | `legacy_id` (model) | Legacy id |
| `feature_count` (model) | Feature count | `model_id` (run) | Model |
| `options` | Preparation | `status` (run) | Status |
| `hyperparameters` | Hyperparameters | `error` (run) | Error |
| `metrics` | Metrics | `started_on` (run) | Started |
| `seed` | Seed | `duration_ms` (run) | Duration (ms) |
| `splitting` | Data split | `tags` (model) | Tags |

`application`: `model_id` Model, `table_name` Table, `row_count` Rows, `skipped_rows` Skipped rows, `column_name`
Prediction column, `source` Source, `status` Status, `error` Error, `duration_ms` Duration (ms).

The Domains view of `model` offers the filters **Method** (`engine_name`), **Task**, **Data storage**, **Tags** (the
comma-separated text) and **Created** (a range). A `training_run` json column carries the same `description` as the
`model` column of the same name (the schema test compares them). The catalog grid reads the same captions with
`grok.dapi.domains.registry.rowProperties('forge.model')` in `ForgeApp.loadModels()` and sets
`column.meta.friendlyName`; the system column `created_on` is labelled "Created" explicitly and shown as a date
(`meta.format` = `GRID_DATE_FORMAT`, the cards' `DATE_FORMAT`; values and sorting stay datetimes), and `storage_mode`
cells show `STORAGE_CAPTIONS` through `onCellPrepare` (`customText`; the stored values stay). The grid shows Name,
Method, Task, Target, Data storage, Training rows, Tags and Created, in this order (`grid.columns.setOrder` and
`setVisible`); `id`, `version`, `updated_on`, `author_id` and the loaded `features`, `options` and `blob` (for the
card, **Applicable to** and **Download**) stay hidden. "No models yet." is shown while the catalog is empty.

## Engine contract (methods in the UI)

An engine is the set of functions that share `meta.mlname` (the engine id). `meta.mlrole` gives each function's role:

| Role | Signature | Notes |
|---|---|---|
| `train` | `(df, predictColumn, ...hyperparameters) -> model blob` | The other inputs are the hyperparameters |
| `apply` | `(df, model) -> dataframe` | Forge takes the first column as the prediction and the `proba_<class>` columns after it as the class probabilities, out of the returned frame |
| `isApplicable` | `(df, predictColumn) -> bool` | |
| `isInteractive` | `(df, predictColumn) -> bool` | Optional. `meta.mlupdate: 'false'` turns off live retraining |
| `visualize` | `(df, targetColumn, predictColumn, model)` | Optional |

Three more `meta` keys on `train`: `mlhasrows: 'true'` (the model file embeds training rows; EDA's SVM and
k-Nearest Neighbors), `mlserver: 'true'` (the method runs on the server: `isServerEngine`, which also keeps a script
in another language than JavaScript and Chemprop out of Find best model) and `mlnativenans: 'true'` (the method takes
rows with missing feature values as they are; EDA's XGBoost, Random Forest, Extra Trees, Hist Gradient Boosting,
CatBoost, Decision Tree and TabM; see "Missing values"). Two optional keys serve the search (see "Search"):
`mlspace` (the JSON search space over the `train` inputs, read by `searchSpaceText` / `searchSpaceOf`; without it the
method cannot be tuned; EDA declares one for every method but Naive Bayes) and `mlparallel: 'true'` (the method takes
concurrent `train` / `apply` calls, read by `isParallel`; EDA's methods, run on its pool of Crux workers). The
optional `mlenabled` says when a `train` input is used (`enabledRules` / `isEnabled` in `engines/engine.ts`, next to
`searchSpaceText`): JSON `{"<input>": <condition> | [<condition>, ...]}`, a condition an object whose clauses all hold,
a list any of them; a clause is `"<other input>": [<values>]` (compared as text), `"<other input>": {"gt": n}` / `{"lt":
n}` or `"task": ["classification" | "regression"]` (the task the method trains; an unknown task holds). `enabledRules`
gives `{}` without the key and undefined for a malformed one (the logic logs nothing; the view warns once and treats it
as no rules). The view disables an input whose rule fails (see "Components"), the search fixes such a dimension to the
default (see "Search"). EDA declares it for SVM (gamma, degree, coef0 by kernel, epsilon for a regression), Linear Regression (iterations while alpha > 0) and XGBoost (seed while subsample or colsample < 1).
The optional `mlprobabilities` says the method returns class probabilities (`proba_<class>` from `apply`): `'true'`,
or the name of a bool `train` input that turns them on (EDA: `'true'` on every classifier but SVM, whose `probability`
input it names; none on Linear and PLS Regression). In `engines/engine.ts`: `givesProbabilities(engine)` (the meta is
`'true'` or names such an input), `probabilityInput(engine)` (that input's name when the meta names a `train` input of
type `DG.TYPE.BOOL`, else undefined), `withProbabilityInput(engine, hyperparameters)` (the hyperparameters with
the input on: Forge always trains such a method with its class probabilities, and the method must ignore the input for
a regression, as EDA's SVM does; unchanged without one) and `visibleHyperparametersOf(engine)` (`hyperparametersOf` without the
input: the form, `TuneSettings`, the Method settings pane (`RunInfo.settingsOf`), the API's `hyperparametersFor`, `methodColumns`,
`Forge:listMethods` and `searchSpaceOf`'s default, so a space naming the input is refused
by the view and the API alike) and `visibleValuesOf(engine, values)` (the values without the input: the **Training runs** Method
tooltip). `hyperparametersOf` and `defaultHyperparameters` keep the input (the contract).
The optional `mlsemtypes` lists, comma-separated, the semantic types of the feature columns the method takes as they
are (`Molecule`; compared ignoring case and surrounding spaces): such a non-numerical column passes every preparation step
untouched (see "Preparation"), rule 7 leaves it out, and only the methods that take it are asked (rule 7c, see
"Training pipeline"). A numerical column keeps being a number whatever its semantic type. No EDA method declares it.
The temporary check method **Forge Check (molecules)** (`engines/check-method.ts`, four functions in `package.ts`,
tests named `Forge Check:`) declares `Molecule`: ordinary least squares with an intercept on the numerical features,
molecules ignored (all zeros with molecules alone), applicable only with a Molecule feature, every other feature
numerical and a numerical target. It is published only as a debug version and is deleted before this work reaches
master.

- An engine is complete, and usable, only with `train`, `apply` and `isApplicable`.
- A function engine receives the feature table and the target column. A script engine (a `DG.Script` or a package
  container's function) receives one table with a copy of the target appended, and the target name.
- The calls (`isApplicable`, `isInteractive`, `train`, `apply` in `engines/engine-calls.ts`) take the feature columns
  and build the table themselves, a frame of the columns given back by `onFrame` when the call ends.
- `isApplicable` and `isInteractive` race the call against their `timeoutMs` (`CHECK_TIMEOUT_MS`, 30 s, by default)
  inside the `onFrame` callback, so a check that does not answer gives the shared frame back at the timeout; it then
  fails with `NoAnswerError` (a `ForgeError`: `The method '<name>' did not answer in 30 s.`). `train` and `apply`
  have no timeout.
- `train` returns the blob as a `Uint8Array` or a `DG.FileInfo` (its `data` is used); anything else is a
  `ForgeError`. `apply` must return a dataframe with at least one column; columns named `proba_<class>` after the
  first are read as the class probabilities (AUC-ROC, log loss, Brier, the two-class curves, Predict probability), any
  other column is dropped.
- Hyperparameter defaults come from the `train` annotation (`//input: int iterations = 20`). The platform keeps them
  as text in `Property.initialValue` (`Property.defaultValue` stays null), a string one in quotes (`'RBF'`);
  `defaultValuesOf` (used by `defaultHyperparameters` and for the imputation inputs) converts them by the input type
  and strips the quotes.
- `EngineRegistry.discover()` calls `DG.Func.find({meta: {mlrole}})` once per role, groups by `mlname`, takes kind and
  namespace from the `train` function, and lists function engines first, then scripts, each by name. The kind is
  `EngineRegistry.kindOf(func)`: `function` for a function type starting with `function` (a package's own functions),
  `script` for any other (a script, `docker-func` of a package container).
  If a package is registered twice, the later function of a role wins.
- The namespace is the package name for function engines (EDA registers as `Eda`) and the `nqName` prefix for scripts.
- `isApplicable` on an engine without that role throws `ForgeError`; `isInteractive` without it returns `false`.
- Discovery reads the client function registry synchronously; script engines that are not loaded into it yet are
  missed. No script engines exist yet to verify this.

### Choosing a method

- `applicableEngines(engines, features, target, timeoutMs?)` (`engines/applicable-engines.ts`) asks every complete
  engine's `isApplicable` at once (`Promise.allSettled`) on the feature columns (each call with its own frame).
  `applicable` keeps the given order (discovery order: functions first); an engine whose check throws, or does not
  answer within `timeoutMs` (`CHECK_TIMEOUT_MS`, 30 s: `NoAnswerError`), is
  left out and returned in `failed` with its error, for the caller to log (nothing is logged here). On iris, Species
  gets every EDA method but Linear Regression and PLS Regression (14); Petal.Length every one but Softmax, Naive Bayes
  and LDA (13).
- `selectBestEngine(engines, features, target, selected = features)` (`engines/best-engine.ts`) is the built-in tool's
  suggestion, ported as is: a `selected` column with the `Molecule` semantic type gives `Chemprop`; a classification (the target is not numerical)
  with at least one categorical and one numerical feature gives `XGBoost`; a regression with five or more numerical
  features gives `PLS Regression`, any other regression `Linear Regression`; everything else `XGBoost`. "Numerical"
  and "categorical" are the platform's `isNumerical` / `isCategorical` (dates count as numerical, as in the built-in
  tool); a feature named like the target is not counted. A suggestion not in the list gives the first engine, an
  empty list undefined. The built-in tool matched `<package>: <name>`; Forge's registry keeps one engine per name, so
  it matches the name.
- `runsOnServer(func)` (`engines/engine.ts`): a `DG.Script` in a language other than JavaScript, or a package
  container's function (`func.type` `docker-func`). `isServerCheck(engine)`: its `isApplicable` runs on the server, so
  the Train view does not wait for it.
- `isServerEngine(engine)`: the training data leaves the browser (`Forge:listMethods` reports it as **Runs on**; Find
  best model leaves such a method out). True for a `train` that `runsOnServer`, a `train` with
  `meta.mlserver: 'true'`, or a name in `SERVER_ENGINES` (`['Chemprop']`, whose functions do not say so yet).
- `hasTrainingRows(engine)`: `meta.mlhasrows: 'true'` on `train`.
- `handlesMissingValues(engine)`: `meta.mlnativenans: 'true'` on `train`; it makes `keep` the default missing-values
  mode (see "Missing values").
- `declaredSemTypesOf(engine)`: the method's `meta.mlsemtypes` split on commas, trimmed, empties dropped, once each
  ignoring case, in the method's own spelling (`Forge:listMethods`' **Semantic types**); `[]` without the key.
  `featureSemTypesOf(engine)`: that list lower-cased. `featureSemTypes(engines)`: their union, once each.
  `takesSemTypes(engine, semTypes)`: the method's list holds every one of `semTypes` (ignoring case; true for none).
