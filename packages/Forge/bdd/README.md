# Forge — BDD features

The manual scenarios of Forge (`core/docs/features/platform/predictive-modeling/forge/manual-checks.md`) and the UI of
stages U1 and U2 (the Models view, the Output and Trained models groups, Find best model) as features on
`@datagrok-libraries/bdd`. Each feature names in its description the scenarios it translates and what it does not
claim; `features/MISSING.md` holds what is still open (two platform defects) and what a round removed on purpose.

| Feature | Scenarios | What it walks |
|---|---|---|
| `train/train-iris.feature` | 2.1, 6.2 (1-3), 2.5, 5.1, 5.2 (1-2), 5.13 (1-2), 2.2, 2.3, 2.8, 4.7 (1), 5.5, 5.6, 5.7, 5.4 | the view on iris and its first training, its groups (Data, Method, Output, Validation, Trained models) and the current model card (settings, Balanced accuracy, Overfitting and its tooltip), a card pinned and unpinned, the Runs grid and a restored run, a feature the method cannot use, the browser methods of a regression and an invalid setting, every method and the user's choice with the "cannot learn from this selection" balloons, Find best model (Method Auto, Search options, Max trials refused below the checked Candidates, two Candidates, the Search panel and the Auto-tuned model card), a classifier's results and its wrong predictions, the Save dialog's Name checks and storage texts, the saved models' cards and Details in the Models view, the two balloons' links, a slow method (RealMLP) on Train only and its cancel |
| `train/train-winequality.feature` | 2.4, 5.2 (4), 5.3, 5.12 (1-3, 5) | the type classifier's panels, the quality regressor and the Target/Features conflict, Linear Regression on 6497 rows, a change that supersedes an XGBoost training, a regressor's results, a hovered point as the table's row |
| `train/train-iris-gaps.feature` | 3.11, 3.12, 5.11 (1-3), 5.13 (3) | iris with cleared cells, on SVM (XGBoost's keep claimed once): the Preparation group and its Missing values, Skip rows counted and recorded, Impute with its settings and an invalid one, a feature unchecked and checked again, a cell cleared later counted at the next change, a hovered point as the table's row with the same values |
| `train/train-demog.feature` | 3.14 (1), 3.15 (1), 5.8, 5.9, 5.10, 5.14 | demog in the Train view: a date feature and a date target flagged, one-hot on and off, an id column left out and not asked for at Apply, the Output group (Predict probability, Classification threshold, Best threshold by), a typed threshold re-cutting without a training ("Customized") and Set putting back the best one ("Best for F1 score"), an invalid threshold blocking training, the ROC curve's marked point following the threshold |
| `integration/table-pane.feature` | 6.1 (1-7), 4.13 (3) | the table pane Models after the built-in panes: the fitting lines newest first, the run icon and Train tooltips, the name's three-line tooltip and row menu, the run icon's application, the name opening the model, the lines of other tables (cars lists the demog regressor by close names), "No model fits this table.", Train opening the Train view |
| `apply/apply-iris.feature` | 3.1 (3-5), 3.4, 4.10, 3.3, 3.13, 3.7 (1, 2, 4), 3.14 (2-5), 3.9 | the Apply dialog's presets and its prediction column, Apply... from the model's menu in the Models view and the column's tag and Predicted by pane, close, far and repeated column names, missing values skipped and imputed, a row without a model file, every red row of the mapping, ML \| Models opening Forge's dialog and the shared tag, Delete model from the menu and the orphaned column |
| `apply/apply-winequality.feature` | 3.2, 3.6, 4.4 (3) | the quality model preset with every column matched, decimal predictions, a cancelled application (a batch of one row) and the model's Activity and Last run |
| `apply/apply-demog.feature` | 3.15 (2-4) | the Apply dialog on demog's natural gaps: the gapped columns and their counts, the rows without a prediction by default and the skipped count, Impute predicting every row on a copy |
| `catalog/catalog.feature` | 4.0 (3), 4.1, 4.2 (1-2), 4.3, 4.4 (1-2), 4.5, 4.6, 4.7 (2-3), 4.8, 3.7 (3), 4.11, 4.12 (1-3), 5.15, 2.6, 4.9 | the Models view's cards (what a card says, the three-line tooltip, the marks of the current and selected models), the search by text and by #tag with the counter, the sort menu, the list and table modes (the table's columns and sort), the mode and sort remembered by a new view, a model's Details, Performance and Activity, two models selected with Ctrl+click compared in the panel and through Compare, the model's menu (Apply..., Edit model..., Share..., Download, Delete model), tags and a rename, Download, Applicable to, a share from the menu taken back from the Sharing pane, Run Evaluation, the deletes from the menu |
| `app/app-and-menus.feature` | 1.1, 1.2, 1.3, 1.4, 1.6, 2.9, 4.13 (1-2), 6.4 | the Models view from Browse > Platform > Predictive models (at /models) and from Forge:forgeModels, ML > Models listed exactly, the catalog's toolbar (Refresh, the mode icons, Sort, the search, Applicable to), no "Engine" anywhere, ML \| Models opening Forge's Train view and Apply dialog |

All are `@journey`: one test each, the Background once, the scenarios in order, each putting back what it changed.
The nine that save models or read the catalog are `@serial` (one at a time; the catalog, the Apply dialog, Applicable
to and the table pane read every model the account sees, and the Models view's mode and sort and Find best model's
options are the account's settings), and so is `train-iris-gaps`, which saves nothing but keeps a run to two lanes
(three sessions starting at once have stalled the stand); `app-and-menus` saves only its own table's training run,
swept at its start and end, claims neither the catalog's mode nor its order, and runs beside them. The apply, catalog
and table-pane features train their models in the Background through `Forge:trainModel` (no data stored unless a step
says so), so every claim names the feature's own models. Every Background ends with `no balloon of any colour should
have been shown` and `no errors should have been logged`: the journey harness takes the balloons and the logged errors
at each scenario's start, so what a Background raised would never be claimed otherwise. No scenario is a
`@known-failure`: the two platform defects the features meet are `## Still open` lines of `features/MISSING.md`, each
with the claim to add once it is fixed.

## What changed on 2026-12-01, and why

The features were written before stages U1 and U2 and went stale with them (on the local stand 1 of 10 was green).
This round brought them to the current UI, removed what the package's own tests already check, and added the new UI.

**Why the old steps went.**

- Stale since stage U1: the view is **Models** at `/models` (no longer the **Forge** app: no Browse > Apps > Forge, no
  Methods grid), it shows the models as **cards** by default (the grid only in the table mode), and its toolbar keeps
  only Refresh: Apply..., Delete model and Compare are in a model's menu, which also has Share...; the model tooltip is
  three lines. Every `the "Forge" view`, `second grid viewer should list the Forge model`, `user clicks on the Forge
  model … in second grid viewer`, `"Apply model" / "Delete model" / "Compare in a new view" icon` step, the Methods
  grid scenario of app-and-menus (1.3) and its tooltips, and the old tooltip claims of catalog, apply-iris and
  table-pane were rewritten or removed.
- Stale since stage U2: Predict probability, Classification threshold (the old Positive class cutoff) and Best
  threshold by are in the **Output** group, Predict probability keeps the classifiers (no regression mode, no
  regressors listed, no retrain on the toggle), the Method list starts with **Auto** (Find best model), the groups end
  with **Trained models**, the balloon reads "`<M>` cannot learn from this selection; `<S>` is chosen for now.", and
  Performance has Log loss and Brier score (8 rows for a classifier, 12 for two classes). train-demog 5.10 and 5.14,
  the method lists and balloons of train-iris, the group lists of train-demog and train-iris-gaps, and the
  Performance row counts were rewritten.
- A server method (Samples' PyKNN Docker engine) joins the Method list on a stand that has it: the method lists are
  claimed as the browser methods exactly (`… should offer the browser methods …`).
- Duplicates of the package's API tests (`src/tests`): the saved model's fields, fingerprint, folder, training copy
  and linked run (train-iris 2.2, 5.5, 5.6; storage-tests), the one-hot and probability models' stored options and
  their applications (train-demog 5.8, 5.9, 5.10; apply-tests, training-tests), the threshold's re-cut metrics and the
  ROC curve's AUC (training-tests, metrics-tests), the cancelled run's record (training-tests), the run counts of a
  superseded training (ui-tests), the predictions against the stored Accuracy and MAE, every application's record and
  Forge:applyModel with its refusal (apply-iris 3.1, 3.5, 3.8 removed, 3.13's Impute check; apply-winequality;
  apply-tests), the model as an entity with its grants, the Compare models table's columns and values, the downloaded
  file's size, and what a delete leaves (catalog; catalog-tests, storage-tests).
- Slow: SVM on a 50000-row demog (train-demog 5.4) and on 6497 rows (train-winequality 5.2, 5.3) took minutes. 5.4
  moved to train-iris with RealMLP (never retrains by itself, about 4 s on iris), 5.3 supersedes an XGBoost training,
  and 5.2 on winequality keeps Linear Regression.
- train-iris's `@known-failure` scenario (the disabled OK's reason) is gone, per the lead's rule: the defect is a
  `Still open` line of `features/MISSING.md`.

**What was added.** The Models view (Browse > Platform > Predictive models, /models), its cards, the three-line
tooltip, the search by text and #tag and the counter, the sort menu, the list and table modes, the mode and sort a new
view remembers, Ctrl+click selection and Compare from the menu, Share... from the menu (app-and-menus, catalog); the
Output group with the threshold's status and Set (train-demog); the Trained models group, a pinned card and the
overfitting status, and Find best model with two Candidates and Max trials 2 (train-iris).

**Bindings.**

- `catalog-grid.ts` was removed (it read the catalog grid and the Methods grid by drawn rows), with `catalog.ts`'s
  grid gestures (`user selects / toggles / right-clicks / hovers over the Forge model … in {widget}`, `the … cell of
  the Forge model …`, the Methods grid steps, `{widget} should not list the Forge model`, `no drawn cell or header of
  …`, `{widget} should have N selected rows`) and `train.ts`'s `{widget} should list the Forge model` and `user clicks
  on the Forge model … in {widget}`. A card or a line is now the `catalog card` / `catalog line` kind, so the
  library's own click, right-click, Control-click, hover and state steps act on it.
- New in `catalog.ts`: `the catalog should show exactly … among the models ending in …` and `… should mark exactly
  …` (the cards or lines in their order, and the current and selected ones), `the catalog counter should show N of
  the catalog's models`, `the open menu should list exactly …`, and the account-setting resets `the Models view starts
  with cards sorted by Created, newest first` and `Find best model starts from its default search options` (each
  puts the account's own setting back at feature end). `user reopens the Forge model … in the catalog` clicks cards.
- New in `train.ts`: `… should offer the browser methods …` and `user keeps only … checked in {element}` (Find best
  model's Candidates); `the … group should show exactly the inputs …` skips a captionless status row.
- New in `elements.ts`: `model catalog` (was `forge app`), `catalog search`, the kinds `catalog card` and `catalog
  line`, and `current trained model card` / `pinned trained model card` with the parts `title`, `best`, `settings`,
  `metric`, `value`, `status`, `pin` and `unpin`.
- Removed with the claims that used them: the API-duplicate server steps of `server.ts` (the model row's fields, the
  fingerprint, the model folder and the training copy, server tables by name, the linked run, the entity's grants, the
  downloaded file's size, the deleted folder, the saved seed, `the Forge model … is deleted through the API`), of
  `apply.ts` (the predictions against the stored Accuracy and MAE, Forge:applyModel and its refusal), and of `train.ts`
  (the noted readings, the AUC in a title and under a curve, the 50000-row demo table, the long training budget), and
  `the first Forge view should be shown`.
- The stored fields of a run and of an application went from the steps (review of 2026-12-01): `the shown training
  should be the newest training run of the table …` no longer takes `| field | value |` rows (engine, task, target,
  settings, `row_count`, `options`, `source`, `model_id`), and `the newest training run of the table … should have:`
  and `the newest application of the model … should have:` are gone. A training is proven by its shown run being the
  table's newest, an application by its model's application count. The fields are the package's training, storage,
  UI and apply tests; the three not asserted there yet (a run's `row_count`, `source` ui, an application's
  `duration_ms`) are rows of `libraries/bdd/API_TESTS_TO_WRITE.md`.

## Running

From `packages/Forge` (Git Bash; in PowerShell set the variables with `$env:NAME = 'value'` first):

```bash
cd ../../libraries/bdd && npm run build && cd -          # only when the library reports a stale build
npx playwright install chromium                            # once per machine
DATAGROK_URL=http://localhost:8888 DATAGROK_SERVER=localhost DATAGROK_LOGIN=admin DATAGROK_PASSWORD=admin \
  DATAGROK_SHARING_LOGIN=bddsigner FORGE_BDD_GROK_HOST=localhost npx grok-bdd run --workers=4 --reporter=list                         # compile --check, then Playwright
npx grok-bdd run --reporter=list generated/train/train-iris.test.ts   # one feature (the same variables)
npx grok-bdd run --reporter=list generated/apply generated/catalog    # one or more folders (generated/integration: the table pane)
```

- The session signs in through the login form (`DATAGROK_LOGIN`, `DATAGROK_PASSWORD`; no dev key is needed).
  `DATAGROK_SHARING_LOGIN` names the second account, so the setup creates no `bddsecond` user.
- The server claims run the `grok s` CLI of the workspace (`datagrok-tools`) from Node, against the alias
  `FORGE_BDD_GROK_HOST` (`local` by default, `~/.grok/config.yaml`). The CLI signs in with that alias's keypair, and
  its user must be the page's: every server step compares `grok s raw GET users/current` (read once) with the page's
  current login and fails when they differ, since a user's queries read only the rows granted to that user.
- A `grok s` call costs about 0.2-0.3 s on the local stand; a full run makes 211 (264-265 before 2026-12-01, when the API-duplicate
  reads went; app-and-menus none): a model row is read once for the fields a model keeps, a model sweep reads its exact names beside its family
  query and reads the server back only when it deleted something, and a feature sweeps once at its end.
  `FORGE_BDD_GROK_LOG=<file>` appends one line per call with its time.
- `bdd/` is not linted: the package's `lint` covers `src/` only, as in every public package with BDD bindings (Chem,
  Bio, PowerPack, …); linting it would need a root-config override of `new-cap` for `Given` / `When` / `Then`.
  `npx tsc -p bdd` type-checks it.
- `DATAGROK_SHARING_LOGIN` is the account `catalog.feature` shares a model with (the stand's `forge.tester`); its
  name in the Share dialog and the Sharing pane is the account's friendly name, read from the server.

The stand needs: Forge published by the session's user (`grok publish local`: the debug build is the admin's), EDA
with its sixteen methods and `knnImpute` (Impute in `train-iris-gaps`, `apply-iris` and `apply-demog`), PowerGrid (the
Forms viewer of Compare), the second account, and `iris.csv`, `winequality.csv`, `demog.csv`, `cars.csv` and
`country-languages.csv` in `System:DemoFiles`. A run uses at most two lanes, also with `--workers 4`: the `@serial`
features share one, one after another, and app-and-menus runs beside them. A full run took 3.5-3.6 minutes with
`--workers 4` (2026-12-01, the local stand, twice green in a row; the serial lane: train-iris 45-46 s, train-demog 32
s, catalog 30-31 s, apply-iris 20 s, apply-demog 16-19 s, train-iris-gaps 13-14 s, train-winequality 12-13 s,
table-pane 11 s, apply-winequality 6-7 s; app-and-menus 13-15 s beside it). A run of several features on one page can fail
on a `legend-icon-marker-picker` the platform leaves on `document.body` (`legend_interaction.dart:176`): a known
platform defect, tracked in `core/docs/features/platform/predictive-modeling/TODO.md`. With three lanes (train-iris-gaps beside the serial lane), three of five whole runs that day
failed their first features: the stand took up to two minutes to serve the first shell and the first `grok s` call
timed out (`fetch failed`), as a plain probe of three sign-ins at once showed once; with two lanes the run did not
stall. `--headed` runs a window per lane, and a window in the background runs its timers slowly (apply-iris took 2.9
minutes there).

## What a feature leaves on the server

| Left by | Cleanup, at feature start and end, read back |
|---|---|
| Saved models `forge-test-<purpose>-{time}` | `Given no Forge models named "…" are on the server`: the exact names (read beside the family query) and the family members older than an hour (a killed run; the family read oldest first), deleted in the page with `Forge:deleteModel` (the row, its model file folder, its uploaded training copy); when any was deleted, read back by the exact names and the ids deleted (no row), the folders and the copies gone. At feature end one sweep covers every name and table the feature's steps named |
| Models of the API fixture `a Forge model "…" is trained on the current table through the API with:` | the same sweep, the model and its table added by the step to the feature-end sweep; the Background's sweep lists every name a scenario may leave (a renamed model's new name too) |
| Hand-made rows `forge-test-<x>-hand-{time}` (`grok s domains insert`, no model file) | the same sweep (the row only: it has no folder) |
| Applications of a feature's model | deleted with the model (`Forge:deleteModel`); a scenario counts them for its own model only |
| Training runs of the tables `forge-test-iris-{time}`, `forge-test-irisgaps-{time}`, `forge-test-wine-{time}`, `forge-test-demog-{time}` (the tables a feature only applies to have no runs) | `Given no Forge training runs of the table(s) "…" are on the server` (comma-separated): `grok s domains delete forge.training_run --filter dataset_name = …` for each table and each stale table of their families, at most 20 deletes of 1000 each (more fails); the count of every one of them read back 0 |
| The share of `catalog.feature` (4.12) with the second account | taken back in the same scenario through the Share dialog and read back gone with `grok s shares list`; if the scenario fails in between, taken back first at feature end with `grok.dapi.permissions.revoke` in the page and read back gone with `grok.dapi.permissions.get`, both of which go to the model's wrapper project, where the grant lives (the entity itself refuses a direct grant); once the model is deleted the page no longer gets its entity (below), so the feature end reads `grok s shares list` instead and fails when the grant is still there; only such a failure or a killed run (no feature end) leaves that grant on the model's entity, which outlives the model (below), granted to the second account only |
| The opened tables | the shell reset closes them; nothing is saved |
| The account's Models view setting (mode and sort, `grok.userSettings` "Forge view" / "models") and Find best model's options ("Forge Tune" / "Find best") | `the Models view starts with cards sorted by Created, newest first` and `Find best model starts from its default search options` delete the setting (read back gone) and write the account's own value back at feature end (read back); a killed run leaves the defaults |

Deletes are soft and a saved model is an eager entity, so each saved model leaves an entity behind (an EMS issue).
Since the stand's 2026-10-20 build (1.28.0) the entities API (`entities/{id}`, `entities/get`, the listing) no longer
returns a newly deleted model's entity, though its row and permissions stay and `grok s shares list` still answers for
its id; older ones are still returned.
A full run saves 20 models (train-iris 6, train-demog 1, train-winequality 1, apply-iris 2, apply-winequality 1,
apply-demog 1, catalog 4, table-pane 4; train-iris-gaps and app-and-menus none) and so leaves 20 such entities, plus 5 platform projects
named after models (the wrappers the platform keeps a row's shares in). The entities of `grok s raw GET
'entities?text=forge-test'` whose name starts with `forge-test` grew by 17 in a full run of the seven M1a/M1b features;
the three M1c features add 7 models per run (`forge-test-pane` grew by 36 over ten runs of table-pane, a few missed by
the search: `entities?text=forge-test-cat-quality` lists some it misses). `training_run`
is eager too, so every recorded run leaves an entity as well; that search does not count them (a run's entity is not
named after its table).

## Forge's vocabulary (`bindings/`)

- `elements.ts`: the kinds `group` (a collapsible group by its caption, `aria-expanded` on its header), `results
  panel` (a panel of the results by its title) and `detail` (a caption-value row of a key-value table of the context
  panel or a tooltip (Details, Sharing, a model's tooltip): `value of "Applications" detail in context panel`) and `model line` (a line of the table
  pane Models by the model's name, with the parts `run icon`, `name` and `menu arrow`: `run icon of "…" model
  line in "Models" pane in context panel`), the elements `results area` (the Train view's readiness), `ROC Curve
  panel` (its title carries the AUC, which the kind's whole-title match does not take for "ROC Curve"), `model
  catalog` (the Models view), `catalog search`, the kinds `catalog card` and `catalog line` (a model's card in the
  cards mode and its line in the list mode, by the model's name), `current trained model card` and `pinned trained
  model card` (Trained models; parts `title`, `best`, `settings`, `metric`, `value`, `status`, `pin`, `unpin`), `train
  form`, `form splitter`, `seed copy icon`, `tags box`, `tag chips`, `column search`.
- `results-state.ts` (no steps): the results area's `aria-busy`, `aria-invalid` and `data-forge-run-id` (the shown
  run, or `requireShownRun`, which fails without one), the seed shown (`shownSeed`: the results' Performance panel's,
  or a model's Performance pane's in the context panel when a step asks for it) and the context panel's title, read by
  `train.ts`, `server.ts`, `apply.ts` and `table-pane.ts`.
- `pointer.ts` (no steps): the pointer's approach to a target, from a point beside it and then in five moves, for the
  hovers whose tooltip answers a moving pointer (`catalog.ts`, `columns.ts`, `train.ts`).
- `grok-s.ts` (no steps): the CLI, the identity guard, the model, run, application and share reads, the second
  account and the take-back of its grant, the model and run sweeps and the one feature-end sweep that the sweep and
  fixture steps add their names and tables to, a step's comma-separated list, a dotted path into
  a row, a model file's folder. A model row read by its name (or created by a step) is remembered: the fields a model
  keeps (id, blob, metrics, seed, fingerprint, the training copy's table id) are read from it, also after the model is deleted, while a field that
  changes (tags, description) is read anew; a sweep forgets its names.
- `train.ts`: the shown training (`user remembers the shown training`, `a new training's result should be shown`:
  ready and a run id other than the remembered one, which it then remembers; `the same training's result should be
  shown`), the demo-file opener (`OpenServerFile` unprocessed, so the table keeps its creation script and Save offers
  Reference; done when its semantic types are detected and its view is current with its own grid shown), the API
  fixture `a Forge model "…" is trained on the current table through the API with:` (target, features, method,
  missing values, storage, tags, description), the task bar entries counted since `user counts the task bar entries`
  (with every text each showed): their count, the end of such an entry, a text it showed or never showed, its cancel
  and a change while a training runs, no balloon of any colour, the balloons closed, the clipboard and a Runs cell
  against the shown seed, two readings against each other, `user reopens the Forge model "…" in the catalog` (another
  card shown first, since the context panel is built again only for a model it does not show) and the context panel
  showing the model or not, a balloon's link by its model, the sizes of the results panels kept, a pointer slid onto
  an element in five moves, the shown groups of the train form and the shown inputs of a group (in order, a row
  without a caption left out), the browser methods a Method input offers (Forge:listMethods's server methods left
  out), the items of a multi-choice input kept checked (Find best model's Candidates), and a ROC curve's current row.
- `server.ts` over `grok-s.ts`: the sweeps above and the claims `… Forge model(s) named "…" should be on the server`,
  the newest training run of a table, `the shown training should be the newest training run of the table "…",
  with:` (a dotted path into a json column, `empty`, `present`, `number` or the value as text), the run count against
  a remembered one, the seed shown against the shown training run's, a grid cell against a stored metric to three
  decimals (the Performance pane), a hand-made row without a model file, a model's applications (their count, the
  newest one's fields and its time as the start of Last run), a share with the second account
  (`DATAGROK_SHARING_LOGIN`) present or gone, and a column tagged with a model's id.
- `apply.ts`: cells emptied, a value against a regular expression, a column's count of missing values, the rows with
  a gap in any of some columns, a column empty exactly in those rows, a named open table without a column matching a
  pattern, a named table closed, a column without a tag, the option a Dart radio input has chosen, the columns a
  column picker offers exactly, a column against the predictions of the model on the features imputed with
  `Eda:knnImpute` (apply-demog), and the context panel's title.
- `catalog.ts`: the catalog's loads (`user remembers the catalog loads`, `every catalog should have reloaded`, `the
  shown catalog should have reloaded`; every open Models view's models pane, a hidden one read through
  `grok.shell.views`), the cards or lines the shown catalog lists and marks among the feature's own (`the catalog
  should show exactly / mark exactly … among the models ending in …`, read once it is not reloading), its counter
  against its frame, the two account-setting resets above, a grid scrolled to a column and the captions a grid draws
  (the table mode's grid, `showFriendlyName` off), the open views of a name, a top-menu group's items exactly, the
  open menu's items exactly, and the Share dialog's second account picked (its grant on the model in the context
  panel taken back first at feature end, should the scenario fail before removing it), removed and named by the name
  the platform shows.
- `columns.ts`: the user's table has no mouse-over row, then the one a viewer reports as hovered (the Train view is
  not a table view, so the library's "the table" is not the one it trains on), or one holding the hovered row's
  values in some columns (a viewer of the results draws the rows a training kept, so after a skipped row its row
  numbers are not the table's), and a scatter plot's point hovered by its row (`pointToScreen`: the plot reports
  `marker of row <n>` areas for its first 20 rows only).
- `table-pane.ts`: a named open table set as the current object (forced, not frozen: a frozen set drops the next
  unforced change of the current object for a second; set again until it stays, since a view opened just before sets
  its own), a pane of the context panel after another (the DOM order of the pane headers), and the model lines of a
  pane (`name of model line in …`) that start with `forge-test-` and end in the run's `-{time}`, in order.

Steps that another package could use carry a `LIB-PROMOTE:` comment.

## What the platform gave these features

- The Train view publishes `aria-busy`, `aria-invalid` and `data-forge-run-id` on its results (`ARCHITECTURE.md`,
  "Automation surface"), so "a new training's result should be shown" waits for the training that a change starts and
  names its run, and "should be invalid" waits for the problem it found; the groups publish `aria-expanded`.
  `aria-busy` is also true while a chosen server method waits for its check.
- The scatter plot reports `hovered row` (1-based) and `marker of row <n>` areas; the grids of the results report
  `row order` and their cells by table row (`text of cell 71 of Sepal.Length` in Wrong predictions).
- Every grid of the results reports its cells (`text of cell 1 of Metric`), the scatter, bar and PC plots their rows,
  bars and axes; the Runs grid its `cell <r> of #` areas, clicked after the panel is scrolled into view.
- A red columns input marks its editor (`d4-invalid` on the `<div>` editor and the label, no `aria-invalid`), so the
  claim is `editor of Features input should be invalid`.
- The "Select columns..." dialog's grid reports only the rows it draws: a column below them is typed into its Search
  box first.
- The Models view carries `forge-app`, and its models pane `.forge-catalog` publishes `aria-busy` and
  `data-forge-catalog-load` (`ARCHITECTURE.md`, "Automation surface"): a delete or an edit is claimed by a later load
  in every open catalog, a Refresh by a later load in the shown one, before the cards are read, so a card's absence is
  not read off the old ones. Its gallery body carries `mode="Brief|Card|Grid"`, a mode icon `d4-current`, a current or
  selected card `d4-current`; the counter reads `N` or `N / M`.
- The table mode's grid reports `header <column>`, where the grid's hit test finds the header cell whose text is the
  drawn caption (`{widget} should show the columns`), and `sort column` / `sort direction`. A grid in a narrow pane
  (Activity) reports only the columns it draws: the feature scrolls to a column first.
- A red column input of the Apply dialog marks its editor and label (`d4-invalid`), its Model choice the `<select>`; the
  summary of Columns carries `aria-invalid`; the disabled OK carries `aria-disabled` but shows no reason on hover in a
  dialog (a platform regression).
- A Dart radio input marks its option only by `checked` (no value attribute, every option reads "on").
- A task-bar entry shows its job's text first and then its progress ("Rows 1-1 of 6497").
- A vertical top-menu group holds its items in `.d4-menu-item-container-fixed`; the ML menu is shown over a table view
  only.
- The Share dialog's user typeahead finds an account by the start of a word and shows its friendly name ("Forge
  Tester"), as do the dialog's grant rows and the Sharing pane; `grok s shares list <id>` lists the grant made through
  the dialog, so it is the claim of record.
- The Train view does not follow a cell edit (as the old tool, which follows added and removed columns only): a cleared
  cell counts at the next input change.
- The OK of "Select columns..." sets Features at a microtask after the click, and the view's check (`aria-busy`)
  starts in it, before the next step can read the page: a run count read after it waits for that check. The features
  still read the Features text back after a toggle that trains nothing.
- The ROC Curve's scatter plot reports `rows shown` and its markers (a `circle` at the cutoff, `dot` elsewhere) but no
  `current row`: the claim reads the current row of the frame it shows. With Predict probability the Performance
  panel is in the second row, next to Confusions, and its grid reports only the Metric column until it is scrolled to
  Train.
- The context panel's panes are claimed in the DOM order of their headers (no order signal); a table is made the
  current object through the API (a corner click does not, and a cell click makes the cell current). For two seconds
  after a pane is expanded the platform drops any current-object change that is not forced (`propertyEdited`); a click
  on a pane line's name forces its change, so it opens the model right after the pane is expanded.
- The table pane matches close column names: cars' `height` and `curb.weight` fit a model of HEIGHT and WEIGHT.
- A disabled button's reason (`ui.setDisabled`) shows on no hover since 2026-10-02/03, in a dialog or in a view
  (`features/MISSING.md`).
