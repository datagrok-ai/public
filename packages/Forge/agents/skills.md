# Forge: predictive models

Forge trains, applies, evaluates and manages machine learning models (classification and regression) on Datagrok
tables. Every function below runs in the browser: call it through the `datagrok_exec` tool with
`grok.functions.call('Forge:<function>', {...})`. They run in the page, not on the server, so a server-side function
call cannot run them. Apart from `shareModel`, which opens the platform's Share dialog, they open no dialog: a mistake
fails the call with one sentence that says what to fix.

## When to use

Any request to predict a column from other columns, or to train, apply, evaluate, compare, find, describe, rename,
tag, share or delete a model. Not for clustering or PCA. Not for models of the earlier predictive modeling tool: Forge
does not list or open them; where the platform still lists one (Recent, Favorites, Shared with me, project links), it
shows only a note and offers no commands.

## User intent -> call

| User intent | Call |
|---|---|
| Which methods exist, what settings they take | `Forge:listMethods` |
| Which methods can learn from my table, which one Forge suggests | `Forge:listMethods` with `table` and `target` |
| Which models exist, which fit this table, which predict X | `Forge:listModels` (`table`, `target`, `name`, `task`, `method`, `tags`) |
| Tell me about this model, what does it need, is it any good | `Forge:getModel` (`quality` for the verdict, `findings` for its evidence) |
| Compare models | `Forge:listModels` (validation metrics per row) or two `Forge:getModel` results; for the models of a Train view session, tell the user to check two rows or more in **Compared models**: the main view then compares them (a chart, a metrics grid with a click on a metric's header to rank by it, and insights with a corrected paired t-test when every model ran k-fold CV with five folds or more on the same rows and folds) |
| Train a model, predict X from Y | `Forge:trainModel`: without `name` it trains and measures only; with `name` it saves, keeping no training data (`storage` `none`) unless the user asks for a copy |
| Find the best method / model for my table | `Forge:trainModel` with `method: 'auto'`: tries the methods, each with an equal share of the limit (or, with `search.strategy: 'halving'`, successive halving down to the best three, tuned), trains the best one (`result.method`, `search.leaders`, `search.methods`) |
| Apply a model to a table | `Forge:applyModel`, after `getModel` (`applicableTo`) or `listModels` with `table` says the model fits; map a feature whose column has a close name in `columnNamesMap` |
| How good is the model on this data | `Forge:evaluateModel` |
| Rename a model, change its description or tags | `Forge:updateModel` |
| Share a model | `Forge:shareModel` (opens the Share dialog; then fill and confirm the dialog) |
| Delete a model | `Forge:deleteModel` (confirm with the user first) |

`model` in every function is a model id, or a name that only one model you can see has.

## Signatures and results

`?` marks an optional input, `= x` its default. A list is returned as a `DG.DataFrame`, one model as an object.

### listMethods

```
Forge:listMethods(table?: dataframe, target?: string, task?: string) -> dataframe
```

- `table`: a table to check the methods against, with the view's default features
- `target`: name of the column to predict in the table; by default the table's last column
- `task`: `classification` or `regression`, as `trainModel`'s `options.task`; by default the target's

Returns the table **Methods**, one row per method `trainModel` accepts: **Method**, **Package**, **Method type**
(`function`, or `script` for a script or a package container's function), **Runs on** (`browser`, or `server` when the
training data leaves the browser: a script in another language than JavaScript, a package container's function, or a
method that says so), **Semantic types** (the column types the method takes as features as they are, such as
`Molecule`: such a method learns from a molecule column directly; empty for most methods), **Keeps training rows** (the model
file holds training rows, as SVM's does), **Retrains live**, **Roles**, **Hyperparameters** (the setting names),
**Settings** (a json text with one entry per setting: `name`, `type` and, when the method declares them, `default`,
`min`, `max`, `choices` and `description`; these are the names and values `trainModel`'s `hyperparameters` accepts)
and, with a `table`, **Applicable** (the method can learn from the table's default features to predict `target`) and
**Suggested** (the method `trainModel` trains with when given no `method`). Both are decided as `trainModel` decides
them with its default `features` and `options`, after the checks the Predictive model view shows.

Errors: `The table has no column 'Specie'.`, `The table has no columns.`, with a `table`
`No machine learning method is installed. Install the EDA package.` and any problem `trainModel` refuses the table
and `target` for, such as `Training needs at least 10 rows; the table has 3.`

### listModels

```
Forge:listModels(name?: string, target?: string, task?: string, method?: string, tags?: string, table?: dataframe,
  limit?: int = 100) -> dataframe
```

- `name`: a part of the model name, ignoring case
- `target`: the name of the column the model predicts, ignoring case
- `task`: `regression` or `classification`
- `method`: the method as Forge names it, for example `XGBoost`
- `tags`: comma-separated tags; a model is listed when it has every one of them, ignoring case
- `table`: only the models whose features all have a column of the same or a close name in the table; checked in the
  browser, nothing is uploaded
- `limit`: at most this many models

Returns the table **Forge models**, one row per model you can see, newest first: **Id**, **Name**, **Description**,
**Method**, **Task**, **Target**, **Features** (the feature names), **Training rows**, **Data storage** (`none`,
`reference` or `copy`), **Tags**, **Author** (a login), **Created**, **Quality** (the model's state word, empty without
one), then `<Metric> (validation)` for every metric a
listed model has (a regression model's cells are empty in a classifier's metrics).

Errors: `The task must be regression or classification.`, `The limit must be a whole number of at least 1.`

### getModel

```
Forge:getModel(model: string) -> object
```

Returns one object with what the model's **Details**, **Performance** and **Activity** panes show:

| Key | Value |
|---|---|
| `id`, `version`, `name`, `description` | the model's record |
| `tags` | a list |
| `method`, `package` | the method and its package |
| `task`, `target` | `regression` or `classification`, the predicted column |
| `targetType`, `classes` | the target's type, a classifier's classes |
| `features` | the feature names in training order |
| `featureTypes` | `{name: type}` |
| `hyperparameters` | the method's settings |
| `preparation` | the recorded preparation |
| `metrics` | `train`, `validation`, `test` (after a search that held rows out), `dummy` (the same metrics of a model that ignores the features, per split), `rows` and `classRows` (the rows measured per split and, for a classifier, per class), `majorityClass`, `proxy` (`{feature, skill}`: a feature that alone predicts the target), `r2Se` (a regressor's standard error of R2 per split, `{validation, test?}`; models saved before schema 0.1.27 lack it), `baseline` (only models saved with schema 0.1.25), for two classes `positiveClass` and, for a classifier, `classes` (per class: `label`, `rows`, `train` and `validation` values of `precision`, `sensitivity`, `f1`, `auc`, `averagePrecision`); a model saved before the quality facts existed lacks `dummy`, `rows`, `classRows`, `majorityClass` and `proxy`; null when none were saved |
| `search` | the search that chose the settings, as `trainModel` returns it; null without one |
| `quality` | the model's state (see "Quality" below): `state` (`reliable`, `decent`, `overtrained`, `unreliable`, `weak`, `ineffective`, `suspicious`, `uncertain`), `label` (the word shown), `text` (the short text), `sentence` (the Insights & Tips items as one text, without the state word; the advice follows the model's validation scheme, how its settings were chosen (by hand, Tune or Find), Predict probability and Best threshold by), `insights` (`{text, detail?}` per item: what it says and the numbers behind it, one line per `\n`; the ranking tip included), `metric` (`balancedAccuracy` or `r2`), `split` (`validation` or `test`: the split it was judged on), `evaluated` (the value on that split), `validation`, `test`, `train`, `dummy` (the naive guess on the evaluated split), `skill`, `gap` (numbers or null; `gap` is null when the evaluated skill is not below the training skill), `isGapShown` (the gap is larger than the uncertainty), `allowance` (the skill taken off after a search, or null), `halfWidth` (number or null), `isEstimated` (counts recovered from an older model); null without Balanced accuracy or R2 |
| `findings` | `{text, detail}`: for an orange or red state, its one piece of evidence (`text` the state's short text, `detail` its numbers, for example `Validation 0.252, Train 0.260, Naive guess 0.250`); empty for a green state |
| `seed`, `splitting` | how the data was split: the split seed and `{scheme: kfold \| holdout, folds?, trainFraction?, isStratified?, isShuffled?}` |
| `storage` | `mode`, with a reference its `source`, with a copy its `tableId` |
| `dataset` | `name`, `rows` and `summary` (the data summary kept instead of the data) |
| `hasModelFile`, `keepsTrainingRows` | booleans |
| `author` | a login |
| `created`, `updated` | ISO dates |
| `lastRun` | `when` and `status` of the newest application, null before the first one |
| `applications` | the number of applications |
| `applicableTo` | the names of the open tables the model fits (a column of a close name counts) |

The metric keys inside `train`, `validation` and `evaluation`: `mse`, `rmse`, `mae`, `r2` (regression), `accuracy`,
`f1` (classification), `sensitivity`, `specificity`, `precision`, `npv` (two classes), `auc` (classifiers whose
method returns probabilities; with more than two classes, the average over the classes of the one-vs-rest AUCs),
`balancedAccuracy` (the average over the classes of the share of each class predicted correctly), `mcc` (Matthews
correlation, -1 to 1), `averagePrecision` (the area under the precision-recall curve; as `auc`, only with
probabilities), `logLoss` (the average of -ln(probability of the actual class): 0 is perfect, lower is better) and
`brier` (the mean squared difference between the class probabilities and the actual class: 0 is perfect, lower is
better), both computed by Forge, only with probabilities. `auc` (when the report exists), `averagePrecision` and
`classes` come from Crux through the EDA package's `classificationReport`. A model saved with the former regression
mode of Predict probability (before schema 0.1.20) has `auc` and `averagePrecision` of its scores and no `logLoss`
or `brier`.

**Quality.** Every model gets one state, judged by Balanced accuracy (classifier) or R2 (regressor) on rows it did not
see against a naive guess that ignores the features (1/K for Balanced accuracy, the mean-predicting model for R2), as
the skill `(value - naive) / (1 - naive)`. After a search the test rows are judged when they are enough (the 95% margin
of their skill at most 0.2), else the validation rows less one standard error for the search (`allowance`: the best of
many trials is optimistic). In this order: `uncertain` (not checked on new rows, a target that does not vary, the
evaluated rows not known, or too few rows: the margin above 0.2), `suspicious` (one feature alone predicts the target
with skill 0.99 or more, or the skill without the allowance is 0.999 or more), `ineffective` (skill under 0.1 or under
its margin); then the level decides: below the low threshold 0.4 (R2 0.3) `weak`, or `unreliable` when the training
skill is the low threshold (0.4; R2 0.3) or more and the model keeps 60% or less of it by more than the margin; from
low (0.4; R2 0.3) to 0.6 `decent`, or `overtrained` when it
keeps 80% or less by more than the margin; from 0.6 `reliable`. Texts: `reliable` `Performs well on new data, about as well
as on its training data.` or, losing 10% or more of the training skill, `Performs well on new data; it fits its
training data more closely.`; `decent` `Works on new data, with room to improve.`; `overtrained` `Works on new data, but
noticeably worse than on its training data.`; `unreliable` `Performs much worse on new data than on its training
data.`; `weak` `Makes many errors even on its training data: it misses the patterns.` (regression `Explains little of
the variation even on its training data.`) or, by the level, `Makes many errors on new data.` (`Explains little of the
variation on new data.`); `ineffective` `No better than always answering '<class>'.`, without a majority class `No
better than a naive guess.` (`... always predicting the average.`); `suspicious` `One feature alone almost gives the target away: check the data for leaks.` or `Almost no
errors: check the data for leaks or duplicates.`; `uncertain` `Too few rows to judge its quality reliably.`, `Not
checked on rows it did not see.`, `The target does not vary: there is nothing to judge.` or `Not known how many rows
it was checked on.` Green: reliable, decent; orange: overtrained, suspicious, uncertain; red: unreliable, weak,
ineffective. Older models are judged on read, their counts recovered from the split (`isEstimated`). A `sentence` of
a reliable classifier: `Gets on average 92% of each class right on new data. Does about as well on new data as on its
training data.`; of an ineffective one trained by hand: `Gets on average only 25% of each class right on new data: no
more than always answering 'Caucasian' (25%). Could not use these features to predict RACE. Add features that tell
more about RACE, or click Find to try other methods.`; of a regressor measured on too few rows with k-fold: `Measured
on new data of only 40 rows: too few to rate its quality. R2 0.610 may be off by up to 0.239. Add rows to the table.`

Errors (every function with `model`): `No Forge model 'X' is available to you.`,
`Several models are named 'X'. Use the model id.`

### trainModel

```
Forge:trainModel(table: dataframe, target: string, features?: list<string>, method?: string, hyperparameters?: map,
  options?: map, name?: string, description?: string, tags?: string, storage?: string = 'none',
  showProgress?: bool = true) -> object
```

Trains as the Predictive model view does, with its defaults (5-fold cross-validation, the split seed 42):

- `table`, `target` (a column name): a text or boolean target makes a classifier, a decimal one a regression model,
  an integer one either (`options.task`); a text or boolean target whose values are almost all different (an ID) and a
  text target with more than 100 classes are refused; an integer target named like a measurement is a regression
- `features`: column names; by default every numerical column except the target, bigint columns and integer columns
  without empty cells whose values are all different (row numbers, ids)
- `method`: `CatBoost`, `Decision Tree`, `Extra Trees`, `Hist Gradient Boosting`, `k-Nearest Neighbors`, `LDA`,
  `Linear Regression`, `Naive Bayes`, `Neural Network`, `PLS Regression`, `Random Forest`, `RealMLP`, `Softmax`,
  `SVM`, `TabM`, `XGBoost` (the installed methods, `listMethods`), or `auto`: Find best model, every method that can
  learn from the data and runs in the browser tried with its defaults (cheapest first), then by `search.strategy`:
  `equal` (the default) gives every method an equal share of the limit, one method after another (the time a method
  leaves unused goes to the ones after it); `halving` runs successive halving (each round the better half by their
  best value so far gets twice as many new trials, never fewer than three kept), the last three or fewer tuned; the
  method with the best score at three decimals (the lowest for `rmse`, `mae`, `logLoss`, `brier`; a tie by the method
  name, capitals first) is trained (`search` defaults to `{budgetSeconds: 60}`,
  `missingValues` to `skip`); by default the method the view suggests for the data
- `hyperparameters`: the method's settings by name, for example `{iterations: 50}`; settings not named keep their
  defaults; not with `auto` (every method starts from its defaults)
- `options`: the preparation and the validation, each key optional:

  | Key | Default | Meaning |
  |---|---|---|
  | `task` | by the target | `classification` or `regression`, for an integer target with 2 to 20 values that are not almost all different and whose name is not a measurement (the classes are its values; by default `classification` for two values, otherwise `regression`); any other target has the one task of its type. From 3 values a name is a measurement when a whole word of it is a measure (`age`, `weight`, `price`, `calories`, `temp`), a unit (`mg`, `kg`, `%`), a code in capitals (`HR`, `MAP`, `ALT`) or a measure glued to a unit (`HEIGHTCM`); a word such as `group`, `class`, `level`, `code` or `id` in the name cancels it. To classify such a column, change its type to string |
  | `missingValues` | `skip`; `keep` for a method that handles missing values (XGBoost, Random Forest, Extra Trees, Hist Gradient Boosting, CatBoost, Decision Tree, TabM) | `skip` leaves out the rows with empty cells; `impute` fills the features' empty cells; `keep` gives the rows with empty cells to the method as they are, only for a method that handles missing values and not with method `auto` (rows without a target are always left out) |
  | `neighbors`, `distance` | the EDA imputer's (`4`, `Euclidean`) | the settings of `impute` |
  | `oneHot` | on when every text or yes/no feature has at most 20 categories (while `skipUniqueCategories` is on, features whose values are all different do not count) | One-hot encoding of text and yes/no features |
  | `skipUniqueCategories` | `true` | leaves out text features whose values are all different |
  | `predictProbability` | `false` | for a classification: the saved model adds the class probabilities when applied, and the labels come from them (for two classes, at `threshold`; for more, the most probable class). It stays on with `search` (the trials score those labels) (SVM always trains with its `probability` setting on, which `hyperparameters` cannot set) |
  | `threshold` | optimized | two classes with `predictProbability`: the probability of the positive class (the first class, or the larger value of an integer target such as 1 of 0/1) from which a row is predicted as it. Without it, the value that maximizes `thresholdMetric` on the validation rows (after a search, on the winner's), stored with the model as `thresholdMetric`; `0.5` when there is none (the validation rows hold one class). A given `threshold` is used as it is and no metric is stored. `cutoff` is accepted as its old name; `threshold` wins when both are given |
  | `thresholdMetric` | `f1` | the metric the threshold is optimized for: `f1`, `balancedAccuracy`, `mcc` or `accuracy`; ignored when `threshold` (or `cutoff`) is given |
  | `scheme` | `kfold` | how Validation is measured: `kfold` (cross-validation) or `holdout` (one held out part, then the final model on all rows) |
  | `folds` | `5` | `kfold`: the number of cross-validation parts, at least 2 |
  | `testFraction` | `0.2` | `holdout`: the share of the rows held out, from 0.05 to 0.5 |
  | `stratified` | `true` | each class keeps its share in every part or in the hold out; ignored for a regression |
  | `shuffle` | `true` | shuffles the rows by `seed` before the split; `false`: blocks of consecutive rows, or the last rows held out |
  | `seed` | `42` | the split seed, a whole number from 0 to 2147483647 (with `search`, also of the search's hold out and of the trials' settings) |
  | `search` | none (`{budgetSeconds: 60}` with `auto`) | `{metric, budgetSeconds, maxTrials, strategy, methods, topK}`, each key optional, but ONE limit: `budgetSeconds` or `maxTrials`, never both (neither: `budgetSeconds: 60`); `strategy` (`equal`, the default, or `halving`; with `equal` and `maxTrials`, at least one trial per method), `methods` (the method names to try; by default every browser method that can learn from the data, without the ones lacking class probabilities while `predictProbability` is on or under `auc`, `logLoss`, `brier`, at 60 seconds or less or with `maxTrials` only those that retrain live, not SVM for a classifier, and never SVM on a table of more than 1000 rows unless methods names it) and `topK` (how many methods successive halving keeps to tune, default `3`) only with `auto`, which finds the best model; with a method it tunes the method's settings first (a seeded random search of the space the method declares, validated as the options above say on a split every trial shares; with 500 rows or more a fifth, rounded and kept between 100 and 2000 rows, stratified for a classifier, is held out first), then trains the chosen ones. `metric`: `r2` (regression default), `rmse`, `mae`, `balancedAccuracy` (classifier default), `accuracy`, `f1`, `mcc`, `auc`, `logLoss`, `brier` (these two minimized; `auc`, `logLoss` and `brier` need class probabilities); `budgetSeconds`: a whole number, at least 1; `maxTrials`: starts no more than that many trials (of all methods; completed, pruned and failed ones alike) |

- `name`: saves the model under this name; without a name the model is trained and measured but not saved.
  `description` and `tags` (comma-separated) go with it
- `storage`: what the saved model keeps of its training data: `none`, `reference` (the table must come from a file,
  a query or a script) or `copy` (uploads the feature and target columns). Nothing is uploaded unless `copy` is asked
  for
- `showProgress`: the task-bar progress `Training <method> model` (with `search`, first `Tuning <method>`; with
  `auto`, first `Finding best model`);
  cancelling it fails the call with `Training was cancelled.` (a search cancelled after a completed trial trains the
  best so far)

Returns `modelId` (null when not saved), `runId`, `name`, `method`, `task`, `target`, `features`, `rowCount` (the
rows trained on; after a search with a hold out, without the held out rows), `skippedRows`, `seed`, `metrics`
(`train`, `validation`, `test` (after a search with a hold out: the final model on the held out rows), each with the
metric keys above (`logLoss` and `brier` for a method with class probabilities), `dummy`, `rows`, `classRows`,
`majorityClass`, `proxy`, `r2Se` (as `getModel` describes them), for two classes `positiveClass` and, for a classifier,
`classes`), `quality` (as `getModel` gives it) and, after a search, `search`: `mode` (`tune`, or `best` with `auto`; `method` is then
the chosen leader's), `metric`,
`budgetSeconds` or `maxTrials` (the limit; a continued search in the view sums its runs'), `strategy` (`best`:
`equal` or `halving`), `seed`, `trials`, `completed`, `pruned`, `failed`, `elapsedMs`, `stopped` (`budget`, `cancelled`,
`exhausted`, `trials`, `failed`: 10 trials failed and none completed), `holdOut` (`rows`, `fraction`; absent below
500 rows), `space` (Tune: `searched`: the dimensions searched, `pinned`: the settings kept at their values, none from
the API), `methods` (`best`: every method tried, in cost order, `{method, trials, outcome, note?, eliminatedRound?}`, `outcome`
`complete`, `failed` (`note` its first error), `abandoned` (only abandoned or pruned trials) or `unstarted`;
`eliminatedRound` the round of successive halving it dropped out after, from 0; `halving` only),
`leaders` (per method, the simplest trial within one standard error of its best: `method`,
`hyperparameters`, `score` (the metric by the chosen validation on the search rows), `se`, `foldScores`, `trials`,
`chosen`: the one trained, across methods the best `score` − `se`, `score` + `se` for a minimized metric, a tie by the
method name, capitals first). Nothing is added to
the table.

Errors, for example:

- `The table has no column 'Specie'.`, `The table has no columns 'a', 'b'.`
- `No method 'Boost' is installed. The methods are: <methods>.`
- `The method '<name>' did not answer in 30 s.` (the chosen method's check; every method's check may take up to 30 s,
  and one that does not answer is left out, also in `listMethods`)
- `XGBoost cannot learn from Molecule features. Uncheck: smiles.` (a molecule feature and a method whose
  **Semantic types** in `listMethods` lacks `Molecule`; leave `method` out to get one that takes it)
- `The method XGBoost has no setting 'speed'. Its settings are: <settings>.`,
  `The setting 'rate' of Softmax needs a number.`, `The setting 'iterations' of XGBoost must be at most 100.`
- `Unknown option 'cutof'. The options are: missingValues, neighbors, distance, oneHot, skipUniqueCategories, predictProbability, threshold, thresholdMetric, seed, scheme, folds, testFraction, stratified, shuffle, search, task.`
- `The option 'task' needs classification or regression.`,
  `The task 'regression' does not fit 'Species'. 'Species' holds text or yes/no values, so it can only be classified.`,
  `The task 'classification' does not fit 'price'. 'price' holds decimal numbers, so it can only be a regression.`,
  `The task 'classification' does not fit '<t>'. Every value of '<t>' is different, so it cannot be split into
  classes.` (an integer target: also `'<t>' has only one value; a classifier needs at least two.`, `'<t>' has <n>
  different values: too many to be classes (at most 20 for an integer target).`, `Almost every value of '<t>' is different, so it cannot
  be split into classes.`, `'<t>' is named like a measurement (<word>). To classify it, change its type to string.`)
- `The option 'thresholdMetric' needs one of: f1, balancedAccuracy, mcc, accuracy.`
- `The option 'scheme' needs kfold or holdout.`, `The option 'testFraction' needs a number from 0.05 to 0.5.`,
  `The option 'shuffle' needs true or false.`
- `The option 'search' needs an object with metric, budgetSeconds, maxTrials, strategy, methods, topK.`,
  `The search metric 'r3' is not one of: r2, rmse, mae, balancedAccuracy, accuracy, f1, mcc, auc, logLoss, brier.`,
  `The search metric 'r2' does not apply to a classification. Choose one of: balancedAccuracy, accuracy, f1, mcc, auc,
  logLoss, brier.`,
  `The option 'budgetSeconds' needs a whole number of at least 1.`,
  `The search options 'budgetSeconds' and 'maxTrials' cannot be combined: choose one limit.`,
  `The search option 'strategy' needs equal or halving.`,
  `At least one trial per method: 3.` (`strategy` `equal` with fewer `maxTrials` than methods)
- `Naive Bayes declares no search space, so it cannot be tuned.`,
  `No trial completed within the budget. Give the search more time.`,
  `No trial completed: <the first failed trial's error>` (e.g. `No trial completed: The metric AUC-ROC needs class
  probabilities; <Method> gives none.`, a method without class probabilities),
  `The search was cancelled before a trial completed.`
- with `auto`: `The search option 'methods' needs a list of method names.`,
  `The option 'topK' needs a whole number of at least 1.`,
  `The option 'missingValues' keep cannot be used with method auto. Use skip or impute.`,
  `The hyperparameters cannot be given with method auto: every method starts from its defaults.`,
  `Linear Regression cannot take part in the search: it cannot learn from this selection.` (`...: it runs on the
  server.` for a server method),
  `<Method> gives no class probabilities, so Predict probability cannot be used with it.`,
  `<Method> cannot take part in the search: it gives no class probabilities, which AUC-ROC needs.`,
  `No method can take part in the search. Check the features and the target.`;
  with a method: `The search options 'strategy', 'methods' and 'topK' need method auto.`
- `Predict probability needs a classification: a text or boolean target, or an integer target with task classification.`,
  `Chemprop gives no class probabilities, so Predict probability cannot be used with it.`,
  `Enter a number from 0 to 1.` (a two-class `threshold` outside 0..1),
  `The method SVM has no setting 'probability'. Its settings are: kernel, cost, gamma, degree, coef0, epsilon, maxIterations.`
  (always on)
- `The option 'missingValues' needs skip, impute, keep (keep: only for a method that handles missing values).`,
  `SVM needs rows without missing values. Choose Skip rows or Impute.`
- `Enter a name for the model.`,
  `The table has no known source, so the model cannot keep a reference to it. Use storage none or copy.`
- `Almost every value of 'USUBJID' is different, so a model cannot learn to predict it. Choose another target.`,
  `'<target>' has 150 different values: too many to be classes (at most 100). Choose another target.`
- any problem the view shows for the selection, such as `Choose at least one feature.`

### applyModel

```
Forge:applyModel(model: string, table: dataframe, columnNamesMap?: map, showProgress?: bool = true) -> dataframe
```

Adds the prediction column `<target> (predicted)` (`<target> (predicted 2)` and so on when the name is taken),
described `<target> predicted by <model name>` (the header tooltip), to `table` and returns the table; a model saved with Predict probability also adds, right after it, its probability
columns `P(<target> = <class>)` (`P(<target> = <class>) 2` and so on when taken; two classes: the positive class's
only; more: one per class), tagged as the prediction column and described `Probability that <target> is <class>,
predicted by <model name>` (the header tooltip); a model saved without it adds none. Features are matched to columns of the same name (ignoring case); `columnNamesMap`
maps the others (`{'Sepal.Length': 'sepal length'}`, model feature name -> table column name), including the
columns of a close name that `applicableTo` and `listModels` count as fitting. Missing values are handled as at
training: a model trained with Skip rows gives the rows with empty cells no prediction, one trained with Impute fills
them with its settings, one trained with the gaps kept predicts every row; a model that does not record it keeps the
gaps when its method handles missing values and skips those rows otherwise.
`showProgress`: the cancellable task-bar progress `Predicting <target>`. The application
is recorded with the model.

Errors, for example:

- `The table has no column 'Sepal.Width' the model needs. Map it in columnNamesMap.`,
  `The table has no columns 'a', 'b' the model needs. Map them in columnNamesMap.`
- `The method 'X' is not installed. Install the <package> package.`
- `Application was cancelled.`

### evaluateModel

```
Forge:evaluateModel(model: string, table?: dataframe, target?: string, columnNamesMap?: map,
  showProgress?: bool = true) -> object
```

Measures a saved model as **Run Evaluation** does:

- `table`: the table to evaluate on; by default the file or query the model keeps a reference to, or its uploaded
  copy, which does not join the workspace
- `target`: the column with the actual values, by default the column named as the model's target
- `columnNamesMap`: the features in columns named differently, as for `applyModel`
- `showProgress`: the task-bar progress `Evaluating <model>`; cancelling it fails the call with
  `Evaluation was cancelled.`

Returns `id`, `name`, `table` (the evaluated table's name), `target`, `rowCount` (the rows predicted), `skippedRows`
(the rows with a missing feature value, handled as `applyModel` does; 0 for a model trained with the gaps kept),
`positiveClass` (for two
classes), `metrics` (`train` and `validation` as saved, `evaluation` on this data), `classes` (a classifier: the
evaluation's per-class values, each `label`, `rows`, `values`), `insights` (each a `text`; an item that names no concept has
the numbers behind it in `detail` or `items`) and `quality` (the saved model's state, as `getModel` gives it). The insights start with the
saved model's quality items (`quality.insights`), for example `Gets on average only 25% of each class right on new
data: no more than always answering 'Caucasian' (25%).` (detail `Balanced accuracy 0.252 on the validation rows.`,
`Always answering 'Caucasian' gets 0.250, a perfect model 1.000.`, `Accuracy 0.900; always answering 'Caucasian' gets
0.900.`), `Could not use these features to predict RACE.` and `Add features that tell more about RACE, or click Find
to try other methods.`, or `Gets on average 92% of each class right on new
data.` and `Does slightly worse on new data than on its training data.` (for Ineffective or Weak with a good AUC-ROC,
a tip to set Best threshold by to Balanced accuracy follows); then the neutral line `Gets on average 95% of each class
right on the evaluated data.` (`Explains 80% of the variation of <target> on the evaluated data.` for a regressor;
its detail adds the value at training), then the tips about the predictions, such as `Recognizes 90% of 'no' but only
30% of 'yes' on the evaluated data.` or `Predicts far too high for some rows of the evaluated data: up to 5.200 above
the actual <target>.`. The texts name the model's target, even when `target` names another column. Nothing is added to the table and the evaluation is not recorded as an application.

Errors, besides the ones of `applyModel`'s mapping:

- `The model keeps no training data. Pass a table with the actual values.`
- `The table has no column 'Specie' with the actual values. Pass the column's name in target.`

### updateModel

```
Forge:updateModel(model: string, name?: string, description?: string, tags?: string) -> object
```

Changes what **Edit model...** changes: `name` (not blank), `description` and `tags` (comma-separated; they replace
the current tags, and an empty text removes them). A field not given stays as it is; the last change wins. Returns
`id`, `name`, `description`, `tags` (a list) and `version` after the change; an open catalog and a context panel
showing the model show the change by themselves.

Errors: `Enter a name for the model.`, `Give a name, a description or tags to change.`

### shareModel

```
Forge:shareModel(model: string)
```

Opens the platform's Share dialog for the model, the one **Share...** in its **Sharing** pane opens, and returns at
once, without waiting for the dialog. The share itself is made in the dialog. A missing model fails the call with no
dialog.

### deleteModel

```
Forge:deleteModel(model: string) -> string
```

Deletes the model as the catalog's **Delete model** does, with its model file, its uploaded copy and its applications, and
returns its id; its training runs stay, without the model.

## Recipes

Train and save, then read the model back as the check (the assertion runs in its own scope, so it finds the model by
name):

```js
const result = await grok.functions.call('Forge:trainModel', {table: t, target: 'Species', name: 'Iris species'});
return {modelId: result.modelId, method: result.method, validation: result.metrics.validation};
```

```js
// verify
const model = await grok.functions.call('Forge:getModel', {model: 'Iris species'});
return {id: model.id, method: model.method, validation: model.metrics?.validation};
```

Tune a method's settings on the table and read what the search chose:

```js
const result = await grok.functions.call('Forge:trainModel', {table: t, target: 'Species', method: 'XGBoost',
  options: {search: {metric: 'accuracy', budgetSeconds: 30}}});
const chosen = result.search.leaders.find((l) => l.chosen);
return {trials: result.search.trials, score: chosen.score, settings: chosen.hyperparameters,
  validation: result.metrics.validation.accuracy, test: result.metrics.test?.accuracy};
```

Find the best model for the table and read what each method reached:

```js
const result = await grok.functions.call('Forge:trainModel', {table: t, target: 'Species', method: 'auto',
  options: {search: {metric: 'accuracy', budgetSeconds: 60}}});
return {method: result.method, leaders: result.search.leaders.map((l) => ({method: l.method, score: l.score,
  chosen: l.chosen})), methods: result.search.methods, validation: result.metrics.validation.accuracy};
```

The models that fit the current table, as a grid in the chat:

```js
return DG.Viewer.grid(await grok.functions.call('Forge:listModels', {table: t})).root;
```

Describe a model:

```js
const m = await grok.functions.call('Forge:getModel', {model: 'Iris species'});
return ui.tableFromMap({Name: m.name, Method: m.method, Task: m.task, Target: m.target,
  Features: m.features.join(', '), 'Training rows': m.dataset.rows, Author: m.author, Created: m.created,
  Applications: m.applications, 'Applicable to': m.applicableTo.join(', '),
  Quality: m.quality?.label ?? '', Why: m.quality?.sentence ?? ''});
```

Evaluate and report the evaluation next to the validation, with the insights as the explanation:

```js
const r = await grok.functions.call('Forge:evaluateModel', {model: 'Iris species', table: t});
const values = {};
for (const [metric, value] of Object.entries(r.metrics.evaluation))
  values[metric] = `${value.toFixed(3)} (validation ${r.metrics.validation[metric]?.toFixed(3) ?? '-'})`;
return ui.divV([ui.tableFromMap(values), ...r.insights.map((i) => ui.divText(i.text))]);
```

Apply to the current table and name the new column:

```js
const before = t.columns.names();
await grok.functions.call('Forge:applyModel', {model: 'Iris species', table: t});
return {column: t.columns.names().find((name) => !before.includes(name))};
```

```js
// verify
return t.columns.names().filter((name) => name.startsWith('Species (predicted'));
```

## Rules

- Never upload data unless the user asks for it: `trainModel` keeps no training data by default; `storage: 'copy'`
  uploads the feature and target columns.
- Say what the model is fit for from `getModel.quality` (its `label`, `sentence` and `insights`, whose `detail` holds
  each item's numbers; `findings` the evidence) and `evaluateModel.insights`, in plain words.
- Prefer the view's defaults (features, method): pass `features` and `method` only when the user names them.
- Apply a model only after `getModel` (`applicableTo`) or `listModels` with `table` says the table fits. Both accept
  a column of a close name, while `applyModel` and `evaluateModel` take only the same name (ignoring case): when they
  fail with `The table has no column '…' the model needs. Map it in columnNamesMap.`, pass `columnNamesMap` mapping
  the feature to its close column.
- Models are visible per user: a model another user did not share is not found
  (`No Forge model 'X' is available to you.`).
- After `shareModel`, complete the dialog it opened with the dialog functions (`list_view_widgets`, then
  `getShareInfo` / `addShareGrantee` / `setShareAccess`, or `getDialogInfo` / `setInput` / `clickButton`).
- Confirm with the user before `deleteModel`.
- In the UI, Forge is **ML | Models | Train Model...** and **Apply Model...**, the view **Models**,
  the model catalog (**Browse > Platform > Predictive models**, address `/models`), and the table's **Models** pane.
