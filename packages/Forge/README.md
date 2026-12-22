# Forge

[![Docs: Predictive Modeling](https://img.shields.io/badge/docs-Predictive%20Modeling-blue.svg)](https://datagrok.ai/help/learn/)

Forge is a [package](https://datagrok.ai/help/develop/#packages) for the [Datagrok](https://datagrok.ai) platform. It
brings predictive modeling to the platform: train a model on a table, apply it to new data, and manage your models in
one catalog. On a server with Forge, **ML | Models**, **Browse > Platform > Predictive models** and a table's **Models**
pane open Forge; without it the platform offers no predictive modeling tool. Forge needs Datagrok
**<minimum platform version: TBD>** or later.

* Training (**ML | Models | Train Model...**)
  * Regression for a numerical target, classification for a text or yes/no target; an integer target with few values
    (2 to 20, such as a 0/1 code) can be either: **Task** chooses, classification by default for two values. An
    integer target named like a measurement (age, weight, price, a unit such as mg) is a regression; to classify it,
    change its type to string
  * Every installed method: EDA's Linear Regression, Softmax, PLS Regression, XGBoost, SVM, Random Forest, Extra Trees,
    Hist Gradient Boosting, CatBoost, Decision Tree, k-Nearest Neighbors, Naive Bayes, LDA, Neural Network, RealMLP and
    TabM; Chem's Chemprop for molecules, where it is installed; scripts that follow the same contract
  * Fast methods retrain as you change the inputs (a target with more than 50 classes waits for Train); the results
    show performance, plots and insights
  * **Auto (find best)** finds the best model: it tries the suitable methods (the quick ones unless you check others) and trains
    the best model of each method it found, then shows the best of them; the ⚙ next to Method shows the search options
    (the metric, the time or trial limit and the methods to try). The found models go into **Compared models** (click
    one to show it; its Model tooltip says `Found by the best model search`), in place of the previous search's on the
    same data; "+"
    keeps one there for good. With two found models or more, the context panel's **Best model search** compares them: ROC
    curves (two classes), REC curves (regression) or per-class values (more classes), and the **Leaderboard**; a
    hover over a model in either of them highlights it in both (a hover over a Leaderboard row shows only that
    model's curve). A change of the target, the features, the preparation or the validation hides the found models
    until that data is back, when they show again and, under Auto (find best), the best of them is shown (the ones kept
    with "+" stay)
  * **Auto-tune** of one method searches better settings on your data
  * Preparation: one-hot encoding, skipping unique categories, skipping or imputing missing values
  * Validation: k-fold cross-validation or a hold-out split
  * Class probabilities and a threshold for classifiers that give them
  * The context panel shows the shown model's **Method settings**, a classifier's **Wrong predictions** and the
    view's **Training runs** (click one to bring its settings back)
  * **Compared models**: "+" in the ribbon adds the current model to a table of compared models, ranked by a metric of your choice; check two models or more to compare them on the main view: chart, metrics and insights (Ctrl and Shift clicks check too, the header's box checks all or none; click a metric's header to rank by it, a model to show it alone), each model has a name (the method's, numbered when taken) that Rename... or a double click on the current model's name changes, and Remove... asks first; a heading above the results shows the current model's name and quality (after a link back to the comparison while models are checked), or, while comparing, whether a good model is among them; a model shows again at once when the session kept it, else it trains again
  * Quality: one word per model (Reliable, Decent, Overtrained, Unreliable, Weak, Ineffective, Suspicious or Uncertain),
    judged against a naive guess on rows the model did not see; its tooltip says what to do next
  * Hovering a machine learning term (a metric, a chart, a setting) shows its name, what it means and how to read it,
    then the model's own values
* Saving: a model keeps only a summary of its training data, a link to its source or an uploaded copy. Training data
  never leaves the browser unless you choose the copy or train with a method that runs on the server
* Applying (**ML | Models | Apply Model...**, a model's **Apply...**, the table's **Models** pane): the model's
  features are matched to columns of the same or a close name and kind, and any of them can be chosen by hand; rows
  with missing values are skipped or imputed; the prediction is added as a column
* **Models** view: search, sort, cards, details, performance, activity (training runs and applications) and comparison
  of models; edit, share and delete them
* Sharing: like any other entity, or through a Space by dragging the model onto it
* Scripts and Datagrok AI: `Forge:listMethods`, `listModels`, `getModel`, `trainModel`, `evaluateModel`, `applyModel`,
  `updateModel`, `shareModel` and `deleteModel`; `grok.ml.applyModel` applies a Forge model

Models, training runs and applications are stored in the `forge` schema of the platform's domain databases. A method is
a set of functions in any package that share `meta.mlname` and declare their role in `meta.mlrole` (`train`, `apply`,
`isApplicable`, optionally `isInteractive` and `visualize`); see [ARCHITECTURE.md](ARCHITECTURE.md), "Engine contract".
