# Forge — what the features no longer claim

## Won't do

Claims whose UI is gone since the Models view replaced the Forge app (stages U1/U2) and the Predict probability
rework; each line names the feature it left and what replaces it, if anything.

- `app/app-and-menus.feature` 1.1: Forge from Browse > Apps. Forge is no app (no `app` tag, no `/apps/Forge`); the
  Models view opens from Browse > Platform > Predictive models and Forge:forgeModels (claimed).
- `app/app-and-menus.feature` 1.3, 1.4: the Methods grid (its columns, the EDA methods' package, type, roles and
  hyperparameters, its header and cell tooltips). The Models view has no Methods grid; the methods a selection can use
  are the Train view's Method choices (train-iris.feature 5.1).
- `app/app-and-menus.feature` 1.4: the catalog toolbar's Apply model, Delete model and Compare in a new view icons
  (disabled with no model chosen). They moved to the catalog's row menu (Apply..., Delete model, Compare).
- `train/train-winequality.feature` 5.2, 5.3: SVM on winequality's 6497 rows (a training, then a Penalty change that
  supersedes one). SVM always fits class probabilities and tests keep it to 1000 rows or fewer (Forge CLAUDE.md); the
  regression methods are claimed with Linear Regression, PLS Regression and XGBoost, the supersede with XGBoost's
  Iterations.
- `train/train-demog.feature` 5.4 on SVM over a 50000-row demo table (SVM always fits class probabilities and tests keep
  it to 1000 rows or fewer). The flow moved to `train/train-iris-gaps.feature` 5.4 on RealMLP, which never retrains on a
  change: the "takes a while" hint, Train and its tooltip, nothing trained until Train, a cancel recorded with its
  balloon, a full training, Train disabled after it. Not claimed there: an invalid setting's reason on the disabled
  Train (SVM's Penalty bound), and the trained reason on it (Still open, below).
- `train/train-demog.feature` 5.10: Predict probability's regression mode (the regressors listed, a retrain on the
  toggle, Positive class cutoff in Preparation) is gone: it is the Output group's class probabilities now, re-cut
  without a training (claimed), with Classification threshold and Best threshold by.
- `catalog/catalog.feature` 4.2: the catalog tooltip's "· classification · 150 rows", the features line and "Data
  storage: None · Tags: demo". The tooltip is the name, the Predicts line and the Created line (claimed); the task,
  rows, storage and tags are the Details pane's (4.1).
- `catalog/catalog.feature` 4.5, 2.6, 4.8: the Compare in a new view and Delete model icons (disabled with nothing
  chosen, their tooltips). Compare and Delete model are row menu commands now (claimed through the menu).
- `catalog/catalog.feature` 2.6: a second catalog that reloads after a delete in the first. The Models view is one
  view: Forge:forgeModels and the Browse node focus it; the reload is claimed in the one catalog.
- `integration/table-pane.feature` 6.1: the model tooltip's detail rows (Trained on, Last run, Tags, Inputs, Outputs,
  Method, Applicable to). The tooltip is now the name, a "Predicts <target> with <method> from <features>" line and
  "Created <date> by <login>" (`ForgeModelHandler.renderTooltip`); the rows live in the Details pane (catalog.feature).

## Still open

- `train/train-iris-gaps.feature` 5.4: the disabled Train's reason on hover, "The model is trained on this selection.
  Change an input to train again." (`ButtonGate` → `ui.setDisabled(button, true, reason)`). The pointer slid onto the
  disabled Train finds the tooltip in the DOM and never shown (2026-12-14, packages-lb-forge-gaps-demog; the old
  train-demog 5.4 failed at the same claim on 12-13), as Save's disabled OK does (train-iris's @known-failure): the
  platform's disabled-button overlay. Once fixed, add after "Train button in train form should be disabled": `When user
  slides the pointer onto Train button in train form` / `Then tooltip should contain text "The model is trained on this
  selection. Change an input to train again."`.
