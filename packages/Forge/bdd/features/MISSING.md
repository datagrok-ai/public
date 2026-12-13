# Forge features — what is missing

## Still open

- **A disabled button shows no reason on hover** (since 2026-10-02/03; confirmed again 2026-12-01): `ui.setDisabled`
  puts the reason on an overlay in `.d4-tooltip-overlays` (`js-api/ui.ts` `setDisabled`), at the button's rectangle
  but under the page (`elementFromPoint` there is the button's own editor, no z-index on the overlay or its
  container). The disabled OK of Save model and Edit model and the Train view's disabled Train say nothing. Claims to
  add once fixed: `train-iris` 2.2 (Save model, the name cleared: "Enter a name for the model."), `train-iris` 5.4
  (Train after a training: "The model is trained on this selection. Change an input to train again.", and after an
  invalid Epochs: "Epochs: Value must be less than 2000"), `catalog` 4.7 (Edit model's OK).
- **A sort picked in the cards is lost at the next reload after a visit to the table mode** (2026-12-01): the
  table mode sorts the catalog grid (`gallery.ts` `render`, `grid.sort`); back in the cards, a new sort changes only
  the gallery, and the next reload (Refresh, a delete, an edit; `forge-app.ts` `refresh` replaces the grid's frame)
  re-sorts the grid by its old columns, whose `onRowsSorted` (`gallery.ts` `followGridSort`) makes that old sort the
  gallery's and stores it. Claim to add once fixed: in `catalog` 4.2, pick Created, newest first in the cards (not in
  the table mode) and keep the order after the Refresh of 4.3.

## Won't do

- **The Methods grid of the old Forge app** (stage U1 removed it): the methods are `Forge:listMethods`, the package's
  API tests.
- **What a save, an application, a delete or an evaluation leaves on the server beyond the row itself** (the model
  row's fields, fingerprint, model file folder, training copy, the linked run, the applications and their fields, the
  predictions against the stored metrics, Forge:applyModel and its refusal, the cancelled run, the grants of a saved
  model): the package's storage, apply, training and catalog tests (`src/tests`). A feature keeps a server count or
  read-back only as the proof of its gesture.
- **The ROC curve's AUC against its points, the label metrics a threshold re-cuts**: the package's metrics and training
  tests.
- **Slow methods on thousands of rows** (SVM on winequality and on a 50000-row demog): the slow-method scenario 5.4
  runs RealMLP on iris, which never retrains by itself and trains in seconds.
- **The empty catalog's "Train a model..."**: it shows only while the account sees no model at all, and a feature
  cannot delete the stand's other models.
