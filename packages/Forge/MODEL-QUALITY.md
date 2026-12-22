# Model quality

Every trained or saved model gets one of eight states, so a user who is not an ML expert sees at a glance whether a
model can be trusted. The same state shows everywhere: the heading above the Train view's results (one word in the state's colour), the comparison heading's verdict (the best state of the compared models), the Compared models grid's Quality column, the short
items in **Insights & Tips** (their numbers in their tooltips), the marked value in the **Performance** grid, the **Find best model** balloon, `quality` of
`Forge:trainModel`, `Forge:getModel` and `Forge:evaluateModel`, and the **Quality** column of `Forge:listModels` and
the model comparison. Code: `src/metrics/quality.ts`.

| State | Colour | Text |
|---|---|---|
| Reliable | green | Performs well on new data, about as well as on its training data. / Performs well on new data; it fits its training data more closely. (a gap of 0.1 or more) |
| Decent | green | Works on new data, with room to improve. |
| Overtrained | orange | Works on new data, but noticeably worse than on its training data. |
| Unreliable | red | Performs much worse on new data than on its training data. |
| Weak | red | By the training fit: Makes many errors even on its training data: it misses the patterns. / Explains little of the variation even on its training data. By the level: Makes many errors on new data. / Explains little of the variation on new data. |
| Ineffective | red | No better than always answering '<the most frequent class>'. / No better than always predicting the average. / No better than a naive guess. (a classifier saved before the class was stored) |
| Suspicious | orange | One feature alone almost gives the target away: check the data for leaks. / Almost no errors: check the data for leaks or duplicates. |
| Uncertain | orange | Too few rows to judge its quality reliably. / Not checked on rows it did not see. / The target does not vary: there is nothing to judge. / Not known how many rows it was checked on. |

## How it is decided

The level on new data decides the band and the colour; the gap between the training rows and new rows only chooses
between the two states of a band, and only when it is larger than the measurement's own uncertainty.

- **The primary metric**: Balanced accuracy for a classifier (its chance level is 1/K whatever the class shares, so an
  imbalanced target does not inflate it, and every classifier has it), R2 for a regressor. **Rank by** does not
  change the state.
- **The naive value**: for Balanced accuracy 1/K on every split (any guess that ignores the features has it on
  average; a measured dummy on unstratified folds falls below it). For R2 (and the MAE shown beside the state) a model
  that ignores the features: scikit-learn's `mean` (or `prior`) dummy, fitted with the model's own protocol on each
  split (every training row for Train, each fold's fit rows for k-fold Validation, the fit rows of a hold out, the
  search rows for Test) and measured by the same metric functions. The Accuracy shown beside a classifier's state is
  set against the evaluated rows' share of the training's majority class (the largest class without one), the Accuracy of always answering it (the measured
  dummy's only without the class counts).
- **Skill** = `(m - d) / (1 - d)`, the share of the way from the naive value `d` to perfect: 0 is the naive model, 1
  perfect. For a classifier it is scikit-learn's adjusted balanced accuracy.
- **The evaluated rows**: after a search that held rows out, Test when its half-width is within the limit; otherwise
  Validation (k-fold out-of-fold predictions or a hold out), and after a search of two or more completed trials less
  one standard error (`half-width / 1.96`): the best of many trials is optimistic on the rows it was chosen by.
- **Gap** = `1 - skill_new / skill_train`: the share of the training skill lost on the evaluated rows; there is none
  when `skill_new` is not below `skill_train`, and it counts only when `skill_train - skill_new` exceeds the
  half-width.
- **Half-width** of the skill's 95% interval: for a classifier in its worst case for the row counts, `1.96 / (2 (K -
  1)) * sqrt(sum 1 / m_k)` over the evaluated rows `m_k` of each class (binomial recall, worst case 0.5); for a
  regressor `max(1.96 * se / (1 - d), 1.96 * 0.770 / sqrt(n))`, `se` the standard error of R2 from the evaluated rows'
  own residuals (the delta method) and the formula, the largest large-sample spread of R2 with normal residuals (Olkin
  and Finn), as the floor. Shown on the metric's scale as `half-width * (1 - d)`.
- **Target proxy**: at training, each feature alone is checked (Pearson r² against a numerical target, `|2 AUC - 1|`
  against two classes, the in-sample skill of each category's majority class or mean for a text or yes/no feature with
  fewer categories than a tenth of the rows; a numerical feature against three or more classes is not checked).

Every value is rounded to the 3 decimals it is shown with before it is compared. The percentages of the texts (`Gets
on average 92% of each class right`, `that is 89% of the train value`) are rounded down, so a text never crosses a
threshold its value is below (R2 0.297 reads 29%, not 30%); a share below 0.01 reads `under 1%`.

## The rules

The first rule that fires gives the state.

| # | State | Fires when |
|---|---|---|
| 1 | Uncertain | no evaluated values; the target does not vary (the naive R2 is 1; a target of one value gets R2 1 when the predictions equal it in single precision); the evaluated rows are not known; half-width > `HALF_WIDTH_LIMIT` (0.2) |
| 2 | Suspicious | one feature alone reaches `PROXY_SKILL` (0.99), checked first; or the skill without the search allowance >= `TOO_GOOD` (0.999) |
| 3 | Ineffective | skill < max(`MIN_GAIN` (0.1), half-width) |
| 4 | Weak | skill < `LOW` (0.4; R2 0.3) and training skill < `LOW` |
| 5 | Unreliable | skill < `LOW`, gap >= `GAP_HIGH` (0.4), `skill_train - skill` larger than the half-width |
| 6 | Weak | skill < `LOW`, the rest |
| 7 | Overtrained | skill < `HIGH` (0.6), gap >= `GAP_MID` (0.2), `skill_train - skill` larger than the half-width |
| 8 | Decent | skill < `HIGH`, the rest |
| 9 | Reliable | the rest; its second text from a gap of `FIT_GAP` (0.1), with `Keeps <k>% of its gain over a naive guess on new rows.` |

The results heading's tooltip is the state's mark and word in its colour and the state's text, nothing more. The grid's
Quality tooltip starts with the same two lines, then a table under the
primary metric's label: Validation, Test (after a search with a hold out), Train and the naive guess, the split the
state was judged on bold. Under it, one line each when it applies: `Less <a> for the search.` (in every state
but Uncertain), `Keeps <k>% of its gain over a naive guess on new rows.` (every gap of 0.1 or more in the states that compute
a gap, rules 4-9: Uncertain, Suspicious and Ineffective have none), `May be off by up to <margin>.` (too few rows),
`'<feature>' alone gives it away.` (a target proxy); last, in grey, `Row counts estimated from the saved model.` for
a saved model's recovered counts. Test values are reported as too few to judge only when their half-width is known and
above the limit.

The bands follow Landis and Koch (0.4 the fair / moderate border, 0.6 substantial). Under the binormal model they are
about AUC-ROC 0.77 and 0.88, stricter than Hosmer and Lemeshow's "acceptable" 0.7 and "excellent" 0.8; R2 0.3 and 0.6
correspond to a two-class skill of about 0.37 and 0.56. A half-width of 0.2 is one band of the scale (the interval,
twice it, spans two), so a judged model's true skill is at most one state away. The gap does not decide a colour: a
method that fits its training rows almost perfectly (trees, boosting, nearest neighbours) has a large gap by
construction, which says what to try next rather than whether to trust the model. A loss within 10% is the small
optimism of a development sample (Riley et al.).

## Saved models

Models saved before this method are judged on read; nothing is migrated. The naive values are 1/K (Balanced accuracy)
and the stored dummy (R2; for the training split a 0.1.25 record's `baseline`), else 0; the evaluated rows come from
the split (`row_count` for k-fold, the held-out count for a hold out, the search's held-out rows for Test), split over
the classes by their training shares or equally. Such a state is marked estimated (`isEstimated` in the API, also when
the split has no stored dummy; `Row counts estimated from the saved model.` in the grid's Quality tooltip, `Saved by an
older version of Forge: the row counts are estimated.` in the tooltip of the too-few-rows item). A regressor without a stored standard error of R2 gets
the formula alone, and a record whose rows cannot be recovered reads Uncertain. They have no proxy check.

## References

- scikit-learn, [DummyClassifier](https://scikit-learn.org/stable/modules/generated/sklearn.dummy.DummyClassifier.html),
  [balanced accuracy](https://scikit-learn.org/stable/modules/model_evaluation.html),
  [r2_score](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.r2_score.html) and
  [learning curves](https://scikit-learn.org/stable/modules/learning_curve.html)
- Landis, Koch (1977), The measurement of observer agreement for categorical data, Biometrics 33
  ([bands](https://imaging.mrc-cbu.cam.ac.uk/statswiki/FAQ/kappa/magnitude))
- Hosmer, Lemeshow, Sturdivant (2013), Applied Logistic Regression, 3rd ed.
  ([AUC bands](https://www.statology.org/what-is-a-good-auc-score/))
- Cawley, Talbot (2010), [On over-fitting in model selection](https://www.jmlr.org/papers/v11/cawley10a.html), JMLR 11
- Hastie, Tibshirani, Friedman (2009), The Elements of Statistical Learning, 2nd ed., 7.10 (the one-standard-error
  rule)
- Bates, Hastie, Tibshirani (2021), [Cross-validation: what does it estimate and how well does it do
  it?](https://arxiv.org/abs/2104.00673)
- Wyner, Olson, Bleich, Mease (2017), [Explaining the success of AdaBoost and random forests as interpolating
  classifiers](https://www.jmlr.org/papers/v18/15-240.html), JMLR 18
- Riley et al. (2020), [Calculating the sample size required for developing a clinical prediction
  model](https://dspace.library.uu.nl/handle/1874/386405), BMJ 368
- Kaufman, Rosset, Perlich (2011), [Leakage in data mining](https://www.doi.org/10.1145/2382577.2382579), KDD 2011
- Kapoor, Narayanan (2023), [Leakage and the reproducibility crisis in ML-based
  science](https://pmc.ncbi.nlm.nih.gov/articles/PMC10499856), Patterns 4(9)
- Collins, Ogundimu, Altman (2016), [Sample size considerations for the external validation of a prognostic
  model](https://pmc.ncbi.nlm.nih.gov/articles/PMC4738418), Statistics in Medicine 35(2)
