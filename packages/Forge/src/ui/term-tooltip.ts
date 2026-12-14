import * as ui from 'datagrok-api/ui';
import {MetricId} from '../metrics/metrics';
import {STATISTIC_IDS} from '../metrics/statistics';
import {richTooltip} from './rich-tooltip';

/** A term's tooltip lines: the bold title, what it measures or does, how to read it or when to use it, if needed. */
export interface Term { title: string; what: string; howToRead?: string }

const METRIC_TERMS: Record<MetricId, Term> = {
  mse: {title: 'Mean squared error (MSE)',
    what: 'The mean of the squared differences between the predicted and the actual values.',
    howToRead: 'Lower is better; 0 is perfect. In the target\'s units squared, so large errors weigh most.'},
  rmse: {title: 'Root mean squared error (RMSE)',
    what: 'The square root of MSE: the typical size of an error, in the target\'s units.',
    howToRead: 'Lower is better; 0 is perfect. Compare it with the target\'s standard deviation.'},
  mae: {title: 'Mean absolute error (MAE)',
    what: 'The mean of the absolute differences between the predicted and the actual values.',
    howToRead: 'Lower is better; 0 is perfect. In the target\'s units; less sensitive to outliers than RMSE.'},
  r2: {title: 'Coefficient of determination (R²)',
    what: 'The share of the target\'s variance the predictions explain: 1 − residual sum of squares / total sum of ' +
      'squares.',
    howToRead: 'Higher is better; 1 is perfect, 0 equals always predicting the mean, below 0 is worse than that.'},
  accuracy: {title: 'Accuracy',
    what: 'The share of rows whose predicted class is the actual one.',
    howToRead: 'Higher is better, up to 1. Compare it with the largest class\'s share, which always predicting that ' +
      'class reaches.'},
  f1: {title: 'F1 score',
    what: 'The harmonic mean of precision and recall; with more than two classes, the mean over the classes.',
    howToRead: 'Higher is better, from 0 to 1; it is low when either precision or recall is low.'},
  sensitivity: {title: 'Recall (sensitivity, true positive rate)',
    what: 'The share of the actual positive rows that the model predicts as positive.',
    howToRead: 'Higher is better, up to 1. Two classes only; raising it usually lowers precision and specificity.'},
  specificity: {title: 'Specificity (true negative rate)',
    what: 'The share of the actual negative rows that the model predicts as negative.',
    howToRead: 'Higher is better, up to 1. Two classes only; 1 − specificity is the false positive rate.'},
  precision: {title: 'Precision (positive predictive value)',
    what: 'The share of the rows predicted positive that are actually positive.',
    howToRead: 'Higher is better, up to 1. Two classes only; compare it with the positive class\'s share.'},
  npv: {title: 'Negative predictive value (NPV)',
    what: 'The share of the rows predicted negative that are actually negative.',
    howToRead: 'Higher is better, up to 1. Two classes only; compare it with the negative class\'s share.'},
  auc: {title: 'Area under the ROC curve (AUC-ROC)',
    what: 'The chance that a random positive row scores higher than a random negative one; with more classes, the ' +
      'mean of one-vs-rest AUCs.',
    howToRead: 'Higher is better; 1 is perfect, 0.5 is random ranking. It does not depend on the threshold.'},
  balancedAccuracy: {title: 'Balanced accuracy',
    what: 'The mean of the recalls of the classes.',
    howToRead: 'Higher is better, up to 1; 1 / number of classes is chance, whatever the class sizes.'},
  mcc: {title: 'Matthews correlation coefficient (MCC)',
    what: 'The correlation between the predicted and the actual classes, from all cells of the confusion matrix.',
    howToRead: 'Higher is better: 1 is perfect, 0 is no better than chance, −1 is total disagreement.'},
  averagePrecision: {title: 'Average precision (AP)',
    what: 'The area under the precision-recall curve; with more than two classes, the mean over the classes.',
    howToRead: 'Higher is better, up to 1; the positive class\'s share of the rows is chance.'},
  logLoss: {title: 'Log loss (cross-entropy)',
    what: 'The mean of −ln(the predicted probability of the actual class).',
    howToRead: 'Lower is better; 0 is perfect, ln K is guessing evenly among K classes (0.69 for two).'},
  brier: {title: 'Brier score',
    what: 'The mean squared difference between the predicted class probabilities and the actual class (0 or 1).',
    howToRead: 'Lower is better; 0 is perfect, 0.25 is guessing 0.5 for two classes; summed over the classes for ' +
      'more (up to 2).'},
};

const STATISTIC_TERMS: Record<typeof STATISTIC_IDS[number], Term> = {
  min: {title: 'Minimum',
    what: 'The smallest value.',
    howToRead: 'A predicted minimum above the actual one means the model does not reach the low values.'},
  max: {title: 'Maximum',
    what: 'The largest value.',
    howToRead: 'A predicted maximum below the actual one means the model does not reach the high values.'},
  med: {title: 'Median',
    what: 'The middle value: half of the values are below it.',
    howToRead: 'Robust to outliers; a predicted median off the actual one shows a shift.'},
  avg: {title: 'Mean',
    what: 'The arithmetic average of the values.',
    howToRead: 'A predicted mean off the actual one shows a bias; outliers pull it.'},
  stdev: {title: 'Standard deviation',
    what: 'The typical distance of the values from their mean, in the column\'s units.',
    howToRead: 'A predicted value below the actual one is usual: models pull toward the mean.'},
  variance: {title: 'Variance',
    what: 'The mean squared distance of the values from their mean: the squared standard deviation.',
    howToRead: 'A predicted value below the actual one is usual: models pull toward the mean.'},
  skew: {title: 'Skewness',
    what: 'The asymmetry of the distribution: positive when the right tail is longer.',
    howToRead: '0 is symmetric; beyond ±1 the distribution is strongly skewed.'},
  kurt: {title: 'Kurtosis',
    what: 'How heavy the distribution\'s tails are compared with a normal distribution.',
    howToRead: 'Higher means more extreme values; compare the predicted with the actual one.'},
  q1: {title: 'First quartile (Q1)',
    what: 'The value below which a quarter of the values lie.',
    howToRead: 'With Q3 it bounds the middle half of the values.'},
  q2: {title: 'Second quartile (Q2, median)',
    what: 'The value below which half of the values lie: the median.',
    howToRead: 'The same as the median, listed as the old tool did.'},
  q3: {title: 'Third quartile (Q3)',
    what: 'The value below which three quarters of the values lie.',
    howToRead: 'With Q1 it bounds the middle half of the values.'},
};

const OTHER_TERMS = {
  metric: {title: 'Metric',
    what: 'A number that scores how well the predictions agree with the actual values.',
    howToRead: 'Each metric has its own direction and range: hover its name.'},
  train: {title: 'Training value (apparent performance)',
    what: 'The metric on the rows the model was trained on.',
    howToRead: 'Optimistic: a value much better than Validation means the model overfits.'},
  validation: {title: 'Validation value',
    what: 'The metric on rows the model did not see: k-fold\'s out-of-fold predictions, or the held out rows.',
    howToRead: 'The estimate to trust for new data from the same source.'},
  test: {title: 'Test value',
    what: 'The metric of the final model on rows held out before the search and the training.',
    howToRead: 'The least biased estimate: neither the search nor the training could adapt to these rows.'},
  evaluation: {title: 'Evaluation value',
    what: 'The metric of the saved model on the rows of the evaluated table.',
    howToRead: 'Close to Validation means the model transfers to this data; much worse suggests the data differ.'},
  cautiousEstimate: {title: 'Cautious estimate',
    what: 'The metric\'s value minus its standard error (plus it, for an error metric).',
    howToRead: 'Ranks a model whose folds disagree below an equally good stable one.'},
  standardError: {title: 'Standard error (SE)',
    what: 'The standard deviation of the metric over the folds, divided by the square root of the number of folds.',
    howToRead: 'Models whose values differ by less than about one SE are not distinguishable on this data.'},
  trial: {title: 'Trial',
    what: 'One training of a method with one set of settings during the search.',
    howToRead: 'Pruned trials were stopped early as unpromising; failed ones count too.'},

  performance: {title: 'Performance',
    what: 'The model\'s metrics on the training rows, in validation and, if held out, on the test rows.',
    howToRead: 'Trust Validation; a Train value much better than it means overfitting.'},
  regressionVsActual: {title: 'Predicted vs actual',
    what: 'Each row\'s predicted value against its actual value.',
    howToRead: 'Points on the diagonal are exact; a cloud flatter than the diagonal means the model pulls toward ' +
      'the mean.'},
  classifierVsActual: {title: 'Predicted vs actual classes',
    what: 'The rows by two features, colored by the actual class; a cross marks a wrong prediction.',
    howToRead: 'Crosses gathered in one region show where the classes overlap or the model fails.'},
  rocCurve: {title: 'ROC curve (receiver operating characteristic)',
    what: 'Recall against the false positive rate (1 − specificity) at every threshold on the positive class\'s ' +
      'score.',
    howToRead: 'Closer to the top-left corner is better; the diagonal is random guessing; the area under it is ' +
      'AUC-ROC.'},
  prCurve: {title: 'Precision-recall curve',
    what: 'Precision against recall at every threshold on the positive class\'s score.',
    howToRead: 'Closer to the top-right corner is better; the dashed line, the positive class\'s share, is ' +
      'guessing; its area is AP.'},
  perClass: {title: 'Per-class metrics',
    what: 'Each class against all the others: precision, recall, F1 score and, with probabilities, AUC-ROC.',
    howToRead: 'A class with much lower values than the others is the one the model confuses.'},
  confusions: {title: 'Confusion matrix',
    what: 'The number of rows for each pair of actual and predicted class.',
    howToRead: 'The diagonal holds the correct predictions; large cells off it show which classes the model mixes ' +
      'up.'},
  wrongPredictions: {title: 'Wrong predictions',
    what: 'The rows whose predicted class differs from the actual one.',
    howToRead: 'Look for what they share: errors gathered in a subgroup point to a missing feature.'},
  insightsPanel: {title: 'Insights & Tips',
    what: 'Notes on the data and the model that Forge\'s checks found.',
    howToRead: 'Hover a note for its numbers; the notes on quality come first.'},
  residuals: {title: 'Residuals',
    what: 'The predicted minus the actual value of each row.',
    howToRead: 'They should scatter evenly around 0; a trend or a funnel means the model misses a pattern.'},
  distributions: {title: 'Distributions of predicted and actual values',
    what: 'How the predicted values are spread compared with the actual ones.',
    howToRead: 'A narrower predicted spread is usual; shifted peaks show a bias.'},
  statisticsPanel: {title: 'Summary statistics',
    what: 'Summary statistics of the predictions next to those of the actual values.',
    howToRead: 'Close values mean the model reproduces the target\'s distribution; a smaller predicted spread is ' +
      'usual.'},
  parallelCoordinates: {title: 'Parallel coordinates',
    what: 'Each row as a line across the features\' axes, colored by the target.',
    howToRead: 'An axis where the colors separate is an informative feature; mixed colors mean a weak one.'},
  correlation: {title: 'Feature correlation',
    what: 'The correlation coefficient of each pair of features, from −1 to 1.',
    howToRead: 'Near ±1, the two features carry the same information; near 0, they have no linear relation.'},
  classBalance: {title: 'Class balance',
    what: 'The number of rows of each class of the target.',
    howToRead: 'A much smaller class is hard to learn; then judge the model by balanced accuracy, MCC or AP.'},
  methodView: {title: 'Method\'s view',
    what: 'The method\'s own picture of the model.',
    howToRead: 'It shows what the model learned, in the method\'s terms.'},
  recCurve: {title: 'REC curve (regression error characteristic)',
    what: 'The share of rows predicted within an error tolerance, for every tolerance.',
    howToRead: 'Higher and further left is better; the dashed line is a model that always predicts the mean.'},
  classHeatMap: {title: 'Per-class heat map',
    what: 'The chosen metric of each class for each found model.',
    howToRead: 'The best value in a class\'s column marks the model that handles that class best.'},
  leaderboard: {title: 'Leaderboard',
    what: 'The best model of each method, ordered by a cautious estimate of the metric on the same validation rows.',
    howToRead: 'Differences within the standard error are noise; among such ties prefer the simpler or faster ' +
      'model.'},
  bestModelSearch: {title: 'Best model search (AutoML)',
    what: 'Tries several methods and their settings on the same validation rows and keeps the best of each.',
    howToRead: 'Use it when unsure which method fits; confirm the leader on the test rows or new data.'},
  hyperparameters: {title: 'Hyperparameters',
    what: 'The method\'s settings fixed before training, unlike the parameters it learns from the data.',
    howToRead: 'Defaults suit most data; tune them when validation lags well behind training.'},

  quality: {title: 'Quality',
    what: 'How far the model can be trusted on new data, judged from validation and leak checks.',
    howToRead: 'Use Reliable models; hover a state for its reason and what to do.'},

  target: {title: 'Target',
    what: 'The column the model learns to predict.'},
  features: {title: 'Features',
    what: 'The columns the model uses as inputs to predict the target.',
    howToRead: 'Use columns known at prediction time; a column derived from the target leaks it.'},
  method: {title: 'Method',
    what: 'The machine learning algorithm that builds the model from the training rows.',
    howToRead: 'No method is best for all data; Find compares several on yours.'},
  autoFind: {title: 'Auto (best model search)',
    what: 'Lets the search choose the method: Find tries several and keeps the one that predicts best.',
    howToRead: 'Use it when unsure which method fits your data.'},
  task: {title: 'Task',
    what: 'What the model predicts: a class or a number.',
    howToRead: 'It decides the methods and metrics.'},
  classification: {title: 'Classification',
    what: 'Predicts the class of a row; each value of the target is a class.',
    howToRead: 'For categories and codes such as 0/1.'},
  regression: {title: 'Regression',
    what: 'Predicts a number on a continuous scale.',
    howToRead: 'For amounts and measurements.'},
  tuning: {title: 'Hyperparameter tuning',
    what: 'How the method\'s settings are chosen: by hand, or by a search that optimizes validation on this data.',
    howToRead: 'Tune when defaults underperform; a long search can overfit the validation rows.'},
  searchMetric: {title: 'Search metric',
    what: 'The metric the search optimizes on the validation rows.',
    howToRead: 'Match it to the cost of errors; with imbalanced classes prefer balanced accuracy, MCC or AP.'},
  rankBy: {title: 'Rank by',
    what: 'The metric the trained models are ordered by, as a cautious estimate: the value minus its SE.',
    howToRead: 'A model without fold values is ordered by its value; Score shows the plain value.'},
  searchLimit: {title: 'Search limit',
    what: 'What ends the search: a time limit or a number of trials.',
    howToRead: 'More time or trials try more settings, with diminishing gains.'},
  maxTime: {title: 'Time limit',
    what: 'The minutes the search may run.',
    howToRead: 'Raise it for large data or many methods.'},
  maxTrials: {title: 'Trial limit',
    what: 'The maximum number of trials, pruned and failed ones included.',
    howToRead: 'Raise it when the best value still improves at the end of the search.'},
  candidates: {title: 'Candidate methods',
    what: 'The methods the search tries; the recommended ones are checked.',
    howToRead: 'Fewer methods finish sooner; a method not listed cannot handle this data.'},

  missingValues: {title: 'Missing values',
    what: 'How rows with empty target or feature values are handled before training.',
    howToRead: 'Skip rows when few are missing; impute when skipping would lose many rows.'},
  skipRows: {title: 'Skip rows (complete-case analysis)',
    what: 'Drops every row with a missing value in the target or the features.',
    howToRead: 'Use it when few rows are affected; it can bias the model if values are not missing at random.'},
  knnImpute: {title: 'k-nearest neighbors imputation',
    what: 'Fills each missing value from the values of the most similar rows.',
    howToRead: 'Use it when many rows have gaps; it assumes similar rows have similar values.'},
  oneHot: {title: 'One-hot encoding',
    what: 'Replaces a categorical feature with one 0/1 column per category.',
    howToRead: 'Use it for categories without an order; many categories make many columns.'},
  skipUniqueCategories: {title: 'Skip unique categories',
    what: 'Leaves out text features whose values are all different, such as ids.',
    howToRead: 'Keep it on: such columns cannot generalize and invite overfitting.'},

  validationScheme: {title: 'Validation scheme',
    what: 'How the rows are split to measure the model on rows it did not see.',
    howToRead: 'K-fold is more reliable on small data; a hold out is faster on large data.'},
  kFold: {title: 'K-fold cross-validation',
    what: 'Splits the rows into k folds; each fold is predicted by a model trained on the others.',
    howToRead: 'Use it for small or medium data: every row is validated once.'},
  stratifiedKFold: {title: 'Stratified k-fold',
    what: 'K-fold that keeps each class\'s share the same in every fold.',
    howToRead: 'Use it for classification, especially with imbalanced classes.'},
  holdOut: {title: 'Hold out',
    what: 'Trains on part of the rows and validates on the rest, once.',
    howToRead: 'Use it for large data or slow methods; the estimate varies with the split.'},
  folds: {title: 'Number of folds (k)',
    what: 'How many parts k-fold cross-validation splits the rows into.',
    howToRead: '5 or 10 is standard; more folds take longer.'},
  holdOutFraction: {title: 'Hold-out fraction',
    what: 'The share of the rows held out for validation.',
    howToRead: '0.2 to 0.3 is common; a larger share validates better but trains on fewer rows.'},
  shuffle: {title: 'Shuffle',
    what: 'Randomly reorders the rows before splitting them.',
    howToRead: 'Keep it on unless the row order matters, as in a time series.'},
  splitSeed: {title: 'Split seed',
    what: 'The random seed that decides which rows fall into which split.',
    howToRead: 'Keep it to reproduce a result; change it to see how much the result depends on the split.'},

  predictProbability: {title: 'Predict probability',
    what: 'Adds each class\'s predicted probability to the output.',
    howToRead: 'Use it to rank rows by confidence or to choose a classification threshold.'},
  classificationThreshold: {title: 'Classification threshold',
    what: 'The positive class\'s probability from which a row is predicted positive.',
    howToRead: 'Lower it to catch more positives at the cost of more false alarms; 0.5 is the default.'},
  bestThresholdBy: {title: 'Best threshold by',
    what: 'The metric the classification threshold maximizes on the validation rows.',
    howToRead: 'Pick the metric that matches the cost of errors; balanced accuracy weighs both classes equally.'},
  batchSize: {title: 'Batch size',
    what: 'The number of rows predicted in one step.',
    howToRead: 'Lower it for heavy methods.'},

  classImbalance: {title: 'Class imbalance',
    what: 'One class has far fewer rows than another.',
    howToRead: 'Judge the model by balanced accuracy, MCC or AP: the large class inflates accuracy.'},
  correlatedFeatures: {title: 'Correlated features (collinearity)',
    what: 'Two features move together almost perfectly and carry the same information.',
    howToRead: 'Drop one of the pair; collinearity makes feature importances unstable.'},
  uniqueValues: {title: 'Almost unique values',
    what: 'A feature whose values differ in nearly every row, like an id.',
    howToRead: 'Remove it: it cannot generalize and may leak the row\'s identity.'},
  oneSidedErrors: {title: 'One-sided errors (bias)',
    what: 'The model\'s errors fall mostly on one side: it over- or under-predicts.',
    howToRead: 'Look for a missing feature; the residuals should center on 0.'},
} satisfies Record<string, Term>;

export type TermKey = MetricId | typeof STATISTIC_IDS[number] | keyof typeof OTHER_TERMS;

/** The approved glossary (tooltip-glossary.md, section 2). */
export const TERMS: Record<TermKey, Term> = {...METRIC_TERMS, ...STATISTIC_TERMS, ...OTHER_TERMS};
export const TERM_KEYS = Object.keys(TERMS) as TermKey[];

/** [text] with `&`, `<` and `>` escaped, for HTML element content. */
function escapeHtml(text: string): string {
  return text.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
}

/** The term block of [key] (title bold, then what, then, if the term has one, how to read) and, after a rule,
 * [values]. */
export function termTooltip(key: TermKey, values: (string | HTMLElement)[] = []): HTMLElement {
  const term = TERMS[key];
  const main = linesOf(term).map((line, i) => i === 0 ? ui.divText(line) : ui.divText(line, 'forge-tooltip-minor'));
  const tooltip = richTooltip({title: term.title, main,
    minor: values.length === 0 ? [] : [ui.divV(values.map((v) => typeof v === 'string' ? ui.divText(v) : v),
      'forge-term-values')]});
  tooltip.classList.add('forge-term');
  return tooltip;
}

/** The same as HTML for `InputBase.setTooltip` / `tooltipText`, the how-to-read line only if the term has one;
 * [values] are plain text. */
export function termHtml(key: TermKey, values: string[] = []): string {
  const term = TERMS[key];
  const rows = values.length === 0 ? '' :
    `<div class="forge-term-values">${values.map((v) => `<div>${escapeHtml(v)}</div>`).join('')}</div>`;
  const lines = linesOf(term).map((line, i) =>
    `<div${i === 0 ? '' : ' class="forge-tooltip-minor"'}>${escapeHtml(line)}</div>`).join('');
  return `<div class="forge-tooltip forge-term"><div class="forge-tooltip-title">${escapeHtml(term.title)}</div>` +
    `${lines}${rows}</div>`;
}

/** The same as plain lines for a native `option.title`, the how-to-read line only if the term has one. */
export function termText(key: TermKey): string {
  const term = TERMS[key];
  return [term.title, ...linesOf(term)].join('\n');
}

/** The lines of [term] under its title: what it is, then how to read it if it has that line. */
function linesOf({what, howToRead}: Term): string[] {
  return howToRead === undefined ? [what] : [what, howToRead];
}

/** Each option of [select] that [keyOf] gives a term to shows the term as plain lines on hover. */
export function describeOptions(select: HTMLElement, keyOf: (label: string) => TermKey | undefined): void {
  for (const option of select.querySelectorAll('option')) {
    const key = keyOf(option.textContent ?? '');
    if (key !== undefined)
      option.title = termText(key);
  }
}

/** [element] shows the tooltip of [key] on hover. */
export function bindTerm(element: HTMLElement, key: TermKey): void {
  ui.tooltip.bind(element, () => termTooltip(key));
}
