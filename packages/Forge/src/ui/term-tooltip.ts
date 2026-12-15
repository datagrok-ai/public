import * as ui from 'datagrok-api/ui';
import {MetricId} from '../metrics/metrics';
import {STATISTIC_IDS} from '../metrics/statistics';
import {richTooltip} from './rich-tooltip';

/** A term's tooltip lines: the bold title, what it measures or does, how to read it or when to use it, if needed. */
export interface Term { title: string; what: string; howToRead?: string }

const METRIC_TERMS: Record<MetricId, Term> = {
  mse: {title: 'Mean squared error (MSE)',
    what: 'The mean squared difference between predicted and actual values.',
    howToRead: 'Lower is better; large errors weigh most.'},
  rmse: {title: 'Root mean squared error (RMSE)',
    what: 'The square root of MSE, in the target\'s units.',
    howToRead: 'Lower is better; 0 is perfect.'},
  mae: {title: 'Mean absolute error (MAE)',
    what: 'The mean absolute difference between predicted and actual values.',
    howToRead: 'Lower is better; outliers affect it less than RMSE.'},
  r2: {title: 'Coefficient of determination (R²)',
    what: 'The share of the target\'s variance the model explains.',
    howToRead: '1 is perfect; 0 equals predicting the mean.'},
  accuracy: {title: 'Accuracy',
    what: 'The share of rows whose class is predicted correctly.',
    howToRead: 'Higher is better; compare with the largest class\'s share.'},
  f1: {title: 'F1 score',
    what: 'The harmonic mean of precision and recall; with 3+ classes, averaged over the classes.',
    howToRead: 'Higher is better; low when either one is low.'},
  sensitivity: {title: 'Recall (sensitivity, true positive rate)',
    what: 'The share of actual positives the model predicts as positive.',
    howToRead: 'Higher is better; two classes only.'},
  specificity: {title: 'Specificity (true negative rate)',
    what: 'The share of actual negatives the model predicts as negative.',
    howToRead: 'Higher is better; two classes only.'},
  precision: {title: 'Precision (positive predictive value)',
    what: 'The share of predicted positives that are actually positive.',
    howToRead: 'Higher is better; two classes only.'},
  npv: {title: 'Negative predictive value (NPV)',
    what: 'The share of predicted negatives that are actually negative.',
    howToRead: 'Higher is better; two classes only.'},
  auc: {title: 'Area under the ROC curve (AUC-ROC)',
    what: 'The chance that a random positive row outscores a random negative one; with 3+ classes, the mean of ' +
      'one-vs-rest AUCs.',
    howToRead: 'Higher is better; 0.5 is random ranking.'},
  balancedAccuracy: {title: 'Balanced accuracy',
    what: 'The mean of the per-class recalls.',
    howToRead: 'Higher is better; chance is 1 / number of classes.'},
  mcc: {title: 'Matthews correlation coefficient (MCC)',
    what: 'The correlation between predicted and actual classes.',
    howToRead: 'Higher is better; 1 is perfect, 0 is chance.'},
  averagePrecision: {title: 'Average precision (AP)',
    what: 'The area under the precision-recall curve; with 3+ classes, averaged over the classes.',
    howToRead: 'Higher is better; chance is the positive class\'s share.'},
  logLoss: {title: 'Log loss (cross-entropy)',
    what: 'The mean of −ln(predicted probability of the actual class).',
    howToRead: 'Lower is better; 0.69 is guessing for two classes.'},
  brier: {title: 'Brier score',
    what: 'The mean squared difference between predicted probabilities and actual classes (0 or 1).',
    howToRead: 'Lower is better; 0.25 is guessing for two classes.'},
};

const STATISTIC_TERMS: Record<typeof STATISTIC_IDS[number], Term> = {
  min: {title: 'Minimum',
    what: 'The smallest value.',
    howToRead: 'Predicted above actual: low values are not reached.'},
  max: {title: 'Maximum',
    what: 'The largest value.',
    howToRead: 'Predicted below actual: high values are not reached.'},
  med: {title: 'Median',
    what: 'The middle value: half of the values are below it.',
    howToRead: 'Robust to outliers.'},
  avg: {title: 'Mean',
    what: 'The arithmetic average of the values.',
    howToRead: 'A gap between predicted and actual shows bias.'},
  stdev: {title: 'Standard deviation',
    what: 'The spread of the values around their mean, in their units.',
    howToRead: 'Predicted is usually smaller than actual.'},
  variance: {title: 'Variance',
    what: 'The mean squared deviation of the values from their mean.',
    howToRead: 'The standard deviation squared.'},
  skew: {title: 'Skewness',
    what: 'The asymmetry of the distribution: positive when the right tail is longer.',
    howToRead: '0 is symmetric; beyond ±1, strongly skewed.'},
  kurt: {title: 'Kurtosis',
    what: 'How heavy the distribution\'s tails are relative to a normal distribution.',
    howToRead: '0 is normal; higher means heavier tails.'},
  q1: {title: 'First quartile (Q1)',
    what: 'The value below which a quarter of the values lie.'},
  q2: {title: 'Second quartile (Q2, median)',
    what: 'The value below which half of the values lie: the median.'},
  q3: {title: 'Third quartile (Q3)',
    what: 'The value below which three quarters of the values lie.'},
};

const OTHER_TERMS = {
  metric: {title: 'Metric',
    what: 'A number scoring how well predictions match the actual values.',
    howToRead: 'Hover a metric\'s name for its meaning.'},
  train: {title: 'Training value',
    what: 'The metric on the rows the model was trained on.',
    howToRead: 'Optimistic; much better than Validation means overfitting.'},
  validation: {title: 'Validation value',
    what: 'The metric on rows the model did not see in training.',
    howToRead: 'The estimate to trust for new data.'},
  test: {title: 'Test value',
    what: 'The metric on rows held out before the search and the training.',
    howToRead: 'The least biased estimate.'},
  evaluation: {title: 'Evaluation value',
    what: 'The saved model\'s metric on the evaluated table.',
    howToRead: 'Much worse than Validation suggests the data differ.'},
  cautiousEstimate: {title: 'Cautious estimate',
    what: 'The metric\'s value worsened by one standard error.',
    howToRead: 'Favors models that are stable across the folds.'},
  standardError: {title: 'Standard error (SE)',
    what: 'How precisely the metric is estimated; smaller is better.',
    howToRead: 'Differences under one SE are not reliable.'},
  trial: {title: 'Trial',
    what: 'One training of a method with one set of settings during the search.',
    howToRead: 'Pruned and failed trials count too.'},

  performance: {title: 'Performance',
    what: 'The model\'s metrics on the training, validation and test rows.',
    howToRead: 'Trust Validation; a much better Train means overfitting.'},
  regressionVsActual: {title: 'Predicted vs actual',
    what: 'Each row\'s predicted value against its actual value.',
    howToRead: 'Points on the diagonal are exact predictions.'},
  classifierVsActual: {title: 'Predicted vs actual classes',
    what: 'Rows by two features, colored by actual class; crosses mark wrong predictions.',
    howToRead: 'Clustered crosses show where the model fails.'},
  rocCurve: {title: 'ROC curve (receiver operating characteristic)',
    what: 'Recall against the false positive rate at every classification threshold.',
    howToRead: 'Closer to the top-left corner is better.'},
  prCurve: {title: 'Precision-recall curve',
    what: 'Precision against recall at every classification threshold.',
    howToRead: 'Closer to the top-right corner is better.'},
  perClass: {title: 'Per-class metrics',
    what: 'Precision, recall, F1 and AUC-ROC of each class against the rest.',
    howToRead: 'Low values mark the class the model confuses.'},
  confusions: {title: 'Confusion matrix',
    what: 'The number of rows for each pair of actual and predicted class.',
    howToRead: 'The diagonal holds the correct predictions.'},
  wrongPredictions: {title: 'Wrong predictions',
    what: 'The rows whose predicted class differs from the actual one.',
    howToRead: 'Look for what these rows have in common.'},
  insightsPanel: {title: 'Insights & Tips',
    what: 'Findings of Forge\'s checks on the data and the model.',
    howToRead: 'Hover a note for its numbers.'},
  residuals: {title: 'Residuals',
    what: 'The predicted minus the actual value of each row.',
    howToRead: 'Should scatter evenly around 0, without a trend.'},
  distributions: {title: 'Distributions of predicted and actual values',
    what: 'The distribution of the predicted values next to that of the actual ones.',
    howToRead: 'Shifted peaks show a bias.'},
  statisticsPanel: {title: 'Summary statistics',
    what: 'Statistics of the predicted values next to those of the actual ones.',
    howToRead: 'Close values mean the target\'s distribution is reproduced.'},
  parallelCoordinates: {title: 'Parallel coordinates',
    what: 'Each row as a line across the features\' axes, colored by the target.',
    howToRead: 'Axes where colors separate are informative features.'},
  correlation: {title: 'Feature correlation',
    what: 'The correlation coefficient of each pair of features.',
    howToRead: 'Near ±1, two features carry the same information.'},
  classBalance: {title: 'Class balance',
    what: 'The number of rows of each class of the target.',
    howToRead: 'A much smaller class is hard to learn.'},
  methodView: {title: 'Method\'s view',
    what: 'The method\'s own chart of the trained model.'},
  recCurve: {title: 'REC curve (regression error characteristic)',
    what: 'The share of rows predicted within each error tolerance.',
    howToRead: 'Higher is better; dashed is predicting the mean.'},
  classHeatMap: {title: 'Per-class heat map',
    what: 'The metric of each class for each found model.'},
  leaderboard: {title: 'Leaderboard',
    what: 'The best model of each method, ranked by cautious estimate.',
    howToRead: 'Differences under one SE are not reliable.'},
  bestModelSearch: {title: 'Best model search (AutoML)',
    what: 'Tries several methods and settings and keeps the best of each.',
    howToRead: 'Confirm the leader on test rows or new data.'},
  hyperparameters: {title: 'Hyperparameters',
    what: 'Settings of the method fixed before training, not learned from data.',
    howToRead: 'Defaults suit most data.'},

  quality: {title: 'Quality',
    what: 'How far the model can be trusted on new data.',
    howToRead: 'Hover a state for its reason and advice.'},

  target: {title: 'Target',
    what: 'The column the model learns to predict.'},
  features: {title: 'Features',
    what: 'The columns the model uses to predict the target.',
    howToRead: 'Use only columns known at prediction time.'},
  method: {title: 'Method',
    what: 'The algorithm that builds the model from the training rows.',
    howToRead: 'No method is best for all data.'},
  autoFind: {title: 'Auto (best model search)',
    what: 'Find tries several methods and keeps the best one.',
    howToRead: 'Use it when unsure which method fits.'},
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
    what: 'How the method\'s settings are chosen: by hand or by a search.',
    howToRead: 'A long search can overfit the validation rows.'},
  searchMetric: {title: 'Search metric',
    what: 'The metric the search optimizes on the validation rows.',
    howToRead: 'Match it to the cost of errors.'},
  rankBy: {title: 'Rank by',
    what: 'The metric that orders the models, worsened by one standard error.'},
  searchLimit: {title: 'Search limit',
    what: 'What ends the search: a time limit or a number of trials.'},
  maxTime: {title: 'Time limit',
    what: 'How many minutes the search may run.',
    howToRead: 'Raise it for large data or many methods.'},
  maxTrials: {title: 'Trial limit',
    what: 'The maximum number of trials, pruned and failed ones included.',
    howToRead: 'Raise it if the best value still improves.'},
  candidates: {title: 'Candidate methods',
    what: 'The methods the search tries; recommended ones are checked.',
    howToRead: 'Unlisted methods cannot handle this data.'},

  missingValues: {title: 'Missing values',
    what: 'How rows with missing values are handled before training.',
    howToRead: 'Skip when few rows are affected; otherwise impute.'},
  skipRows: {title: 'Skip rows',
    what: 'Drops every row with a missing target or feature value.',
    howToRead: 'Use it when few rows are affected.'},
  knnImpute: {title: 'k-nearest neighbors imputation',
    what: 'Fills each missing value from the most similar rows.',
    howToRead: 'Use it when many rows have gaps.'},
  oneHot: {title: 'One-hot encoding',
    what: 'Replaces a categorical feature with one 0/1 column per category.',
    howToRead: 'For categories without an order.'},
  skipUniqueCategories: {title: 'Skip unique categories',
    what: 'Leaves out text features whose values are all different, such as ids.',
    howToRead: 'Keep it on: such columns cannot generalize.'},

  validationScheme: {title: 'Validation scheme',
    what: 'How the rows are split to measure the model on unseen rows.',
    howToRead: 'K-fold for small data, hold-out for large.'},
  kFold: {title: 'K-fold cross-validation',
    what: 'Each of k parts of the rows is predicted by a model trained on the others.',
    howToRead: 'For small or medium data.'},
  stratifiedKFold: {title: 'Stratified k-fold',
    what: 'K-fold that keeps the class shares equal across the folds.',
    howToRead: 'For classification, especially with imbalanced classes.'},
  holdOut: {title: 'Hold-out',
    what: 'Trains on part of the rows and validates on the rest, once.',
    howToRead: 'For large data or slow methods.'},
  folds: {title: 'Number of folds (k)',
    what: 'The number of parts k-fold cross-validation splits the rows into.',
    howToRead: '5 or 10 is standard.'},
  holdOutFraction: {title: 'Hold-out fraction',
    what: 'The share of the rows held out for validation.',
    howToRead: '0.2 to 0.3 is common.'},
  shuffle: {title: 'Shuffle',
    what: 'Randomly reorders the rows before splitting them.',
    howToRead: 'Keep it on unless row order matters.'},
  splitSeed: {title: 'Split seed',
    what: 'The random seed that assigns the rows to the splits.',
    howToRead: 'Keep it to reproduce a result.'},

  predictProbability: {title: 'Predict probability',
    what: 'Adds each class\'s predicted probability to the output.',
    howToRead: 'For ranking rows or choosing a threshold.'},
  classificationThreshold: {title: 'Classification threshold',
    what: 'The probability at or above which a row is predicted positive.',
    howToRead: 'Lower catches more positives and more false alarms.'},
  bestThresholdBy: {title: 'Best threshold by',
    what: 'The metric the classification threshold maximizes on the validation rows.',
    howToRead: 'Pick the metric matching the cost of errors.'},
  batchSize: {title: 'Batch size',
    what: 'The number of rows predicted in one step.',
    howToRead: 'Lower it for heavy methods.'},

  classImbalance: {title: 'Class imbalance',
    what: 'The target\'s classes have unequal numbers of rows.',
    howToRead: 'Accuracy favors the majority class.'},
  featureImbalance: {title: 'Unbalanced categories',
    what: 'The feature\'s categories have unequal numbers of rows.',
    howToRead: 'Rare categories give the model few examples.'},
  correlatedFeatures: {title: 'Correlated features (collinearity)',
    what: 'Two features with a correlation near ±1.',
    howToRead: 'One of the pair is usually enough.'},
  uniqueValues: {title: 'Almost unique values',
    what: 'A feature whose values differ in nearly every row, like an id.',
    howToRead: 'Remove it: it cannot generalize.'},
  oneSidedErrors: {title: 'Skewed residuals',
    what: 'The largest errors are mostly in one direction.',
    howToRead: 'Residuals should be symmetric around 0.'},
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
