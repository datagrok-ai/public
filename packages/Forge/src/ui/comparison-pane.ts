import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import * as rxjs from 'rxjs';
import {textColumn} from '../columns';
import {maskedProbabilities, METRIC_IDS, METRIC_LABELS, MetricId, probabilityOf} from '../metrics/metrics';
import {cellLabelOf, cellMetricOf, classBreakdown, meanModelErrors, recCurves, rocCurve, sortedAbsoluteErrors,
  workingPoint} from '../metrics/search-charts';
import {ComparedModel, comparisonInsights, ComparisonVerdict, comparisonVerdict, namesOf, rowSetsDiffer}
  from '../training/comparison';
import {Insight} from '../training/insights';
import {evaluatedRowsOf, KeptValidation, validationLabelsOf} from '../training/kept-validation';
import {GridTooltips, numberColumn, pickableGrid} from './data-grid';
import {ChartCurve, CurvesChart, followHover, heatMapFrame, HoverLink, MODEL, RECALL, TOLERANCE, WITHIN}
  from './model-charts';
import {ModelGrid} from './model-grid';
import {ComparisonContent} from './results-pane';
import {CURVE_LOOK, FPR, titleDiv} from './results-viewers';
import {RunInfo} from './run-info';
import {SessionRun} from './runs-panel';
import {bindTerm, TermKey, termTooltip} from './term-tooltip';

const POINT_TEXT = 'Point';
const ROWS = 'Rows';
const SIZE = 'Size';

/** A model of the comparison: its run, its label in **Compared models**, whether its row there is a found one, and its
 * kept validation. */
export interface ComparisonModel { run: SessionRun; label: string; isFound?: boolean; validation?: KeptValidation }

/** The chart of a comparison: the metric by class as a heat map for more than two classes, ROC curves for two, REC
 * curves for a regression. */
export type ComparisonChartKind = 'heat' | 'roc' | 'rec';

const fixed = (x: number | undefined) => x === undefined ? '—' : x.toFixed(3);

/** The comparison of two models or more on the Train view's main area, built from their runs and kept validations
 * (never a training): the chart ({@link ComparisonChartKind}) and the comparison's insights (row 1), the metrics grid
 * (row 2), and the verdict of the heading. A hover over a model in the chart or a grid highlights it in all
 * of them; a click on a model restores it ([onRestore]); a click on a metric's header ranks by it ([onRankBy]). */
export class ComparisonPane {
  readonly content: ComparisonContent;
  private readonly models: ComparisonModel[];
  private readonly kind: ComparisonChartKind;
  private readonly metricsGrid: DG.Grid;
  private readonly isRowsShown: boolean;
  private readonly comparisonInsights: Insight[];
  private readonly comparisonVerdict: ComparisonVerdict | undefined;
  private curves: CurvesChart<SessionRun> | null = null;
  private heatGrid: DG.Grid | null = null;
  private heatRows: SessionRun[] = [];
  private readonly hoverLink = new HoverLink<SessionRun>(() => this.curves, (run) => {
    const rowOf = (runs: SessionRun[]) => run === undefined ? -1 : runs.indexOf(run);
    const rows: [DG.DataFrame, number][] = [[this.metricsGrid.dataFrame, rowOf(this.models.map((m) => m.run))]];
    if (this.heatGrid !== null)
      rows.push([this.heatGrid.dataFrame, rowOf(this.heatRows)]);
    return rows;
  });
  private readonly subs: rxjs.Subscription[] = [];

  constructor(models: ComparisonModel[], private readonly rankMetric: MetricId,
    private readonly onRestore: (run: SessionRun) => void, private readonly onRankBy: (metric: MetricId) => void) {
    this.models = models;
    const first = models[0].run;
    this.kind = first.task === 'regression' ? 'rec' : first.twoClasses ? 'roc' : 'heat';
    const compared = this.comparedModels();
    this.isRowsShown = rowSetsDiffer(compared);
    this.comparisonInsights = comparisonInsights(compared, rankMetric, {task: first.task,
      isTwoClasses: first.twoClasses});
    this.comparisonVerdict = comparisonVerdict(compared);
    const chart = this.chartPanel();
    this.metricsGrid = this.buildMetricsGrid();
    const metrics = ui.divV([this.metricsTitle(), this.metricsGrid.root], 'forge-results-panel');
    this.content = {chart, metrics, metricsGrid: this.metricsGrid.root, insights: this.comparisonInsights,
      ...(this.heatGrid === null ? {} : {chartGrid: this.heatGrid.root})};
  }

  /** The chart's kind. */
  chartKind(): ComparisonChartKind {
    return this.kind;
  }

  /** The chart frame's columns; none for the heat map. */
  chartColumns(): string[] {
    return this.curves?.frame.columns.names() ?? [];
  }

  /** The chart's scatter plot; none for the heat map. */
  chartViewer(): DG.ScatterPlotViewer | undefined {
    return this.curves?.viewer;
  }

  /** The insights of the comparison. */
  insights(): Insight[] {
    return this.comparisonInsights;
  }

  /** The verdict of the heading on the compared models; undefined when a model has no quality. */
  verdict(): ComparisonVerdict | undefined {
    return this.comparisonVerdict;
  }

  /** Ranks the comparison by [metric]: a metric header's click. */
  rankBy(metric: MetricId): void {
    this.onRankBy(metric);
  }

  /** The models whose curves the chart shows; none for the heat map. */
  shownCurves(): SessionRun[] {
    return this.curves?.shownKeys() ?? [];
  }

  /** The model whose curve alone keeps its colour; undefined while every curve does. */
  unfadedCurve(): SessionRun | undefined {
    return this.curves?.unfadedKey();
  }

  /** The model whose curve or point the chart emphasizes: the Rank by leader, or the highlighted model while it is;
   * undefined without a leader in the chart and for the heat map. */
  emphasizedCurve(): SessionRun | undefined {
    return this.curves?.emphasizedKey();
  }

  /** [run] highlighted, as the Best model search pane does: the chart shows only its curve, or, [isInChart] (a hover
   * over the chart itself), keeps every curve and fades the others; the grids' mouse-over rows are its. Undefined
   * shows every curve in its colour and clears the rows. With a leader the highlighted model's curve is the
   * emphasized one while highlighted. */
  highlight(run: SessionRun | undefined, isInChart = false): void {
    this.hoverLink.highlight(run, isInChart);
  }

  /** Ends the subscriptions and closes the chart and the grids. */
  detach(): void {
    for (const sub of this.subs.splice(0))
      sub.unsubscribe();
    this.curves?.detach();
    this.heatGrid?.detach();
    this.metricsGrid.detach();
  }

  /** The models as the comparison's logic reads them; a run without metrics is left out. */
  private comparedModels(): ComparedModel[] {
    return this.models.flatMap(({run, label, validation}): ComparedModel[] => {
      const quality = RunInfo.qualityOfRun(run);
      return run.metrics === undefined ? [] : [{label, method: run.engine.name, origin: RunInfo.originOf(run),
        metrics: run.metrics, ...(quality === undefined ? {} : {quality}),
        ...(validation === undefined ? {} : {validation}),
        ...(run.search?.holdOut === undefined ? {} : {holdOutRows: run.search.holdOut.rows})}];
    });
  }

  /** The models with a kept validation, in the comparison's order. */
  private validated(): {model: ComparisonModel; validation: KeptValidation}[] {
    return this.models.flatMap((model) => model.validation === undefined ? [] :
      [{model, validation: model.validation}]);
  }

  /** The chart's panel: its title, the chart filling the panel and the grey lines under it. */
  private chartPanel(): HTMLElement {
    const missing = this.models.filter((m) => m.validation === undefined).map((m) => m.label);
    const lines = missing.length === 0 ? [] :
      [`${namesOf(missing)}: not in the chart (no validation predictions kept).`];
    const {title, root} = this.kind === 'heat' ? this.heatChart() : this.kind === 'roc' ? this.rocChart(lines) :
      this.recChart();
    root.classList.add('forge-comparison-chart');
    return ui.divV([title, root, ...lines.map((line) => ui.divText(line, 'forge-panel-note'))],
      'forge-results-panel');
  }

  /** [model]'s request rows that were measured, as a mask over its request rows. */
  private static evaluatedMask(v: KeptValidation): DG.BitSet {
    const mask = DG.BitSet.create(v.fold.length);
    for (const r of evaluatedRowsOf(v).requestRows)
      mask.set(r, true, false);
    return mask;
  }

  /** Case 1: the Rank by metric split by class, a row per model with a kept validation. */
  private heatChart(): {title: HTMLElement; root: HTMLElement} {
    const shown = this.validated();
    this.heatRows = shown.map(({model}) => model.run);
    const {frame, tooltips} = heatMapFrame(shown.map(({model, validation: v}) => {
      const mask = ComparisonPane.evaluatedMask(v);
      const probabilities = v.probabilities === undefined ? undefined : maskedProbabilities(v.probabilities, mask);
      return {label: model.label, breakdown: classBreakdown(this.rankMetric, v.actual.clone(mask),
        validationLabelsOf(v).clone(mask), probabilities, model.run.metrics?.classes)};
    }));
    const grid = pickableGrid(frame, tooltips, (row) => this.restore(row === null ? undefined : this.heatRows[row]),
      {isFixed: true});
    grid.props.frozenColumns = 1;
    this.heatGrid = grid;
    this.subs.push(followHover(frame, (row) => this.hoverLink.hover(row < 0 ? undefined : this.heatRows[row], false)));
    return {title: ComparisonPane.title(`${cellLabelOf(cellMetricOf(this.rankMetric))} by class`, 'classHeatMap'),
      root: grid.root};
  }

  /** Case 2: one ROC curve per model with class probabilities and one point per model without; [lines] get the line
   * of the points. */
  private rocChart(lines: string[]): {title: HTMLElement; root: HTMLElement} {
    const [labels, fpr, tpr, thresholds, sizes, texts]:
      [string[], number[], number[], (number | null)[], number[], string[]] = [[], [], [], [], [], []];
    const add = (label: string, x: number, y: number, t: number | null, size: number, text: string) => {
      labels.push(label);
      fpr.push(x);
      tpr.push(y);
      thresholds.push(t);
      sizes.push(size);
      texts.push(text);
    };
    const curves: ChartCurve<SessionRun>[] = [];
    const pointLabels: string[] = [];
    for (const {model, validation: v} of this.validated()) {
      const positive = v.positiveClass ?? model.run.metrics?.positiveClass;
      if (positive === undefined)
        continue;
      const color = DG.Color.getCategoricalColor(this.models.indexOf(model));
      const rows = evaluatedRowsOf(v).requestRows;
      const start = labels.length;
      const score = v.probabilities === undefined ? undefined : probabilityOf(v.probabilities, positive);
      if (score === undefined) {
        const point = workingPoint(v.actual, validationLabelsOf(v), positive, rows);
        add(model.label, point.fpr, point.tpr, null, 1, `${model.label}: labels only, sensitivity ` +
          `${fixed(point.sensitivity)}, specificity ${fixed(point.specificity)} (for '${positive}')`);
        pointLabels.push(model.label);
        curves.push({key: model.run, label: model.label, color, rows: [start, start + 1]});
        continue;
      }
      const roc = rocCurve(v.actual, score, positive, rows);
      const label = CurvesChart.curveLabel(model.label, 'AUC', model.run.metrics?.validation.auc);
      for (let j = 0; j < roc.fpr.length; j++) {
        const t = roc.threshold[j];
        const isReal = Number.isFinite(t);
        add(label, roc.fpr[j], roc.tpr[j], isReal ? t : null, 0, `${model.label}: threshold ` +
          `${isReal ? t.toFixed(3) : '∞'}, sensitivity ${fixed(roc.tpr[j])}, specificity ${fixed(1 - roc.fpr[j])}`);
      }
      curves.push({key: model.run, label, color, rows: [start, labels.length]});
    }
    const hasPoints = pointLabels.length > 0;
    if (hasPoints) {
      lines.push(`${namesOf(pointLabels)}: one point each (no class probabilities or scores).`);
      // A hidden anchor of size 0 keeps the sizes' range 0-1 when every model is a point; CurvesChart filters it out.
      add(labels[0], 0, 0, null, 0, '');
    }
    const frame = CurvesChart.rocFrame(labels, fpr, tpr, thresholds,
      [numberColumn(SIZE, sizes), textColumn(POINT_TEXT, texts)]);
    const chart = this.curvesChart(frame, FPR, RECALL, curves);
    chart.viewer.setOptions({showTooltip: 'show custom tooltip', rowTooltip: POINT_TEXT, ...(hasPoints ?
      {sizeColumnName: SIZE, markerType: DG.MARKER_TYPE.CIRCLE, markerMinSize: 1,
        markerMaxSize: CURVE_LOOK.markerDefaultSize, markerDrawBorder: false} : {})});
    return {title: ComparisonPane.title('ROC curves', 'rocCurve'), root: chart.viewer.root};
  }

  /** Case 3: one REC curve per model with a kept validation, on its measured rows, and the mean model of the first. */
  private recChart(): {title: HTMLElement; root: HTMLElement} {
    const shown = this.validated();
    const errorsOf = (v: KeptValidation, prediction: DG.Column) => {
      const mask = ComparisonPane.evaluatedMask(v);
      return sortedAbsoluteErrors(v.actual.clone(mask), prediction.clone(mask));
    };
    const first = shown[0]?.validation;
    const mean = first === undefined ? new Float64Array(0) : meanModelErrors(first.actual, first.fold,
      first.scheme === 'kfold', ComparisonPane.evaluatedMask(first));
    const {tolerances, shares, mean: meanShares} = recCurves(shown.map(({validation: v}) =>
      errorsOf(v, v.prediction)), mean);
    const labels = shown.map(({model}) =>
      CurvesChart.curveLabel(model.label, METRIC_LABELS.mae, model.run.metrics?.validation.mae));
    const n = tolerances.length;
    const frame = CurvesChart.recFrame(labels, tolerances, shares, mean.length > 0 ? meanShares : undefined);
    const chart = this.curvesChart(frame, TOLERANCE, WITHIN, shown.map(({model}, k) =>
      ({key: model.run, label: labels[k], color: DG.Color.getCategoricalColor(this.models.indexOf(model)),
        rows: [k * n, (k + 1) * n]})));
    return {title: ComparisonPane.title('REC curves', 'recCurve'), root: chart.viewer.root};
  }

  /** The {@link CurvesChart} of [frame]'s [curves]: a hover highlights its model, a click on a point restores it. */
  private curvesChart(frame: DG.DataFrame, x: string, y: string, curves: ChartCurve<SessionRun>[]):
    CurvesChart<SessionRun> {
    const chart = new CurvesChart(frame, x, y, curves, (run) => this.hoverLink.hover(run, true), this.leader());
    this.curves = chart;
    this.subs.push(frame.onCurrentRowChanged.subscribe(() => this.restore(chart.keyOf(frame.currentRowIdx))));
    return chart;
  }

  /** The Rank by leader: the first model (the metrics grid's first row; the grid's tie-break decides) when it has the
   * Rank by value; undefined otherwise. A leader without a curve or point emphasizes nothing. */
  private leader(): SessionRun | undefined {
    const {run} = this.models[0];
    return ModelGrid.scoreOf(run, this.rankMetric) === undefined ? undefined : run;
  }

  /** The metrics grid's columns, in order. */
  metricsColumns(): string[] {
    return this.metricsGrid.dataFrame.columns.names();
  }

  /** The metrics grid: Model, a column per metric any model has (the Rank by metric first, the others in
   * {@link METRIC_IDS} order), then Rows when the models were validated on different rows; a click on a model restores
   * it, on a metric's header ranks by it. */
  private buildMetricsGrid(): DG.Grid {
    const models = this.models;
    const runs = models.map((m) => m.run);
    const valued = METRIC_IDS.filter((id) => runs.some((run) => run.metrics?.validation[id] !== undefined));
    const ids = valued.includes(this.rankMetric) ?
      [this.rankMetric, ...valued.filter((id) => id !== this.rankMetric)] : valued;
    const rowsOf = (m: ComparisonModel) => m.validation === undefined ? null :
      evaluatedRowsOf(m.validation).tableRows.length;
    const frame = DG.DataFrame.fromColumns([
      textColumn(MODEL, models.map((m) => m.label)),
      ...ids.map((id) => numberColumn(METRIC_LABELS[id], runs.map((run) => run.metrics?.validation[id] ?? null))),
      ...(this.isRowsShown ? [DG.Column.fromList(DG.COLUMN_TYPE.INT, ROWS, models.map(rowsOf))] : []),
    ]);
    const headers: NonNullable<GridTooltips['headers']> = {
      [MODEL]: 'The model; hover a name for its settings and origin.',
      [ROWS]: 'Validation rows the model was measured on.',
    };
    const cells: NonNullable<GridTooltips['cells']> = {
      [MODEL]: (row) => ModelGrid.modelTooltip(runs[row], models[row].label, models[row].isFound ?? false),
      [ROWS]: (row) => {
        const v = models[row].validation;
        const holdOut = runs[row].search?.holdOut;
        return [...(v === undefined || v.skippedRows === 0 ? [] :
          [`Skips rows with missing values: no prediction for ${v.skippedRows} rows.`]),
        ...(holdOut === undefined ? [] : [`The search's hold out (${holdOut.rows} rows) is not in its validation.`])]
          .join('\n');
      },
    };
    for (const id of ids) {
      headers[METRIC_LABELS[id]] = () => termTooltip(id);
      cells[METRIC_LABELS[id]] = (row) => {
        const {train, test} = runs[row].metrics ?? {};
        return [`Train ${fixed(train?.[id])}`, ...(test === undefined ? [] : [`Test ${fixed(test[id])}`])].join('\n');
      };
    }
    const grid = pickableGrid(frame, {headers, cells}, (row, cell) => {
      if (row !== null) {
        this.restore(runs[row]);
        return;
      }
      const id = ids.find((i) => METRIC_LABELS[i] === cell.tableColumn?.name);
      if (cell.isColHeader && id !== undefined)
        queueMicrotask(() => this.rankBy(id));
    }, {isFixed: true});
    this.subs.push(followHover(frame, (row) => this.hoverLink.hover(row < 0 ? undefined : runs[row], false)));
    return grid;
  }

  /** `Metrics`, with the models' validation scheme and split seed as the tooltip. */
  private metricsTitle(): HTMLElement {
    const {validation, seed, task} = this.models[0].run;
    const stratified = validation.stratified && task === 'classification' ? ', stratified' : '';
    const percent = Math.round(100 * validation.testFraction);
    const span = ui.span(['Metrics']);
    const lines = [validation.scheme === 'holdout' ? `Validation: hold out of ${percent}%${stratified}` :
      `Validation: ${validation.folds}-fold cross-validation${stratified}`,
    ...(validation.shuffle ? [`Split seed: ${seed}`] : [])];
    ui.tooltip.bind(span, () => ui.divV(lines.map((line) => ui.divText(line))));
    return titleDiv(span);
  }

  /** [run], when given, restored after the event that asked for it. */
  private restore(run: SessionRun | undefined): void {
    if (run !== undefined)
      queueMicrotask(() => this.onRestore(run));
  }

  /** A title in the results' look: [text], with the term [term] as the tooltip. */
  private static title(text: string, term: TermKey): HTMLElement {
    const span = ui.span([text]);
    bindTerm(span, term);
    return titleDiv(span);
  }
}
