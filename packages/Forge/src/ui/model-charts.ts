import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import * as rxjs from 'rxjs';
import {intColumn, textColumn} from '../columns';
import {cellLabelOf, ClassBreakdown, ClassCell} from '../metrics/search-charts';
import {directionOf} from '../training/search';
import {GridTooltips, numberColumn} from './data-grid';
import {BASELINE, CURVE_LOOK, FPR, THRESHOLD} from './results-viewers';

export const MODEL = 'Model';
export const METHOD = 'Method';
export const ORDER = 'Order';
export const RECALL = 'Recall';
export const TOLERANCE = 'Tolerance';
export const WITHIN = 'Rows within, %';
export const AT_TOLERANCE = 'At this tolerance';
export const MEAN_MODEL = 'Mean model';
const MEAN_SEGMENTS = 40;
// The share of the X axis where the mean model's label sits, in the plot's left part.
const MEAN_LABEL_AT = 0.2;
/** The share of its own colour a hover leaves to a faded model, the rest white. */
const FADED = 60 / 255;
/** The width of every curve of a chart with a leader; the emphasized one is stroked again, wider. */
const THIN_WIDTH = 1.5;
/** The width the emphasized curve of a chart with a leader is stroked at. */
const EMPHASIZED_WIDTH = 4;
const HOVER_DELAY_MS = 50;
/** The grid's own wrapped-header line height and padding (grid_core.dart's multiline column header). */
const HEADER_LINE_HEIGHT = 18;
const HEADER_PADDING = 25;

let measureContext: CanvasRenderingContext2D | null = null;

/** A curve of a {@link CurvesChart}: its model's [key], its label (a category of the `Model` column), its colour and
 * the frame's rows of its curve (`[start, end)`: a curve's rows are contiguous). */
export interface ChartCurve<K> { key: K; label: string; color: number; rows: [number, number] }

/** The heat map of a metric split by class ({@link heatMapFrame}): its frame and the tooltips of the class columns. */
export interface HeatMap { frame: DG.DataFrame; tooltips: GridTooltips }

/** [onRow] of [frame]'s mouse-over row (-1 off the rows), debounced. */
export function followHover(frame: DG.DataFrame, onRow: (row: number) => void): rxjs.Subscription {
  return DG.debounce(frame.onMouseOverRowChanged, HOVER_DELAY_MS).subscribe(() => onRow(frame.mouseOverRowIdx));
}

/** The highlight of one model over a {@link CurvesChart} (none for a heat map) and grids: the chart shows only its
 * curve, or, for a hover over the chart itself, keeps every curve and fades the others; each grid's mouse-over row is
 * its row ([rowsOf]: each grid's frame with the model's row, -1 for none or without a model). */
export class HoverLink<K> {
  private hovered: K | undefined;
  private isInChart = false;

  constructor(private readonly curves: () => CurvesChart<K> | null,
    private readonly rowsOf: (key: K | undefined) => [DG.DataFrame, number][]) {}

  /** [key] highlighted, [isInChart] for a hover over the chart; undefined shows every curve and clears the rows. */
  highlight(key: K | undefined, isInChart = false): void {
    if (key === this.hovered && isInChart === this.isInChart)
      return;
    this.hovered = key;
    this.isInChart = isInChart;
    const curves = this.curves();
    curves?.fade(isInChart ? key : undefined);
    curves?.showOnly(isInChart ? undefined : key);
    for (const [frame, row] of this.rowsOf(key)) {
      if (frame.mouseOverRowIdx !== row)
        frame.mouseOverRowIdx = row;
    }
  }

  /** A hover over [key]: highlights it unless it is the highlighted one, so the mouse-over rows {@link highlight} sets
   * do not turn a chart hover into a grid one. */
  hover(key: K | undefined, isInChart: boolean): void {
    if (key !== this.hovered)
      this.highlight(key, isInChart);
  }
}

/** A scatter plot of curves, one per model, coloured by the frame's `Model` column and drawn in the order of its
 * `Order` column, in the look of the Results' ROC Curve ({@link CURVE_LOOK}, one-pixel dots), the legend
 * of the models in its bottom-right corner. The frame's rows after the curves' are hidden axis anchors, filtered out
 * for good. The axes span the columns' ranges, so a filter of the frame hides curves without moving them. A hover over
 * a curve hands its model's key to `onHover` (undefined off the curves). With a [leader] one curve is emphasized (the
 * hovered model's, else the leader's): at {@link EMPHASIZED_WIDTH} over the others, which are thinner, all in their
 * colours. */
export class CurvesChart<K> {
  readonly viewer: DG.ScatterPlotViewer;
  private readonly model: DG.Column;
  private readonly colors: Map<string, number>;
  private readonly labels: Map<K, string>;
  private readonly keys: Map<string, K>;
  private readonly ranges: Map<K, [number, number]>;
  /** The frame's rows of curves; the rows after them are the hidden axis anchors. */
  private readonly curveRows: number;
  /** The label whose curve is the only one in its colour; undefined while every curve is. */
  private fadedFor: string | undefined;
  /** The label whose curve alone a grid hover shows ({@link showOnly}); undefined while every curve shows. */
  private shownFor: string | undefined;
  /** The leader's label: its curve is emphasized while no model is hovered; undefined: no emphasis. */
  private readonly leaderLabel: string | undefined;
  private readonly xs: ArrayLike<number>;
  private readonly ys: ArrayLike<number>;
  /** The categorical colours last set, as JSON. */
  private paintedKey = '';
  private readonly subs: rxjs.Subscription[] = [];

  constructor(readonly frame: DG.DataFrame, x: string, y: string, curves: ChartCurve<K>[],
    onHover: (key: K | undefined) => void, leader?: K) {
    this.model = frame.getCol(MODEL);
    this.colors = new Map(curves.map((c) => [c.label, c.color]));
    this.model.setCategoryOrder(curves.map((c) => c.label));
    this.labels = new Map(curves.map((c) => [c.key, c.label]));
    this.keys = new Map(curves.map((c) => [c.label, c.key]));
    this.ranges = new Map(curves.map((c) => [c.key, c.rows]));
    this.leaderLabel = leader === undefined ? undefined : this.labels.get(leader);
    this.xs = frame.getCol(x).getRawData();
    this.ys = frame.getCol(y).getRawData();
    const curveRows = Math.max(0, ...curves.map((c) => c.rows[1]));
    this.curveRows = curveRows;
    if (frame.rowCount > curveRows) {
      frame.filter.init((i) => i < curveRows);
      this.subs.push(frame.onRowsFiltering.subscribe(() => {
        for (let i = curveRows; i < frame.rowCount; i++)
          frame.filter.set(i, false, false);
      }));
    }
    this.viewer = DG.Viewer.scatterPlot(frame, {xColumnName: x, yColumnName: y, colorColumnName: MODEL,
      linesOrderColumnName: ORDER, ...CURVE_LOOK, ...(this.leaderLabel === undefined ? {} : {linesWidth: THIN_WIDTH}),
      markerType: DG.MARKER_TYPE.DOT, legendVisibility: 'Always', legendPosition: 'RightBottom',
      zoomAndFilter: 'no action'});
    this.paint();
    this.subs.push(followHover(frame, (row) => onHover(this.keyOf(row))));
    if (this.leaderLabel === undefined)
      return;
    this.subs.push(this.viewer.onAfterDrawScene.subscribe(() => this.drawEmphasized()));
  }

  /** The model of the frame's [row]; undefined off the rows. */
  keyOf(row: number): K | undefined {
    if (row < 0)
      return undefined;
    const label = this.model.get(row);
    return typeof label === 'string' ? this.keys.get(label) : undefined;
  }

  /** The curves of every model but [key] faded; all in their colours without one. With a leader [key]'s curve is the
   * emphasized one while given. */
  fade(key: K | undefined): void {
    const label = key === undefined ? undefined : this.labels.get(key);
    if (label === this.fadedFor)
      return;
    this.fadedFor = label;
    this.paint();
  }

  /** The models whose curves the frame's filter shows. */
  shownKeys(): K[] {
    const filter = this.frame.filter;
    return [...this.ranges].filter(([, [start, end]]) => {
      for (let i = start; i < end; i++) {
        if (filter.get(i))
          return true;
      }
      return false;
    }).map(([key]) => key);
  }

  /** The model whose curve alone keeps its colour ({@link fade}); undefined while every curve does. */
  unfadedKey(): K | undefined {
    return this.fadedFor === undefined ? undefined : this.keys.get(this.fadedFor);
  }

  /** The model whose curve is emphasized: the chart's hover ({@link fade}), else the grid's ({@link showOnly}), else
   * the leader; undefined without a leader. */
  emphasizedKey(): K | undefined {
    const label = this.emphasized();
    return this.leaderLabel === undefined || label === undefined ? undefined : this.keys.get(label);
  }

  /** The label of the curve drawn emphasized: the chart's hover, else the grid's, else the leader's. */
  private emphasized(): string | undefined {
    return this.fadedFor ?? this.shownFor ?? this.leaderLabel;
  }

  /** The frame filtered to [key]'s curve; every curve without one; never the anchor rows. With a leader [key]'s curve
   * is the emphasized one while given. */
  showOnly(key: K | undefined): void {
    const range = key === undefined ? undefined : this.ranges.get(key);
    const filter = this.frame.filter;
    const rows = this.curveRows;
    if (range !== undefined)
      filter.init((i) => i >= range[0] && i < range[1]);
    else if (filter.trueCount !== Math.min(rows, filter.length))
      filter.init((i) => i < rows);
    this.shownFor = key === undefined ? undefined : this.labels.get(key);
  }

  /** The categories' colours: every curve in its colour, or all but the chart-hovered one {@link faded}. Set only
   * when they change. */
  private paint(): void {
    const colors = Object.fromEntries([...this.colors].map(([l, c]) =>
      [l, this.fadedFor === undefined || l === this.fadedFor ? c : CurvesChart.faded(c)]));
    const key = JSON.stringify(colors);
    if (key === this.paintedKey)
      return;
    this.paintedKey = key;
    this.model.meta.colors.setCategorical(colors);
  }

  /** The emphasized curve stroked again in its colour at {@link EMPHASIZED_WIDTH} over the scene, by the viewer's
   * filter, inside the plot's box: the plot draws every series at one width ({@link THIN_WIDTH}). A point (one row)
   * is left as drawn: its marker is already over every line. */
  private drawEmphasized(): void {
    const label = this.emphasized();
    const key = label === undefined ? undefined : this.keys.get(label);
    const range = key === undefined ? undefined : this.ranges.get(key);
    const color = label === undefined ? undefined : this.colors.get(label);
    const g = this.viewer.canvas.getContext('2d');
    if (range === undefined || color === undefined || g === null || range[1] - range[0] < 2)
      return;
    const filter = this.viewer.filter;
    const box = this.viewer.viewBox;
    g.save();
    g.beginPath();
    g.rect(box.x, box.y, box.width, box.height);
    g.clip();
    g.beginPath();
    g.lineWidth = EMPHASIZED_WIDTH;
    g.strokeStyle = DG.Color.toRgb(color);
    let isStarted = false;
    for (let i = range[0]; i < range[1]; i++) {
      if (!filter.get(i))
        continue;
      const p = this.viewer.worldToScreen(this.xs[i], this.ys[i]);
      if (isStarted)
        g.lineTo(p.x, p.y);
      else
        g.moveTo(p.x, p.y);
      isStarted = true;
    }
    g.stroke();
    g.restore();
  }

  /** [color] mixed with white, {@link FADED} of it, opaque: the plot draws dots opaque and overlapping translucent
   * points add up to the full colour, so a fade by alpha would not show on a dense curve. */
  static faded(color: number): number {
    const mix = (v: number) => Math.round(v * FADED + 255 * (1 - FADED));
    return DG.Color.argb(255, mix(DG.Color.r(color)), mix(DG.Color.g(color)), mix(DG.Color.b(color)));
  }

  /** `<name> (<metric> <value>)`, the value to three decimals, `—` without one: a curve's label. */
  static curveLabel(name: string, metric: string, value: number | undefined): string {
    return `${name} (${metric} ${value === undefined ? '—' : value.toFixed(3)})`;
  }

  /** Ends the subscriptions and closes the plot. */
  detach(): void {
    for (const sub of this.subs.splice(0))
      sub.unsubscribe();
    this.viewer.detach();
  }

  /** The mean model's REC curve as dashed grey formula-line segments over about {@link MEAN_SEGMENTS} of the shared
   * tolerances; only the segment at {@link MEAN_LABEL_AT} of the X range carries the `Mean model` label (a blank title
   * draws none). */
  static addMeanModel(frame: DG.DataFrame, tolerances: Float64Array, shares: Float64Array): void {
    const last = tolerances.length - 1;
    const color = DG.Color.toHtml(DG.Color.gray);
    const steps = Math.min(MEAN_SEGMENTS, last);
    const labelX = tolerances[0] + MEAN_LABEL_AT * (tolerances[last] - tolerances[0]);
    let isLabelled = false;
    for (let s = 0; s < steps; s++) {
      const [a, b] = [Math.round(s * last / steps), Math.round((s + 1) * last / steps)];
      const [x0, x1, y0, y1] = [tolerances[a], tolerances[b], 100 * shares[a], 100 * shares[b]];
      if (x1 <= x0)
        continue;
      const slope = (y1 - y0) / (x1 - x0);
      const isLabel: boolean = !isLabelled && x1 >= labelX;
      isLabelled ||= isLabel;
      frame.meta.formulaLines.addLine({title: isLabel ? MEAN_MODEL : ' ', color, width: 1, style: 'dashed',
        min: x0, max: x1, showOnTooltip: false,
        formula: `\${${WITHIN}} = ${y0.toFixed(6)} + ${slope.toFixed(9)} * (\${${TOLERANCE}} - ${x0.toFixed(9)})`});
    }
  }

  /** The frame of ROC curves, a row per point (`Model`, FPR, Recall, Threshold, `Order` in row order, then [extra]),
   * with the dashed non-informative baseline. */
  static rocFrame(labels: string[], fpr: number[], tpr: number[], thresholds: (number | null)[],
    extra: DG.Column[] = []): DG.DataFrame {
    const frame = DG.DataFrame.fromColumns([textColumn(MODEL, labels), numberColumn(FPR, fpr),
      numberColumn(RECALL, tpr), numberColumn(THRESHOLD, thresholds),
      intColumn(ORDER, Array.from({length: labels.length}, (_, i) => i)), ...extra]);
    frame.meta.formulaLines.addLine({title: BASELINE, formula: `\${${RECALL}} = \${${FPR}}`, width: 1,
      style: 'dashed', min: 0, max: 1});
    return frame;
  }

  /** The frame of REC curves, one per [labels] entry over the shared [tolerances] with its [shares] in percent (and
   * [atTolerance], a text per tolerance, as {@link AT_TOLERANCE} when given), then two anchor rows, (0, 0) and (the
   * axis end, 100), that make the columns' ranges, and so the axes, 0-100 without a custom range (filtered out for
   * good, they are never drawn or hovered and add no legend entry: the first label); the mean model's segments
   * ({@link addMeanModel}) with [meanShares]. */
  static recFrame(labels: string[], tolerances: Float64Array, shares: Float64Array[], meanShares?: Float64Array,
    atTolerance?: string[]): DG.DataFrame {
    const n = tolerances.length;
    const frame = DG.DataFrame.fromColumns([
      textColumn(MODEL, [...labels.flatMap((l) => Array<string>(n).fill(l)), labels[0], labels[0]]),
      numberColumn(TOLERANCE, [...labels.flatMap(() => Array.from(tolerances)), 0, tolerances[n - 1] ?? 0]),
      numberColumn(WITHIN, [...shares.flatMap((s) => Array.from(s, (v) => 100 * v)), 0, 100]),
      ...(atTolerance === undefined ? [] :
        [textColumn(AT_TOLERANCE, [...labels.flatMap(() => atTolerance), '', ''])]),
      intColumn(ORDER, Array.from({length: labels.length * n + 2}, (_, i) => i)),
    ]);
    if (meanShares !== undefined)
      CurvesChart.addMeanModel(frame, tolerances, meanShares);
    return frame;
  }
}

/** The platform's blue-white-red linear scheme (the correlation plot's and the grid's default), red the best. */
function schemeOf(isLowerBetter: boolean): number[] {
  const scheme = [DG.Color.blue, DG.Color.white, DG.Color.red];
  return isLowerBetter ? scheme.reverse() : scheme;
}

/** `Colours: <min> (blue) - <max> (red), red is better.`, the ends swapped for a lower-is-better metric. */
function scaleNote(min: number, max: number, isLowerBetter: boolean): string {
  const [low, high] = isLowerBetter ? ['red', 'blue'] : ['blue', 'red'];
  return `Colours: ${min.toFixed(3)} (${low}) - ${max.toFixed(3)} (${high}), red is better.`;
}

/** The heat map of a metric split by class: a row per [rows] entry (`Method`, its label, then the [extra] column when
 * given), a column per class by rows, most first, of the cell metric on one shared scale ({@link schemeOf}). A class
 * header says the metric, the class's rows (`n = <min>–<max>` when the models' counts differ) and the scale; a cell
 * tooltip the value, the correct rows and the class most often confused with. */
export function heatMapFrame(rows: {label: string; breakdown: ClassBreakdown}[],
  extra?: {name: string; values: (number | null)[]}): HeatMap {
  const breakdowns = rows.map((r) => r.breakdown);
  const classes: {label: string; rows: number}[] = [];
  const seen = new Set<string>();
  for (const b of breakdowns) {
    for (const c of b.cells) {
      if (seen.has(c.label))
        continue;
      seen.add(c.label);
      classes.push({label: c.label, rows: c.rows});
    }
  }
  classes.sort((a, b) => b.rows - a.rows);
  const cellMetric = breakdowns[0]?.cellMetric ?? 'sensitivity';
  const isLowerBetter = directionOf(cellMetric) === -1;
  const cellMaps = breakdowns.map((b) => {
    const cells = new Map<string, ClassCell>();
    for (const c of b.cells) {
      if (!cells.has(c.label))
        cells.set(c.label, c);
    }
    return cells;
  });
  const cellOf = (row: number, label: string) => cellMaps[row]?.get(label);
  const values = breakdowns.flatMap((b) => b.cells.map((c) => c.value)).filter((v): v is number => v !== undefined);
  const [min, max] = values.length === 0 ? [0, 1] : [Math.min(...values), Math.max(...values)];
  const columnName = (label: string) => label === extra?.name || label === METHOD ? `${label} ` : label;
  const classColumns = classes.map(({label}) => {
    const col = numberColumn(columnName(label), rows.map((_, i) => cellOf(i, label)?.value ?? null));
    col.meta.colors.setLinear(schemeOf(isLowerBetter), {min, max});
    return col;
  });
  const frame = DG.DataFrame.fromColumns([textColumn(METHOD, rows.map((r) => r.label)),
    ...(extra === undefined ? [] : [numberColumn(extra.name, extra.values)]), ...classColumns]);
  const cellLabel = cellLabelOf(cellMetric);
  const scale = scaleNote(min, max, isLowerBetter);
  const headers: NonNullable<GridTooltips['headers']> = {};
  const cells: NonNullable<GridTooltips['cells']> = {};
  for (const {label} of classes) {
    const n = cellMaps.flatMap((m) => m.get(label)?.rows ?? []);
    const [low, high] = [Math.min(...n), Math.max(...n)];
    headers[columnName(label)] = `${cellLabel} of ${label} (n = ${low === high ? low : `${low}–${high}`}). ${scale}`;
    cells[columnName(label)] = (row) => {
      const cell = cellOf(row, label);
      if (cell?.value === undefined)
        return `${label}: no value`;
      const confused = cell.confusedWith === undefined ? '' :
        `; most often confused with ${cell.confusedWith.label} (${cell.confusedWith.rows})`;
      return `${cellLabel} ${cell.value.toFixed(3)}: ${cell.correct} of ${cell.rows} correct${confused}`;
    };
  }
  return {frame, tooltips: {headers, cells}};
}

/** [grid]'s column [name] as wide as its header's words, split over two lines when that narrows it, or its values,
 * whichever is wider, plus the platform's header padding; a two-line header makes the header row two lines tall. */
export function narrowHeader(grid: DG.Grid, name: string): void {
  const column = grid.columns.byName(name);
  measureContext ??= ui.canvas().getContext('2d');
  const context = measureContext;
  if (column === null || context === null)
    return;
  const widthOf = (text: string, font: string) => {
    context.font = font;
    return context.measureText(text).width;
  };
  const headerWidth = (text: string) => widthOf(text, grid.props.colHeaderFont);
  const words = name.split(' ');
  const twoLines = Math.min(...words.slice(1).map((_, k) => Math.max(headerWidth(words.slice(0, k + 1).join(' ')),
    headerWidth(words.slice(k + 1).join(' ')))));
  const oneLine = headerWidth(name);
  const isTwoLines = twoLines < oneLine;
  const col = grid.dataFrame.getCol(name);
  const raw = col.getRawData();
  const values = Math.max(...Array.from({length: col.length}, (_, i) =>
    widthOf(col.isNone(i) ? '' : raw[i].toFixed(3), grid.props.defaultCellFont)));
  column.width = Math.ceil(Math.max(isTwoLines ? twoLines : oneLine, values) + HEADER_PADDING);
  if (isTwoLines)
    grid.props.colHeaderHeight = 2 * HEADER_LINE_HEIGHT;
}
