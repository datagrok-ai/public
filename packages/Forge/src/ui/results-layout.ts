import * as DG from 'datagrok-api/dg';
import {classesOf} from '../metrics/metrics';

export type ResultKind = 'binary' | 'multiclass' | 'regression';
export type PanelKey = 'predictedVsActual' | 'rocCurve' | 'prCurve' | 'perClass' | 'metrics' | 'confusions' |
  'residuals' | 'distributions' | 'insights' | 'wrongPredictions' | 'statistics' | 'features' | 'correlation' |
  'classBalance' | `visualize:${number}` | 'comparisonChart' | 'comparisonMetrics';

export interface ResultsRow {
  height: number;
  panels: PanelKey[];
  /** The panels' initial shares of the row's width, one per panel. */
  weights: number[];
}

/** The initial heights of rows 1-3, in px. */
const ROW_HEIGHTS = [350, 350, 450] as const;
const VISUALIZE_ROW_HEIGHT = 350;
const WRONG_ROW_HEIGHT = 300;
const VISUALIZE_PER_ROW = 3;

type Template = [PanelKey, number][];

/** The kind of the results of a model of [target]: a numerical target's, or a classifier's by its number of classes. */
export function resultKindOf(target: DG.Column): ResultKind {
  return target.matches(DG.COLUMN_TYPE_FILTER.NUMERICAL_NO_DATE_TIME) ? 'regression' :
    classesOf(target).length === 2 ? 'binary' : 'multiclass';
}

const TEMPLATES: {[kind in ResultKind]: Template[]} = {
  binary: [[['predictedVsActual', 1], ['rocCurve', 1], ['prCurve', 1]],
    [['insights', 1], ['confusions', 1.5], ['metrics', 1.5]],
    [['features', 1], ['correlation', 1], ['classBalance', 1]]],
  multiclass: [[['predictedVsActual', 1], ['confusions', 1], ['perClass', 1]],
    [['insights', 1], ['metrics', 1.5], ['classBalance', 1.5]],
    [['features', 1], ['correlation', 1]]],
  regression: [[['predictedVsActual', 1], ['residuals', 1], ['distributions', 1]],
    [['insights', 1], ['metrics', 1.5], ['statistics', 1.5]],
    [['features', 1], ['correlation', 1]]],
};

/** The comparison's rows: the chart and the insights at 3 : 1; the metrics grid alone. */
const COMPARISON: Template[] = [[['comparisonChart', 3], ['insights', 1]], [['comparisonMetrics', 1]]];
/** The rows' heights until {@link comparisonHeights} measures them. */
const COMPARISON_HEIGHTS = [400, 300] as const;
const MIN_CHART_ROW_HEIGHT = 400;
/** The vertical splitter's divider between the rows (`ui.splitV`). */
const DIVIDER_HEIGHT = 4;
export const INSIGHTS_MIN_WIDTH = 280;

/** The rows of panels of a comparison: {@link COMPARISON} at {@link COMPARISON_HEIGHTS}. */
export function comparisonLayout(): ResultsRow[] {
  return COMPARISON.map((template, i) => ({height: COMPARISON_HEIGHTS[i], panels: template.map(([key]) => key),
    weights: template.map(([, w]) => w)}));
}

/** The comparison's row heights: the metrics row as tall as its panel's content ([metrics]); the chart row as tall as
 * its own content ([content], given for the heat map) or else the rest of the [available] height under the heading, at
 * least {@link MIN_CHART_ROW_HEIGHT}. */
export function comparisonHeights(available: number, metrics: number, content?: number): [number, number] {
  const bottom = Math.ceil(metrics);
  return [content === undefined ? Math.max(MIN_CHART_ROW_HEIGHT, Math.floor(available - bottom - DIVIDER_HEIGHT)) :
    Math.ceil(content), bottom];
}

/** The rows of panels for [kind]: its template rows filtered to [available] (`metrics` and `insights` are always
 * available), an empty row dropped, then the [visualizeCount] method panels in rows of at most
 * {@link VISUALIZE_PER_ROW}, then **Wrong predictions** alone as the last row. */
export function resultsLayout(kind: ResultKind, available: ReadonlySet<PanelKey>, visualizeCount: number):
  ResultsRow[] {
  const templates = TEMPLATES[kind].map((template) =>
    template.filter(([key]) => key === 'metrics' || key === 'insights' || available.has(key)));
  const rows: ResultsRow[] = [];
  for (const [i, template] of templates.entries()) {
    if (template.length > 0)
      rows.push({height: ROW_HEIGHTS[i], panels: template.map(([key]) => key), weights: template.map(([, w]) => w)});
  }
  for (let start = 0; start < visualizeCount; start += VISUALIZE_PER_ROW) {
    const panels: PanelKey[] = [];
    for (let i = start; i < Math.min(start + VISUALIZE_PER_ROW, visualizeCount); i++)
      panels.push(`visualize:${i}`);
    rows.push({height: VISUALIZE_ROW_HEIGHT, panels, weights: panels.map(() => 1)});
  }
  if (available.has('wrongPredictions'))
    rows.push({height: WRONG_ROW_HEIGHT, panels: ['wrongPredictions'], weights: [1]});
  return rows;
}
