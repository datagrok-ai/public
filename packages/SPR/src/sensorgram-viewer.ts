import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {COLUMN_NAMES} from './parsers/constants';

/** Gray RGBA used for points with missing concentration data. */
const MISSING_VALUE_COLOR = 0xFF808080;

/** Light to dark blue: the platform's default scale is white in the middle, which hides a mid-range
 *  concentration's curve on the white plot. */
export const SENSORGRAM_COLOR_SCHEME = [0xFFA6C8E4, 0xFF4A90C8, 0xFF08306B];

/** Attaches a concentration-colored sensorgram scatter plot to a TableView.
 *  Falls back to coloring by Cycle when no cycle has a concentration; the points of
 *  a cycle without one are gray. Log color scaling is used only when every known
 *  concentration is strictly positive -- a zero baseline (control well) or a Cycle
 *  fallback can't be represented on log. */
export function attachSensorgram(tv: DG.TableView): void {
  const concCol = tv.dataFrame.col(COLUMN_NAMES.CONCENTRATION);
  const {colorBy, useLogScale} = pickColorStrategy(concCol);
  tv.scatterPlot({
    colorColumnName: colorBy,
    colorAxisType: useLogScale ? 'logarithmic' : 'linear',
    linearColorScheme: SENSORGRAM_COLOR_SCHEME,
    missingValueColor: MISSING_VALUE_COLOR,
  });
}

/** Re-picks color column + scale on every scatter plot bound to this long DF.
 *  Called after a layout merge: Concentration was all-null when the scatter plot was
 *  originally attached, the strategy fell back to Cycle, but after `mergeLayoutMetadata`
 *  the platform auto-promotes Concentration to the color column without re-evaluating
 *  the scale -- leaving log scale active on data that now contains a zero baseline. */
export function reapplySensorgramColors(longDf: DG.DataFrame): void {
  const concCol = longDf.col(COLUMN_NAMES.CONCENTRATION);
  const {colorBy, useLogScale} = pickColorStrategy(concCol);
  for (const tv of grok.shell.tableViews) {
    if (tv.dataFrame !== longDf) continue;
    for (const v of tv.viewers) {
      if (v.type !== DG.VIEWER.SCATTER_PLOT) continue;
      v.setOptions({
        colorColumnName: colorBy,
        colorAxisType: useLogScale ? 'logarithmic' : 'linear',
        linearColorScheme: SENSORGRAM_COLOR_SCHEME,
        missingValueColor: MISSING_VALUE_COLOR,
      });
    }
  }
}

/** Decides what column to color the sensorgram by: Concentration when any cycle has one, else Cycle.
 *
 *  We walk the values instead of consulting `col.stats`, which the platform doesn't recompute on the
 *  direct `col.set(...)` writes of `mergeLayoutMetadata`. A missing value is the platform's null number,
 *  a tiny positive one in the raw buffer, so only `isNone` tells it from a concentration.
 *
 *  A NaN cell forces the Cycle fallback: the scatter plot's color axis crashes on it with `NaN.toInt()`
 *  even when `missingValueColor` is set, and drops every view `openSensorgramViews` opens after it. */
function pickColorStrategy(
  concCol: DG.Column | null,
): {colorBy: string; useLogScale: boolean} {
  const byCycle = {colorBy: COLUMN_NAMES.CYCLE, useLogScale: false};
  if (concCol === null)
    return byCycle;
  const raw = concCol.getRawData();
  let min = Infinity;
  for (let i = 0; i < concCol.length; i++) {
    if (isNaN(raw[i]))
      return byCycle;
    if (raw[i] < min && !concCol.isNone(i))
      min = raw[i];
  }
  return min === Infinity ? byCycle : {colorBy: COLUMN_NAMES.CONCENTRATION, useLogScale: min > 0};
}
