import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {COLUMN_NAMES} from './parsers/constants';

/** Gray RGBA used for points with missing concentration data. */
const MISSING_VALUE_COLOR = 0xFF808080;

/** Light to dark blue: the platform's default scale is white in the middle, which hides a mid-range
 *  concentration's curve on the white plot. */
export const SENSORGRAM_COLOR_SCHEME = [0xFFA6C8E4, 0xFF4A90C8, 0xFF08306B];

/** Attaches a concentration-colored sensorgram scatter plot to a TableView.
 *  Falls back to coloring by Cycle when Concentration data is unavailable,
 *  partially populated, or all non-positive. Log color scaling is used only
 *  when every concentration is strictly positive -- a zero baseline (control
 *  well) or a Cycle fallback can't be represented on log. */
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

/** Decides what column to color the sensorgram by.
 *
 *  We walk the raw Float32 buffer instead of consulting `col.stats` because
 *  `stats.min`/`stats.max` return null and `stats.missingValueCount` returns 0
 *  for columns that were allocated empty and then filled by `mergeLayoutMetadata`
 *  -- the platform doesn't recompute stats on direct `col.set(...)` writes.
 *
 *  Any NaN cell forces the Cycle fallback: the scatter plot's color axis
 *  crashes with `NaN.toInt()` on missing color values even when
 *  `missingValueColor` is set, and a partial crash silently drops every
 *  downstream view that the same `openSensorgramViews` call wanted to open. */
function pickColorStrategy(
  concCol: DG.Column | null,
): {colorBy: string; useLogScale: boolean} {
  if (concCol === null)
    return {colorBy: COLUMN_NAMES.CYCLE, useLogScale: false};
  const raw = concCol.getRawData();
  let min = Infinity;
  for (let i = 0; i < raw.length; i++) {
    const v = raw[i];
    if (isNaN(v))
      return {colorBy: COLUMN_NAMES.CYCLE, useLogScale: false};
    if (v < min) min = v;
  }
  if (min === Infinity)
    return {colorBy: COLUMN_NAMES.CYCLE, useLogScale: false};
  return {colorBy: COLUMN_NAMES.CONCENTRATION, useLogScale: min > 0};
}
