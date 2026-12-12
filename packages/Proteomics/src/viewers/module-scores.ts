import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {addModuleScoresToPca, MODULE_SCORES_TAG, SAMPLE_TAG, moduleScoresName} from '../analysis/module-scores';
import {clusterRowOrder} from './heatmap';

/**
 * Pathway × sample activity heatmap on a score frame from `computeModuleScores`:
 * the term names and the sample columns (already in group order and named
 * `{group}: {sample}`), rows ordered by clustering the pathways' activity profiles.
 */
export function createModuleScoreHeatmap(scoreDf: DG.DataFrame): DG.Grid {
  const grid = scoreDf.plot.grid();
  const sampleCols = scoreDf.columns.toList().filter((c) => c.getTag(SAMPLE_TAG));
  const shown = new Set(['Term Name', ...sampleCols.map((c) => c.name)]);
  for (let i = 0; i < grid.columns.length; i++) {
    const gc = grid.columns.byIndex(i);
    if (gc) gc.visible = shown.has(gc.name);
  }
  const order = clusterRowOrder(sampleCols, scoreDf.rowCount);
  if (order) grid.setRowOrder(order);
  grid.props.isHeatmap = true;
  grid.props.isGrid = false;
  grid.setOptions({title: 'Pathway Activity'});
  return grid;
}

/** The open PCA sample frame of `proteinDf` (the one Visualize | PCA names after it). */
function findPcaFrame(proteinDf: DG.DataFrame): DG.DataFrame | undefined {
  return grok.shell.tables.find((t) => t.name === `PCA: ${proteinDf.name}` && t.col('SampleName') !== null);
}

/** Adds the latest open module scores of `proteinDf` to its new PCA frame, if there are any. */
export function addOpenModuleScoresToPca(proteinDf: DG.DataFrame, pcaDf: DG.DataFrame): void {
  const scoreDf = grok.shell.tables.filter((t) =>
    t.getTag(MODULE_SCORES_TAG) && t.name === moduleScoresName(proteinDf)).pop();
  if (scoreDf) addModuleScoresToPca(pcaDf, scoreDf);
}

/**
 * Opens the score frame in its own table view (its rows are pathways, not proteins)
 * with the activity heatmap, and puts the scores on `proteinDf`'s open PCA frame so the
 * PCA can be colored by any pathway. A PCA opened later picks them up itself.
 */
export function openModuleScores(proteinDf: DG.DataFrame, scoreDf: DG.DataFrame): DG.TableView {
  const tv = grok.shell.addTableView(scoreDf);
  tv.addViewer(createModuleScoreHeatmap(scoreDf));
  const pcaDf = findPcaFrame(proteinDf);
  if (pcaDf) {
    addModuleScoresToPca(pcaDf, scoreDf);
    grok.shell.info(`Added ${scoreDf.rowCount} pathway scores to ${pcaDf.name}: color the PCA by any of them`);
  }
  return tv;
}
