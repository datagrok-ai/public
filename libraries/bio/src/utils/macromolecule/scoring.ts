import * as DG from 'datagrok-api/dg';

import {sequenceChemSimilarity} from '../../monomer-works/monomer-utils';
import {ISeqSplitted} from '../../utils/macromolecule/types';
import {splitAlignedSequences} from '../splitter';
import {GAP_SYMBOL} from './consts';
import {ISeqHelper} from '../seq-helper';

export enum SCORE {
  IDENTITY = 'identity',
  SIMILARITY = 'similarity',
}

/** Performs transformations and sequence scoring.
 * @param {DG.DataFrame} table Table to attach results to.
 * @param {DG.Column<string>} col Sequences column to score. Must have Macromolecule semantic type.
 * @param {string} ref Reference sequence to score against.
 * @param {SCORE} scoring Scoring method.
 * @param {ISeqHelper} seqHelper Helper for sequence operations.
 * @returns {DG.Column<number>} Scores column. */
export async function calculateScores(
  table: DG.DataFrame, col: DG.Column<string>, ref: string, scoring: SCORE, seqHelper: ISeqHelper
): Promise<DG.Column<number>> {
  const splitSeqDf = splitAlignedSequences(col, seqHelper);
  const srcSh = seqHelper.getSeqHandler(col);
  const refCol = srcSh.getNewColumnFromList('ref', [ref]);
  const refUh = seqHelper.getSeqHandler(refCol);
  const refSplitted = refUh.getSplitted(0); // ref is at 0

  const scoresCol = scoring === SCORE.IDENTITY ? calculateIdentity(refSplitted, splitSeqDf) :
    scoring === SCORE.SIMILARITY ? await calculateSimilarity(refSplitted, splitSeqDf, seqHelper) : null;
  if (scoresCol == null)
    throw new Error(`In bio library: Unknown sequence scoring method: ${scoring}`);
  scoresCol.name = table.columns.getUnusedName(scoresCol.name);
  table.columns.add(scoresCol);
  return scoresCol;
}

/** Calculates identity scores as fraction of matching monomers on the same position. A position both sequences are
 * empty at (two gaps of an aligned column, or a position past a shorter row) is no identical residue: it is left out
 * of the count and of the length. A gap against a residue stays a difference, and two sequences with nothing to
 * compare score 0.
 * @param {ISeqSplitted} reference Splitted reference sequence.
 * @param {DG.DataFrame} positionsDf Table which only contains position columns with semantic type Monomer.
 * @returns {DG.Column<number>} Scores column. */
export function calculateIdentity(reference: ISeqSplitted, positionsDf: DG.DataFrame): DG.Column<number> {
  const numPositions = positionsDf.columns.length;
  const positionCols: Uint32Array[] = new Array(numPositions);
  /** Of each position column: the category of a gap of the notation and of an unset cell */
  const positionGapCategories: number[] = new Array(numPositions);
  const positionEmptyCategories: number[] = new Array(numPositions);
  const categoryIndexesTemplate: number[] = new Array(numPositions);
  const gapOriginal = reference.gapOriginal;

  for (let posIdx = 0; posIdx < numPositions; ++posIdx) {
    const posCol = positionsDf.columns.byIndex(posIdx);
    positionCols[posIdx] = posCol.getRawData() as Uint32Array;
    positionEmptyCategories[posIdx] = posCol.categories.indexOf('');
    positionGapCategories[posIdx] = gapOriginal === '' ? -1 : posCol.categories.indexOf(gapOriginal);
    const refM = posIdx < reference.length ? reference.getOriginal(posIdx) : GAP_SYMBOL;
    categoryIndexesTemplate[posIdx] = posCol.categories.indexOf(refM);
  }

  const refGaps: boolean[] = new Array(reference.length);
  for (let posIdx = 0; posIdx < reference.length; ++posIdx) refGaps[posIdx] = reference.isGap(posIdx);

  const identityScoresCol = DG.Column.float('Identity', positionsDf.rowCount);
  const identityScoresData = identityScoresCol.getRawData();
  for (let rowIndex = 0; rowIndex < positionsDf.rowCount; ++rowIndex) {
    let matchCount = 0;
    let comparedCount = 0;
    for (let posIdx = 0; posIdx < reference.length; ++posIdx) {
      const positionCol = positionCols[posIdx];
      const categoryIndex: number = positionCol ? positionCol[rowIndex] : -1;
      const seqEmpty = !positionCol || categoryIndex === positionEmptyCategories[posIdx] ||
        categoryIndex === positionGapCategories[posIdx];
      if (seqEmpty && refGaps[posIdx])
        continue;
      ++comparedCount;
      if (!seqEmpty && categoryIndex === categoryIndexesTemplate[posIdx])
        ++matchCount;
    }
    identityScoresData[rowIndex] = comparedCount > 0 ? matchCount / comparedCount : 0;
  }

  return identityScoresCol;
}

/** Calculates similarity scores as sum of monomer fingerprint similarities on the same position.
 * @param {ISeqSplitted} reference Splitted reference sequence.
 * @param {DG.DataFrame} positionsDf Table which only contains position columns with semantic type Monomer.
 * @return {DG.Column<number>} Scores column. */
export async function calculateSimilarity(
  reference: ISeqSplitted, positionsDf: DG.DataFrame, seqHelper: ISeqHelper
): Promise<DG.Column<number>> {
  const monomerColumns = positionsDf.columns.toList() as DG.Column<string>[];
  const scoresCol = await sequenceChemSimilarity(monomerColumns, reference, seqHelper);
  return scoresCol;
}
