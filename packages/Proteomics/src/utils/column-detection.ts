import * as DG from 'datagrok-api/dg';
import {SEMTYPE, ADJUSTED_P_NAME_HINTS} from './proteomics-types';

/** Finds a column by semantic type, falling back to column name heuristics.
 * Lowercases each hint so callers passing mixed-case strings still match. */
export function findColumn(df: DG.DataFrame, semType: string, nameHints: string[]): DG.Column | null {
  const bySemType = df.columns.toList().find((c) => c.semType === semType);
  if (bySemType)
    return bySemType;

  for (const hint of nameHints) {
    const hintLower = hint.toLowerCase();
    const byName = df.columns.toList().find((c) => c.name.toLowerCase().includes(hintLower));
    if (byName)
      return byName;
  }
  return null;
}

/** Finds the ADJUSTED p-value column (adj.p-value / q-value / FDR) by name.
 * Both the raw and the adjusted p-value carry `SEMTYPE.P_VALUE`, so a semType
 * lookup cannot tell them apart — it returned whichever column came first, and
 * every DE writer adds `p-value` before `adj.p-value`. Name-first is the only
 * reliable way to pick the multiple-testing-corrected column. */
export function findAdjustedPValueColumn(df: DG.DataFrame): DG.Column | null {
  const cols = df.columns.toList();
  for (const hint of ADJUSTED_P_NAME_HINTS) {
    const byName = cols.find((c) => c.name.toLowerCase().includes(hint));
    if (byName) return byName;
  }
  return null;
}

/** Finds common proteomics columns in a dataframe.
 *
 * `pValue` is the SIGNIFICANCE column the pipeline gates on: the adjusted
 * p-value when one exists, else the first p-value-typed column. Every consumer
 * (enrichment, export, dialogs labelled "Adj. p-value threshold") treats it as
 * adjusted, so resolving it adjusted-first keeps them honest on frames that
 * carry both. `rawPValue` is the uncorrected column when it can be told apart. */
export function findProteomicsColumns(df: DG.DataFrame) {
  const adjPValue = findAdjustedPValueColumn(df);
  const anyPValue = findColumn(df, SEMTYPE.P_VALUE, ['p-value', 'pvalue', 'adj.p', 'fdr', 'q-value']);
  const rawPValue = anyPValue && anyPValue.name !== adjPValue?.name ? anyPValue : null;
  return {
    proteinId: findColumn(df, SEMTYPE.PROTEIN_ID, ['protein id', 'majority protein id', 'accession', 'uniprot']),
    geneName: findColumn(df, SEMTYPE.GENE_SYMBOL, ['gene name', 'gene symbol']),
    log2fc: findColumn(df, SEMTYPE.LOG2FC, ['log2fc', 'log2 fold', 'logfc']),
    pValue: adjPValue ?? anyPValue,
    adjPValue,
    rawPValue,
  };
}
