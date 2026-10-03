import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {SEMTYPE, DEFAULT_FC_THRESHOLD, DEFAULT_P_THRESHOLD, DE_COLUMNS} from '../utils/proteomics-types';
import {floatRaws} from '../utils/raw-buffers';
import {applyStoreyQValues, FDR_METHOD_TAG} from './fdr';
import {ChoiceInput, NumberInput, Form, computed} from '@datagrok-libraries/u2';
import {columnInput} from '@datagrok-libraries/u2/src/dg';
import {showU2Dialog} from '../utils/u2-dialog';
import '../../css/proteomics.css';
import {callRScript} from '../utils/r-scripts';
import {getGroups} from './experiment-setup';
import {lmFit, eBayes, topTable} from '../stats/limma';

/** Guard for menu/dialog handlers that need DE results. Returns true if DE has been
 *  run on `df`; otherwise warns the user via `grok.shell.warning` and returns false.
 *  Each caller passes its own warning text so existing user-visible copy is preserved.
 *  Use as: `if (!requireDifferentialExpression(df, '...')) return;` */
export function requireDifferentialExpression(df: DG.DataFrame, message: string): boolean {
  if (df.getTag('proteomics.de_complete') === 'true')
    return true;
  grok.shell.warning(message);
  return false;
}

/** Removes any previous DE result columns so a re-run (after Set Log2 Scale
 * cleared `proteomics.de_complete`, or a deliberate redo) adds fresh ones
 * instead of throwing on a duplicate column name. */
export function removeDEResultColumns(df: DG.DataFrame): void {
  for (const name of Object.values(DE_COLUMNS))
    if (df.columns.contains(name)) df.columns.remove(name);
}

/** Runs limma (lmFit + eBayes, in the browser) on group2 (numerator) vs group1
 *  (denominator). Adds log2FC, p-value, adj.p-value (BH) and significant columns
 *  to the DataFrame in-place and tags it `proteomics.de_method = limma`.
 *  Proteins missing a whole group stay untested (null statistics). */
export function runDifferentialExpression(
  df: DG.DataFrame,
  group1Cols: string[],
  group2Cols: string[],
  group1Name: string,
  group2Name: string,
  fcThreshold: number = DEFAULT_FC_THRESHOLD,
  pThreshold: number = DEFAULT_P_THRESHOLD,
): {tested: number; untestable: number} {
  const nRows = df.rowCount;
  const cols = [...group1Cols, ...group2Cols].map((n) => df.columns.byName(n));
  const raws = floatRaws(cols);
  const nSamples = cols.length;
  const expr = new Float64Array(nRows * nSamples);
  for (let s = 0; s < nSamples; s++) {
    const raw = raws[s];
    for (let i = 0; i < nRows; i++) {
      const v = raw[i];
      expr[i * nSamples + s] = v === DG.FLOAT_NULL ? NaN : v;
    }
  }
  const design = cols.map((_, s) => [1, s < group1Cols.length ? 0 : 1]);
  const fit = eBayes(lmFit(expr, nSamples, design));
  const tt = topTable(fit, 1);

  const fcArr = new Float32Array(nRows);
  const pArr = new Float32Array(nRows);
  const adjArr = new Float32Array(nRows);
  let tested = 0;
  for (let i = 0; i < nRows; i++) {
    const fc = tt.logFC[i];
    fcArr[i] = Number.isFinite(fc) ? fc : DG.FLOAT_NULL;
    const testable = Number.isFinite(tt.pValue[i]);
    pArr[i] = testable ? tt.pValue[i] : DG.FLOAT_NULL;
    adjArr[i] = testable ? tt.adjPValue[i] : DG.FLOAT_NULL;
    if (testable) tested++;
  }

  removeDEResultColumns(df);
  const log2fcCol = df.columns.addNewFloat(DE_COLUMNS.LOG2FC);
  const pValCol = df.columns.addNewFloat(DE_COLUMNS.P_VALUE);
  const adjPValCol = df.columns.addNewFloat(DE_COLUMNS.ADJ_P_VALUE);
  log2fcCol.init((i) => fcArr[i]);
  pValCol.init((i) => pArr[i]);
  adjPValCol.init((i) => adjArr[i]);

  const sigCol = df.columns.addNewBool(DE_COLUMNS.SIGNIFICANT);
  sigCol.init((i) => {
    const adjP = adjArr[i];
    const fc = fcArr[i];
    if (adjP === DG.FLOAT_NULL || fc === DG.FLOAT_NULL) return false;
    return Math.abs(fc) >= fcThreshold && adjP <= pThreshold;
  });

  log2fcCol.semType = SEMTYPE.LOG2FC;
  pValCol.semType = SEMTYPE.P_VALUE;
  adjPValCol.semType = SEMTYPE.P_VALUE;

  df.setTag('proteomics.de_complete', 'true');
  df.setTag('proteomics.de_method', 'limma');
  df.fireValuesChanged();

  return {tested, untestable: nRows - tested};
}

/** Build a clean expression dataframe with simple column names (s1, s2, ...)
 *  to avoid encoding issues with special characters in column names.
 *  Bulk-copies via getRawData/fromFloat32Array — per-row set() crosses the JS/native
 *  bridge once per cell and stalls the main thread on real-size frames (see
 *  feedback_dg_column_bulk_init memory note). */
function buildExpressionDf(
  df: DG.DataFrame, group1Cols: string[], group2Cols: string[],
): DG.DataFrame {
  const allCols = [...group1Cols, ...group2Cols];
  const cols: DG.Column[] = [];
  for (let i = 0; i < allCols.length; i++) {
    const src = df.columns.byName(allCols[i]);
    // getRawData returns the underlying Float32/Float64Array; nulls are already
    // encoded as DG.FLOAT_NULL, so a straight copy preserves missingness.
    const raw = src.getRawData();
    const buf = new Float32Array(raw.length);
    buf.set(raw);
    cols.push(DG.Column.fromFloat32Array(`s${i + 1}`, buf));
  }
  return DG.DataFrame.fromColumns(cols);
}

/** Copy log2FC / p.value / adj.p.value / significant columns from an R-script
 *  result frame into `df` as new columns, returning the count of TRUE
 *  significant rows.
 *
 *  Alignment is by the result's `row` column (1-based input index emitted by
 *  the R scripts), NOT by row position. This is load-bearing: DEqMS's
 *  `outputResult()` returns rows sorted by significance, so a positional copy
 *  silently assigns every protein another protein's statistics. When `row` is
 *  absent (defensive fallback for any R output that doesn't emit it) the copy
 *  degrades to positional.
 *
 *  R serialization sometimes flattens booleans to 0/1 or "TRUE"/"FALSE"
 *  strings — the truthiness check covers all three forms. */
export function copyDEResultsToFrame(df: DG.DataFrame, result: DG.DataFrame): number {
  const nRows = df.rowCount;
  const m = result.rowCount;

  const fcRaw = result.columns.byName('log2FC').getRawData() as Float32Array | Float64Array;
  const pRaw = result.columns.byName('p.value').getRawData() as Float32Array | Float64Array;
  const aRaw = result.columns.byName('adj.p.value').getRawData() as Float32Array | Float64Array;
  const rSig = result.columns.byName('significant');

  // result row j -> df row index. With the `row` key, realign by input index
  // (1-based); without it, identity (positional) as a defensive fallback.
  const rowCol = result.col('row');
  const target = new Int32Array(m);
  if (rowCol) {
    const rowRaw = rowCol.getRawData();
    for (let j = 0; j < m; j++) target[j] = (rowRaw[j] | 0) - 1;
  } else
    for (let j = 0; j < m; j++) target[j] = j;


  // Pre-fill with FLOAT_NULL so any df row the result doesn't cover stays null
  // rather than a spurious 0 (positional copy used to assume full coverage).
  const log2fcBuf = new Float32Array(nRows); log2fcBuf.fill(DG.FLOAT_NULL);
  const pBuf = new Float32Array(nRows); pBuf.fill(DG.FLOAT_NULL);
  const aBuf = new Float32Array(nRows); aBuf.fill(DG.FLOAT_NULL);
  const sigArr = new Uint8Array(nRows);
  let sigCount = 0;

  // R returns `significant` as a bool column; read it in one pass instead of
  // one native get() per result row. Bool raw data is a bit-packed Uint32Array.
  const sigIsTrue: (j: number) => boolean = (() => {
    if (rSig.type === DG.COLUMN_TYPE.BOOL) {
      const bits = rSig.getRawData() as unknown as Uint32Array;
      return (j: number) => ((bits[j >>> 5] >>> (j & 31)) & 1) === 1;
    }
    if (rSig.type === DG.COLUMN_TYPE.STRING) {
      const cats = rSig.categories;
      const idx = rSig.getRawData() as Int32Array;
      return (j: number) => {const c = cats[idx[j]]; return c === 'TRUE' || c === '1' || c === 'true';};
    }
    const nums = rSig.getRawData();
    return (j: number) => nums[j] === 1;
  })();

  for (let j = 0; j < m; j++) {
    const t = target[j];
    if (t < 0 || t >= nRows) continue;
    log2fcBuf[t] = fcRaw[j];
    pBuf[t] = pRaw[j];
    aBuf[t] = aRaw[j];
    if (sigIsTrue(j)) {
      sigArr[t] = 1;
      sigCount++;
    }
  }

  removeDEResultColumns(df);
  const log2fcCol = DG.Column.fromFloat32Array(DE_COLUMNS.LOG2FC, log2fcBuf);
  const pValCol = DG.Column.fromFloat32Array(DE_COLUMNS.P_VALUE, pBuf);
  const adjPValCol = DG.Column.fromFloat32Array(DE_COLUMNS.ADJ_P_VALUE, aBuf);
  const sigCol = df.columns.addNewBool(DE_COLUMNS.SIGNIFICANT);
  sigCol.init((i) => sigArr[i] === 1);

  log2fcCol.semType = SEMTYPE.LOG2FC;
  pValCol.semType = SEMTYPE.P_VALUE;
  adjPValCol.semType = SEMTYPE.P_VALUE;

  df.columns.add(log2fcCol);
  df.columns.add(pValCol);
  df.columns.add(adjPValCol);

  return sigCount;
}

/** Run DEqMS peptide-count-weighted differential expression via server-side R script.
 *  Returns the number of significant proteins found. */
async function runDeqmsDE(
  df: DG.DataFrame,
  group1Cols: string[],
  group2Cols: string[],
  peptideCountCol: DG.Column,
  fcThreshold: number,
  pThreshold: number,
): Promise<number> {
  const exprDf = buildExpressionDf(df, group1Cols, group2Cols);

  // Build single-column peptide count DataFrame
  const peptideDf = DG.DataFrame.create(df.rowCount);
  const countCol = peptideDf.columns.addNewInt('count');
  const pcRaw = floatRaws([peptideCountCol])[0];
  countCol.init((r) => pcRaw[r] === DG.FLOAT_NULL ? 1 : Math.max(1, Math.round(pcRaw[r])));

  const result: DG.DataFrame = await callRScript<DG.DataFrame>('Proteomics:DeqmsDE', {
    exprDf: exprDf,
    nGroup1: group1Cols.length,
    peptideDf: peptideDf,
    fcThreshold: fcThreshold,
    pThreshold: pThreshold,
  });

  const sigCount = copyDEResultsToFrame(df, result);

  df.setTag('proteomics.de_complete', 'true');
  df.setTag('proteomics.de_method', 'deqms');
  df.fireValuesChanged();

  return sigCount;
}

/**
 * R3/D-09: the DE dialog's default Comparison. Returns the declared/intended
 * contrast `${g1} vs ${g2}` — group1 is the parser's first condition, which is
 * Spectronaut's declared Numerator (13-WAVE0-FINDINGS.md A3). The OK-handler's
 * `value === pairs[1]` index logic maps this string to numerator = group1.
 * Previously the default was the alphabetical `pairs[0]` (`${g2} vs ${g1}`),
 * the reverse of the declared contrast — the documented mirror defect
 * (memory project_proteomics_spectronaut_de_direction_default). The dropdown
 * still offers both orientations; only this default changed (direction-only).
 */
export function getDefaultComparison(g1Name: string, g2Name: string): string {
  return `${g1Name} vs ${g2Name}`;
}

const FDR_BH = 'Benjamini–Hochberg';
const FDR_STOREY = 'Storey q-value';

/** Show differential expression dialog with prerequisite checks.
 *  @param onComplete Optional callback invoked after DE completes successfully. */
export function showDEDialog(df: DG.DataFrame, onComplete?: () => void): void {
  const groups = getGroups(df);
  if (!groups) {
    grok.shell.warning('Please annotate experimental groups first (Proteomics | Annotate Experiment)');
    return;
  }

  if (df.getTag('proteomics.de_complete') === 'true') {
    grok.shell.warning('Differential expression already performed');
    return;
  }

  const g1 = groups.group1;
  const g2 = groups.group2;

  const infoText = ui.divText(
    `Group 1: ${g1.name} (${g1.columns.length} samples), ` +
    `Group 2: ${g2.name} (${g2.columns.length} samples)`,
  );

  // Comparison direction picker
  const pairs = [`${g2.name} vs ${g1.name}`, `${g1.name} vs ${g2.name}`];
  const comparisonInput = new ChoiceInput({
    label: 'Comparison',
    value: getDefaultComparison(g1.name, g2.name), // D-09: declared contrast, not pairs[0]
    items: pairs,
    nullable: false,
  });

  // Dynamic hint text for FC interpretation. Derive direction from pairs index
  // (not string-splitting) so group names containing " vs " stay intact.
  const hint = computed(() => {
    const isReversed = comparisonInput.value.value === pairs[1];
    const numerator = isReversed ? g1.name : g2.name;
    const denominator = isReversed ? g2.name : g1.name;
    return `Positive log2FC = higher in ${numerator}, Negative log2FC = higher in ${denominator}`;
  });
  const hintDiv = ui.div([], 'proteomics-de-hint');

  const methodInput = new ChoiceInput({
    label: 'Method',
    value: 'limma',
    items: ['limma', 'DEqMS'],
    nullable: false,
    tooltipText: 'limma: empirical-Bayes moderated t-test, runs in the browser; ' +
      'DEqMS: peptide-count-weighted variance, needs the server R environment',
  });

  // Find default peptide count column
  const defaultPeptideCol = df.columns.toList().find((c) =>
    c.name === 'Unique peptides' || c.name === 'Peptides',
  ) ?? undefined;

  const peptideColInput = columnInput('Peptide count column', df,
    {filter: (col: DG.Column) => col.type === DG.COLUMN_TYPE.INT || col.type === DG.COLUMN_TYPE.FLOAT});
  peptideColInput.value.value = defaultPeptideCol?.name ?? null;
  peptideColInput.tooltipText = 'Column with peptide/spectra counts per protein';

  const fcInput = new NumberInput({label: '|log2FC| threshold', value: DEFAULT_FC_THRESHOLD,
    tooltipText: 'Minimum absolute fold change for significance'});
  const pInput = new NumberInput({label: 'Adj. p-value threshold', value: DEFAULT_P_THRESHOLD,
    tooltipText: 'Maximum adjusted p-value for significance'});

  const fdrInput = new ChoiceInput({
    label: 'FDR method',
    value: FDR_BH, items: [FDR_BH, FDR_STOREY], nullable: false,
    tooltipText: 'How raw p-values become adjusted ones. Storey estimates the share of ' +
      'true nulls (pi0) and scales Benjamini–Hochberg by it: less conservative when many ' +
      'proteins change. Applies to every method above.',
  });

  const form = new Form()
    .add(comparisonInput).addElement(hintDiv)
    .add(methodInput).add(peptideColInput)
    .add(fcInput).add(pInput).add(fdrInput);
  // The peptide count picker matters only to DEqMS.
  form.effect(() => {
    peptideColInput.root.style.display = methodInput.value.value === 'DEqMS' ? '' : 'none';
    hintDiv.textContent = hint.value;
  });

  showU2Dialog('Differential Expression', 'differentialExpression', form, async () => {
    const fc = fcInput.value.peek() ?? DEFAULT_FC_THRESHOLD;
    const p = pInput.value.peek() ?? DEFAULT_P_THRESHOLD;
    const method = methodInput.value.peek();

    // Determine numerator/denominator from pairs index, not string-splitting,
    // so group names containing " vs " don't break the comparison.
    const reversed = comparisonInput.value.peek() === pairs[1];
    const numeratorCols = reversed ? g1.columns : g2.columns;
    const denominatorCols = reversed ? g2.columns : g1.columns;
    const numeratorName = reversed ? g1.name : g2.name;
    const denominatorName = reversed ? g2.name : g1.name;

    const pi = DG.TaskBarProgressIndicator.create(`Running ${method} analysis...`);

    try {
      const runLimma = (): void => {
        const result = runDifferentialExpression(
          df, denominatorCols, numeratorCols, denominatorName, numeratorName, fc, p,
        );
        grok.shell.info(
          `DE complete (limma): ${result.tested} proteins tested, ${result.untestable} untestable`,
        );
      };
      if (method === 'DEqMS') {
        const pepName = peptideColInput.value.peek();
        const pepCol = pepName ? df.col(pepName) : null;
        if (!pepCol) {
          grok.shell.error('Please select a peptide count column for DEqMS');
          return;
        }
        try {
          const sigCount = await runDeqmsDE(df, denominatorCols, numeratorCols, pepCol, fc, p);
          grok.shell.info(`DE complete (DEqMS): ${sigCount} significant proteins`);
        } catch (deqmsErr: any) {
          console.warn('DEqMS failed, using limma:', deqmsErr);
          grok.shell.warning('R environment unavailable — DEqMS skipped, using limma');
          runLimma();
        }
      } else
        runLimma();
      if (df.getTag('proteomics.de_complete') === 'true') {
        if (fdrInput.value.peek() === FDR_STOREY) {
          const pi0 = applyStoreyQValues(df, fc, p);
          grok.shell.info(`Adjusted p-values are Storey q-values (pi0 = ${pi0.toFixed(2)})`);
        } else
          df.setTag(FDR_METHOD_TAG, 'BH');
      }
    } catch (e: any) {
      grok.shell.error(`Differential expression failed: ${e.message ?? e}`);
      return;
    } finally {
      pi.close();
    }

    if (onComplete)
      onComplete();
  }, [infoText]);
}
