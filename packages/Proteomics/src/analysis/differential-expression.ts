import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {SEMTYPE, DEFAULT_FC_THRESHOLD, DEFAULT_P_THRESHOLD, DE_COLUMNS} from '../utils/proteomics-types';
import {floatRaws, setFloatValues} from '../utils/raw-buffers';
import {applyStoreyQValues, FDR_METHOD_TAG} from './fdr';
import {ChoiceInput, NumberInput, Form, computed} from '@datagrok-libraries/u2';
import {columnInput} from '@datagrok-libraries/u2/dg';
import {showU2Dialog} from '../utils/u2-dialog';
import '../../css/proteomics.css';
import {getGroups, setGroups} from './experiment-setup';
import {detectCurrentLog2Applied} from './log2-scale';
import {detectLog2Status} from '../parsers/shared-utils';
import {solveTwoGroupDE, DESolveInput, DESolveResult} from '../stats/de-solve';
import {loadStats} from '../stats/wasm';
import type {WorkerRequest} from './de-worker';

/** `proteomics.de_method` values a DE run in this package writes. */
export type DEMethod = 'limma' | 'deqms' | 'spectronaut-ttest';

const SPECTRONAUT_TTEST = 'Spectronaut t-test';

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

/** The DE result column `name` of `type`, reused when a previous run left one so a
 * re-run (after Set Log2 Scale cleared `proteomics.de_complete`, or a redo) writes over
 * it in place. Replacing a column that a volcano or grid is bound to costs several
 * times more than rewriting its values, and makes every viewer rebind. */
function resultColumn(df: DG.DataFrame, name: string, type: DG.ColumnType): DG.Column {
  const existing = df.col(name);
  if (existing?.type === type) return existing;
  if (existing) df.columns.remove(name);
  return df.columns.addNew(name, type);
}

/** Reads group 1 (denominator) then group 2 (numerator) intensities, and the peptide
 *  counts when given, into the plain arrays {@link solveTwoGroupDE} takes. */
export function readDEInput(
  df: DG.DataFrame, group1Cols: string[], group2Cols: string[], peptideCountCol?: DG.Column,
): DESolveInput {
  const nRows = df.rowCount;
  const raws = floatRaws([...group1Cols, ...group2Cols].map((n) => df.columns.byName(n)));
  const nSamples = raws.length;
  const expr = new Float64Array(nRows * nSamples);
  for (let s = 0; s < nSamples; s++) {
    const raw = raws[s];
    for (let i = 0; i < nRows; i++) {
      const v = raw[i];
      expr[i * nSamples + s] = v === DG.FLOAT_NULL ? NaN : v;
    }
  }
  // A missing count counts as one peptide, the fewest a quantified protein can have.
  const counts = peptideCountCol ?
    Float64Array.from(floatRaws([peptideCountCol])[0], (v) => v === DG.FLOAT_NULL ? 1 : Math.max(1, Math.round(v))) :
    undefined;
  return {expr, nSamples, nGroup1: group1Cols.length, counts};
}

/** Reads the linear quantities behind the `log2(...)` group columns for Spectronaut's
 *  t-test: the original columns every parser keeps untouched beside each copy, so
 *  normalization and imputation, which rewrite only the copies, never reach them.
 *  Originals an import copied as already log2 are exponentiated back. */
export function readLinearDEInput(df: DG.DataFrame, group1Cols: string[], group2Cols: string[]): DESolveInput {
  const names = [...group1Cols, ...group2Cols].map((n) => {
    const original = n.startsWith('log2(') && n.endsWith(')') ? n.slice(5, -1) : null;
    if (!original || !df.col(original))
      throw new Error(`Spectronaut t-test needs the linear intensities behind "${n}", and the table has none`);
    return original;
  });
  const applied = detectCurrentLog2Applied(df, names);
  const isLog2 = applied === 'copy' || (applied === 'unknown' && detectLog2Status(df, names).isLog2);
  const nRows = df.rowCount;
  const raws = floatRaws(names.map((n) => df.columns.byName(n)));
  const nSamples = raws.length;
  const expr = new Float64Array(nRows * nSamples);
  for (let s = 0; s < nSamples; s++) {
    const raw = raws[s];
    for (let i = 0; i < nRows; i++) {
      const v = raw[i];
      expr[i * nSamples + s] = v === DG.FLOAT_NULL ? NaN : isLog2 ? Math.pow(2, v) : v;
    }
  }
  return {expr, nSamples, nGroup1: group1Cols.length, method: 'welch-linear'};
}

/** Adds log2FC, p-value, adj.p-value and significant columns from `result`, and tags
 *  the frame `proteomics.de_complete` and `proteomics.de_method`. */
export function writeDEResults(
  df: DG.DataFrame, result: DESolveResult, method: DEMethod,
  fcThreshold: number = DEFAULT_FC_THRESHOLD, pThreshold: number = DEFAULT_P_THRESHOLD,
): {tested: number; untestable: number} {
  const nRows = df.rowCount;
  const fcArr = new Float32Array(nRows);
  const pArr = new Float32Array(nRows);
  const adjArr = new Float32Array(nRows);
  let tested = 0;
  for (let i = 0; i < nRows; i++) {
    const fc = result.logFC[i];
    fcArr[i] = Number.isFinite(fc) ? fc : DG.FLOAT_NULL;
    const testable = Number.isFinite(result.pValue[i]);
    pArr[i] = testable ? result.pValue[i] : DG.FLOAT_NULL;
    adjArr[i] = testable ? result.adjPValue[i] : DG.FLOAT_NULL;
    if (testable) tested++;
  }

  const log2fcCol = resultColumn(df, DE_COLUMNS.LOG2FC, DG.COLUMN_TYPE.FLOAT);
  const pValCol = resultColumn(df, DE_COLUMNS.P_VALUE, DG.COLUMN_TYPE.FLOAT);
  const adjPValCol = resultColumn(df, DE_COLUMNS.ADJ_P_VALUE, DG.COLUMN_TYPE.FLOAT);
  setFloatValues(log2fcCol, fcArr);
  setFloatValues(pValCol, pArr);
  setFloatValues(adjPValCol, adjArr);

  const sigCol = resultColumn(df, DE_COLUMNS.SIGNIFICANT, DG.COLUMN_TYPE.BOOL);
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
  df.setTag('proteomics.de_method', method);
  df.fireValuesChanged();

  return {tested, untestable: nRows - tested};
}

/** Swaps the frame's groups when `numeratorCols` is group 2, so group 1 is always the
 *  numerator of the stored log2FC: the direction labels and the MA plot's M read it so. */
export function makeNumeratorGroup1(df: DG.DataFrame, numeratorCols: string[]): void {
  const groups = getGroups(df);
  if (!groups) return;
  const g2 = new Set(groups.group2.columns);
  if (g2.size !== numeratorCols.length || !numeratorCols.every((c) => g2.has(c))) return;
  setGroups(df, {group1: groups.group2, group2: groups.group1});
}

/** Runs limma on group2 (numerator) vs group1 (denominator), or DEqMS when a peptide
 *  count column is given, on the main thread; see {@link runDifferentialExpressionInWorker}.
 *  Adds log2FC, p-value, adj.p-value (BH) and significant columns to the DataFrame
 *  in-place and tags `proteomics.de_method` with `limma` or `deqms`. Proteins missing a
 *  whole group stay untested (null statistics), as do proteins with no residual df
 *  under DEqMS. DEqMS throws when a protein's variance is exactly zero. */
export async function runDifferentialExpression(
  df: DG.DataFrame,
  group1Cols: string[],
  group2Cols: string[],
  group1Name: string,
  group2Name: string,
  fcThreshold: number = DEFAULT_FC_THRESHOLD,
  pThreshold: number = DEFAULT_P_THRESHOLD,
  peptideCountCol?: DG.Column,
): Promise<{tested: number; untestable: number}> {
  const result = solveTwoGroupDE(readDEInput(df, group1Cols, group2Cols, peptideCountCol), await loadStats());
  makeNumeratorGroup1(df, group2Cols);
  return writeDEResults(df, result, peptideCountCol ? 'deqms' : 'limma', fcThreshold, pThreshold);
}

type WorkerResult = DESolveResult & {solveMs: number};
let deWorker: Worker | null = null;
let nextRequestId = 0;
interface PendingSolve {
  resolve(result: any): void;
  reject(error: Error): void;
}
const pending = new Map<number, PendingSolve>();

/** Solves in a shared Web Worker, so the UI keeps responding while it runs. The input's
 *  buffers are transferred, not copied, and are unusable afterwards. */
export async function solveInWorker(input: DESolveInput): Promise<WorkerResult> {
  const transfer = [input.expr.buffer, ...(input.counts ? [input.counts.buffer] : [])];
  const {result, solveMs} = await postToWorker<DESolveResult>({id: nextRequestId++, input}, transfer);
  return {...result, solveMs};
}

/** vsn's glog2 of raw intensities (proteins × samples, row-major; NaN missing) in the Web
 *  Worker. `x` is transferred. */
export async function vsnInWorker(x: Float64Array, nSamples: number): Promise<Float64Array> {
  return (await postToWorker<Float64Array>({id: nextRequestId++, vsn: x, nSamples}, [x.buffer])).result;
}

function postToWorker<T>(request: WorkerRequest, transfer: Transferable[]): Promise<{result: T; solveMs: number}> {
  if (!deWorker) {
    deWorker = new Worker(new URL('./de-worker.ts', import.meta.url));
    deWorker.onmessage = (event: MessageEvent) => {
      const {id, error} = event.data;
      const request = pending.get(id);
      pending.delete(id);
      if (error) request?.reject(new Error(error));
      else request?.resolve(event.data);
    };
    deWorker.onerror = (e) => {
      for (const request of pending.values()) request.reject(new Error(`DE worker failed: ${e.message}`));
      pending.clear();
      deWorker = null;
    };
  }
  return new Promise((resolve, reject) => {
    pending.set(request.id, {resolve, reject});
    deWorker!.postMessage(request, {transfer});
  });
}

/** {@link runDifferentialExpression} with the solve in a Web Worker. */
export async function runDifferentialExpressionInWorker(
  df: DG.DataFrame,
  group1Cols: string[],
  group2Cols: string[],
  fcThreshold: number = DEFAULT_FC_THRESHOLD,
  pThreshold: number = DEFAULT_P_THRESHOLD,
  peptideCountCol?: DG.Column,
): Promise<{tested: number; untestable: number}> {
  const result = await solveInWorker(readDEInput(df, group1Cols, group2Cols, peptideCountCol));
  makeNumeratorGroup1(df, group2Cols);
  return writeDEResults(df, result, peptideCountCol ? 'deqms' : 'limma', fcThreshold, pThreshold);
}

/** Spectronaut's Candidates test on group2 (numerator) vs group1 (denominator), solved in
 *  the Web Worker: a Welch t-test on the linear intensities, log2 ratio of the group means,
 *  and Spectronaut's Storey q-values as adj.p-value. Tags `proteomics.de_method` with
 *  `spectronaut-ttest` and `proteomics.fdr_method` with `Storey`. */
export async function runSpectronautTTestInWorker(
  df: DG.DataFrame,
  group1Cols: string[],
  group2Cols: string[],
  fcThreshold: number = DEFAULT_FC_THRESHOLD,
  pThreshold: number = DEFAULT_P_THRESHOLD,
): Promise<{tested: number; untestable: number}> {
  const result = await solveInWorker(readLinearDEInput(df, group1Cols, group2Cols));
  makeNumeratorGroup1(df, group2Cols);
  const counts = writeDEResults(df, result, 'spectronaut-ttest', fcThreshold, pThreshold);
  df.setTag(FDR_METHOD_TAG, 'Storey');
  return counts;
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
  showU2Dialog('Differential Expression', 'differentialExpression', () => {
    const comparisonInput = new ChoiceInput({
      label: 'Comparison',
      value: getDefaultComparison(g1.name, g2.name), // D-09: declared contrast, not pairs[0]
      items: pairs,
      nullable: false,
    });

    // Dynamic hint text for FC interpretation. Derive direction from pairs index
    // (not string-splitting) so group names containing " vs " stay intact.
    const hint = computed(() => {
      const isReversed = comparisonInput.value === pairs[1];
      const numerator = isReversed ? g1.name : g2.name;
      const denominator = isReversed ? g2.name : g1.name;
      return `Positive log2FC = higher in ${numerator}, Negative log2FC = higher in ${denominator}`;
    });
    const hintDiv = ui.div([], 'proteomics-de-hint');

    const methodInput = new ChoiceInput({
      label: 'Method',
      value: 'limma',
      items: ['limma', 'DEqMS', SPECTRONAUT_TTEST],
      nullable: false,
      tooltipText: 'limma: empirical-Bayes moderated t-test; DEqMS: limma with a prior variance ' +
        'that depends on the peptide count, for when proteins are quantified from few to many peptides; ' +
        `${SPECTRONAUT_TTEST}: Spectronaut's Candidates statistics (Welch t-test on the linear ` +
        'intensities, Storey q-values), to reproduce its numbers. It ignores normalization and imputation.',
    });

    // Find default peptide count column
    const defaultPeptideCol = df.columns.toList().find((c) =>
      c.name === 'Unique peptides' || c.name === 'Peptides',
    ) ?? undefined;

    const peptideColInput = columnInput('Peptide count column', df,
      {filter: (col: DG.Column) => col.type === DG.COLUMN_TYPE.INT || col.type === DG.COLUMN_TYPE.FLOAT});
    peptideColInput.value = defaultPeptideCol?.name ?? null;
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
    // The peptide count picker matters only to DEqMS; Spectronaut's test brings its own FDR.
    form.effect(() => {
      peptideColInput.root.style.display = methodInput.value === 'DEqMS' ? '' : 'none';
      fdrInput.root.style.display = methodInput.value === SPECTRONAUT_TTEST ? 'none' : '';
      hintDiv.textContent = hint.value;
    });

    const problem = computed(() => methodInput.value === 'DEqMS' && !peptideColInput.value ?
      'Select a peptide count column for DEqMS' : null);

    // OK closes at once: a large DE run takes a while and reports in the taskbar.
    return {form, onOK: () => {
      const method = methodInput.peek()!;
      const pepName = method === 'DEqMS' ? peptideColInput.peek() : null;
      // Determine numerator/denominator from pairs index, not string-splitting,
      // so group names containing " vs " don't break the comparison.
      const reversed = comparisonInput.peek() === pairs[1];
      void runDE(df, method, reversed ? g2.columns : g1.columns, reversed ? g1.columns : g2.columns,
        fcInput.peek() ?? DEFAULT_FC_THRESHOLD, pInput.peek() ?? DEFAULT_P_THRESHOLD,
        pepName ? df.col(pepName) ?? undefined : undefined, fdrInput.peek()!, onComplete);
    }, lead: [infoText], problem};
  });
}

async function runDE(
  df: DG.DataFrame, method: string, denominatorCols: string[], numeratorCols: string[],
  fc: number, p: number, pepCol: DG.Column | undefined, fdr: string, onComplete?: () => void,
): Promise<void> {
  const pi = DG.TaskBarProgressIndicator.create(`Running ${method} analysis...`);
  try {
    const result = method === SPECTRONAUT_TTEST ?
      await runSpectronautTTestInWorker(df, denominatorCols, numeratorCols, fc, p) :
      await runDifferentialExpressionInWorker(df, denominatorCols, numeratorCols, fc, p, pepCol);
    grok.shell.info(
      `DE complete (${method}): ${result.tested} proteins tested, ${result.untestable} untestable`,
    );
    if (method !== SPECTRONAUT_TTEST && df.getTag('proteomics.de_complete') === 'true') {
      if (fdr === FDR_STOREY) {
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
  onComplete?.();
}
