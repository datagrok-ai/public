import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {ChoiceInput, Form, computed} from '@datagrok-libraries/u2';
import {showU2Dialog} from '../utils/u2-dialog';
import {SEMTYPE} from '../utils/proteomics-types';
import {readLinearDEInput, solveInWorker} from './differential-expression';
import {getOrganism, setOrganism} from './experiment-setup';
import {FDR_METHOD_TAG} from './fdr';
import {sampleCondition} from '../parsers/spectronaut-parser';
import {finalizeSpectronautCandidates} from '../parsers/spectronaut-candidates-parser';

/** Most rows the stacked comparisons frame may have (proteins × comparisons). */
export const MAX_COMPARISON_ROWS = 5_000_000;

const ALL_PAIRS = 'None (all pairs)';

export interface ConditionPair {
  numerator: string;
  denominator: string;
}

/** A Spectronaut Report's conditions in column order, each with its original (linear) sample
 *  columns. */
export function conditionSamples(df: DG.DataFrame): Map<string, string[]> {
  const samples = new Map<string, string[]>();
  for (const col of df.columns.toList()) {
    if (col.semType !== SEMTYPE.INTENSITY || col.name.startsWith('log2(') || !col.name.includes('_'))
      continue;
    const condition = sampleCondition(col.name);
    samples.set(condition, [...samples.get(condition) ?? [], col.name]);
  }
  return samples;
}

/** Every condition against `reference`, or every pair of conditions. A pair's numerator is the
 *  earlier condition, as in Spectronaut, which orients pairs by its Condition Setup order (the
 *  Report does not carry it, so this is the Report's column order). */
export function conditionPairs(conditions: string[], reference: string | null): ConditionPair[] {
  if (reference)
    return conditions.filter((c) => c !== reference).map((c) => ({numerator: c, denominator: reference}));
  const pairs: ConditionPair[] = [];
  for (let i = 0; i < conditions.length; i++) {
    for (let j = i + 1; j < conditions.length; j++)
      pairs.push({numerator: conditions[i], denominator: conditions[j]});
  }
  return pairs;
}

/** Repeats a string column's values `times` over, as plain strings. */
function repeatStrings(col: DG.Column, times: number): string[] {
  const categories = col.categories;
  const idx = col.getRawData() as Int32Array;
  const n = col.length;
  const out: string[] = new Array(n * times);
  for (let k = 0; k < times; k++) {
    for (let i = 0; i < n; i++)
      out[k * n + i] = categories[idx[i]];
  }
  return out;
}

/** Runs Spectronaut's t-test (`stats/welch-linear.ts`) on each pair of a Spectronaut Report
 *  and stacks the results into a frame shaped like a Spectronaut Candidates export, one row
 *  per protein per comparison, finalized by the Candidates parser so it opens like an
 *  imported one. */
export async function computeAllComparisons(
  df: DG.DataFrame, pairs: ConditionPair[], samples: Map<string, string[]>,
  onProgress?: (done: number) => void,
): Promise<DG.DataFrame> {
  const n = df.rowCount;
  const total = n * pairs.length;
  if (total > MAX_COMPARISON_ROWS)
    throw new Error(`${pairs.length} comparisons × ${n} proteins exceeds ${MAX_COMPARISON_ROWS} rows`);
  const ratio = new Float32Array(total);
  const pValue = new Float32Array(total);
  const qValue = new Float32Array(total);
  const dof = new Float32Array(total);
  const ratios = new Int32Array(total);
  const qtyNum = new Float32Array(total);
  const qtyDen = new Float32Array(total);
  const comparison: string[] = new Array(total);
  const condNum: string[] = new Array(total);
  const condDen: string[] = new Array(total);
  const f32 = (v: number): number => Number.isFinite(v) ? v : DG.FLOAT_NULL;

  for (let k = 0; k < pairs.length; k++) {
    const {numerator, denominator} = pairs[k];
    const log2Names = (c: string): string[] => samples.get(c)!.map((s) => `log2(${s})`);
    const res = await solveInWorker(readLinearDEInput(df, log2Names(denominator), log2Names(numerator)));
    const w = res.welch!;
    const label = `${numerator} / ${denominator}`;
    for (let i = 0, r = k * n; i < n; i++, r++) {
      ratio[r] = f32(res.logFC[i]);
      pValue[r] = f32(res.pValue[i]);
      qValue[r] = f32(res.adjPValue[i]);
      dof[r] = f32(w.df[i]);
      ratios[r] = w.observations[i];
      qtyNum[r] = f32(w.mean2[i]);
      qtyDen[r] = f32(w.mean1[i]);
      comparison[r] = label;
      condNum[r] = numerator;
      condDen[r] = denominator;
    }
    onProgress?.(k + 1);
  }

  const annotations = ['PG.ProteinGroups', 'PG.Genes', 'PG.Organisms']
    .map((name) => df.col(name))
    .filter((c): c is DG.Column => c?.type === DG.COLUMN_TYPE.STRING)
    .map((c) => DG.Column.fromStrings(c.name, repeatStrings(c, pairs.length)));
  const raw = DG.DataFrame.fromColumns([
    DG.Column.fromStrings('Comparison (group1/group2)', comparison),
    DG.Column.fromStrings('Condition Numerator', condNum),
    DG.Column.fromStrings('Condition Denominator', condDen),
    ...annotations,
    DG.Column.fromFloat32Array('AVG Log2 Ratio', ratio),
    DG.Column.fromFloat32Array('Pvalue', pValue),
    DG.Column.fromFloat32Array('Qvalue', qValue),
    DG.Column.fromFloat32Array('Degrees Of Freedom', dof),
    DG.Column.fromInt32Array('# of Ratios', ratios),
    DG.Column.fromFloat32Array('AVG Group Quantity Numerator', qtyNum),
    DG.Column.fromFloat32Array('AVG Group Quantity Denominator', qtyDen),
  ]);

  const out = await finalizeSpectronautCandidates(raw);
  out.name = `${df.name} comparisons`;
  out.setTag('proteomics.de_method', 'spectronaut-ttest');
  out.setTag(FDR_METHOD_TAG, 'Storey');
  const organism = getOrganism(df);
  if (organism) setOrganism(out, organism);
  return out;
}

/** Asks for the comparisons to compute from a Spectronaut Report: every pair of conditions,
 *  or every condition against a reference. Hands the stacked result frame to `onComplete`. */
export function showAllComparisonsDialog(df: DG.DataFrame, onComplete: (result: DG.DataFrame) => void): void {
  if (df.getTag('proteomics.source') !== 'spectronaut') {
    grok.shell.warning('Compare All Conditions needs a Spectronaut Report: it reads the conditions from R.Condition');
    return;
  }
  const samples = conditionSamples(df);
  const conditions = [...samples.keys()];
  if (conditions.length < 2) {
    grok.shell.warning('Compare All Conditions needs at least two conditions');
    return;
  }

  showU2Dialog('Compare All Conditions', 'compareAllConditions', () => {
    const referenceInput = new ChoiceInput({
      label: 'Reference condition',
      value: ALL_PAIRS,
      items: [ALL_PAIRS, ...conditions],
      nullable: false,
      tooltipText: 'Compare every condition against this one, or every pair of conditions',
    });
    const pairs = computed(() =>
      conditionPairs(conditions, referenceInput.value === ALL_PAIRS ? null : referenceInput.value));
    const summary = ui.divText('');
    const form = new Form().add(referenceInput);
    form.effect(() => {
      const k = pairs.value.length;
      summary.textContent = `${k} comparison${k === 1 ? '' : 's'} × ${df.rowCount} proteins, ` +
        'with Spectronaut\'s t-test (Welch t-test on the linear intensities, Storey q-values). ' +
        'Normalization and imputation are not applied.';
    });

    const problem = computed(() => pairs.value.length * df.rowCount > MAX_COMPARISON_ROWS ?
      `${pairs.value.length} comparisons × ${df.rowCount} proteins is more than ` +
        `${MAX_COMPARISON_ROWS.toLocaleString()} rows; pick a reference condition` : null);
    return {form, onOK: () => {
      const chosen = pairs.peek();
      const pi = DG.TaskBarProgressIndicator.create(`Computing ${chosen.length} comparisons...`);
      computeAllComparisons(df, chosen, samples, (done) => pi.update(100 * done / chosen.length,
        `${done} of ${chosen.length} comparisons`))
        .then(onComplete)
        .catch((e) => grok.shell.error(`Compare All Conditions failed: ${e?.message ?? e}`))
        .finally(() => pi.close());
      return true;
    }, lead: [summary], problem};
  });
}
