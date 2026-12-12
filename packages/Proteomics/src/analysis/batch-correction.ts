import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {ChoiceInput, Dialog, Form, TextInput, computed} from '@datagrok-libraries/u2';

import {SEMTYPE} from '../utils/proteomics-types';
import {floatRaw} from '../utils/raw-buffers';
import {showU2Dialog} from '../utils/u2-dialog';
import {getGroups} from './experiment-setup';
import {combatInWorker} from './differential-expression';
import {SAMPLE_INSTRUMENT_TAG, SAMPLE_RUN_DATE_TAG} from '../parsers/spectronaut-parser';
import '../../css/proteomics.css';

export const BATCH_CORRECTED_TAG = 'proteomics.batch_corrected';

/** Non-parametric ComBat compares every protein with every other: 20,000 proteins take ~17 s. */
export const NON_PARAMETRIC_MAX_PROTEINS = 20000;

const UNASSIGNED = '(no group)';

/** Batch labels for `log2Cols` read from the import's run metadata, and where they came from:
 *  the instrument method when the runs used more than one, else the acquisition day when every
 *  day has at least two runs. `null` when the metadata suggests no batches. */
export function suggestBatches(df: DG.DataFrame, log2Cols: string[]): {labels: string[]; source: string} | null {
  const tagOf = (tag: string) => log2Cols.map((name) => df.col(name.slice('log2('.length, -1))?.getTag(tag) || '');
  const instruments = tagOf(SAMPLE_INSTRUMENT_TAG);
  if (instruments.every((v) => v) && new Set(instruments).size > 1)
    return {labels: instruments, source: 'instrument method (R.InstrumentMethod)'};
  const days = tagOf(SAMPLE_RUN_DATE_TAG).map((iso) => iso.slice(0, 10));
  const perDay = new Map<string, number>();
  for (const d of days) perDay.set(d, (perDay.get(d) ?? 0) + 1);
  if (days.every((d) => d) && perDay.size > 1 && [...perDay.values()].every((n) => n >= 2))
    return {labels: days, source: 'acquisition day (R.RunDate)'};
  return null;
}

/** Each sample's group name for ComBat's protected covariate. */
export function sampleGroups(df: DG.DataFrame, cols: string[]): string[] {
  const groups = getGroups(df);
  return cols.map((c) => groups?.group1.columns.includes(c) ? groups.group1.name :
    groups?.group2.columns.includes(c) ? groups.group2.name : UNASSIGNED);
}

/** Why ComBat cannot run on these per-sample labels, or `null`. Batch and group must be
 *  connected (some batches share a group) or the batch effect is inseparable from the group
 *  difference. */
export function batchProblem(batches: string[], groups: string[]): string | null {
  if (batches.some((b) => !b.trim()))
    return 'Give every sample a batch';
  const sizes = new Map<string, number>();
  for (const b of batches) sizes.set(b, (sizes.get(b) ?? 0) + 1);
  if (sizes.size < 2)
    return 'All samples are in one batch: there is nothing to correct';
  const single = [...sizes].find(([, n]) => n < 2);
  if (single)
    return `Batch "${single[0]}" has one sample; ComBat needs at least two per batch`;
  // Union-find over batches and groups, joined by every sample.
  const parent = new Map<string, string>();
  const find = (x: string): string => {
    while (parent.get(x) !== x) x = parent.get(x)!;
    return x;
  };
  for (let s = 0; s < batches.length; s++) {
    const b = `b:${batches[s]}`; const g = `g:${groups[s]}`;
    if (!parent.has(b)) parent.set(b, b);
    if (!parent.has(g)) parent.set(g, g);
    parent.set(find(b), find(g));
  }
  const components = new Map<string, string[]>();
  for (const b of sizes.keys())
    components.set(find(`b:${b}`), [...components.get(find(`b:${b}`)) ?? [], b]);
  if (components.size > 1) {
    return 'Batch is confounded with group: ' + [...components.values()].map((c) => c.join(', ')).join(' | ') +
      ' share no group, so their difference cannot be told apart from the group difference';
  }
  return null;
}

/** ComBat (parametric or not) on the `log2(...)` columns `cols`, in place, keeping the experiment
 *  groups as a covariate. A protein with no value in some batch is left as is. */
export async function correctBatchEffects(df: DG.DataFrame, cols: string[], batches: string[],
  parametric: boolean): Promise<{corrected: number; skipped: number}> {
  const nRows = df.rowCount;
  const nSamples = cols.length;
  const raws = cols.map((name) => floatRaw(df.col(name)!));
  const expr = new Float64Array(nRows * nSamples);
  raws.forEach((raw, s) => {
    for (let r = 0; r < nRows; r++)
      expr[r * nSamples + s] = raw[r] === DG.FLOAT_NULL ? NaN : raw[r];
  });
  const batchIdx = [...new Set(batches)].map((b) => batches.flatMap((x, s) => x === b ? [s] : []));
  let skipped = 0;
  for (let r = 0; r < nRows; r++) {
    if (batchIdx.some((idx) => idx.every((s) => Number.isNaN(expr[r * nSamples + s]))))
      skipped++;
  }
  const out = await combatInWorker({expr, nSamples, batch: batches, group: sampleGroups(df, cols), parametric});
  cols.forEach((name, s) => {
    const raw = df.col(name)!.getRawData() as Float32Array | Float64Array;
    for (let r = 0; r < nRows; r++) {
      const v = out[r * nSamples + s];
      if (Number.isFinite(v)) raw[r] = v;
    }
  });
  df.fireValuesChanged();
  df.setTag(BATCH_CORRECTED_TAG, 'true');
  return {corrected: nRows - skipped, skipped};
}

/** Correct Batch Effects: a batch per sample (suggested from the run metadata), the ComBat
 *  method, then ComBat on the `log2(...)` intensities in place. `null` when it cannot open. */
export function showBatchCorrectionDialog(df: DG.DataFrame): Dialog | null {
  if (df.getTag(BATCH_CORRECTED_TAG) === 'true') {
    grok.shell.warning('Batch effects already corrected');
    return null;
  }
  if (!getGroups(df)) {
    grok.shell.warning('Please annotate experimental groups first (Proteomics | Annotate Experiment): ' +
      'ComBat keeps the group difference only when it knows the groups');
    return null;
  }
  const cols = df.columns.toList()
    .filter((c) => c.semType === SEMTYPE.INTENSITY && c.name.startsWith('log2('))
    .map((c) => c.name);
  const groups = sampleGroups(df, cols);
  const suggestion = suggestBatches(df, cols);
  const lead = ui.divText(suggestion ?
    `Batches suggested from the ${suggestion.source}. Edit any of them.` :
    'The import carries no run metadata that suggests batches: type a batch for each sample.');

  return showU2Dialog('Correct Batch Effects', 'correctBatchEffects', () => {
    const form = new Form();
    const methodInput = new ChoiceInput({
      label: 'Method', value: 'Parametric', items: ['Parametric', 'Non-parametric'], nullable: false,
      tooltipText: 'Parametric assumes normal batch effects with inverse-gamma variances (ComBat\'s default). ' +
        'Non-parametric estimates their distribution from the data: slower, for skewed batch effects.',
    });
    form.add(methodInput);
    // The batch inputs sit in a Sample | Group | Batch table and still join the form.
    const hosts = cols.map(() => ui.div());
    const table = ui.table(cols.map((_, s) => s),
      (s) => [cols[s].slice('log2('.length, -1), groups[s], hosts[s]], ['Sample', 'Group', 'Batch']);
    const batchInputs = cols.map((_, s) => {
      const input = new TextInput({name: `batch_${s}`, value: suggestion?.labels[s] ?? ''});
      form.add(input, hosts[s]);
      return input;
    });
    form.addElement(ui.div([table], 'proteomics-scroll-list'));

    const problem = computed(() => batchProblem(batchInputs.map((i) => i.value.trim()), groups) ??
      (methodInput.value === 'Non-parametric' && df.rowCount > NON_PARAMETRIC_MAX_PROTEINS ?
        `Non-parametric ComBat compares every protein with every other; with ${df.rowCount} proteins ` +
        `it would take too long. Use Parametric.` : null));
    return {form, lead: [lead], problem, onOK: async () => {
      const batches = batchInputs.map((i) => i.peek().trim());
      const parametric = methodInput.peek() === 'Parametric';
      const {corrected, skipped} = await correctBatchEffects(df, cols, batches, parametric);
      grok.shell.info(`Corrected ${corrected} proteins for ${new Set(batches).size} batches (ComBat)` +
        (skipped > 0 ? `; ${skipped} with no value in some batch left as they were` : ''));
    }};
  });
}
