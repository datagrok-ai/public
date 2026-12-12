import * as DG from 'datagrok-api/dg';
import {category, test, expect, delay} from '@datagrok-libraries/test/src/test';
import {Scope} from '@datagrok-libraries/u2';
import {byName, user} from '@datagrok-libraries/u2/testing';
import {batchProblem, correctBatchEffects, suggestBatches, showBatchCorrectionDialog, BATCH_CORRECTED_TAG}
  from '../analysis/batch-correction';
import {setGroups} from '../analysis/experiment-setup';
import {SAMPLE_INSTRUMENT_TAG, SAMPLE_RUN_DATE_TAG} from '../parsers/spectronaut-parser';
import {SEMTYPE} from '../utils/proteomics-types';
import {floatRaw} from '../utils/raw-buffers';

const SAMPLES = ['C1', 'C2', 'T1', 'T2', 'C3', 'C4', 'T3', 'T4'];
const BATCHES = ['A', 'A', 'A', 'A', 'B', 'B', 'B', 'B'];
const SHIFT = 1.5;
const FC = 2;
const N_DE = 40;

/** 400 proteins; batch B reads `SHIFT` higher, the first `N_DE` proteins are `FC` up in T, and
 *  ~5% of the cells are missing. Returns the frame and the values before the shift. */
function makeBatchFrame(): {df: DG.DataFrame; truth: Float64Array[]} {
  let seed = 7;
  const rnd = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
  const gauss = () => Math.sqrt(-2 * Math.log(rnd())) * Math.cos(2 * Math.PI * rnd());
  const n = 400;
  const truth = SAMPLES.map(() => new Float64Array(n));
  const cols: DG.Column[] = [DG.Column.fromStrings('Protein', Array.from({length: n}, (_, i) => `P${i}`))];
  const values = SAMPLES.map(() => new Float32Array(n));
  for (let r = 0; r < n; r++) {
    const base = 20 + 3 * gauss();
    SAMPLES.forEach((s, j) => {
      const v = base + (s.startsWith('T') && r < N_DE ? FC : 0) + 0.2 * gauss();
      truth[j][r] = v;
      values[j][r] = rnd() < 0.05 ? DG.FLOAT_NULL : v + (BATCHES[j] === 'B' ? SHIFT : 0);
    });
  }
  SAMPLES.forEach((s, j) => {
    const raw = DG.Column.fromFloat32Array(s, new Float32Array(n));
    const col = DG.Column.fromFloat32Array(`log2(${s})`, values[j]);
    col.semType = SEMTYPE.INTENSITY;
    cols.push(raw, col);
  });
  const df = DG.DataFrame.fromColumns(cols);
  setGroups(df, {
    group1: {name: 'Control', columns: SAMPLES.filter((s) => s.startsWith('C')).map((s) => `log2(${s})`)},
    group2: {name: 'Treated', columns: SAMPLES.filter((s) => s.startsWith('T')).map((s) => `log2(${s})`)},
  });
  return {df, truth};
}

const log2Cols = SAMPLES.map((s) => `log2(${s})`);

/** Mean over proteins of (batch B mean − batch A mean), and of (T − C) on the DE proteins. */
function effects(df: DG.DataFrame): {batch: number; de: number} {
  const raws = log2Cols.map((c) => floatRaw(df.col(c)!));
  let batch = 0; let nb = 0; let de = 0; let nd = 0;
  for (let r = 0; r < df.rowCount; r++) {
    const mean = (pick: (j: number) => boolean) => {
      const v = raws.flatMap((raw, j) => pick(j) && raw[r] !== DG.FLOAT_NULL ? [raw[r]] : []);
      return v.length ? v.reduce((a, b) => a + b, 0) / v.length : NaN;
    };
    const d = mean((j) => BATCHES[j] === 'B') - mean((j) => BATCHES[j] === 'A');
    if (Number.isFinite(d)) {batch += d; nb++;}
    if (r < N_DE) {
      const f = mean((j) => SAMPLES[j].startsWith('T')) - mean((j) => SAMPLES[j].startsWith('C'));
      if (Number.isFinite(f)) {de += f; nd++;}
    }
  }
  return {batch: batch / nb, de: de / nd};
}

category('Batch correction', () => {
  for (const parametric of [true, false]) {
    test(`recovers a batch shift (${parametric ? 'parametric' : 'non-parametric'})`, async () => {
      const {df} = makeBatchFrame();
      const before = effects(df);
      expect(Math.abs(before.batch - SHIFT) < 0.1, true);
      const missingBefore = log2Cols.map((c) => df.col(c)!.stats.missingValueCount);
      const {corrected, skipped} = await correctBatchEffects(df, log2Cols, BATCHES, parametric);
      const after = effects(df);
      expect(Math.abs(after.batch) < 0.05, true);
      expect(Math.abs(after.de - FC) < 0.15, true);
      expect(corrected + skipped, df.rowCount);
      expect(log2Cols.map((c) => df.col(c)!.stats.missingValueCount).join(), missingBefore.join());
      expect(df.getTag(BATCH_CORRECTED_TAG), 'true');
    });
  }

  test('leaves a protein with no value in a batch unchanged', async () => {
    const {df} = makeBatchFrame();
    log2Cols.forEach((c, j) => {if (BATCHES[j] === 'B') df.col(c)!.set(0, null);});
    const before = log2Cols.map((c) => df.col(c)!.get(0));
    const {skipped} = await correctBatchEffects(df, log2Cols, BATCHES, true);
    expect(skipped >= 1, true);
    expect(log2Cols.map((c) => df.col(c)!.get(0)).join(), before.join());
  });

  test('batchProblem', async () => {
    const groups = ['C', 'C', 'T', 'T', 'C', 'C', 'T', 'T'];
    expect(batchProblem(BATCHES, groups), null);
    expect(batchProblem(['A', 'A', 'A', 'A', 'B', 'B', 'B', ''], groups), 'Give every sample a batch');
    expect(batchProblem(Array(8).fill('A'), groups)!.includes('one batch'), true);
    expect(batchProblem(['A', 'A', 'A', 'A', 'B', 'B', 'B', 'C'], groups)!.includes('"C" has one sample'), true);
    // Every batch holds one group: the batch effect is the group difference.
    expect(batchProblem(['A', 'A', 'B', 'B', 'A', 'A', 'B', 'B'], groups)!.includes('confounded'), true);
    // A third batch joined to the others through group C.
    expect(batchProblem(['A', 'A', 'B', 'B', 'C', 'C', 'C', 'C'], groups), null);
  });

  test('suggestBatches reads the run metadata', async () => {
    const {df} = makeBatchFrame();
    expect(suggestBatches(df, log2Cols), null);
    SAMPLES.forEach((s, j) => df.col(s)!.setTag(SAMPLE_RUN_DATE_TAG, j < 4 ? '2026-03-01T10:00:00.000Z' :
      `2026-03-0${j < 6 ? 2 : 3}T09:00:00.000Z`));
    expect(suggestBatches(df, log2Cols)!.labels.join(), '2026-03-01,2026-03-01,2026-03-01,2026-03-01,' +
      '2026-03-02,2026-03-02,2026-03-03,2026-03-03');
    SAMPLES.forEach((s, j) => df.col(s)!.setTag(SAMPLE_INSTRUMENT_TAG, `QE-${BATCHES[j]}`));
    const s = suggestBatches(df, log2Cols)!;
    expect(s.labels.join(), BATCHES.map((b) => `QE-${b}`).join());
    expect(s.source.includes('instrument'), true);
  });

  test('dialog: OK waits for a valid batch per sample', async () => {
    const {df} = makeBatchFrame();
    const before = Scope.liveCount;
    const dialog = showBatchCorrectionDialog(df)!;
    const ok = byName(dialog, 'OK') as HTMLButtonElement;
    const status = () => dialog.root.querySelector('[role="status"]')!.textContent;
    const type = (labels: string[]) =>
      labels.forEach((label, j) => user.type(byName(dialog, `batch_${j}`), label, {replace: true}));
    try {
      expect(ok.disabled, true);
      expect(status(), 'Give every sample a batch');
      type(['A', 'A', 'B', 'B', 'A', 'A', 'B', 'B']);
      expect(status()!.includes('confounded'), true);
      type(BATCHES);
      expect(ok.disabled, false);
    } finally {
      dialog.close();
    }
    await delay(10);
    expect(Scope.liveCount, before);
    expect(df.getTag(BATCH_CORRECTED_TAG) === 'true', false);
  });
});
