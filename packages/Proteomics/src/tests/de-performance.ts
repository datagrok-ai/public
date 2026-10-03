import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {category, test} from '@datagrok-libraries/test/src/test';
import {readDEInput, writeDEResults, solveInWorker} from '../analysis/differential-expression';
import {solveTwoGroupDE} from '../stats/de-solve';
import {createVolcanoPlot, recomputeVolcano, ensureNegLog10Column, ensureDirectionColumn} from '../viewers/volcano';
import {DE_COLUMNS} from '../utils/proteomics-types';
import {DESolveResult} from '../stats/de-solve';

/** n proteins × 12 samples (6 vs 6), 15% missing, with a peptide count column. */
function syntheticFrame(n: number): DG.DataFrame {
  let seed = 9;
  const rnd = (): number => (seed = (seed * 16807) % 2147483647) / 2147483647;
  const counts = Int32Array.from({length: n}, () => Math.max(1, Math.round(-6 * Math.log(rnd()))));
  const cols: DG.Column[] = [];
  for (let s = 0; s < 12; s++) {
    const v = new Float32Array(n);
    for (let i = 0; i < n; i++) {
      const gauss = Math.sqrt(-2 * Math.log(rnd())) * Math.cos(6.2832 * rnd());
      v[i] = rnd() < 0.15 ? DG.FLOAT_NULL : 20 + (s >= 6 && i % 10 === 0 ? 1.5 : 0) +
        gauss * Math.sqrt(0.01 + 0.1 / counts[i]);
    }
    cols.push(DG.Column.fromFloat32Array(`s${s + 1}`, v));
  }
  cols.push(DG.Column.fromInt32Array('Peptides', counts));
  return DG.DataFrame.fromColumns(cols);
}

/** Longest gap between macrotasks while `work` is pending — how long the UI could not respond. */
async function maxMainThreadStall<T>(work: () => Promise<T>): Promise<{value: T; stallMs: number}> {
  let last = performance.now();
  let worst = 0;
  let running = true;
  const tick = (): void => {
    const now = performance.now();
    worst = Math.max(worst, now - last);
    last = now;
    if (running) setTimeout(tick, 0);
  };
  setTimeout(tick, 0);
  const value = await work();
  running = false;
  return {value, stallMs: worst};
}

const time = <T>(f: () => T): [T, number] => {
  const t0 = performance.now();
  const r = f();
  return [r, performance.now() - t0];
};
const fmt = (ms: number): string => `${ms.toFixed(0)} ms`;

/** Overwrites the existing DE columns' values instead of removing and re-adding them. */
function writeInPlace(df: DG.DataFrame, r: DESolveResult): void {
  const f32 = (a: Float64Array): Float32Array => Float32Array.from(a, (v) => Number.isFinite(v) ? v : DG.FLOAT_NULL);
  const fc = f32(r.logFC);
  const p = f32(r.pValue);
  const adj = f32(r.adjPValue);
  df.col(DE_COLUMNS.LOG2FC)!.init((i) => fc[i]);
  df.col(DE_COLUMNS.P_VALUE)!.init((i) => p[i]);
  df.col(DE_COLUMNS.ADJ_P_VALUE)!.init((i) => adj[i]);
  df.col(DE_COLUMNS.SIGNIFICANT)!.init((i) => adj[i] !== DG.FLOAT_NULL && adj[i] <= 0.05 && Math.abs(fc[i]) >= 1);
}

async function profile(n: number): Promise<string> {
  const g1 = ['s1', 's2', 's3', 's4', 's5', 's6'];
  const g2 = ['s7', 's8', 's9', 's10', 's11', 's12'];
  const df = syntheticFrame(n);
  const pep = df.col('Peptides')!;
  const out: string[] = [`${n} proteins`];

  const [input, readMs] = time(() => readDEInput(df, g1, g2));
  out.push(`read ${fmt(readMs)}`);
  const [, limmaMs] = time(() => solveTwoGroupDE(input));
  const [, deqmsMs] = time(() => solveTwoGroupDE(readDEInput(df, g1, g2, pep)));
  out.push(`main-thread solve limma ${fmt(limmaMs)}, DEqMS ${fmt(deqmsMs)}`);

  for (const label of ['worker cold', 'worker warm']) {
    const t0 = performance.now();
    const {value, stallMs} = await maxMainThreadStall(() => solveInWorker(readDEInput(df, g1, g2)));
    const total = performance.now() - t0;
    out.push(`${label} limma ${fmt(total)} (solve ${fmt(value.solveMs)}, ` +
      `read+transfer ${fmt(total - value.solveMs)}, ` +
      `max UI stall ${fmt(stallMs)})`);
  }
  const t0 = performance.now();
  const deqms = await solveInWorker(readDEInput(df, g1, g2, pep));
  out.push(`worker DEqMS ${fmt(performance.now() - t0)} (solve ${fmt(deqms.solveMs)})`);

  const [, writeMs] = time(() => writeDEResults(df, deqms, 'deqms'));
  out.push(`write ${fmt(writeMs)}`);

  const tv = grok.shell.addTableView(df);
  try {
    const [sp, createMs] = time(() => createVolcanoPlot(df));
    tv.dockManager.dock(sp, DG.DOCK_TYPE.RIGHT);
    out.push(`volcano create ${fmt(createMs)}`);

    // One live-update cycle: re-solve off-thread, write, point the volcano at the new columns.
    const c0 = performance.now();
    const res = await solveInWorker(readDEInput(df, g1, g2));
    const c1 = performance.now();
    writeDEResults(df, res, 'limma');
    const c2 = performance.now();
    await recomputeVolcano(df, sp, 'adj.p-value', 'significance');
    const c3 = performance.now();
    out.push(`update cycle ${fmt(c3 - c0)} = solve+transfer ${fmt(c1 - c0)} + write ${fmt(c2 - c1)} + ` +
      `volcano refresh ${fmt(c3 - c2)}`);

    // Where the write and refresh time goes, with the volcano open.
    const [, inPlaceMs] = time(() => writeInPlace(df, res));
    const [, negLogMs] = time(() => ensureNegLog10Column(df, 'adj.p-value'));
    const [, directionMs] = time(() => ensureDirectionColumn(df, 1, 0.05, 'adj.p-value'));
    const [, fireMs] = time(() => df.fireValuesChanged());
    out.push(`breakdown: in-place write ${fmt(inPlaceMs)}, -log10 column ${fmt(negLogMs)}, ` +
      `direction column ${fmt(directionMs)}, fireValuesChanged ${fmt(fireMs)}`);
    const r0 = performance.now();
    await recomputeVolcano(df, sp, 'adj.p-value', 'significance');
    out.push(`volcano refresh after in-place write ${fmt(performance.now() - r0)}`);
  } finally {
    tv.close();
  }
  return out.join(' | ');
}

category('DE performance', () => {
  for (const n of [10000, 100000, 500000])
    test(`DE timing at ${n} proteins`, () => profile(n), {benchmark: true, timeout: 600000});
});
