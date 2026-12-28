import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {awaitCheck, category, test, expect} from '@datagrok-libraries/test/src/test';

import {parseT200Content, t200ConcentrationUnits} from '../parsers/t200-parser';
import {parseX100Content} from '../parsers/x100-parser';
import {mergeLayoutMetadata, readLayoutXlsx} from '../parsers/layout-reader';
import {attachKinetics, givenWindow, KINETICS_STATE_TAGS, kineticsOptions} from '../kinetics/attach-kinetics';
import {detectInjectionWindow} from '../kinetics/injection-window';
import {buildFitInput, MAX_POINTS_PER_PHASE} from '../kinetics/fit-input';
import {cyclesFromLongDf} from '../kinetics/long-df';
import {runKinetics} from '../kinetics/run-kinetics';
import {buildCyclesDf, buildKineticsDf} from '../kinetics/kinetics-df';
import {CycleSeries, DEFAULT_KINETICS_OPTIONS, InjectionWindow, KineticsOptions} from '../kinetics/types';
import {attachSensorgram, SENSORGRAM_COLOR_SCHEME} from '../sensorgram-viewer';
import {_package} from '../package-test';

const T200 = 'demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt';
const X100_MCK = 'demo-data/biacore-x100/FC2-1_MCK.csv';
const X100_MCK_LAYOUT = 'demo-data/biacore-x100/MCK_layout.xlsx';
const X100_SCK = 'demo-data/biacore-x100/FC2-1_SCK.csv';
const X100_SCK_LAYOUT = 'demo-data/biacore-x100/SCK_layout.xlsx';

/** The X100 single-cycle run with its layout merged. */
async function sckWithLayout(): Promise<DG.DataFrame> {
  const {longDf, wideDf, cycleNumbers} = parseX100Content(await _package.files.readAsText(X100_SCK));
  mergeLayoutMetadata(longDf, wideDf, await readLayoutXlsx(await _package.files.readAsBytes(X100_SCK_LAYOUT)),
    cycleNumbers);
  return longDf;
}

/** A seeded uniform generator (mulberry32), so the synthetic noise is the same every run. */
function rng(seed: number): () => number {
  return () => {
    seed |= 0;
    seed = seed + 0x6D2B79F5 | 0;
    let t = Math.imul(seed ^ seed >>> 15, 1 | seed);
    t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t;
    return ((t ^ t >>> 14) >>> 0) / 4294967296;
  };
}

/**
 * Multi-cycle 1:1 Langmuir sensorgrams (concentrations in M): 60 s baseline, injection 0..tAssoc,
 * dissociation to tAssoc + tDiss, 1 Hz, Gaussian noise of `noise` RU.
 */
function langmuirCycles(p: {ka: number, kd: number, rmax: number, conc: number[], tAssoc: number, tDiss: number,
  noise: number, seed?: number}): CycleSeries[] {
  const r = rng(p.seed ?? 7);
  const gauss = () => Math.sqrt(-2 * Math.log(r() + 1e-12)) * Math.cos(2 * Math.PI * r());
  return p.conc.map((c, k) => {
    const kobs = p.ka * c + p.kd;
    const req = p.rmax * p.ka * c / kobs;
    const rEnd = req * (1 - Math.exp(-kobs * p.tAssoc));
    const t: number[] = [];
    const y: number[] = [];
    for (let s = -60; s <= p.tAssoc + p.tDiss; s++) {
      const v = s < 0 ? 0 : s < p.tAssoc ? req * (1 - Math.exp(-kobs * s)) : rEnd * Math.exp(-p.kd * (s - p.tAssoc));
      t.push(s);
      y.push(v + p.noise * gauss());
    }
    return {cycle: k + 2, analyte: 'A', concentration: c, t: Float64Array.from(t), y: Float64Array.from(y)};
  });
}

/** A long DF of `cycles`, as the parsers make it, with its concentration units tag. */
function longDf(cycles: CycleSeries[], units: string): DG.DataFrame {
  const rows = cycles.flatMap((c) =>
    Array.from(c.t, (t, i) => [t, c.y[i], c.cycle, c.concentration, c.analyte] as const));
  const df = DG.DataFrame.fromColumns([
    DG.Column.fromFloat32Array('Time', Float32Array.from(rows, (r) => r[0])),
    DG.Column.fromFloat32Array('Response', Float32Array.from(rows, (r) => r[1])),
    DG.Column.fromInt32Array('Cycle', Int32Array.from(rows, (r) => r[2])),
    DG.Column.fromFloat64Array('Concentration', Float64Array.from(rows, (r) => r[3])),
    DG.Column.fromStrings('Analyte', rows.map((r) => r[4])),
  ]);
  df.setTag('spr.concentrationUnits', units);
  return df;
}

function options(window: InjectionWindow, more: Partial<KineticsOptions> = {}): KineticsOptions {
  return {...DEFAULT_KINETICS_OPTIONS, window, ...more};
}

const close = (actual: number | null, expected: number, rel: number) =>
  actual !== null && Math.abs(actual - expected) <= rel * Math.abs(expected);

category('SPR: Kinetics', () => {
  test('Injection window: an aligned T200 export injects from 0 to 180 s', async () => {
    const {longDf} = parseT200Content(await _package.files.readAsText(T200));
    const w = detectInjectionWindow(cyclesFromLongDf(longDf));
    expect(w.source, 'aligned-export');
    expect(w.start, 0);
    expect(close(w.end, 180, 0.01), true);
    expect(w.dataEnd, null);
  });

  test('Injection window: read off unaligned X100 cycles, the regeneration cut', async () => {
    const {longDf} = parseX100Content(await _package.files.readAsText(X100_MCK));
    const w = detectInjectionWindow(cyclesFromLongDf(longDf));
    expect(w.source, 'cycle-contrast');
    // built with the injection from 330 to 510 s and the regeneration at 1040 s (truth.json)
    expect(close(w.start, 330, 0.02), true);
    expect(close(w.end, 510, 0.02), true);
    expect(w.dataEnd !== null && w.dataEnd > 1030 && w.dataEnd < 1045, true);
  });

  test('Injection window: a single-cycle kinetics run has no one injection', async () => {
    const {longDf} = parseX100Content(await _package.files.readAsText(X100_SCK));
    const w = detectInjectionWindow(cyclesFromLongDf(longDf));
    expect(w.source, 'none');
    expect(w.start, null);
  });

  test('Injection window: with its layout, a single-cycle run\'s injections are read off the flow spikes', async () => {
    const w = detectInjectionWindow(cyclesFromLongDf(await sckWithLayout()));
    expect(w.source, 'flow-spikes');
    // the five 180 s injections the run was built with (truth.json)
    const expected = [[400, 580], [760, 940], [1120, 1300], [1480, 1660], [1840, 2020]];
    expect(w.injections?.length, 5);
    w.injections!.forEach((x, k) => {
      expect(Math.abs(x.start - expected[k][0]) <= 3, true);
      expect(Math.abs(x.end - expected[k][1]) <= 3, true);
    });
  });

  test('Fit: X100 SCK with its layout fits each captured ligand over its five injections', async () => {
    const df = await sckWithLayout();
    const run = await runKinetics(df, kineticsOptions(df));
    const fit = Object.fromEntries(run.result.analytes.map((a) => [a.analyte, a]));
    // built with KD 200 and 300 nM, three replicate cycles each, one Rmax
    for (const [ligand, truth] of [['Apt-201', 200e-9], ['Apt-202', 300e-9]] as const) {
      const {KD, cycles} = fit[ligand];
      expect(close(KD, truth, 0.15), true);
      expect(cycles, 3);
    }
    // Ctrl-02 shows bulk shifts only: a few RU of fitted Rmax, inside the misfit
    expect(fit['Ctrl-02'].status, 'no_binding');
    expect(fit['Ctrl-02'].KD, null);
    const table = buildKineticsDf(run.result, run.units, 'k');
    expect(table.col('KD (nM)')!.isNone(table.col('Analyte')!.toList().indexOf('Ctrl-02')), true);
    const rmax = run.result.cycles.filter((c) => c.analyte === 'Apt-202' && c.status === 'fitted').map((c) => c.rmax);
    expect(new Set(rmax).size, 1);
    // its buffer cycles are the blanks
    expect(run.result.cycles.filter((c) => c.status === 'blank').length, 12);
  });

  test('Units: T200 headers carry a mass concentration', async () => {
    expect(t200ConcentrationUnits(['Cycle: 18  AE.A244  12.5 _X', 'Cycle: 19  AE.A244  25 µg_X']), 'µg/mL');
    expect(t200ConcentrationUnits(['Cycle: 3  X  10 nM_X']), 'nM');
    expect(t200ConcentrationUnits(['Cycle: 3  X  10_X']), '');
    const {longDf} = parseT200Content(await _package.files.readAsText(T200));
    expect(longDf.getTag('spr.concentrationUnits'), 'µg/mL');
  });

  test('Fit input: blanks, missing concentrations and exclusions stay out but are reported', async () => {
    const cycles = langmuirCycles({ka: 1e5, kd: 1e-3, rmax: 50, conc: [0, 1e-8, NaN, 1e-7], tAssoc: 120,
      tDiss: 300, noise: 0});
    const w: InjectionWindow = {start: 0, end: 120, dataEnd: null, source: 'user'};
    const fi = buildFitInput(cycles, w, [5], 'M');
    const status = Object.fromEntries(fi.plans.map((p) => [p.cycle, p.status]));
    expect(status[2], 'blank');
    expect(status[3], 'fitted');
    expect(status[4], 'no_concentration');
    expect(status[5], 'excluded');
    expect(fi.plans.length, 4);
    expect(fi.concentrationScale, 1e6);
  });

  test('Fit input: concentration is on only during the injection, phases are binned', async () => {
    const [c] = langmuirCycles({ka: 1e5, kd: 1e-3, rmax: 50, conc: [1e-8], tAssoc: 400, tDiss: 900, noise: 0});
    const fi = buildFitInput([c], {start: 0, end: 400, dataEnd: null, source: 'user'}, [], 'M');
    const [time, , conc] = fi.table.columns as number[][];
    for (let i = 0; i < time.length; i++)
      expect(conc[i] > 0, time[i] >= 0 && time[i] < 400);
    // baseline 60 + association 150 + dissociation 150 at most
    expect(time.length <= 60 + 2 * MAX_POINTS_PER_PHASE, true);
  });

  test('Fit: a simulated 1:1 series recovers ka, kd and KD', async () => {
    const truth = {ka: 2e5, kd: 2e-3};
    const cycles = langmuirCycles({...truth, rmax: 80, conc: [3.125e-9, 6.25e-9, 12.5e-9, 25e-9, 50e-9, 100e-9],
      tAssoc: 180, tDiss: 600, noise: 0.2});
    const run = await runKinetics(longDf(cycles, 'M'), options({start: 0, end: 180, dataEnd: null, source: 'user'}));
    const a = run.result.analytes[0];
    expect(run.result.analytes.length, 1);
    expect(a.cycles, 6);
    expect(close(a.kd, truth.kd, 0.03), true);
    expect(close(a.ka, truth.ka, 0.03), true);
    expect(close(a.KD, truth.kd / truth.ka, 0.03), true);
    expect(a.KDLow !== null && a.KDHigh !== null && a.KDLow < a.KD! && a.KD! < a.KDHigh, true);
    expect(a.status, 'ok');
  });

  test('Fit: a dissociation too short for kd leaves kd and KD empty', async () => {
    const cycles = langmuirCycles({ka: 1e5, kd: 1e-6, rmax: 50, conc: [1e-8, 3e-8, 1e-7, 3e-7], tAssoc: 180,
      tDiss: 300, noise: 0.1});
    const run = await runKinetics(longDf(cycles, 'M'), options({start: 0, end: 180, dataEnd: null, source: 'user'}));
    const a = run.result.analytes[0];
    expect(a.status, 'koff_unidentifiable');
    expect(a.kd, null);
    expect(a.KD, null);
  });

  test('Fit: cancelling one fit leaves the others running', async () => {
    const df = longDf(langmuirCycles({ka: 2e5, kd: 2e-3, rmax: 80, conc: [5e-9, 20e-9, 80e-9], tAssoc: 180,
      tDiss: 600, noise: 0.1}), 'M');
    const opts = options({start: 0, end: 180, dataEnd: null, source: 'user'});
    // the first is in the worker when it is cancelled, the second waits behind it, the third is cancelled there
    const fits = [new AbortController(), new AbortController(), new AbortController()];
    const runs = fits.map((f) => runKinetics(df, opts, f.signal).then((r) => r.result.analytes[0].status,
      (e) => (e as Error).message));
    await DG.delay(50);
    fits[0].abort();
    fits[2].abort();
    expect((await Promise.all(runs)).join(), 'cancelled,ok,cancelled');
    expect((await runKinetics(df, opts)).result.analytes[0].status, 'ok');
  });

  test('Fit: closing a sensorgram that is fitting leaves another one\'s fit running', async () => {
    const open = (seed: number) => {
      const df = longDf(langmuirCycles({ka: 2e5, kd: 2e-3, rmax: 80, conc: [5e-9, 20e-9, 80e-9], tAssoc: 180,
        tDiss: 600, noise: 0.1, seed}), 'M');
      df.setTag(KINETICS_STATE_TAGS.OPTIONS,
        JSON.stringify(options({start: 0, end: 180, dataEnd: null, source: 'user'})));
      const tv = grok.shell.addTableView(df);
      attachKinetics(tv, `cancel-${seed}`);
      return {df, tv};
    };
    const state = (df: DG.DataFrame) => df.getTag(KINETICS_STATE_TAGS.STATE);
    const [a, b] = [open(1), open(2)];
    try {
      expect(state(a.df), 'fitting');
      expect(state(b.df), 'fitting');
      a.tv.close();
      await awaitCheck(() => state(b.df) !== 'fitting', 'the second fit did not end', 30000);
      expect(state(b.df), 'done');
      expect(state(a.df), 'fitting');
    } finally {
      for (const v of [...grok.shell.tableViews].filter((v) => /^cancel-/.test(v.name) || v.dataFrame === b.df))
        v.close();
    }
  });

  test('Re-fit: refitKinetics re-fits the sensorgram behind the current table, and warns on any other', async () => {
    const df = longDf(langmuirCycles({ka: 2e5, kd: 2e-3, rmax: 80, conc: [5e-9, 20e-9, 80e-9], tAssoc: 180,
      tDiss: 600, noise: 0.1}), 'M');
    df.setTag(KINETICS_STATE_TAGS.OPTIONS,
      JSON.stringify(options({start: 0, end: 180, dataEnd: null, source: 'user'})));
    const views = () => [...grok.shell.tableViews].filter((v) => v.name === 'refit — Kinetics');
    const refit = () => grok.functions.call('SPR:refitKinetics');
    const warned = () => [...document.querySelectorAll('.d4-balloon')]
      .filter((b) => /open a sensorgram/.test(b.textContent ?? '')).length;
    const other = DG.DataFrame.fromColumns([DG.Column.fromList('int', 'x', [1, 2])]);
    try {
      const tv = grok.shell.addTableView(df);
      attachKinetics(tv, 'refit');
      await awaitCheck(() => views().length === 1, 'the first fit did not end', 30000);

      const first = views()[0].dataFrame;
      grok.shell.v = tv;
      await refit();
      expect(views().length, 1);
      const second = views()[0].dataFrame;
      expect(second.id === first.id, false);
      expect(grok.shell.t.id, df.id);

      // from the Kinetics table: its sensorgram is re-fitted, and the new Kinetics view is the current one
      grok.shell.v = views()[0];
      await refit();
      expect(views().length, 1);
      const third = views()[0].dataFrame;
      expect(third.id === second.id, false);
      expect(grok.shell.t.id, third.id);
      expect(df.getTag(KINETICS_STATE_TAGS.STATE), 'done');

      // any other table: a warning, and no kinetics state on it
      const before = warned();
      grok.shell.addTableView(other);
      await refit();
      await awaitCheck(() => warned() > before, 'no warning on a table that is not a sensorgram', 3000);
      expect(other.getTag(KINETICS_STATE_TAGS.STATE) ?? null, null);
      expect(views()[0].dataFrame.id, third.id);
    } finally {
      for (const v of [...grok.shell.tableViews].filter((v) =>
        v.name === 'refit — Kinetics' || v.dataFrame === df || v.dataFrame === other))
        v.close();
    }
  });

  test('Injection window: given times find the data end again, and one pair cannot stand for a single-cycle run',
    async () => {
      const {longDf: mck, wideDf, cycleNumbers} = parseX100Content(await _package.files.readAsText(X100_MCK));
      mergeLayoutMetadata(mck, wideDf, await readLayoutXlsx(await _package.files.readAsBytes(X100_MCK_LAYOUT)),
        cycleNumbers);
      const detected = kineticsOptions(mck).window;
      const same = givenWindow(mck, detected.start!, detected.end!);
      expect(same.source, 'user');
      expect(same.dataEnd, detected.dataEnd);
      expect(same.injections ?? null, null);
      // an injection end past the detected data end moves it, up to the regeneration
      const later = givenWindow(mck, detected.start!, detected.dataEnd! + 20);
      expect(later.dataEnd! > detected.dataEnd! + 20 && later.dataEnd! < 1045, true);

      // one time alone counts too: the other is the detected one
      const startOnly = givenWindow(mck, detected.start! + 5, null);
      expect(startOnly.start, detected.start! + 5);
      expect(startOnly.end, detected.end);
      const endOnly = givenWindow(mck, undefined, detected.end! - 5);
      expect(endOnly.start, detected.start);
      expect(endOnly.end, detected.end! - 5);
      // through the registered function, where a lone end before the detected start is refused, not ignored
      let refused = '';
      try {
        await grok.functions.call('SPR:fitKinetics',
          {sensorgram: mck, model: 'one_to_one', injectionEnd: detected.start! - 10});
      } catch (e) {
        refused = e instanceof Error ? e.message : String(e);
      }
      expect(/must end after it starts/.test(refused), true, `refused with "${refused}"`);

      let error = '';
      try {
        givenWindow(await sckWithLayout(), 400, 580);
      } catch (e) {
        error = (e as Error).message;
      }
      expect(/has 5 injections/.test(error), true);
    });

  test('Fit input: a buffer blank of the analyte is subtracted from its cycles', async () => {
    // the captured surface still settling: a rise every cycle shares, blank included
    const settle = (t: number) => 30 * (1 - Math.exp(-(t + 60) / 500));
    const truth = {ka: 2e5, kd: 2e-3};
    const cycles = langmuirCycles({...truth, rmax: 40, conc: [0, 6.25e-9, 25e-9, 100e-9], tAssoc: 180, tDiss: 600,
      noise: 0.1}).map((c) => ({...c, y: Float64Array.from(c.y, (y, i) => y + settle(c.t[i]))}));
    const w: InjectionWindow = {start: 0, end: 180, dataEnd: null, source: 'user'};
    const fi = buildFitInput(cycles, w, [], 'M');
    expect(fi.plans.filter((p) => p.status === 'fitted').every((p) => p.reference === 2), true);
    const run = await runKinetics(longDf(cycles, 'M'), options(w));
    expect(close(run.result.analytes[0].kd, truth.kd, 0.05), true);
    const raw = await runKinetics(longDf(cycles, 'M'), options(w, {subtractBlanks: false}));
    expect(close(raw.result.analytes[0].kd, truth.kd, 0.05), false);
  });

  test('Fit: X100 MCK with its layout fits each ligand on the detected injection', async () => {
    const {longDf, wideDf, cycleNumbers} = parseX100Content(await _package.files.readAsText(X100_MCK));
    mergeLayoutMetadata(longDf, wideDf, await readLayoutXlsx(await _package.files.readAsBytes(X100_MCK_LAYOUT)),
      cycleNumbers);
    // the dissociation is fitted until the strongest cycle has lost its analyte (~140 s), not to the
    // regeneration: past it the capture surface settles below the baseline
    const opts = kineticsOptions(longDf);
    expect(opts.window.dataEnd, 654);
    const run = await runKinetics(longDf, opts);
    const fit = Object.fromEntries(run.result.analytes.map((a) => [a.analyte, a]));
    // two replicate series built with a KD of 10 nM, and 1:1 describes them
    for (const ligand of ['Apt-101', 'Apt-101.2']) {
      const {KD, residualPct} = fit[ligand];
      expect(close(KD, 10e-9, 0.15), true);
      expect(residualPct !== null && residualPct < 5, true);
    }
    // Ctrl-01 does not bind: half its cycles never rise above the baseline after the injection
    expect(fit['Ctrl-01'].status, 'no_binding');
    expect(run.result.cycles.filter((c) => c.status === 'no_response').length > 0, true);
  });

  test('Fit: the T200 demo fits all eight cycles under 1:1 in under 5 s', async () => {
    const {longDf} = parseT200Content(await _package.files.readAsText(T200));
    const w = detectInjectionWindow(cyclesFromLongDf(longDf));
    // kd is slow: no dissociation decays far enough to be cut short
    expect(kineticsOptions(longDf).window.dataEnd, w.dataEnd);
    const run = await runKinetics(longDf, options(w));
    const a = run.result.analytes[0];
    expect(a.analyte, 'AE.A244');
    expect(a.cycles, 8);
    expect(a.KD !== null && a.KD > 1 && a.KD < 20, true);
    expect(a.residualPct !== null && a.residualPct < 5, true);
    expect(run.ms < 5000, true);
  });

  test('Kinetics table: molar KD in nM, ka per M per s', async () => {
    const cycles = langmuirCycles({ka: 2e5, kd: 2e-3, rmax: 80, conc: [5e-9, 20e-9, 80e-9], tAssoc: 180,
      tDiss: 600, noise: 0.1});
    const run = await runKinetics(longDf(cycles, 'M'), options({start: 0, end: 180, dataEnd: null, source: 'user'}));
    const df = buildKineticsDf(run.result, run.units, 'k');
    expect(df.rowCount, 1);
    expect(close(df.get('KD (nM)', 0), 10, 0.05), true);
    expect(df.col('ka')!.getTag(DG.TAGS.UNITS), '1/(M·s)');
    expect(close(df.get('ka', 0), 2e5, 0.05), true);
  });

  test('Kinetics table: the other models report their own parameters in display units', async () => {
    const {longDf: t200} = parseT200Content(await _package.files.readAsText(T200));
    const w = detectInjectionWindow(cyclesFromLongDf(t200));
    const twoSites = await runKinetics(t200, options(w, {model: 'heterogeneous_ligand'}));
    const df = buildKineticsDf(twoSites.result, twoSites.units, 'k');
    for (const [col, units] of [['KD1 (µg/mL)', 'µg/mL'], ['KD2 (µg/mL)', 'µg/mL'], ['ka1', '1/(µg/mL·s)'],
      ['kd1', '1/s'], ['Rmax', 'RU']])
      expect(df.col(col)?.getTag(DG.TAGS.UNITS), units);
    expect(df.get('Site 1 fraction', 0) > 0.5, true);
    expect(df.columns.names().some((n) => /\[µM\]/.test(n)), false);

    // induced fit has no KD of its own: the overall one, and no standard errors borrowed from 1:1
    const induced = (await runKinetics(t200, options(w, {model: 'one_to_one_if'}))).result.analytes[0];
    expect(induced.KD !== null && induced.KD > 1 && induced.KD < 20, true);
    expect(induced.KDError, null);
    expect(induced.extra.map((p) => p.name).join(), 'kc,krev');
  });

  test('Fit: a model pyKinGenie did not run is failed, not shown with the 1:1 numbers', async () => {
    const cycles = langmuirCycles({ka: 2e5, kd: 2e-3, rmax: 80, conc: [5e-9, 20e-9, 80e-9], tAssoc: 180,
      tDiss: 600, noise: 0.1});
    const w: InjectionWindow = {start: 0, end: 180, dataEnd: null, source: 'user'};
    const a = (await runKinetics(longDf(cycles, 'M'), options(w, {model: 'heterogeneous_ligand'}))).result.analytes[0];
    expect(a.status, 'failed');
    expect(a.KD, null);
    expect(a.extra.length, 0);
  });

  test('Sensorgram cells: measured and fitted lines per cycle, drawn as given on linear axes', async () => {
    const cycles = langmuirCycles({ka: 2e5, kd: 2e-3, rmax: 80, conc: [0, 5e-9, 20e-9, 80e-9], tAssoc: 180,
      tDiss: 600, noise: 0.1});
    const run = await runKinetics(longDf(cycles, 'M'), options({start: 0, end: 180, dataEnd: null, source: 'user'}));
    const kinetics = buildKineticsDf(run.result, run.units, 'k');
    expect(kinetics.col('Sensorgram')!.semType, 'fit');
    const chart = JSON.parse(kinetics.get('Sensorgram', 0));
    expect(chart.chartOptions.logX, false);
    expect(chart.seriesOptions.connectDots && !chart.seriesOptions.showFitLine, true);
    expect(chart.series.length, 6);
    expect(chart.series.every((s: {points: unknown[]}) => s.points.length > 50 && s.points.length <= 120), true);
    // the blank is not fitted, so its row has no curve
    const perCycle = buildCyclesDf(run.result, run.units, 'c');
    expect(perCycle.get('Sensorgram', 0), '');
    expect(JSON.parse(perCycle.get('Sensorgram', 1)).series.length, 2);
  });

  test('Sensorgram cells: a re-fit\'s Cycles table is not cached as the last one\'s', async () => {
    const cycles = langmuirCycles({ka: 2e5, kd: 2e-3, rmax: 80, conc: [5e-9, 20e-9, 80e-9], tAssoc: 180,
      tDiss: 600, noise: 0.1});
    const run = await runKinetics(longDf(cycles, 'M'), options({start: 0, end: 180, dataEnd: null, source: 'user'}));
    const [first, second] = [buildCyclesDf(run.result, run.units, 'c'), buildCyclesDf(run.result, run.units, 'c')];
    expect(!!first.id && !!second.id, true);
    expect(first.id !== second.id, true);
  });

  test('Sensorgram plot: colored by cycle only when no cycle has a concentration', async () => {
    const coloring = (missing: number[]) => {
      const df = longDf(langmuirCycles({ka: 2e5, kd: 2e-3, rmax: 80, conc: [25e-9, 50e-9, 100e-9], tAssoc: 180,
        tDiss: 600, noise: 0.1}), 'M');
      for (let i = 0; i < df.rowCount; i++) {
        if (missing.includes(df.get('Cycle', i)))
          df.col('Concentration')!.set(i, null);
      }
      const tv = grok.shell.addTableView(df);
      try {
        attachSensorgram(tv);
        const plot = [...tv.viewers].find((v) => v.type === DG.VIEWER.SCATTER_PLOT)!;
        return `${plot.props.get('colorColumnName')}, ${plot.props.get('colorAxisType')}`;
      } finally {
        tv.close();
      }
    };
    expect(coloring([2, 3, 4]), 'Cycle, linear');
    expect(coloring([2]), 'Concentration, logarithmic');
  });

  test('Sensorgram plot: with a blank in the run no concentration is drawn in white', async () => {
    const df = longDf(langmuirCycles({ka: 2e5, kd: 2e-3, rmax: 80, conc: [0, 25e-9, 50e-9, 100e-9], tAssoc: 180,
      tDiss: 600, noise: 0.1}), 'M');
    const tv = grok.shell.addTableView(df);
    try {
      attachSensorgram(tv);
      const plot = [...tv.viewers].find((v) => v.type === DG.VIEWER.SCATTER_PLOT)!;
      expect(plot.props.get('colorColumnName'), 'Concentration');
      expect(plot.props.get('colorAxisType'), 'linear');
      expect(JSON.stringify(plot.props.get('linearColorScheme')), JSON.stringify(SENSORGRAM_COLOR_SCHEME));
    } finally {
      tv.close();
    }
  });
});
