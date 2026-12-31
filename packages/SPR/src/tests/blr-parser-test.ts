import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';

import {concentrationWarning, isBlrBytes, parseBlrContent, readEvents} from '../parsers/blr-parser';
import {COLUMN_NAMES, DF_TAG_NAMES, TAG_NAMES} from '../parsers/constants';
import {cyclesFromLongDf} from '../kinetics/long-df';
import {givenWindow, kineticsOptions} from '../kinetics/attach-kinetics';
import {runKinetics} from '../kinetics/run-kinetics';
import {_package} from '../package-test';

const BLR = 'demo-data/biacore-blr/Streptavidin_Dsuprabodies.blr';

let parsed: {longDf: DG.DataFrame, wideDf: DG.DataFrame, cycleNumbers: number[]} | null = null;

/** The demo run, parsed once: 1.8 MB of compound file, 18 cycles. */
async function demo(): Promise<{longDf: DG.DataFrame, wideDf: DG.DataFrame, cycleNumbers: number[]}> {
  return parsed ??= parseBlrContent(new Uint8Array(await _package.files.readAsBytes(BLR)));
}

category('SPR: BLR Parser', () => {
  test('Detection: the compound-file signature', async () => {
    const bytes = new Uint8Array(await _package.files.readAsBytes(BLR));
    expect(isBlrBytes(bytes), true);
    expect(isBlrBytes(bytes.slice(0, 400)), false);
    expect(isBlrBytes(new Uint8Array(1024)), false);
  });

  test('Detection: a text export is no .blr', async () => {
    const t200 = await _package.files.readAsText('demo-data/biacore-t200/Example_T200_Chip1_Channel2.txt');
    expect(isBlrBytes(Uint8Array.from(t200.slice(0, 1024), (c) => c.charCodeAt(0) & 0xff)), false);
  });

  test('Parse: cycles and flow cells', async () => {
    const {longDf, wideDf, cycleNumbers} = await demo();
    // 18 cycles as the instrument numbered them, verified against Crux's reader
    expect(cycleNumbers.length, 18);
    expect(cycleNumbers[0], 1);
    expect(cycleNumbers[17], 18);
    // three curves a cycle (Fc 3, Fc 4, the subtracted pair 4-3), an X and a Y column each
    expect(wideDf.columns.length, 18 * 3 * 2);
    expect(wideDf.col('Cycle=1_Fc=4-3_X') !== null, true);
    // the sensorgram is the subtracted pair, the same one in every cycle
    expect(longDf.getTag(TAG_NAMES.FLOW_CELL), '4-3');
  });

  test('Parse: long format', async () => {
    const {longDf} = await demo();
    expect(longDf.columns.length, 5);
    for (const name of Object.values(COLUMN_NAMES))
      expect(longDf.col(name) !== null, true);
    // 0.1 s sampling over about 555 s, in every one of the 18 cycles
    expect(longDf.rowCount > 18 * 5000, true);
    expect(longDf.col(COLUMN_NAMES.TIME)!.getTag(DG.TAGS.UNITS), 's');
    expect(longDf.col(COLUMN_NAMES.RESPONSE)!.getTag(DG.TAGS.UNITS), 'RU');
  });

  test('Parse: analytes and concentrations, no layout needed', async () => {
    const {longDf} = await demo();
    // the file states ConcUnit=µM, so its 0.9375 reads as 9.375e-7 M
    expect(longDf.getTag(DF_TAG_NAMES.CONCENTRATION_UNITS), 'M');
    const cycles = cyclesFromLongDf(longDf);
    const named = (n: number) => cycles.find((c) => c.cycle === n)!;
    expect(named(1).analyte, 'buffer');
    expect(named(4).analyte, 'Ala6 Hp');
    expect(named(12).analyte, 'ST-HP');
    // a startup cycle injects no analyte: a real zero, not a missing value
    expect(named(1).concentration, 0);
    expect(named(3).concentration, 0);
    expect(near(named(4).concentration, 0.9375e-6), true);
    expect(near(named(8).concentration, 15e-6), true);
    expect(near(named(16).concentration, 30e-6), true);
    // each analyte's series: a blank and five rising concentrations, twice over for Ala6 Hp
    const series = new Set(cycles.filter((c) => c.analyte === 'ST-HP').map((c) => c.concentration * 1e6));
    expect([...series].sort((a, b) => a - b).map((v) => v.toFixed(4)).join(' '),
      '0.0000 1.8750 3.7500 7.5000 15.0000 30.0000');
  });

  test('Parse: a unit that is not molar is kept as the file states it', async () => {
    const molar = parseBlrContent(await demoWithUnit('nM')).longDf;
    expect(molar.getTag(DF_TAG_NAMES.CONCENTRATION_UNITS), 'M');
    expect(near(cyclesFromLongDf(molar).find((c) => c.cycle === 4)!.concentration, 0.9375e-9), true);
    // never tagged molar: the fit would report a KD in nM that is off by orders of magnitude
    const other = parseBlrContent(await demoWithUnit('%w')).longDf;
    expect(other.getTag(DF_TAG_NAMES.CONCENTRATION_UNITS), '%w');
    expect(near(cyclesFromLongDf(other).find((c) => c.cycle === 4)!.concentration, 0.9375), true);
  });

  test('Parse: a file that states no unit is not read as micromolar', async () => {
    const {longDf} = parseBlrContent(await demoRestated('ConcUnit', 'XoncUnit'));
    expect(longDf.getTag(DF_TAG_NAMES.CONCENTRATION_UNITS) ?? '', '');
    expect(near(cyclesFromLongDf(longDf).find((c) => c.cycle === 4)!.concentration, 0.9375), true);
    expect(/states no concentration unit/.test(concentrationWarning(longDf, 'a.blr') ?? ''), true);
  });

  test('Import warning: only for concentrations that are not molar', async () => {
    expect(concentrationWarning((await demo()).longDf, 'a.blr'), null);
    const other = parseBlrContent(await demoWithUnit('%w')).longDf;
    expect(/"%w", which is not a molar unit/.test(concentrationWarning(other, 'a.blr') ?? ''), true);
    // an immobilization has no concentrations, so no unit to miss
    const none = parseBlrContent(await demoRestated('ConcUnit', 'XoncUnit')).longDf;
    none.col(COLUMN_NAMES.CONCENTRATION)!.init(() => null);
    expect(concentrationWarning(none, 'a.blr'), null);
  });

  test('Event log: only a regeneration after the injection ends the data', async () => {
    const log = (...lines: string[]) => Uint8Array.from(lines.join('\r\n'), (c) => c.charCodeAt(0));
    const sample = ['F63300;33;pR1C12;f30;iSample 1', 'F183400;34;pR1C12;v60;iSample 1'];
    const before = ['F10000;33;pR2A1;f30;iRegeneration 1', 'F20000;34;pR2A1;v5;iRegeneration 1'];
    const after = ['F495100;33;pR2A1;f30;iRegeneration 2', 'F505200;34;pR2A1;v5;iRegeneration 2'];
    expect(readEvents(log(...sample, ...after))!.regeneration, 495.1);
    expect(readEvents(log(...before, ...sample, ...after))!.regeneration, 495.1);
    expect(readEvents(log(...before, ...sample))!.regeneration, null);
  });

  test('Given window: a time left out is the one the event log states', async () => {
    const {longDf} = await demo();
    const stated = JSON.parse(longDf.getTag(DF_TAG_NAMES.INJECTION_WINDOW)!);
    const startOnly = givenWindow(longDf, stated.start + 5, null);
    expect(startOnly.start, stated.start + 5);
    expect(startOnly.end, stated.end);
    const endOnly = givenWindow(longDf, null, stated.end - 5);
    expect(endOnly.start, stated.start);
    expect(endOnly.end, stated.end - 5);
    expect(endOnly.dataEnd !== null && endOnly.dataEnd <= stated.dataEnd, true);
  });

  test('Parse: the wide table pads its shorter cycles with nulls', async () => {
    const {wideDf} = await demo();
    let padded = 0;
    for (const col of wideDf.columns.toList()) {
      const raw = col.getRawData();
      for (let i = 0; i < wideDf.rowCount; i++) {
        // a raw NaN that is not null crashes the scatter plot
        if (isNaN(raw[i]))
          throw new Error(`${col.name} has a raw NaN in row ${i}`);
      }
      if (col.isNone(wideDf.rowCount - 1))
        padded++;
    }
    expect(padded > 0, true);
  });

  test('Parse: the injection window comes from the event log', async () => {
    const {longDf} = await demo();
    // every cycle logs its valve switches: a 120 s sample injection about 63 s in, the
    // regeneration at about 495 s. The cycles are not aligned, so without the log the injection
    // would have to be read off the curves -- and in this run it cannot be.
    const stated = JSON.parse(longDf.getTag(DF_TAG_NAMES.INJECTION_WINDOW)!);
    expect(near(stated.start, 63.3, 0.01), true);
    expect(near(stated.end, 183.4, 0.01), true);
    expect(near(stated.dataEnd, 495.1, 0.01), true);
    const window = kineticsOptions(longDf).window;
    expect(window.source, 'event-log');
    expect(window.start, stated.start);
    expect(window.end, stated.end);
    // the dissociation has lost its analyte before the regeneration, so the fit stops earlier
    expect(window.dataEnd !== null && window.dataEnd <= stated.dataEnd, true);
  });

  test('Fit: the demo run fits both its analytes on the logged injection', async () => {
    const {longDf} = await demo();
    const run = await runKinetics(longDf, kineticsOptions(longDf));
    expect(run.result.analytes.length, 2);
    expect(run.result.analytes.map((a) => a.analyte).sort().join(', '), 'Ala6 Hp, ST-HP');
    const byName = new Map(run.result.analytes.map((a) => [a.analyte, a]));
    // Ala6 Hp is the study's alanine control: it binds nothing, and the fit says so
    expect(byName.get('Ala6 Hp')!.status, 'no_binding');
    // ST-HP binds: KD 3.2 µM, inside the 1.9-30 µM the run injected. Read as nanomolar, which
    // allotropy's reader would, it would come back 1000x off and outside its own titration.
    const st = byName.get('ST-HP')!;
    expect(st.KD !== null && st.KD > 1e-6 && st.KD < 1e-5, true);
    expect(st.ka !== null && st.kd !== null, true);
    // the startup cycles inject buffer and each analyte has blanks of its own: neither is fitted,
    // and no cycle is left without a concentration, which a run with no layout would be
    const counts = new Map<string, number>();
    for (const c of run.result.cycles) counts.set(c.status, (counts.get(c.status) ?? 0) + 1);
    // the two startup cycles and each analyte's two buffer cycles are blanks; four cycles of the
    // control never rise above their baseline. No cycle is left without a concentration, which
    // every cycle of a run with no layout would be.
    expect([...counts].map(([k, v]) => `${k}=${v}`).sort().join(' '), 'blank=6 fitted=8 no_response=4');
  });

  test('Parse: a cycle\'s curve', async () => {
    const {longDf} = await demo();
    const cycle = cyclesFromLongDf(longDf).find((c) => c.cycle === 1)!;
    // the subtracted curve is stored point by point, from 0.1 s at 10 Hz
    expect(cycle.t.length, 5556);
    expect(near(cycle.t[0], 0.1), true);
    expect(near(cycle.t[1] - cycle.t[0], 0.1), true);
    expect(near(cycle.t[cycle.t.length - 1], 555.6), true);
    // times are float32 in the file: rounding keeps every curve of a cycle on one axis
    expect(cycle.t.every((t, i) => i === 0 || t > cycle.t[i - 1]), true);
    expect(near(cycle.y[0], 1814.16, 0.01), true);
  });
});

/** Equal to within `tol` of `b`, relative (absolute when `b` is 0). */
function near(a: number, b: number, tol = 1e-6): boolean {
  return Math.abs(a - b) <= tol * (Math.abs(b) || 1);
}

/** The demo file with its `ConcUnit` (`\u00b5M`) overwritten by another unit of two characters. */
async function demoWithUnit(unit: string): Promise<Uint8Array> {
  return demoRestated('ConcUnit=\u00b5M', `ConcUnit=${unit}`);
}

/** The demo file with the first `from` in it overwritten by `to`, of the same length. */
async function demoRestated(from: string, to: string): Promise<Uint8Array> {
  const bytes = new Uint8Array(await _package.files.readAsBytes(BLR));
  const key = Array.from(from, (c) => c.charCodeAt(0));
  const at = bytes.findIndex((_, i) => key.every((b, k) => bytes[i + k] === b));
  if (at < 0 || to.length !== from.length)
    throw new Error(`cannot restate "${from}" of the demo file`);
  bytes.set(Array.from(to, (c) => c.charCodeAt(0)), at);
  return bytes;
}
