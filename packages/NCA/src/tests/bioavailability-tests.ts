/**
 * Adapter — bioavailability (F%) category (per-row-route Slice D, AD-6).
 *
 * @see files/rat_multiroute_bioavailability.csv (PKNCA reference)
 *
 * AC-D1 is pinned to the **stored reference columns** (rule 16 / R2-N3): the
 * fixture CSV carries per-stratum `dn_AUC`, `iv_dn_AUC` and `F_pct`. We build a
 * per-subject results frame from those stored `dn_AUC` / `iv_dn_AUC` numbers
 * (one subject per non-IV stratum, one IV reference subject per sex) and assert
 * `computeBioavailability` reproduces the stored `F_pct` — so the ratio math is
 * validated against the real reference output, not a re-derivation.
 *
 * Also covers AC-D2 (no-IV stratum → NaN + warning), AC-D3 (F% > 100 uncapped),
 * arithmetic-vs-geometric `denominatorStat`, and AC-D4 (`aggregateNcaResults`
 * unmodified — no regression to per-compound aggregation).
 *
 * **Footgun gate:** `expect(cond === expected, true, msg)` form throughout.
 */

import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {category, test, expect, expectFloat, before} from '@datagrok-libraries/test/src/test';

import {computeBioavailability, IV_REF_CAUSE_COL, F_STRATIFY_TAG} from '../adapter/bioavailability';
import type {DenominatorStat} from '../adapter/bioavailability';
import {aggregateNcaResults} from '../adapter/results-aggregator';
import {unmappedGridColumns} from '../views/results-view';

const FIXTURE = 'System:AppData/Nca/rat_multiroute_bioavailability.csv';

/** Reference stratum rows parsed from the bundled CSV. */
interface RefRow {
  route: string; sex: string; dose: number;
  dnAuc: number; ivDnAuc: number; fPct: number;
}

async function loadReferenceRows(): Promise<RefRow[]> {
  const csv = await grok.dapi.files.readAsText(FIXTURE);
  const df = DG.DataFrame.fromCsv(csv);
  const rows: RefRow[] = [];
  for (let i = 0; i < df.rowCount; i++) {
    rows.push({
      route: String(df.col('Route')!.get(i)),
      sex: String(df.col('Sex')!.get(i)),
      dose: df.col('Dose_mg_kg')!.get(i) as number,
      dnAuc: df.col('dn_AUC')!.get(i) as number,
      ivDnAuc: df.col('iv_dn_AUC')!.get(i) as number,
      fPct: df.col('F_pct')!.get(i) as number,
    });
  }
  return rows;
}

/**
 * Build a per-subject NCA results frame from the reference stratum rows:
 *  - one subject per non-IV stratum with `AUC_INF = dn_AUC × Dose` (so its
 *    dose-normalized AUCinf equals the stored stratum `dn_AUC`),
 *  - one IV reference subject per sex with `AUC_INF = iv_dn_AUC × 1` at IV
 *    dose 1 (so the IV stratum mean equals the stored `iv_dn_AUC`).
 */
function resultsFromReference(rows: RefRow[]): DG.DataFrame {
  const route: string[] = [];
  const sex: string[] = [];
  const dose: number[] = [];
  const aucInf: number[] = [];

  const ivBySex = new Map<string, number>();
  for (const r of rows) ivBySex.set(r.sex, r.ivDnAuc);
  for (const [s, ivDn] of ivBySex) {
    route.push('IV-bolus'); sex.push(s); dose.push(1); aucInf.push(ivDn * 1);
  }
  for (const r of rows) {
    route.push(r.route); sex.push(r.sex); dose.push(r.dose); aucInf.push(r.dnAuc * r.dose);
  }

  return DG.DataFrame.fromColumns([
    DG.Column.fromStrings('ROUTE', route),
    DG.Column.fromStrings('SEX', sex),
    DG.Column.fromFloat64Array('Dose_mg_kg', Float64Array.from(dose)),
    DG.Column.fromFloat64Array('AUC_INF', Float64Array.from(aucInf)),
  ]);
}

category('Adapter: bioavailability (F%)', () => {
  let refRows: RefRow[] = [];
  before(async () => {
    refRows = await loadReferenceRows();
  });

  // BUG-12 drift guard: every column of the REAL computed table must resolve in
  // BIOAVAIL_FIXED, or configureBioavailabilityGrid leaves it with a raw header
  // and DG's generic stats tooltip. Only the caller's stratify columns are
  // exempt (user-named, self-describing).
  test('BUG-12: every F% table column has a presentation entry', async () => {
    const results = resultsFromReference(refRows);
    const {table} = computeBioavailability(results, {doseCol: 'Dose_mg_kg', stratifyCols: ['SEX']});
    const unmapped = unmappedGridColumns(table, 'bioavailability', ['SEX']);
    expect(unmapped.length, 0,
      `F% columns with no BIOAVAIL_FIXED entry: [${unmapped.join(', ')}]`);
  });

  test('F-S5.2: N and N (IV ref.) count each side of every %F ratio', async () => {
    const results = resultsFromReference(refRows);
    const {table} = computeBioavailability(results, {doseCol: 'Dose_mg_kg', stratifyCols: ['SEX']});
    const n = table.col('N')!;
    const ivN = table.col('IV_N')!;
    expect(n !== null && ivN !== null, true, 'both N columns present');
    for (let i = 0; i < table.rowCount; i++) {
      expect(Number(n.get(i)) >= 1, true, `row ${i}: an EV cell has ≥ 1 contributor`);
      const f = Number(table.col('F_PCT')!.get(i));
      if (Number.isFinite(f)) expect(Number(ivN.get(i)) >= 1, true, `row ${i}: a finite %F has an IV reference`);
    }
  });

  test('AC-D1: reproduces stored stratum F_pct (sex-stratified, arithmetic)', async () => {
    expect(refRows.length > 0, true, 'reference rows loaded');
    const results = resultsFromReference(refRows);
    const {table} = computeBioavailability(results, {doseCol: 'Dose_mg_kg', stratifyCols: ['SEX']});

    // Index the output by route|sex|dose for lookup.
    const idx = new Map<string, number>();
    for (let i = 0; i < table.rowCount; i++) {
      const k = `${table.col('ROUTE')!.get(i)}|${table.col('SEX')!.get(i)}|${table.col('DOSE')!.get(i)}`;
      idx.set(k, i);
    }
    for (const r of refRows) {
      const k = `${r.route}|${r.sex}|${r.dose}`;
      const row = idx.get(k);
      expect(row !== undefined, true, `output row for ${k} missing`);
      const got = table.col('F_PCT')!.get(row!) as number;
      // Pure arithmetic from the same stored numbers → tight tolerance.
      expectFloat(got, r.fPct, Math.abs(r.fPct) * 1e-6, `F_pct for ${k}`);
      // Provenance: stored IV denominator reproduced (R2-N3).
      expectFloat(table.col('IV_DN_AUC')!.get(row!) as number, r.ivDnAuc,
        Math.abs(r.ivDnAuc) * 1e-6, `iv_dn_AUC for ${k}`);
    }
    // Spot-check the headline strata explicitly.
    const f5 = idx.get('PO|F|5')!;
    expectFloat(table.col('F_PCT')!.get(f5) as number, 43.0677728553402, 0.01, 'PO/F/5 = 43.07');
    const m5 = idx.get('PO|M|5')!;
    expectFloat(table.col('F_PCT')!.get(m5) as number, 31.9451449763666, 0.01, 'PO/M/5 = 31.95');
  });

  test('AC-D3: F% > 100 reported uncapped (SC/F/25 = 117.5)', async () => {
    const results = resultsFromReference(refRows);
    const {table} = computeBioavailability(results, {doseCol: 'Dose_mg_kg', stratifyCols: ['SEX']});
    let found = false;
    for (let i = 0; i < table.rowCount; i++) {
      if (table.col('ROUTE')!.get(i) === 'SC' && table.col('SEX')!.get(i) === 'F' &&
          table.col('DOSE')!.get(i) === 25) {
        found = true;
        expectFloat(table.col('F_PCT')!.get(i) as number, 117.505634161016, 0.01, 'SC/F/25 uncapped > 100');
      }
    }
    expect(found, true, 'SC/F/25 stratum present');
  });

  test('AC-D2: stratum with no IV arm → F% NaN + NO_IV_REFERENCE_FOR_STRATUM', async () => {
    // PO/M with no IV-M subject present.
    const results = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('ROUTE', ['IV-bolus', 'PO']),
      DG.Column.fromStrings('SEX', ['F', 'M']),
      DG.Column.fromFloat64Array('Dose_mg_kg', Float64Array.from([1, 5])),
      DG.Column.fromFloat64Array('AUC_INF', Float64Array.from([2.0, 4.0])),
    ]);
    const {table, warnings} = computeBioavailability(results, {doseCol: 'Dose_mg_kg', stratifyCols: ['SEX']});
    expect(warnings.some((w) => w.code === 'NO_IV_REFERENCE_FOR_STRATUM'), true, 'no-IV warning raised');
    // The PO/M row F% must be NaN (no pooled fallback).
    let nanSeen = false;
    for (let i = 0; i < table.rowCount; i++) {
      if (table.col('SEX')!.get(i) === 'M')
        nanSeen = table.col('F_PCT')!.isNone(i);
    }
    expect(nanSeen, true, 'PO/M F% is NaN with no IV-M reference');
  });

  test('denominatorStat: geometric mean differs from arithmetic on skewed IV arm', async () => {
    // Two IV-F subjects dn = {1, 4}: arith mean = 2.5, geo mean = 2.0.
    const results = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('ROUTE', ['IV-bolus', 'IV-bolus', 'PO']),
      DG.Column.fromStrings('SEX', ['F', 'F', 'F']),
      DG.Column.fromFloat64Array('Dose_mg_kg', Float64Array.from([1, 1, 1])),
      DG.Column.fromFloat64Array('AUC_INF', Float64Array.from([1, 4, 2])),
    ]);
    const base = {doseCol: 'Dose_mg_kg', stratifyCols: ['SEX']} as const;
    const arith = computeBioavailability(results, {...base, denominatorStat: 'mean'});
    const geo = computeBioavailability(results, {...base, denominatorStat: 'gmean'});
    // PO dn = 2 → F% arith = 2/2.5*100 = 80; geo = 2/2*100 = 100.
    expectFloat(arith.table.col('F_PCT')!.get(0) as number, 80, 0.001, 'arithmetic denominator');
    expectFloat(geo.table.col('F_PCT')!.get(0) as number, 100, 0.001, 'geometric denominator');
    expect(arith.denominatorStat, 'mean', 'arith stat surfaced');
    expect(geo.denominatorStat, 'gmean', 'geo stat surfaced');
  });

  // ── The three causes of a not-estimable %F (bioavailability-zero-iv-reference F1) ──
  //
  // Oracle: PKNCA 0.12.1 `pk.calc.f` (R/pk.calc.simple.R), printed from the installed
  // package during research:
  //   mask_zero <- is.na(auc1) | (auc1 <= 0) | is.na(dose2) | (dose2 <= 0) |
  //                is.na(dose1) | (dose1 <= 0)   → NA_real_
  // Measured probe calls: pk.calc.f(1, auc1=0, 1, auc2=5) = NA (AC-1.1),
  // pk.calc.f(1, auc1=-2, 1, auc2=5) = NA (AC-1.2), pk.calc.f(1, auc1=5, 1, auc2=0) = 0
  // (AC-1.6 — the mask has NO auc2 term, so a zero EV exposure is a real F of 0, not a
  // failure). GROUND_TRUTH, not a re-derivation.
  //
  // **Every test here pins `denominatorStat`.** Without the pin a cause-3 assertion passes
  // VACUOUSLY against unfixed code: under 'gmean' a non-positive IV set already yields NaN
  // and the pre-existing `!isFinite` guard already caught it, so only 'mean' exercises the
  // new predicate. `AUC_INF` is written directly here, so no BLQ rule is in the path (the
  // engine paths are T5 / T5b / T5c in the pipeline-level tests).

  /** A one-stratum frame: IV rows with the given AUC∞ (NaN = not estimable) at dose 1, and
   *  one PO row with a positive AUC∞ at dose 1 — so the EV numerator is never the variable
   *  under test. */
  function ivFrame(ivAucs: ReadonlyArray<number>, opts: {ivDose?: number; evAuc?: number} = {}): DG.DataFrame {
    const route = [...ivAucs.map(() => 'IV-bolus'), 'PO'];
    const dose = [...ivAucs.map(() => opts.ivDose ?? 1), 1];
    const auc = [...ivAucs, opts.evAuc ?? 2];
    return DG.DataFrame.fromColumns([
      DG.Column.fromStrings('ROUTE', route),
      DG.Column.fromStrings('SEX', route.map(() => 'F')),
      DG.Column.fromFloat64Array('Dose_mg_kg', Float64Array.from(dose)),
      DG.Column.fromFloat64Array('AUC_INF', Float64Array.from(auc)),
    ]);
  }

  const runF = (df: DG.DataFrame, stat: DenominatorStat): ReturnType<typeof computeBioavailability> =>
    computeBioavailability(df, {doseCol: 'Dose_mg_kg', stratifyCols: ['SEX'], denominatorStat: stat});

  /** The PO row's cause code, '' when %F is a number. */
  const causeAt = (t: DG.DataFrame, row: number): string => {
    const c = t.col(IV_REF_CAUSE_COL)!;
    return c.isNone(row) ? '' : c.getString(row);
  };

  test('AC-1.1: a ZERO IV reference → %F not estimable, cause IV_REFERENCE_NOT_POSITIVE', async () => {
    const {table, warnings} = runF(ivFrame([0, 0]), 'mean');
    expect(table.rowCount, 1, 'one PO stratum row');
    expect(table.col('F_PCT')!.isNone(0), true, '%F is not estimable (was +Infinity)');
    expect(causeAt(table, 0), 'IV_REFERENCE_NOT_POSITIVE', 'cause 3');
    expect(table.col('IV_DN_AUC')!.get(0), 0, 'the reference still shows the 0 it is');
    expect(warnings.some((w) => w.code === 'IV_REFERENCE_NOT_POSITIVE'), true, 'cause-3 warning raised');
    expect(warnings.some((w) => w.code === 'NO_IV_REFERENCE_FOR_STRATUM'), false,
      'NOT reported as a missing IV arm — the arm is present');
  });

  test('AC-1.2: a NEGATIVE IV reference → the same cause (PKNCA masks auc1 <= 0)', async () => {
    // Today this row gives a number (a negative %F). Declared change, user decision D4.
    const {table} = runF(ivFrame([-2]), 'mean');
    expect(table.col('F_PCT')!.isNone(0), true, '%F not estimable, not a negative number');
    expect(causeAt(table, 0), 'IV_REFERENCE_NOT_POSITIVE', 'cause 3 covers a negative reference');
  });

  test('AC-1.2b: IV rows whose dose is missing or ≤ 0 → cause 2, not "no IV arm"', async () => {
    // D5: the animal WAS dosed IV; the dose value is what is unusable.
    const {table, warnings} = runF(ivFrame([4, 4], {ivDose: 0}), 'mean');
    expect(table.col('F_PCT')!.isNone(0), true, '%F not estimable');
    expect(causeAt(table, 0), 'IV_REFERENCE_NOT_ESTIMABLE', 'cause 2');
    const w = warnings.find((x) => x.code === 'IV_REFERENCE_NOT_ESTIMABLE');
    expect(w !== undefined, true, 'cause-2 warning raised');
    expect(w!.message.includes('usable dose'), true, `the message names the dose: ${w?.message}`);
  });

  test('AC-1.3: the statistic cannot hide it — a zero reference is cause 3 under gmean too', async () => {
    const {table} = runF(ivFrame([0, 0]), 'gmean');
    expect(table.col('F_PCT')!.isNone(0), true, '%F not estimable under gmean');
    expect(causeAt(table, 0), 'IV_REFERENCE_NOT_POSITIVE', 'same cause as under mean');
  });

  test('AC-1.4: IV rows present but no estimable AUC∞ → IV_REFERENCE_NOT_ESTIMABLE, IV_N = 0', async () => {
    const {table, warnings} = runF(ivFrame([NaN, NaN]), 'mean');
    expect(table.col('F_PCT')!.isNone(0), true, '%F not estimable');
    expect(causeAt(table, 0), 'IV_REFERENCE_NOT_ESTIMABLE', 'cause 2');
    expect(table.col('IV_N')!.get(0), 0, 'no IV animal feeds the reference');
    expect(table.col('IV_N_TOTAL')!.get(0), 2, 'but the stratum HAS two IV animals');
    const w = warnings.find((x) => x.code === 'IV_REFERENCE_NOT_ESTIMABLE');
    expect(w!.message.includes('AUC∞'), true, `the message names the AUC: ${w?.message}`);
  });

  test('AC-1.5: no IV row at all → NO_IV_REFERENCE_FOR_STRATUM (cause 1, unchanged)', async () => {
    const {table, warnings} = runF(ivFrame([]), 'mean');
    expect(causeAt(table, 0), 'NO_IV_REFERENCE_FOR_STRATUM', 'cause 1');
    expect(table.col('IV_N_TOTAL')!.get(0), 0, 'census is zero');
    const w = warnings.find((x) => x.code === 'NO_IV_REFERENCE_FOR_STRATUM');
    // Byte-identical to the pre-fix text: persisted caches and flow consumers match it.
    expect(w!.message.startsWith('No IV arm for stratum'), true, `cause-1 wording kept: ${w?.message}`);
  });

  test('AC-1.6: a ZERO EV numerator against a live reference → %F = 0, no warning', async () => {
    // GROUND_TRUTH: pk.calc.f(1, auc1=5, 1, auc2=0) = 0. A zero extravascular exposure is a
    // real finding (no absorption), NOT a failure — this pins against a "symmetric" guard
    // being written later.
    const {table, warnings} = runF(ivFrame([5], {evAuc: 0}), 'mean');
    expect(table.col('F_PCT')!.isNone(0), false, '%F exists');
    expect(table.col('F_PCT')!.get(0), 0, '%F is exactly 0');
    expect(causeAt(table, 0), '', 'no cause');
    expect(warnings.length, 0, 'no warning for a real zero');
  });

  test('AC-1.9 (D8): a partly estimable IV arm keeps its %F and says so', async () => {
    const {table, warnings} = runF(ivFrame([4, NaN, NaN]), 'mean');
    expect(table.col('F_PCT')!.isNone(0), false, '%F stands on the estimable animal');
    expect(table.col('F_PCT')!.get(0), 50, '2 / 4 × 100 — the number is unchanged by the disclosure');
    expect(table.col('IV_N')!.get(0), 1, 'one animal feeds the reference');
    expect(table.col('IV_N_TOTAL')!.get(0), 3, 'three IV animals in the stratum');
    expect(causeAt(table, 0), '', 'a qualifier, not a cause — %F exists');
    const w = warnings.find((x) => x.code === 'IV_REFERENCE_PARTIAL');
    expect(w !== undefined, true, 'partial-reference warning raised');
    expect(w!.message.includes('1 of 3'), true, `the message carries N of M: ${w?.message}`);
    // An all-estimable arm raises none.
    const full = runF(ivFrame([4, 4]), 'mean');
    expect(full.table.col('IV_N')!.get(0), full.table.col('IV_N_TOTAL')!.get(0), 'IV_N = IV_N_TOTAL');
    expect(full.warnings.some((x) => x.code === 'IV_REFERENCE_PARTIAL'), false, 'no partial warning');
  });

  test('T1b: mixed IV arm, a tiny reference, and an all-zero gmean set', async () => {
    // A mixed arm: the reference equals the survivor under BOTH statistics (one value).
    for (const stat of ['mean', 'gmean'] as const) {
      const {table} = runF(ivFrame([4, NaN]), stat);
      expect(table.col('IV_N')!.get(0), 1, `${stat}: one contributor`);
      expect(table.col('IV_N_TOTAL')!.get(0), 2, `${stat}: two IV animals`);
      expectFloat(table.col('IV_DN_AUC')!.get(0) as number, 4, 1e-9, `${stat}: reference = the survivor`);
    }
    // A near-zero reference is ACCEPTED and gives a huge %F — PKNCA does not flag it either
    // (pk.calc.f with auc1 = 1e-6 returns 5e+06). This documents the gap (REGISTRY P6), it
    // does not fix it: there is no cited cutoff for "too small to divide by".
    const tiny = runF(ivFrame([1e-12]), 'mean');
    expect(tiny.table.col('F_PCT')!.isNone(0), false, 'a tiny positive reference still divides');
    expect(tiny.table.col('F_PCT')!.get(0) > 1e12, true, 'and yields a huge %F, unflagged');
    expect(causeAt(tiny.table, 0), '', 'no cause — it is positive and finite');
    // An all-zero IV set under gmean: cause 3, and never a -Infinity %F.
    const gz = runF(ivFrame([0, 0]), 'gmean');
    expect(gz.table.col('F_PCT')!.isNone(0), true, 'gmean all-zero → not estimable');
    expect(Number.isFinite(gz.table.col('F_PCT')!.get(0) as number) === false ||
      gz.table.col('F_PCT')!.isNone(0), true, 'never -Infinity');
  });

  test('AC-2.4 (D6): a gmean EV arm with no positive exposure → %F NE with an EMPTY cause', async () => {
    // The precondition behind the pipeline's own neutral EV reason. Under 'gmean'
    // `centralTendency` DROPS non-positive values (research Finding 8), so an EV arm whose
    // every AUC∞ is 0 has an empty dn pool and no %F — while the IV reference is alive and
    // well. The failure is on the NUMERATOR side, so NO IV-reference cause may be written:
    // claiming one would blame a reference that is fine (D6).
    const {table, warnings} = runF(ivFrame([5], {evAuc: 0}), 'gmean');
    expect(table.col('F_PCT')!.isNone(0), true, 'no %F: the EV pool has no positive value');
    expect(causeAt(table, 0), '', 'EMPTY cause — the IV reference is not at fault');
    expect(warnings.some((w) => w.code.startsWith('IV_REF') || w.code === 'NO_IV_REFERENCE_FOR_STRATUM'),
      false, `no IV-reference warning: ${warnings.map((w) => w.code).join(', ')}`);
    // Live, and the geometric form of it: `exp(mean(log x))` of a single 5 measures
    // 4.999999999999999, so this is a tolerance, not an equality.
    expectFloat(table.col('IV_DN_AUC')!.get(0) as number, 5, 1e-12, 'the reference itself is live');
    // Under the shipped default the same frame is a real %F of 0 (AC-1.6) — the two statistics
    // disagree here, which is why D6 gives this state its own wording instead of a cause code.
    // `pipeline-summary.ts` maps exactly this state (non-finite %F + empty cause) to
    // 'extravascular exposure not estimable'; no shipped caller selects 'gmean', so that
    // mapping has no end-to-end path today (tracked, not silently assumed).
    expect(runF(ivFrame([5], {evAuc: 0}), 'mean').table.col('F_PCT')!.get(0), 0, 'mean keeps the zero');
  });

  test('AC-F4b: the stratify keys ride the table, so a reader never guesses them from the column order',
    async () => {
      // The %F cell tooltip names a row's stratum. It reads this stamp (`F_STRATIFY_TAG`),
      // NOT "every column before DOSE except ROUTE" — the positional reconstruction that broke
      // the moment a column moved, and the drift this whole cause vocabulary exists to remove.
      const {table} = runF(ivFrame([4]), 'mean');
      expect(table.getTag(F_STRATIFY_TAG), 'SEX', 'the producer stamps its own stratify keys');
      // Unstratified: an empty stamp, so the reader falls back to the compound-level wording.
      const flat = computeBioavailability(ivFrame([4]), {doseCol: 'Dose_mg_kg', stratifyCols: []});
      expect(flat.table.getTag(F_STRATIFY_TAG), '', 'no keys ⇒ empty stamp, never a guessed label');
    });

  test('AC-D4: aggregateNcaResults unmodified — single-key per-group mean still works', async () => {
    const df = DG.DataFrame.fromColumns([
      DG.Column.fromStrings('COMPOUND', ['X', 'X', 'Y']),
      DG.Column.fromFloat64Array('CL', Float64Array.from([1.0, 3.0, 5.0])),
    ]);
    const agg = aggregateNcaResults(df, 'COMPOUND', {params: ['CL']});
    expect(agg.col('MEAN_CL') !== null, true, 'MEAN_CL present');
    // X mean = 2.0, Y mean = 5.0 — order is groupBy-native, so look both up.
    const means = new Map<string, number>();
    for (let i = 0; i < agg.rowCount; i++)
      means.set(String(agg.col('COMPOUND')!.get(i)), agg.col('MEAN_CL')!.get(i) as number);
    expectFloat(means.get('X')!, 2.0, 1e-9, 'X mean unchanged');
    expectFloat(means.get('Y')!, 5.0, 1e-9, 'Y mean unchanged');
  });
});
