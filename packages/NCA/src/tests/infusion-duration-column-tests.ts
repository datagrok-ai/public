/**
 * BUG-INFUSION-COLUMN-IGNORED + IMPL-GAP-PIPE-SAVE-INFUSION-RECIPE.
 *
 * Two defects, one symptom: an IV-infusion analysis whose duration comes from a per-row COLUMN
 * computed as an infusion with NO duration, so MRT and Vss lost the −T_inf/2 correction with no
 * warning (thesis #4 — a wrong number that looks fine).
 *
 *   (a) the app: `buildContract` (views/nca-mapping-pane.ts) had no infusion-duration parameter, so
 *       the contract never gained `observations.infusionDuration` and the extractor fell back to the
 *       dialog scalar (0 → null). The pipeline's own builder (`contractFor`) always put the column
 *       on the contract, so pipeline and app disagreed on the same data and the same mapping.
 *   (b) the save: `recipeFor` (pipeline/pipeline-save.ts) hard-coded `infusionSource: 'value'` with a
 *       0 scalar even when the mapping carried `infusionDuration`, so a pipeline-saved infusion
 *       analysis REOPENED as a bolus — a second route to the same wrong MRT, plus a Setup
 *       fingerprint that no longer matched the run that produced the numbers.
 *
 * **The oracle is the physics, not a pinned number.** For an IV infusion of duration T,
 * MRT = AUMC/AUC − T/2 (the mean residence time of the dose, corrected for the delivery window).
 * So the three recipes below must stand in one exact relation, whatever the fixture's absolute
 * values are: column-mode (T from `InfusionDuration_hr`) == value-mode (T = 0.5 h, the demo's
 * ratified workaround, PD-5) == no-duration-mode − T/2. Assertion 3 is what failed before the fix.
 *
 * Fixture: `demo-studies/demo_study5_dgk0007_rat_iv_infusion.csv` — 12 rat profiles, `Route` =
 * "IV infusion", a constant `InfusionDuration_hr` = 0.5 and `Time_hr` already in hours, so
 * T_inf/2 = 0.25 h exactly and the expected shift needs no unit reasoning.
 *
 * **Runtime.** Needs the live DG runtime (the mapping pane docks into a real `DG.TableView`); runs
 * under `grok test --host local`.
 */

import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';

import {loadSampleByName, mountAnalysisIntoView} from '../views/nca-launch';
import type {ComputeCallbackCtx} from '../views/nca-mapping-pane';
import type {AnalysisRecipe} from '../adapter';
import {detectPipelineMapping, mappingGaps} from '../pipeline/pipeline-mapping';
import {recipeFor} from '../pipeline/pipeline-save';

const FIXTURE = 'demo-studies/demo_study5_dgk0007_rat_iv_infusion.csv';
const DURATION_COL = 'InfusionDuration_hr';
/** The fixture's own infusion duration, in hours (constant across its 12 profiles). */
const T_INF_H = 0.5;
/** MRT = AUMC/AUC − T_inf/2, so dropping the duration inflates MRT by exactly this. */
const MRT_SHIFT_H = T_INF_H / 2;
/** `parseRules('')` = the shipped defaults (`pipeline-compute.ts:149`); the rules are not under test. */
const RULES_JSON = '';
/** Derived minute-unit copies of time and duration, for the rescale test. */
const TIME_MIN_COL = 'Time_min';
const DURATION_MIN_COL = 'InfusionDuration_min';

/** Per-subject MRT of one compute, keyed by subject — the quantity both defects corrupted. */
type MrtBySubject = Map<string, number>;

/** Mount a pane on a clone of `df`, replay `recipe`, compute once, return MRT per subject. */
async function mrtOf(df: DG.DataFrame, recipe: AnalysisRecipe): Promise<MrtBySubject> {
  const view = grok.shell.addTableView(df.clone());
  let captured: ComputeCallbackCtx | null = null;
  try {
    const handle = mountAnalysisIntoView(view, view.dataFrame, {
      recipe, rules: recipe.ncaRules, onComputed: (c) => {captured = c;},
    });
    // Let the deferred autodetect / sex auto-bind settle before compute (roundTrip does the same).
    await new Promise((r) => setTimeout(r, 60));
    handle.triggerCompute({silent: true});
  } finally {
    view.close();
  }
  const ctx = captured as ComputeCallbackCtx | null;
  if (ctx === null) throw new Error('compute produced no context — the pane blocked before computing');
  const out: MrtBySubject = new Map();
  for (const p of ctx.perProfile) out.set(String(p.index.subjectKey), p.result.values.mrt);
  return out;
}

/** Assert two computes agree on MRT subject by subject, offset by `shift` hours. */
function expectMrtShift(a: MrtBySubject, b: MrtBySubject, shift: number, what: string): void {
  expect(a.size > 0, true, `${what}: no profiles computed`);
  expect(a.size, b.size, `${what}: profile counts differ`);
  for (const [subject, mrtA] of a) {
    const mrtB = b.get(subject);
    if (mrtB === undefined) throw new Error(`${what}: subject ${subject} missing from the other compute`);
    // Both NaN (a failed profile) is agreement; one NaN is not.
    if (Number.isNaN(mrtA) && Number.isNaN(mrtB)) continue;
    const delta = mrtA - mrtB;
    expect(Math.abs(delta - shift) < 1e-6, true,
      `${what}: subject ${subject} MRT ${mrtA} vs ${mrtB} — delta ${delta} h, expected ${shift} h`);
  }
}

category('NCA Studies: infusion duration from a column (BUG-INFUSION-COLUMN-IGNORED)', () => {
  /** The three recipes under test, built from ONE autodetected mapping so only the infusion differs. */
  async function recipes(): Promise<{
    df: DG.DataFrame; column: AnalysisRecipe; value: AnalysisRecipe; none: AnalysisRecipe;
  }> {
    const df = await loadSampleByName(FIXTURE);
    expect(df.col(DURATION_COL) !== null, true, `fixture lost its '${DURATION_COL}' column`);
    const det = detectPipelineMapping(df);
    if (det.mapping === null) throw new Error(`mapping not detected: ${det.issues.join('; ')}`);
    const gaps = mappingGaps(det.mapping);
    expect(gaps.length, 0, `autodetected mapping leaves ${gaps.join(', ')} open`);
    // The pipeline's own mapping for this study (demoMappingOf does exactly this).
    const withDuration = {...det.mapping, infusionDuration: DURATION_COL};
    const column = recipeFor(withDuration, RULES_JSON, false);
    const base = recipeFor(det.mapping, RULES_JSON, false);
    return {
      df,
      column,
      // The demo's ratified workaround (PD-5): the SAME duration as a uniform scalar.
      value: {...base, columns: {...base.columns, infusionSource: 'value' as const,
        infusionDurationCol: null, infusionDurationScalar: T_INF_H}},
      // No duration at all — the state both defects silently produced.
      none: {...base, columns: {...base.columns, infusionSource: 'value' as const,
        infusionDurationCol: null, infusionDurationScalar: 0}},
    };
  }

  test('recipeFor carries a mapped infusion-duration column (IMPL-GAP-PIPE-SAVE-INFUSION-RECIPE)',
    async () => {
      const {column} = await recipes();
      // Defect (b): both of these read 'value' / null before the fix, so reopening computed a bolus.
      expect(column.columns.infusionSource, 'column',
        'a mapping with infusionDuration must save as a column source, else the reopen is a bolus');
      expect(column.columns.infusionDurationCol, DURATION_COL,
        'the saved recipe must name the duration column the pipeline computed with');
    });

  test('a mapped duration column gives the same MRT as the same duration as a scalar', async () => {
    const {df, column, value} = await recipes();
    // Defect (a): before the fix the column path silently equalled the NO-duration path instead.
    expectMrtShift(await mrtOf(df, column), await mrtOf(df, value), 0, 'column vs value');
  });

  test('dropping the duration inflates MRT by exactly T_inf/2 (the defect it hid)', async () => {
    const {df, column, none} = await recipes();
    // The size of the silent error: 0.25 h on this fixture. Pins the direction too — a duration can
    // only SHORTEN mean residence time, so `none` must be the larger of the two.
    expectMrtShift(await mrtOf(df, none), await mrtOf(df, column), MRT_SHIFT_H, 'no duration vs column');
  });

  // The duration spec carries NO `units` on either builder: it is read in the SOURCE time unit and
  // `scaleProfileInputs` rescales it with the time factor. On this fixture that factor is 1 (hours),
  // so the three tests above would pass even if the duration were NOT rescaled. This one is the only
  // check of the "no units, rescaled with time" contract: the same study in minutes must give the
  // same MRT in hours. Without the rescale a 30-minute duration would be read as 30 HOURS.
  test('a duration column is rescaled with time: the same study in minutes gives the same MRT',
    async () => {
      const {df, column} = await recipes();
      const det = detectPipelineMapping(df);
      if (det.mapping === null) throw new Error('mapping not detected');
      const m = det.mapping;
      const inMinutes = df.clone();
      const toMinutes = (src: string, dst: string): void => {
        const s = inMinutes.col(src)!;
        inMinutes.columns.addNewFloat(dst).init((i) => s.get(i) * 60);
      };
      toMinutes(m.time, TIME_MIN_COL);
      toMinutes(DURATION_COL, DURATION_MIN_COL);
      const minutes = recipeFor({...m, time: TIME_MIN_COL, infusionDuration: DURATION_MIN_COL,
        units: {...m.units, time: 'min'}}, RULES_JSON, false);
      expect(minutes.units.time, 'min', 'the minutes recipe must declare its time unit');
      // MRT is reported in hours on both runs, so the two must agree exactly, not by a factor.
      expectMrtShift(await mrtOf(inMinutes, minutes), await mrtOf(df, column), 0, 'minutes vs hours');
    });
});
