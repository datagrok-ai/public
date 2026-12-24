/**
 * Bioavailability (F%) — cross-stratum reference-ratio primitive.
 *
 * **Why this is a NEW module, not `aggregateNcaResults`.** `aggregateNcaResults`
 * does *within-group* arithmetic (mean / SD / %CV / N) via the native
 * `groupBy().aggregate()`. F% is intrinsically a *cross-group* ratio: each
 * extravascular stratum's dose-normalized AUCinf divided by the **IV arm's**
 * dose-normalized AUCinf of the **same sex** (+ optional covariates). The native
 * aggregator cannot divide stratum A by stratum B, so this is a separate
 * primitive; `aggregateNcaResults` is untouched (no regression — AD-6 / AC-D4).
 *
 * **Correct layering (not vendored math).** The per-profile primitives this
 * consumes (AUCinf, dose-normalization) are sci-comp's. F% itself is a
 * cross-profile aggregate over DataFrame strata — DataFrame orchestration, which
 * CLAUDE.md places in this package. No core math is re-derived.
 *
 * **Scientific contract (AD-6):**
 *  - Denominator is **sex-stratified** (+ optional covariate keys). Pooling
 *    across sex reintroduces a real ~36% error (F iv_dn_AUC = 1.874 vs M = 2.549
 *    in the rat reference). Mandatory.
 *  - **Uncapped** — F% > 100 is real (SC/F/25 = 117.5%); never clamped.
 *  - %F of a stratum is **not estimable** (`F_pct` null, never a pooled / cross-stratum
 *    fallback) for one of THREE causes, each with its own warning code and the row's
 *    `IV_REF_CAUSE` (bioavailability-zero-iv-reference, D2):
 *    (1) `NO_IV_REFERENCE_FOR_STRATUM`: the stratum has no IV row at all;
 *    (2) `IV_REFERENCE_NOT_ESTIMABLE`: it has IV rows, but none with both an estimable
 *        AUC∞ and a usable dose (counted BEFORE the admission filter, so an all-BLQ IV
 *        arm is not reported as "no IV arm");
 *    (3) `IV_REFERENCE_NOT_POSITIVE`: the reference is formed but is not finite and > 0
 *        (zero or negative). PKNCA 0.12.1 `pk.calc.f` masks the same case to NA.
 *    {@link IV_REF_CAUSES} is the ONE vocabulary every reader takes its text from.
 *  - Reference statistic is `denominatorStat` (`'mean'` arithmetic by default —
 *    matches the validated fixture; `'gmean'` geometric is the log-normal/PKNCA
 *    alternative, R1-SF-5). Surfaced so a ratification flip needs no re-impl.
 */

import type * as DG from 'datagrok-api/dg';
import * as DGNS from 'datagrok-api/dg';

import {f64Column, numAt} from './adapter-utils';

/** Central-tendency statistic for the IV reference denominator (R1-SF-5). */
export type DenominatorStat = 'mean' | 'gmean';

export interface BioavailabilityOptions {
  /** AUCinf column in the results frame. Default `'AUC_INF'`. */
  readonly aucInfCol?: string;
  /** Per-subject dose column (carried metadata, e.g. `'Dose_mg_kg'`). Required. */
  readonly doseCol: string;
  /** Route column (writer output strings). Default `'ROUTE'`. Intravascular =
   *  values starting with `'IV'` (IV-bolus / IV-infusion). */
  readonly routeCol?: string;
  /** Stratification keys for matching the IV reference — sex is mandatory;
   *  append study covariates as needed. Default `['SEX']`. */
  readonly stratifyCols?: ReadonlyArray<string>;
  /** Central-tendency statistic for the IV denominator. Default `'mean'`. */
  readonly denominatorStat?: DenominatorStat;
  /**
   * The occasion column (tk-study-day-stratification F2), when it is one of `stratifyCols`
   * (same-occasion pairing of a repeat-dose design). An extravascular cell whose IV reference
   * exists only on another occasion takes that occasion's IV with a
   * `CROSS_OCCASION_IV_REFERENCE` warning naming both occasions (P6), and the table gains an
   * `IV_OCCASION` column.
   */
  readonly occasionCol?: string;
}

/** The F% table column carrying each row's not-estimable cause ({@link IvRefCause}), empty
 *  when %F is a number. The ONE name the pipeline, the study-grid tier and the %F grid read. */
export const IV_REF_CAUSE_COL = 'IV_REF_CAUSE';

/** Table tag on the F% table listing the stratify column names, `|`-joined in the order
 *  `computeBioavailability` keys its strata by — empty when the analysis is unstratified.
 *  A reader that must name a row's stratum (the %F cell tooltip) reads THIS, never the
 *  column order: the producer's `stratumKey` and the reader's label then cannot drift. */
export const F_STRATIFY_TAG = '.nca.fStratifyCols';

/** Why %F of a row is not estimable: the three causes (D2). The strings are a public
 *  vocabulary stored in two places (the table's `IV_REF_CAUSE` column and persisted tier
 *  warnings), so renaming one is a breaking change. */
export type IvRefCause =
  'NO_IV_REFERENCE_FOR_STRATUM' | 'IV_REFERENCE_NOT_ESTIMABLE' | 'IV_REFERENCE_NOT_POSITIVE';

/** Non-blocking qualifier on a %F that exists: fewer IV animals feed the reference than the
 *  stratum has (D8). Not a cause: `IV_REF_CAUSE` stays empty. */
export const IV_REFERENCE_PARTIAL = 'IV_REFERENCE_PARTIAL';

/** What a cause-2 IV arm lacks, when the adapter can tell: `'auc'` (no estimable AUC∞: the
 *  λz fit failed or review excluded it — the frame cannot say which), `'dose'` (no usable
 *  dose), `'both'` (each IV animal lacks one or the other, or both). */
export type IvRefMissing = 'auc' | 'dose' | 'both';

/** Context for a cause / qualifier sentence. */
export interface IvRefDetail {
  readonly missing?: IvRefMissing;
  /** IV animals feeding the reference (partial qualifier). */
  readonly n?: number;
  /** IV animals in the stratum (partial qualifier). */
  readonly total?: number;
}

/** The two text forms of one cause: the short pipeline `reason` (`F_PCT_REASON`) and one
 *  sentence `message` that names the stratum when given one (adapter warning, %F grid
 *  tooltip) and "this compound" when given null (study-grid tier). */
export interface IvRefText {
  readonly reason: string;
  readonly message: (stratum: string | null, detail?: IvRefDetail) => string;
}

const ivArmOf = (stratum: string | null): string =>
  stratum !== null ? `The IV arm of stratum ${stratum}` : 'The IV arm of this compound';

/** What a cause-2 arm lacks. `undefined` = the caller did not count (a reader that has the
 *  code but not the census): the neutral "or" form, which is true either way — never the
 *  `'both'` form, which would assert a fact nobody measured. */
const missingPhrase = (missing: IvRefMissing | undefined): string =>
  missing === 'auc' ? 'an estimable AUC∞ (λz not estimated, or excluded by review)' :
    missing === 'dose' ? 'a usable dose (missing or ≤ 0)' :
      missing === 'both' ? 'both an estimable AUC∞ and a usable dose' :
        'an estimable AUC∞ (λz not estimated, or excluded by review) or a usable dose';

/** The ONE vocabulary of the not-estimable causes and the partial qualifier: the adapter
 *  warning, the pipeline `F_PCT_REASON` / `F_PCT_NOTE`, the study-grid tier warning and the
 *  %F grid tooltip all read their text here, so the surfaces cannot drift. Cause 1 keeps its
 *  pre-existing reason and messages byte-identical (flow consumers match them). Cause 3 does
 *  not say "no exposure": it also covers a negative reference. */
export const IV_REF_CAUSES: Readonly<Record<IvRefCause | typeof IV_REFERENCE_PARTIAL, IvRefText>> =
  Object.freeze({
    NO_IV_REFERENCE_FOR_STRATUM: {
      reason: 'no IV reference',
      message: (stratum: string | null): string => stratum !== null ?
        `No IV arm for stratum ${stratum}; %F is undefined (NaN) for its ` +
        'extravascular subjects. Provide an IV reference for this stratum.' :
        'No IV reference arm for this compound — absolute %F is not estimable.',
    },
    IV_REFERENCE_NOT_ESTIMABLE: {
      reason: 'IV reference not estimable',
      message: (stratum: string | null, detail?: IvRefDetail): string =>
        `${ivArmOf(stratum)} has no animal with ${missingPhrase(detail?.missing)}; ` +
        'absolute %F is not estimable.',
    },
    IV_REFERENCE_NOT_POSITIVE: {
      reason: 'IV reference not positive',
      message: (stratum: string | null): string =>
        `${stratum !== null ? `The IV reference of stratum ${stratum}` : 'The IV reference of this compound'} ` +
        'is not positive (dose-normalized AUC∞ ≤ 0); absolute %F is not estimable.',
    },
    IV_REFERENCE_PARTIAL: {
      reason: 'partial IV reference',
      message: (stratum: string | null, detail?: IvRefDetail): string => {
        const of = detail?.n !== undefined && detail.total !== undefined ?
          `${detail.n} of ${detail.total} IV animals` : 'only part of the IV arm';
        return `${stratum !== null ? `The IV reference of stratum ${stratum}` : 'The IV reference of this compound'} ` +
          `uses ${of}; the others have no estimable AUC∞ or no usable dose.`;
      },
    },
  });

/** One stratum-level warning surfaced alongside the F% table. */
export interface BioavailabilityWarning {
  readonly code: IvRefCause | typeof IV_REFERENCE_PARTIAL | 'CROSS_OCCASION_IV_REFERENCE';
  readonly message: string;
  /** The stratum key that lacked an IV reference (e.g. `'SEX=M'`). */
  readonly stratum: string;
}

export interface BioavailabilityResult {
  /**
   * Stratum-level F% table: `ROUTE`, the stratify columns, `DOSE`, `DN_AUC`
   * (stratum central-tendency dose-normalized AUCinf), `N`, `IV_DN_AUC` (the matched
   * IV reference), `IV_N` (IV animals feeding it), `IV_N_TOTAL` (IV animals the stratum
   * has — D8), {@link IV_REF_CAUSE_COL} (why %F is not estimable, empty when it is a
   * number), `F_PCT`. One row per non-IV `{route, …stratify, dose}` cell.
   */
  readonly table: DG.DataFrame;
  /** Active denominator statistic (surfaced in the grid header). */
  readonly denominatorStat: DenominatorStat;
  /** Strata whose %F is not estimable (one per cause, {@link IV_REF_CAUSES}), strata whose
   *  reference rests on part of the IV arm (`IV_REFERENCE_PARTIAL`), and cross-occasion
   *  borrowings. */
  readonly warnings: BioavailabilityWarning[];
}

/** True when a route string denotes an intravascular case (IV-bolus / IV-infusion)
 *  — the IV/EV split %F is defined on. This is the SINGLE owner of the IV/EV
 *  classification for bioavailability: a row is "EV" (an F% is defined for it)
 *  exactly when this returns false. Exported so the compound-tier %F join
 *  (nca-analysis-open.ts) classifies rows by the identical rule (no parallel
 *  copy that could drift if the route convention changes). */
export function isIntravascular(routeStr: string): boolean {
  return routeStr.toUpperCase().startsWith('IV');
}

/** What %F means on an i.p. row (nca-ip-route F4) — ONE wording, read by the Bioavailability grid
 *  and the study grid cell tooltips. Absorption claim: Al Shoyaib et al. 2020, Pharm Res 37:12
 *  (molecules below ~5 kDa are absorbed predominantly via the portal system). */
export const IP_F_MEANING =
  'After i.p. dosing, F is absolute bioavailability against the IV reference. Small molecules ' +
  'absorbed from the peritoneum pass mainly into the portal vein, so F can include partial hepatic ' +
  'first pass, as well as loss at the injection site and any failed injections. Its absorption site ' +
  'and first-pass exposure differ from oral dosing, so it should not be read as an oral F.';

/** The %F meaning line for a row with this route label: {@link IP_F_MEANING} on an i.p. row, null
 *  on every other route. The ONE predicate both %F tooltips call, so the grids cannot disagree on
 *  which rows carry it (AC-4.1). */
export function fPctMeaningFor(routeLabel: string | null): string | null {
  return routeLabel === 'IP' ? IP_F_MEANING : null;
}

/** IV rows a stratum has, counted BEFORE the admission filter, and what the unusable ones
 *  lack. `total` is the D8 `IV_N_TOTAL` and the cause-1-vs-2 discriminator. */
interface IvCensus {total: number; noAuc: number; noDose: number}

/** What a cause-2 IV arm lacks, read off its census: `'auc'` / `'dose'` when every unusable
 *  animal lacks the same thing, `'both'` when they differ or an animal lacks both. */
function missingOf(census: IvCensus | undefined): IvRefMissing {
  if (census === undefined) return 'both';
  if (census.noDose === 0 && census.noAuc > 0) return 'auc';
  if (census.noAuc === 0 && census.noDose > 0) return 'dose';
  return 'both';
}

function centralTendency(values: ReadonlyArray<number>, stat: DenominatorStat): number {
  if (values.length === 0) return NaN;
  if (stat === 'gmean') {
    let sumLn = 0;
    let k = 0;
    for (const v of values)
      if (v > 0) {sumLn += Math.log(v); k++;}

    return k === 0 ? NaN : Math.exp(sumLn / k);
  }
  let sum = 0;
  for (const v of values) sum += v;
  return sum / values.length;
}

/**
 * Compute the stratum-level bioavailability (F%) table from a per-subject NCA
 * results frame that carries route + dose + the stratification metadata
 * (typically the post-`appendGroupingColumns` frame).
 *
 * @throws if a required column (AUCinf / dose / route / any stratify key) is
 *   absent from `results`.
 */
export function computeBioavailability(
  results: DG.DataFrame,
  options: BioavailabilityOptions,
): BioavailabilityResult {
  const aucName = options.aucInfCol ?? 'AUC_INF';
  const routeName = options.routeCol ?? 'ROUTE';
  const doseName = options.doseCol;
  const stratifyCols = options.stratifyCols ?? ['SEX'];
  const stat = options.denominatorStat ?? 'mean';

  const required = [aucName, routeName, doseName, ...stratifyCols];
  for (const name of required) {
    if (results.col(name) === null)
      throw new Error(`computeBioavailability: required column '${name}' not found in results.`);
  }

  const aucCol = results.col(aucName)!;
  const routeCol = results.col(routeName)!;
  const doseCol = results.col(doseName)!;
  const stratCols = stratifyCols.map((s) => results.col(s)!);
  const n = results.rowCount;

  const stratumKey = (row: number): string =>
    stratifyCols.map((s, j) => `${s}=${stratCols[j].isNone(row) ? '' : stratCols[j].getString(row)}`).join('|');

  // Pass 1: IV reference — collect dn_AUCinf per stratum over intravascular rows.
  const ivByStratum = new Map<string, number[]>();
  // IV census per stratum, taken BEFORE the admission filter below: how many IV rows the
  // stratum has at all, and what the unusable ones lack. This is the ONLY way to tell "no IV
  // arm" (cause 1) from "an IV arm nobody could estimate" (cause 2) — after the filter both
  // look like an absent stratum. A dose-less IV row counts: the animal was dosed IV (D5).
  const ivCensusByStratum = new Map<string, IvCensus>();
  // Pass 1b: non-IV cells keyed by {route|stratum|dose}.
  interface Cell {
    route: string; stratumVals: string[]; dose: number; dn: number[];
  }
  const cells = new Map<string, Cell>();

  for (let i = 0; i < n; i++) {
    // `numAt` is the isNone-first accessor (hoisted, adapter-utils.ts) — the
    // fourth copy of this idiom used to be spelled inline right here. Same
    // semantics: a platform-null cell arrives as NaN and is dropped by the
    // `isFinite` guard on the next line.
    const auc = numAt(aucCol, i);
    const dose = numAt(doseCol, i);
    const routeStr = routeCol.isNone(i) ? '' : routeCol.getString(i);
    const sKey = stratumKey(i);
    const iv = isIntravascular(routeStr);
    const aucOk = Number.isFinite(auc);
    const doseOk = Number.isFinite(dose) && dose > 0;
    if (iv) {
      let census = ivCensusByStratum.get(sKey);
      if (census === undefined) {census = {total: 0, noAuc: 0, noDose: 0}; ivCensusByStratum.set(sKey, census);}
      census.total++;
      if (!aucOk) census.noAuc++;
      if (!doseOk) census.noDose++;
    }
    if (!aucOk || !doseOk) continue;
    const dn = auc / dose;
    if (!Number.isFinite(dn)) continue;

    if (iv) {
      let arr = ivByStratum.get(sKey);
      if (arr === undefined) {arr = []; ivByStratum.set(sKey, arr);}
      arr.push(dn);
      continue;
    }
    // Non-IV cell.
    const cellKey = `${routeStr}|${sKey}|${dose}`;
    let cell = cells.get(cellKey);
    if (cell === undefined) {
      cell = {
        route: routeStr,
        stratumVals: stratifyCols.map((s, j) => stratCols[j].isNone(i) ? '' : stratCols[j].getString(i)),
        dose,
        dn: [],
      };
      cells.set(cellKey, cell);
    }
    cell.dn.push(dn);
  }

  const ivRefByStratum = new Map<string, number>();
  for (const [sKey, arr] of ivByStratum)
    ivRefByStratum.set(sKey, centralTendency(arr, stat));

  // P6: the occasion-free stratum key → the IV strata on other occasions, in first-seen order.
  const occIdx = options.occasionCol !== undefined ? stratifyCols.indexOf(options.occasionCol) : -1;
  const keyOf = (vals: ReadonlyArray<string>, dropOcc: boolean): string =>
    stratifyCols.map((s, j) => dropOcc && j === occIdx ? `${s}=*` : `${s}=${vals[j]}`).join('|');
  const ivByOccFree = new Map<string, {occ: string; key: string}[]>();
  if (occIdx >= 0) {
    for (const sKey of ivByStratum.keys()) {
      const vals = sKey.split('|').map((p) => p.substring(p.indexOf('=') + 1));
      const free = keyOf(vals, true);
      ivByOccFree.set(free, [...(ivByOccFree.get(free) ?? []), {occ: vals[occIdx], key: sKey}]);
    }
  }
  const ivOccOut: string[] = [];

  // Build output rows (deterministic order: route, stratum, dose).
  const cellList = [...cells.values()].sort((a, b) =>
    a.route.localeCompare(b.route) ||
    a.stratumVals.join('|').localeCompare(b.stratumVals.join('|')) ||
    a.dose - b.dose);

  const warnings: BioavailabilityWarning[] = [];
  const warnedStrata = new Set<string>();

  const routeOut = new Array<string>(cellList.length);
  const stratOut = stratifyCols.map(() => new Array<string>(cellList.length));
  const doseOut = new Float64Array(cellList.length);
  const dnOut = new Float64Array(cellList.length);
  const ivDnOut = new Float64Array(cellList.length);
  // F-S5.2 (D11 "N beside each parameter"): how many subjects feed each side of the ratio — an
  // Exclude λz decision drops a subject's AUC∞, and the N makes that visible instead of silently
  // moving %F.
  const nOut = new Int32Array(cellList.length);
  const ivNOut = new Int32Array(cellList.length);
  // D8: IV animals the stratum HAS (the census), beside the `IV_N` that feed the reference.
  const ivNTotalOut = new Int32Array(cellList.length);
  const fpctOut = new Float64Array(cellList.length);
  // D2: the row's not-estimable cause, '' when %F is a number. The three readers (pipeline
  // reason, study-grid tier, %F grid tooltip) join by row and take their text from
  // IV_REF_CAUSES, so none of them re-derives the cause.
  const causeOut = new Array<string>(cellList.length).fill('');

  for (let r = 0; r < cellList.length; r++) {
    const cell = cellList[r];
    let sKey = stratifyCols.map((s, j) => `${s}=${cell.stratumVals[j]}`).join('|');
    const dn = centralTendency(cell.dn, stat);
    let ivRef = ivRefByStratum.get(sKey);
    if (occIdx >= 0) {
      let ivOcc = cell.stratumVals[occIdx];
      // D7: borrow another occasion's IV reference ONLY when no IV animal was dosed on this
      // occasion (cause 1). An own-occasion IV arm that exists but is unusable (cause 2) keeps
      // its own cause: Day-1 clearance need not equal Day-N clearance under accumulation or
      // induction, and an analyst's Exclude λz on the Day-N IV arm must not be silently
      // replaced by another day's reference.
      if (ivRef === undefined && (ivCensusByStratum.get(sKey)?.total ?? 0) === 0) {
        const other = ivByOccFree.get(keyOf(cell.stratumVals, true))?.[0];
        if (other !== undefined) {
          const ownKey = sKey;
          sKey = other.key;
          ivRef = ivRefByStratum.get(sKey);
          ivOcc = other.occ;
          if (!warnedStrata.has(`${ownKey}>${sKey}`)) {
            warnedStrata.add(`${ownKey}>${sKey}`);
            warnings.push({
              code: 'CROSS_OCCASION_IV_REFERENCE',
              message: `No IV arm on ${options.occasionCol} ${cell.stratumVals[occIdx]} for ${ownKey}; ` +
                `%F uses the IV reference of ${options.occasionCol} ${other.occ} — exposure may differ ` +
                'between occasions (accumulation, time-dependent clearance).',
              stratum: ownKey,
            });
          }
        }
      }
      ivOccOut.push(ivRef !== undefined ? ivOcc : '');
    }

    routeOut[r] = cell.route;
    for (let j = 0; j < stratifyCols.length; j++) stratOut[j][r] = cell.stratumVals[j];
    doseOut[r] = cell.dose;
    dnOut[r] = dn;
    nOut[r] = cell.dn.length;
    ivNOut[r] = ivByStratum.get(sKey)?.length ?? 0;
    const census = ivCensusByStratum.get(sKey);
    ivNTotalOut[r] = census?.total ?? 0;

    // The three causes, in precedence order. They partition: cause 1 and 2 split an absent
    // reference by the census, cause 3 is a reference that exists and is not usable. The
    // predicate `not (finite and > 0)` is PKNCA 0.12.1 `pk.calc.f` parity (its `mask_zero`
    // masks `auc1 <= 0` and `is.na(auc1)` to NA) and holds under BOTH statistics: under
    // 'gmean' a set with no positive value already returns NaN and lands here, under 'mean' a
    // sum ≤ 0 does — so the statistic cannot turn a disclosed failure into an undisclosed one.
    const usableRef = ivRef !== undefined && Number.isFinite(ivRef) && ivRef > 0 ? ivRef : null;

    if (usableRef === null) {
      const cause: IvRefCause = ivRef === undefined ?
        ((census?.total ?? 0) === 0 ? 'NO_IV_REFERENCE_FOR_STRATUM' : 'IV_REFERENCE_NOT_ESTIMABLE') :
        'IV_REFERENCE_NOT_POSITIVE';
      // A finite but non-positive reference keeps showing the number it is (today's
      // `IV_DN_AUC`); only %F becomes not estimable.
      ivDnOut[r] = ivRef !== undefined && Number.isFinite(ivRef) ? ivRef : NaN;
      fpctOut[r] = NaN; // not estimable — never a pooled fallback, never a fabricated 0
      causeOut[r] = cause;
      const warnKey = `${cause}@${sKey}`;
      if (!warnedStrata.has(warnKey)) {
        warnedStrata.add(warnKey);
        warnings.push({
          code: cause,
          message: IV_REF_CAUSES[cause].message(sKey, cause === 'IV_REFERENCE_NOT_ESTIMABLE' ?
            {missing: missingOf(census)} : undefined),
          stratum: sKey,
        });
      }
    } else {
      ivDnOut[r] = usableRef;
      fpctOut[r] = (dn / usableRef) * 100; // uncapped (F% > 100 is real)
      // D8: the %F stands, but it rests on part of the IV arm — disclosed, never silent.
      const ivN = ivNOut[r];
      if (ivN > 0 && ivN < ivNTotalOut[r]) {
        const warnKey = `${IV_REFERENCE_PARTIAL}@${sKey}`;
        if (!warnedStrata.has(warnKey)) {
          warnedStrata.add(warnKey);
          warnings.push({
            code: IV_REFERENCE_PARTIAL,
            message: IV_REF_CAUSES[IV_REFERENCE_PARTIAL].message(sKey, {n: ivN, total: ivNTotalOut[r]}),
            stratum: sKey,
          });
        }
      }
    }
  }

  const cols: DG.Column[] = [DGNS.Column.fromList(DGNS.COLUMN_TYPE.STRING, 'ROUTE', routeOut)];
  for (let j = 0; j < stratifyCols.length; j++)
    cols.push(DGNS.Column.fromList(DGNS.COLUMN_TYPE.STRING, stratifyCols[j], stratOut[j]));
  cols.push(f64Column('DOSE', doseOut));
  cols.push(f64Column('DN_AUC', dnOut));
  cols.push(DGNS.Column.fromInt32Array('N', nOut));
  cols.push(f64Column('IV_DN_AUC', ivDnOut));
  cols.push(DGNS.Column.fromInt32Array('IV_N', ivNOut));
  cols.push(DGNS.Column.fromInt32Array('IV_N_TOTAL', ivNTotalOut));
  cols.push(DGNS.Column.fromList(DGNS.COLUMN_TYPE.STRING, IV_REF_CAUSE_COL, causeOut));
  if (occIdx >= 0) cols.push(DGNS.Column.fromList(DGNS.COLUMN_TYPE.STRING, 'IV_OCCASION', ivOccOut));
  const fpctCol = f64Column('F_PCT', fpctOut);
  fpctCol.setTag('label', stat === 'gmean' ? '%F (geom.)' : '%F (arith.)');
  cols.push(fpctCol);

  const table = DGNS.DataFrame.fromColumns(cols);
  table.name = 'Bioavailability';
  // The stratum keys themselves, for a reader that must name a stratum in a sentence.
  table.setTag(F_STRATIFY_TAG, stratifyCols.join('|'));
  return {table, denominatorStat: stat, warnings};
}
