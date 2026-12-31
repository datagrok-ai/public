/**
 * TEST-GAP-CONTRACT-BUILDER-DRIFT — the structural guard named as the prevention class in the
 * BUG-INFUSION-COLUMN-IGNORED retrospective.
 *
 * The `ColumnContract` is built in three places, each from a different input surface:
 *
 *   1. `buildContract` (views/nca-mapping-pane.ts) — from the mapping form's picked `DG.Column`s.
 *   2. `contractFor` (pipeline/pipeline-compute.ts) — from a `PipelineMapping` plus column names.
 *   3. `buildNonmemContract` (views/nca-mapping-pane.ts) — from the fixed NONMEM transform names.
 *
 * The bug was not a wrong contract: it was a role the engine supports, the INPUT carried, and one
 * builder never emitted. `buildContract` had no infusion-duration parameter at all, so an app
 * analysis whose duration came from a column computed as an infusion with no duration — MRT and
 * Vss silently without the −T_inf/2 correction — while the pipeline, computing from the same data
 * and the same mapping, got it right. Nothing failed; the two paths just disagreed.
 *
 * **What these tests assert, and why not key-set equality.** The three builders legitimately cover
 * DIFFERENT role subsets: only the form can supply the sparse roles (`animalId`, `nominalTime`,
 * `samplingType`), and the NONMEM frame has fixed column names. Asserting the three contracts equal
 * would be false. The invariant that actually holds, and the one the bug broke, is per builder:
 *
 *   > every role a builder's OWN input surface can supply must reach the contract, under the role
 *   > the input was named for.
 *
 * So each test below drives its builder with every optional input populated and checks the contract
 * against ONE table of (input field → contract role) pairs — which is also the fixture's source, so
 * the expectation cannot drift from the input. Each role's column is named after its input field,
 * so a mis-wired role (`doseCol` landing on `lloq`) fails too, not just a missing one.
 *
 * Adding a role to `ColumnContract` and to one builder's inputs without emitting it fails here.
 */

import * as DG from 'datagrok-api/dg';
import {category, test, expect} from '@datagrok-libraries/test/src/test';

import type {ColumnContract} from '../adapter/column-contract';
import {buildContract} from '../views/nca-mapping-pane';
import {contractFor} from '../pipeline/pipeline-compute';
import type {PipelineMapping} from '../pipeline/pipeline-mapping';

type Role = keyof ColumnContract['observations'];

/**
 * `buildContract`'s complete input surface: every `picked` field, with the role it must emit.
 * This list IS the fixture (one column per field, named after the field) and the expectation.
 */
const PICKED_ROLES: ReadonlyArray<readonly [field: string, role: Role]> = [
  ['subject', 'subjectId'],
  ['time', 'time'],
  ['conc', 'concentration'],
  ['doseCol', 'dose'],
  ['routeCol', 'route'],
  ['bodyWeightCol', 'bodyWeight'],
  ['blqFlagCol', 'blqFlag'],
  ['lloqCol', 'lloq'],
  ['infusionDurationCol', 'infusionDuration'],
  ['nominalTimeCol', 'nominalTime'],
  ['animalIdCol', 'animalId'],
  ['samplingTypeCol', 'samplingType'],
];

/** Roles whose raw type `buildContract` reads off the column, so the fixture must supply strings. */
const STRING_FIELDS = new Set(['subject', 'animalIdCol', 'samplingTypeCol']);

/**
 * `contractFor`'s input surface. The route and BLQ column names arrive as ARGUMENTS, not mapping
 * fields (the pipeline derives both), so they are marked `arg`. `PipelineMapping` also carries
 * `nominalTime`, `sex` and `comment`, which are deliberately NOT contract roles here: the pipeline's
 * sparse path reads `m.nominalTime` directly (`pipeline-compute.ts:621`, `:702`), sex rides
 * `appendGroupingColumns`, and the comment column is a review input. See `MAPPING_NON_ROLES`.
 */
const MAPPING_ROLES: ReadonlyArray<readonly [field: string, role: Role, arg?: 'arg']> = [
  ['subject', 'subjectId'],
  ['time', 'time'],
  ['concentration', 'concentration'],
  ['dose', 'dose'],
  ['route', 'route', 'arg'],
  ['bodyWeight', 'bodyWeight'],
  ['blq', 'blqFlag', 'arg'],
  ['lloq', 'lloq'],
  ['infusionDuration', 'infusionDuration'],
];

/** `PipelineMapping` fields that are NOT contract roles, and the reason each one is not. */
const MAPPING_NON_ROLES: ReadonlyArray<readonly [field: string, why: string]> = [
  ['nominalTime', 'the pipeline sparse path reads m.nominalTime directly, not off the contract'],
  ['sex', 'carried as a grouping column by appendGroupingColumns, never a contract role'],
  ['comment', 'a review input (rules.reviewCommentPattern), not an engine input'],
];

/**
 * The mapping fields `unitsOf` requires before it will build a contract at all (`mappingGaps`).
 * Their VALUES are irrelevant here — the duration spec carries no unit, and the rescale itself is
 * covered by the minutes test in `infusion-duration-column-tests.ts`; they only have to be declared.
 */
const COMPLETE_UNITS = {concentration: 'ng/mL', time: 'h', dose: 'mg/kg', bodyWeight: 'kg'};
/** Satisfies the same gate's "no route column and no defaultRoute" check. */
const DEFAULT_ROUTE = 'IV-bolus';

/** A frame with one column per field in `fields`, each named after its field. */
function frameOf(fields: ReadonlyArray<string>, strings: ReadonlySet<string>): DG.DataFrame {
  const df = DG.DataFrame.create(3);
  for (const f of fields) {
    if (strings.has(f)) df.columns.addNewString(f).init((i) => `${f}${i}`);
    else df.columns.addNewFloat(f).init((i) => i + 1);
  }
  return df;
}

/** The contract's role → column name, for comparison against the (field → role) table. */
function namesByRole(contract: ColumnContract): Map<string, string> {
  const obs = contract.observations as Record<string, {name: string} | undefined>;
  const out = new Map<string, string>();
  for (const [role, spec] of Object.entries(obs)) if (spec !== undefined) out.set(role, spec.name);
  return out;
}

category('NCA Studies: contract builder parity (TEST-GAP-CONTRACT-BUILDER-DRIFT)', () => {
  test('buildContract emits every role its picked columns can supply', async () => {
    const fields = PICKED_ROLES.map(([f]) => f);
    const df = frameOf(fields, STRING_FIELDS);
    const picked = Object.fromEntries(fields.map((f) => [f, df.col(f)!])) as
      Parameters<typeof buildContract>[0];
    const got = namesByRole(buildContract(picked));

    for (const [field, role] of PICKED_ROLES) {
      const name = got.get(role);
      expect(name !== undefined, true,
        `picked.${field} is an input but produced no observations.${role} — the drift this guards`);
      expect(name, field, `observations.${role} must come from picked.${field}, not '${name}'`);
    }
    // No role the input surface cannot explain: a role emitted from nowhere is drift too.
    expect(got.size, PICKED_ROLES.length,
      `contract carries ${got.size} roles for ${PICKED_ROLES.length} inputs: ${[...got.keys()].join(', ')}`);
  });

  test('contractFor emits every role a PipelineMapping can supply', async () => {
    const fields = MAPPING_ROLES.map(([f]) => f);
    const df = frameOf(fields, new Set(['subject']));
    const m = {
      subject: 'subject', time: 'time', concentration: 'concentration', dose: 'dose',
      bodyWeight: 'bodyWeight', lloq: 'lloq', infusionDuration: 'infusionDuration',
      groupBy: [], units: COMPLETE_UNITS, defaultRoute: DEFAULT_ROUTE,
    } as unknown as PipelineMapping;
    const got = namesByRole(contractFor(df, m, 'blq', 'route'));

    for (const [field, role] of MAPPING_ROLES) {
      const name = got.get(role);
      expect(name !== undefined, true,
        `'${field}' is an input but produced no observations.${role} — the drift this guards`);
      expect(name, field, `observations.${role} must come from '${field}', not '${name}'`);
    }
    expect(got.size, MAPPING_ROLES.length,
      `contract carries ${got.size} roles for ${MAPPING_ROLES.length} inputs: ${[...got.keys()].join(', ')}`);
  });

  test('the mapping fields that are not contract roles stay off the contract', async () => {
    // Guards the other direction: a role added here by mistake would silently reach the engine
    // under a name the engine means something else by. Each exclusion carries its reason above.
    const nonRoles = MAPPING_NON_ROLES.map(([f]) => f);
    const df = frameOf([...MAPPING_ROLES.map(([f]) => f), ...nonRoles], new Set(['subject', 'sex']));
    const m = {
      subject: 'subject', time: 'time', concentration: 'concentration',
      groupBy: [], units: COMPLETE_UNITS, defaultRoute: DEFAULT_ROUTE,
      ...Object.fromEntries(nonRoles.map((f) => [f, f])),
    } as unknown as PipelineMapping;
    const names = new Set(namesByRole(contractFor(df, m, null, null)).values());
    for (const [field, why] of MAPPING_NON_ROLES)
      expect(names.has(field), false, `'${field}' reached the contract, but ${why}`);
  });
});
