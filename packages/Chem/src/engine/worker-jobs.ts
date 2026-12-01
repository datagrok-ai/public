/**
 * Worker jobs by the "Chemical engine" setting (README.md beside this file): in Crux mode the Crux pool runs them, with
 * RDKit's own worker code on the Crux module, so the results have the RDKit pool's shape and options; the RDKit pool
 * does the molecules Crux cannot read, and the whole call when Crux fails. In RDKit mode, the RDKit pool. In Crux mode
 * the RDKit pool starts only when a molecule or a call needs it.
 */
import type * as DG from 'datagrok-api/dg';
import {Fingerprint} from '../utils/chem-common';
import type {IFpResult} from '../rdkit-service/rdkit-service-worker-similarity';
import {getRdKitService} from '../utils/chem-common-rdkit';
import {getCruxService} from '../crux/crux-searches';
import {ChemicalEngine, byEngineAsync, isCruxRequested} from './chem-engine';
import {cruxOrRdKitAsync, rdkitForRows} from './fallback';
import type {RuleId} from '../panels/structural-alerts';
import {FingerprintOptions, fingerprintOptions, needsCrux} from '../utils/fingerprint-options';
import {hasNewLines} from '../utils/chem-common';
import {MAX_SMILES_LENGTH} from '../utils/chem-constants';

/** Tests: molecules the Crux workers get as unreadable (see {@link setCruxUnreadableForTests}). */
let unreadableForTests: Set<string> | null = null;

/** Tests: the Crux workers get these molecules (and alert SMARTS) as ones they cannot read (null: none); RDKit gets
 * them as they are. */
export function setCruxUnreadableForTests(molecules: string[] | null): void {
  unreadableForTests = molecules ? new Set(molecules) : null;
}

/** The molecules (or SMARTS) as the Crux workers get them: tests mark some unreadable. */
export function forCrux(molecules: string[]): string[] {
  const unreadable = unreadableForTests;
  return unreadable ? molecules.map((m) => unreadable.has(m) ? 'C1CC(' : m) : molecules;
}

/** A column job's molecules as the Crux workers get them ({@link forCrux}); `skipped`, the rows that are the RDKit
 * side's from the start: none (a CXSMILES with query features is Crux's too: Crux reads every field of the extension as
 * RDKit does). */
export function cruxInput(molecules: string[]): {input: string[], skipped: number[]} {
  return {input: forCrux(molecules), skipped: []};
}

/**
 * {@link cruxInput} for a job that answers every string, one Crux reads nothing from too (validation: Crux's message is
 * the answer): the molecules the tests mark unreadable are skipped, '' to the workers and the RDKit side's, not sent as
 * a string Crux reads nothing from (whose message would be that string's).
 */
export function cruxInputSkippingUnreadable(molecules: string[]): {input: string[], skipped: number[]} {
  const unreadable = unreadableForTests;
  const skipped = molecules.flatMap((m, i) => m && unreadable?.has(m) ? [i] : []);
  if (!skipped.length)
    return {input: molecules, skipped};
  const rows = new Set(skipped);
  return {input: molecules.map((m, i) => rows.has(i) ? '' : m), skipped};
}

/** The suffix of a fingerprint cache's key: none for RDKit's fingerprints, '.Crux' for Crux's. */
export function fingerprintsKey(engine: ChemicalEngine): string {
  return engine === ChemicalEngine.Crux ? '.Crux' : '';
}

/**
 * `RdKitService.getFingerprints(type, molecules, smiles, options)` by the engine in effect (by RDKit when `engine` says
 * so: the RDKit substructure search's own fingerprints), and the engine that answered. FCFP and chirality
 * (`options.useFeatures`, `options.useChirality`) are Crux's in both modes, with no RDKit behind them: Chem's RDKit.js
 * has neither (utils/fingerprint-options.ts `needsCrux`). In Crux mode the RDKit pool computes the molecules Crux
 * cannot read (but FCFP and chirality).
 */
export async function fingerprintsByEngine(type: Fingerprint, molecules: string[], smiles: boolean,
  engine: ChemicalEngine = isCruxRequested() ? ChemicalEngine.Crux : ChemicalEngine.RDKit,
  options?: FingerprintOptions | null,
): Promise<IFpResult & {engine: ChemicalEngine}> {
  const opts = fingerprintOptions(type, options);
  const cruxOnly = needsCrux(opts);
  const rdkit = async () => {
    if (cruxOnly) { // Crux refused the options or failed (logged by the fallback); RDKit.js has neither
      throw new Error(`Chem | Crux could not compute these ${type} fingerprints (${JSON.stringify(opts)}), and ` +
        'only Crux computes FCFP and chirality: see the warning before');
    }
    return {...await (await getRdKitService()).getFingerprints(type, molecules, smiles, opts),
      engine: ChemicalEngine.RDKit};
  };
  if (engine === ChemicalEngine.RDKit && !cruxOnly)
    return rdkit();
  return cruxOrRdKitAsync('fingerprints', async () => {
    // FCFP and chirality: every molecule Crux's, as no RDKit is behind them
    const input = forCrux(molecules);
    const result = await (await getCruxService()).getFingerprints(type, input, smiles, opts);
    const {fps, smiles: canonical} = result;
    if (!cruxOnly) {
      await rdkitForRows('fingerprints', [...result.unread],
        async (rows) => (await getRdKitService()).getFingerprints(type, rows.map((i) => molecules[i]), smiles, opts),
        (patch, k, row) => {
          fps[row] = patch.fps[k];
          if (canonical && patch.smiles)
            canonical[row] = patch.smiles[k];
          return patch.fps[k] !== null;
        }, (row) => molecules[row]);
    }
    return {fps, smiles: canonical, engine: ChemicalEngine.Crux};
  }, rdkit);
}

/**
 * `RdKitService.convertMolNotation(molecules, targetNotation, kekulize)` by the engine in effect: in Crux mode RDKit.js
 * 2026.03.6's strings (the RDKit Crux reproduces), the RDKit pool's for the rows Crux leaves unconverted (a SMILES over
 * Chem's length limit is no one's).
 */
export async function convertMolNotationByEngine(molecules: string[], targetNotation: DG.chem.Notation,
  kekulize: boolean): Promise<string[]> {
  const rdkit = async (rows: number[] | null) => (await getRdKitService()).convertMolNotation(
    rows ? rows.map((i) => molecules[i]) : molecules, targetNotation, kekulize);
  return byEngineAsync('convertMolNotation', async () => {
    const input = forCrux(molecules);
    const {results, none, unconverted} = await (await getCruxService()).convertMolNotation(input, targetNotation,
      kekulize);
    const tooLong = (m: string) => !hasNewLines(m) && m.length > MAX_SMILES_LENGTH;
    await rdkitForRows('convertMolNotation', unconverted.filter((i) => !tooLong(molecules[i])), rdkit,
      (patch, k, row) => (results[row] = patch[k]) !== none, (row) => molecules[row]);
    return results;
  }, () => rdkit(null));
}

/**
 * The molecules in `targetNotation` by Crux in both engines (`Chem:convertNotationByCrux`: the Crux workers, as
 * {@link convertMolNotationByEngine}'s Crux side), for what runs on Crux whatever the setting (the Markush Enumerator's
 * canonical SMILES; `cruxModule` in chem-engine.ts says why). A row Crux leaves unconverted holds what the RDKit pool
 * gives a molecule it cannot read (`MALFORMED_INPUT_VALUE`, the malformed MOL block); no RDKit behind it: it throws
 * when Crux does not load.
 */
export async function convertMolNotationByCrux(molecules: string[], targetNotation: DG.chem.Notation,
  kekulize: boolean): Promise<string[]> {
  return (await (await getCruxService()).convertMolNotation(molecules, targetNotation, kekulize)).results;
}

/**
 * `RdKitService.getInchis(molecules)` (`getInchiKeys` when `keys`) by the engine in effect: in Crux mode InChI's input
 * by the Crux workers and the library by crux-sketch's InChI module (crux/crux-inchi.ts), the RDKit pool for a molecule
 * Crux cannot read.
 */
export async function inchisByEngine(molecules: string[], keys: boolean): Promise<string[]> {
  const rdkit = async (rows: string[]) => {
    const service = await getRdKitService();
    return keys ? service.getInchiKeys(rows) : service.getInchis(rows);
  };
  return byEngineAsync('InChI', async () => {
    const input = forCrux(molecules);
    const results = await (await getCruxService()).inchis(input, keys);
    await rdkitForRows('InChI', results.flatMap((r, i) => r === null ? [i] : []),
      (rows) => rdkit(rows.map((i) => molecules[i])), (patch, k, row) => !!(results[row] = patch[k]),
      (row) => molecules[row]);
    return results as string[];
  }, () => rdkit(molecules));
}

/**
 * `RdKitService.getStructuralAlerts(alerts, molecules)` by the engine in effect. In Crux mode the RDKit pool matches
 * the molecules Crux cannot read and a SMARTS Crux reads nothing from (on the molecules no other SMARTS of its rule
 * matched).
 */
export async function structuralAlertsByEngine(alerts: {[rule in RuleId]?: string[]}, molecules: string[]):
  Promise<[RuleId, boolean[]][]> {
  const rdkit = async () => (await getRdKitService()).getStructuralAlerts(alerts, molecules);
  return byEngineAsync('structural alerts', async () => {
    const input = forCrux(molecules);
    const forCruxAlerts = Object.fromEntries(Object.entries(alerts).map(([rule, smarts]) => [rule, forCrux(smarts!)]));
    const result = await (await getCruxService()).getStructuralAlerts(forCruxAlerts, input);
    const {alerts: found} = result;
    const unread = [...result.unread];
    const rdkitAlerts = async (some: {[rule in RuleId]?: string[]}, rows: number[]) =>
      new Map(await (await getRdKitService()).getStructuralAlerts(some, rows.map((i) => molecules[i])));
    const unreadRows = new Set(unread);
    for (const [rule, flags] of found) { // a SMARTS Crux reads nothing from: RDKit's matches of it
      const smarts = result.unreadSmarts[rule]?.map((k) => alerts[rule]![k]);
      if (!smarts)
        continue;
      await rdkitForRows('structural alerts', flags.flatMap((f, i) => f || unreadRows.has(i) ? [] : [i]),
        (rows) => rdkitAlerts({[rule]: smarts}, rows),
        (patch, k, row) => !!patch.get(rule)?.[k] && (flags[row] = true), () => `the SMARTS ${smarts[0]}`);
    }
    // the molecules Crux cannot read: the RDKit pool's matches for them
    await rdkitForRows('structural alerts', unread, (rows) => rdkitAlerts(alerts, rows), (patch, k, row) => {
      for (const [rule, flags] of found)
        flags[row] = patch.get(rule)?.[k] ?? flags[row];
      return [...patch.values()].some((flags) => flags[k]);
    }, (row) => molecules[row]);
    return found;
  }, rdkit);
}

/** What structural alerts and pharmacophore features detect with: the engine in effect, RDKit behind it. */
export const alertsByEngine = {getStructuralAlerts: structuralAlertsByEngine};
