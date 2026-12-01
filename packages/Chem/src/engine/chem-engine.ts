/**
 * The "Chemical engine" package setting (RDKit | Crux) and the one place that reads it. See `README.md` beside this
 * file: in Crux mode, what has moved to Crux runs on Crux, with RDKit behind every Crux path; other packages get the
 * engine in effect's module (`getChemModule`, `getChemModuleSync`: {@link engineModule}, {@link engineModuleSync}), or
 * RDKit's in both modes (`getRdKitModule`). With `engine/rdkit-side.ts`, it is how code outside the engine layer reaches
 * RDKit ({@link rdkitModule}, {@link byEngineModule}, {@link renderingModule}).
 */
import * as DG from 'datagrok-api/dg';
import {RDModule, RDMol} from '@datagrok-libraries/chem-meta/src/rdkit-api';
import {_package} from '../package';
import {cruxModuleSync, cruxLoadFailed, loadCrux} from './crux-module';
import {cruxOrRdKit, cruxOrRdKitAsync, warnCruxFallback} from './fallback';
import {getRdKitModule, rdkitModuleLoaded} from '../utils/chem-common-rdkit';

export enum ChemicalEngine {
  RDKit = 'RDKit',
  Crux = 'Crux',
}

/** The package property (package.json `properties`). */
const ENGINE_PROPERTY = 'ChemicalEngine';
/** The settings are read from the platform at most this often: the renderer asks for them on every cell. */
const SETTING_REFRESH_MS = 1000;

let engineOverride: ChemicalEngine | null = null;
let settings: {[name: string]: any} = {};
let settingsReadAt = -Infinity;
/** Changes whenever the engine in effect changes (a switch, Crux ready, Crux failed): caches keyed by engine compare
 * it to know they must be emptied. */
let generation = 0;
let lastInEffect: ChemicalEngine | null = null;
/** A load of the Crux module was asked for and has not settled yet. */
let waitingForCrux = false;
const switchListeners: (() => void)[] = [];

/**
 * A Chem package setting as the server has it (undefined when unset or unreadable). The package's own `_package` gives
 * it; in the package-test bundle, whose `_package` is not the published package, the published package does.
 */
export function chemSetting(name: string): any {
  return readSettings()?.[name];
}

function readSettings(): {[name: string]: any} | null {
  const read = (settings: () => {[name: string]: any} | null | undefined) => {
    try {
      return settings() ?? null;
    } catch {
      return null;
    }
  };
  return read(() => _package.settings) ??
    read(() => DG.Func.find({package: 'Chem', name: 'getRdKitModule'})[0]?.package?.settings);
}

/** The package settings as {@link chemSetting} reads them, re-read at most every {@link SETTING_REFRESH_MS}. */
export function chemSettings(): {[name: string]: any} {
  const now = performance.now();
  if (now - settingsReadAt >= SETTING_REFRESH_MS) {
    settingsReadAt = now;
    settings = readSettings() ?? {};
  }
  return settings;
}

/** Overrides the package setting until reset with null (tests, and scripts that run a suite in Crux mode). */
export function setChemicalEngine(engine: ChemicalEngine | null): void {
  engineOverride = engine;
  settingsReadAt = -Infinity;
  engineInEffect();
}

/** The engine the setting (or the override) asks for: Crux by default, RDKit only when the setting says so. */
export function requestedEngine(): ChemicalEngine {
  return engineOverride ??
    (chemSettings()[ENGINE_PROPERTY] === ChemicalEngine.RDKit ? ChemicalEngine.RDKit : ChemicalEngine.Crux);
}

/** Whether Crux is asked for and has not failed to load: the Crux paths (or their RDKit fallbacks) run. */
export function isCruxRequested(): boolean {
  return requestedEngine() === ChemicalEngine.Crux && !cruxLoadFailed();
}

/**
 * The engine in effect now: Crux once its module is ready in Crux mode, else RDKit. Asking for it in Crux mode
 * starts loading the module; when it is ready (or fails), the engine in effect changes and the listeners hear it.
 */
export function engineInEffect(): ChemicalEngine {
  let engine = ChemicalEngine.RDKit;
  if (isCruxRequested()) {
    if (cruxModuleSync())
      engine = ChemicalEngine.Crux;
    else if (!waitingForCrux) {
      waitingForCrux = true;
      const settled = () => {
        waitingForCrux = false;
        engineInEffect();
      };
      loadCrux('engine').then(settled, settled);
    }
  }
  if (engine !== lastInEffect) {
    const first = lastInEffect === null;
    lastInEffect = engine;
    generation++;
    if (!first) {
      for (const listener of switchListeners)
        listener();
    }
  }
  return engine;
}

/** A number that changes with every change of {@link engineInEffect}. */
export function engineGeneration(): number {
  engineInEffect();
  return generation;
}

/** Calls `listener` whenever the engine in effect changes (not on the first read); returns its removal. */
export function onEngineSwitch(listener: () => void): () => void {
  switchListeners.push(listener);
  return () => {
    const i = switchListeners.indexOf(listener);
    if (i >= 0)
      switchListeners.splice(i, 1);
  };
}

/**
 * A call by the setting's engine (a worker job, a calculation, a script's replacement): in Crux mode `crux()`, and
 * `rdkit()` (the RDKit path: the RDKit pool, a script, the container) when it fails, logged as a fallback
 * ({@link cruxOrRdKitAsync}); in RDKit mode `rdkit()`.
 */
export function byEngineAsync<T>(call: string, crux: () => Promise<T>, rdkit: () => Promise<T>): Promise<T> {
  return isCruxRequested() ? cruxOrRdKitAsync(call, crux, rdkit) : rdkit();
}

/**
 * RDKit's main-thread module, for the RDKit side of a feature: RDKit mode's path and Crux's fallback (the renderers'
 * per-molecule fallback, an RDKit-only check). Read when that side runs, never before: in Crux mode a fallback asks for
 * it, as do what runs before Crux has loaded (the engine in effect is RDKit then) and `Chem:getRdKitModule`. It throws
 * ('RdKit Module is not initialized') before Chem's init has loaded it. Code outside `engine/` reaches RDKit only
 * through this and the helpers below; when RDKit goes, this goes, and the compiler names every RDKit side left.
 */
export function rdkitModule(): RDModule {
  return getRdKitModule();
}

/** Whether a main-thread molecule job can run: RDKit's module is loaded (it is from Chem's init on), or Crux's is in
 * effect. */
export function engineLoaded(): boolean {
  return rdkitModuleLoaded() || engineInEffect() === ChemicalEngine.Crux;
}

/** The module drawing is done with: Crux's (RDKit.js-shaped) in Crux mode once it is ready, else RDKit's. */
export function renderingModule(): {module: RDModule, engine: ChemicalEngine} {
  if (engineInEffect() === ChemicalEngine.Crux)
    return {module: cruxModuleSync()!, engine: ChemicalEngine.Crux};
  return {module: rdkitModule(), engine: ChemicalEngine.RDKit};
}

/**
 * A one-molecule job on the main thread (a context panel's, a drawing) by the engine in effect: in Crux mode, once Crux
 * is ready, `job(Crux's module, true)`, and `job(RDKit's module, false)` where it gives null (a molecule Crux cannot
 * read) or throws, logged as a fallback (`fallback`: the log's message, when RDKit gave a result); in RDKit mode on
 * RDKit's module ({@link rdkitModule}, read only when that side runs). A cache `job` fills holds one map per module:
 * objects of one module never reach the other.
 */
export function byEngineModule<T>(call: string, job: (module: RDModule, crux: boolean) => T | null,
  fallback?: string): T | null {
  if (engineInEffect() !== ChemicalEngine.Crux)
    return job(rdkitModule(), false);
  const module = cruxModuleSync()!;
  let threw = false; // (cruxOrRdKit logs a throw)
  const crux = cruxOrRdKit(call, () => job(module, true), () => {
    threw = true;
    return null;
  });
  if (crux !== null)
    return crux;
  const rdkit = job(rdkitModule(), false);
  if (!threw && rdkit !== null)
    warnCruxFallback(call, fallback ?? 'Crux read no molecule, RDKit was asked');
  return rdkit;
}

/**
 * `read(mol)` of `molecule` parsed on one engine's `module` (`get_mol`, or `get_qmol` with `asQuery`), deleted after;
 * null where it reads none. Under Crux (`crux`, as {@link byEngineModule} hands it) what the module throws is thrown,
 * so that RDKit does the molecule (the fallback notes a trap); on RDKit it is null.
 */
export function withMol<T>(module: RDModule, crux: boolean, molecule: string, read: (mol: RDMol) => T | null,
  asQuery = false): T | null {
  let mol: RDMol | null = null;
  try {
    mol = asQuery ? module.get_qmol(molecule) : module.get_mol(molecule);
    return mol ? read(mol) : null;
  } catch (e) {
    if (crux)
      throw e;
    return null;
  } finally {
    mol?.delete();
  }
}

/** In Crux mode, waits for the Crux module (true when it is ready; false in RDKit mode or when it failed to load). */
export async function cruxReady(): Promise<boolean> {
  if (!isCruxRequested())
    return false;
  try {
    await loadCrux('engine');
  } catch {
    // logged by the loader; RDKit for the session
  }
  return engineInEffect() === ChemicalEngine.Crux;
}

/**
 * The module of the engine in effect now, RDKit.js's shape (`Chem:getChemModuleSync`): Crux's main-thread module in
 * Crux mode once it is ready, else RDKit's (RDKit mode, Crux still loading, Crux failed; it throws before Chem's init
 * has loaded RDKit's). Crux's is the recovering module (crux/crux-recover.ts): after a wasm trap the objects made from
 * it are rebuilt on a fresh instance, wherever they are held, so it may leave Chem.
 */
export function engineModuleSync(): RDModule {
  return engineInEffect() === ChemicalEngine.Crux ? cruxModuleSync()! : getRdKitModule();
}

/** {@link engineModuleSync} once the engine is settled (`Chem:getChemModule`): in Crux mode it waits for the Crux
 * module to load (RDKit's when it fails to). */
export async function engineModule(): Promise<RDModule> {
  await cruxReady();
  return engineModuleSync();
}

/**
 * Crux's main-thread module in both engines (`Chem:getCruxModule`), RDKit.js's shape, for what runs on Crux whatever
 * the setting, as molzip and the macromolecule assembler do: the Markush Enumerator (SequenceTranslator; the user's
 * M4, 2026-12-01: Chem's RDKit.js 2024.09 drops the E/Z of a double bond whose neighbours are all R-labels, which every
 * product of such a core lost in RDKit mode). RDKit mode loads Crux for it; it waits for the load and throws when Crux
 * does not load (no RDKit behind it). The recovering module, as {@link engineModule}'s.
 */
export async function cruxModule(): Promise<RDModule> {
  return await loadCrux('crux module') as unknown as RDModule;
}
