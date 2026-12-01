import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import BitArray from '@datagrok-libraries/utils/src/bit-array';
import {_package} from '../package';
import {RDMol} from '@datagrok-libraries/chem-meta/src/rdkit-api';
import {rdkitMatcher} from '../engine/rdkit-side';
import {cruxModuleSync, noteCruxError} from '../engine/crux-module';
import {getMolSafe, getQueryMolSafe} from '../utils/mol-creation_rdkit';
import {Fingerprint} from '../utils/chem-common';
import {SubstructureSearchType, getSearchProgressEventName, getSearchQueryAndType,
  getTerminateEventName} from '../constants';
import {CruxColumnIndex, CruxSegment, CruxService} from './crux-service';
import {isCruxRequested} from '../engine/chem-engine';

export enum SubstructureSearchEngine {
  RDKit = 'RDKit',
  Crux = 'Crux',
}

/** At most this many filter updates before the final one. */
const MAX_INTERMEDIATE_UPDATES = 6;
/** Intermediate updates keep this far from the search start, from each other and from the expected end. */
const MIN_UPDATE_GAP_MS = 100;

let engineOverride: SubstructureSearchEngine | null = null;
let cruxService: Promise<CruxService> | null = null;

/** Tests: overrides the Chemical Engine's choice of the search engine until reset with null. */
export function setSubstructureSearchEngine(engine: SubstructureSearchEngine | null): void {
  engineOverride = engine;
}

/** The engine of the substructure search: the Chemical Engine's (Crux in Crux mode, RDKit in RDKit mode or once the
 * Crux module has failed to load), or the tests' override. */
export function getSubstructureSearchEngine(): SubstructureSearchEngine {
  if (engineOverride)
    return engineOverride;
  return isCruxRequested() ? SubstructureSearchEngine.Crux : SubstructureSearchEngine.RDKit;
}

export function getCruxService(): Promise<CruxService> {
  cruxService ??= CruxService.create().catch((e) => {
    cruxService = null;
    throw e;
  });
  return cruxService;
}

/** Tests: the next search starts the Crux service anew (from the loader); the current one's workers are let go. */
export async function resetCruxServiceForTests(): Promise<void> {
  const service = await cruxService?.catch(() => null);
  cruxService = null;
  service?.terminateForTests();
}

/** Whether Crux searches `searchType`: every type in Crux mode (Contains / Not contains here, the others in
 * crux-search-types.ts). */
export function isCruxSearch(searchType: SubstructureSearchType): boolean {
  return Object.values(SubstructureSearchType).includes(searchType) &&
    getSubstructureSearchEngine() === SubstructureSearchEngine.Crux;
}

/**
 * Whether Crux searches for the query: the empty one (the pre-search on filter attach, which builds the index), or one
 * Crux reads (getQueryMolSafe gives a molecule on Chem's Crux module), which Crux then matches as RDKit does. Otherwise
 * (a query Crux does not read, Crux not available) RDKit searches.
 */
export async function cruxReadsQuery(molString: string, molBlockFailover: string): Promise<boolean> {
  try {
    const service = await getCruxService();
    if (molString === '' || service.readsQuery(molString, molBlockFailover))
      return true;
    _package.logger.debug(`Crux reads no query from ${molString}, searching with RDKit`);
    return false;
  } catch (e: any) {
    console.warn(`Chem | crux search is not available, searching with RDKit: ${e?.message ?? e}`);
    return false;
  }
}

/** What a Crux search's work is handed by {@link runCruxSearch}. */
export interface CruxSearchRun {
  /** The bit array the search fills (the caller's result). */
  result: BitArray;
  /** Whether the search is to stop: terminated, failed, or superseded by a newer search on the column. */
  isCancelled: () => boolean;
  /** Reports the share of the column searched (an intermediate filter update, spread by FilterUpdateScheduler). */
  progress: (fraction: number) => void;
  /** The service the search runs on: a search that fails on it restarts its workers. */
  useService: (service: CruxService) => void;
}

/**
 * A Crux search's lifecycle, the contract of chemSubstructureSearchLibrary: the returned bit array fills in as
 * `start`'s search goes, reported by the progress event (at most 7 times per search, the last one at 100%), and the
 * terminate event, keyed by `searchKey`, both ends the search and cancels it. A search that is not awaited stops,
 * announcing its end, once `isSuperseded` tells a newer search on the column started. `start` sets the search up (a
 * failure: RDKit searches) and returns the search itself (a failure: Crux restarts, which frees its memory, and RDKit
 * searches) and what to do once it ends; `rdkitSearch` fills the bit array instead. `preSearch`: the pre-search on
 * filter attach (every row matches; no progress event, no fallback).
 */
export async function runCruxSearch(col: DG.Column, searchKey: string, awaitAll: boolean, preSearch: boolean,
  isSuperseded: () => boolean, rdkitSearch: (result: BitArray) => Promise<BitArray>,
  start: (run: CruxSearchRun) => Promise<{search: Promise<void>, done?: () => void, cleanup?: () => void}>):
  Promise<BitArray> {
  const dfName = col.dataFrame?.name ?? '';
  const terminateEventName = getTerminateEventName(dfName, col.name);
  const progressEventName = getSearchProgressEventName(dfName, col.name);
  const result = new BitArray(col.length);
  if (preSearch)
    result.setAll(true);
  let terminated = false;
  let failed = false;
  const terminateSub = awaitAll ? null : grok.events.onCustomEvent(terminateEventName).subscribe((key: string) => {
    terminated ||= key === searchKey;
  });
  const superseded = () => !awaitAll && !preSearch && isSuperseded();
  const isCancelled = () => terminated || failed || superseded();

  let service: CruxService | null = null;
  let generation = 0;
  let cleanup: (() => void) | undefined;
  /** Runs the search on RDKit; `restart` when the crux workers failed, which frees their memory. */
  const fallBack = async (e: any, restart: boolean): Promise<BitArray> => {
    cleanup?.();
    failed = true;
    if (restart)
      service?.restart(generation);
    if (terminated || superseded() || preSearch) {
      terminateSub?.unsubscribe();
      if (!terminated)
        grok.events.fireCustomEvent(terminateEventName, searchKey);
      return result;
    }
    console.warn(`Chem | crux substructure search failed, searching with RDKit: ${e?.message ?? e}`);
    result.setAll(false);
    try {
      return await rdkitSearch(result);
    } finally {
      // a terminate that came while the RDKit search was starting did not reach it
      terminateSub?.unsubscribe();
      if (terminated)
        grok.events.fireCustomEvent(terminateEventName, searchKey);
    }
  };

  let updates: FilterUpdateScheduler | null = null; // from the search's start on
  const run: CruxSearchRun = {result, isCancelled,
    progress: (fraction) => {
      if (!awaitAll && !preSearch)
        updates?.onProgress(fraction);
    },
    useService: (s) => {
      service = s;
      generation = s.generation;
    }};
  let started: {search: Promise<void>, done?: () => void, cleanup?: () => void};
  try {
    started = await start(run);
    cleanup = started.cleanup;
    updates = new FilterUpdateScheduler((fraction) => grok.events.fireCustomEvent(progressEventName, fraction * 100));
  } catch (e: any) {
    return fallBack(e, false);
  }

  const finished = started.search.then(() => {
    terminateSub?.unsubscribe();
    cleanup?.();
    if (terminated)
      return;
    if (!superseded()) {
      started.done?.();
      if (!awaitAll && !preSearch)
        grok.events.fireCustomEvent(progressEventName, 100);
    }
    grok.events.fireCustomEvent(terminateEventName, searchKey);
  }, (e) => fallBack(e, true));
  if (awaitAll)
    await finished;
  else
    finished.catch(() => {});
  return result;
}

/**
 * Crux counterpart of chemSubstructureSearchLibrary (Contains / Not contains) with the same contract
 * ({@link runCruxSearch}): the column's index searched segment by segment, the molecules the index could not add given
 * the main thread's verdict ({@link rowMatcher}: Crux's module, the RDKit search's where it reads neither).
 */
export async function cruxSubstructureSearch(col: DG.Column, molString: string,
  molBlockFailover: string, awaitAll: boolean, searchType: SubstructureSearchType,
  includeMask: BitArray | null, isSuperseded: () => boolean,
  rdkitSearch: (result: BitArray) => Promise<BitArray>): Promise<BitArray> {
  const searchKey = getSearchQueryAndType(molBlockFailover, searchType, Fingerprint.Morgan, 0);
  // the pre-search on filter attach (an empty query): every row matches, the index gets built in the background
  const preSearch = molString === '';
  return runCruxSearch(col, searchKey, awaitAll, preSearch, isSuperseded, rdkitSearch, async (run) => {
    const service = await getCruxService();
    run.useService(service);
    const index = await service.getIndex(col);
    const rdkit = rowMatcher(molString, molBlockFailover, index);
    const cleanup = rdkit.free;
    const done = () => reportUnparsed(index, col);
    if (preSearch)
      return {search: service.build(index, run.isCancelled), cleanup, done};
    let processed = 0;
    const search = service.search(index, molString, molBlockFailover, (segment, hits) => {
      setMatches(run.result, segment, hits, searchType, includeMask, rdkit.match);
      processed += segment.end - segment.start;
      run.progress(processed / col.length);
    }, run.isCancelled);
    return {search, cleanup, done};
  });
}

/** The Crux readings of the cells an index could not add (D9), kept with the index only until its `onRelease` hook
 * runs (crux-service.ts `release`): when the first search or build that set it up (the filter's pre-search is one)
 * ends with no other running on the index, or earlier where the index is dropped or a restart forgets it. They are
 * deleted then and `released` stays set: every later search on the index reads such a cell per row, deleted after. */
interface KeptReadings {
  readings: Map<string, RDMol | null>;
  released: boolean;
}
const keptReadings = new WeakMap<CruxColumnIndex, KeptReadings>();
/** At most this many readings kept per index (a column of such cells beyond it is read per search, as before). */
const MAX_KEPT_READINGS = 10000;

function keptFor(index: CruxColumnIndex): KeptReadings {
  let kept = keptReadings.get(index);
  if (!kept) {
    const fresh: KeptReadings = {readings: new Map(), released: false};
    keptReadings.set(index, kept = fresh);
    (index.onRelease ??= []).push(() => {
      fresh.released = true;
      for (const mol of fresh.readings.values()) {
        try {
          mol?.delete();
        } catch {
          // a module no fresh instance could replace: nothing left to free
        }
      }
      fresh.readings.clear();
    });
  }
  return kept;
}

/**
 * The verdict on a row the index could not parse (D9, 2026-11-30): the main thread's Crux module reads it as Chem's
 * `getMolSafe` reads a cell (a molecule, else the query it is: an uncharged quaternary N, a pentavalent C), once while
 * the index keeps readings ({@link KeptReadings}), else per row, and matches the query on it; RDKit's matcher
 * (engine/rdkit-side.ts `rdkitMatcher`) only where Crux reads neither (null: no molecule); `free` deletes the queries.
 */
function rowMatcher(molString: string, molBlockFailover: string, index: CruxColumnIndex):
  {match: (molecule: string) => boolean | null, free: () => void} {
  const rdkit = rdkitMatcher(molString, molBlockFailover);
  const module = cruxModuleSync();
  if (!module)
    return rdkit;
  const kept = keptFor(index);
  let query: RDMol | null | undefined;
  return {
    match: (molecule) => {
      let mol: RDMol | null = null;
      let own = false; // a reading not kept: deleted after the match
      try {
        if (kept.readings.has(molecule))
          mol = kept.readings.get(molecule)!;
        else {
          mol = molecule ? getMolSafe(molecule, {}, module).mol : null;
          if (!kept.released && kept.readings.size < MAX_KEPT_READINGS)
            kept.readings.set(molecule, mol);
          else
            own = true;
        }
        if (mol) {
          if (query === undefined) // (once: null where the module reads no query)
            query = getQueryMolSafe(molString, molBlockFailover, module);
          if (query)
            return mol.get_substruct_match(query) !== '{}';
        }
      } catch (e) {
        noteCruxError(e); // a trap the module could not recover from: RDKit for the session
      } finally {
        if (own)
          mol?.delete();
      }
      return rdkit.match(molecule);
    },
    free: () => {
      query?.delete();
      rdkit.free();
    },
  };
}

function setMatches(result: BitArray, segment: CruxSegment, hits: Uint32Array, searchType: SubstructureSearchType,
  includeMask: BitArray | null, rdkitMatch: (molecule: string) => boolean | null): void {
  // per segment row: 1 - matches, 2 - does not match, 0 - not a molecule
  const verdicts = new Uint8Array(segment.end - segment.start).fill(2);
  for (const hit of hits)
    verdicts[hit] = 1;
  for (let k = 0; k < segment.failed!.length; k++) {
    const match = rdkitMatch(segment.unparsed![k]);
    if (match === null)
      segment.unparsed![k] = '';
    verdicts[segment.failed![k]] = match === null ? 0 : match ? 1 : 2;
  }
  const wanted = searchType === SubstructureSearchType.CONTAINS ? 1 : 2;
  for (let i = 0; i < verdicts.length; i++) {
    const row = segment.start + i;
    if (verdicts[i] === wanted && (!includeMask || includeMask.getBit(row)))
      result.setFast(row, true);
  }
}

const reportedIndexes = new WeakSet<CruxColumnIndex>();

/** Tells once per column index which molecules crux could not parse (the main thread decides for them: Crux's module,
 * RDKit's where it reads none). */
function reportUnparsed(index: CruxColumnIndex, col: DG.Column): void {
  if (reportedIndexes.has(index) || index.segments.some((s) => !s.unparsed))
    return;
  reportedIndexes.add(index);
  const unparsed = index.segments.flatMap((s) => s.unparsed!).filter((m) => m !== '');
  if (unparsed.length > 0) {
    console.info(`Chem | crux could not parse ${unparsed.length} molecules of ${col.name}, the main thread decides: ` +
      unparsed.slice(0, 5).join(' '));
  }
}

/**
 * Spreads the intermediate filter updates of a search: the first one as soon as results come in (a quick search
 * shows them once, at the end), the next ones at geometrically growing progress.
 */
class FilterUpdateScheduler {
  private sent = 0;
  private next = 0;
  private ratio = 2;
  private readonly start = performance.now();
  private last = this.start;

  constructor(private readonly update: (fraction: number) => void) {}

  onProgress(fraction: number): void {
    if (this.sent >= MAX_INTERMEDIATE_UPDATES || fraction <= 0 || fraction >= 1 || fraction < this.next)
      return;
    const now = performance.now();
    if (now - this.last < MIN_UPDATE_GAP_MS || (now - this.start) * (1 - fraction) / fraction < MIN_UPDATE_GAP_MS)
      return;
    if (this.sent === 0)
      this.ratio = Math.max(2, Math.pow(1 / fraction, 1 / MAX_INTERMEDIATE_UPDATES));
    this.update(fraction);
    this.sent++;
    this.last = now;
    this.next = fraction * this.ratio;
  }
}
