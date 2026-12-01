/**
 * The RDKit side of features that live outside `engine/`, where it is RDKit's alone: RDKit's worker pool (RDKit mode's
 * searches and column jobs), conversions whose next step is RDKit's, the reaction cells' RDKit drawing, the RDKit
 * answers for rows and cores Crux leaves. With `chem-engine.ts` (`rdkitModule`, `byEngineModule`, `renderingModule`),
 * `rdkit-service/`, `rdkit.worker.ts` and RDKit's loader (`utils/chem-common-rdkit.ts`) this is the engine layer: code
 * outside it reaches RDKit only through it. When RDKit goes, the layer's RDKit parts go, and the compiler names the
 * RDKit branches left at the features' entries.
 */
import * as DG from 'datagrok-api/dg';
import {RDMol, RDReaction} from '@datagrok-libraries/chem-meta/src/rdkit-api';
import type {RdKitService} from '../rdkit-service/rdkit-service';
import {_rdKitService, drawRdKitReactionToOffscreenCanvas, getRdKitService, initRdKitService}
  from '../utils/chem-common-rdkit';
import {convertWith} from '../utils/convert-notation-utils';
import {getMolSafe, getQueryMolSafe} from '../utils/mol-creation_rdkit';
import {hasNewLines} from '../utils/chem-common';
import {MAX_SMILES_LENGTH} from '../utils/chem-constants';
import {rdkitModule} from './chem-engine';

/** RDKit's worker pool, started on the first call (RDKit mode's searches; Crux's fallbacks). */
export function rdkitPool(): Promise<RdKitService> {
  return getRdKitService();
}

/** Starts RDKit's worker pool, not waiting for it (a warm-up: the substructure filter's, in RDKit mode; the SAR matrix
 * warms up through {@link rdkitPool}). */
export function startRdKitPool(): Promise<void> {
  return initRdKitService();
}

/** Whether RDKit's worker pool has started (a cancel then has workers to stop). */
export function rdkitPoolStarted(): boolean {
  return (_rdKitService?.timesInitialized ?? 0) > 0;
}

/** `_convertMolNotation` by RDKit in both modes: for code whose next step is RDKit's (reaction drawing in RDKit mode,
 * the substructure filter's query names where the engine's module names none). */
export function convertMolNotationByRdKit(moleculeString: string, sourceNotation: DG.chem.Notation,
  targetNotation: DG.chem.Notation, addHs: boolean = false): string {
  if (sourceNotation === targetNotation)
    throw new Error(`Convert molecule notation: source and target notations must differ: "${sourceNotation}"`);
  return convertWith(moleculeString, sourceNotation, targetNotation, rdkitModule(), addHs, false)!;
}

/** A V3000 molecule's SMILES by RDKit's module (the molecule's, else the query's; the block itself where both throw):
 * the scaffold tree's sample, for the rows the Crux workers convert none of, and every row in RDKit mode. */
export function v3000SmilesByRdKit(molStr: string): string | undefined {
  const rdkit = rdkitModule();
  let mTmp = null;
  try {
    mTmp = rdkit.get_mol(molStr);
  } catch {
    try {
      mTmp = rdkit.get_qmol(molStr);
    } catch {
      return molStr;
    }
  }
  if (mTmp === null)
    return undefined;
  const smiles = mTmp.get_smiles();
  mTmp.delete();
  return smiles;
}

/** A core's MOL block for the R-group Core column by RDKit's module; null for none. */
export function rdkitCoreMolblock(molStr: string): string | null {
  if (!molStr || (!hasNewLines(molStr) && molStr.length > MAX_SMILES_LENGTH))
    return null; // do not attempt to parse very long SMILES, will cause MOB.
  const rdkit = rdkitModule();
  let mol: RDMol | null = null;
  try {
    mol = rdkit.get_mol(molStr); //try to get mol. In case fail - try to get qmol
    if (!mol)
      mol = rdkit.get_qmol(molStr);
    return mol ? mol.get_molblock().replace('ISO', 'RGP') : null;
  } catch {
    return null; // empty for invalid molecules
  } finally {
    mol?.delete();
  }
}

/**
 * The RDKit side of Contains / Not contains on the Crux index (crux/crux-searches.ts): the verdict of the RDKit search,
 * which parses more leniently, on a molecule Crux cannot parse (null: RDKit reads none from it either); `free` deletes
 * its query.
 */
export function rdkitMatcher(molString: string, molBlockFailover: string):
  {match: (molecule: string) => boolean | null, free: () => void} {
  let query: RDMol | null | undefined;
  return {
    match: (molecule) => {
      const mol = molecule ? getMolSafe(molecule, {}, rdkitModule()).mol : null;
      try {
        query ??= mol ? getQueryMolSafe(molString, molBlockFailover, rdkitModule()) : undefined;
        return mol ? !!query && mol.get_substruct_match(query) !== '{}' : null;
      } finally {
        mol?.delete();
      }
    },
    free: () => query?.delete(),
  };
}

/** The Identifiers panel's InChI, InChIKey and molecular weight (the descriptor `mwDescriptor`) by RDKit's module, for
 * the molecules Crux gives none (RDKit mode, Crux's fallback); null where RDKit reads no molecule. */
export function identifiersByRdKit(molfile: string, mwDescriptor: string):
  {inchi: string, inchiKey: string, mw: number} | null {
  const rdkit = rdkitModule();
  const mol = getMolSafe(molfile, {}, rdkit);
  if (!mol.mol)
    return null;
  try {
    const inchi = mol.mol.get_inchi();
    return {inchi, inchiKey: rdkit.get_inchikey_for_inchi(inchi), mw: JSON.parse(mol.mol.get_descriptors())[mwDescriptor]};
  } finally {
    mol.mol.delete();
  }
}

/** A reaction cell's reaction by RDKit's module (RDKit mode's reaction cells); null, logged, for none. */
export function readReactionByRdKit(reactionString: string, details: object = {}): RDReaction | null {
  let rxn: RDReaction | null = null;
  try {
    rxn = rdkitModule().get_rxn(reactionString, JSON.stringify(details));
  } catch { }
  if (!rxn)
    console.error('Chem | RDKit could not parse reaction: `' + reactionString + '`');
  return rxn;
}

/** RDKit's picture of a reaction {@link readReactionByRdKit} read, `w` x `h`, on `canvas` (cleared first). */
export function drawReactionByRdKit(rxn: RDReaction, w: number, h: number, canvas: OffscreenCanvas): void {
  drawRdKitReactionToOffscreenCanvas(rxn, w, h, canvas);
}
