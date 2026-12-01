import {RDModule, RDMol} from '@datagrok-libraries/chem-meta/src/rdkit-api';
import {byEngineModule, withMol} from '../../engine/chem-engine';
import {CruxSizeKind, pastCruxLimit} from '../../utils/chem-constants';

/**
 * `read(mol, module)` of a structure parsed on the main thread by the "Chemical engine" (src/engine/README.md): Crux's
 * module in Crux mode, the module the build's other structures come from (the workers' canonical SMILES, fragments and
 * links), and RDKit's where Crux reads none or throws; RDKit's in RDKit mode. Null where the structure does not read
 * (`get_mol`'s must be valid; `get_qmol`'s when `asQuery`), `read` gives null or throws on RDKit. `read` parses any
 * other structure it needs on `module`. A SMILES past Crux's practical limit for the call's `kind` (D8,
 * utils/chem-constants.ts `CRUX_ATOM_LIMITS`) goes to no engine: null, as a structure no engine reads.
 */
export function withEngineMol<T>(call: string, smiles: string, read: (mol: RDMol, module: RDModule) => T | null,
  asQuery = false, kind: CruxSizeKind = 'read'): T | null {
  if (pastCruxLimit(smiles, kind))
    return null; // no engine: past Crux's practical limit for the call, and RDKit.js fails sooner (D8)
  return byEngineModule(call, (module, crux) =>
    withMol(module, crux, smiles, (mol) => asQuery || mol.is_valid() ? read(mol, module) : null, asQuery));
}
