/* Do not change these import lines. Datagrok will import API library in exactly the same manner */
import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {RDModule, RDMol} from '@datagrok-libraries/chem-meta/src/rdkit-api';
import {getChemModule} from '@datagrok-libraries/bio/src/chem/rdkit-module';

/**
 * The Markush Enumerator's chemistry, in one place: the module it reads, checks and joins molecules with, the SMILES of
 * a molecule cell (the core preloaded from a cell) and of a sketcher's MOL block, and the canonical SMILES of the
 * enumerated molecules. All of it is Crux's in both of Chem's chemical engines (the user's choice, 2026-12-01):
 * `Chem:getCruxModule` and `Chem:convertNotationByCrux`, as Chem's `molzip` is. Chem's RDKit.js (2024.09) writes a
 * double bond whose neighbours are all R-labels without its E/Z (`[*:1]/C([*:2])=C(\[*:3])[*:4]`, read from a cell,
 * came back as `C(=C([*:3])[*:4])([*:1])[*:2]`), so in RDKit mode every product of such a core lost its geometry.
 * A Chem without those functions (before 2.1.0) has no `Chem:getChemModule` either: {@link enumeratorModule} then
 * throws, and the enumerator does not open. To follow the Chemical Engine setting again, make {@link cruxInChem}
 * return false: the module, the SMILES and the canonical SMILES are then the engine's in effect (`getChemModule`,
 * `Chem:convertMolNotation`, `Chem:convertNotation`).
 */

/** Whether Chem has Crux in both modes for other packages (`Chem:getCruxModule`, `Chem:convertNotationByCrux`). */
function cruxInChem(): boolean {
  return DG.Func.find({package: 'Chem', name: 'getCruxModule'}).length > 0;
}

/** The module the enumerator reads, checks and joins molecules with (RDKit.js's shape): Crux's, in both modes. It
 * waits for Crux to load (Chem loads it in RDKit mode for this) and throws when Crux does not load. */
export async function enumeratorModule(): Promise<RDModule> {
  if (!cruxInChem())
    return getChemModule();
  const func = DG.Func.find({package: 'Chem', name: 'getCruxModule'})[0];
  return (await func.prepare().call()).getOutputParamValue() as RDModule;
}

/** `molecule` (SMILES, CXSMILES, a MOL block) read by `module` and written as SMILES; null where it reads none. */
function smilesOf(molecule: string, module: RDModule): string | null {
  let mol: RDMol | null = null;
  try {
    mol = module.get_mol(molecule);
    return mol && mol.is_valid() ? mol.get_smiles() || null : null;
  } catch {
    return null;
  } finally {
    mol?.delete();
  }
}

/** The SMILES of a molecule cell (the core the dialog opens with when launched from a cell); null where none (a cell
 * the module does not read: the dialog opens without it, as it did when the conversion gave nothing). */
export async function cellSmiles(cell: DG.Cell, rdkit: RDModule): Promise<string | null> {
  if (!cell || cell.rowIndex < 0 || cell.column?.semType !== DG.SEMTYPE.MOLECULE) return null;
  const raw = cell.value;
  if (!raw) return null;
  if (!cruxInChem()) {
    const mol = DG.chem.isMolBlock(raw) ? raw : await grok.functions.call('Chem:convertMolNotation', {
      molecule: raw,
      sourceNotation: cell.column.getTag(DG.TAGS.UNITS) ?? DG.chem.Notation.Unknown,
      targetNotation: DG.chem.Notation.MolBlock,
    }).catch(() => null);
    return mol ? molblockSmiles(mol, rdkit) : null;
  }
  return smilesOf(String(raw), rdkit);
}

/** The SMILES of a sketcher's MOL block (a drawn core or R-group); null where none. */
export async function molblockSmiles(molblock: string, rdkit: RDModule): Promise<string | null> {
  if (cruxInChem())
    return smilesOf(molblock, rdkit)?.trim() || null;
  try {
    const smi = await grok.functions.call('Chem:convertMolNotation', {
      molecule: molblock,
      sourceNotation: DG.chem.Notation.MolBlock,
      targetNotation: DG.chem.Notation.Smiles,
    });
    return (smi ?? '').toString().trim() || null;
  } catch {
    return null;
  }
}

/** The canonical SMILES of the enumerated molecules (`molecules`, a column of `data`), in parallel on Chem's Crux
 * workers. */
export async function canonicalSmiles(data: DG.DataFrame, molecules: DG.Column<string>): Promise<string[]> {
  const res: DG.Column = cruxInChem() ?
    await grok.functions.call('Chem:convertNotationByCrux', {molecules, targetNotation: DG.chem.Notation.Smiles}) :
    await grok.functions.call('Chem:convertNotation', {data, molecules, targetNotation: DG.chem.Notation.Smiles,
      overwrite: false, join: false, kekulize: false});
  return res.toList();
}
