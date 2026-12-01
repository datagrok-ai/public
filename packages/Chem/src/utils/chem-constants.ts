/**
 * Leaf module for primitive chemistry constants shared across the package — including
 * web-worker code. Keep it import-free (NO `datagrok-api` imports) so it stays safe to
 * bundle into worker entry points.
 */

/**
 * Maximum SMILES string length the package will attempt to parse. Longer SMILES are
 * skipped — parsing very long SMILES is slow and can crash RDKit/OCL. Molblocks
 * (which contain newlines) are exempt from this cap.
 */
export const MAX_SMILES_LENGTH = 5000;

/**
 * Crux's practical limits in atoms, per kind of call (crux-orchestrator run-2026-11-30/coordgen.md, D8): past them a
 * call takes more than ~10 s or fails. RDKit.js fails sooner on each, so a structure past its call's limit goes to no
 * engine rather than to RDKit. `read`: get_mol / get_qmol, get_smiles, get_num_atoms, get_substruct_match; `layout`:
 * set_new_coords(), generate_aligned_coords without CoordGen, get_molblock of a molecule without coordinates;
 * `coordGen`: set_new_coords(true), generate_aligned_coords with useCoordGen on a molecule without coordinates;
 * `descriptors`: get_descriptors (10,000 since the vendored file has crux-core's descriptors-no-balaban, 787dded2d:
 * an 8,572-atom peptide 0.8 s / 14 MB, 21,292 atoms 6 s / 24 MB; 2,000 before).
 */
export const CRUX_ATOM_LIMITS = {read: 20000, layout: 10000, coordGen: 2000, descriptors: 10000} as const;
export type CruxSizeKind = keyof typeof CRUX_ATOM_LIMITS;

const SMILES_ATOM = /\[[^\]]*\]|Br|Cl|[BCNOPSFI]|[bcnops]|\*/g;

/** The atoms a SMILES or SMARTS names, from its text without parsing it (a CXSMILES extension left out): the parsed
 * atom count on 5,000 of 5,000 ChEMBL SMILES. */
export function smilesAtomCount(s: string): number {
  const bar = s.indexOf(' |');
  return ((bar < 0 ? s : s.slice(0, bar)).match(SMILES_ATOM) ?? []).length;
}

/** Whether a SMILES is past Crux's practical limit for `kind`; a molblock never is (each atom is a line). An atom
 * takes at least one character, so a shorter text is never counted. */
export function pastCruxLimit(s: string, kind: CruxSizeKind): boolean {
  const limit = CRUX_ATOM_LIMITS[kind];
  return !!s && s.length > limit && !s.includes('\n') && smilesAtomCount(s) > limit;
}
