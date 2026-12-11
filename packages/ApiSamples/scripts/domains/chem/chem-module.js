// Molecule-level work through Chem's engine module (Crux or RDKit, as Chem is set), instead of loading RDKit yourself

const engine = await grok.functions.call('Chem:getChemModule');
const mol = engine.get_mol('CC(=O)Oc1ccccc1C(=O)O');
if (mol === null)
  throw new Error('The engine cannot read the molecule');
const query = engine.get_qmol('c1ccccc1C(=O)O');
try {
  const match = JSON.parse(mol.get_substruct_match(query)); // {atoms: [...], bonds: [...]}, {} when none
  const descriptors = JSON.parse(mol.get_descriptors());
  grok.shell.info(`${mol.get_smiles()}: ${mol.get_num_atoms()} heavy atoms, MW ${descriptors.amw.toFixed(2)}, ` +
    `benzoic acid matched on ${match.atoms.length} atoms`);
} finally {
  // every object the module returns lives in wasm memory until deleted
  mol.delete();
  query.delete();
}
