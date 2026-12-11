// Converts a whole column of molecules to molblocks with Chem:convertMoleculeNotation

const df = DG.DataFrame.fromCsv(`smiles
CC(=O)Oc1ccccc1C(=O)O
CN1C=NC2=C1C(=O)N(C(=O)N2C)C
CC(C)Cc1ccc(cc1)C(C)C(=O)O`);
const molblocks = await grok.functions.call('Chem:convertMoleculeNotation', {
  molecule: df.col('smiles'), targetNotation: DG.chem.Notation.MolBlock});
if (!molblocks.get(0).includes('M  END'))
  throw new Error('Not a molblock');
molblocks.meta.units = DG.UNITS.Molecule.MOLBLOCK;
df.columns.add(molblocks);
grok.shell.addTableView(df);
