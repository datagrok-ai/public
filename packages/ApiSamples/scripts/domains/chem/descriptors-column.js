// RDKit descriptors for a column as a new table: Chem:getDescriptors (names: Chem:chemDescriptorsTree)

const df = DG.DataFrame.fromCsv(`smiles
CC(=O)Oc1ccccc1C(=O)O
CN1C=NC2=C1C(=O)N(C(=O)N2C)C
CC(C)Cc1ccc(cc1)C(C)C(=O)O`);
const descriptors = await grok.functions.call('Chem:getDescriptors', {
  molecules: df.col('smiles'), selected: ['MolWt', 'TPSA', 'NumHDonors', 'qed']});
if (descriptors.columns.length !== 4)
  throw new Error('Expected 4 descriptor columns');
grok.shell.addTableView(descriptors);
