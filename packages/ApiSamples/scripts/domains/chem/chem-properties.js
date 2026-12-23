// Calculates MW, logP and the formula for a column with Chem:getProperties and adds them to the table

const df = DG.DataFrame.fromCsv(`smiles
CC(=O)Oc1ccccc1C(=O)O
CN1C=NC2=C1C(=O)N(C(=O)N2C)C
CC(C)Cc1ccc(cc1)C(C)C(=O)O`);
// names: MW, HBA, HBD, LogP, LogS, PSA, Rotatable bonds, Stereo centers, Molecule charge, Molecular formula
const props = await grok.functions.call('Chem:getProperties', {
  molecules: df.col('smiles'), selected: ['MW', 'LogP', 'Molecular formula']});
if (Math.abs(props.get('MW', 0) - 180.16) > 0.01)
  throw new Error('Unexpected MW');
for (const col of props.columns.toList())
  df.columns.add(col);
grok.shell.addTableView(df);
