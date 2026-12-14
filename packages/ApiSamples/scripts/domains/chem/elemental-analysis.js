// Counts atoms of each element per molecule: Chem:runElementalAnalysis adds a column per element, returns their names

const df = DG.DataFrame.fromCsv(`smiles
CC(=O)Oc1ccccc1C(=O)O
CN1C=NC2=C1C(=O)N(C(=O)N2C)C
ClC(Cl)(Cl)Br`);
const names = await grok.functions.call('Chem:runElementalAnalysis', {table: df, molecules: df.col('smiles')});
if (df.get('C', 0) !== 9 || !names.includes('Cl'))
  throw new Error('Unexpected element counts');
grok.shell.addTableView(df);
