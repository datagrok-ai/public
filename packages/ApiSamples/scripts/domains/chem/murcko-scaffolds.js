// Bemis-Murcko scaffolds of each molecule: Chem:MurckoScaffolds adds the column "scaffolds" to the table

const df = DG.DataFrame.fromCsv(`smiles
CC(=O)Oc1ccccc1C(=O)O
CN1C=NC2=C1C(=O)N(C(=O)N2C)C
CC(C)Cc1ccc(cc1)C(C)C(=O)O`);
// the returned table is empty: the result goes into the table you pass
await grok.functions.call('Chem:MurckoScaffolds', {data: df, smiles: df.col('smiles')});
if (df.get('scaffolds', 0) !== 'c1ccccc1')
  throw new Error(`Unexpected scaffold ${df.get('scaffolds', 0)}`);
grok.shell.addTableView(df);
