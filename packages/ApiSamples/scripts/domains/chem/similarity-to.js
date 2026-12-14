// Similarity of every molecule in a column to a query with Chem:similarityTo (the column is added to the table)

const df = DG.DataFrame.fromCsv(`smiles
OC(=O)c1ccccc1O
CN1C=NC2=C1C(=O)N(C(=O)N2C)C
CC(=O)Oc1ccccc1C(=O)O
CC(C)Cc1ccc(cc1)C(C)C(=O)O`);
const scores = await grok.functions.call('Chem:similarityTo', {
  table: df, molecules: df.col('smiles'), query: 'CC(=O)Oc1ccccc1C(=O)O'});
if (scores.get(2) !== 1)
  throw new Error('A molecule should be identical to itself');
grok.shell.addTableView(df);
