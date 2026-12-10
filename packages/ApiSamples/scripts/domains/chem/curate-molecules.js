// Standardizes molecules with Chem:Curate: neutralizes, keeps the main fragment, optionally the canonical tautomer

const df = DG.DataFrame.fromCsv(`smiles
[Na+].CC(=O)[O-]
CC(=O)Oc1ccccc1C(=O)O.Cl
C[NH3+]`);
// Curate adds the column "curated_molecule" to the table you pass
await grok.functions.call('Chem:Curate', {
  data: df, molecules: df.col('smiles'), kekulization: false, normalization: true, reionization: true,
  neutralization: true, tautomerization: false, mainFragment: true});
const curated = df.col('curated_molecule');
if (curated === null || curated.get(0).includes('.'))
  throw new Error('Not curated');
grok.shell.addTableView(df);
