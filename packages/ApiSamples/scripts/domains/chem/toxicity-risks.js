// Toxicity risks (mutagenicity, tumorigenicity, irritating and reproductive effects): Chem:getToxicityRisks

const df = DG.DataFrame.fromCsv(`smiles
CC(=O)Oc1ccccc1C(=O)O
c1ccc2ccccc2c1N
O=[N+]([O-])c1ccccc1`);
// risks: 'mutagenicity', 'tumorigenicity', 'irritatingEffects', 'reproductiveEffects'; an empty list computes all
const risks = await grok.functions.call('Chem:getToxicityRisks', {
  molecules: df.col('smiles'), risks: ['mutagenicity', 'irritatingEffects']});
if (risks.columns.length !== 2)
  throw new Error(`Expected 2 risk columns, got ${risks.columns.names()}`);
for (const col of risks.columns.toList())
  df.columns.add(col);
grok.shell.addTableView(df);
