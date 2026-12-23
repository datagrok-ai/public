// Morgan fingerprints as BitSets (Chem:getMorganFingerprint, Chem:getMorganFingerprints) and Tanimoto scores

const aspirin = await grok.functions.call('Chem:getMorganFingerprint', {molString: 'CC(=O)Oc1ccccc1C(=O)O'});
const df = DG.DataFrame.fromCsv(`smiles
OC(=O)c1ccccc1O
CN1C=NC2=C1C(=O)N(C(=O)N2C)C
CC(C)Cc1ccc(cc1)C(C)C(=O)O`);
const fingerprints = await grok.functions.call('Chem:getMorganFingerprints', {molColumn: df.col('smiles')});
df.columns.addNewFloat('Tanimoto to aspirin')
  .init((i) => fingerprints.get(i).similarityTo(aspirin, DG.SIMILARITY_METRIC.TANIMOTO));
if (!(df.get('Tanimoto to aspirin', 0) > df.get('Tanimoto to aspirin', 1)))
  throw new Error('Salicylic acid should be closer to aspirin than caffeine');
grok.shell.addTableView(df);
