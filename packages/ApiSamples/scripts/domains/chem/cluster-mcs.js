// The maximum common substructure of each cluster, without Python: Chem:performClusterMCS

const df = DG.DataFrame.fromCsv(`smiles,cluster
CC(=O)Oc1ccccc1C(=O)O,acids
OC(=O)c1ccccc1O,acids
OC(=O)c1ccccc1,acids
CN1C=NC2=C1C(=O)N(C(=O)N2C)C,xanthines
CN1C=NC2=C1C(=O)NC(=O)N2C,xanthines`);
await grok.data.detectSemanticTypes(df);
// clusterCol is the column that assigns each molecule its cluster (strings, or BitBIRCH's int ids)
const mcs = await grok.functions.call('Chem:performClusterMCS', {molCol: df.col('smiles'), clusterCol: df.col('cluster')});
if (!mcs.get(0))
  throw new Error('No MCS');
df.columns.add(mcs);
grok.shell.addTableView(df);
