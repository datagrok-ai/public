// Butina clustering of molecules by Tanimoto distance: Chem:ButinaMoleculesClustering adds "cluster (Butina)"

const df = await grok.data.getDemoTable('chem/sar_small.csv');
// the returned table is empty: the cluster column goes into the table you pass
await grok.functions.call('Chem:ButinaMoleculesClustering', {data: df, molecules: df.col('smiles'), distanceCutoff: 0.4});
const clusters = df.col('cluster (Butina)');
if (clusters === null)
  throw new Error('No cluster column');
const tv = grok.shell.addTableView(df);
tv.barChart({split: clusters.name});
