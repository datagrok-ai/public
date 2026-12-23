// Activity cliffs on a table view: Chem:activityCliffs adds a scatter plot of similar molecules with different activity

const df = await grok.data.getDemoTable('chem/activity_cliffs.csv');
const tv = grok.shell.addTableView(df);
await grok.data.detectSemanticTypes(df);
await grok.functions.call('Chem:activityCliffs', {
  table: df, molecules: df.col('smiles'), activities: df.col('Activity'), similarity: 80,
  methodName: 'UMAP', similarityMetric: 'Tanimoto'});
if (!Array.from(tv.viewers).some((v) => v.type === DG.VIEWER.SCATTER_PLOT))
  throw new Error('No activity cliffs plot');
