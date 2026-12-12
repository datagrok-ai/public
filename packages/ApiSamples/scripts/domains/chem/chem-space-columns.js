// Chemical space coordinates and clusters for a table: Chem:chemSpaceColumns adds them as columns

const df = await grok.data.getDemoTable('chem/sar_small.csv');
const result = await grok.functions.call('Chem:chemSpaceColumns', {
  table: df, molecules: df.col('smiles'), methodName: 'UMAP', similarityMetric: 'Tanimoto',
  clusterEmbeddings: true, clusterMCS: false});
// result: {x, y, clusters, clusterMcs}, the columns now in the table
const tv = grok.shell.addTableView(df);
tv.scatterPlot({x: result.x.name, y: result.y.name, color: result.clusters.name});
