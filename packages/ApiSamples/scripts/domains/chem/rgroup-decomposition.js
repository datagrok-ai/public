// R-group decomposition without Python: Chem:rGroupDecomposition adds Core, R1, R2, ... columns for a core with attachment points

const df = await grok.data.getDemoTable('chem/sar_small.csv');
// also adds a column marking matches and filters the table to them; returns the names of the columns to plot
const result = await grok.functions.call('Chem:rGroupDecomposition', {
  df, molColName: 'smiles', core: 'O=C1CN=C(c2ccccc2N1[*:1])C1CCCCC1', rGroupName: 'R',
  rGroupMatchingStrategy: 'Greedy', onlyMatchAtRGroups: false});
if (df.col('R1') === null)
  throw new Error('No R-group columns');
const tv = grok.shell.addTableView(df);
tv.scatterPlot({x: result.xAxisColName, y: result.yAxisColName});
