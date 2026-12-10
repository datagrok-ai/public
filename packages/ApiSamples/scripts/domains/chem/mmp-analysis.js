// Matched molecular pairs on a table view: Chem:mmpAnalysis opens the MMP viewer for one or more activities

const df = await grok.data.getDemoTable('chem/sar_small.csv');
const tv = grok.shell.addTableView(df);
await grok.data.detectSemanticTypes(df);
await grok.functions.call('Chem:mmpAnalysis', {
  table: df, molecules: df.col('smiles'), activities: [df.col('In-vivo Activity')],
  diffTypes: ['delta'], scalings: ['none'], fragmentCutoff: 0.4});
