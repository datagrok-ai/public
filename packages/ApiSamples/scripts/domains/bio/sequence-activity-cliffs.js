// Activity cliffs, pairs of similar sequences with very different activity (adds a scatter plot to the view)

const df = await grok.dapi.files.readCsv('System:AppData/Bio/samples/FASTA_PT_activity.csv');
await grok.data.detectSemanticTypes(df);
const view = grok.shell.addTableView(df); // the function adds its viewer to the current table view

// pass the sequence column itself, although the function's signature names the input a string
await grok.functions.call('Bio:activityCliffs', {table: df, molecules: df.col('sequence'),
  activities: df.col('activity'), similarity: 80, methodName: 'UMAP', similarityMetric: 'Hamming',
  preprocessingFunction: DG.Func.find({package: 'Bio', name: 'macromoleculePreprocessingFunction'})[0]});
if (![...view.viewers].some((v) => v.type === DG.VIEWER.SCATTER_PLOT))
  throw new Error('no activity cliffs plot');
