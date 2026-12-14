// Sequence space, a 2D projection of the sequences by their pairwise distance (adds a scatter plot to the view)

const df = await grok.dapi.files.readCsv('System:AppData/Bio/samples/FASTA_PT_activity.csv');
await grok.data.detectSemanticTypes(df);
grok.shell.addTableView(df); // the function adds its viewer to the current table view

const plot = await grok.functions.call('Bio:sequenceSpaceTopMenu', {table: df, molecules: df.col('sequence'),
  methodName: 'UMAP', similarityMetric: 'Hamming', plotEmbeddings: true});
if (plot?.type !== DG.VIEWER.SCATTER_PLOT)
  throw new Error('no sequence space');
