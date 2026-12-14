// Finds the sequences that contain a motif (a monomer run or a regular expression)

const df = DG.DataFrame.fromCsv(`id,seq
p1,MKTAYIAKQRQISFVK
p2,GLFDIVKKVVGALGSL
p3,ACDEFGKKVVHIKLMN`);
await grok.data.detectSemanticTypes(df);

const hits = await grok.functions.call('Bio:motifSearch', {table: df, sequence: df.col('seq'), motif: 'KKVV'});
if (hits.rowCount !== 2)
  throw new Error(`expected 2 hits, got ${hits.rowCount}`);
grok.shell.addTableView(hits);
