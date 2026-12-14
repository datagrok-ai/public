// Converts a FASTA column to HELM and to separator notation

const df = DG.DataFrame.fromCsv(`fasta
MKTAYIAKQRQISFVKSHFSRQ
GLFDIVKKVVGALGSL
ACDEFGHIKLMNPQRSTVWY`);
await grok.data.detectSemanticTypes(df);

// the handler returns new columns, tagged for their notation; add them to the table yourself
const seqHelper = await grok.functions.call('Bio:getSeqHelper');
const sh = seqHelper.getSeqHandler(df.col('fasta'));
df.columns.add(sh.convert('separator', '-'));

// Bio's function does the same and adds the column to the table
const helm = await grok.functions.call('Bio:convertNotation',
  {table: df, sequence: df.col('fasta'), targetNotation: 'helm'});
if (helm.meta.units !== 'helm' || helm.get(1) !== 'PEPTIDE1{G.L.F.D.I.V.K.K.V.V.G.A.L.G.S.L}$$$$')
  throw new Error(`unexpected HELM: ${helm.get(1)}`);
grok.shell.addTableView(df);
