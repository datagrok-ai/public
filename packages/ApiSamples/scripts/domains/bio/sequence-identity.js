// Identity and similarity of every sequence to a reference, and the identity of two sequences

const df = DG.DataFrame.fromCsv(`seq
MKTAYIAKQRQISFVK
MKTAYIAKQRQISFVR
GLFDIVKKVVGALGSL`);
await grok.data.detectSemanticTypes(df);
const reference = 'MKTAYIAKQRQISFVK';

// each function adds its column to the table and returns it
const identity = await grok.functions.call('Bio:sequenceIdentityScoring',
  {table: df, macromolecule: df.col('seq'), reference: reference});
await grok.functions.call('Bio:sequenceSimilarityScoring', {table: df, macromolecule: df.col('seq'), reference: reference});
const pair = await grok.functions.call('Bio:seqIdentity', {seq: 'MKTAYIAK', ref: 'MKTAYIAR'});
if (identity.get(0) !== 1 || Math.abs(pair - 7 / 8) > 1e-6)
  throw new Error(`unexpected identity: ${identity.get(0)}, ${pair}`);
grok.shell.addTableView(df);
