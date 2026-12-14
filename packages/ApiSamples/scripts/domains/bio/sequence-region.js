// A region (sub-sequence) of every row, positions 3 to 8, by the sequence handler and by Bio's function

const df = DG.DataFrame.fromCsv(`seq
MKTAYIAKQRQISFVKSHFSRQ
GLFDIVKKVVGALGSL
ACDEFGHIKLMNPQRSTVWY`);
await grok.data.detectSemanticTypes(df);
const seq = df.col('seq');

// 0-based indices, the end included; the new column has the source's notation
const seqHelper = await grok.functions.call('Bio:getSeqHelper');
const region = seqHelper.getSeqHandler(seq).getRegion(2, 7, 'region');
df.columns.add(region);

// the same as a function, by position names ('1', '2', ... for a column without numbering)
const region2 = await grok.functions.call('Bio:getRegion', {sequence: seq, start: '3', end: '8', name: 'region 3-8'});
df.columns.add(region2);
if (region.get(1) !== 'FDIVKK' || region2.get(1) !== 'FDIVKK')
  throw new Error(`unexpected region: ${region.get(1)}, ${region2.get(1)}`);
grok.shell.addTableView(df);
