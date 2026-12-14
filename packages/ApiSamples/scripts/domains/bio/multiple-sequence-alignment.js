// Multiple sequence alignment of a column (Bio's in-browser aligner); returns a gapped, aligned column

const df = DG.DataFrame.fromCsv(`seq
MKTAYIAKQRQISFVKSHFSRQ
MKTAYIAKQRISFVKSHFSRQ
MKAYIAKQRQISFVKSHF
GLFDIVKKVVGALGSL`);
await grok.data.detectSemanticTypes(df);

const aligned = await grok.functions.call('Bio:alignSequences', {sequenceCol: df.col('seq'), clustersCol: null});
if (aligned.getTag('aligned') !== 'SEQ.MSA' || new Set(aligned.toList().map((s) => s.length)).size !== 1)
  throw new Error('not aligned');
if (!df.col(aligned.name))
  df.columns.add(aligned);
grok.shell.addTableView(df);
