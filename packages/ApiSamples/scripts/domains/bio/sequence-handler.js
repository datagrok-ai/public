// The sequence handler gives the notation, the alphabet, the monomers of a row and the row as HELM, for any notation

const df = DG.DataFrame.fromCsv(`seq
MKTAYIAKQRQISFVKSHFSRQ
GLFDIVKKVVGALGSL
ACDEFGHIKLMNPQRSTVWY`);
await grok.data.detectSemanticTypes(df);

const seqHelper = await grok.functions.call('Bio:getSeqHelper');
const sh = seqHelper.getSeqHandler(df.col('seq'));
const monomers = sh.getSplitted(1);
const symbols = Array.from({length: monomers.length}, (_, i) => monomers.getOriginal(i));
if (sh.notation !== 'fasta' || symbols.join('') !== 'GLFDIVKKVVGALGSL')
  throw new Error(`unexpected split: ${sh.notation} ${symbols}`);
grok.shell.info(`${sh.notation}, alphabet ${sh.alphabet}, row 1 has ${monomers.length} monomers: ${symbols.join(' ')}`);
grok.shell.info(`Row 1 as HELM: ${sh.getHelm(1)}`);
