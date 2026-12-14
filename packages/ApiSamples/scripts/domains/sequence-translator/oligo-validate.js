// Checks oligonucleotide sequences with SequenceTranslator's validateSequence, which detects the format itself

// validateSequence needs the oligo library loaded; getTranslationHelper loads it
await grok.functions.call('SequenceTranslator:getTranslationHelper');

const sequences = ['AfsCfsUfacgu', '2*3*16785', 'ijLEFGH', 'AfsXXfacgu'];
const valid = [];
for (const sequence of sequences)
  valid.push(await grok.functions.call('SequenceTranslator:validateSequence', {sequence}));

if (!valid[0] || valid[3])
  throw new Error(`Unexpected validation result ${valid}`);
grok.shell.addTableView(DG.DataFrame.fromColumns([
  DG.Column.fromStrings('sequence', sequences), DG.Column.fromList('bool', 'valid', valid)]));
