// Macromolecule columns, what detection sets (semType, units, alphabet, separator) and how to tag a column yourself

const df = DG.DataFrame.fromCsv(`fasta,separator,helm
MKTAYIAKQRQISFVKSHFSRQ,M-K-T-A-Y-I-A-K-Q-R,"PEPTIDE1{[meA].G.L.F.D.I.V.K.K.V.W}$$$$V2.0"
GLFDIVKKVVGALGSL,G-L-F-D-I-V-K-K-V-V,"PEPTIDE1{C.A.D.E.F.G.H.I.K.C}$PEPTIDE1,PEPTIDE1,1:R3-10:R3$$$V2.0"
ACDEFGHIKLMNPQRSTVWY,A-C-D-E-F-G-H-I-K-L,"PEPTIDE1{A.C.D.E.F}$$$$V2.0"`);
await grok.data.detectSemanticTypes(df);
for (const col of df.columns) {
  if (col.semType !== DG.SEMTYPE.MACROMOLECULE || col.meta.units !== col.name)
    throw new Error(`${col.name}: detected as ${col.semType} ${col.meta.units}`);
  grok.shell.info(`${col.name}: alphabet ${col.getTag('alphabet')}, separator ${col.getTag('separator')}`);
}

// A column you build yourself: set the semantic type, the units and, for FASTA, the alphabet (DNA, RNA, PT or UN)
const dna = df.columns.add(DG.Column.fromStrings('dna', ['ATGGCCTAA', 'ATGAAATGA', 'ATGTTTTAG']));
dna.semType = DG.SEMTYPE.MACROMOLECULE;
dna.meta.units = 'fasta';
dna.setTag('alphabet', 'DNA');
const seqHelper = await grok.functions.call('Bio:getSeqHelper');
if (seqHelper.getSeqHandler(dna).alphabet !== 'DNA')
  throw new Error('the hand-tagged column is not DNA');
grok.shell.addTableView(df);
