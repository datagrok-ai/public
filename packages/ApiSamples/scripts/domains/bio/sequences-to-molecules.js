// A whole HELM column to molecules (molfiles) with Bio; any notation goes through Bio:toAtomicLevelColumn

const df = DG.DataFrame.fromCsv(`helm,fasta
"PEPTIDE1{[meA].G.L.F.D.I.V.K.K.V.W}$$$$V2.0",MKTAYIAK
"PEPTIDE1{C.A.D.E.F.G.H.I.K.C}$PEPTIDE1,PEPTIDE1,1:R3-10:R3$$$V2.0",GLFDIVKK
"PEPTIDE1{A.C.D.E.F}$$$$V2.0",ACDEFGHI`);
await grok.data.detectSemanticTypes(df);

const mols = await grok.functions.call('Bio:getMolFromHelm', {df: df, helmCol: df.col('helm')});
df.columns.add(mols); // returned, not added
const mols2 = await grok.functions.call('Bio:toAtomicLevelColumn',
  {table: df, sequence: df.col('fasta'), nonlinear: true, highlight: false});
if (mols.semType !== DG.SEMTYPE.MOLECULE || !mols2.get(0))
  throw new Error('no molecules');
if (!df.col(mols2.name))
  df.columns.add(mols2);
grok.shell.addTableView(df);
