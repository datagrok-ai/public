// Splits a sequence column into one column per position (each tagged as a Monomer)

const df = DG.DataFrame.fromCsv(`helm
"PEPTIDE1{[meA].G.L.F.D}$$$$V2.0"
"PEPTIDE1{A.G.L.Y.D}$$$$V2.0"
"PEPTIDE1{A.[dK].L.F}$$$$V2.0"`);
await grok.data.detectSemanticTypes(df);

const positions = await grok.functions.call('Bio:splitToMonomersColumns', {table: df, sequence: df.col('helm')});
if (positions.columns.length !== 5 || positions.col('1').semType !== 'Monomer')
  throw new Error(`unexpected split: ${positions.columns.names()}`);
grok.shell.addTableView(positions);
