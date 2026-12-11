// Chem's similarity and diversity search viewers on a table of molecules

const df = await grok.data.getDemoTable('chem/sar_small.csv');
const tv = grok.shell.addTableView(df);
await grok.data.detectSemanticTypes(df);
// the similarity viewer searches for the current row's molecule
df.currentRowIdx = 0;
tv.addViewer('Chem Similarity Search');
tv.addViewer('Chem Diversity Search');
