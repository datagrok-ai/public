// Opens Peptides' SAR dialog for a peptide table; the user picks the activity column and clicks OK

const df = await grok.dapi.files.readCsv('System:AppData/Peptides/aligned.csv');
await df.meta.detectSemanticTypes(); // AlignedSequence becomes a Macromolecule column
grok.shell.addTableView(df); // the dialog works on the current table

await grok.functions.call('Peptides:peptidesDialog');
if (!DG.Dialog.getOpenDialogs().some((d) => d.title === 'Analyze Peptides'))
  throw new Error('The SAR dialog did not open');
