// Docks Peptides' SAR launch panel (the 'Peptides' panel of a sequence column) next to your table

const df = await grok.dapi.files.readCsv('System:AppData/Peptides/aligned.csv');
await df.meta.detectSemanticTypes(); // AlignedSequence becomes a Macromolecule column
const tv = grok.shell.addTableView(df);

// a DG.Widget: sequence logo, activity inputs and a Launch SAR button that starts the analysis in this view
const panel = await grok.functions.call('Peptides:peptidesPanel', {col: df.col('AlignedSequence')});
tv.dockManager.dock(panel.root, DG.DOCK_TYPE.RIGHT, null, 'Peptides SAR', 0.45);
