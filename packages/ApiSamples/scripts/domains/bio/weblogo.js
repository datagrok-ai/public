// WebLogo (Bio's viewer) of an aligned sequence column

const df = await grok.dapi.files.readCsv('System:AppData/Bio/samples/FASTA_PT_activity.csv');
await grok.data.detectSemanticTypes(df);
const view = grok.shell.addTableView(df);
const logo = await df.plot.fromType('WebLogo', {sequenceColumnName: 'sequence'});
view.dockManager.dock(logo, DG.DOCK_TYPE.DOWN);
