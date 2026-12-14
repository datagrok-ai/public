// Adds Peptides' SAR viewers to a table without starting an analysis; they read the sequence and activity columns

const df = await grok.dapi.files.readCsv('System:AppData/Peptides/aligned.csv');
await df.meta.detectSemanticTypes(); // AlignedSequence becomes a Macromolecule column
const tv = grok.shell.addTableView(df);

for (const type of ['Sequence Variability Map', 'Most Potent Residues']) {
  // await the viewer: its properties exist only once Peptides has created it
  const viewer = await df.plot.fromType(type);
  // without this the first numeric column (ID here) is taken as the activity
  viewer.setOptions({activityColumnName: 'IC50', activityScaling: '-lg'});
  tv.addViewer(viewer);
  if (viewer.props.get('activityColumnName') !== 'IC50')
    throw new Error(`${type} did not take IC50 as the activity`);
}
