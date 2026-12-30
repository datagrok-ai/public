//api: DG.GridColumnList.addViewer
// A summary table: a row per group, with viewers of the group's own rows in its cells.
//
// "addViewer" takes the table with the rows and the key columns that tell which of them belong to a row of the grid.
// It syncs nothing: link the tables as well to make the second one follow the first.

const patients = grok.data.demo.demog(1000);
const keys = ['race', 'sex'];
const groups = patients.groupBy(keys).count('patients').avg('age').aggregate();
groups.name = 'groups';

const view = grok.shell.addTableView(groups);
const grid = view.grid;
grid.props.rowHeight = 90;
grid.columns.addViewer(DG.VIEWER.HISTOGRAM, patients, keys, keys, {valueColumnName: 'age'}).width = 160;
grid.columns.addViewer(DG.VIEWER.SCATTER_PLOT, patients, keys, keys, {xColumnName: 'height', yColumnName: 'weight'}).width = 160;
grid.columns.addViewer(DG.VIEWER.PIE_CHART, patients, keys, keys, {categoryColumnName: 'disease'}).width = 120;

// The table below shows the patients of the current group
view.dockManager.dock(DG.Viewer.grid(patients), DG.DOCK_TYPE.DOWN, null, 'Patients', 0.35);
grok.data.linkTables(groups, patients, keys, keys, [DG.SYNC_TYPE.CURRENT_ROW_TO_FILTER], {initialSync: true});
