import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';

import {_package} from '../package';

const VIEWER_TABLES_PATH: {[key: string]: string} = {
  'Scatter plot': 'files/demog.csv',
  Histogram: 'files/demog.csv',
  'Bar chart': 'files/demog.csv',
  'Pie chart': 'files/demog.csv',
  'Trellis plot': 'files/demog.csv',
  'Matrix plot': 'files/demog.csv',
  '3d scatter plot': 'files/demog.csv',
  'Density plot': 'files/demog.csv',
  'PC Plot': 'files/demog.csv',
  'Box plot': 'files/demog.csv',
  'Tree map': 'files/demog.csv',
  Statistics: 'files/demog.csv',
  'Correlation plot': 'sensors/eeg.csv',
  Calendar: 'files/demog.csv',
  Grid: 'files/smiles.csv',
  Markup: 'files/demog.csv',
  'Tile Viewer': 'chem/sar_small.csv',
  Form: 'files/sar-small.csv',
  //'Shape Map': 'geo/us_2016_election_by_county.csv',
  'Pivot table': 'files/demog.csv',
  Filters: 'files/filters.csv',
};

const VIEWER_LAYOUTS_FILE_NAMES: {[key: string]: string} = {
  'Trellis plot': 'trellis-plot-viewer-layout.json',
  Form: 'form-viewer-layout.json',
  Grid: 'grid-layout.json',
  Filters: 'filters-layout.json',
};

const MARKUP_CONTENT = `# What's Markdown?

Markdown is a lightweight [markup language](https://en.wikipedia.org/wiki/Markdown)
used to create formatted text.

The **Markup viewer** allows you to display text using Markdown notation. 
You can edit the text using the properties panel of the viewer (press F4).

# Dynamic properties:

The text in the **Markup viewer** can include dynamic properties 
that automatically update when the data changes.

* Table name: **#{t.name}**
* Row count: **#{t.rowCount}**
* Selected: **#{t.selection.trueCount}**
* Filtered: **#{t.filter.trueCount}**
* Current row: **#{t.currentRow}**
* Current column: **#{t.currentCol}**
* Current cell value: **#{t.currentCell}**`;


async function loadViewerDemoLayout(tableView: DG.TableView, viewerName: string): Promise<void> {
  const layoutText = await _package.files.readAsText(VIEWER_LAYOUTS_FILE_NAMES[viewerName]);
  tableView.loadLayout(DG.ViewLayout.fromJson(layoutText.replaceAll("tableName", tableView.dataFrame.name)));
  const viewer = Array.from(tableView.viewers)?.find((v) => v.type === viewerName);
  if (viewer)
    grok.shell.windows.help.showHelp(viewer.helpUrl);
}

/** Tables shown as tabs, each with its own layout from `files/<folder>/<file>-layout.json`; the first one opens active */
const VIEWER_DEMO_TABLES: {[key: string]: {folder: string, tables: {[name: string]: string}}} = {
  'Line chart': {folder: 'line-chart', tables: {
    'UK Road Casualties 1969–1984': 'uk-road-casualties',
    'Chick Growth by Diet': 'chick-growth',
    'Crossover PK with Molecule Segments': 'crossover-pk',
  }},
  'Network diagram': {folder: 'network-diagram', tables: {
    'Game of Thrones, Season 1': 'game-of-thrones',
    'Caffeine Metabolism': 'caffeine-metabolism',
    'UK Energy Flows': 'uk-energy-flows',
  }},
};

async function viewerDemoTables(viewerName: string): Promise<void> {
  const {folder, tables} = VIEWER_DEMO_TABLES[viewerName];
  const views: DG.TableView[] = [];
  for (const [name, file] of Object.entries(tables)) {
    const df = await grok.data.loadTable(`${_package.webRoot}files/${folder}/${file}.csv`);
    df.name = name;
    await grok.data.detectSemanticTypes(df);
    // detection does not always recognize the picture columns, such as data URLs
    for (const col of df.columns.toList().filter((c) => c.name.endsWith(' Picture')))
      col.semType = 'ImageUrl';
    const tableView = grok.shell.addTableView(df);
    // a rerun adds these tables before the demo app closes the previous run's, so the platform suffixes them with " (2)"
    tableView.name = df.name = name;
    tableView.loadLayout(DG.ViewLayout.fromJson(await _package.files.readAsText(`${folder}/${file}-layout.json`)));
    views.push(tableView);
  }
  // after the views are added: the demo app hides the help on the first view change
  grok.shell.windows.showContextPanel = false;
  grok.shell.windows.showHelp = true;
  grok.shell.windows.help.syncCurrentObject = false;
  grok.shell.v = views[0];
  const viewer = Array.from(views[0].viewers).find((v) => v.type === viewerName);
  if (viewer)
    grok.shell.windows.help.showHelp(viewer.helpUrl);
}

export async function viewerDemo(viewerName: string, options?: object | null) {
  if (viewerName in VIEWER_DEMO_TABLES) {
    await viewerDemoTables(viewerName);
    return;
  }

  const df = ['Correlation plot', 'Tile Viewer', 'Shape Map'].includes(viewerName) ?
    await grok.data.getDemoTable(VIEWER_TABLES_PATH[viewerName]) :
    await grok.data.loadTable(`${_package.webRoot}/${VIEWER_TABLES_PATH[viewerName]}`);
  await grok.data.detectSemanticTypes(df);

  const tableView = grok.shell.addTableView(df);
  tableView.root.style.visibility = 'hidden';

  grok.shell.windows.showContextPanel = false;
  grok.shell.windows.showHelp = true;
  grok.shell.windows.help.syncCurrentObject = false;

  if (['Form', 'Trellis plot', 'Grid', 'Filters'].includes(viewerName)) {
    await loadViewerDemoLayout(tableView, viewerName);
    tableView.root.style.visibility = '';
    return;
  }

  if (viewerName === DG.VIEWER.TILE_VIEWER) {
    DG.debounce(df.onSemanticTypeDetected, 800).subscribe((_) => {
      const viewer = tableView.addViewer(viewerName, options);
      grok.shell.windows.help.showHelp(viewer.helpUrl);
      dockViewers(tableView, viewer, viewerName);
      tableView.root.style.visibility = '';
    });
    return;
  }

  const viewer = tableView.addViewer(viewerName, options);

  if (viewerName === DG.VIEWER.MARKUP)
    viewer.props.content = MARKUP_CONTENT;

  grok.shell.windows.help.showHelp(viewer.helpUrl);

  dockViewers(tableView, viewer, viewerName);
  tableView.root.style.visibility = '';
}

function dockViewers(tableView: DG.TableView, viewer: DG.Viewer, viewerName: string) {
  const rootNode = tableView.dockManager.rootNode;

  if (viewerName === DG.VIEWER.MARKUP) {
    const viewerNode = tableView.dockManager.dock(viewer, DG.DOCK_TYPE.TOP, null, viewerName, 0.7);
    tableView.dockManager.dock(tableView.filters(), DG.DOCK_TYPE.LEFT, viewerNode, 'Filters', 0.3);
    return;
  }
  if (viewerName === DG.VIEWER.TILE_VIEWER) {
    tableView.dockManager.dock(viewer, DG.DOCK_TYPE.RIGHT, null, viewerName, 0.75);
    return;
  }
  if (viewerName === DG.VIEWER.STATISTICS) {
    tableView.dockManager.dock(tableView.filters(), DG.DOCK_TYPE.RIGHT, rootNode, 'Filters', 0.6);
    tableView.dockManager.dock(viewer, DG.DOCK_TYPE.TOP, null, viewerName, 0.7);
    return;
  }

  const extraViewerName = viewerName === DG.VIEWER.SCATTER_PLOT ? DG.VIEWER.BAR_CHART : DG.VIEWER.SCATTER_PLOT;
  const extraViewer2Name = viewerName === DG.VIEWER.HISTOGRAM ? DG.VIEWER.BAR_CHART : DG.VIEWER.HISTOGRAM;

  const extraViewerNode = tableView.dockManager.dock(tableView.addViewer(extraViewerName), DG.DOCK_TYPE.RIGHT, rootNode, extraViewerName, 0.5);
  tableView.dockManager.dock(tableView.addViewer(extraViewer2Name), DG.DOCK_TYPE.RIGHT, extraViewerNode, extraViewer2Name, 0.3);
  const viewerNode = tableView.dockManager.dock(viewer, DG.DOCK_TYPE.TOP, null, viewerName, 0.7);
  tableView.dockManager.dock(tableView.filters(), DG.DOCK_TYPE.LEFT, viewerNode, 'Filters', 0.3);
}
