import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';

import {_package} from '../package';

const GRID_HELP = '/help/visualize/viewers/grid';

async function openTable(file: string, name: string): Promise<DG.DataFrame> {
  const df = await grok.data.loadTable(`${_package.webRoot}files/${file}`);
  df.name = name;
  await grok.data.detectSemanticTypes(df);
  return df;
}

function openView(df: DG.DataFrame, help: string = GRID_HELP): DG.TableView {
  const view = grok.shell.addTableView(df);
  grok.shell.windows.showContextPanel = false;
  grok.shell.windows.showHelp = true;
  grok.shell.windows.help.syncCurrentObject = false;
  grok.shell.windows.help.showHelp(help);
  return view;
}

/** A row per disease with viewers of its patients in the cells; the table below follows the current row. */
export async function summaryTablesDemo(): Promise<void> {
  const patients = await openTable('demog.csv', 'Patients');
  const diseases = patients.groupBy(['DIS_POP']).count('Patients').avg('AGE', 'Average age').aggregate();
  diseases.name = 'Diseases';
  const key = ['DIS_POP'];

  const view = openView(diseases);
  const grid = view.grid;
  grid.props.rowHeight = 110;
  const add = (name: string, width: number, column: DG.GridColumn) => {
    column.name = name;
    column.width = width;
  };
  add('Age', 150, grid.columns.addViewer(DG.VIEWER.HISTOGRAM, patients, key, key, {valueColumnName: 'AGE'}));
  add('Height and weight', 160, grid.columns.addViewer(DG.VIEWER.SCATTER_PLOT, patients, key, key,
    {xColumnName: 'HEIGHT', yColumnName: 'WEIGHT', colorColumnName: 'SEX'}));
  add('Sex', 110, grid.columns.addViewer(DG.VIEWER.PIE_CHART, patients, key, key, {categoryColumnName: 'SEX'}));
  add('Severity', 170, grid.columns.addViewer(DG.VIEWER.BAR_CHART, patients, key, key, {splitColumnName: 'SEVERITY'}));

  view.dockManager.dock(DG.Viewer.grid(patients), DG.DOCK_TYPE.DOWN, null, 'Patients of the current disease', 0.3);
  grok.data.linkTables(diseases, patients, key, key, [DG.SYNC_TYPE.CURRENT_ROW_TO_FILTER]);
  diseases.currentRowIdx = 0;
}

/** Several columns of a row drawn as one small chart. */
export async function rowSummariesDemo(): Promise<void> {
  const df = await openTable('sar-small.csv', 'Compounds');
  const absorption = ['Pgp-Inhibitor', 'Pgp-Substrate', 'HIA', 'F(20%)', 'F(30%)', 'BBB'];
  const inhibition = df.columns.names().filter((name) => name.startsWith('CYP') && name.endsWith('Inhibitor'));
  for (const name of [...absorption, ...inhibition])
    df.col(name)!.meta.format = '0.00';

  const {grid} = openView(df);
  grid.props.rowHeight = 100;
  const add = (cellType: string, name: string, columnNames: string[], width: number) => {
    const column = grid.columns.add({cellType, gridColumnName: name});
    column.settings = {...column.settings, [cellType]: {columnNames}};
    column.width = width;
    return name;
  };
  const summaries = [
    add('radar', 'Absorption', absorption, 110),
    add('smartform', 'Absorption values', absorption, 190),
    add('barchart', 'CYP inhibition', inhibition, 120),
    add('sparkline', 'CYP profile', inhibition, 140),
    add('piechart', 'CYP shares', inhibition, 100),
  ];
  grid.columns.setOrder(['smiles', ...summaries, ...absorption, ...inhibition]);
  grid.columns.byName('smiles')!.width = 180;
  grid.horzScroll.scrollTo(0);
}

/** Colors that tell the values, and columns gathered under a common header. */
export async function colorCodingDemo(): Promise<void> {
  const df = await openTable('demog.csv', 'Patients');
  df.col('AGE')!.meta.colors.setLinear([DG.Color.white, DG.Color.fromHtml('#73aff5')]);
  df.col('HEIGHT')!.meta.colors.setLinear([DG.Color.blue, DG.Color.white, DG.Color.red]);
  df.col('WEIGHT')!.meta.colors.setConditional({'<60': '#73aff5', '60-90': '#b2df8a', '>90': '#ffa24a'});
  df.col('SEVERITY')!.meta.colors.setCategorical({'None': '#d9d9d9', 'Low': '#b2df8a', 'Medium': '#ffd27f', 'High': '#ffa24a',
    'Critical': '#e96b6b'});
  df.col('SEX')!.meta.colors.setCategorical();
  for (const name of ['HEIGHT', 'WEIGHT'])
    df.col(name)!.meta.format = '0.0';
  df.meta.setGroups({
    Subject: {columns: ['SEX', 'AGE', 'RACE'], color: '#73aff5'},
    Body: {columns: ['HEIGHT', 'WEIGHT'], color: '#ffa24a'},
    Condition: {columns: ['DIS_POP', 'SEVERITY'], color: '#b2df8a'},
  });

  const {grid} = openView(df, `${GRID_HELP}#color-code-columns`);
  grid.columns.setOrder(['USUBJID', 'SEX', 'AGE', 'RACE', 'HEIGHT', 'WEIGHT', 'DIS_POP', 'SEVERITY', 'STARTED', 'CONTROL', 'DEMOG']);
  grid.columns.byName('SEX')!.isTextColorCoded = true;
}
