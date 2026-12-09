import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {PROPS, columnsOf} from './model';
import {columnLine, serializeLines} from './settings/column-lines';
import {SCAFFOLD_COLUMN_TAGS} from './cards/structure';

/** The day files/demo/compounds.csv was generated: its dates move forward by the days since, so its newest IC50
 * results stay a few days old and keep their freshness dots. */
const GENERATED = Date.UTC(2026, 11, 7);
const DAY = 24 * 60 * 60 * 1000;

/** The demo's own column tags: one groups the columns in the pickers, the other links a result to its date. */
export const DEMO_GROUP_TAG = 'group';
export const DEMO_FRESHNESS_TAG = 'measurement';

const FORMATS: Record<string, string> = {
  'IC50 [nM]': '#0.##', 'pIC50': '0.00', 'Cell IC50 [nM]': '#0', 'Cell IC50 Std Dev': '#0',
  'Solubility [µM]': '#0.#', 'LogD': '0.00', 'Clint [µL/min/mg]': '0.0', 'hERG IC50 [µM]': '#0.#', 'Selectivity': '#0',
};

const GROUPS: Record<string, string[]> = {
  'Compound': ['Id', 'Structure', 'Primary Scaffold', 'Series', 'Project', 'Chemist', 'Registered'],
  'Potency': ['IC50 [nM]', 'pIC50', 'IC50 Date', 'IC50 Curve ID', 'Cell IC50 [nM]', 'Cell IC50 Std Dev'],
  'ADMET': ['Solubility [µM]', 'LogD', 'Clint [µL/min/mg]', 'hERG IC50 [µM]', 'Permeability', 'Selectivity'],
  'In vivo': ['Species', 'Route'],
};

/** Opens 360 invented compounds (structures from Datagrok's public SPGI demo set, newest first) with formats, colours
 * and tags, twelve compounds selected, and a Datagrid viewer showing them. */
export async function openDemo(pkg: DG.Package): Promise<DG.TableView> {
  const df = demoTable(await pkg.files.readAsText('demo/compounds.csv'), Date.now());
  const view = grok.shell.addTableView(df);
  view.addViewer('Datagrid', DEMO_SETTINGS);
  return view;
}

export const DEMO_SETTINGS = {
  [PROPS.structureColumnName]: 'Structure',
  [PROPS.headerColumnName]: 'Id',
  [PROPS.columns]: serializeLines([
    columnLine(['IC50 [nM]']),
    columnLine(['pIC50']),
    columnLine(['Cell IC50 [nM]', 'Cell IC50 Std Dev'], 'Cell IC50 ± SD'),
    columnLine(['Solubility [µM]']),
    columnLine(['LogD']),
    columnLine(['Clint [µL/min/mg]']),
    columnLine(['hERG IC50 [µM]']),
    columnLine(['Permeability']),
    columnLine(['Species', 'Route']),
    columnLine(['IC50 Curve ID'], 'IC50 curve', false),
    columnLine(['Series']),
  ]),
  [PROPS.columnGroupTag]: DEMO_GROUP_TAG,
  [PROPS.freshnessTag]: DEMO_FRESHNESS_TAG,
};

/** The demo table as of `now`: its dates moved to stay as recent as when it was generated. */
export function demoTable(csv: string, now: number): DG.DataFrame {
  const df = DG.DataFrame.fromCsv(csv);
  df.name = 'Compounds';
  moveDates(df, Math.floor((now - GENERATED) / DAY) * DAY);
  for (const [name, format] of Object.entries(FORMATS))
    df.col(name)!.meta.format = format;
  for (const [group, names] of Object.entries(GROUPS))
    names.forEach((name) => df.col(name)!.setTag(DEMO_GROUP_TAG, group));

  df.col('IC50 [nM]')!.setTag(DEMO_FRESHNESS_TAG, 'IC50');
  df.col('IC50 Date')!.setTag(DEMO_FRESHNESS_TAG, 'IC50');
  // the structures' scaffold column, as Chem's Rendering › Scaffold column sets it: the grid and the cards align on it
  df.col('Structure')!.setTag(SCAFFOLD_COLUMN_TAGS[0], 'Primary Scaffold');
  // curve ids are text, with no image server to show them: a curve renderer of another package may read numbers
  df.changeColumnType('IC50 Curve ID', DG.COLUMN_TYPE.STRING);

  df.col('pIC50')!.meta.colors.setLinear();
  df.col('Permeability')!.meta.colors.setCategorical({Low: '#d62728', Medium: '#ff7f0e', High: '#2ca02c'});
  df.col('LogD')!.meta.colors.setConditional({'<1': '#1f77b4', '1-3': '#2ca02c', '>3': '#d62728'});

  // the four newest IC50 results (their cards show the freshness dot), then four compounds of two other series
  const dates = df.col('IC50 Date')!;
  const newest = Array.from({length: df.rowCount}, (_, i) => i).filter((i) => !dates.isNone(i))
    .sort((a, b) => dates.get(b).valueOf() - dates.get(a).valueOf()).slice(0, 4);
  for (const i of newest)
    df.selection.set(i, true, false);
  const series = df.col('Series')!;
  for (const name of ['Triazoles', 'Hydroxypiperidines']) {
    let picked = 0;
    for (let i = 0; i < df.rowCount && picked < 4; i++) {
      if (series.get(i) === name && !df.selection.get(i)) {
        df.selection.set(i, true, false);
        picked++;
      }
    }
  }
  return df;
}

/** Moves every date by `ms` exactly: adding days instead keeps the local clock time across a daylight saving change,
 * and a result moved an hour into the future loses its freshness dot. */
function moveDates(df: DG.DataFrame, ms: number): void {
  for (const col of columnsOf(df).filter((c) => c.type === DG.COLUMN_TYPE.DATE_TIME)) {
    for (let i = 0; i < col.length; i++) {
      const date = col.get(i);
      if (date != null)
        col.set(i, date.add(ms, 'millisecond'), false);
    }
  }
}
