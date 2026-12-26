import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import dayjs from 'dayjs';
import {after, waitUntil, before, category, expect, expectArray, expectFloat,
  expectObject, isDialogPresent, test} from '@datagrok-libraries/test/src/test';
import {AddNewColumnDialog} from '../dialogs/add-new-column';
import {DEFAULT_OPTIONS, FormulaLinesDialog} from '../dialogs/formula-lines';
import {createItem} from '../dialogs/formula-lines/item-factory';
import {ITEM_CAPTION} from '../dialogs/formula-lines/types';
import {FormulaLineForm} from '../dialogs/formula-lines/formula-line-form';
import {syncConstantLine} from '../dialogs/formula-lines/axis-sync';
import {regionBoundary, validateBandFormula, validateLineFormula} from '../dialogs/formula-lines/formulas';
import {FUNC_TESTS} from './utils';
import {viewersDialog} from '../viewers-gallery';


category('Dialogs', () => {
  let df: DG.DataFrame;

  before(async () => {
    df = grok.data.demo.demog(2);
    grok.shell.addTableView(df);
  });
  
  test('FormulaLines', async () => {
    const dlg = new FormulaLinesDialog(df);
    await waitUntil(() => isDialogPresent(dlg.dialog.title), 'timed out waiting for isDialogPresent(dlg.dialog.title)');
  });

  // A formula with no `${column} =`, such as `${height}-2.9`, has no column: it is edited as text
  // and is not moved to an axis column, which would rewrite it into `${weight} = 0`.
  test('FormulaLines: a formula with no column on the left opens as a formula', async () => {
    const ctx = {dataFrame: df, namesDataFrame: df, defaultItemZIndex: 100, onItemChanged: () => true,
      onFormulaValidation: () => {}, recheck: false, applyChange: (change: () => void) => change()};
    const form = new FormulaLineForm({type: 'line', formula: '${height}-2.9'}, ctx);
    expect(form.columnInput == null, true, 'a Column input for "${height}-2.9"');
    expect(form.root.querySelector('.power-pack-formula-input .cm-content')?.textContent, '${height}-2.9');
    expect(new FormulaLineForm({type: 'line', formula: '${height} = 150'}, ctx).columnInput?.value?.name, 'height');
  });

  test('FormulaLines: a formula with no column on the left keeps it when an axis changes', async () => {
    const axes = {x: df.col('weight'), y: df.col('height')};
    const line: DG.FormulaLine = {type: 'line', formula: '${height}-2.9'};
    expect(syncConstantLine(line, 'xColumnName', axes) == null, true, '"${height}-2.9" moved to an axis column');
    expect(line.formula, '${height}-2.9');
    // A constant line with no orientation stays on the axis that shows its column, and follows the changed axis
    // only when neither axis shows it
    const constant: DG.FormulaLine = {type: 'line', formula: '${height} = 150'};
    expect(syncConstantLine(constant, 'xColumnName', axes) == null, true, '"${height} = 150" moved off the Y axis');
    const upperCase: DG.FormulaLine = {type: 'line', formula: '${HEIGHT} = 150'};
    expect(syncConstantLine(upperCase, 'yColumnName', axes) == null, true, '"${HEIGHT} = 150" moved to "height"');
    expect(upperCase.formula, '${HEIGHT} = 150');
    expect(syncConstantLine(constant, 'xColumnName', {x: df.col('weight'), y: df.col('age')}), 'weight');
    expect(constant.formula, '${weight} = 150');
  });

  // The viewers draw these bands (help, ApiSamples), so the dialog must not hold them invalid
  test('FormulaLines: the bands the viewers draw are valid', async () => {
    for (const band of ['${weight} in(80, 100)', '${weight} < 80', '${height} > max', '${weight}>=q3', 'Y <= 5'])
      expect(validateBandFormula(band), '', band);
    for (const band of ['${weight} ~ 80', '${weight} < ${height}', '${weight} in(1)', '${weight} = 5', 'Y<=5'])
      expect(validateBandFormula(band) !== '', true, band);
  });

  // The viewers draw a region between `${height} > 185` and `${height} <= 195` as between the same lines with `=`
  test('FormulaLines: a comparison bounds a region as an equation does', async () => {
    for (const formula of ['${height} > 185', '${height}<=195', 'Y >= ${weight} + 1', '${height} < avg($[height])'])
      expect(validateLineFormula(regionBoundary(formula)), '', formula);
    for (const formula of ['${height} >> 185', '${height} <> 185', '185 < ${height}', '${height} > ${height} + 1'])
      expect(validateLineFormula(regionBoundary(formula)) !== '', true, formula);
    expect(regionBoundary('${height} = if(${weight} > 100, 160, 150)'), '${height} = if(${weight} > 100, 160, 150)');
  });

  // An item the dialog holds invalid is checked again when its form opens: a fix made in the grid counts
  test('FormulaLines: a held-invalid line that is fixed is reported valid when its form opens', async () => {
    const reports: boolean[] = [];
    const ctx = {dataFrame: df, namesDataFrame: df, defaultItemZIndex: 100, onItemChanged: () => true,
      onFormulaValidation: (v: boolean) => reports.push(v), recheck: true,
      applyChange: (change: () => void) => change()};
    new FormulaLineForm({type: 'line', formula: '${height} = ${weight} + 1'}, ctx);
    new FormulaLineForm({type: 'line', formula: '${height} = ${height} + 1'}, ctx);
    new FormulaLineForm({type: 'line', formula: '${height} = 150'}, ctx);
    new FormulaLineForm({type: 'line', formula: '${height} = ${weight} +'}, {...ctx, recheck: false});
    // A table line is checked against the table, not the aggregated table of a line chart preview
    const aggregated = DG.DataFrame.fromColumns([DG.Column.fromFloat32Array('avg(height)', new Float32Array([1]))]);
    new FormulaLineForm({type: 'line', formula: '${height} = 150'}, {...ctx, dataFrame: aggregated});
    expectArray(reports, [true, false, true, true]);
  });

  // The defaults fit a column of small values, and the list shows the default title as the form does
  test('FormulaLines: defaults on small values', async () => {
    const small = DG.DataFrame.fromColumns([DG.Column.fromList('double', 'Kd',
      Array.from({length: 30}, (_, i) => 0.001 + i * 0.0001))]);
    const cols = {x: small.col('Kd')!, y: null};
    const line = createItem(ITEM_CAPTION.VERT_LINE, cols, {defaultItemZIndex: 100}, null) as DG.FormulaLine;
    const band = createItem(ITEM_CAPTION.VERT_BAND, cols, {defaultItemZIndex: 100}, null) as DG.FormulaLine;
    expect(line.formula, '${Kd} = 0.0025');
    expect(band.formula, '${Kd} in(0.0017, 0.0032)');

    const dlg = new FormulaLinesDialog(small, DEFAULT_OPTIONS, {isDataFrame: true, newItem: line});
    try {
      const list = (dlg as any).currentTable.grid.dataFrame as DG.DataFrame;
      expect(list.get('title', list.currentRowIdx), 'Kd = 0.0025');
    } finally {
      dlg.dialog.close();
    }
  });

  test('Viewer gallery with a package-less viewer', async () => {
    grok.functions.register({signature: 'viewer PowerPackTestNoPackageViewer()',
      run: () => DG.Viewer.grid(df), options: {role: DG.FUNC_TYPES.VIEWER}});
    viewersDialog(grok.shell.tv, df);
    await waitUntil(() => isDialogPresent('Add Viewer'), 'timed out waiting for isDialogPresent(\'Add Viewer\')');
    DG.Dialog.getOpenDialogs().find((d) => d.title === 'Add Viewer')?.close();
  });
}, {clear: false});

export function expectTyped(actual: any, expected: any) {
  if (expected == null)
    expect(actual == expected, true);
  if (Array.isArray(expected))
    expectArray(actual, expected);
  else if (typeof expected === 'object' && expected instanceof dayjs)
    expect((<dayjs.Dayjs>expected).isSame(actual), true);
  else if (typeof expected === 'object')
    expectObject(actual, expected);
  else if (typeof expected === 'number' && Number.isFinite(expected) && !Number.isInteger(expected))
    expectFloat(actual, expected);
  else
    expect(actual == expected, true);
}
