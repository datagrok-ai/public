import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {after, waitUntil, before, category, expect,
  isDialogPresent, test} from '@datagrok-libraries/test/src/test';
import dayjs from 'dayjs';
import {AddNewColumnDialog, prepareAddNewColumnFuncCall} from '../dialogs/add-new-column';
import {FUNC_HINTS, FUNC_TESTS, FUNC_VALIDATION} from './utils';
import { expectTyped } from './dialogs';


category('Add new column', () => {
  let df: DG.DataFrame;

  before(async () => {
    df = grok.data.demo.demog(10);
    df.name = 'demog';
    grok.shell.addTableView(df);
  });

  test('functions without errors', async () => {
    const funcs = Object.keys(FUNC_TESTS).map((name) => DG.Func.find({ name: name })[0]);

    for (const f of funcs) {
      const call = DG.Func.find({ name: 'AddNewColumn' })[0].prepare({'table': df});
      const dlg = new AddNewColumnDialog(call);
      await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
      await waitUntil(() => isDialogPresent(dlg.addColumnTitle),
        'timed out waiting for isDialogPresent(dlg.addColumnTitle)');
      for (const [expression, result] of Object.entries(FUNC_TESTS[f.name])) {
        const columnName = df.columns.getUnusedName(expression);
        dlg.inputName!.value = columnName;
        dlg.codeMirror!.dispatch({
          changes: {
            from: 0,
            to: dlg.codeMirror!.state.doc.length,
            insert: expression
          }
        });
        await waitUntil(() => dlg.codeMirror!.state.doc.toString() === expression,
          'timed out waiting for dlg.codeMirror!.state.doc.toString() === expression');
        expect(dlg.error, '', `Error '${dlg.error}' is shown for the correct input`);
        dlg.uiDialog!.getButton('OK').click();
        try {
          await waitUntil(() => df.columns.contains(columnName),
            'timed out waiting for df.columns.contains(columnName)');
          const column = df.col(columnName)!;
          expectTyped(column.get(0), result == null && column.type === DG.TYPE.STRING ? '' : result);
        } catch (e) {
          throw new Error(`Expression: ${expression}: ${(e as Error).message}`);
        }
      }
    }
  });

  test('validation', async () => {
    const call = DG.Func.find({ name: 'AddNewColumn' })[0].prepare({'table': df});
    const dlg = new AddNewColumnDialog(call);
    await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
    await waitUntil(() => isDialogPresent(dlg.addColumnTitle),
      'timed out waiting for isDialogPresent(dlg.addColumnTitle)');
    for (const f of Object.keys(FUNC_VALIDATION)) {
        dlg.codeMirror!.dispatch({
          changes: {
            from: 0,
            to: dlg.codeMirror!.state.doc.length,
            insert: f
          }
        });
        await waitUntil(() => dlg.codeMirror!.state.doc.toString() === f, 'expression has\'t been set');
        await waitUntil(() => dlg.error === FUNC_VALIDATION[f], 'incorrect validation error');
    }
  });

  test('a colon in quoted text is not a package name', async () => {
    const call = DG.Func.find({name: 'AddNewColumn'})[0].prepare({'table': df});
    const dlg = new AddNewColumnDialog(call);
    await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
    await waitUntil(() => isDialogPresent(dlg.addColumnTitle),
      'timed out waiting for isDialogPresent(dlg.addColumnTitle)');
    const f = 'Contains(${race}, \'[#6]1:[#6]:1\')';
    // the caret right after ":1", where a SMARTS edited in place leaves it
    dlg.codeMirror!.dispatch({changes: {from: 0, to: dlg.codeMirror!.state.doc.length, insert: f},
      selection: {anchor: f.length - 2}});
    await waitUntil(() => dlg.codeMirror!.state.doc.toString() === f, 'expression has\'t been set');
    expect(dlg.error, '', 'the error under the editor');
  });

  // The editor also serves hosts that store a FORMULA as a value (a pipeline
  // node's filter condition, a viewer's `filter` property) — `expressionEditorOnly`.
  // Deciding whether a formula is a condition means evaluating it, so the check
  // is asynchronous and the verdict has to reach a host in another package.
  test('expression mode validates and never touches the table', async () => {
    const call = DG.Func.find({name: 'AddNewColumn'})[0]
      .prepare({table: df, expression: '', name: 'Condition', type: DG.COLUMN_TYPE.BOOL});
    call.setAuxValue('expressionEditorOnly', true);
    call.setAuxValue('filterFormulaEditor', true);
    const widget = new DG.Widget(ui.div());
    const dlg = new AddNewColumnDialog(call, widget);
    await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
    const columnsBefore = df.columns.length;

    const type = (expression: string) => dlg.codeMirror!.dispatch({changes: {
      from: 0, to: dlg.codeMirror!.state.doc.length, insert: expression}});
    // Whatever this table actually calls its numbers — a hard-coded name that
    // is merely missing would fail the same assertions for the wrong reason.
    const numeric = df.columns.toList().find((c) => c.matches('numerical'))!.name;

    // Wait for the verdict's CONTENT, not merely for an attribute — checking
    // presence alone is satisfied by whatever the previous formula left behind.
    type(`\${${numeric}} + 1`);
    await waitUntil(() => (widget.root.getAttribute('data-expression-error') ?? '').includes('true/false'),
      'an arithmetic formula was accepted as a condition', 20000);
    expect(dlg.error.includes('true/false'), true, `unhelpful message: "${dlg.error}"`);

    type(`\${${numeric}} > 30`);
    await waitUntil(() => !widget.root.hasAttribute('data-expression-error'),
      'the error outlived the formula that caused it', 20000);

    // Accepting publishes the text back onto the call — a host is storing a
    // value, so appending a column to its table would be a side effect nobody
    // asked for.
    await dlg.addNewColumnAction();
    expect(call.getParamValue('expression'), `\${${numeric}} > 30`);
    expect(df.columns.length, columnsBefore, 'the table gained a column');
  });

  test('rows that fail', async () => {
    const t = DG.DataFrame.fromColumns([DG.Column.fromStrings('s', ['2023-01-05', 'n/a', '2023-03-07', 'pending'])]);
    const expression = 'DateParse(${s})';
    const dlg = new AddNewColumnDialog(DG.Func.find({name: 'AddNewColumn'})[0]
      .prepare({table: t, name: 'parsed', expression}));
    await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);

    Object.assign(dlg.errorBehavior, {useValue: true, value: dayjs('1900-01-01'), valueType: DG.COLUMN_TYPE.DATE_TIME, errorColumn: true, errorColName: 'parsed errors'});
    await dlg.updatePreview(expression, false);
    expect(dlg.previewFailure?.failed, 2, 'the preview does not report the failed rows');
    expect(dlg.gridPreview!.dataFrame.col('parsed errors') != null, true, 'the preview has no error column');
    await dlg.addNewColumnAction();
    dlg.close();
    expect(t.col('parsed')!.get(1).valueOf(), dayjs.utc('1900-01-01').valueOf());
    expect(t.col('parsed errors')!.get(1).includes('n/a'), true);

    const edit = new AddNewColumnDialog(prepareAddNewColumnFuncCall(t.col('parsed')!));
    await waitUntil(() => edit.codeMirror != null, 'cannot load CodeMirror', 5000);
    expect(edit.errorBehavior.errorColumn && edit.errorBehavior.useValue, true, 'the edit dialog lost the behavior');
    Object.assign(edit.errorBehavior, {useValue: false, errorColumn: false});
    await edit.addNewColumnAction();
    edit.close();
    expect(t.col('parsed')!.isNone(1), true);
    expect(t.col('parsed')!.getTag(DG.Tags.FormulaErrorBehavior) == null, true, 'the reset kept the behavior');
    expect(t.col('parsed errors'), null);
  });

  test('rows that fail: the value editor opened right after typing takes the type the formula returns', async () => {
    const t = DG.DataFrame.fromColumns([DG.Column.fromStrings('n', ['12', 'many', '30'])]);
    const dlg = new AddNewColumnDialog(DG.Func.find({name: 'AddNewColumn'})[0]
      .prepare({table: t, name: 'filled', expression: 'ParseInt(${n})'}));
    await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
    try {
      await dlg.showErrorBehaviorPopup();
      expect(dlg.errorBehavior.valueType, DG.COLUMN_TYPE.INT);
      Object.assign(dlg.errorBehavior, {useValue: true, value: 7});
      expect(dlg.getErrorBehaviorParam()?.valueOnError, 7);
    } finally {
      // the popup starts listening for the click that closes it only after it has opened
      await waitUntil(() => {
        document.body.dispatchEvent(new MouseEvent('mousedown', {bubbles: true}));
        return document.querySelector('.add-new-column-error-popup') == null;
      }, 'the popup did not close', 3000);
      dlg.close();
    }
  });

  test('a suggested error column name follows the result name, a typed one stays', async () => {
    const t = DG.DataFrame.fromColumns([DG.Column.fromStrings('s', ['2023-01-05', 'n/a'])]);
    const expression = 'DateParse(${s})';
    const dlg = new AddNewColumnDialog(DG.Func.find({name: 'AddNewColumn'})[0].prepare({table: t, expression}));
    await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
    const type = (input: HTMLInputElement, value: string) => {
      input.value = value;
      input.dispatchEvent(new Event('input', {bubbles: true}));
      input.dispatchEvent(new Event('change', {bubbles: true}));
    };
    try {
      await dlg.showErrorBehaviorPopup();
      const popup = document.querySelector('.add-new-column-error-popup')!;
      const popupInput = (label: string) => Array.from(popup.querySelectorAll('.ui-input-root'))
        .find((root) => root.querySelector('label')?.textContent?.includes(label))!.querySelector('input')!;
      popupInput('Error column').click();
      const name = dlg.inputName!.input as HTMLInputElement;
      const previewHas = (col: string) => dlg.gridPreview!.dataFrame.col(col) != null;
      type(name, 'c2');
      await waitUntil(() => previewHas('c2 errors'), 'the preview has no error column for c2', 5000);
      type(name, 'c3');
      await waitUntil(() => previewHas('c3 errors'), 'the preview error column does not follow the name');
      expect(dlg.getErrorBehaviorParam()?.errorColName, 'c3 errors');

      type(popupInput('Column name'), 'mine');
      await waitUntil(() => previewHas('mine'), 'the preview does not use the typed name', 5000);
      type(name, 'c4');
      expect(dlg.getErrorBehaviorParam()?.errorColName, 'mine');
    } finally {
      document.body.dispatchEvent(new MouseEvent('mousedown', {bubbles: true}));
      dlg.close();
    }
  });

  test('hints', async () => {
    const call = DG.Func.find({ name: 'AddNewColumn' })[0].prepare({'table': df});
    const dlg = new AddNewColumnDialog(call);
    await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
    await waitUntil(() => isDialogPresent(dlg.addColumnTitle),
      'timed out waiting for isDialogPresent(dlg.addColumnTitle)');
    for (const f of Object.keys(FUNC_HINTS)) {
      dlg.codeMirror!.dispatch({
        changes: {
          from: 0,
          to: dlg.codeMirror!.state.doc.length,
          insert: f
        }
      });
      await waitUntil(() => dlg.codeMirror!.state.doc.toString() === f, 'expression has\'t been set');
      dlg.codeMirror!.dispatch({selection: {anchor: 5, head: 5}})
      await waitUntil(() => dlg.hintDiv.children[0].innerHTML === FUNC_HINTS[f], 'incorrect hint');
    }
  });

  test('rename during preview refresh', async () => {
    const call = DG.Func.find({ name: 'AddNewColumn' })[0]
      .prepare({'table': df, 'name': 'My new column', 'expression': '${age}*2', 'type': 'auto'});
    const dlg = new AddNewColumnDialog(call);
    await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
    await waitUntil(() => isDialogPresent(dlg.addColumnTitle),
      'timed out waiting for isDialogPresent(dlg.addColumnTitle)');
    // pre-filled expression triggers the initial preview via a 1s debounce
    await waitUntil(() => dlg.gridPreview?.dataFrame.col('My new column') != null,
      'initial preview has not been computed', 10000);
    // start a preview refresh and rename while it is still computing
    const refresh = dlg.updatePreview('${age}*2', false);
    dlg.inputName!.value = 'first rename';
    await dlg.updatePreview('${age}*2', true);
    await refresh;
    expect(dlg.gridPreview!.dataFrame.col('first rename') != null, true,
      `preview grid shows '${dlg.gridPreview!.dataFrame.columns.names().join(', ')}' instead of renamed column`);
    // subsequent renames must keep working
    dlg.inputName!.value = 'second rename';
    await dlg.updatePreview('${age}*2', true);
    expect(dlg.gridPreview!.dataFrame.col('second rename') != null, true,
      'rename after a preview refresh has no effect');
    dlg.uiDialog!.close();
  });

  test('rename after a formula error renames the preview column', async () => {
    const dlg = new AddNewColumnDialog(DG.Func.find({name: 'AddNewColumn'})[0].prepare({table: df}));
    const setFormula = (text: string) =>
      dlg.codeMirror!.dispatch({changes: {from: 0, to: dlg.codeMirror!.state.doc.length, insert: text}});
    try {
      await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
      setFormula('${NoSuchColumn}');
      await waitUntil(() => dlg.error !== '', 'the missing column is not reported');
      dlg.inputName!.value = 'renamedA';
      await dlg.updatePreview('${NoSuchColumn}', true);
      setFormula('${age}+1');
      dlg.inputName!.value = 'renamed2';
      await dlg.updatePreview('${age}+1', true);
      const names = dlg.gridPreview!.dataFrame.columns.names();
      expect(names.includes('renamed2'), true, `preview columns: ${names.join(', ')}`);
    }
    finally {
      dlg.close();
    }
  });

  test('function at caret becomes current object', async () => {
    const call = DG.Func.find({name: 'AddNewColumn'})[0].prepare({'table': df});
    const dlg = new AddNewColumnDialog(call);
    await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
    await waitUntil(() => isDialogPresent(dlg.addColumnTitle),
      'timed out waiting for isDialogPresent(dlg.addColumnTitle)');
    await waitUntil(() => dlg.findFunc('Abs') != null, 'functions are not registered', 5000);
    dlg.codeMirror!.dispatch({changes: {from: 0, to: 0, insert: 'Abs(${age})'}});
    await waitUntil(() => dlg.codeMirror!.state.doc.toString() === 'Abs(${age})',
      'timed out waiting for dlg.codeMirror!.state.doc.toString() === \'Abs(${age})\'');
    dlg.codeMirror!.dispatch({selection: {anchor: 2}, userEvent: 'select.pointer'});
    await waitUntil(() => grok.shell.o instanceof DG.Func && (grok.shell.o as DG.Func).name === 'Abs',
      'Abs is not the current object', 3000);
    // inside the argument list the hint still describes the enclosing call
    dlg.codeMirror!.dispatch({selection: {anchor: 6}, userEvent: 'select'});
    await waitUntil(() => dlg.hintDiv.children[0]?.textContent === 'Abs(x:num): num',
      'no signature inside the call', 3000);
    expect(dlg.hintDiv.children[1]?.textContent ?? '', dlg.findFunc('Abs')!.description ?? '', 'wrong description in the hint');
    expect(dlg.functionInfo('Abs')[0]?.textContent, 'Abs(x:num): num', 'no completion info');
    const table = dlg.findFunc('Table');
    if (table)
      expect(dlg.functionInfo('Table')[1]?.textContent, table.description, 'no description in completion info');
    dlg.uiDialog!.close();
  });

  test('table and column argument selectors', async () => {
    const {CompletionContext} = await import('@codemirror/autocomplete');
    const {EditorState} = await import('@codemirror/state');
    const call = DG.Func.find({name: 'AddNewColumn'})[0].prepare({'table': df});
    const dlg = new AddNewColumnDialog(call);
    await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
    await waitUntil(() => isDialogPresent(dlg.addColumnTitle),
      'timed out waiting for isDialogPresent(dlg.addColumnTitle)');
    dlg.coreFunctionsParams['TestTableFunc'] = {isVectorFunc: false, params: [
      {propName: 'table', propertyType: DG.TYPE.DATA_FRAME},
      {propName: 'column', propertyType: DG.TYPE.COLUMN},
      {propName: 'output', propertyType: DG.TYPE.INT},
    ]};
    // String parameters annotated the way Column(columnName, [tableName]) is: the
    // semtype names the selector, `options.table` names the table parameter.
    dlg.coreFunctionsParams['TestNamesFunc'] = {isVectorFunc: false, params: [
      {propName: 'columnName', propertyType: DG.TYPE.STRING,
        semType: DG.SEMTYPE.COLUMN_NAME, tableParam: 'tableName', columnTypeFilter: DG.COLUMN_TYPE_FILTER.NUMERICAL},
      {propName: 'row', propertyType: DG.TYPE.INT},
      {propName: 'tableName', propertyType: DG.TYPE.STRING, semType: DG.SEMTYPE.TABLE_NAME},
      {propName: 'output', propertyType: DG.TYPE.INT},
    ]};
    const other = DG.DataFrame.fromCsv('x,y\n1,2');
    other.name = 'other';
    const otherView = grok.shell.addTableView(other);
    const complete = (text: string, pos?: number) =>
      dlg.argumentCompletions(new CompletionContext(EditorState.create({doc: text}), pos ?? text.length, true));
    const labels = (text: string, pos?: number) => complete(text, pos)?.options.map((o) => o.label) ?? [];
    const applied = (text: string, label: string) =>
      complete(text)?.options.find((o) => o.label === label)?.apply;
    try {
      const ctx = dlg.getCallContext('Foo("a(b", Bar(1, ', 18);
      expect(ctx?.funcName, 'Bar');
      expect(ctx?.argIndex, 1);
      expect(dlg.getCallContext('Foo("a(b", ', 11)?.argIndex, 1);

      expect(labels('TestTableFunc(').includes(df.name), true, 'table names are not offered');
      expect(labels('TestTableFunc(').includes('other'), true, 'the second table is not offered');
      expect(applied('TestTableFunc(', 'other'), '"other"');
      expect(applied('TestTableFunc("', 'other'), 'other"');
      expect(complete('TestTableFunc("oth')?.from, 15);

      expect(labels(`TestTableFunc("${df.name}", `).includes('age'), true, 'source columns are not offered');
      expect(applied(`TestTableFunc("${df.name}", `, 'age'), '${age}');
      expect(labels('TestTableFunc("other", ').join(','), 'x,y');
      expect(applied('TestTableFunc("other", ', 'x'), '"x"');

      const placeholder = complete('TestTableFunc(table, column)', 19)!;
      expect(placeholder.from, 14);
      expect(placeholder.filter, false);

      expect(complete('Abs('), null);
      expect(complete('TestTableFunc("other", ${'), null);

      // semtype-driven selectors on string parameters
      // earlier tests in this category add calculated columns to `df`, so derive the expectation
      const numerical = df.columns.toList().filter((c) => c.matches(DG.COLUMN_TYPE_FILTER.NUMERICAL)).map((c) => c.name);
      expect(labels('TestNamesFunc(').join(','), numerical.join(','), 'numerical filter is not applied');
      expect(applied('TestNamesFunc(', 'age'), '"age"');
      expect(labels('TestNamesFunc("age", 0, ').includes('other'), true, 'table names are not offered for TableName');
      expect(labels('TestNamesFunc("x", 0, "other")', 15).join(','), 'x,y', 'options.table is not honoured');
      expect(complete('TestNamesFunc("age", '), null);
    } finally {
      otherView.close();
      grok.shell.closeTable(other);
      dlg.uiDialog!.close();
    }
  });

  test('a column named with ], \\ or } is referenced as the formula parser reads it', async () => {
    const names = ['IC50 [nM]', 'a\\b]', 'x}y'];
    const t = DG.DataFrame.fromColumns(names.map((name, i) =>
      DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, name, [2 + i, 4 + i])));
    expect(AddNewColumnDialog.columnReference('IC50 [nM]', true), '$[IC50 [nM\\]]');
    expect(AddNewColumnDialog.columnReference('x}y', false), '${x]>y}');
    const dlg = new AddNewColumnDialog(DG.Func.find({name: 'AddNewColumn'})[0].prepare({table: t}));
    try {
      await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
      for (const [i, name] of names.entries()) {
        const formula = `Avg(${AddNewColumnDialog.columnReference(name, true)}) + ` +
          AddNewColumnDialog.columnReference(name, false);
        expect(dlg.getColumnNamesAndSelections(formula).columnNames.join(','), `${name},${name}`, formula);
        const col = await t.columns.addNewCalculated(`r${i}`, formula);
        expect(col.get(0), 5 + 2 * i, formula);
      }

      const call = 'Avg($[Conc [uM\\], 24h], ';
      expect(dlg.getCallContext(call, call.length)?.argIndex, 1, 'an escaped ] ends the reference');

      const {CompletionContext} = await import('@codemirror/autocomplete');
      const {EditorState} = await import('@codemirror/state');
      dlg.coreFunctionsParams['Avg'] = {isVectorFunc: false, params: [
        {propName: 'column', propertyType: DG.TYPE.COLUMN},
        {propName: 'output', propertyType: DG.TYPE.FLOAT},
      ]};
      const argument = dlg.argumentCompletions(new CompletionContext(EditorState.create({doc: 'Avg('}), 4, true));
      expect(argument?.options.find((o) => o.label === 'IC50 [nM]')?.apply, '$[IC50 [nM\\]]');
      const cm = dlg.codeMirror!;
      cm.dispatch({changes: {from: 0, to: cm.state.doc.length, insert: 'Avg($['}});
      const typed = await dlg.functionsCompletions(names, [], [], [], {}, {}, dlg.coreFunctionsParams)(
        new CompletionContext(cm.state, cm.state.doc.length, true, cm));
      expect(typed?.options.find((o) => o.label === 'IC50 [nM]')?.apply, 'IC50 [nM\\]]');
    }
    finally {
      dlg.close();
    }
  });

  test('the edit dialog previews the column under its own name', async () => {
    const t = DG.DataFrame.fromColumns([DG.Column.fromList(DG.COLUMN_TYPE.INT, 'n', [1, 2])]);
    await t.columns.addNewCalculated('c3', '${n} * 2');
    const dlg = new AddNewColumnDialog(prepareAddNewColumnFuncCall(t.col('c3')!));
    try {
      await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
      await dlg.updatePreview('${n} * 3', false);
      const names = dlg.gridPreview!.dataFrame.columns.names();
      expect(names.includes('c3') && !names.includes('c3 (2)'), true, `preview columns: ${names.join(', ')}`);
    }
    finally {
      dlg.close();
    }
  });

  test('the Formula panel of a calculated column removed from its table offers no Apply', async () => {
    const t = DG.DataFrame.fromColumns([DG.Column.fromList(DG.COLUMN_TYPE.INT, 'n', [1, 2])]);
    const col = await t.columns.addNewCalculated('c4', '${n} * 2');
    expect(await grok.functions.call('PowerPack:isFormulaColumn', {col}), true, 'in the table');
    t.columns.remove('c4');
    expect(await grok.functions.call('PowerPack:isFormulaColumn', {col}), false, 'removed from the table');
    // the panel builds its widget on the pane's first expand, after the condition was checked
    const widget: DG.Widget = await grok.functions.call('PowerPack:formulaWidget', {col});
    expect(widget.root.querySelector('[name="button-Apply"]'), null);
  });

  test('a formula over the whole table is previewed on the whole table', async () => {
    const t = DG.DataFrame.fromColumns([DG.Column.fromList(DG.COLUMN_TYPE.INT, 'n',
      Array.from({length: 30}, (_, i) => i))]);
    const dlg = new AddNewColumnDialog(DG.Func.find({name: 'AddNewColumn'})[0].prepare({table: t}));
    try {
      await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
      for (const [expression, value, type] of [['RowCount()', 30, DG.COLUMN_TYPE.INT],
        ['Avg($[n])', 14.5, DG.COLUMN_TYPE.FLOAT]] as [string, number, string][]) {
        await dlg.updatePreview(expression, false);
        const preview = dlg.gridPreview!.dataFrame;
        expect(preview.col(dlg.currentCalculatedColName)?.get(0), value, `the preview of ${expression}`);
        expect(dlg.resultColumnType, type, `the type of ${expression}`);
        expect(preview.rowCount, dlg.maxPreviewRowCount, `the preview rows of ${expression}`);
      }
    }
    finally {
      dlg.close();
    }
  });

  test('a preview column with a short name fits its formatted values', async () => {
    const t = DG.DataFrame.fromColumns([DG.Column.fromList(DG.COLUMN_TYPE.FLOAT, 'height', [160.48399, 163.646])]);
    const dlg = new AddNewColumnDialog(DG.Func.find({name: 'AddNewColumn'})[0].prepare({table: t, name: 'rt'}));
    try {
      await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
      await dlg.updatePreview('${height} / 3', false);
      const text = dlg.gridPreview!.dataFrame.col('rt')!.getString(0);
      const ctx = document.createElement('canvas').getContext('2d')!;
      ctx.font = dlg.gridPreview!.props.defaultCellFont;
      expect(text, '53.49466');
      expect(dlg.gridPreview!.col('rt')!.width >= ctx.measureText(text).width, true,
        `'${text}' is wider than the ${dlg.gridPreview!.col('rt')!.width}px column`);
    }
    finally {
      dlg.close();
    }
  });

  test('a numeric formula is added as a string or as plain text', async () => {
    const t = DG.DataFrame.fromColumns([DG.Column.fromList(DG.COLUMN_TYPE.INT, 'n', [1, 2])]);
    const expression = '${n} + 1';
    const add = async (name: string, type: string) => {
      const dlg = new AddNewColumnDialog(DG.Func.find({name: 'AddNewColumn'})[0].prepare({table: t, name, expression}));
      try {
        await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
        dlg.inputType!.value = type;
        await dlg.updatePreview(expression, false);
        expect(dlg.error, '', `type ${type} refuses a number`);
        const preview = dlg.gridPreview!.dataFrame.col(dlg.currentCalculatedColName)?.get(0);
        await dlg.addNewColumnAction();
        return preview;
      }
      finally {
        dlg.close();
      }
    };
    await add('r', DG.COLUMN_TYPE.STRING);
    expect(t.col('r')!.type, DG.COLUMN_TYPE.STRING);
    expect(t.col('r')!.get(0), '2');

    const preview = await add('p', 'plain text');
    expect(preview, t.col('p')!.get(0), 'the plain text preview is not the text the column gets');
    expect(preview, '1 + 1');
  });

  test('an empty formula adds an empty column of the picked type', async () => {
    const t = DG.DataFrame.fromColumns([DG.Column.fromList(DG.COLUMN_TYPE.INT, 'n', [1, 2])]);
    const cases: [string, string, string][] = [['auto (string)', 'e', DG.COLUMN_TYPE.STRING],
      [DG.COLUMN_TYPE.INT, 'e (2)', DG.COLUMN_TYPE.INT], [DG.COLUMN_TYPE.DATE_TIME, 'e (3)', DG.COLUMN_TYPE.DATE_TIME],
      ['plain text', 'e (4)', DG.COLUMN_TYPE.STRING]];
    for (const [picked, name, type] of cases) {
      const dlg = new AddNewColumnDialog(DG.Func.find({name: 'AddNewColumn'})[0].prepare({table: t}));
      try {
        await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
        dlg.inputName!.value = 'e';
        dlg.inputType!.value = picked;
        await dlg.updatePreview('', false);
        expect(dlg.error, '', `type ${picked} refuses an empty formula`);
        expect(dlg.gridPreview!.dataFrame.col('e')?.type, type, `the preview of ${picked}`);
        await dlg.addNewColumnAction();
      }
      finally {
        dlg.close();
      }
      const col = t.col(name);
      expect(col?.type, type, `the column added for ${picked}`);
      expect(col!.isEmpty, true, `${name} has values`);
      expect(col!.getTag(DG.Tags.Formula) == null, true, `${name} has a formula`);
    }
  });

  test('insert function on click', async () => {
    const clear = async () => {
      dlg.codeMirror!.dispatch({
        changes: {
          from: 0,
          to: dlg.codeMirror!.state.doc.length,
          insert: ''
        }
      });
      await waitUntil(() => dlg.codeMirror!.state.doc.toString() === '', 'code mirror has\'t been cleared');
    }
    const call = DG.Func.find({ name: 'AddNewColumn' })[0].prepare({'table': df});
    const dlg = new AddNewColumnDialog(call);
    await waitUntil(() => dlg.codeMirror != null, 'cannot load CodeMirror', 5000);
    await waitUntil(() => isDialogPresent(dlg.addColumnTitle),
      'timed out waiting for isDialogPresent(dlg.addColumnTitle)');
    const absFuncLink = dlg.widgetFunctions?.root.querySelector('[name="span-Abs"]') as HTMLElement;
    //check function is added on click
    absFuncLink.click();
    await waitUntil(() => dlg.codeMirror!.state.doc.toString() === 'Abs(x)', 'expression has\'t been set');
    await clear();
    //check function is added on click and selected column with matching type is added automatically
    dlg.columnsDf!.currentRowIdx = 3;
    await waitUntil(() => dlg.selectedColumn?.name === 'age', 'column has\'t been set');
    absFuncLink.click();
    await waitUntil(() => dlg.codeMirror!.state.doc.toString() === 'Abs(${age})', 'expression has\'t been set', 3000);
    await waitUntil(() => dlg.gridPreview!.dataFrame.col('Abs(${age})') ? dlg.gridPreview!.dataFrame.get('Abs(${age})', 0) === 61 : false,
      'incorrect preview data', 3000);
    await waitUntil(() => dlg.gridPreview!.dataFrame.get('Abs(${age})', 9) === 26, 'incorrect preview data', 1000);
  });
}, {clear: false});
