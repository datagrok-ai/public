import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
// import * as ui from 'datagrok-api/ui';
import { category, before, test, expect, waitUntil, after } from '@datagrok-libraries/test/src/test';

category('FSE', () => {
  const script: DG.Script = DG.Script.create(`#name: Template
#description: Calculates number of cells in the table
#language: python
#sample: cars.csv
#input: dataframe table [Data table]
#output: int count [Number of cells in table]

count = table.shape[0] * table.shape[1]`);

  before(async () => {
    grok.shell.windows.simpleMode = false;
  });

  test('exist', async () => { 
    let b: boolean;
    for (let i = 0; i < 5; i++) {
      b = true;
      try {
        const v = DG.ScriptView.create(script);
        grok.shell.addView(v);
        await waitUntil(() => grok.shell.v != null, '', 1000);
        await waitUntil(() => {
          return !!(grok.shell.v.getRibbonPanels().flat().find(
            (elem) => !!elem.querySelector('.fa-magic'),
          )?.lastChild as HTMLElement);
        }, 'Failed: FSE button does not exist', 1500);
        break;
      } catch (e) {
        b = false;
      }
    }
    if (!b) throw new Error('Failed: FSE button does not exist');
  }, {owner:'oserhiienko@datagrok.ai'});

  test('open', async () => {
    const v = DG.ScriptView.create(script);
    grok.shell.addView(v);
    await waitUntil(() => grok.shell.v != null, '', 2000);
    let fseButton: HTMLElement;
    await waitUntil(() => {
      fseButton = grok.shell.v.getRibbonPanels().flat().find(
        (elem) => !!elem.querySelector('.fa-magic'),
      )?.lastChild as HTMLElement;
      return !!fseButton;
    }, 'Failed: FSE button does not exist', 2000);
    fseButton.click();
    await waitUntil(() => !!grok.shell.v.root.querySelector('[name="PARAMETERS"]'),
      'FSE button did not open view', 2000);
    const currentView = grok.shell.v;
    const allTabsExist =
      !!currentView.root.querySelector('[name="PROPERTIES"]') &&
      !!currentView.root.querySelector('[name="PARAMETERS"]') &&
      !!currentView.root.querySelector('[name="CODE"]') &&
      !!currentView.root.querySelector('[name="UI"]');
    expect(allTabsExist, true);
  }, {owner:'oserhiienko@datagrok.ai'});

  const openFseParams = async (fseScript: DG.Script) => {
    grok.shell.addView(DG.ScriptView.create(fseScript));
    await waitUntil(() => grok.shell.v != null, '', 2000);
    let fseButton: HTMLElement;
    await waitUntil(() => {
      fseButton = grok.shell.v.getRibbonPanels().flat().find(
        (elem) => !!elem.querySelector('.fa-magic'),
      )?.lastChild as HTMLElement;
      return !!fseButton;
    }, 'Failed: FSE button does not exist', 2000);
    fseButton.click();
    await waitUntil(() => !!grok.shell.v.root.querySelector('[name="PARAMETERS"]'),
      'FSE button did not open view', 2000);
    const root = grok.shell.v.root;
    // The parameters grid sits in an inactive tab, so it is not in the DOM yet; take the newest one
    const findGrid = () => DG.Widget.getAll().filter((w) => w instanceof DG.Grid &&
      w.dataFrame.columns.contains('Name') && w.dataFrame.columns.contains('+')).pop() as DG.Grid | undefined;
    await waitUntil(() => findGrid()?.dataFrame.col('Name')?.get(0) === fseScript.inputs[0].name,
      'Parameters grid not found', 3000);
    const previewCode = () => Array.from(root.querySelectorAll('.CodeMirror'))
      .map((el) => (el as any).CodeMirror?.getValue() ?? '').join('\n');
    return {grid: findGrid()!, previewCode};
  };

  test('edit first parameter in grid', async () => {
    const {grid, previewCode} = await openFseParams(script);
    grid.cell('Description', 0).setValue('Input table', true);
    grid.cell('Name', 0).setValue('tbl', true);
    await waitUntil(() => previewCode().includes('#input: dataframe tbl [Input table]'),
      'Edits of the first parameter are not applied', 3000);
  }, {owner:'oserhiienko@datagrok.ai'});

  test('add parameter to captioned inputs keeps row order', async () => {
    const {grid} = await openFseParams(DG.Script.create(`#name: Captioned
#language: python
#input: dataframe table {caption: Table}
#input: int count
#output: int res

res = count`));
    const paramsPane = DG.Widget.getAll().filter((w) => w instanceof DG.TabControl)
      .flatMap((tc) => (tc as DG.TabControl).panes).find((p) => !!p.content?.contains(grid.root))!;
    paramsPane.parent.currentPane = paramsPane;
    let addButton: HTMLElement | null = null;
    await waitUntil(() => {
      addButton = grid.root.querySelector('.d4-g-cell button') as HTMLElement | null;
      return addButton != null;
    }, 'Add parameter button not found', 3000);
    addButton!.click();
    await waitUntil(() => grid.dataFrame.rowCount === 4, 'Parameter was not added', 3000);
    expect(grid.dataFrame.col('Name')!.toList().join(','), 'table,newParam,count,res');
  }, {owner:'oserhiienko@datagrok.ai'});

  test('close', async () => {
    const v = DG.ScriptView.create(script);
    grok.shell.addView(v);
    await waitUntil(() => grok.shell.v != null, '', 2000);
    let fseButton: HTMLElement;
    await waitUntil(() => {
      fseButton = grok.shell.v.getRibbonPanels().flat().find(
        (elem) => !!elem.querySelector('.fa-magic'),
      )?.lastChild as HTMLElement;
      return !!fseButton;
    }, 'Failed: FSE button does not exist', 2000);
    fseButton.click();
    await waitUntil(() => !!grok.shell.v.root.querySelector('[name="PARAMETERS"]'),
      'FSE button did not open view', 2000);
    const currentView = grok.shell.v;
    let editorButton: HTMLElement;
    await waitUntil(() => {
      editorButton = grok.shell.v.getRibbonPanels().flat().find(
        (elem) => !!elem.querySelector('.fa-code'),
      )?.lastChild as HTMLElement;
      return !!editorButton;
    }, 'Failed: FSE button does not exist', 2000);
    editorButton.click();
    await waitUntil(() => !!currentView.root.querySelector('.CodeMirror.cm-s-default'),
      'Code button did not open view', 2000);
  }, {owner:'oserhiienko@datagrok.ai'});
});
