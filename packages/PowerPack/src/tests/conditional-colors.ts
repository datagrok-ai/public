import * as DG from 'datagrok-api/dg';
import {after, before, category, expect, test, waitUntil} from '@datagrok-libraries/test/src/test';
import type {CompletionResult} from '@codemirror/autocomplete';
import type {ConditionalColorsWidget} from '../widgets/conditional-colors';
import type {FormulaInputWidget} from '../widgets/formula-input-widget';

category('Conditional colors', () => {
  let df: DG.DataFrame;
  let widget: ConditionalColorsWidget;
  const RULES = JSON.stringify([['${age} > 60', '#ff0000'], ['40', '#0000ff']]);

  before(async () => {
    df = DG.DataFrame.fromCsv('age,race,IC50 [nM]\n20,Asian,1.5\n65,Black,2.5\n40,in progress,3.5');
    const {ConditionalColorsWidget} = await import('../widgets/conditional-colors');
    widget = new ConditionalColorsWidget(df.col('race')!);
    document.body.append(widget.root);
  });

  after(async () => {
    widget.root.remove();
    widget.detach();
  });

  async function complete(text: string, column = 'race', explicit = false): Promise<CompletionResult | null> {
    const {CompletionContext} = await import('@codemirror/autocomplete');
    const {EditorState} = await import('@codemirror/state');
    const {ruleCompletion} = await import('../widgets/formula-completion');
    const context = new CompletionContext(EditorState.create({doc: text}), text.length, explicit);
    return await ruleCompletion(df.col(column)!)(context);
  }

  async function labels(text: string, column?: string, explicit?: boolean): Promise<string[]> {
    return (await complete(text, column, explicit))?.options.map((o) => o.label) ?? [];
  }

  /** The text after picking `label` at the end of `text`. */
  async function pick(text: string, label: string): Promise<string> {
    const {EditorView} = await import('@codemirror/view');
    const result = (await complete(text))!;
    const option = result.options.find((o) => o.label === label)!;
    const view = new EditorView({doc: text});
    (option.apply as Function)(view, option, result.from, text.length);
    const picked = view.state.doc.toString();
    view.destroy();
    return picked;
  }

  test('is the conditionalColorEditor func', async () => {
    const funcs = DG.Func.find({package: 'PowerPack', tags: ['conditionalColorEditor']});
    expect(funcs.length, 1);
  });

  test('rules keep their order, and only an edit is reported', async () => {
    const changes: string[] = [];
    widget.onChanged = (rules) => changes.push(rules);
    widget.setRules(RULES);
    expect(widget.getRules(), RULES);
    expect(changes.length, 0);
    await Promise.resolve();
    expect(widget.root.querySelectorAll('[aria-label="Pattern 2"], [aria-label="Color 2"]').length, 2);
    const {EditorView} = await import('@codemirror/view');
    const view = EditorView.findFromDOM(widget.root.querySelector<HTMLElement>('.cm-editor')!)!;
    view.dispatch({changes: {from: view.state.doc.length, insert: '5'}});
    expect(changes.join('; '), JSON.stringify([['${age} > 605', '#ff0000'], ['40', '#0000ff']]));
  });

  test('a wrong rule shows what is wrong', async () => {
    widget.validate = async (pattern) => pattern === 'bad' ? 'Invalid pattern' : null;
    widget.setRules(JSON.stringify([['bad', '#ff0000'], ['40', '#0000ff']]));
    await waitUntil(() => widget.root.textContent!.includes('Invalid pattern'), 'the error is not shown', 3000);
  });

  test('a pasted rule stays on one line', async () => {
    widget.setRules(RULES);
    const {EditorView} = await import('@codemirror/view');
    const view = EditorView.findFromDOM(widget.root.querySelector<HTMLElement>('.cm-editor')!)!;
    view.dispatch({changes: {from: 0, to: view.state.doc.length, insert: '${age}\n  > 5'}});
    expect(view.state.doc.toString(), '${age} > 5');
    view.dispatch({changes: {from: 0, to: view.state.doc.length}});
    const clipboardData = new DataTransfer();
    clipboardData.setData('text/plain', '${age}\n  > 7');
    view.contentDOM.dispatchEvent(new ClipboardEvent('paste', {clipboardData, bubbles: true, cancelable: true}));
    expect(view.state.doc.toString(), '${age} > 7');
    expect(view.state.selection.main.head, view.state.doc.length);
    view.dispatch({changes: {from: 0, to: view.state.doc.length}});
    const cell = new DataTransfer();
    cell.setData('text/plain', 'Asian\r\n');
    view.contentDOM.dispatchEvent(new ClipboardEvent('paste', {clipboardData: cell, bubbles: true, cancelable: true}));
    expect(view.state.doc.toString(), 'Asian');
  });

  test('Enter leaves a rule as it is', async () => {
    widget.setRules(RULES);
    const {EditorView} = await import('@codemirror/view');
    const view = EditorView.findFromDOM(widget.root.querySelector<HTMLElement>('.cm-editor')!)!;
    view.dispatch({selection: {anchor: view.state.doc.length}});
    for (const keys of [{}, {shiftKey: true}, {ctrlKey: true}]) {
      view.contentDOM.dispatchEvent(new KeyboardEvent('keydown',
        {key: 'Enter', code: 'Enter', keyCode: 13, bubbles: true, cancelable: true, ...keys}));
    }
    expect(widget.getRules(), RULES);
  });

  test('completes columns after $', async () => {
    expect((await labels('${age} > 5 && $')).join(), 'age,race,IC50 [nM]');
    expect((await labels('${')).join(), 'age,race,IC50 [nM]');
    expect(await pick('${ag', 'age'), '${age}');
    expect(await pick('${age} > Avg($', 'age'), '${age} > Avg($[age]');
    expect(await pick('Avg($[', 'IC50 [nM]'), 'Avg($[IC50 [nM\\]]');
  });

  test('completes functions in a formula only', async () => {
    expect((await labels('${age} > 5 && Star')).includes('StartsWith'), true);
    expect((await labels('star')).length, 0);
    expect((await labels('${race} == "Star')).length, 0);
    expect(await pick('${age} > 5 && Star', 'StartsWith'), '${age} > 5 && StartsWith()');
  });

  test('what can end a formula is not completed, so Enter keeps it', async () => {
    for (const end of ['true', 'false', 'null', '60', '1e2', 'PI', 'E', 'row', 'case when true then 1 end'])
      expect((await complete('${age} == ' + end)) === null, true, end);
    const typing = (await complete('${age} == tru'))!;
    for (const [text, isValid] of [['trut', true], ['true', false], ['Ex', true], ['row', false]] as const)
      expect((typing.validFor as Function)(text), isValid, text);
    expect((await labels('${age} > Ex')).includes('Exp'), true);
  });

  test('completes the bounds of a band', async () => {
    const {CompletionContext} = await import('@codemirror/autocomplete');
    const {EditorState} = await import('@codemirror/state');
    const {formulaCompletion} = await import('../widgets/formula-completion');
    const text = '${age} in(q';
    const result = await formulaCompletion(() => df, ['min', 'q1'])(
      new CompletionContext(EditorState.create({doc: text}), text.length, false));
    expect(result!.options.map((o) => o.label).join(), 'min,q1');
    expect(result!.from, text.length - 1);
  });

  test('a formula field reports a formula on Enter and on leaving it, and Escape restores it', async () => {
    const call = await DG.Func.find({package: 'PowerPack', name: 'formulaInput'})[0].prepare({table: df}).call();
    const field = call.getOutputParamValue() as FormulaInputWidget;
    document.body.append(field.root);
    try {
      const formulas: string[] = [];
      field.onChanged = (formula) => formulas.push(formula);
      field.validate = async (formula) => formula.includes('nope') ? 'No such column' : null;
      field.setValue('${age} > 1');
      const {EditorView} = await import('@codemirror/view');
      const view = EditorView.findFromDOM(field.root.querySelector<HTMLElement>('.cm-editor')!)!;
      const insert = (text: string) => view.dispatch({changes: {from: view.state.doc.length, insert: text}});
      const press = (key: string) => view.contentDOM.dispatchEvent(
        new KeyboardEvent('keydown', {key, code: key, bubbles: true, cancelable: true}));
      insert('0');
      expect(formulas.length, 0);
      press('Enter');
      insert('0');
      view.contentDOM.dispatchEvent(new FocusEvent('focusout', {bubbles: true}));
      expect(formulas.join('; '), '${age} > 10; ${age} > 100');
      insert('0');
      press('Escape');
      expect(view.state.doc.toString(), '${age} > 100');
      expect(formulas.length, 2);
      field.setValue('${nope} > 1');
      await waitUntil(() => field.root.textContent!.includes('No such column'), 'the error is not shown', 3000);
    } finally {
      field.root.remove();
      field.detach();
    }
  });

  test('a formula of several lines is shown as one, and is not an edit', async () => {
    const {EditorView} = await import('@codemirror/view');
    const viewIn = (root: HTMLElement) => EditorView.findFromDOM(root.querySelector<HTMLElement>('.cm-editor')!)!;
    const changes: string[] = [];
    widget.onChanged = (rules) => changes.push(rules);
    widget.setRules(JSON.stringify([['${age} > 1\n  && ${age} < 9', '#ff0000']]));
    const rule = viewIn(widget.root);
    expect(rule.state.doc.lines, 1);
    rule.dispatch({selection: {anchor: 1}});
    expect(changes.length, 0);

    const {FormulaInputWidget} = await import('../widgets/formula-input-widget');
    const field = new FormulaInputWidget(df);
    try {
      field.setValue('${age} > 1\n&& true');
      const view = viewIn(field.root);
      view.dispatch({changes: {from: view.state.doc.length, insert: ' '}});
      field.setValue('${age} > 1\n&& true');
      expect(view.state.doc.toString(), '${age} > 1 && true ');
    } finally {
      field.detach();
    }
  });

  test('completes the values of a text column', async () => {
    expect((await labels('IN')).join(), 'in progress');
    expect((await labels('', 'race', true)).length, 3);
    expect((await labels('2', 'age')).length, 0);
    const {ruleCompletion} = await import('../widgets/formula-completion');
    const {CompletionContext} = await import('@codemirror/autocomplete');
    const {EditorState} = await import('@codemirror/state');
    const risk = DG.DataFrame.fromCsv('risk\nHigh risk\nHigh').col('risk')!;
    risk.setCategoryOrder(['High risk', 'High']);
    const result = await ruleCompletion(risk)(new CompletionContext(EditorState.create({doc: 'High'}), 4, false));
    expect(result!.options.map((o) => o.label).join(), 'High,High risk');
  });
});
