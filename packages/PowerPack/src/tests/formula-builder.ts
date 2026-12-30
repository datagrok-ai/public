import * as DG from 'datagrok-api/dg';
import {category, expect, test} from '@datagrok-libraries/test/src/test';
import {Filters} from '@datagrok-libraries/u2';
import type {FilterGroup, FilterNode} from '@datagrok-libraries/u2';
import {toBitSet} from '@datagrok-libraries/u2/dg';
import {formulaSchema, fromFormula, toFormula} from '../widgets/formula-builder';

category('Formula builder', () => {
  const df = DG.DataFrame.fromCsv('age,sex,weight,control,started,age.max\n20,F,1.5,true,2020-01-15,1\n' +
    '65,M,,false,2021-06-30T10:20:30,2\n,,3.5,true,,3\n40,f,2.5,false,2019-12-31,4');
  df.columns.addNewString('path').init((i) => i === 0 ? 'C:\\x "new"' : '');
  const schema = formulaSchema(df);
  const {cond, group} = Filters;
  const all = (...nodes: FilterNode[]) => group('and', nodes);
  const CASES: [FilterGroup, string][] = [
    [all(cond('age', '>', 30), cond('sex', '=', 'F')), '${age} > 30 && ${sex} == "F"'],
    [all(cond('age', '!=', 20)), 'IsNotEmpty(${age}) && ${age} != 20'],
    [all(cond('age', 'between', [20, 40]), cond('weight', '<=', 2.5)),
      '(${age} >= 20 && ${age} <= 40) && ${weight} <= 2.5'],
    [all(cond('sex', 'in', ['F', 'M']), cond('age', 'not in', [20])),
      '${sex} in ["F", "M"] && (IsNotEmpty(${age}) && !(${age} in [20]))'],
    [group('or', [cond('sex', 'like', 'f'), cond('sex', 'starts', 'm'), cond('sex', 'ends', 'f')]),
      'Contains(ToLowerCase(${sex}), "f") || StartsWith(ToLowerCase(${sex}), "m") || ' +
      'EndsWith(ToLowerCase(${sex}), "f")'],
    [group('or', [cond('weight', 'is null'), cond('sex', 'is not null'), cond('control', '=', true)]),
      'IsEmpty(${weight}) || IsNotEmpty(${sex}) || ${control} == true'],
    [group('and', [cond('age', '>=', 30), group('or', [cond('sex', '!=', 'M'), cond('weight', '<', 2)])], {not: true}),
      '!(${age} >= 30 && ((IsNotEmpty(${sex}) && ${sex} != "M") || ${weight} < 2))'],
    [all(cond('path', '=', 'C:\\x "new"')), '${path} == "C:\\\\x \\"new\\""'],
  ];
  /** Presses a button of the builder's dialog, if the dialog is open. */
  const press = (text: string) => [...document.querySelectorAll<HTMLElement>('[data-u2-name="formula-builder"] button')]
    .find((button) => button.textContent === text)?.click();

  async function rows(formula: string): Promise<string> {
    const column = await df.columns.addNewCalculated(df.columns.getUnusedName('~rows'), formula);
    return column.toList().join();
  }

  test('a tree is written as a formula and read back', async () => {
    for (const [tree, formula] of CASES) {
      expect(toFormula(tree, schema), formula);
      expect(Filters.equals(fromFormula(formula, df)!, tree), true, formula);
    }
    expect(Filters.equals(fromFormula('(${age}>30) and ${sex}==\'F\'', df)!, CASES[0][0]), true);
    expect(toFormula(all(cond('sex', 'like', 'F')), schema), 'Contains(ToLowerCase(${sex}), "f")');
  });

  test('the formula holds for the rows the Filter builder keeps', async () => {
    for (const [tree, formula] of CASES) {
      const kept = await toBitSet(df, tree);
      expect(await rows(formula), Array.from({length: df.rowCount}, (_, i) => kept.get(i)).join(), formula);
    }
  });

  test('dates are ordered by their difference', async () => {
    const tree = all(cond('started', '>', new Date(2020, 0, 1)),
      cond('started', 'between', [new Date(2020, 0, 15), new Date(2021, 5, 30, 10, 20, 30)]));
    const formula = 'DateDiff(${started}, Date(2020, 1, 1)) > 0 && (DateDiff(${started}, Date(2020, 1, 15)) >= 0 && ' +
      'DateDiff(${started}, DateTime(2021, 6, 30, 10, 20, 30, 0)) <= 0)';
    expect(toFormula(tree, schema), formula);
    expect(Filters.equals(fromFormula(formula, df)!, tree), true);
    expect(await rows(formula), 'true,true,false,false');
    expect(await rows(toFormula(all(cond('started', '!=', new Date(2020, 0, 15))), schema)), 'false,true,false,true');
  });

  test('a formula the builder does not write is not read', async () => {
    for (const formula of ['${age} != 20', 'Contains(${sex}, "F")', 'Abs(${age}) > 3', '${age} > ${weight}',
      '${height} > 1', '${age} == "old"', '${sex} == 5', '${started} == "2020-01-15"', 'IsEmpty(${control})',
      '${age.max} > 1', 'DateDiff(${started}, Date(2020, 1, 1)) == 0', '${age} >', 'F', ''])
      expect(fromFormula(formula, df), null, formula);
  });

  test('the button of a rule opens the builder, and OK writes the formula', async () => {
    const {ConditionalColorsWidget} = await import('../widgets/conditional-colors');
    const widget = new ConditionalColorsWidget(df.col('age')!);
    document.body.append(widget.root);
    try {
      widget.setRules(JSON.stringify([['${age}>30', '#ff0000'], ['Abs(${age}) > 3', '#0000ff']]));
      const buttons = widget.root.querySelectorAll<HTMLElement>('[aria-label="Build from conditions"]');
      expect(buttons[1].getAttribute('aria-disabled'), 'true');
      buttons[0].click();
      const dialog = document.querySelector<HTMLElement>('[data-u2-name="formula-builder"]')!;
      expect(dialog.textContent!.includes('${age} > 30'), true);
      press('OK');
      expect(widget.getRules(), JSON.stringify([['${age} > 30', '#ff0000'], ['Abs(${age}) > 3', '#0000ff']]));
    } finally {
      press('CANCEL');
      widget.root.remove();
      widget.detach();
    }
  });

  test('the button of the Filter field enters the formula on OK', async () => {
    const {FormulaInputWidget} = await import('../widgets/formula-input-widget');
    const widget = new FormulaInputWidget(df);
    document.body.append(widget.root);
    try {
      const entered: string[] = [];
      widget.onChanged = (formula) => entered.push(formula);
      widget.setValue('${age}>30');
      widget.root.querySelector<HTMLElement>('[aria-label="Build from conditions"]')!.click();
      press('OK');
      expect(entered.join(), '${age} > 30');
    } finally {
      press('CANCEL');
      widget.root.remove();
      widget.detach();
    }
  });
});
