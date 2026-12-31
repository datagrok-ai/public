import * as DG from 'datagrok-api/dg';
import {category, expect, test, waitUntil} from '@datagrok-libraries/test/src/test';

category('Query rules', () => {
  const CSV = 'age,sex,site,started\n20,F,New York,2020-01-15\n65,M,york,2021-02-01\n70,F,,\n,F,Boston,2022-03-01';
  const PATTERN = '.power-pack-query-rule';

  async function modules() {
    return {...await import('../widgets/query-rule'), ...await import('@datagrok-libraries/u2')};
  }

  async function rowsOf(table: DG.DataFrame, query: string): Promise<string> {
    const call = await DG.Func.find({package: 'PowerPack', tags: ['rowQuery']})[0].prepare({table, query}).call();
    const rows: DG.BitSet = call.getOutputParamValue();
    return [...rows.getSelectedIndexes()].join();
  }

  test('a rule gives the rows of its query and its text', async () => {
    const {toRule, fromRule, querySchema, Filters} = await modules();
    const df = DG.DataFrame.fromCsv(CSV);
    const schema = querySchema(df);
    const {cond, group} = Filters;
    for (const [tree, rows, texts] of [
      [group('and', [cond('age', '>', 60), cond('sex', '=', 'F')]), '2', ['greater than 60', 'equals "F"']],
      [group('and', [cond('age', 'between', [20, 65])]), '0,1', ['between 20 and 65']],
      [group('or', [cond('site', 'like', 'YORK'), cond('site', 'is null')]), '0,1,2',
        ['contains "YORK"', 'is empty']],
      [group('and', [cond('site', 'matches', '^[bn]')]), '0,3', ['matches regex "^[bn]"']],
      [group('and', [cond('sex', 'in', ['M', 'F'])], {not: true}), '', ['is one of "M", "F"']],
      [group('and', [cond('started', '=', new Date(Date.UTC(2021, 1, 1)))]), '1', ['equals 2021-02-01']],
      [group('and', [cond('started', '>', new Date(Date.UTC(2021, 1, 1)))]), '3', ['greater than 2021-02-01']],
      [group('and', [cond('started', 'between',
        [new Date(Date.UTC(2020, 0, 15)), new Date(Date.UTC(2021, 1, 1, 12, 30))])]), '0,1',
      ['between 2020-01-15 and 2021-02-01 12:30']],
      [group('and', [cond('started', '<', {span: '-1w'})]), '0,1,3', ['less than -1w']],
    ] as const) {
      const rule = toRule(tree, schema);
      const json = rule.slice('query:'.length);
      expect(await rowsOf(df, json), rows, rule);
      expect(JSON.stringify(JSON.parse(json).nodes.map((n: any) => n.text)), JSON.stringify(texts), rule);
      expect(toRule(fromRule(rule), schema), rule);
      expect(Filters.equals(fromRule(rule), tree), true, rule);
      expect(json.includes('"id"'), false, rule);
    }
  });

  test('relative dates follow today', async () => {
    const {toRule, querySchema, Filters} = await modules();
    const day = (ago: number) => new Date(Date.now() - ago * 86400000).toISOString().slice(0, 10);
    const df = DG.DataFrame.fromCsv(`created\n${day(3)}\n${day(30)}`);
    const rule = toRule(Filters.group('and', [Filters.cond('created', '>', {span: '-1w'})]), querySchema(df));
    expect(await rowsOf(df, rule.slice('query:'.length)), '0', rule);
  });

  test('an unknown column is an error', async () => {
    let message = '';
    try {
      await rowsOf(DG.DataFrame.fromCsv(CSV), '{"op":"and","nodes":[{"property":"nope","operator":"=","value":1}]}');
    } catch (e: any) {
      message = String(e?.message ?? e);
    }
    expect(message.includes('Unknown column "nope"'), true, message);
  });

  test('the builder shows a date of a rule as the cells do, in any time zone', async () => {
    const {editQuery, toRule, querySchema, Filters, Scope, TextInput} = await modules();
    const df = DG.DataFrame.fromCsv('day\n2026-04-24\n2026-04-25');
    const rule = toRule(Filters.group('and', [Filters.cond('day', '=', new Date(Date.UTC(2026, 3, 24)))]),
      querySchema(df));
    const owner = Scope.root('query rule test');
    const input = owner.build(() => new TextInput({value: rule}));
    const builder = () => document.querySelector<HTMLElement>('[data-u2-name="query-builder"]');
    document.body.append(input.root);
    try {
      let edited = '';
      await editQuery(df, input, 'day', (text) => text, (text) => edited = text);
      await waitUntil(() => builder() !== null, 'the builder did not open', 5000);
      expect(builder()!.querySelector<HTMLInputElement>('[data-u2-part="value"] input')!.value, '2026-04-24 00:00');
      [...builder()!.querySelectorAll<HTMLButtonElement>('[data-u2-part="footer"] button')]
        .find((b) => b.textContent!.trim().toUpperCase() === 'OK')!.click();
      await waitUntil(() => edited !== '', 'OK gave no rule', 3000);
      expect(edited, rule);
      expect(await rowsOf(df, edited.slice('query:'.length)), '0');
    } finally {
      input.root.remove();
      owner.dispose();
    }
  });

  test('an empty rule becomes a query, which the builder edits', async () => {
    const {ConditionalColorsWidget} = await import('../widgets/conditional-colors');
    const df = DG.DataFrame.fromCsv(CSV);
    const widget = new ConditionalColorsWidget(df.col('age')!);
    widget.describeQuery = (pattern) => JSON.parse(pattern.slice('query:'.length)).nodes
      .map((n: any) => `${n.property} ${n.text}`).join(' and ');
    const dialog = () => document.querySelector<HTMLElement>('[data-u2-name="query-builder"]');
    const ok = () => [...dialog()!.querySelectorAll<HTMLButtonElement>('[data-u2-part="footer"] button')]
      .find((b) => b.textContent!.trim().toUpperCase() === 'OK')!;
    document.body.append(widget.root);
    try {
      widget.setRules(JSON.stringify([['', '#ff0000'], ['> 40', '#0000ff']]));
      const buttons = [...widget.root.querySelectorAll<HTMLButtonElement>('[aria-label="Build a query"]')];
      expect(buttons.map((b) => b.getAttribute('aria-disabled') === 'true' || b.disabled).join(), 'false,true');
      buttons[0].click();
      await waitUntil(() => dialog() !== null, 'the builder did not open', 5000);
      const value = dialog()!.querySelector<HTMLInputElement>('[data-u2-part="value"] input')!;
      value.value = '65';
      value.dispatchEvent(new Event('input', {bubbles: true}));
      value.dispatchEvent(new Event('change', {bubbles: true}));
      await waitUntil(() => dialog()!.textContent!.includes('age equals 65'), 'the status lacks the query', 3000);
      ok().click();
      await waitUntil(() => widget.root.querySelector(PATTERN) !== null, 'the rule is not a query', 3000);
      expect(widget.root.querySelector(PATTERN)!.textContent, 'age equals 65');
      const [query, other] = JSON.parse(widget.getRules());
      expect(query[0].startsWith('query:{'), true, query[0]);
      expect(query[1], '#ff0000');
      expect(other[0], '> 40');
      await waitUntil(() => dialog() === null, 'the builder did not close', 3000);
      widget.root.querySelector<HTMLElement>(PATTERN)!.click();
      await waitUntil(() => dialog() !== null, 'the builder did not open again', 5000);
      expect(dialog()!.querySelector<HTMLInputElement>('[data-u2-part="value"] input')!.value, '65');
      // as when a sketcher opened from the builder takes the context panel
      let applied = '';
      widget.onChanged = (rules) => applied = rules;
      widget.root.remove();
      widget.detach();
      ok().click();
      await waitUntil(() => applied !== '', 'the query of a closed editor is lost', 3000);
      expect(JSON.parse(applied).map((r: string[]) => r[1]).join(), '#ff0000,#0000ff');
    } finally {
      [...dialog()?.querySelectorAll<HTMLButtonElement>('[data-u2-part="footer"] button') ?? []]
        .find((b) => b.textContent!.trim().toUpperCase() === 'CANCEL')?.click();
      widget.root.remove();
      widget.detach();
    }
  });

  test('no query is offered where the platform does not evaluate one', async () => {
    const {ConditionalColorsWidget} = await import('../widgets/conditional-colors');
    const widget = new ConditionalColorsWidget(DG.DataFrame.fromCsv(CSV).col('age')!);
    widget.setRules(JSON.stringify([['', '#ff0000']]));
    expect(widget.root.querySelector('[aria-label="Build a query"]') === null, true);
    widget.detach();
  });
});
