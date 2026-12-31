import './date-functions';
import './math-functions';
import './text-functions';
import './logical-functions';
import './conversion-functions';
import './stats-functions';
import {category, test, expect, expectExceptionAsync} from '@datagrok-libraries/test/src/test';
import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

const nodeSkip = typeof process !== 'undefined' ? 'grok.functions.register is browser-only' : undefined;

category('Functions: Multiple outputs', () => {
  test('sync: register and call', async () => {
    const f = grok.functions.register({
      signature: '({int sum, int product}) testMultiOutSync(int a, int b)',
      run: (a: number, b: number) => ({sum: a + b, product: a * b}),
    });
    const call = f.prepare({a: 3, b: 4});
    await call.call();
    expect(call.outputs.get('sum'), 7, 'sum');
    expect(call.outputs.get('product'), 12, 'product');
  }, {skipReason: nodeSkip});

  test('async: register and call', async () => {
    const f = grok.functions.register({
      signature: '({string greeting, int length}) testMultiOutAsync(string name)',
      run: async (name: string) => ({greeting: `hello ${name}`, length: name.length}),
      isAsync: true,
    });
    const call = f.prepare({name: 'world'});
    await call.call();
    expect(call.outputs.get('greeting'), 'hello world', 'greeting');
    expect(call.outputs.get('length'), 5, 'length');
  }, {skipReason: nodeSkip});

  test('output params metadata', async () => {
    const f = grok.functions.register({
      signature: '({double x, double y}) testMultiOutMeta(double angle)',
      run: (angle: number) => ({x: Math.cos(angle), y: Math.sin(angle)}),
    });
    expect(f.outputs.length, 2, 'output count');
    expect(f.outputs[0].name, 'x', 'first output name');
    expect(f.outputs[1].name, 'y', 'second output name');
  }, {skipReason: nodeSkip});

  test('with semantic type', async () => {
    const f = grok.functions.register({
      signature: '({string/Molecule mol, double score}) testMultiOutSemType(string smiles)',
      run: (smiles: string) => ({mol: smiles, score: 0.95}),
    });
    const call = f.prepare({smiles: 'c1ccccc1'});
    await call.call();
    expect(call.outputs.get('mol'), 'c1ccccc1', 'mol');
    expect(call.outputs.get('score'), 0.95, 'score');
  }, {skipReason: nodeSkip});
});

category('Functions: General', () => {
  test('eval', async () => {
    const dfList: DG.DataFrame[] = await grok.functions
      .eval('OpenServerFile("System:AppData/ApiTests/datasets/demog.csv")');
    expect(dfList[0].columns instanceof DG.ColumnList, true);
  }, {stressTest: true, skipReason: typeof process !== 'undefined' ? 'OpenServerFile is a client command' : undefined});

  test('call', async () => {
    const dfList: DG.DataFrame[] = await grok.functions
      .call('OpenServerFile', {'fullPath': 'System:AppData/ApiTests/datasets/demog.csv'});
    expect(dfList[0].columns instanceof DG.ColumnList, true);
  }, {stressTest: true, skipReason: typeof process !== 'undefined' ? 'OpenServerFile is a client command' : undefined});

  test('def param', async () => {
    await grok.functions.call('AddNewColumn', {table: grok.data.demo.demog(), expression: 'test', name: 'test'});
  });

  // GROK-13478
  test('call params', async () => {
    expect(await grok.functions.call('sin', {y: 0.5}), null, '{y: 0.5}');
    expect(await grok.functions.call('sin', {x: 0.5}), 0.479425538604203, '{x: 0.5}');
    expect(await grok.functions.call('sin', {X: 0.5}), 0.479425538604203, '{X: 0.5}');
    await expectExceptionAsync(() => grok.functions.call('qqqqqq'));
  });

  test('query params', async () => {
    // expect(await grok.data.query('ApiTests:dummyPackageQuery', {y: 0.5}), null, '{y: 0.5}');
    expect((await grok.data.query('ApiTests:dummyPackageQuery', {x: 0.5})).get('res', 0), 0.5, '{x: 0.5}');
    expect((await grok.data.query('ApiTests:dummyPackageQuery', {X: 0.5})).get('res', 0), 0.5, '{X: 0.5}');
    await expectExceptionAsync(() => grok.data.query('ApiTests:qqqqqq'));
  });

  test('FuncCall.call with progress rejects when the function fails', async () => {
    const f = grok.functions.register({
      signature: 'int testCallWithProgressFails()',
      run: async () => { throw new Error('testCallWithProgressFails'); },
      isAsync: true,
    });
    try {
      await expectExceptionAsync(() => f.prepare().call(true));
    }
    finally {
      DG.Balloon.closeAll();
    }
  }, {skipReason: nodeSkip});

  test(`script's package load`, async () => {
    const f: DG.Func = await grok.functions.eval('ApiTests:dummyPackageScript');
    expect(f.package.nqName, 'ApiTests');
  });

  test(`package func's package load`, async () => {
    const f: DG.Func = await grok.functions.eval('ApiTests:dummyDataFrameFunction');
    expect(f.package.nqName, 'ApiTests');
  });

  test(`core func has no package`, async () => {
    const f: DG.Func = await grok.functions.eval('Sin');
    expect(f.package, null);
  });

  test('a column output with a semantic type is processed without an error', async () => {
    const errors: string[] = [];
    const origError = console.error;
    console.error = (...args: any[]) => {
      errors.push(args.map((x) => String(x?.message ?? x)).join(' '));
      origError(...args);
    };
    try {
      const f = grok.functions.register({
        signature: 'column/Molecule testColumnOutputSemType(column col)',
        run: (col: DG.Column) => DG.Column.fromStrings('copy', col.toList().map((x) => String(x))),
      });
      const call = f.prepare({col: DG.DataFrame.fromCsv('smiles\nCCO\nc1ccccc1').col('smiles')});
      await call.call();
      expect((call.getOutputParamValue() as DG.Column).length, 2);
      for (const p of call.outputParams.values())
        p.processOutput();
      expect(errors.filter((e) => e.includes('Null check')).join('\n'), '');
    } finally {
      console.error = origError;
    }
  }, {skipReason: nodeSkip});

  test('a dataframe output gets its semantic type', async () => {
    const f = grok.functions.register({
      signature: 'dataframe/Molecule testDataFrameOutputSemType()',
      run: () => DG.DataFrame.fromCsv('smiles\nCCO\nc1ccccc1'),
    });
    const call = f.prepare({});
    await call.call();
    for (const p of call.outputParams.values())
      p.processOutput();
    expect((call.getOutputParamValue() as DG.DataFrame).col('smiles')!.semType, DG.SEMTYPE.MOLECULE);
  }, {skipReason: nodeSkip});

  test('getResultViews', async () => {
    const f = grok.functions.register({
      signature: 'dataframe testGetResultViews()',
      run: () => DG.DataFrame.fromCsv('a,b\n1,2\n3,4'),
    });
    const fc = f.prepare({});
    await fc.call();
    const views = fc.getResultViews();
    expect(Array.isArray(views), true, 'returns array');
    expect(views.length, 1, 'one view');
    expect(views[0] instanceof DG.TableView, true, 'view is TableView');
    expect((views[0] as DG.TableView).dataFrame.columns.length, 2, 'dataframe columns');
  }, {skipReason: nodeSkip});

  test('a parameter named as a method of the map is read by name', async () => {
    const f = grok.functions.register({signature: 'int testParamNames(int size, int values)', run: (a: number) => a});
    const call = f.prepare({size: 3, values: 4});
    expect((call.inputs as any).size, 3);
    expect((call.inputs as any).values, 4);
    expect([...call.inputs.keys()].join(), 'size,values');
  }, {skipReason: nodeSkip});

  test('a call that has not run has no start and no finish', async () => {
    const call = DG.Func.byName('Sin').prepare({x: 1});
    expect(call.started, null);
    expect(call.finished, null);
  });
});
