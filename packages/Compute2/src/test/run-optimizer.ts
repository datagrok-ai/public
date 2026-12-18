import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {category, test, expect, expectFloat} from '@datagrok-libraries/test/src/test';
import {runOptimizerFinalized} from '@datagrok-libraries/compute-utils/function-views/src/fitting/optimizer-api';
import type {OptimizerParams} from '@datagrok-libraries/compute-utils/function-views/src/fitting/optimizer-api';
import {LOSS} from '@datagrok-libraries/compute-utils/function-views/src/fitting/constants';

function makeLineFunc(): DG.Func {
  return DG.Script.create([
    '//name: FitLine',
    '//language: javascript',
    '//input: double a',
    '//input: double b',
    '//output: dataframe line',
    '',
    'const tArr = new Float32Array([0, 1, 2, 3, 4]);',
    'line = DG.DataFrame.fromColumns([',
    '  DG.Column.fromFloat32Array(\'t\', tArr),',
    '  DG.Column.fromFloat32Array(\'y\', tArr.map((t) => a * t + b)),',
    ']);',
  ].join('\n'));
}

function makeScaledLineFunc(...extraHeader: string[]): DG.Func {
  return DG.Script.create([
    '//name: FitScaledLine',
    '//language: javascript',
    '//input: double a = 0',
    '//input: double b = 0',
    '//input: dataframe ts',
    '//input: double scale = 1',
    '//input: int n = 1',
    '//output: dataframe line',
    '//output: double sum',
    ...extraHeader,
    '',
    'const tArr = ts.col(\'t\').getRawData();',
    'const yArr = tArr.map((t) => scale * (a * t + b));',
    'line = DG.DataFrame.fromColumns([',
    '  DG.Column.fromFloat32Array(\'t\', new Float32Array(tArr)),',
    '  DG.Column.fromFloat32Array(\'y\', new Float32Array(yArr)),',
    ']);',
    'sum = a + b;',
  ].join('\n'));
}

function makeFailingFunc(): DG.Func {
  return DG.Script.create([
    '//name: FitFailing',
    '//language: javascript',
    '//input: double a = 0',
    '//output: double res',
    '',
    'throw new Error(\'model diverged\');',
  ].join('\n'));
}

const fitLine = (args: Record<string, any>) => grok.functions.call('Compute2:FitParameters', args);

async function fitError(args: Record<string, any>): Promise<string> {
  let error = '';
  await fitLine(args).catch((e) => error = `${e?.message ?? e}`);
  return error;
}

category('Fitting: FitParameters', () => {
  const ts = () => DG.DataFrame.fromColumns([DG.Column.fromFloat32Array('t', new Float32Array([0, 1, 2, 3, 4]))]);
  const ranges = {a: {min: -5, max: 5}, b: {min: -5, max: 5}};
  const lineTarget = () => DG.DataFrame.fromColumns([
    DG.Column.fromFloat32Array('t', new Float32Array([0, 2, 4])),
    DG.Column.fromFloat32Array('y', new Float32Array([-1, 3, 7])),
  ]);

  test('Fits a table target with a dataframe input', async () => {
    const func = makeScaledLineFunc();
    const targetCall = func.prepare({a: 2, b: -1, ts: ts(), scale: 3, n: 1});
    await targetCall.call();
    const target = targetCall.getParamValue('line') as DG.DataFrame;

    const points = await fitLine({func, variedInputs: ranges, targets: {line: target},
      fixedInputs: {ts: ts(), scale: 3}, samplesCount: 3});

    expect(points.length, 3, 'one point per start');
    expectFloat(points[0].inputs['a'], 2, 0.01, 'recovered a*');
    expectFloat(points[0].inputs['b'], -1, 0.01, 'recovered b*');
    expect(points.every((p: any, i: number) => i === 0 || points[i - 1].loss <= p.loss), true, 'sorted by loss');
    expect(points[0].iterations > 0, true, 'iterations');
    expectFloat(points[0].outputs['sum'], 1, 0.02, 'sum output at the best point');
    expect(points[0].outputs['line'] instanceof DG.DataFrame, true, 'table output at the best point');
  });

  test('Takes the function and tables by name', async () => {
    const target = lineTarget();
    target.name = 'FitParametersTarget';
    const times = ts();
    times.name = 'FitParametersTimes';
    grok.shell.addTable(target);
    grok.shell.addTable(times);
    try {
      const points = await fitLine({func: makeScaledLineFunc(), variedInputs: ranges,
        targets: {line: 'FitParametersTarget'}, fixedInputs: {ts: 'FitParametersTimes'}});
      expectFloat(points[0].inputs['a'], 2, 0.01, 'recovered a* with open tables');
    } finally {
      grok.shell.closeTable(target);
      grok.shell.closeTable(times);
    }

    const points = await fitLine({func: 'Compute2:FastScript', variedInputs: {a: {min: 0, max: 5}},
      targets: {res: 6}, fixedInputs: {b: 2}});
    expectFloat(points[0].inputs['a'], 3, 0.01, 'recovered a* of a function given by name');
  });

  test('Tells when a start stopped at maxIter', async () => {
    for (const method of ['Nelder-Mead', 'Gradient descent']) {
      const points = await fitLine({func: makeLineFunc(), variedInputs: ranges, targets: {line: lineTarget()},
        method, settings: {maxIter: 2}});
      expect(points[0].iterationLimitReached, true, `${method} stopped at maxIter 2`);
    }
  });

  test('Describes what can be fitted', async () => {
    const call = DG.Func.byName('Compute2:DescribeFitting').prepare({func: 'Compute2:FastScript'});
    await call.call();
    const info = call.getOutputParamValue();
    expect(info.func, 'Compute2:FastScript', 'function name');
    expect(info.variableInputs.map((p: any) => p.name).join(','), 'a,b', 'double inputs');
    expect(info.outputs[0].fittable, true, 'res can be fitted');
    expect(info.method, 'Nelder-Mead', 'default method');
    expect(info.methods['Adam']['maxIter'], 500, 'Adam maxIter default');
  });

  test('Fits a scalar target alone, with MAD', async () => {
    const points = await fitLine({func: makeScaledLineFunc(), variedInputs: {a: ranges.a}, targets: {sum: 1},
      fixedInputs: {ts: ts(), b: -1}, loss: 'MAD'});
    expectFloat(points[0].inputs['a'], 2, 0.01, 'recovered a*');
  });

  test('Compares only the named columns of a table target', async () => {
    const target = lineTarget();
    // Not in the output table: comparing it would fail every start
    target.columns.add(DG.Column.fromFloat32Array('z', new Float32Array([0, 0, 0])));
    const points = await fitLine({func: makeScaledLineFunc(), variedInputs: ranges,
      targets: {line: {table: target, argument: 't', columns: ['y']}}, fixedInputs: {ts: ts()},
      method: 'L-BFGS-B', settings: {maxIter: 200}});
    expectFloat(points[0].inputs['a'], 2, 0.01, 'recovered a*');
    expectFloat(points[0].inputs['b'], -1, 0.01, 'recovered b*');
    expect(points[0].iterationLimitReached, false, 'converged before maxIter');
  });

  test('Takes the method from fittingSettings, else Nelder-Mead', async () => {
    // nonZeroParam is a Nelder-Mead setting only, swarmSize a particle swarm one
    const nm = await fitLine({func: makeScaledLineFunc(), variedInputs: ranges, targets: {line: lineTarget()},
      fixedInputs: {ts: ts()}, settings: {nonZeroParam: 0.001}});
    expectFloat(nm[0].inputs['a'], 2, 0.01, 'Nelder-Mead a*');

    const pso = makeScaledLineFunc('//meta.fittingSettings: {"method": "Particle swarm"}');
    const points = await fitLine({func: pso, variedInputs: ranges, targets: {line: lineTarget()},
      fixedInputs: {ts: ts()}, settings: {swarmSize: 10}});
    expect(points.length, 1, 'one start by default');
    const error = await fitError({func: pso, variedInputs: ranges, targets: {line: lineTarget()},
      fixedInputs: {ts: ts()}, settings: {nonZeroParam: 0.001}});
    expect(error.includes('Particle swarm has no setting "nonZeroParam"'), true, error);
  });

  test('Works without fixed inputs when every input has a default', async () => {
    const points = await fitLine({func: makeLineFunc(), variedInputs: ranges,
      targets: {line: lineTarget()}});
    expectFloat(points[0].inputs['a'], 2, 0.01, 'recovered a*');
  });

  test('Reports why every start failed', async () => {
    const error = await fitError({func: makeFailingFunc(), variedInputs: {a: {min: 0, max: 1}}, targets: {res: 1}});
    expect(error.includes('failed at every start point') && error.includes('model diverged'), true, error);
  });

  test('Rejects wrong arguments before optimizing', async () => {
    const func = makeScaledLineFunc();
    const tOnly = DG.DataFrame.fromColumns([DG.Column.fromFloat32Array('t', new Float32Array([0]))]);
    const withLabel = lineTarget();
    withLabel.columns.add(DG.Column.fromStrings('label', ['x', 'y', 'z']));
    const cases: [Record<string, any>, string][] = [
      [{variedInputs: {c: {min: 0, max: 1}}, targets: {sum: 1}}, 'no input "c". Inputs: a, b, ts, scale, n'],
      [{variedInputs: {}, targets: {sum: 1}}, 'No varied inputs'],
      [{variedInputs: {a: null}, targets: {sum: 1}}, 'Range of "a"'],
      [{variedInputs: {a: {min: 1, max: 1}}, targets: {sum: 1}}, 'min < max'],
      [{variedInputs: {n: {min: 0, max: 5}}, targets: {sum: 1}}, 'Double inputs: a, b, scale'],
      [{variedInputs: {ts: {min: 0, max: 1}}, targets: {sum: 1}}, 'both fixed and varied'],
      [{variedInputs: ranges, targets: {sum: 1}, fixedInputs: {}}, 'Input "ts" has no default value'],
      [{variedInputs: ranges, targets: {}}, 'No targets'],
      [{variedInputs: ranges, targets: {out: 1}}, 'no output "out". Outputs that can be fitted: line, sum'],
      [{variedInputs: ranges, targets: {line: null}}, 'must be a dataframe'],
      [{variedInputs: ranges, targets: {line: 'NoSuchTable'}}, 'no open table "NoSuchTable"'],
      [{variedInputs: ranges, targets: {line: {table: lineTarget(), columns: ['w']}}}, 'no column "w". Columns: t, y'],
      [{variedInputs: ranges, targets: {sum: 1}, fixedInputs: {ts: 'NoSuchTable'}}, 'Fixed input "ts"'],
      [{func: 'NoSuchFunc:Model', variedInputs: ranges, targets: {sum: 1}}, 'Function "NoSuchFunc:Model" not found'],
      [{variedInputs: ranges, targets: {line: tOnly}}, 'no columns to compare'],
      [{variedInputs: ranges, targets: {line: withLabel}}, 'not numeric'],
      [{variedInputs: ranges, targets: {line: {table: lineTarget(), argument: 't', columns: 'y'}}}, 'list of column'],
      [{variedInputs: ranges, targets: {sum: 1}, settings: {swarmSize: 10}}, 'no setting "swarmSize"'],
      [{variedInputs: ranges, targets: {sum: 1}, settings: {maxIter: 0}}, '"maxIter" must be a number from 1 to 10000'],
      [{variedInputs: ranges, targets: {sum: 1}, method: 'Simplex'}, 'Unknown fitting method'],
      [{variedInputs: ranges, targets: {sum: 1}, loss: 'MSE'}, 'Unknown loss'],
    ];
    for (const [args, message] of cases) {
      const error = await fitError({func, fixedInputs: {ts: ts()}, ...args});
      expect(error.includes(message), true, `expected "${message}", got "${error}"`);
    }
  });
});

category('Fitting: RunOptimizer', () => {
  test('Returns the finalized calls through the function boundary', async () => {
    const func = makeLineFunc();
    const targetCall = func.prepare({a: 2, b: -1});
    await targetCall.call();
    const target = targetCall.getParamValue('line') as DG.DataFrame;

    const params: OptimizerParams = {
      lossType: LOSS.RMSE,
      func,
      inputBounds: {
        a: {type: 'changing', bottom: {name: 'a', type: 'value', value: -5}, top: {name: 'a', type: 'value', value: 5}},
        b: {type: 'changing', bottom: {name: 'b', type: 'value', value: -5}, top: {name: 'b', type: 'value', value: 5}},
      },
      outputTargets: [{propName: 'line', type: DG.TYPE.DATA_FRAME, target, argName: 't', cols: [target.col('y')!]}],
      samplesCount: 5,
      reproSettings: {reproducible: true, seed: 42},
    };

    const call = DG.Func.byName('Compute2:RunOptimizer').prepare({params});
    await call.call();
    const calls: DG.FuncCall[] = call.getOutputParamValue();

    expect(calls.length > 0, true, 'no calls returned');
    expectFloat(calls[0].inputs['a'], 2, 0.01, 'recovered a*');
    expectFloat(calls[0].inputs['b'], -1, 0.01, 'recovered b*');

    const direct = await runOptimizerFinalized(params);
    expect(calls.length, direct.calls.length, 'call count differs from runOptimizerFinalized');
    calls.forEach((c, i) => {
      expect(c.inputs['a'], direct.calls[i].inputs['a'], `call ${i} a`);
      expect(c.inputs['b'], direct.calls[i].inputs['b'], `call ${i} b`);
    });
  });
});
