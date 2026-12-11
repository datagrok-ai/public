import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {runOptimizerFinalized} from '@datagrok-libraries/compute-utils/function-views/src/fitting/optimizer-api';
import {LOSS, METHOD} from '@datagrok-libraries/compute-utils/function-views/src/fitting/constants';
import {getInputsData, makeGetCalledFuncCall} from '@datagrok-libraries/compute-utils/function-views/src/fitting/fitting-utils';
import {methodSettingsOpts, toMethod} from '@datagrok-libraries/compute-utils/function-views/src/fitting/methods';
import type {
  OptimizerInputsConfig, OutputTargetItem,
} from '@datagrok-libraries/compute-utils/function-views/src/fitting/optimizer-misc';
import {getDefaultValue} from '@datagrok-libraries/compute-utils/function-views/src/shared/utils';

export type InputRange = {min: number, max: number};

/** A table is a dataframe or the name of an open table */
export type TableRef = DG.DataFrame | string;

/** The argument column defaults to the first one; the compared columns default to all others */
export type TableTarget = {table: TableRef, argument?: string, columns?: string[]};

export type FitTarget = number | TableRef | TableTarget;

export type FitPoint = {
  inputs: Record<string, number>,
  loss: number,
  iterations: number,
  /** The start stopped at maxIter, so it may not have converged. False does not prove convergence:
   * a method can also stop when it cannot improve further */
  iterationLimitReached: boolean,
  /** All outputs of the function at this point */
  outputs: Record<string, any>,
};

export type FitDescription = {
  func: string,
  /** The inputs that can be varied: double ones */
  variableInputs: {name: string, description: string, default: number | null, min?: number, max?: number}[],
  /** The inputs that cannot be varied; null default means the input must be given in fixedInputs */
  otherInputs: {name: string, type: string, default: any}[],
  outputs: {name: string, type: string, fittable: boolean}[],
  method: string,
  samplesCount: number,
  /** Settings of each method with the values used when not given */
  methods: Record<string, Record<string, number>>,
  /** The fittingSettings annotation of func as is: it may also turn on early stopping */
  fittingSettings: Record<string, any>,
};

const SCALAR_TARGET_TYPES: string[] = [DG.TYPE.INT, DG.TYPE.BIG_INT, DG.TYPE.FLOAT];

const list = (names: string[]) => (names.length > 0) ? names.join(', ') : 'none';

/** The function itself, or the function with this name: Package:Name, or a name only one function has */
export function resolveFunc(func: DG.Func | string): DG.Func {
  if (func instanceof DG.Func)
    return func;
  if ((typeof func !== 'string') || (func === ''))
    throw new Error('func must be a function or its name, such as Package:Name');
  const found = DG.Func.find({name: func});
  if (found.length === 0)
    throw new Error(`Function "${func}" not found: give its full name, such as Package:Name`);
  if ((found.length > 1) && !func.includes(':'))
    throw new Error(`Several functions are named "${func}": ${list(found.map((f) => f.nqName))}`);
  return found[0];
}

function resolveTable(table: unknown, what: string): DG.DataFrame {
  if (table instanceof DG.DataFrame)
    return table;
  if (typeof table !== 'string')
    throw new Error(`${what} must be a dataframe or the name of an open table`);
  const df = grok.shell.tableByName(table);
  if (df == null)
    throw new Error(`${what}: no open table "${table}". Open tables: ${list(grok.shell.tableNames)}`);
  return df;
}

function makeInputBounds(func: DG.Func, variedInputs: Record<string, InputRange>,
  fixedInputs: Record<string, any>): OptimizerInputsConfig {
  const props = new Map(func.inputs.map((p) => [p.name, p]));
  for (const name of [...Object.keys(fixedInputs), ...Object.keys(variedInputs)]) {
    if (!props.has(name))
      throw new Error(`${func.nqName} has no input "${name}". Inputs: ${list([...props.keys()])}`);
  }
  if (Object.keys(variedInputs).length === 0)
    throw new Error('No varied inputs: give a range to at least one input');

  const doubleNames = func.inputs.filter((p) => p.propertyType === DG.TYPE.FLOAT).map((p) => p.name);
  const bounds: OptimizerInputsConfig = {};
  for (const [name, prop] of props) {
    if (name in fixedInputs) {
      if (name in variedInputs)
        throw new Error(`Input "${name}" is both fixed and varied`);
      const value = fixedInputs[name];
      bounds[name] = {type: 'const', value: ((prop.propertyType === DG.TYPE.DATA_FRAME) && (value != null)) ?
        resolveTable(value, `Fixed input "${name}"`) : value};
      continue;
    }
    if (!(name in variedInputs)) {
      const value = getDefaultValue(prop);
      // Left empty, the input would make every start fail inside func instead of failing here
      if (value == null)
        throw new Error(`Input "${name}" has no default value: give it in fixedInputs (null is allowed) or variedInputs`);
      bounds[name] = {type: 'const', value};
      continue;
    }

    if (prop.propertyType !== DG.TYPE.FLOAT) {
      throw new Error(`Input "${name}" is ${prop.propertyType}: only double inputs can be varied. ` +
        `Double inputs: ${list(doubleNames)}`);
    }
    const {min, max} = variedInputs[name] ?? {};
    if (!Number.isFinite(min) || !Number.isFinite(max) || (min >= max))
      throw new Error(`Range of "${name}" must be {min, max} with finite min < max, got ${JSON.stringify(variedInputs[name])}`);
    bounds[name] = {
      type: 'changing',
      bottom: {name, type: 'value', value: min},
      top: {name, type: 'value', value: max},
    };
  }
  return bounds;
}

function numericColumn(table: DG.DataFrame, outputName: string, colName: string): DG.Column {
  const column = table.col(colName);
  if (column == null) {
    throw new Error(`Target table of "${outputName}" has no column "${colName}". ` +
      `Columns: ${list(table.columns.names())}`);
  }
  if (!column.isNumerical)
    throw new Error(`Column "${colName}" of the target table of "${outputName}" is ${column.type}, not numeric`);
  return column;
}

function makeTableTarget(name: string, target: TableRef | TableTarget | null): OutputTargetItem {
  const spec = ((target instanceof DG.DataFrame) || (typeof target === 'string')) ? {table: target} : target;
  if ((spec == null) || (typeof spec !== 'object'))
    throw new Error(`Target of "${name}" must be a dataframe, the name of an open table, or {table, argument, columns}`);
  const table = resolveTable(spec.table, `Target of "${name}"`);
  const argument = spec.argument ?? table.columns.byIndex(0)?.name;
  const columns = spec.columns;
  if ((columns != null) && !Array.isArray(columns))
    throw new Error(`Columns of the target of "${name}" must be a list of column names`);

  numericColumn(table, name, argument);
  const colNames = columns ?? table.columns.names().filter((col) => col !== argument);
  if (colNames.includes(argument))
    throw new Error(`Target of "${name}": the argument column "${argument}" cannot be compared`);
  if (colNames.length === 0)
    throw new Error(`Target table of "${name}" has no columns to compare besides "${argument}"`);

  return {
    type: DG.TYPE.DATA_FRAME, propName: name, target: table, argName: argument,
    cols: colNames.map((col) => numericColumn(table, name, col)),
  };
}

function isFittable(prop: DG.Property): boolean {
  return (prop.propertyType === DG.TYPE.DATA_FRAME) || SCALAR_TARGET_TYPES.includes(prop.propertyType);
}

function makeOutputTargets(func: DG.Func, targets: Record<string, FitTarget>): OutputTargetItem[] {
  const props = new Map(func.outputs.map((p) => [p.name, p]));
  const fittableNames = func.outputs.filter(isFittable).map((p) => p.name);
  const items = Object.entries(targets).map(([name, target]): OutputTargetItem => {
    const prop = props.get(name);
    if (prop == null)
      throw new Error(`${func.nqName} has no output "${name}". Outputs that can be fitted: ${list(fittableNames)}`);

    if (prop.propertyType === DG.TYPE.DATA_FRAME)
      return makeTableTarget(name, target as TableRef | TableTarget | null);

    if (!isFittable(prop)) {
      throw new Error(`Output "${name}" is ${prop.propertyType}: only numeric and dataframe outputs can be fitted. ` +
        `Outputs that can be fitted: ${list(fittableNames)}`);
    }
    if (typeof target !== 'number' || !Number.isFinite(target))
      throw new Error(`Target of the scalar output "${name}" must be a finite number`);
    return {type: prop.propertyType as DG.TYPE.INT | DG.TYPE.BIG_INT | DG.TYPE.FLOAT, propName: name, target};
  });

  if (items.length === 0)
    throw new Error(`No targets: give a target to at least one output. Outputs that can be fitted: ${list(fittableNames)}`);
  return items;
}

/** Fits the varied inputs of func to the targets; returns the final point of each start, best first */
export async function fitParameters(
  funcOrName: DG.Func | string,
  variedInputs: Record<string, InputRange>,
  targets: Record<string, FitTarget>,
  fixedInputs?: Record<string, any>,
  method?: string,
  settings?: Record<string, number>,
  loss?: string,
  samplesCount?: number,
): Promise<FitPoint[]> {
  const func = resolveFunc(funcOrName);
  if ((loss != null) && !Object.values(LOSS).includes(loss as LOSS))
    throw new Error(`Unknown loss: ${loss}. Available: ${Object.values(LOSS).join(', ')}`);
  if ((samplesCount != null) && (!Number.isInteger(samplesCount) || samplesCount < 1))
    throw new Error(`samplesCount must be a positive integer, got ${samplesCount}`);

  const inputBounds = makeInputBounds(func, variedInputs ?? {}, fixedInputs ?? {});
  const fin = await runOptimizerFinalized({
    func,
    inputBounds,
    outputTargets: makeOutputTargets(func, targets ?? {}),
    method: method as METHOD,
    settings: new Map(Object.entries(settings ?? {})),
    lossType: loss as LOSS,
    samplesCount,
  });

  if (fin.allExtremums.length === 0) {
    const issue = fin.fails?.col('Issue')?.get(0);
    throw new Error(`Fitting failed at every start point${issue ? `: ${issue}` : ''}`);
  }

  // The optimizer orders a point's coordinates as getInputsData orders the varied inputs
  const {variedInputNames, fixedInputs: constValues} = getInputsData(inputBounds);
  const getCalledFuncCall = makeGetCalledFuncCall(func, constValues, variedInputNames, true);
  const points: FitPoint[] = [];
  for (const ext of fin.allExtremums) {
    const call = await getCalledFuncCall(ext.point);
    points.push({
      inputs: Object.fromEntries(variedInputNames.map((name, i) => [name, ext.point[i]])),
      loss: ext.cost,
      iterations: ext.iterCount,
      iterationLimitReached: ext.iterationLimitReached,
      outputs: Object.fromEntries(func.outputs.map((p) => [p.name, call.outputs[p.name]])),
    });
  }
  return points;
}

/** What FitParameters needs for func: its inputs and outputs, the default method and the settings of each method */
export function describeFitting(funcOrName: DG.Func | string): FitDescription {
  const func = resolveFunc(funcOrName);
  const overrides = JSON.parse(func.options['fittingSettings'] || '{}');
  const finite = (x: unknown) => (typeof x === 'number') && Number.isFinite(x) ? x : undefined;

  const methods: Record<string, Record<string, number>> = {};
  for (const [method, opts] of methodSettingsOpts)
    methods[method] = Object.fromEntries([...opts].map(([key, opt]) => [key, overrides[key] ?? opt.default]));

  return {
    func: func.nqName,
    variableInputs: func.inputs.filter((p) => p.propertyType === DG.TYPE.FLOAT).map((p) => ({
      name: p.name,
      description: p.description ?? '',
      default: getDefaultValue(p) ?? null,
      min: finite(p.min),
      max: finite(p.max),
    })),
    otherInputs: func.inputs.filter((p) => p.propertyType !== DG.TYPE.FLOAT).map((p) => ({
      name: p.name,
      type: p.propertyType,
      default: getDefaultValue(p) ?? null,
    })),
    outputs: func.outputs.map((p) => ({name: p.name, type: p.propertyType, fittable: isFittable(p)})),
    method: toMethod(overrides.method ?? METHOD.NELDER_MEAD),
    samplesCount: overrides.samplesCount ?? 1,
    methods,
    fittingSettings: overrides,
  };
}
