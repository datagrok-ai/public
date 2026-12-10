/** Options of an input that read the other parameters of the call it belongs to: choices that depend on another
 *  parameter, suggestions for what is typed, an editor (`{inputEditor: Package:func}`). They bind those parameters BY
 *  NAME, as the platform binds a choices function's inputs in a function call:
 *  - an input node feeding a function parameter that declares the option itself is evaluated in that function's
 *    call, its other inputs resolved through their wires (`FlowEditor.paramHost`);
 *  - otherwise the option is the input node's own and is evaluated in the flow it is a parameter of: its other
 *    input nodes, by parameter name. */

import * as DG from 'datagrok-api/dg';
import type {FlowNode} from '../rete/scheme';

export type DependentOption = 'choices' | 'suggestions' | 'editor';

export interface ParamHost {
  /** The function parameter the input feeds, when that parameter declares the option; absent for the flow's own. */
  target?: {node: FlowNode; func: DG.Func; param: DG.Property};
  /** The parameter itself: its name in the host. */
  name: string;
  /** A sibling parameter's current value by name; undefined when it has none (or none is known yet). */
  value: (name: string) => unknown;
  /** The host's other parameters with their values, in a fixed order — what a dependent option may read. */
  siblings: () => Array<[string, unknown]>;
}

const NO_CALL_VALUE_TYPES = new Set(['column', 'column_list', 'dynamic', 'object', 'graphics', 'viewer', 'widget']);

/** The host function's inputs with a known value, as `prepare` takes them — columns stay out: a name is no column. */
export function callValues(host: ParamHost): Record<string, unknown> {
  const out: Record<string, unknown> = {};
  if (!host.target) return out;
  for (const p of host.target.func.inputs) {
    if (p.name === host.name || NO_CALL_VALUE_TYPES.has(String(p.propertyType))) continue;
    const v = host.value(p.name);
    if (v !== undefined && v !== null && v !== '') out[p.name] = v;
  }
  return out;
}

/** What a dependent option was built from — the values of `names` (all siblings when absent) — comparable by
 *  {@link sameDeps}: objects (tables) by identity. */
export function depsOf(host: ParamHost | null, names?: string[]): unknown[] {
  if (!host) return [];
  return host.siblings().filter(([name]) => !names || names.includes(name))
    .map(([name, v]) => [name, v instanceof DG.DataFrame ? v.dart : v]);
}

/** The parameters an option's expression reads: `@name` in a query, a bare `name` argument of a function call. */
export function referencedParams(option: string, names: string[]): string[] {
  const escape = (s: string): string => s.replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
  return names.filter((n) => new RegExp(`@${escape(n)}\\b`).test(option) ||
    new RegExp(`[(,]\\s*${escape(n)}\\s*[,)]`).test(option));
}

/** The inputs of the function an option names (an editor's, a suggestions source's), or [] when it isn't registered. */
export function funcInputNames(ref: string): string[] {
  try {
    return funcByRef(ref)?.inputs.map((p) => p.name) ?? [];
  } catch {
    return [];
  }
}

export function sameDeps(a: unknown[], b: unknown[]): boolean {
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i++) {
    const [na, va] = a[i] as [string, unknown];
    const [nb, vb] = b[i] as [string, unknown];
    if (na !== nb) return false;
    if (va === vb) continue;
    if (typeof va === 'object' || typeof vb === 'object') {
      try {
        if (JSON.stringify(va) !== JSON.stringify(vb)) return false;
      } catch {
        return false;
      }
    } else if (String(va ?? '') !== String(vb ?? '')) return false;
  }
  return true;
}

/** The values of a suggestions/choices result, in its own order and once each. */
export function resultItems(result: unknown): string[] {
  const seen = new Set<string>();
  const add = (x: unknown): void => {
    const s = x === null || x === undefined ? '' : String(x);
    if (s !== '') seen.add(s);
  };
  const column = result instanceof DG.DataFrame ? (result.columns.length > 0 ? result.columns.byIndex(0) : null) :
    result instanceof DG.Column ? result : null;
  if (Array.isArray(result)) result.forEach(add);
  else if (column)
    for (let i = 0; i < column.length; i++) add(column.get(i));
  return [...seen];
}

/** A registered function by its `Package:name` reference (an option value), or null. */
export function funcByRef(ref: string): DG.Func | null {
  const s = (ref ?? '').trim().replace(/\(\s*\)$/, '');
  if (!/^[\w ]+:\w+$/.test(s)) return null;
  try {
    return DG.Func.byName(s) ?? null;
  } catch {
    return null;
  }
}

/** The arguments of an option function bound in its host: each input by name; a lone input the host has no
 *  parameter for, or the parameter itself, gets `own` (what is typed, for suggestions). */
export function bindArgs(func: DG.Func, host: ParamHost, own: unknown): Record<string, unknown> {
  const args: Record<string, unknown> = {};
  const names = new Set(host.siblings().map(([n]) => n));
  for (const p of func.inputs) {
    if (p.name === host.name || (func.inputs.length === 1 && !names.has(p.name))) args[p.name] = own;
    else {
      const v = host.value(p.name);
      if (v !== undefined) args[p.name] = v;
    }
  }
  return args;
}

/** Suggestions for `text`: the host call's own evaluation when the function parameter declares them, else the input's
 *  `suggestions` function bound in the flow. */
export async function suggestionsFor(host: ParamHost, ownRef: string, text: string): Promise<string[]> {
  if (host.target) {
    const call = host.target.func.prepare({...callValues(host), [host.name]: text});
    const r = await call.evalParamSuggestions(host.name, text);
    return (r?.items ?? []).map(String);
  }
  const func = funcByRef(ownRef);
  if (!func) return [];
  return resultItems(await func.apply(bindArgs(func, host, text)));
}

/** Choices evaluated in the host function's call (query or function choices, other parameters bound), or null when
 *  the parameter there declares none. */
export async function hostChoices(host: ParamHost): Promise<string[] | null> {
  if (!host.target) return null;
  const call = host.target.func.prepare(callValues(host));
  const r = await call.evalParamChoices(host.name);
  return (r?.items ?? []).map(String);
}

/** What a typed `suggestions` / `editor` reference is: the function's real name to store, or why it can't be used. */
export function checkFuncRef(raw: string, kind: 'suggestions' | 'editor'): {value: string} | {error: string} {
  const s = (raw ?? '').trim().replace(/\(\s*\)$/, '');
  if (s === '') return {value: ''};
  const func = funcByRef(s);
  if (!func) return {error: `No function ${s} is registered: write it as Package:function`};
  if (func.outputs.length === 0) return {error: `${func.nqName} returns nothing`};
  const out = String(func.outputs[0].propertyType);
  if (kind === 'editor' && !['object', 'widget', 'dynamic'].includes(out))
    return {error: `${func.nqName} returns a ${out}, not an input to edit the value with`};
  return {value: func.nqName};
}

/** The option's value on a parameter, or '' (Dart proxy reads can throw). */
export function paramOption(param: DG.Property, option: string): string {
  try {
    const v = param.options?.[option];
    return v === undefined || v === null ? '' : String(v).trim();
  } catch {
    return '';
  }
}
