/** Generates the runnable Datagrok JavaScript from `CompiledStep[]` — clean, or
 *  instrumented (each step wrapped in try/catch firing `funcflow.exec.<runId>` events). */

import * as DG from 'datagrok-api/dg';
import {FlowEditor, outputOrderRank} from '../rete/flow-editor';
import {FlowNode, isExecKey, isSetVarNode} from '../rete/scheme';
import {CompiledStep, compileGraph, MISSING_STEP_KIND} from './graph-compiler';
import {NON_HEADER_DEFAULT_TYPES} from '../utils/input-values';
import {isChoicesRefString, literalChoiceItems} from '../utils/choice-refs';
import {headerChoicesRef} from '../panel/choice-input-processor';
import {funcByRef} from '../utils/param-context';
import {isReservedName} from '../utils/naming';

export interface ScriptSettings {
  name: string;
  description: string;
  tags: string[];
}

export interface EmitOptions {
  /** When true, wraps each step in try/catch with event-firing instrumentation. */
  instrumented?: boolean;
  /** UUID for this run — required when `instrumented=true`. */
  runId?: string;
  /** Whether to emit breakpoint pause code (debug mode). */
  enableBreakpoints?: boolean;
  /** Instrumented only. True (default): the first failed step ends the run. False: the steps that depend on a
   *  failed one are skipped (`node-skipped`) and every other step still runs. */
  haltOnError?: boolean;
  /** Only emit steps for these node ids — must be closed under "ancestors"
   *  (unless `liveExternalInputs`) so no surviving step references a dropped one. */
  onlyNodeIds?: Set<string>;
  /** With `onlyNodeIds`, resolve connections from outside the set to
   *  `_ffLive(...)` registry reads instead of in-script variables. */
  liveExternalInputs?: boolean;
}

const PASSTHROUGH_SUFFIX = '__pt';

export function emitScript(
  flow: FlowEditor, settings: ScriptSettings, options?: EmitOptions,
): string {
  const liveBoundary = options?.liveExternalInputs && options.onlyNodeIds ? options.onlyNodeIds : undefined;
  const inst = options?.instrumented === true;
  // Instrumented runs clone every dataframe crossing into a func step — in-place
  // functions must not mutate an upstream node's captured value.
  let steps = compileGraph(flow, liveBoundary, {cloneDataframeInputs: inst});
  if (options?.onlyNodeIds) steps = steps.filter((s) => options.onlyNodeIds!.has(s.nodeId));
  const lines: string[] = [];

  lines.push(...buildHeaderLines(steps, flow, settings, 'javascript'));
  lines.push('');

  if (inst) lines.push(...emitPreamble(options!.runId!));
  // Everything from here down is the run body — wrapped in try/finally for
  // instrumented emission.
  const bodyStart = lines.length;

  // Each instrumented step is guarded: it is skipped when a step it depends on failed, and a stopped run ends
  // before it. Only steps of this script count as dependencies: a value read through `_ffLive` was captured.
  const emitted = new Set(steps.map((s) => s.nodeId));
  const connections = flow.getConnections();
  const depsOf = (nodeId: string): string[] => Array.from(new Set(connections
    .filter((c) => c.target === nodeId && emitted.has(c.source)).map((c) => c.source)));
  // A step's own code, and what runs once it succeeded (registering its value, detecting semantic types,
  // stashing it): a failure there fails the step too, it must not end the run.
  let chunk: string[] = [];
  let after: string[] = [];

  // Stash a step's live output values so a later re-run can read them via `_ffLive`.
  const stash = (step: CompiledStep): void => {
    if (!inst) return;
    const line = stashLine(step, flow.getNodeById(step.nodeId));
    if (line) after.push(line);
  };

  const emitStep = (step: CompiledStep, stepOptions: StepEmitOptions): void => {
    if (step.nodeType === 'input') {
      // Param values are in body scope (declared by //input headers); report a
      // node-complete so the node shows Done and previews like any other output.
      if (inst) chunk.push(emitInputStepComplete(step, flow));
      stash(step);
      return;
    }

    if (step.nodeType === 'output') {
      const inputExpr = outputValueExpr(step);
      if (!inputExpr) return;
      const node = flow.getNodeById(step.nodeId);
      const declaredType = (step.properties['outputType'] as string | undefined)
        ?? node?.dgOutputType ?? undefined;
      const line = `${step.variableName} = ${inputExpr};`;
      if (inst)
        chunk.push(...wrapInstrumented(line, step, stepOptions, {outputExpr: step.variableName, declaredType}));
      else
        chunk.push(line);
      // An Output node doubles as a SetVar: register the value in the run
      // context so name-based consumers resolve it.
      after.push(`await grok.functions.call('SetVar', ` +
        `{variableName: ${JSON.stringify(step.variableName)}, value: ${inputExpr}});`);
      after.push(emitSetVarByDataframeName(inputExpr));
      return;
    }

    if (step.nodeType === 'utility') {
      if (step.funcName === 'Breakpoint') {
        // Outside Debug a breakpoint just passes its value on — and says it did, so no old label lingers.
        const passOn = [`__ff_emit('node-complete', '${step.nodeId}');`];
        if (inst) chunk.push(...(stepOptions.enableBreakpoints ? emitBreakpointCode(step) : passOn));
        return;
      }
      // A missing viewer keeps its saved viewerType: it must fail as missing, not draw a viewer.
      if (step.properties['viewerType'] && step.funcName !== MISSING_STEP_KIND) {
        chunk.push(...emitViewerStep(step, inst, stepOptions));
        if (chunk.length > 0) stash(step);
        return;
      }
      const code = emitUtilityStep(step);
      if (!code) return;
      if (inst) {
        // Side-effect-only utilities declare no variable — summarizing
        // `step.variableName` there would be a ReferenceError at run time.
        const declaresVar = code.startsWith(`let ${step.variableName} =`);
        chunk.push(...wrapInstrumented(code, step, stepOptions,
          declaresVar ? {outputExpr: step.variableName} : undefined));
      } else
        chunk.push(code);
      stash(step);
      return;
    }

    if (inst) chunk.push(...emitFuncStepInstrumented(step, stepOptions, flow));
    else chunk.push(emitFuncStep(step));

    const setVarValue = setVarValueExpr(step, flow);
    if (setVarValue) {
      after.push(emitSetVarByDataframeName(setVarValue));
      // A SetVar doubles as a script output — SetVar and Value Output compile
      // to the same thing.
      const out = setVarAsOutput(step, flow);
      if (out) after.push(`${out.name} = ${setVarValue};`);
    }

    after.push(...emitDetectSemanticTypes(step, flow));
    stash(step);
  };

  steps.forEach((step, index) => {
    chunk = [];
    after = [];
    const stepOptions: StepEmitOptions = {
      ...options,
      stepTitle: flow.getNodeById(step.nodeId)?.label ?? step.nodeId,
      breakLabel: inst && options?.haltOnError === false ? `__ff_s${index}` : undefined,
    };
    emitStep(step, stepOptions);
    // A step with no code of its own (a Breakpoint outside Debug) still passes a failure on to what follows it.
    if (inst) lines.push(...guardStep(step, chunk, after, depsOf(step.nodeId), stepOptions));
    else lines.push(...chunk, ...after);
  });

  if (inst) {
    lines.push(`__ff_emit('run-complete', '', {success: Object.keys(__ff_failed).length === 0});`);
    // Statements between instrumented blocks run outside any per-step try/catch
    // — if one throws, the controller must still see the run end. The trailing
    // emit is a no-op when the run already reported (see __ff_done).
    return [
      ...lines.slice(0, bodyStart),
      'try {',
      ...lines.slice(bodyStart),
      '} finally {',
      `  __ff_emit('run-complete', '', {success: false});`,
      '}',
    ].join('\n');
  }

  return lines.join('\n');
}

/** Per-step emission context: the step's title for messages and, when the run continues past a failure, the
 *  label of the step's guarded block that its `catch` breaks out of. */
type StepEmitOptions = EmitOptions & {stepTitle?: string; breakLabel?: string};

const HOISTED_DECL = /^let [A-Za-z_$][\w$]*;$/;

/** Wraps a step's lines in `if (__ff_ready(...)) {...}`: declarations stay in body scope (later steps read
 *  them), the rest runs only when no step it depends on failed and the run was not stopped. `after` runs once
 *  the step succeeded; a failure there fails the step. */
function guardStep(step: CompiledStep, chunk: string[], after: string[], deps: string[],
  options: StepEmitOptions): string[] {
  const decls = chunk.filter((l) => HOISTED_DECL.test(l));
  const body = chunk.filter((l) => !HOISTED_DECL.test(l));
  const label = options.breakLabel ? `${options.breakLabel}: ` : '';
  const ready = `__ff_ready(${JSON.stringify(step.nodeId)}, ${JSON.stringify(deps)})`;
  const lines = [...decls, `${label}if (${ready}) {`, ...body];
  if (after.length > 0)
    lines.push('try {', ...after.map((l) => `  ${l}`), ...catchLines(step, options));
  lines.push('}');
  return lines;
}

/** A step's `catch`: report the failure; then end the run, or (continuing) leave the step's guarded block so
 *  nothing after its `try` runs. */
function catchLines(step: CompiledStep, options: StepEmitOptions): string[] {
  const lines = ['} catch (__ff_err) {',
    `  __ff_fail(${JSON.stringify(step.nodeId)}, ${JSON.stringify(options.stepTitle ?? step.nodeId)}, __ff_err);`];
  if (options.breakLabel)
    lines.push(`  break ${options.breakLabel};`);
  else if (options.haltOnError !== false) {
    lines.push(`  __ff_emit('run-complete', '', {success: false});`);
    lines.push('  throw __ff_err;');
  }
  lines.push('}');
  return lines;
}

/** The annotation-header block: name / description / language / tags plus
 *  `//input:` / `//output:` lines (dataframe inputs first). */
function buildHeaderLines(
  steps: CompiledStep[], flow: FlowEditor, settings: ScriptSettings, language: string,
): string[] {
  const lines: string[] = [];
  lines.push(`//name: ${settings.name}`);
  if (settings.description) lines.push(`//description: ${settings.description}`);
  lines.push(`//language: ${language}`);
  if (settings.tags.length > 0) lines.push(`//tags: ${settings.tags.join(', ')}`);

  const inputSteps = steps.filter((s) => s.nodeType === 'input');
  inputSteps.sort((a, b) => {
    const aIsTable = (flow.getNodeById(a.nodeId)?.dgOutputType) === 'dataframe';
    const bIsTable = (flow.getNodeById(b.nodeId)?.dgOutputType) === 'dataframe';
    return aIsTable === bIsTable ? 0 : aIsTable ? -1 : 1;
  });
  for (const step of inputSteps) {
    const node = flow.getNodeById(step.nodeId);
    if (!node) continue;
    const line = buildInputLine(step, node);
    if (line) lines.push(line);
  }

  const emittedOutputs = new Set<string>();
  // Strip order, not topological order — the user drags the output chips to
  // say which output comes first, and the script signature follows.
  // An output fed by nothing is never assigned, so declaring it would fail the run with a ReferenceError.
  const outputSteps = steps.filter((s) => s.nodeType === 'output' && outputValueExpr(s) != null)
    .sort((a, b) => outputOrderRank(a) - outputOrderRank(b));
  for (const step of outputSteps) {
    const node = flow.getNodeById(step.nodeId);
    if (!node) continue;
    lines.push(buildOutputLine(step, node));
    emittedOutputs.add(String(step.properties['paramName']));
  }
  // SetVar nodes double as outputs — same `//output:` contract as a Value Output.
  for (const step of steps) {
    if (step.nodeType !== 'func') continue;
    const out = setVarAsOutput(step, flow);
    if (!out || emittedOutputs.has(out.name)) continue;
    emittedOutputs.add(out.name);
    lines.push(`//output: ${out.type} ${out.name}`);
  }
  return lines;
}

/** Header-only emission — the `.flow` entity body's payload after the header
 *  is the flow JSON document, not JS. */
export function emitHeaderLines(flow: FlowEditor, settings: ScriptSettings, language: string): string[] {
  return buildHeaderLines(compileGraph(flow), flow, settings, language);
}

/** `__ff_stash('<nodeId>', {<outputKey>: <valueExpr>, ...})` — keyed by output
 *  socket key so a re-run can look up exactly what a downstream connection reads. */
function stashLine(step: CompiledStep, node: FlowNode | undefined): string | null {
  const entries: string[] = [];
  for (const [key, varName] of step.outputs)
    entries.push(`${JSON.stringify(key)}: ${varName}`);
  if (node) {
    for (const key of Object.keys(node.outputs)) {
      if (isExecKey(key) || !key.endsWith(PASSTHROUGH_SUFFIX)) continue;
      const inName = key.slice(0, -PASSTHROUGH_SUFFIX.length);
      const inExpr = step.inputs.get(inName);
      if (inExpr && inExpr !== 'undefined') entries.push(`${JSON.stringify(key)}: ${inExpr}`);
    }
  }
  if (node && isLinkTablesNode(node)) entries.push(`${JSON.stringify(LINK_STASH_KEY)}: ${step.variableName}`);
  if (entries.length === 0) return null;
  return `__ff_stash(${JSON.stringify(step.nodeId)}, {${entries.join(', ')}});`;
}

function buildInputLine(step: CompiledStep, node: FlowNode): string | null {
  const paramName = String(step.properties['paramName']);
  const outputType = node.dgOutputType ?? 'dynamic';

  let line = `//input: ${outputType} ${paramName}`;
  const qualifiers: string[] = [];

  // A configured table name / file path / JSON blob is not a valid script
  // default literal — those feed the prepared call at run time instead.
  const defaultVal = headerDefault(step.properties['defaultValue'], outputType);
  // Nor is a list: the platform reads no list default from a header.
  if (defaultVal !== undefined && defaultVal !== '' && defaultVal !== null && !Array.isArray(defaultVal) &&
      !NON_HEADER_DEFAULT_TYPES.has(outputType) && headerSafeDefault(defaultVal))
    line = `//input: ${outputType} ${paramName} = ${formatHeaderDefault(defaultVal, outputType)}`;

  if (step.properties['typeFilter']) qualifiers.push(`type: ${step.properties['typeFilter']}`);
  if (step.properties['semTypeFilter']) qualifiers.push(`semType: ${step.properties['semTypeFilter']}`);
  if (step.properties['semType']) qualifiers.push(`semType: ${step.properties['semType']}`);
  if (step.properties['nullable'] === true) qualifiers.push('nullable: true');
  if (step.properties['caption']) qualifiers.push(`caption: ${step.properties['caption']}`);
  if (step.properties['choices']) {
    const rawChoices = String(step.properties['choices']);
    // A function reference is spelled with the function's real name, as the run dialog resolves it; one that
    // resolves to nothing, has several arguments or is a query can't be (the platform splits choices on
    // commas) — the value editors still resolve those live.
    if (isChoicesRefString(rawChoices)) {
      const ref = headerChoicesRef(rawChoices);
      if (ref) qualifiers.push(`choices: ${ref}`);
    } else {
      const items = literalChoiceItems(rawChoices);
      if (items.length > 0) qualifiers.push(`choices: [${items.map((s) => `"${s}"`).join(', ')}]`);
    }
  }
  // Function references, spelled with the function's real name; one that resolves to nothing stays out.
  for (const key of ['suggestions', 'inputEditor']) {
    const func = funcByRef(String(step.properties[key] ?? ''));
    if (func) qualifiers.push(`${key}: ${func.nqName}`);
  }
  if (step.properties['min'] !== undefined && step.properties['min'] !== '')
    qualifiers.push(`min: ${step.properties['min']}`);
  if (step.properties['max'] !== undefined && step.properties['max'] !== '')
    qualifiers.push(`max: ${step.properties['max']}`);
  if (step.properties['showSlider'] === true) qualifiers.push('showSlider: true');

  if (qualifiers.length > 0) line += ` {${qualifiers.join('; ')}}`;
  if (node.description) line += ` [${node.description}]`;
  return line;
}

/** The expression an Output step assigns, or null when nothing feeds it. */
function outputValueExpr(step: CompiledStep): string | null {
  const inputKey = Array.from(step.inputs.keys())[0] ?? 'value';
  const expr = step.inputs.get(inputKey) ?? 'undefined';
  return expr === 'undefined' ? null : expr;
}

function buildOutputLine(step: CompiledStep, node: FlowNode): string {
  const paramName = String(step.properties['paramName']);
  const outputType = (step.properties['outputType'] as string | undefined)
    ?? node.dgOutputType ?? 'dynamic';
  return `//output: ${outputType} ${paramName}`;
}

/** The named-argument literal for the `grok.functions.call` — a wrapper's
 *  reshaped arguments (`callInputs`) when present, else the node's inputs. */
function funcCallParamsStr(step: CompiledStep): string {
  const params: string[] = [];
  for (const [name, expr] of step.callInputs ?? step.inputs) params.push(`${name}: ${expr}`);
  return params.length > 0 ? `{${params.join(', ')}}` : '{}';
}

function emitFuncStep(step: CompiledStep): string {
  return `let ${step.variableName} = await grok.functions.call('${step.funcName}', ${funcCallParamsStr(step)});`;
}

// eslint-disable-next-line complexity
function emitUtilityStep(step: CompiledStep): string | null {
  switch (step.funcName) {
  case 'Select Column': {
    const t = step.inputs.get('table') ?? 'undefined';
    const n = String(step.properties['columnName'] ?? '');
    return `let ${step.variableName} = ${t}.col(${JSON.stringify(n)});`;
  }
  case 'Select Columns': {
    const t = step.inputs.get('table') ?? 'undefined';
    const names = String(step.properties['columnNames'] ?? '').split(',').map((s) => s.trim()).filter(Boolean);
    const exprs = names.map((n) => `${t}.col(${JSON.stringify(n)})`).join(', ');
    return `let ${step.variableName} = [${exprs}];`;
  }
  case 'Select Table': {
    // Try the exact name, a no-spaces variant, and a lower-camel variant, each
    // as a shell table then a context variable — first non-null wins.
    const raw = String(step.properties['tableName'] ?? '');
    const noSpaces = raw.replace(/ /g, '');
    const lowerFirst = noSpaces.charAt(0).toLowerCase() + noSpaces.slice(1);
    const names = Array.from(new Set([raw, noSpaces, lowerFirst]));
    const expr = names.map((n) => {
      const q = JSON.stringify(n);
      return `grok.shell.table(${q}) ?? grok.shell.getVar(${q})`;
    }).join(' ?? ');
    // Fail fast with the table name — a null table would surface as a cryptic
    // downstream error far from the node that caused it.
    const message = JSON.stringify(`Select Table: no open table or variable named "${raw}"`);
    return `let ${step.variableName} = ${expr};\n` +
      `if (${step.variableName} == null) throw new Error(${message});`;
  }
  case 'Add Table View': {
    const t = step.inputs.get('table') ?? 'undefined';
    return `let ${step.variableName} = grok.shell.addTableView(${t});`;
  }
  case 'Log': {
    const v = step.inputs.get('value') ?? 'undefined';
    const label = String(step.properties['label'] ?? '');
    return label ? `console.log(${JSON.stringify(label + ':')}, ${v});` : `console.log(${v});`;
  }
  case 'Info': {
    const m = step.inputs.get('message') ?? '\'\'';
    return `grok.shell.info(${m});`;
  }
  case 'Warning': {
    const m = step.inputs.get('message') ?? '\'\'';
    return `grok.shell.warning(${m});`;
  }
  case 'ToString': {
    const v = step.inputs.get('value') ?? 'undefined';
    return `let ${step.variableName} = (${v}).toString();`;
  }
  case 'To Semantic Value': {
    const v = step.inputs.get('value') ?? 'undefined';
    const semType = String(step.properties['semType'] ?? 'Molecule');
    return `let ${step.variableName} = DG.SemanticValue.fromValueType(${v}, ${JSON.stringify(semType)});`;
  }
  case 'String':
    return `let ${step.variableName} = ${JSON.stringify(String(step.properties['value'] ?? ''))};`;
  case 'Int':
    return `let ${step.variableName} = ${Math.round(Number(step.properties['value'] ?? 0))};`;
  case 'Double':
    return `let ${step.variableName} = ${Number(step.properties['value'] ?? 0)};`;
  case 'Boolean':
    return `let ${step.variableName} = ${step.properties['value'] ? 'true' : 'false'};`;
  case 'List': {
    const raw = String(step.properties['value'] ?? '');
    const items = raw.split(',').map((s) => s.trim()).filter(Boolean);
    return `let ${step.variableName} = [${items.map((s) => JSON.stringify(s)).join(', ')}];`;
  }
  case 'Equals (==)': {
    const a = step.inputs.get('a') ?? 'undefined'; const b = step.inputs.get('b') ?? 'undefined';
    return `let ${step.variableName} = (${a}) == (${b});`;
  }
  case 'Not Equals (!=)': {
    const a = step.inputs.get('a') ?? 'undefined'; const b = step.inputs.get('b') ?? 'undefined';
    return `let ${step.variableName} = (${a}) != (${b});`;
  }
  case 'Greater Than (>)': {
    const a = step.inputs.get('a') ?? 'undefined'; const b = step.inputs.get('b') ?? 'undefined';
    return `let ${step.variableName} = (${a}) > (${b});`;
  }
  case 'Greater Or Equal (>=)': {
    const a = step.inputs.get('a') ?? 'undefined'; const b = step.inputs.get('b') ?? 'undefined';
    return `let ${step.variableName} = (${a}) >= (${b});`;
  }
  case 'Less Than (<)': {
    const a = step.inputs.get('a') ?? 'undefined'; const b = step.inputs.get('b') ?? 'undefined';
    return `let ${step.variableName} = (${a}) < (${b});`;
  }
  case 'Less Or Equal (<=)': {
    const a = step.inputs.get('a') ?? 'undefined'; const b = step.inputs.get('b') ?? 'undefined';
    return `let ${step.variableName} = (${a}) <= (${b});`;
  }
  case 'Contains': {
    const t = step.inputs.get('text') ?? '\'\''; const s = step.inputs.get('substring') ?? '\'\'';
    return `let ${step.variableName} = (${t}).includes(${s});`;
  }
  case 'Starts With': {
    const t = step.inputs.get('text') ?? '\'\''; const p = step.inputs.get('prefix') ?? '\'\'';
    return `let ${step.variableName} = (${t}).startsWith(${p});`;
  }
  case 'Ends With': {
    const t = step.inputs.get('text') ?? '\'\''; const s = step.inputs.get('suffix') ?? '\'\'';
    return `let ${step.variableName} = (${t}).endsWith(${s});`;
  }
  case 'Is Null': {
    const v = step.inputs.get('value') ?? 'undefined';
    return `let ${step.variableName} = (${v}) == null;`;
  }
  case 'FromJSON': {
    const j = step.inputs.get('json') ?? '\'{}\'';
    return `let ${step.variableName} = JSON.parse(${j});`;
  }
  case 'ToJSON': {
    const v = step.inputs.get('value') ?? 'undefined';
    return `let ${step.variableName} = JSON.stringify(${v});`;
  }
  case MISSING_STEP_KIND: {
    // Editor runs never get here (the step is unready); a headless run must fail, not run without the step.
    const message = `"${step.properties['stepTitle']}" calls ${step.properties['missingFunc']}, which is not ` +
      'available on this server: install the package that provides it, or replace the step';
    return `throw new Error(${JSON.stringify(message)});`;
  }
  default:
    return `// Unknown utility: ${step.funcName}`;
  }
}

/** Non-empty look options for `setOptions` — drops typed-then-cleared blanks
 *  and any leftover `#type` tag. */
function cleanViewerLook(look: unknown): Record<string, unknown> {
  const out: Record<string, unknown> = {};
  if (look && typeof look === 'object') {
    for (const [k, v] of Object.entries(look as Record<string, unknown>)) {
      if (k === '#type') continue;
      if (v === '' || v === null || v === undefined) continue;
      out[k] = v;
    }
  }
  return out;
}

/** The `setOptions(...)` object literal for a viewer step — a connected column
 *  wins over the stored look value. */
function buildViewerOptions(step: CompiledStep): string {
  const specs = (step.properties['viewerOptionSpecs'] as Array<{key: string; kind: string}> | undefined) ?? [];
  const entries: string[] = [];
  const connected = new Set<string>();
  for (const s of specs) {
    if (s.kind !== 'column') continue;
    const expr = step.inputs.get(s.key);
    if (expr && expr !== 'undefined') {
      entries.push(`${JSON.stringify(s.key)}: (${expr}).name`);
      connected.add(s.key);
    }
  }
  for (const [k, val] of Object.entries(cleanViewerLook(step.properties['viewerLook']))) {
    if (connected.has(k)) continue;
    entries.push(`${JSON.stringify(k)}: ${JSON.stringify(val)}`);
  }
  return entries.length ? `{${entries.join(', ')}}` : '';
}

/** `let v = await <table>.plot.fromType('<Type>', {});` plus `v.setOptions(...)`. */
function emitViewerStep(step: CompiledStep, inst: boolean, options?: StepEmitOptions): string[] {
  const tableExpr = step.inputs.get('table');
  if (!tableExpr || tableExpr === 'undefined') return [];
  const type = String(step.properties['viewerType']);
  const optsLiteral = buildViewerOptions(step);
  const v = step.variableName;
  const create = `await ${tableExpr}.plot.fromType(${JSON.stringify(type)}, {})`;
  const setOpts = optsLiteral ? `${v}.setOptions(${optsLiteral});` : '';

  if (!inst) {
    const lines = [`let ${v} = ${create};`];
    if (setOpts) lines.push(setOpts);
    return lines;
  }

  const lines = [`__ff_emit('node-start', '${step.nodeId}');`, `let ${v};`, 'try {'];
  lines.push(`  ${v} = ${create};`);
  if (setOpts) lines.push(`  ${setOpts}`);
  // Slot-keyed like every other summary.
  const outKey = Array.from(step.outputs.entries()).find(([, varName]) => varName === v)?.[0] ?? v;
  lines.push(`  __ff_emit('node-complete', '${step.nodeId}', ` +
    `{outputs:{${JSON.stringify(outKey)}: __ff_summarize(${v}, 'viewer')}});`);
  lines.push(...catchLines(step, options ?? {}));
  return lines;
}

function emitPreamble(runId: string): string[] {
  return [
    `const __ff_runId = '${runId}';`,
    `const __ff_ch = 'funcflow.exec.' + __ff_runId;`,
    'function __ff_summarize(v, declaredType) {',
    '  if (v == null) return {type:\'null\', value:null};',
    '  if (v.rowCount !== undefined && v.columns !== undefined)',
    // The table itself, not a copy: every later step works on its own snapshot (`__ff_clone`), so it stays
    // this node's state, and its preview, an output tab and a link made in the flow all share the instance.
    '    return {type:\'dataframe\', rows:v.rowCount, cols:v.columns.length,',
    '      colNames:v.columns.names(), clone:v};',
    '  if (v.length !== undefined && v.name !== undefined && v.toList) {',
    // A one-column DataFrame from a clone, so a later in-place mutation of the
    // source table can't change it.
    '    var __ff_cdf = null;',
    '    try { __ff_cdf = DG.DataFrame.fromColumns([v.clone()]); } catch (e) {}',
    '    return {type:\'column\', name:v.name, length:v.length, sample:v.toList().slice(0,5), clone:__ff_cdf};',
    '  }',
    '  if (declaredType === \'graphics\' && typeof v === \'string\')',
    '    return {type:\'graphics\', value:v};',
    // The run is in the same tab, so the event carries the live Viewer/Widget
    // by reference and the panel can mount `.root` directly.
    '  if (v.root != null && typeof Element !== \'undefined\' && v.root instanceof Element)',
    '    return {type: declaredType === \'viewer\' ? \'viewer\' : \'widget\', value:v};',
    '  if (typeof v === \'object\') return {type:\'object\', str:String(v).slice(0,200)};',
    '  return {type:\'primitive\', value:v};',
    '}',
    // If the produced column is (by instance) one of `inputTable`'s columns —
    // the in-place idiom — capture a clone of the whole table plus the column
    // name, so the preview shows the column IN its table.
    'function __ff_col_summary(col, inputTable, declaredType) {',
    '  var base = __ff_summarize(col, declaredType);',
    '  if (base != null && base.type === \'column\' && inputTable != null &&',
    '      inputTable.columns !== undefined && inputTable.rowCount !== undefined) {',
    '    var owned = false;',
    '    try {',
    '      var __ff_cols = inputTable.columns.toList();',
    '      for (var __ff_i = 0; __ff_i < __ff_cols.length; __ff_i++) {',
    // Each `.toList()`/`.col()` call wraps the column in a fresh JS object, so
    // `===` on the wrappers can be false for the same column — compare `.dart`.
    '        var __ff_c = __ff_cols[__ff_i];',
    '        if (__ff_c === col || (__ff_c.dart != null && __ff_c.dart === col.dart)) { owned = true; break; }',
    '      }',
    '    } catch (e) {}',
    '    if (owned) {',
    '      try { base.tableClone = inputTable.clone(); base.scrollToColumn = col.name; } catch (e) {}',
    '    }',
    '  }',
    '  return base;',
    '}',
    // Steps that failed or were skipped, each mapped to the failed step that caused it.
    'var __ff_failed = {};',
    // The text of whatever a step threw: platform failures arrive as raw strings or Dart exceptions, not Errors.
    'function __ff_errText(e) {',
    '  if (e == null) return \'Unknown error\';',
    '  if (typeof e === \'string\') return e;',
    '  if (typeof e.message === \'string\' && e.message !== \'\') return e.message;',
    '  try { var s = String(e); if (s && s !== \'[object Object]\') return s; } catch (x) {}',
    '  try { return JSON.stringify(e); } catch (x) { return \'Unknown error\'; }',
    '}',
    'function __ff_fail(id, title, e) {',
    '  __ff_failed[id] = id;',
    '  console.error(\'Flow: step "\' + title + \'" failed: \' + __ff_errText(e), e);',
    '  __ff_emit(\'node-error\', id, {error: __ff_errText(e),',
    '    stack: e != null && typeof e.stack === \'string\' ? e.stack : undefined});',
    '}',
    // False (and reported as skipped) when a step it depends on failed; a stopped run ends here.
    'function __ff_ready(id, deps) {',
    '  if (globalThis.__ffAbortedRuns && globalThis.__ffAbortedRuns.has(__ff_runId))',
    '    throw new Error(\'Flow run stopped\');',
    '  for (var i = 0; i < deps.length; i++) {',
    '    var cause = __ff_failed[deps[i]];',
    '    if (cause !== undefined) {',
    '      __ff_failed[id] = cause;',
    '      __ff_emit(\'node-skipped\', id, {cause: cause});',
    '      return false;',
    '    }',
    '  }',
    '  return true;',
    '}',
    // run-complete is emitted at most once — the body's finally emits a failure
    // one as a safety net.
    'var __ff_done = false;',
    'function __ff_emit(type, nodeId, data) {',
    '  if (type === \'run-complete\') {',
    '    if (__ff_done) return;',
    '    __ff_done = true;',
    '  }',
    '  grok.events.fireCustomEvent(__ff_ch, Object.assign({type, nodeId, timestamp:Date.now()}, data||{}));',
    '}',
    // Dims-only table summary for pass-through wires — no full clone.
    'function __ff_dims(v) {',
    '  return (v != null && v.rowCount !== undefined && v.columns !== undefined) ?',
    '    {type:\'dataframe\', rows:v.rowCount, cols:v.columns.length} : null;',
    '}',
    // Column names of a column list (or of names already), for `grok.data.linkTables`.
    'function __ff_names(v) {',
    '  var items = v == null ? [] : Array.isArray(v) ? v : (typeof v.toList === \'function\' ? v.toList() : [v]);',
    '  return items.map(function (c) { return c != null && c.name !== undefined ? c.name : String(c); });',
    '}',
    // Snapshot a dataframe crossing into a step — a func step works on its own
    // copy so in-place transformations never mutate the upstream captured value.
    'function __ff_clone(v) {',
    '  return (v != null && v.rowCount !== undefined && v.columns !== undefined &&',
    '    typeof v.clone === \'function\') ? v.clone() : v;',
    '}',
    // Live-value registry on the tab global. An abandoned run must not keep
    // writing: its late stashes would overwrite the current run's values.
    '  function __ff_stash(nodeId, map) {',
    '    if (globalThis.__ffAbortedRuns && globalThis.__ffAbortedRuns.has(__ff_runId)) return;',
    '    (globalThis.__ffFlowLive = globalThis.__ffFlowLive || {})[nodeId] = map;',
    '  }',
    '  function _ffLive(nodeId, key) {',
    '    var vals = globalThis.__ffFlowLive && globalThis.__ffFlowLive[nodeId];',
    '    if (!vals || !(key in vals))',
    '      throw new Error(\'Flow: no captured value for \' + nodeId + \':\' + key + \' — run the flow first.\');',
    '    return vals[key];',
    '  }',
    `__ff_emit('run-start', '');`,
    '',
  ];
}

function wrapInstrumented(
  codeLine: string, step: CompiledStep, options: StepEmitOptions,
  extra?: {outputExpr?: string; declaredType?: string},
): string[] {
  const lines: string[] = [];
  lines.push(`__ff_emit('node-start', '${step.nodeId}');`);

  let bodyLine = codeLine;
  const letMatch = codeLine.match(/^let\s+(\w+)\s*=/);
  if (letMatch) {
    lines.push(`let ${letMatch[1]};`);
    bodyLine = codeLine.replace(/^let\s+/, '');
  }

  lines.push('try {');
  lines.push(`  ${bodyLine}`);
  if (extra?.outputExpr) {
    const typeArg = extra.declaredType ? `, '${extra.declaredType}'` : '';
    // Key the summary by the output SLOT key, not the variable name — that's
    // what the edge-count and port-preview lookups use.
    const slotKey = Array.from(step.outputs.entries())
      .find(([, varName]) => varName === extra.outputExpr)?.[0] ?? extra.outputExpr;
    lines.push(`  __ff_emit('node-complete', '${step.nodeId}', ` +
      `{outputs:{${JSON.stringify(slotKey)}: __ff_summarize(${extra.outputExpr}${typeArg})}});`);
  } else lines.push(`  __ff_emit('node-complete', '${step.nodeId}');`);
  lines.push(...catchLines(step, options));
  return lines;
}

/** The step's single connected dataframe input expression, or null when it has
 *  zero or more than one. */
function singleDataframeInputExpr(step: CompiledStep, node: FlowNode | undefined): string | null {
  if (!node) return null;
  const exprs: string[] = [];
  for (const [key, input] of Object.entries(node.inputs) as Array<[string, {socket: {dgType: string}} | undefined]>) {
    if (input?.socket.dgType !== 'dataframe') continue;
    const expr = step.inputs.get(key);
    if (expr && expr !== 'undefined') exprs.push(expr);
  }
  return exprs.length === 1 ? exprs[0] : null;
}

/** The live-registry key a link node's link is kept under; the controller removes it when the node makes a new one. */
export const LINK_STASH_KEY = '__link';

export function isLinkTablesNode(node: FlowNode): boolean {
  try {
    return node.dgFunc?.nqName.toLowerCase() === 'core:linktables';
  } catch {
    return false;
  }
}

/** A flow run links through `grok.data.linkTables`, which hands the link back (core's LinkTables function
 *  doesn't), so that the node's next run can remove it; a server without it returns nothing. */
function linkTablesCall(step: CompiledStep): string {
  const arg = (name: string): string => (step.callInputs ?? step.inputs).get(name) ?? 'undefined';
  return `grok.data.linkTables(${arg('table1')}, ${arg('table2')}, __ff_names(${arg('keys1')}), ` +
    `__ff_names(${arg('keys2')}), [${arg('linkType')}], ` +
    `{filterAllOnNoRowsSelected: ${arg('filterAllOnNoRowsSelected')} === true})`;
}

function emitFuncStepInstrumented(step: CompiledStep, options: StepEmitOptions, flow: FlowEditor): string[] {
  const paramsStr = funcCallParamsStr(step);

  const lines: string[] = [];
  lines.push(`__ff_emit('node-start', '${step.nodeId}');`);
  lines.push(`let ${step.variableName};`);
  // Snapshots: declared in body scope, assigned inside try (a `_ffLive` source
  // can throw — that must surface as THIS node's error).
  const snapshots = Array.from(step.cloneInputs ?? []);
  for (const [snapVar] of snapshots) lines.push(`let ${snapVar};`);
  lines.push('try {');
  for (const [snapVar, srcExpr] of snapshots) lines.push(`  ${snapVar} = __ff_clone(${srcExpr});`);
  const node = flow.getNodeById(step.nodeId);
  if (node && isLinkTablesNode(node))
    lines.push(`  ${step.variableName} = ${linkTablesCall(step)};`);
  else
    lines.push(`  ${step.variableName} = await grok.functions.call('${step.funcName}', ${paramsStr});`);

  // Only with exactly one connected dataframe input is the in-place association
  // unambiguous; otherwise fall back to the plain column summary.
  const singleDfInput = singleDataframeInputExpr(step, node);
  const outputEntries: string[] = [];
  // Key each entry by the output *slot key* — a multi-output func's value
  // expression is `<var>.<name>`, not a valid object-literal key.
  for (const [key, outExpr] of step.outputs) {
    const slotType = (node?.outputs as Record<string, {socket: {dgType: string}} | undefined>)[key]?.socket.dgType;
    const typeArg = slotType ? `, '${slotType}'` : '';
    if (slotType === 'column' && singleDfInput)
      outputEntries.push(`${JSON.stringify(key)}: __ff_col_summary(${outExpr}, ${singleDfInput}${typeArg})`);
    else
      outputEntries.push(`${JSON.stringify(key)}: __ff_summarize(${outExpr}${typeArg})`);
  }

  // Dataframe pass-throughs: dims-only summaries keyed by the `__pt` slot key,
  // so wires leaving a pass-through port get their count label too.
  if (node) {
    for (const key of Object.keys(node.outputs)) {
      if (isExecKey(key) || !key.endsWith(PASSTHROUGH_SUFFIX)) continue;
      const slotType = (node.outputs as Record<string, {socket: {dgType: string}} | undefined>)[key]?.socket.dgType;
      if (slotType !== 'dataframe') continue;
      const inExpr = step.inputs.get(key.slice(0, -PASSTHROUGH_SUFFIX.length));
      if (inExpr && inExpr !== 'undefined')
        outputEntries.push(`${JSON.stringify(key)}: __ff_dims(${inExpr})`);
    }
  }

  // Capture the (possibly in-place-modified) tables threaded through dataframe
  // inputs, keyed `<input> (modified)` — real-output summaries miss a pure
  // in-place mutator and a node whose real output isn't a table (AddNewColumn).
  // Skipped when a real dataframe output already carries it.
  const hasDataframeOutput = Array.from(step.outputs.keys()).some((key) =>
    (node?.outputs as Record<string, {socket: {dgType: string}} | undefined>)[key]?.socket.dgType === 'dataframe');
  if (node && !hasDataframeOutput) {
    for (const [inKey, input] of Object.entries(node.inputs) as Array<[string, {socket: {dgType: string}} | undefined]>) {
      if (input?.socket.dgType !== 'dataframe') continue;
      const inputExpr = step.inputs.get(inKey);
      if (inputExpr && inputExpr !== 'undefined')
        outputEntries.push(`'${inKey} (modified)': __ff_summarize(${inputExpr}, 'dataframe')`);
    }
  }

  // SetVar produces no output — surface its `value` input (labeled by the
  // variable name) so clicking the node previews it like any other.
  if (node && node.dgFunc?.name?.toLowerCase() === 'setvar') {
    const valueExpr = step.inputs.get('value');
    if (valueExpr && valueExpr !== 'undefined') {
      const varLabel = JSON.stringify(String(node.inputValues['variableName'] ?? 'value'));
      const valueInput = (node.inputs as Record<string, {socket: {dgType: string}} | undefined>)['value'];
      const slotType = valueInput?.socket.dgType;
      const typeArg = slotType && slotType !== 'dynamic' ? `, '${slotType}'` : '';
      outputEntries.push(`${varLabel}: __ff_summarize(${valueExpr}${typeArg})`);
    }
  }

  const outputsObj = outputEntries.length > 0 ? `{${outputEntries.join(', ')}}` : '{}';
  lines.push(`  __ff_emit('node-complete', '${step.nodeId}', {outputs: ${outputsObj}});`);
  lines.push(...catchLines(step, options));
  return lines;
}

/** The `value` input expression of a SetVar func step, or null. */
function setVarValueExpr(step: CompiledStep, flow: FlowEditor): string | null {
  const node = flow.getNodeById(step.nodeId);
  if (!node || !isSetVarNode(node)) return null;
  const valueExpr = step.inputs.get('value');
  if (!valueExpr || valueExpr === 'undefined') return null;
  return valueExpr;
}

const IDENTIFIER_RE = /^[A-Za-z_$][A-Za-z0-9_$]*$/;

/** The `//output:` contract a SetVar node contributes (SetVar and Value Output
 *  compile to the same thing); null when its name or value can't be one. */
function setVarAsOutput(step: CompiledStep, flow: FlowEditor): {name: string; type: string} | null {
  const node = flow.getNodeById(step.nodeId);
  if (!node || !isSetVarNode(node)) return null;
  const name = String(step.inputValues['variableName'] ?? '').trim();
  if (!IDENTIFIER_RE.test(name) || isReservedName(name)) return null;
  const src = flow.getInputSource(step.nodeId, 'value');
  if (!src) return null;
  const dgType = (src.node.outputs as Record<string, {socket: {dgType: string}} | undefined>)[src.outputKey]
    ?.socket.dgType;
  return {name, type: dgType && dgType !== 'dynamic' && dgType !== 'object' ? dgType : 'dynamic'};
}

/** Register a dataframe value also under its runtime `.name`, so name-based
 *  GetVars resolve. The `instanceof` check is at runtime because the value slot
 *  is often `dynamic` even when it carries a dataframe. */
function emitSetVarByDataframeName(valueExpr: string): string {
  return `if (${valueExpr} instanceof DG.DataFrame) ` +
    `await grok.functions.call('SetVar', {variableName: ${valueExpr}.name, value: ${valueExpr}});`;
}

/** Semantic-type detection for each non-pass-through dataframe output. */
function emitDetectSemanticTypes(step: CompiledStep, flow: FlowEditor): string[] {
  const node = flow.getNodeById(step.nodeId);
  if (!node) return [];
  const lines: string[] = [];
  for (const [key, varName] of step.outputs) {
    if (key.endsWith(PASSTHROUGH_SUFFIX)) continue;
    const slotType = (node.outputs as Record<string, {socket: {dgType: string}} | undefined>)[key]?.socket.dgType;
    if (slotType === 'dataframe')
      lines.push(`if (${varName} != null) await ${varName}.meta.detectSemanticTypes();`);
  }
  return lines;
}

/** Report an input step's completion with a slot-keyed value summary — it has
 *  no body statement (the `//input:` header declares the param in scope). */
function emitInputStepComplete(step: CompiledStep, flow: FlowEditor): string {
  const node = flow.getNodeById(step.nodeId);
  const entries: string[] = [];
  for (const [key, expr] of step.outputs) {
    if (isExecKey(key)) continue;
    const typeArg = node?.dgOutputType ? `, ${JSON.stringify(node.dgOutputType)}` : '';
    entries.push(`${JSON.stringify(key)}: __ff_summarize(${expr}${typeArg})`);
  }
  return `__ff_emit('node-complete', '${step.nodeId}', {outputs: {${entries.join(', ')}}});`;
}

function emitBreakpointCode(step: CompiledStep): string[] {
  return [
    `__ff_emit('breakpoint-hit', '${step.nodeId}');`,
    'await new Promise((resolve) => {',
    `  const sub = grok.events.onCustomEvent(__ff_ch + '.continue').subscribe(() => {`,
    '    sub.unsubscribe();',
    '    resolve();',
    '  });',
    '});',
    `__ff_emit('node-complete', '${step.nodeId}');`,
  ];
}

/** Whether a value can ride the `//input:` header as `= <default>`. The platform's
 *  ScriptParser (`_validateParamLine`) treats the span from the line's FIRST `{` to its
 *  LAST `}` as the options block — with no string-awareness or escaping — so a
 *  brace-carrying default (HELM: `PEPTIDE1{A.C}$$$$`) corrupts the whole line, eating
 *  the `{semType: …}` qualifiers and failing validation. Newlines (molfiles) have no
 *  unescape on the parse side either. Unsafe values simply stay out of the header —
 *  runs feed them through the configured-value channel regardless. */
/** A sketched molecule is stored as a molfile (it keeps the drawing), which spans lines no header can hold:
 *  the header gets the same molecule as SMILES, or no default when Chem can't convert it. */
function headerDefault(value: unknown, type: string): unknown {
  if (type !== 'string' || typeof value !== 'string' || !DG.chem.isMolBlock(value)) return value;
  try {
    return DG.chem.convert(value, DG.chem.Notation.MolBlock, DG.chem.Notation.Smiles) || undefined;
  } catch {
    return undefined;
  }
}

function headerSafeDefault(value: unknown): boolean {
  const s = String(value);
  return !s.includes('{') && !s.includes('}') && !s.includes('\n') && !s.includes('\r');
}

function formatHeaderDefault(value: unknown, type: string): string {
  switch (type) {
  case 'string':
    // A default containing a quote must not break the parsed `//input:` line.
    return JSON.stringify(String(value));
  case 'bool':
    return value ? 'true' : 'false';
  case 'int':
  case 'double':
  case 'num':
    return String(value);
  default:
    return String(value);
  }
}
