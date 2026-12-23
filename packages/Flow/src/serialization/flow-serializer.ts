/** Saves and loads FuncFlow documents (the `.flow` JSON payload, v2). */

import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {FlowEditor} from '../rete/flow-editor';
import {createNode, createMissingStepNode, ensureFunctionsRegistered, resolveFuncNodeType} from '../rete/node-factory';
import {applyPropertyInputShape} from '../rete/nodes/input-nodes';
import {FlowSettings, FuncFlowDocument, FuncFlowConnection} from './flow-schema';
import {fileNameOf} from '../utils/naming';
import {getFuncDisplayName} from '../utils/dart-proxy-utils';

export function serializeFlow(flow: FlowEditor, settings: FlowSettings): FuncFlowDocument {
  const nodes = flow.getNodes().map((n): FuncFlowDocument['nodes'][number] => ({
    id: n.id,
    typeName: n.dgTypeName ?? '',
    label: n.label,
    description: n.description,
    collapsed: n.collapsed || undefined, // omit when false to keep saves tidy
    pos: {x: n.pos.x, y: n.pos.y},
    properties: {...n.properties},
    inputValues: {...n.inputValues},
  }));

  const connections: FuncFlowConnection[] = flow.getConnections().map((c) => ({
    id: c.id,
    source: c.source,
    sourceOutput: String(c.sourceOutput),
    target: c.target,
    targetInput: String(c.targetInput),
    waypoints: c.waypoints?.map((w) => ({x: w.x, y: w.y})),
  }));

  const annotations = flow.getAnnotations().map((a) => a.toDoc());
  const groups = flow.getGroups().map((g) => g.toDoc());

  let author = 'unknown';
  try {author = grok.shell.user?.login ?? 'unknown';} catch { /* no shell */ }

  return {
    version: '2.0',
    name: settings.scriptName,
    description: settings.scriptDescription,
    author,
    created: new Date().toISOString(),
    modified: new Date().toISOString(),
    nodes,
    connections,
    annotations,
    groups,
    metadata: {settings},
  };
}

/** What a load could not restore, for the user to hear about: steps whose function this server lacks (kept as
 *  placeholders) and wires whose port no longer exists (dropped). */
export interface FlowLoadReport {
  /** `several`: more than one function has the step's name, so none was picked. */
  missingSteps: {label: string; func: string; several?: boolean}[];
  droppedConnections: number;
}

/** "Missing Function Step" could not be loaded: … — null when everything loaded. */
export function loadReportMessage(report: FlowLoadReport): string | null {
  const parts: string[] = [];
  const steps = report.missingSteps;
  const why = (m: FlowLoadReport['missingSteps'][number]): string => m.several ?
    `several functions are named ${m.func}` : `${m.func} is not available on this server, or not shared with you`;
  if (steps.length === 1) {
    parts.push(`"${steps[0].label}" could not be loaded: ${why(steps[0])}. The step is kept in place with its ` +
      'wires — install the package that provides it (or ask for access), or replace the step.');
  } else if (steps.length > 1) {
    const list = steps.slice(0, 5).map((m) => `"${m.label}" (${why(m)})`).join(', ') +
      (steps.length > 5 ? ', …' : '');
    parts.push(`${steps.length} steps could not be loaded: ${list}. They are kept in place with their wires — ` +
      'install the packages that provide them (or ask for access), or replace the steps.');
  }
  const dropped = report.droppedConnections;
  if (dropped === 1)
    parts.push('1 connection could not be restored: the port it used no longer exists.');
  else if (dropped > 1)
    parts.push(`${dropped} connections could not be restored: the ports they used no longer exist.`);
  return parts.length > 0 ? parts.join(' ') : null;
}

/** Clears the editor first. A step whose function can't be found becomes a placeholder that keeps its wires;
 *  a wire whose port no longer exists is dropped. Both are reported. */
export async function deserializeFlow(doc: FuncFlowDocument, flow: FlowEditor): Promise<FlowLoadReport> {
  // DG-func factories exist only after catalog registration — no load path may race the view's deferred timer.
  ensureFunctionsRegistered();
  await flow.clear();

  // Old node id → new node id (Rete generates a fresh id on construction).
  const idMap = new Map<string, string>();

  const report: FlowLoadReport = {missingSteps: [], droppedConnections: 0};
  for (const docNode of doc.nodes) {
    let node = createNode(docNode.typeName);
    let several = false;
    if (!node) {
      const resolved = await resolveFuncNodeType(docNode.typeName);
      node = resolved.type ? createNode(resolved.type) : null;
      several = resolved.matches > 1;
    }
    if (!node) {
      node = createMissingStepNode(docNode, doc.connections);
      report.missingSteps.push({label: docNode.label, func: node.missingFunc ?? docNode.typeName,
        ...(several ? {several} : {})});
      console.warn(`Flow: "${docNode.label}" is a placeholder, its node type "${docNode.typeName}" is unknown`);
    }
    node.label = docNode.label;
    // An input node saved before a qualifier existed gets its default, so the panel offers it.
    node.properties = node.dgNodeType === 'input' ?
      {...node.properties, ...docNode.properties} : {...docNode.properties};
    node.inputValues = {...docNode.inputValues};
    // Open File was titled "Open File: <file>" before 1.0.3; the stamped title is the file name alone now.
    const path = String(node.inputValues['fullPath'] ?? '');
    if (node.dgFunc && node.dgFunc.name.toLowerCase() === 'openfile' && path !== '' &&
      node.label === `${getFuncDisplayName(node.dgFunc)}: ${fileNameOf(path)}`)
      node.label = fileNameOf(path);
    // Migration: older saves carried the per-node annotation in properties.description.
    node.description = docNode.description ?? String(docNode.properties?.description ?? '');
    delete (node.properties as Record<string, unknown>).description;
    node.collapsed = docNode.collapsed === true;
    // A Property Input's live shape (type, socket, qualifier keys) derives from its properties.
    applyPropertyInputShape(node);
    await flow.addNodeAt(node, docNode.pos?.x ?? 0, docNode.pos?.y ?? 0);
    idMap.set(docNode.id, node.id);
  }

  // A Property Input re-adopts on each wire unless it is still wired into the parameter it mimics: restore that wire
  // first, so the others don't make it mimic another one.
  const mimics = new Map(doc.nodes.map((n) => [n.id, String(n.properties?.['mimicParam'] ?? '')]));
  const mimicWire = (c: {source: string; targetInput: string}): boolean =>
    (mimics.get(c.source) ?? '') !== '' && mimics.get(c.source) === c.targetInput;
  const ordered = [...doc.connections.filter(mimicWire), ...doc.connections.filter((c) => !mimicWire(c))];
  for (const c of ordered) {
    const source = idMap.get(c.source);
    const target = idMap.get(c.target);
    if (!source || !target) continue;
    try {
      await flow.addConnectionByKeys(source, c.sourceOutput, target, c.targetInput);
    } catch (e) {
      // A slot key that no longer exists (renamed/removed func parameter) — skip the wire, keep loading.
      console.warn(`FuncFlow: skipped connection ${c.sourceOutput} → ${c.targetInput}: ${(e as Error).message}`);
      report.droppedConnections++;
      continue;
    }
    if (c.waypoints && c.waypoints.length > 0) {
      // Match by source/target/keys since the new connection has a fresh id.
      const newConn = flow.getConnections().find((nc) =>
        nc.source === source && nc.target === target &&
        String(nc.sourceOutput) === c.sourceOutput &&
        String(nc.targetInput) === c.targetInput,
      );
      if (newConn) newConn.waypoints = c.waypoints.map((w) => ({x: w.x, y: w.y}));
    }
  }

  if (doc.annotations) {
    for (const a of doc.annotations) flow.addAnnotation(a);
  }

  if (doc.groups) {
    for (const gd of doc.groups) {
      // Members resolve through idMap; a group whose nodes all vanished is dropped.
      const memberIds = gd.memberIds
        .map((mid) => idMap.get(mid))
        .filter((mid): mid is string => mid !== undefined);
      if (memberIds.length === 0) continue;
      flow.createGroup(memberIds, {
        title: gd.title,
        description: gd.description,
        minimized: gd.minimized,
        pos: gd.pos,
      });
    }
  }
  return report;
}

export function downloadFlow(doc: FuncFlowDocument): void {
  const json = JSON.stringify(doc, null, 2);
  DG.Utils.download(`${doc.name || 'flow'}.flow`, json, 'application/json');
}

/** Reads a `.flow` file: bare JSON or annotated script body. Inlined rather than
 *  reusing parseFlowBody — flow-script-format imports this module. */
export async function loadFlowFromFile(file: File): Promise<FuncFlowDocument> {
  const text = await file.text();
  const lines = text.split('\n');
  let i = 0;
  while (i < lines.length && (lines[i].trimStart().startsWith('//') || lines[i].trim() === ''))
    i++;
  const doc = JSON.parse(lines.slice(i).join('\n')) as FuncFlowDocument;
  if (doc.version !== '2.0')
    throw new Error(`Unsupported flow file version "${doc.version}"; expected 2.0`);
  return doc;
}

