/** A step whose function this server does not have (a flow from a server with another package, a renamed
 *  function). It keeps the step's place, wires and saved settings — saved back verbatim, so installing the
 *  package restores the step — and never runs: it is unready, so runs skip it and what depends on it. */

import {ClassicPreset} from 'rete';
import {FlowNode, isExecKey} from '../scheme';
import {getSocket} from '../sockets';
import {propertyNameToFriendly} from '../../utils/naming';
import type {FuncFlowConnection, FuncFlowNode} from '../../serialization/flow-schema';

/** The function a `DG Functions/<role>/[<pkg>:]<name>[#n]` type name refers to; a package-less function that
 *  collided with another one is typed `:<name>`. */
export function funcNameOfType(typeName: string): {pkg: string | null; name: string} | null {
  const m = /^DG Functions\/[^/]*\/(?:([^:/#]*):)?([^:/#]+)(?:#\d+)?$/.exec(typeName);
  return m ? {pkg: m[1] || null, name: m[2]} : null;
}

/** What a user can do about a missing step: the function may be in a package this server lacks, or a script or
 *  query that was deleted or is not shared with them. */
/** "Missing function: X" / "Missing viewer: X" — the card's line for a placeholder. */
export function missingStepLine(node: FlowNode): string {
  return `${node.dgTypeName?.startsWith('Viewers/') ? 'Missing viewer' : 'Missing function'}: ${node.missingFunc}`;
}

export function missingStepAdvice(func: string): string {
  return `${func} is not available on this server, or not shared with you, so this step can't run, and neither ` +
    'can the steps after it. Its settings and wires are kept: install the package that provides it (or ask for ' +
    'access) and reopen the flow, or replace the step.';
}

export class MissingStepNode extends FlowNode {
  constructor(docNode: FuncFlowNode, connections: FuncFlowConnection[]) {
    super(docNode.label);
    this.dgNodeType = 'utility';
    const ref = funcNameOfType(docNode.typeName);
    // `Viewers/Foo` is a viewer of a missing package: its name is Foo
    const other = docNode.typeName.startsWith('Viewers/') ? docNode.typeName.slice('Viewers/'.length) :
      docNode.typeName;
    this.missingFunc = ref ? (ref.pkg ? `${ref.pkg}:${ref.name}` : ref.name) : other;
    // Only the ports its wires use are known; `dynamic` accepts whatever they carry.
    // Run-order ports come from `addExecPorts`, as on every node.
    const ins = new Set(connections.filter((c) => c.target === docNode.id && !isExecKey(c.targetInput))
      .map((c) => c.targetInput));
    const outs = new Set(connections.filter((c) => c.source === docNode.id && !isExecKey(c.sourceOutput))
      .map((c) => c.sourceOutput));
    for (const key of ins)
      this.addInput(key, new ClassicPreset.Input(getSocket('dynamic'), propertyNameToFriendly(key)));
    for (const key of outs) {
      const label = key.endsWith('__pt') ?
        `${propertyNameToFriendly(key.slice(0, -4))} →` : propertyNameToFriendly(key);
      this.addOutput(key, new ClassicPreset.Output(getSocket('dynamic'), label));
    }
    this.extraValidator = (): string[] => [`${this.missingFunc}, which is not available on this server`];
  }
}
