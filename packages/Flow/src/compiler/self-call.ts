/** A flow that calls itself — as its own step, or through flows it uses as steps — never finishes: every call
 *  starts another one. Found by following saved flows' bodies; flows are compared by entity id, not by name. */

import * as DG from 'datagrok-api/dg';
import {funcForNodeType, isWorkflowFunc} from '../rete/node-factory';
import {parseFlowBody} from '../serialization/flow-script-format';

function idOf(func: DG.Func): string | null {
  try {
    return func.id || null;
  } catch {
    return null;
  }
}

function nameOf(func: DG.Func): string {
  try {
    return func.friendlyName || func.name;
  } catch {
    return 'a flow';
  }
}

/** The flows each body uses as steps — resolved once per body text, however often the graph is validated
 *  (validation runs on every edit). */
const stepFlowsCache = new Map<string, DG.Func[]>();

/** The flows a saved flow uses as steps. */
function stepFlowsOf(flow: DG.Func): DG.Func[] {
  let body = '';
  try {
    body = (flow as DG.Script).script ?? '';
  } catch {/* no body on this proxy */}
  const cached = stepFlowsCache.get(body);
  if (cached) return cached;
  const result: DG.Func[] = [];
  try {
    for (const node of parseFlowBody(body).doc.nodes) {
      const func = funcForNodeType(node.typeName);
      if (func && isWorkflowFunc(func)) result.push(func);
    }
  } catch {/* not a flow body: no steps */}
  if (stepFlowsCache.size > 200) stepFlowsCache.clear();
  stepFlowsCache.set(body, result);
  return result;
}

/** The first call cycle reachable from `steps`: its flow names (`["A", "B", "A"]`) and the step it starts from.
 *  `self` is the flow these steps belong to, when it is saved: reaching it again is a cycle too. */
export function selfCallChain(steps: DG.Func[], self?: {id: string; name: string} | null):
  {chain: string[]; step: DG.Func} | null {
  const path: {id: string; name: string}[] = self ? [self] : [];
  const done = new Set<string>();
  const visit = (func: DG.Func): string[] | null => {
    const id = idOf(func);
    if (!id || done.has(id)) return null;
    const at = path.findIndex((p) => p.id === id);
    if (at >= 0) return [...path.slice(at).map((p) => p.name), nameOf(func)];
    path.push({id, name: nameOf(func)});
    for (const next of stepFlowsOf(func)) {
      const chain = visit(next);
      if (chain) return chain;
    }
    path.pop();
    done.add(id);
    return null;
  };
  for (const step of steps) {
    if (!isWorkflowFunc(step)) continue;
    const chain = visit(step);
    if (chain) return {chain, step};
  }
  return null;
}

/** The cycle a saved flow's own body leads into, or null — what a headless run checks before it starts. */
export function selfCallChainOfFlow(flow: DG.Func): string[] | null {
  const id = idOf(flow);
  return selfCallChain(stepFlowsOf(flow), id ? {id, name: nameOf(flow)} : null)?.chain ?? null;
}

export function chainText(chain: string[]): string {
  return chain.map((n) => `"${n}"`).join(' → ');
}

/** Check for problems / Run / a headless call: the flow already calls itself. */
export function selfCallMessage(chain: string[]): string {
  return `"${chain[0]}" calls itself (${chainText(chain)}), so a run would never end. ` +
    'A flow can\'t be its own step: remove that step.';
}
