/** Maps execution state to node visuals (`dgStatus` → `data-status` → CSS)
 *  and connection styling via `FlowEditor.setConnectionStatus`. */

import {FlowEditor} from '../rete/flow-editor';
import {FlowNode} from '../rete/scheme';
import {NodeExecStatus} from './execution-state';

interface FlowNodeWithStatus extends FlowNode {
  dgStatus?: NodeExecStatus;
}

/** Plain-language label shown under the node title. */
export function statusLabel(status: NodeExecStatus, detail?: string): string {
  switch (status) {
  case NodeExecStatus.running:   return 'Running…';
  case NodeExecStatus.completed: return detail ? `Done · ${detail}` : 'Done';
  case NodeExecStatus.errored:   return detail ? `Error — ${detail}` : 'Error';
  case NodeExecStatus.stale:     return 'Out of date';
  case NodeExecStatus.skipped: return detail ? `Skipped — "${detail}" failed` : 'Skipped';
  default:                       return '';
  }
}

/** Longest error a card tooltip shows; the Execution pane has the whole text. */
const TOOLTIP_ERROR_LIMIT = 600;

/** The tooltip of a failed step: the full message, capped so a server's stack dump can't cover the canvas. */
export function errorTooltip(message: string): string {
  const m = message.trim();
  if (m.length <= TOOLTIP_ERROR_LIMIT) return `Error: ${m}`;
  return `Error: ${m.slice(0, TOOLTIP_ERROR_LIMIT - 1)}…\n\n` +
    'Select the step to read the whole error in the Execution panel.';
}

/** The message's first sentence, capped to fit a node's one-line status. */
export function errorSummary(message: string | undefined): string {
  const first = String(message ?? '').split('\n')[0].split(/(?<=\.)\s/)[0].trim();
  return first.length > 120 ? first.slice(0, 117) + '…' : first;
}

/** Strip the platform's exception wrapper and map server-side file paths back
 *  to the user's `System:AppData/…` form. */
export function normalizeErrorMessage(message: string | undefined): string {
  let m = String(message ?? '').trim();
  const wrapper = /^Operation caused an exception\s*\(([\s\S]*)\)$/.exec(m);
  if (wrapper) m = wrapper[1].trim();
  // A JS Error thrown by a script arrives stringified ("Error: …"); the card already says it is an error.
  m = m.replace(/^(?:Uncaught\s+)?Error:\s*/, '');
  // A failed file read races into the d42 deserializer, whose parse error carries no path.
  if (/outside the bounds of the DataView/i.test(m))
    m = 'The server response was not a table — check the file path and that the file is a readable format';
  return m.replace(/['"]?(?:\/[^\s'"]+)+\/packages\/data\/([^\s'"]+)['"]?/g, 'System:AppData/$1');
}

export class ExecutionVisualizer {
  private flow: FlowEditor;
  private trackedNodes = new Set<string>();

  constructor(flow: FlowEditor) {
    this.flow = flow;
  }

  /** `tip` replaces the status line's tooltip (a failed step's full error). */
  highlightNode(nodeId: string, status: NodeExecStatus, detail?: string, tip?: string): void {
    const node = this.flow.getNodeById(nodeId) as FlowNodeWithStatus | undefined;
    if (!node) return;
    node.dgStatus = status;
    node.statusText = statusLabel(status, detail);
    node.statusTip = tip ?? '';
    this.trackedNodes.add(nodeId);
    void this.flow.updateNode(nodeId);
    this.propagateToConnections(nodeId, status);
  }

  private propagateToConnections(nodeId: string, status: NodeExecStatus): void {
    const incoming = this.flow.getConnections().filter((c) => c.target === nodeId);
    let connStatus: 'idle' | 'active' | 'completed' | 'errored' | 'stale';
    switch (status) {
    case NodeExecStatus.running:   connStatus = 'active'; break;
    case NodeExecStatus.completed: connStatus = 'completed'; break;
    case NodeExecStatus.errored:   connStatus = 'errored'; break;
    case NodeExecStatus.stale:
    case NodeExecStatus.skipped: connStatus = 'stale'; break;
    default:                       connStatus = 'idle';
    }
    for (const c of incoming) this.flow.setConnectionStatus(c.id, connStatus);
  }

  /** Completed nodes flip to stale but KEEP their status text — resetting to
   *  idle here made every card flash blank between runs. */
  beginRun(): void {
    for (const id of this.trackedNodes) {
      const node = this.flow.getNodeById(id) as FlowNodeWithStatus | undefined;
      if (!node) continue;
      // A skip belonged to the previous run's failure; this run decides again.
      if (node.dgStatus === NodeExecStatus.skipped) {
        node.dgStatus = NodeExecStatus.idle;
        node.statusText = '';
        node.statusTip = '';
        void this.flow.updateNode(id);
        continue;
      }
      if (node.dgStatus !== NodeExecStatus.completed) continue;
      node.dgStatus = NodeExecStatus.stale;
      void this.flow.updateNode(id);
    }
    this.flow.resetConnectionStatuses();
  }

  resetAllNodes(): void {
    for (const id of this.trackedNodes) {
      const node = this.flow.getNodeById(id) as FlowNodeWithStatus | undefined;
      if (node) {
        node.dgStatus = NodeExecStatus.idle;
        node.statusText = '';
        node.statusTip = '';
        void this.flow.updateNode(id);
      }
    }
    this.trackedNodes.clear();
    this.flow.resetConnectionStatuses();
  }

  markStale(ids: Iterable<string>): void {
    for (const id of ids) {
      if (!this.trackedNodes.has(id)) continue;
      const node = this.flow.getNodeById(id) as FlowNodeWithStatus | undefined;
      if (!node || node.dgStatus === NodeExecStatus.idle || node.dgStatus === undefined) continue;
      node.dgStatus = NodeExecStatus.stale;
      node.statusText = statusLabel(NodeExecStatus.stale);
      node.statusTip = '';
      void this.flow.updateNode(id);
      this.propagateToConnections(id, NodeExecStatus.stale);
    }
  }

  /** A step that did not run because `failedLabel`, a step it depends on, failed. */
  markSkipped(id: string, failedLabel: string): void {
    this.highlightNode(id, NodeExecStatus.skipped, failedLabel,
      `Skipped: it depends on "${failedLabel}", which failed. Fix that step and run again.`);
  }

  /** Steps cut short by Stop (or by a closed view): they show what happened instead of "Running…". */
  markStopped(ids: Iterable<string>): void {
    for (const id of ids) {
      const node = this.flow.getNodeById(id) as FlowNodeWithStatus | undefined;
      if (!node) continue;
      node.dgStatus = NodeExecStatus.stale;
      node.statusText = 'Stopped';
      node.statusTip = 'The run was stopped before this step finished';
      this.trackedNodes.add(id);
      void this.flow.updateNode(id);
      this.propagateToConnections(id, NodeExecStatus.stale);
    }
  }

  forgetNode(id: string): void {
    this.trackedNodes.delete(id);
  }
}
