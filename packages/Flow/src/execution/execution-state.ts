/** Execution state tracking for instrumented Flow runs. */

export enum NodeExecStatus {
  idle = 'idle',
  running = 'running',
  completed = 'completed',
  errored = 'errored',
  stale = 'stale',
  /** Never ran because a step it depends on failed (or the run was stopped before reaching it). */
  skipped = 'skipped',
}

export interface ValueSummary {
  type: 'dataframe' | 'column' | 'primitive' | 'object' | 'null' | 'graphics' | 'widget' | 'viewer';
  [key: string]: any;
}

export interface NodeExecState {
  status: NodeExecStatus;
  startTime?: number;
  endTime?: number;
  outputs?: Record<string, ValueSummary>;
  error?: string;
  stack?: string;
  /** Skipped: the failed step this one depended on. */
  skippedBy?: string;
}

export interface ExecEvent {
  type: 'run-start' | 'node-start' | 'node-complete' | 'node-error' | 'node-skipped' |
        'breakpoint-hit' | 'run-complete';
  nodeId: string;
  timestamp: number;
  outputs?: Record<string, ValueSummary>;
  error?: string;
  stack?: string;
  /** node-skipped: the failed step it depended on. */
  cause?: string;
  success?: boolean;
}

export class ExecutionState {
  runId: string = '';
  nodeStates: Map<string, NodeExecState> = new Map();
  isRunning: boolean = false;

  reset(): void {
    this.runId = '';
    this.nodeStates.clear();
    this.isRunning = false;
  }

  startRun(runId: string): void {
    this.reset();
    this.runId = runId;
    this.isRunning = true;
  }

  endRun(): void {
    this.isRunning = false;
  }

  setNodeStatus(nodeId: string, status: NodeExecStatus, data?: Partial<NodeExecState>): void {
    const existing = this.nodeStates.get(nodeId) ?? {status: NodeExecStatus.idle};
    const next: NodeExecState = {...existing, status, ...data};
    // A new attempt supersedes the previous error/stack; `stale` keeps them.
    if (status !== NodeExecStatus.errored && status !== NodeExecStatus.stale && data?.error === undefined) {
      delete next.error;
      delete next.stack;
    }
    if (status !== NodeExecStatus.skipped) delete next.skippedBy;
    this.nodeStates.set(nodeId, next);
  }

  getNodeState(nodeId: string): NodeExecState | undefined {
    return this.nodeStates.get(nodeId);
  }

  markStale(ids: Iterable<string>): void {
    for (const id of ids) {
      const state = this.nodeStates.get(id);
      if (state && (state.status === NodeExecStatus.completed || state.status === NodeExecStatus.errored ||
          state.status === NodeExecStatus.skipped))
        this.nodeStates.set(id, {...state, status: NodeExecStatus.stale});
    }
  }

  forgetNode(id: string): void {
    this.nodeStates.delete(id);
  }
}
