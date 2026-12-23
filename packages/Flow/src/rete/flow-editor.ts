/** FlowEditor — owns the NodeEditor + AreaPlugin + ConnectionPlugin pipeline; the
 *  only surface the rest of the package uses to operate on the Rete editor. */

import {NodeEditor} from 'rete';
import {AreaExtensions, AreaPlugin} from 'rete-area-plugin';
import {
  ClassicFlow,
  ConnectionPlugin,
  SocketData,
} from 'rete-connection-plugin';
import {Presets as ReactPresets, ReactArea2D, ReactPlugin} from 'rete-react-plugin';
import {
  HistoryActions, HistoryPlugin,
  Presets as HistoryPresets,
} from 'rete-history-plugin';
import {getDOMSocketPosition} from 'rete-render-utils';
import {createRoot} from 'react-dom/client';
import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';

import {
  FlowConnection, FlowEditorBridge, FlowNode, FlowScheme, isExecKey, isSetVarNode,
  EXEC_IN_KEY, EXEC_OUT_KEY, hiddenSocketRow, supportsInlinePreview, INLINE_PREVIEW_PROP,
  INLINE_HOSTED_DATA_KEY, inlinePreviewSize, WiredEditor,
} from './scheme';
import {TypedSocket} from './sockets';
import {DgControlComponent, FlowConnectionComponent, FlowNodeComponent, FlowSocketComponent} from './node-component';
import {InputValueControl} from './nodes/input-value-control';
import {PROPERTY_INPUT_TYPE, adoptInputProperty, applyPropertyInputShape} from './nodes/input-nodes';
import {customEditorFor, effectiveFuncInputs} from '../utils/func-input-overrides';
import {DependentOption, ParamHost, depsOf, funcInputNames, paramOption} from '../utils/param-context';
import {isLiteralChoiceList} from '../utils/choice-refs';
import {inputNodeProperty, resolveInputValue} from '../utils/input-values';
import {annotatedEditor, editorAnnotation, INPUT_EDITOR_OPTION} from '../panel/editors/annotated-editor';
import {getSlotColor, getSlotLetter} from '../types/type-map';
import {isReservedName} from '../utils/naming';
import {tid, setTid} from '../utils/test-ids';
import {FlowAnnotation, AnnotationDoc, ANNOTATION_COLORS, ANNOTATION_TITLE_SIZES} from './annotation';
import {
  FlowGroup, GroupDoc, GROUP_TITLE_H, GROUP_PAD, GROUP_DOT_TOP, GROUP_DOT_STEP,
} from './node-group';
import {computeLayers, layoutGraph, LayoutEdge, estimateNodeHeight, estimateNodeWidth} from './graph-layout';
// Type-only — the value side of node-factory stays a dynamic import (lazy).
import type {CompatibleNodeType, SocketSuggestion} from './node-factory';

/** How long input edits settle before the editors that read them rebuild. */
const DEPENDENT_REFRESH_MS = 300;

/** A classified graph edit — lets run results be invalidated only downstream of the
 *  change. Cosmetic changes (node moves, annotations, titles) do not emit one. */
export type GraphEdit =
  | {kind: 'node-added'; nodeId: string}
  | {kind: 'node-removed'; nodeId: string}
  | {kind: 'connection-added'; sourceId: string; targetId: string}
  | {kind: 'connection-removed'; sourceId: string; targetId: string}
  | {kind: 'params-changed'; nodeId: string}
  | {kind: 'cleared'};

export interface FlowEditorCallbacks {
  onNodeSelected?: (node: FlowNode) => void;
  onNodeDeselected?: (node: FlowNode) => void;
  /** Host veto for the same-pick dedupe: true when the host's panels still reflect
   *  this node (selection alone is a bad proxy). Omitted → same-pick never re-fires. */
  isNodeContextCurrent?: (node: FlowNode) => boolean;
  /** Fired after selection changes that never go through `nodepicked` — marquee,
   *  Ctrl+A / Ctrl+Shift+A, modifier releases, programmatic select/unselect. */
  onSelectionChanged?: () => void;
  onGraphChanged?: () => void;
  /** Fired with the classified edit for every result-affecting change; fires
   *  alongside the coarse `onGraphChanged` "refresh UI" hook. */
  onGraphEdited?: (edit: GraphEdit) => void;
  /** Run the slice up to this node and preview its output. */
  onPreviewNode?: (nodeId: string) => void;
  /** Re-run just this node from values captured in a prior run. */
  onRerunNode?: (nodeId: string) => void;
  canRerunNode?: (nodeId: string) => boolean;
  /** Run this node and everything downstream of it, from the captured values of all else. */
  onRunDownstream?: (nodeId: string) => void;
  /** A node's captured table, never computing it (an input node's card editor reads its target's tables). */
  getUpstreamTable?: (sourceNodeId: string) => DG.DataFrame | null;
  /** A node output's value captured by the last run, or undefined; never computes it. */
  getLiveValue?: (nodeId: string, outputKey: string) => unknown;
  /** Compute a node's table on a user's explicit request. */
  runUpstreamNode?: (sourceNodeId: string) => Promise<DG.DataFrame | null>;
  /** Suggestion-engine picks for the node an output drag started from — the
   *  drag-out menu leads with them and applies their prefills on selection. */
  getSocketSuggestions?: (nodeId: string, outputKey: string) => Promise<SocketSuggestion[]>;
  /** Live viewer/widget root captured for a node — the in-node preview mounts it. */
  getInlinePreviewContent?: (nodeId: string) => HTMLElement | null;
  /** True while a run in progress still has this node ahead of it — the empty
   *  preview shows a loader; a kept (stale) preview gets a recalculating overlay. */
  isInlinePreviewPending?: (nodeId: string) => boolean;
  /** Fired after the in-node preview is toggled, BEFORE the node re-renders —
   *  the host re-stamps live-root ownership and refreshes the bottom panel.
   *  Cosmetic, like collapse — never a params change. */
  onInlinePreviewToggled?: (nodeId: string, enabled: boolean) => void;
}

export type ConnectionStatus = 'idle' | 'active' | 'completed' | 'errored' | 'stale';

/** Deep-copied snapshot of a node set plus every connection internal to it. */
interface GraphClip {
  nodes: Array<{
    id: string; typeName: string; label: string; description: string;
    collapsed: boolean; pos: {x: number; y: number};
    properties: Record<string, any>; inputValues: Record<string, any>;
  }>;
  connections: Array<{source: string; sourceOutput: string; target: string; targetInput: string}>;
}

/** An output node's strip rank: `outputOrder`, or end-of-list when never reordered. */
export function outputOrderRank(node: {properties: Record<string, any>}): number {
  const r = Number(node.properties['outputOrder']);
  return Number.isFinite(r) ? r : Number.MAX_SAFE_INTEGER;
}

export class FlowEditor {
  /** The saved flow this graph is (set by the view while one is bound): a step calling it is a self-call. */
  ownerFlow: () => {id: string; name: string} | null = () => null;
  readonly editor = new NodeEditor<FlowScheme>();
  readonly area: AreaPlugin<FlowScheme>;
  readonly connection = new ConnectionPlugin<FlowScheme>();
  readonly render: ReactPlugin<FlowScheme, ReactArea2D<FlowScheme>>;
  readonly history = new HistoryPlugin<FlowScheme, HistoryActions<FlowScheme>>();
  readonly container: HTMLElement;
  /** Absolutely-positioned wrapper filling the host: [canvasEl | Outputs strip]. */
  private readonly canvasWrap!: HTMLElement;
  /** Inner element the AreaPlugin mounts on — the actual canvas viewport. */
  readonly canvasEl!: HTMLElement;

  private selector = AreaExtensions.selector();
  /** Node under the cursor at pointerdown — lets `accumulating` preserve an
   *  existing multi-selection when an already-selected node is grabbed. */
  private lastPointerDownNodeId: string | null = null;
  /** Rete plugins don't filter by button — left-click-only handlers consult this. */
  private lastPointerButton = 0;
  /** Node last reported to the host as selected; re-picking it while still
   *  selected must not re-fire the host callbacks. */
  private lastPickedId: string | null = null;
  /** Pointerdown snapshot taken in the capture phase, before rete's add-only
   *  `nodepicked` fires; the removal half runs in the pointerup tracker. */
  private lastPointerDownWasSelected = false;
  private lastPointerDownModifier = false;
  private lastPointerDownPos = {x: 0, y: 0};
  private accumulating = {
    active: (): boolean => {
      if (this.lastPointerDownModifier) return true;
      const id = this.lastPointerDownNodeId;
      if (!id) return false;
      const node = this.editor.getNode(id) as {selected?: boolean} | undefined;
      return node?.selected === true;
    },
  };
  /** From `AreaExtensions.selectableNodes` — programmatic select/unselect. */
  private selectableApi!: {
    select: (nodeId: string, accumulate: boolean) => Promise<void>;
    unselect: (nodeId: string) => Promise<void>;
  };
  private callbacks: FlowEditorCallbacks;
  private keydownHandler: ((e: KeyboardEvent) => void) | null = null;
  private pointerDownTracker: ((e: PointerEvent) => void) | null = null;
  private pointerUpTracker: ((e: PointerEvent) => void) | null = null;
  private suggestPointerMove: ((e: PointerEvent) => void) | null = null;
  private suggestPointerUp: ((e: PointerEvent) => void) | null = null;
  /** True while this editor owns window-level keyboard shortcuts — set on every
   *  pointerdown; starts true so a lone editor answers keys before the first click. */
  private ownsKeyboard = true;
  private connectionStatuses = new Map<string, ConnectionStatus>();

  /** Colored frames behind the graph; editor-owned, not Rete citizens. */
  private annotations = new Map<string, FlowAnnotation>();

  /** Collapsible frames; editor-level like annotations — the graph stays flat. */
  private groups = new Map<string, FlowGroup>();
  /** While a node hides inside a minimized group, card-edge anchors are pushed
   *  through these instead of DOM positions (same pattern as `chipSocketSubs`). */
  private groupSocketSubs = new Map<string, Set<{
    side: 'input' | 'output'; key: string; cb: (pos: {x: number; y: number}) => void;
  }>>();
  private groupRefitScheduled = new Set<string>();

  private readonly gridSize = 20;
  /** Canvas units within which a node edge/center snaps to another node's. */
  private readonly alignThreshold = 6;
  private guideOverlay: HTMLElement | null = null;
  private vGuide: HTMLElement | null = null;
  private hGuide: HTMLElement | null = null;

  /** Bottom-right overview minimap — screen-space overlay; `null` until `installMinimap`. */
  private minimapEl: HTMLElement | null = null;
  private minimapSvg: SVGSVGElement | null = null;
  private minimapRedrawScheduled = false;
  private readonly minimapW = 200;
  private readonly minimapH = 130;

  /** The Outputs strip — a column OUTSIDE the canvas viewport hosting each output
   *  node as a screen-space chip; the nodes stay real graph citizens, only their
   *  visual form is the chip. `null` until `installOutputStrip`. */
  private outputStripEl: HTMLElement | null = null;
  private stripChipsEl: HTMLElement | null = null;
  private stripResizeObserver: ResizeObserver | null = null;
  private stripSyncScheduled = false;
  /** Whether the pending strip sync must rebuild the chip DOM or only refresh
   *  wire endpoints (pan/zoom). */
  private stripRenderPending = false;
  private chipSocketSubs = new Map<string, Set<(pos: {x: number; y: number}) => void>>();
  /** One-shot: a chip reorder-drag just ended — the browser's release `click`
   *  must not re-select the dragged chip's node. */
  private suppressChipClick = false;

  /** Delete-key target — annotations aren't rete citizens, so the selectable
   *  extension can't track them. Cleared by clicks anywhere else. */
  private activeAnnotationId: string | null = null;

  /** Raised around keyboard nudges — an exact, intentional step must never be
   *  re-rounded by the drag snap (a clicked node stays picked). */
  private suppressSnap = false;

  /** Output-drag state; a drop that created nothing and hit no socket opens the
   *  suggestion popup. */
  private dragOutSource: {nodeId: string; outputKey: string; dgType: string} | null = null;

  /** Input-side drag state — drives the reverse drop-on-node shortcut and, on
   *  empty canvas, the reverse suggestion menu. */
  private dragInSource: {nodeId: string; inputKey: string; dgType: string} | null = null;

  constructor(container: HTMLElement, callbacks: FlowEditorCallbacks = {}) {
    this.callbacks = callbacks;
    this.container = container;
    // The strip column is OUTSIDE the canvas viewport — pan, zoom-to-fit, and
    // drops can never put graph content behind it. The wrapper is absolutely
    // positioned so the host keeps its own normal-flow children.
    this.canvasWrap = document.createElement('div');
    this.canvasWrap.className = 'ff-canvas-wrap';
    container.appendChild(this.canvasWrap);
    this.canvasEl = document.createElement('div');
    this.canvasEl.className = 'ff-canvas';
    setTid(this.canvasEl, 'canvas-viewport');
    this.canvasWrap.appendChild(this.canvasEl);
    this.area = new AreaPlugin<FlowScheme>(this.canvasEl);
    this.render = new ReactPlugin<FlowScheme, ReactArea2D<FlowScheme>>({createRoot});

    // Output nodes have NO canvas view — the DOM-measuring watcher is wrapped so
    // their sockets resolve analytically to the canvas' right edge at the chip's row.
    const domWatcher = getDOMSocketPosition({
      // Small symmetric offset lands both endpoints just inside the socket dot.
      offset: (pos, _id, side) => ({
        x: pos.x + (side === 'output' ? 2 : -2),
        y: pos.y,
      }),
    });
    const chipAwareWatcher = {
      attach: (scope: never) => (domWatcher as {attach(s: never): void}).attach(scope),
      listen: (nodeId: string, side: 'input' | 'output', key: string,
        onChange: (pos: {x: number; y: number}) => void): (() => void) => {
        if (this.editor.getNode(nodeId)?.dgNodeType === 'output')
          return this.listenChipSocket(nodeId, onChange);
        // While a node hides inside a minimized group, the wire endpoint is the
        // group card's edge, not the (display:none) DOM.
        return this.listenGroupableSocket(nodeId, side, key, onChange, domWatcher as unknown as {
          listen(n: string, s: string, k: string, cb: (p: {x: number; y: number}) => void): () => void;
        });
      },
    };

    this.render.addPreset(ReactPresets.classic.setup({
      socketPositionWatcher: chipAwareWatcher as never,
      customize: {
        node: () => FlowNodeComponent as never,
        socket: () => FlowSocketComponent as never,
        connection: () => FlowConnectionComponent as never,
        control: (data) => (data.payload instanceof InputValueControl ?
          DgControlComponent : ReactPresets.classic.Control) as never,
      },
    }));

    this.installTypeValidation();

    this.editor.use(this.area);
    // Casts: Rete's `Scope.use` variance check gets pessimistic with our
    // narrowed schemes; runtime contracts are exact.
    this.area.use(this.connection as never);
    this.area.use(this.render as never);

    this.selectableApi = AreaExtensions.selectableNodes(this.area, this.selector, {
      accumulating: this.accumulating,
    });
    AreaExtensions.simpleNodesOrder(this.area);
    AreaExtensions.restrictor(this.area, {
      scaling: () => ({min: 0.2, max: 2.5}),
    });

    this.history.addPreset(HistoryPresets.classic.setup());
    this.area.use(this.history as never);
    DG.UndoService.ownScope(this.container);

    this.installPointerDownTracker();
    this.wireEvents();
    this.installGuideOverlay();
    this.installContextMenu();
    this.installKeyboardShortcuts();
    this.installDoubleClickToFit();
    this.installSuggestionMenu();
    this.installRectSelect();
    this.installHoverDocs();
    this.installWaypointInteractions();
    this.installMinimap();
    this.installOutputStrip();
  }

  /** Callback surface for the React node components, stamped onto every node this
   *  editor owns. Several editors coexist on a page — resolve the bridge from the
   *  node, never a page-level global. */
  private readonly bridge: FlowEditorBridge = {
    toggleCollapsed: (id) => void this.toggleCollapsed(id),
    isSocketConnected: (nodeId, side, key) => this.isSocketConnected(nodeId, side, key),
    notifyParamsChanged: (nodeId) => this.notifyNodeParamsChanged(nodeId),
    showShownInputsMenu: (nodeId, event) => this.showShownInputsMenu(nodeId, event),
    toggleInlinePreview: (nodeId) => void this.toggleInlinePreview(nodeId),
    getInlinePreviewContent: (nodeId) => this.callbacks.getInlinePreviewContent?.(nodeId) ?? null,
    syncInlinePreview: (nodeId, host) => this.syncInlinePreview(nodeId, host),
    releaseInlinePreview: (nodeId) => this.releaseInlinePreview(nodeId),
    getZoom: () => this.area.area.transform.k || 1,
    focusNodeForEditing: (nodeId, w, h) => void this.focusNodeForEditing(nodeId, w, h),
    isInlinePreviewPending: (nodeId) => this.callbacks.isInlinePreviewPending?.(nodeId) ?? false,
    wiredEditor: (nodeId) => this.wiredEditor(nodeId),
    paramHost: (nodeId, option) => this.paramHost(nodeId, option),
  };

  /** Reject incompatible connections at pick time, before they enter the data layer. */
  private installTypeValidation(): void {
    this.connection.addPreset(() =>
      new ClassicFlow<FlowScheme, never[]>({
        canMakeConnection: (from, to) => this.canConnect(from, to),
        makeConnection: (from, to) => {
          const [out, inp] = from.side === 'output' ? [from, to] : [to, from];
          if (out.side !== 'output' || inp.side !== 'input') return false;
          const outNode = this.editor.getNode(out.nodeId);
          const inNode = this.editor.getNode(inp.nodeId);
          if (!outNode || !inNode) return false;
          void this.editor.addConnection(new FlowConnection(
            outNode as never, out.key, inNode as never, inp.key,
          ));
          return true;
        },
      }),
    );
  }

  /** Copy a meaningful source slot type into a ValueOutput's `outputType` on connect. */
  private maybeAutoTypeValueOutput(connection: FlowScheme['Connection']): void {
    if (isExecKey(String(connection.targetInput)) || isExecKey(String(connection.sourceOutput))) return;
    const targetNode = this.editor.getNode(connection.target) as FlowNode | undefined;
    // Match by registered type, not label — titles are user-editable.
    if (!targetNode || targetNode.dgTypeName !== 'Outputs/Value Output') return;
    const sourceNode = this.editor.getNode(connection.source) as FlowNode | undefined;
    if (!sourceNode) return;
    const sourceOutput = sourceNode.outputs[String(connection.sourceOutput)] as
      {socket: TypedSocket} | undefined;
    if (!sourceOutput) return;
    const detected = sourceOutput.socket.dgType;
    if (detected && detected !== 'dynamic' && detected !== 'object') {
      targetNode.properties['outputType'] = detected;
      void this.area.update('node', targetNode.id);
    }
  }

  /** A Property Input MIMICS the function input it connects to — adopt (or re-adopt)
   *  the target parameter's property on every connect, then rebuild the value editor
   *  for the new shape. Non-function targets are left for manual panel configuration.
   *  An input that also feeds other functions keeps mimicking the parameter it mimics while
   *  it is still wired into one of that name (a project input that also tags a table stays
   *  the project); it re-adopts once that wire is gone. */
  private maybeAdoptPropertyInput(connection: FlowScheme['Connection']): void {
    if (isExecKey(String(connection.sourceOutput)) || isExecKey(String(connection.targetInput))) return;
    const source = this.editor.getNode(connection.source);
    if (!source || source.dgTypeName !== PROPERTY_INPUT_TYPE) return;
    const func = this.editor.getNode(connection.target)?.dgFunc;
    if (!func) return;
    const mimic = String(source.properties['mimicParam'] ?? '');
    if (mimic !== '' && mimic !== String(connection.targetInput) && this.getConnections().some((c) =>
      c.id !== connection.id && c.source === source.id && String(c.targetInput) === mimic &&
      this.editor.getNode(c.target)?.dgFunc != null))
      return;
    let prop: DG.Property | undefined;
    try {
      prop = effectiveFuncInputs(func).find((p) => p.name === String(connection.targetInput));
    } catch {
      return; // Dart proxy introspection can throw
    }
    if (!prop) return;
    adoptInputProperty(source, prop, func);
    this.rebuildValueEditor(source.id);
  }

  /** See {@link FlowEditorBridge.paramHost}. */
  paramHost(nodeId: string, option: DependentOption): ParamHost {
    for (const c of this.getConnections()) {
      if (c.source !== nodeId || isExecKey(String(c.targetInput))) continue;
      const target = this.getNodeById(c.target);
      const func = target?.dgNodeType === 'func' ? target.dgFunc : undefined;
      if (!target || !func) continue;
      const key = String(c.targetInput);
      let inputs: DG.Property[];
      try {
        inputs = effectiveFuncInputs(func);
      } catch {
        continue; // Dart proxy introspection can throw
      }
      const param = inputs.find((p) => p.name === key);
      // literal choices (`["a", "b"]`) have nothing to evaluate: the input already lists them
      const opt = param ? paramOption(param, option) : '';
      const literal = (): boolean => {
        try {
          return isLiteralChoiceList(param?.choices ?? []);
        } catch {
          return false;
        }
      };
      const declared = option === 'editor' ? customEditorFor(func, key) != null :
        opt !== '' && !(option === 'choices' && literal());
      if (!param || !declared) continue;
      return this.funcParamHost(target, param, inputs);
    }
    const own = String(this.getNodeById(nodeId)?.properties['paramName'] ?? '');
    const others = (): FlowNode[] => this.getNodes().filter((n) => n.dgNodeType === 'input' && n.id !== nodeId);
    return {
      name: own,
      value: (name) => this.flowInputValue(name, nodeId),
      siblings: () => others().map((n) => {
        const r = resolveInputValue(n);
        return [String(n.properties['paramName'] ?? ''), r.ok ? r.value : undefined];
      }),
    };
  }

  /** A function node's parameter as the host of its own dependent options: the node's other inputs, by name. */
  funcParamHost(target: FlowNode, param: DG.Property, inputs?: DG.Property[]): ParamHost {
    const all = inputs ?? (target.dgFunc ? effectiveFuncInputs(target.dgFunc) : []);
    return {
      target: {node: target, func: target.dgFunc!, param}, name: param.name,
      value: (name) => this.funcInputValue(target, name),
      siblings: () => all.filter((p) => p.name !== param.name)
        .map((p) => [p.name, this.funcInputValue(target, p.name)]),
    };
  }

  /** A function node's input as its call would get it: from the input node or the captured result wired into it,
   *  else the value set on the node. */
  funcInputValue(target: FlowNode, name: string): unknown {
    const src = this.getInputSource(target.id, name);
    if (!src) return target.inputValues[name];
    if (src.node.dgNodeType === 'input') {
      const r = resolveInputValue(src.node);
      return r.ok ? r.value : undefined;
    }
    return this.callbacks.getLiveValue?.(src.node.id, src.outputKey);
  }

  /** The value of the flow's input of that parameter name. */
  private flowInputValue(name: string, exceptId?: string): unknown {
    const node = this.getNodes().find((n) => n.dgNodeType === 'input' && n.id !== exceptId &&
      String(n.properties['paramName'] ?? '') === name);
    if (!node) return undefined;
    const r = resolveInputValue(node);
    return r.ok ? r.value : undefined;
  }

  /** See {@link FlowEditorBridge.wiredEditor}: the first function input the node feeds that has an editor, with
   *  the context the function's panel builds for it (captured tables only; computing one is the user's call); else
   *  the node's own `editor`, bound in the flow. */
  wiredEditor(nodeId: string): WiredEditor | null {
    const host = this.paramHost(nodeId, 'editor');
    if (host.target) {
      const {node: target, func, param} = host.target;
      const factory = customEditorFor(func, host.name)!;
      const table = (p: string): DG.DataFrame | null => {
        const src = this.getInputSource(target.id, p);
        return src ? this.callbacks.getUpstreamTable?.(src.node.id) ?? null : null;
      };
      // what the editor reads: an annotated editor's function inputs (by name), a registered editor's tables
      const ref = editorAnnotation(param);
      const read = ref ? funcInputNames(ref) : null;
      const deps = (): unknown[] => effectiveFuncInputs(func)
        .filter((p) => p.name !== host.name &&
          (read ? read.includes(p.name) : String(p.propertyType) === 'dataframe'))
        .map((p) => [p.name, String(p.propertyType) === 'dataframe' ? table(p.name)?.dart ?? null : host.value(p.name)]);
      return {factory, param, deps, ctx: {
        inputValue: (name) => host.value(name),
        columns: (p) => {
          const t = table(p);
          return t ? Array.from(t.columns) : null;
        },
        table,
        isConnected: (p) => this.isInputConnected(target.id, p),
        produceTable: async (p) => {
          const src = this.getInputSource(target.id, p);
          return src && this.callbacks.runUpstreamNode ? this.callbacks.runUpstreamNode(src.node.id) : null;
        },
        watch: () => {},
        node: target,
      }};
    }
    const node = this.getNodeById(nodeId);
    const ref = String(node?.properties[INPUT_EDITOR_OPTION] ?? '').trim();
    if (!node || ref === '') return null;
    const read = funcInputNames(ref);
    return {factory: annotatedEditor(ref), param: inputNodeProperty(node), deps: () => depsOf(host, read), ctx: {
      inputValue: (name) => host.value(name),
      inputLabel: (name) => this.getNodes().find((n) => n.dgNodeType === 'input' &&
        String(n.properties['paramName'] ?? '') === name)?.label,
      columns: () => null,
      table: () => null,
      isConnected: () => true,
      watch: () => {},
      node,
    }};
  }

  /** Input editors built from what has changed since — another input's value, a wire, a run's tables — are rebuilt;
   *  coalesced, so typing into an input rebuilds what depends on it once it pauses. */
  scheduleDependentEditorsRefresh(): void {
    if (this.dependentRefreshTimer != null) clearTimeout(this.dependentRefreshTimer);
    this.dependentRefreshTimer = window.setTimeout(() => {
      this.dependentRefreshTimer = null;
      this.refreshWiredEditors();
    }, DEPENDENT_REFRESH_MS);
  }

  private dependentRefreshTimer: number | null = null;

  /** Input nodes rebuild an editor whose dependencies (a run's tables, another input's value) changed. */
  refreshWiredEditors(): void {
    for (const node of this.getNodes()) {
      const ctl = node.controls['value'];
      if (node.dgNodeType === 'input' && ctl instanceof InputValueControl && ctl.isStale())
        this.rebuildValueEditor(node.id);
    }
  }

  /** Rebuild a node's inline value editor after its type/qualifiers changed shape. */
  rebuildValueEditor(nodeId: string): void {
    const ctl = this.getNodeById(nodeId)?.controls['value'];
    if (ctl instanceof InputValueControl) ctl.rebuild();
    void this.updateNode(nodeId);
  }

  /** Collapsed nodes and hidden rows render socket DOM only for *connected*
   *  sockets — re-render endpoints so a new wire has an element to attach to. */
  private refreshCollapsedEndpoints(conn: FlowScheme['Connection']): void {
    const ends: Array<['output' | 'input', string, string]> = [
      ['output', conn.source, String(conn.sourceOutput)],
      ['input', conn.target, String(conn.targetInput)],
    ];
    for (const [side, id, key] of ends) {
      const node = this.editor.getNode(id);
      if (!node) continue;
      if (node.collapsed || hiddenSocketRow(node, side, key, () => false))
        void this.area.update('node', id);
    }
  }

  private canConnect(from: SocketData, to: SocketData): boolean {
    if (from.nodeId === to.nodeId) return false;
    if (from.side === to.side) return false;
    const [out, inp] = from.side === 'output' ? [from, to] : [to, from];
    const outNode = this.editor.getNode(out.nodeId);
    const inNode = this.editor.getNode(inp.nodeId);
    if (!outNode || !inNode) return false;
    const outSocket = outNode.outputs[out.key]?.socket as TypedSocket | undefined;
    const inSocket = inNode.inputs[inp.key]?.socket as TypedSocket | undefined;
    if (!outSocket || !inSocket) return false;
    return outSocket.isCompatibleWith(inSocket);
  }

  private wireEvents(): void {
    this.editor.addPipe((context) => {
      // Stamp the owning editor's bridge before the node first renders.
      if (context.type === 'nodecreate')
        context.data.editorBridge = this.bridge;
      // Stamp `_color` before the area emits 'render' so the first paint is right.
      if (context.type === 'connectioncreate')
        this.decorateConnection(context.data);
      if (context.type === 'noderemoved') {
        this.chipSocketSubs.delete(context.data.id);
        this.groupSocketSubs.delete(context.data.id);
        this.handleGroupMemberRemoved(context.data.id);
        this.releaseInlinePreview(context.data.id);
      }
      if (context.type === 'connectioncreated') {
        this.maybeAutoTypeValueOutput(context.data);
        this.maybeAdoptPropertyInput(context.data);
      }
      // An input node feeding a function input with its own editor shows that editor: (re)wiring changes which.
      if ((context.type === 'connectioncreated' || context.type === 'connectionremoved') &&
          this.editor.getNode(context.data.source)?.dgNodeType === 'input')
        this.rebuildValueEditor(context.data.source);
      // ... and what other inputs feeding the same function read through their wires changes too
      if (context.type === 'connectioncreated' || context.type === 'connectionremoved')
        this.scheduleDependentEditorsRefresh();
      if (context.type === 'connectionremoved')
        this.connectionStatuses.delete(context.data.id);
      if (context.type === 'connectioncreated' || context.type === 'connectionremoved') {
        this.refreshCollapsedEndpoints(context.data);
        // A wire into/out of a minimized group changes its boundary dot rows.
        for (const id of [context.data.source, context.data.target]) {
          const g = this.minimizedGroupOf(id);
          if (g) this.refreshGroupCard(g);
        }
      }
      // No output node without a connection, ever — losing the last wire removes the row.
      if (context.type === 'connectionremoved')
        this.scheduleOrphanOutputCheck(context.data.source, context.data.target);
      if (
        context.type === 'nodecreated' || context.type === 'noderemoved' ||
        context.type === 'connectioncreated' || context.type === 'connectionremoved' ||
        context.type === 'cleared'
      ) {
        this.callbacks.onGraphChanged?.();
        this.callbacks.onGraphEdited?.(this.classifyEdit(context));
        this.scheduleMinimapRedraw();
        this.scheduleStripSync(true);
      }
      return context;
    });

    this.area.addPipe((context) => {
      if (context.type === 'nodepicked') {
        // Picking raises the node's view — portal order and clips must follow.
        this.schedulePreviewPortalSync();
        const node = this.editor.getNode(context.data.id);
        if (node) {
          // Re-picking the current node must not make the host rebuild its
          // panels; `isNodeContextCurrent` lets the host veto the dedupe.
          const samePick = node.id === this.lastPickedId && this.lastPointerDownWasSelected &&
            (this.callbacks.isNodeContextCurrent?.(node) ?? true);
          if (this.lastPickedId && this.lastPickedId !== node.id) {
            const prev = this.editor.getNode(this.lastPickedId);
            if (prev) this.callbacks.onNodeDeselected?.(prev);
          }
          this.lastPickedId = node.id;
          if (!samePick) this.callbacks.onNodeSelected?.(node);
          this.refreshChipSelection();
        }
      }
      // Mutating `data.position` in-place propagates to the translate. Only snap
      // the *picked* node — followers translate by the same delta, and snapping
      // each independently would break the group geometry.
      if (context.type === 'nodetranslate') {
        const data = context.data as {id: string; position: {x: number; y: number}};
        if (!this.suppressSnap && this.selector.isPicked({id: data.id, label: 'node'})) {
          const snap = this.computeSnap(data.id, data.position);
          data.position.x = snap.x;
          data.position.y = snap.y;
          this.showGuides(snap.guideX, snap.guideY);
        }
      }
      if (context.type === 'nodetranslated') {
        const node = this.editor.getNode(context.data.id);
        if (node) node.pos = {...context.data.position};
        const g = this.groupOf(context.data.id);
        if (g && !g.minimized) this.scheduleGroupRefit(g);
        this.scheduleMinimapRedraw();
        // A dragged node's preview portal must ride along.
        this.schedulePreviewPortalSync();
      }
      if (context.type === 'nodedragged') this.hideGuides();
      // The dot-grid background is screen-space — rescale/shift it on pan/zoom.
      if (context.type === 'translated' || context.type === 'zoomed' ||
          context.type === 'render') {
        this.updateGridTransform();
        this.scheduleMinimapRedraw();
        this.scheduleStripSync(false);
      }
      // Screen-space preview portals track their nodes' containers.
      if (context.type === 'translated' || context.type === 'zoomed' || context.type === 'render')
        this.schedulePreviewPortalSync();
      // Tag rendered connection wrappers with id + status for the CSS animations.
      if (context.type === 'rendered' && (context.data as {type?: string}).type === 'connection')
        this.tagConnectionElement(context.data as {element: HTMLElement; payload: FlowConnection});
      return context;
    });
  }

  private classifyEdit(context:
    | {type: 'nodecreated' | 'noderemoved'; data: {id: string}}
    | {type: 'connectioncreated' | 'connectionremoved'; data: {source: string; target: string}}
    | {type: 'cleared'},
  ): GraphEdit {
    switch (context.type) {
    case 'nodecreated': return {kind: 'node-added', nodeId: context.data.id};
    case 'noderemoved': return {kind: 'node-removed', nodeId: context.data.id};
    case 'connectioncreated':
      return {kind: 'connection-added', sourceId: context.data.source, targetId: context.data.target};
    case 'connectionremoved':
      return {kind: 'connection-removed', sourceId: context.data.source, targetId: context.data.target};
    default: return {kind: 'cleared'};
    }
  }

  /** Report a node's params were edited. Cosmetic edits (title, description)
   *  must NOT be reported. */
  notifyNodeParamsChanged(nodeId: string): void {
    this.callbacks.onGraphEdited?.({kind: 'params-changed', nodeId});
    // Keep the on-node editor in step with panel edits; sync never re-reports.
    const ctl = this.getNodeById(nodeId)?.controls['value'];
    if (ctl instanceof InputValueControl) ctl.sync();
    this.scheduleDependentEditorsRefresh();
  }

  private updateGridTransform(): void {
    const t = this.area.area.transform;
    const size = 20 * t.k;
    this.container.style.backgroundSize = `${size}px ${size}px`;
    this.container.style.backgroundPosition = `${t.x}px ${t.y}px`;
  }

  private installGuideOverlay(): void {
    if (this.container.style.position === '') this.container.style.position = 'relative';
    const overlay = document.createElement('div');
    overlay.className = 'ff-guide-overlay';
    setTid(overlay, 'guide-overlay');
    this.guideOverlay = overlay;
    const v = document.createElement('div');
    v.className = 'ff-guide-v';
    overlay.appendChild(v);
    this.vGuide = v;
    const h = document.createElement('div');
    h.className = 'ff-guide-h';
    overlay.appendChild(h);
    this.hGuide = h;
    this.container.appendChild(overlay);
  }

  /** Measure a node's rendered size in canvas units (DOM / scale). */
  private measureNode(id: string): {w: number; h: number} {
    // `nodeViews` is a public Map<id, {element}> on AreaPlugin.
    const views = (this.area as unknown as {nodeViews: Map<string, {element: HTMLElement}>}).nodeViews;
    const view = views?.get(id);
    if (!view) return {w: 220, h: 80};
    const r = view.element.getBoundingClientRect();
    const k = this.area.area.transform.k || 1;
    return {w: r.width / k, h: r.height / k};
  }

  /** Alignment with another node's edge/center wins over the grid snap. */
  private computeSnap(
    draggedId: string, pos: {x: number; y: number},
  ): {x: number; y: number; guideX: number | null; guideY: number | null} {
    const dragged = this.measureNode(draggedId);
    const dxFrom = [pos.x, pos.x + dragged.w / 2, pos.x + dragged.w]; // left, cx, right
    const dyFrom = [pos.y, pos.y + dragged.h / 2, pos.y + dragged.h]; // top, cy, bottom

    let bestX: {delta: number; guide: number} | null = null;
    let bestY: {delta: number; guide: number} | null = null;

    for (const other of this.editor.getNodes()) {
      // Output rows and hidden group members are never alignment targets.
      if (other.id === draggedId || other.dgNodeType === 'output' ||
          this.minimizedGroupOf(other.id)) continue;
      const sz = this.measureNode(other.id);
      const ox = [other.pos.x, other.pos.x + sz.w / 2, other.pos.x + sz.w];
      const oy = [other.pos.y, other.pos.y + sz.h / 2, other.pos.y + sz.h];
      for (const f of dxFrom) for (const t of ox) {
        const d = t - f;
        if (Math.abs(d) <= this.alignThreshold && (!bestX || Math.abs(d) < Math.abs(bestX.delta)))
          bestX = {delta: d, guide: t};
      }
      for (const f of dyFrom) for (const t of oy) {
        const d = t - f;
        if (Math.abs(d) <= this.alignThreshold && (!bestY || Math.abs(d) < Math.abs(bestY.delta)))
          bestY = {delta: d, guide: t};
      }
    }

    const x = bestX ? pos.x + bestX.delta : Math.round(pos.x / this.gridSize) * this.gridSize;
    const y = bestY ? pos.y + bestY.delta : Math.round(pos.y / this.gridSize) * this.gridSize;
    return {x, y, guideX: bestX?.guide ?? null, guideY: bestY?.guide ?? null};
  }

  /** Position the dashed guide lines (canvas-space coords → screen-space px). */
  private showGuides(canvasX: number | null, canvasY: number | null): void {
    if (!this.vGuide || !this.hGuide) return;
    const t = this.area.area.transform;
    if (canvasX !== null) {
      this.vGuide.style.left = `${t.x + canvasX * t.k}px`;
      this.vGuide.style.display = 'block';
    } else this.vGuide.style.display = 'none';
    if (canvasY !== null) {
      this.hGuide.style.top = `${t.y + canvasY * t.k}px`;
      this.hGuide.style.display = 'block';
    } else this.hGuide.style.display = 'none';
  }

  private hideGuides(): void {
    if (this.vGuide) this.vGuide.style.display = 'none';
    if (this.hGuide) this.hGuide.style.display = 'none';
  }

  private installMinimap(): void {
    const el = document.createElement('div');
    el.className = 'ff-minimap';
    el.dataset.collapsed = 'false';
    setTid(el, 'minimap');

    const header = document.createElement('div');
    header.className = 'ff-minimap-header';
    setTid(header, 'minimap-header');
    const title = document.createElement('span');
    title.className = 'ff-minimap-title';
    title.textContent = 'Overview';
    const toggle = document.createElement('span');
    toggle.className = 'ff-minimap-toggle';
    setTid(toggle, 'minimap-toggle');
    toggle.title = 'Minimize';
    toggle.textContent = '▾';
    header.appendChild(title);
    header.appendChild(toggle);

    const body = document.createElement('div');
    body.className = 'ff-minimap-body';
    const svg = document.createElementNS('http://www.w3.org/2000/svg', 'svg');
    svg.setAttribute('class', 'ff-minimap-svg');
    svg.setAttribute('width', String(this.minimapW));
    svg.setAttribute('height', String(this.minimapH));
    svg.setAttribute('viewBox', `0 0 ${this.minimapW} ${this.minimapH}`);
    body.appendChild(svg);

    el.appendChild(header);
    el.appendChild(body);
    // In the canvas viewport, not the host — must not cover the Outputs strip.
    this.canvasEl.appendChild(el);
    this.minimapEl = el;
    this.minimapSvg = svg;

    // stopPropagation so header clicks never pan the canvas.
    header.addEventListener('pointerdown', (e) => e.stopPropagation());
    header.addEventListener('click', (e) => {
      e.stopPropagation();
      this.toggleMinimapCollapsed();
    });

    this.installMinimapNavigation(body);
    this.scheduleMinimapRedraw();
  }

  /** Click/drag in the minimap body pans so the clicked graph point centers. */
  private installMinimapNavigation(body: HTMLElement): void {
    const panToEvent = (e: PointerEvent): void => {
      const svg = this.minimapSvg;
      if (!svg) return;
      const fit = this.readMinimapFit();
      if (!fit) return;
      const rect = svg.getBoundingClientRect();
      const mmx = e.clientX - rect.left;
      const mmy = e.clientY - rect.top;
      // Exact inverse of the draw transform: offsetX/offsetY already fold in
      // -min*scale — do NOT add min again.
      const cx = (mmx - fit.offsetX) / fit.scale;
      const cy = (mmy - fit.offsetY) / fit.scale;
      const cont = this.container.getBoundingClientRect();
      const k = this.area.area.transform.k;
      void this.area.area.translate(cont.width / 2 - cx * k, cont.height / 2 - cy * k);
    };

    body.addEventListener('pointerdown', (e) => {
      if (e.button !== 0) return;
      e.preventDefault();
      e.stopPropagation();
      panToEvent(e);
      // Best-effort: synthetic events (tests) have no active pointer to capture.
      try {
        body.setPointerCapture(e.pointerId);
      } catch {/* drag still works via the move/up listeners below */}
      const onMove = (ev: PointerEvent): void => panToEvent(ev);
      const onUp = (): void => {
        body.removeEventListener('pointermove', onMove);
        body.removeEventListener('pointerup', onUp);
        body.removeEventListener('pointercancel', onUp);
      };
      body.addEventListener('pointermove', onMove);
      body.addEventListener('pointerup', onUp);
      body.addEventListener('pointercancel', onUp);
    });
  }

  /** Public so hosts can set the initial state (e.g. collapsed in a dialog). */
  setMinimapCollapsed(collapsed: boolean): void {
    const el = this.minimapEl;
    if (!el) return;
    el.dataset.collapsed = collapsed ? 'true' : 'false';
    const toggle = el.querySelector<HTMLElement>('.ff-minimap-toggle');
    if (toggle) {
      toggle.textContent = collapsed ? '▸' : '▾';
      toggle.title = collapsed ? 'Expand' : 'Minimize';
    }
    if (!collapsed) this.scheduleMinimapRedraw();
  }

  private toggleMinimapCollapsed(): void {
    if (this.minimapEl) this.setMinimapCollapsed(this.minimapEl.dataset.collapsed !== 'true');
  }

  /** Read the fit transform stashed on the svg by the last redraw. */
  private readMinimapFit(): {scale: number; offsetX: number; offsetY: number; minX: number; minY: number} | null {
    const svg = this.minimapSvg;
    if (!svg || svg.dataset.scale === undefined) return null;
    return {
      scale: parseFloat(svg.dataset.scale),
      offsetX: parseFloat(svg.dataset.offsetX!),
      offsetY: parseFloat(svg.dataset.offsetY!),
      minX: parseFloat(svg.dataset.minX!),
      minY: parseFloat(svg.dataset.minY!),
    };
  }

  refreshMinimap(): void {
    this.scheduleMinimapRedraw();
  }

  private scheduleMinimapRedraw(): void {
    if (!this.minimapEl) return;
    // Hide on an empty canvas — before the collapsed/scheduled early-returns.
    this.minimapEl.style.display = this.editor.getNodes().length === 0 ? 'none' : '';
    if (this.minimapRedrawScheduled) return;
    if (this.minimapEl.dataset.collapsed === 'true') return;
    this.minimapRedrawScheduled = true;
    requestAnimationFrame(() => {
      this.minimapRedrawScheduled = false;
      this.redrawMinimap();
    });
  }

  private redrawMinimap(): void {
    const svg = this.minimapSvg;
    if (!svg) return;
    while (svg.firstChild) svg.removeChild(svg.firstChild);

    const nodes = this.editor.getNodes();
    const pad = 8;
    if (nodes.length === 0) {
      delete svg.dataset.scale;
      return;
    }

    let minX = Infinity; let minY = Infinity; let maxX = -Infinity; let maxY = -Infinity;
    const boxes: Array<{x: number; y: number; w: number; h: number; color: string}> = [];
    for (const node of nodes) {
      // Strip rows track the viewport; hidden members draw as their group's card.
      if (node.dgNodeType === 'output' || this.minimizedGroupOf(node.id)) continue;
      const sz = this.measureNode(node.id);
      const color = (node as unknown as {color?: string}).color ?? '#90a4ae';
      boxes.push({x: node.pos.x, y: node.pos.y, w: sz.w, h: sz.h, color});
      minX = Math.min(minX, node.pos.x);
      minY = Math.min(minY, node.pos.y);
      maxX = Math.max(maxX, node.pos.x + sz.w);
      maxY = Math.max(maxY, node.pos.y + sz.h);
    }
    for (const g of this.groups.values()) {
      if (!g.minimized) continue;
      const w = g.element.offsetWidth || 180; const h = g.element.offsetHeight || 40;
      boxes.push({x: g.pos.x, y: g.pos.y, w, h, color: '#607d8b'});
      minX = Math.min(minX, g.pos.x);
      minY = Math.min(minY, g.pos.y);
      maxX = Math.max(maxX, g.pos.x + w);
      maxY = Math.max(maxY, g.pos.y + h);
    }
    if (!Number.isFinite(minX)) {
      delete svg.dataset.scale;
      return;
    }

    const graphW = Math.max(1, maxX - minX);
    const graphH = Math.max(1, maxY - minY);
    const scale = Math.min((this.minimapW - 2 * pad) / graphW, (this.minimapH - 2 * pad) / graphH);
    const offsetX = (this.minimapW - graphW * scale) / 2 - minX * scale;
    const offsetY = (this.minimapH - graphH * scale) / 2 - minY * scale;
    svg.dataset.scale = String(scale);
    svg.dataset.offsetX = String(offsetX);
    svg.dataset.offsetY = String(offsetY);
    svg.dataset.minX = String(minX);
    svg.dataset.minY = String(minY);

    const toMapX = (cx: number): number => cx * scale + offsetX;
    const toMapY = (cy: number): number => cy * scale + offsetY;

    for (const b of boxes) {
      const r = document.createElementNS('http://www.w3.org/2000/svg', 'rect');
      r.setAttribute('x', String(toMapX(b.x)));
      r.setAttribute('y', String(toMapY(b.y)));
      r.setAttribute('width', String(Math.max(2, b.w * scale)));
      r.setAttribute('height', String(Math.max(2, b.h * scale)));
      r.setAttribute('rx', '1.5');
      r.setAttribute('fill', b.color);
      r.setAttribute('class', 'ff-minimap-node');
      svg.appendChild(r);
    }

    const t = this.area.area.transform;
    const cont = this.container.getBoundingClientRect();
    const vx = -t.x / t.k; const vy = -t.y / t.k;
    const vw = cont.width / t.k; const vh = cont.height / t.k;
    const vp = document.createElementNS('http://www.w3.org/2000/svg', 'rect');
    vp.setAttribute('x', String(toMapX(vx)));
    vp.setAttribute('y', String(toMapY(vy)));
    vp.setAttribute('width', String(Math.max(0, vw * scale)));
    vp.setAttribute('height', String(Math.max(0, vh * scale)));
    vp.setAttribute('class', 'ff-minimap-viewport');
    svg.appendChild(vp);
  }

  /** Screen px — keep in sync with the `.ff-output-strip-chips` / `.ff-output-row`
   *  CSS; also drive the analytic wire-endpoint math in {@link chipSocketPos}. */
  private static readonly STRIP_CHIP_GAP = 6;
  private static readonly STRIP_CHIP_H = 24;

  /** Keyboard movement (canvas units — zoom-independent, like a drag). */
  private static readonly ARROW_DELTAS: Record<string, [number, number]> = {
    ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1],
  };
  private static readonly NODE_NUDGE_STEP = 10;
  /** Screen px. */
  private static readonly CANVAS_PAN_STEP = 60;

  private installOutputStrip(): void {
    const strip = document.createElement('div');
    strip.className = 'ff-output-strip';
    setTid(strip, 'output-strip');
    strip.title = 'Flow outputs — drag any output socket here to publish its value';

    const chips = document.createElement('div');
    chips.className = 'ff-output-strip-chips';
    strip.appendChild(chips);
    this.stripChipsEl = chips;

    const header = document.createElement('div');
    header.className = 'ff-output-strip-header';
    header.textContent = 'Outputs';
    strip.appendChild(header);

    strip.addEventListener('click', (ev) => {
      // A reorder-drag ends in a `click` on the released chip — swallow it.
      if (this.suppressChipClick) {
        this.suppressChipClick = false;
        return;
      }
      const chip = (ev.target as HTMLElement | null)?.closest('[data-node-id]') as HTMLElement | null;
      const id = chip?.dataset.nodeId;
      if (!id) return;
      // Re-clicking the sole-selected current chip changes nothing — same host
      // veto as `nodepicked`.
      const accumulate = ev.ctrlKey || ev.metaKey;
      const node = this.editor.getNode(id);
      if (node && (node as unknown as {selected?: boolean}).selected === true &&
          this.lastPickedId === id &&
          (accumulate || this.getSelectedNodeIds().length === 1) &&
          (this.callbacks.isNodeContextCurrent?.(node) ?? true)) return;
      void this.selectNode(id, accumulate);
    });
    strip.addEventListener('contextmenu', (ev) => {
      const chip = (ev.target as HTMLElement | null)?.closest('[data-node-id]') as HTMLElement | null;
      const node = chip?.dataset.nodeId ? this.editor.getNode(chip.dataset.nodeId) : undefined;
      if (!node) return;
      ev.preventDefault();
      ev.stopPropagation();
      this.showNodeContextMenu(ev, node);
    });
    strip.addEventListener('pointerdown', (ev) => this.beginChipReorder(ev));

    this.canvasWrap.appendChild(strip); // after canvasEl → right column
    this.outputStripEl = strip;

    this.stripResizeObserver = new ResizeObserver(() => this.scheduleStripSync(false));
    this.stripResizeObserver.observe(this.canvasEl);
    this.scheduleStripSync(true);
  }

  /** Coalesced per tick. Microtask — not rAF — so wire endpoints update within
   *  the same frame and never visibly lag a pan. */
  private scheduleStripSync(render: boolean): void {
    if (render) this.stripRenderPending = true;
    if (!this.outputStripEl || this.stripSyncScheduled) return;
    this.stripSyncScheduled = true;
    queueMicrotask(() => {
      this.stripSyncScheduled = false;
      const doRender = this.stripRenderPending;
      this.stripRenderPending = false;
      this.syncOutputStrip(doRender);
    });
  }

  private syncOutputStrip(render: boolean): void {
    const strip = this.outputStripEl;
    const chips = this.stripChipsEl;
    if (!strip || !chips) return;
    const rows = this.outputNodes();
    strip.dataset.empty = rows.length === 0 ? 'true' : 'false';
    if (render) {
      chips.textContent = '';
      for (const n of rows) chips.appendChild(this.buildChip(n));
    }
    this.notifyChipSockets();
  }

  /** Output nodes in strip order — the flow's single source of output order. */
  getOutputNodes(): FlowNode[] {
    return this.editor.getNodes().filter((n) => n.dgNodeType === 'output')
      .sort((a, b) => outputOrderRank(a) - outputOrderRank(b));
  }

  private outputNodes(): FlowNode[] {
    return this.getOutputNodes();
  }

  /** Drag a chip vertically to reorder outputs; a sub-threshold press stays a click. */
  private beginChipReorder(ev: PointerEvent): void {
    if (ev.button !== 0) return;
    const chips = this.stripChipsEl;
    const chip = (ev.target as HTMLElement | null)?.closest('.ff-output-row') as HTMLElement | null;
    if (!chips || !chip?.dataset.nodeId || chips.children.length < 2) return;
    const startY = ev.clientY;
    const grabOffset = ev.clientY - chip.getBoundingClientRect().top;
    /** Untransformed slot top — re-measured after every re-insertion. */
    let staticTop = 0;
    let dragging = false;
    const onMove = (e: PointerEvent): void => {
      if (!dragging) {
        if (Math.abs(e.clientY - startY) < 5) return;
        dragging = true;
        chip.classList.add('ff-output-row-dragging');
        document.body.style.cursor = 'grabbing';
        staticTop = chip.getBoundingClientRect().top;
      }
      // Live re-insertion, DOM-only while the drag lasts; the model commits on release.
      const next = (Array.from(chips.children) as HTMLElement[])
        .filter((c) => c !== chip)
        .find((c) => {
          const r = c.getBoundingClientRect();
          return e.clientY < r.top + r.height / 2;
        }) ?? null;
      if (next !== chip.nextElementSibling || (next === null && chips.lastElementChild !== chip)) {
        chips.insertBefore(chip, next);
        chip.style.transform = ''; // measure the new slot untransformed
        staticTop = chip.getBoundingClientRect().top;
      }
      // Between slot changes the chip visibly follows the pointer.
      chip.style.transform = `translateY(${e.clientY - grabOffset - staticTop}px)`;
    };
    const onUp = (): void => {
      window.removeEventListener('pointermove', onMove);
      window.removeEventListener('pointercancel', onUp);
      if (!dragging) return;
      dragging = false; // idempotent — cancel and a late release can both land here
      chip.classList.remove('ff-output-row-dragging');
      chip.style.transform = '';
      document.body.style.cursor = '';
      // The release's `click` dispatches synchronously after pointerup — self-clear
      // so a release outside the strip can't leave the flag armed.
      this.suppressChipClick = true;
      setTimeout(() => this.suppressChipClick = false, 0);
      this.commitChipOrder();
    };
    window.addEventListener('pointermove', onMove);
    window.addEventListener('pointerup', onUp, {once: true});
    window.addEventListener('pointercancel', onUp, {once: true});
  }

  /** Persist the strip's DOM order as each output node's rank. */
  private commitChipOrder(): void {
    const chips = this.stripChipsEl;
    if (!chips) return;
    let changed = false;
    (Array.from(chips.children) as HTMLElement[]).forEach((el, i) => {
      const node = el.dataset.nodeId ? this.editor.getNode(el.dataset.nodeId) : undefined;
      if (node && node.properties['outputOrder'] !== i) {
        node.properties['outputOrder'] = i;
        changed = true;
      }
    });
    if (!changed) return;
    this.scheduleStripSync(true);
    this.callbacks.onGraphChanged?.();
  }

  /** In-place attribute update, never a rebuild — replacing the pressed chip
   *  mid-gesture would swallow its `click`. Deferred a microtask so the async
   *  selection calls have landed. */
  private refreshChipSelection(): void {
    queueMicrotask(() => {
      const chips = this.stripChipsEl;
      if (!chips) return;
      for (const el of Array.from(chips.children) as HTMLElement[]) {
        const node = el.dataset.nodeId ? this.editor.getNode(el.dataset.nodeId) : undefined;
        el.dataset.selected = (node as {selected?: boolean} | undefined)?.selected ? 'true' : 'false';
      }
    });
  }

  /** One chip carries the same identity attributes as a canvas node card, so
   *  hints, drops, and tests address chips exactly like nodes. */
  private buildChip(node: FlowNode): HTMLElement {
    const inputKeys = Object.keys(node.inputs).filter((k) => !isExecKey(k));
    const boundKey = inputKeys.find((k) => this.isSocketConnected(node.id, 'input', k));
    const paramName = String(node.properties['paramName'] ?? '') || node.label;
    const typeText = String(node.properties['outputType'] ?? node.dgOutputType ?? 'dynamic');
    const dgStatus = (node as unknown as {dgStatus?: string}).dgStatus ?? 'idle';
    const statusText = node.statusTip || node.statusText;

    const el = document.createElement('div');
    el.className = 'ff-node ff-output-row';
    setTid(el, 'node');
    el.dataset.nodeId = node.id;
    el.dataset.nodeType = 'output';
    el.dataset.nodeTypeName = node.dgTypeName ?? '';
    el.dataset.nodeLabel = node.label;
    el.dataset.selected = (node as {selected?: boolean}).selected ? 'true' : 'false';
    el.dataset.status = dgStatus;
    el.dataset.bound = boundKey ? 'true' : 'false';

    let source: string | null = null;
    if (boundKey) {
      const src = this.getInputSource(node.id, boundKey);
      if (src) {
        const slot = src.node.outputs[src.outputKey] as {label?: string} | undefined;
        // A pass-through's label is just '→' — name it after its input instead.
        source = `${src.node.label} › ${src.outputKey.endsWith('__pt') ?
          `${src.outputKey.slice(0, -'__pt'.length)} (pass-through)` :
          (slot?.label ?? src.outputKey)}`;
      }
    }
    el.title = `Flow output "${paramName}" (${typeText})\n` +
      (source ? `← ${source}` : 'Not connected yet — wire any output socket into it') +
      (statusText ? `\n${statusText}` : '');

    for (const key of inputKeys) {
      const wrap = document.createElement('span');
      wrap.className = 'ff-output-row-socket';
      wrap.dataset.testid = tid('socket-input', key);
      const dot = document.createElement('span');
      dot.className = 'ff-socket ff-output-chip-socket';
      const slot = node.inputs[key] as {socket: TypedSocket} | undefined;
      dot.style.setProperty('--socket-color', getSlotColor(slot?.socket.dgType ?? 'dynamic'));
      wrap.appendChild(dot);
      el.appendChild(wrap);
    }

    const letter = document.createElement('span');
    letter.className = 'ff-output-row-letter';
    letter.dataset.testid = tid('output-row-letter');
    letter.style.color = getSlotColor(typeText);
    letter.textContent = getSlotLetter(typeText);
    el.appendChild(letter);
    return el;
  }

  /** Wire endpoint for an output-node socket: the canvas' right edge at the
   *  chip's row (chips are vertically centered as a group). */
  private chipSocketPos(nodeId: string): {x: number; y: number} {
    const rows = this.outputNodes();
    const i = Math.max(0, rows.findIndex((n) => n.id === nodeId));
    const t = this.area.area.transform;
    const yPx = this.canvasEl.clientHeight / 2 +
      (i - (rows.length - 1) / 2) * (FlowEditor.STRIP_CHIP_H + FlowEditor.STRIP_CHIP_GAP);
    return {x: (this.canvasEl.clientWidth - t.x) / t.k, y: (yPx - t.y) / t.k};
  }

  private listenChipSocket(nodeId: string, onChange: (pos: {x: number; y: number}) => void): () => void {
    let subs = this.chipSocketSubs.get(nodeId);
    if (!subs) {
      subs = new Set();
      this.chipSocketSubs.set(nodeId, subs);
    }
    subs.add(onChange);
    onChange(this.chipSocketPos(nodeId));
    return () => void this.chipSocketSubs.get(nodeId)?.delete(onChange);
  }

  private notifyChipSockets(): void {
    for (const [nodeId, subs] of this.chipSocketSubs) {
      if (subs.size === 0) continue;
      const pos = this.chipSocketPos(nodeId);
      for (const cb of subs) cb(pos);
    }
  }

  private stripContains(clientX: number, clientY: number): boolean {
    const strip = this.outputStripEl;
    if (!strip) return false;
    const r = strip.getBoundingClientRect();
    return clientX >= r.left && clientX <= r.right && clientY >= r.top && clientY <= r.bottom;
  }

  /** Publish a dragged output as a flow output: create the matching output node,
   *  name it after the source slot, and wire it up. */
  private async bindOutputToStrip(src: {nodeId: string; outputKey: string; dgType: string}): Promise<void> {
    const {createNode} = await import('./node-factory');
    const isTable = src.dgType === 'dataframe';
    const node = createNode(isTable ? 'Outputs/Table Output' : 'Outputs/Value Output');
    if (!node) return;
    node.properties['paramName'] = this.uniqueOutputParamName(src.outputKey);
    await this.editor.addNode(node);
    await this.addConnectionByKeys(src.nodeId, src.outputKey, node.id, isTable ? 'table' : 'value');
  }

  private uniqueOutputParamName(outputKey: string): string {
    let base = outputKey.replace(/__pt$/, '').replace(/[^a-zA-Z0-9_]/g, '');
    if (!/^[a-zA-Z_]/.test(base) || isReservedName(base)) base = 'result';
    const taken = new Set(this.editor.getNodes()
      .filter((n) => n.dgNodeType === 'output')
      .map((n) => String(n.properties['paramName'] ?? '')));
    if (!taken.has(base)) return base;
    for (let i = 2; ; i++)
      if (!taken.has(`${base}${i}`)) return `${base}${i}`;
  }

  /** Orphan-output checks are held while a connection drag is in flight — a
   *  re-route removes the wire before re-adding it, and an eager check would
   *  kill the output node under the user's cursor. */
  private pendingOrphanOutputIds = new Set<string>();
  private connectionDragActive = false;

  /** Queue both endpoints; a connection-less output node is removed at flush time. */
  private scheduleOrphanOutputCheck(...nodeIds: string[]): void {
    for (const id of nodeIds) this.pendingOrphanOutputIds.add(id);
    setTimeout(() => this.flushOrphanOutputCheck(), 0);
  }

  private flushOrphanOutputCheck(): void {
    if (this.connectionDragActive || this.pendingOrphanOutputIds.size === 0) return;
    const ids = [...this.pendingOrphanOutputIds];
    this.pendingOrphanOutputIds.clear();
    for (const id of ids) {
      const node = this.editor.getNode(id);
      if (!node || node.dgNodeType !== 'output') continue;
      if (this.editor.getConnections().some((c) => c.source === id || c.target === id)) continue;
      void this.removeNode(id);
    }
  }

  /** Hook the connection plugin's `connectionpick`/`connectiondrop` signals —
   *  raw DOM pointerup never reaches us (the plugin captures the gesture first). */
  private installSuggestionMenu(): void {
    let lastPointer = {x: 0, y: 0};
    const trackPointer = (e: PointerEvent): void => {
      lastPointer = {x: e.clientX, y: e.clientY};
    };
    this.suggestPointerMove = trackPointer;
    window.addEventListener('pointermove', this.suggestPointerMove, true);
    // Safety net for picks that end without a `connectiondrop` (Esc). Idempotent.
    this.suggestPointerUp = (): void => {
      this.endConnectHints();
      if (this.connectionDragActive) {
        this.connectionDragActive = false;
        setTimeout(() => this.flushOrphanOutputCheck(), 0);
      }
    };
    window.addEventListener('pointerup', this.suggestPointerUp, true);

    this.connection.addPipe((context) => {
      const c = context as {type: string; data: any};
      if (c.type === 'connectionpick') {
        // Right-click also fires connectionpick — unguarded it would arm and
        // then accidentally open the suggestion menu.
        if (this.lastPointerButton !== 0) {
          this.dragOutSource = null;
          this.dragInSource = null;
          return context;
        }
        const sock = c.data.socket as {nodeId: string; key: string; side: 'input' | 'output'};
        // A pick can be a re-route of an existing wire (removed on pick,
        // re-added on drop) — hold the orphan-output check until the drop.
        this.connectionDragActive = true;
        this.beginConnectHints(sock.nodeId, sock.key, sock.side);
        const node = this.editor.getNode(sock.nodeId);
        if (sock.side === 'output') {
          this.dragInSource = null;
          const slot = node?.outputs[sock.key] as {socket: TypedSocket} | undefined;
          if (node && slot)
            this.dragOutSource = {nodeId: sock.nodeId, outputKey: sock.key, dgType: slot.socket.dgType};
        } else {
          // Input-side pick arms the reverse drop-on-node shortcut.
          this.dragOutSource = null;
          const slot = node?.inputs[sock.key] as {socket: TypedSocket} | undefined;
          this.dragInSource = (node && slot) ?
            {nodeId: sock.nodeId, inputKey: sock.key, dgType: slot.socket.dgType} : null;
        }
      }
      if (c.type === 'connectiondrop') {
        this.endConnectHints();
        // Gesture over — flush the orphan check; a tick's grace lets a re-add land first.
        this.connectionDragActive = false;
        setTimeout(() => this.flushOrphanOutputCheck(), 0);
        const data = c.data as {created: boolean; socket: {nodeId: string} | null};
        const srcOut = this.dragOutSource;
        const srcIn = this.dragInSource;
        this.dragOutSource = null;
        this.dragInSource = null;
        if (!srcOut && !srcIn) return context;
        // They aimed at a specific socket (accepted or type-rejected) — don't
        // second-guess them.
        if (data.created || data.socket) return context;
        // Missed every socket: node body → connect the obvious slot; empty
        // canvas → suggestion menu for the matching direction.
        if (srcOut) void this.handleOutputDrop(srcOut, lastPointer.x, lastPointer.y);
        else if (srcIn) void this.handleInputDrop(srcIn, lastPointer.x, lastPointer.y);
      }
      return context;
    });
  }

  private nodeEl(nodeId: string): HTMLElement | null {
    return this.container.querySelector(`.ff-node[data-node-id="${CSS.escape(nodeId)}"]`);
  }

  private async handleOutputDrop(
    src: {nodeId: string; outputKey: string; dgType: string}, x: number, y: number,
  ): Promise<void> {
    // elementsFromPoint so a transient overlay doesn't hide the node.
    const stack = document.elementsFromPoint(x, y) as HTMLElement[];
    let nodeEl: HTMLElement | null = null;
    for (const el of stack) {
      const n = el.closest?.('.ff-node') as HTMLElement | null;
      if (n) {nodeEl = n; break;}
    }
    const targetNodeId = nodeEl?.dataset.nodeId;
    if (targetNodeId && targetNodeId !== src.nodeId) {
      // An order drag connects straight to the target's exec-in (always present,
      // accepts many predecessors); duplicates are skipped.
      const key = isExecKey(src.outputKey) ?
        (this.hasConnection(src.nodeId, src.outputKey, targetNodeId, EXEC_IN_KEY) ? null : EXEC_IN_KEY) :
        this.soleCompatibleInput(src.nodeId, src.outputKey, targetNodeId);
      // Zero or several candidates → don't guess, don't pop the menu.
      if (key) await this.addConnectionByKeys(src.nodeId, src.outputKey, targetNodeId, key);
      return;
    }
    // No suggestion menu for order drags — an empty-canvas drop is a no-op.
    if (isExecKey(src.outputKey)) return;
    // Strip backdrop drop publishes the value; drops ON a row were handled above.
    if (this.stripContains(x, y)) {
      await this.bindOutputToStrip(src);
      return;
    }
    await this.openSuggestionMenu(x, y, src);
  }

  private hasConnection(source: string, sourceOutput: string, target: string, targetInput: string): boolean {
    return this.editor.getConnections().some((c) => c.source === source &&
      String(c.sourceOutput) === sourceOutput && c.target === target && String(c.targetInput) === targetInput);
  }

  private async handleInputDrop(
    src: {nodeId: string; inputKey: string; dgType: string}, x: number, y: number,
  ): Promise<void> {
    const stack = document.elementsFromPoint(x, y) as HTMLElement[];
    let nodeEl: HTMLElement | null = null;
    for (const el of stack) {
      const n = el.closest?.('.ff-node') as HTMLElement | null;
      if (n) {
        nodeEl = n;
        break;
      }
    }
    const sourceNodeId = nodeEl?.dataset.nodeId;
    if (sourceNodeId && sourceNodeId !== src.nodeId) {
      // Order drag out of an exec-in: the dropped-on node becomes the predecessor.
      const key = isExecKey(src.inputKey) ?
        (this.hasConnection(sourceNodeId, EXEC_OUT_KEY, src.nodeId, src.inputKey) ? null : EXEC_OUT_KEY) :
        this.soleCompatibleOutput(src.nodeId, src.inputKey, sourceNodeId);
      if (key) await this.addConnectionByKeys(sourceNodeId, key, src.nodeId, src.inputKey);
      return;
    }
    if (!sourceNodeId && !isExecKey(src.inputKey)) await this.openReverseSuggestionMenu(x, y, src);
  }

  /** Input drag on empty canvas: offer node types producing this type, create
   *  the pick at the drop point, and wire it into the dragged input. */
  private async openReverseSuggestionMenu(
    clientX: number, clientY: number,
    target: {nodeId: string; inputKey: string; dgType: string},
  ): Promise<void> {
    const {findNodeTypesProducingOutput, createNode} = await import('./node-factory');
    const nodes = this.editor.getNodes();
    const candidates = findNodeTypesProducingOutput(target.dgType, {
      sourcePackageName: this.editor.getNode(target.nodeId)?.dgPackageName,
      graphPackageNames: nodes.map((n) => n.dgPackageName).filter(Boolean),
      graphFuncNames: nodes.map((n) => n.dgFunc?.name ?? '').filter(Boolean),
      // A function-input drag leads with Property Input — it will mimic this parameter.
      targetIsFuncInput: this.editor.getNode(target.nodeId)?.dgFunc != null,
    });
    if (candidates.length === 0) return;

    const choice = await this.promptSuggestion(clientX, clientY, candidates);
    if (!choice) return;

    const node = createNode(choice);
    if (!node) return;
    const {x, y} = this.screenToCanvas(clientX, clientY);
    await this.addNodeAt(node, x, y);

    // Auto-connect — a real output wins over a pass-through.
    const targetSocket = (this.editor.getNode(target.nodeId)?.inputs[target.inputKey] as
      {socket: TypedSocket} | undefined)?.socket;
    if (!targetSocket) return;
    let realKey: string | null = null;
    let ptKey: string | null = null;
    for (const [key, out] of Object.entries(node.outputs) as Array<[string, {socket: TypedSocket} | undefined]>) {
      if (!out || isExecKey(key)) continue;
      if (!out.socket.isCompatibleWith(targetSocket)) continue;
      if (key.endsWith('__pt')) {
        if (!ptKey) ptKey = key;
      } else {
        realKey = key;
        break;
      }
    }
    const outKey = realKey ?? ptKey;
    if (outKey) await this.addConnectionByKeys(node.id, outKey, target.nodeId, target.inputKey);
  }

  /** The one output on `sourceNodeId` that can drive the dragged input — a sole
   *  compatible real output wins over a sole pass-through; ambiguity → null.
   *  Already-wired outputs stay eligible (an output feeds many consumers). */
  soleCompatibleOutput(dragNodeId: string, dragInputKey: string, sourceNodeId: string): string | null {
    const inSocket = (this.editor.getNode(dragNodeId)?.inputs[dragInputKey] as
      {socket: TypedSocket} | undefined)?.socket;
    const sourceNode = this.editor.getNode(sourceNodeId);
    if (!inSocket || !sourceNode) return null;
    const real: string[] = [];
    const passthrough: string[] = [];
    for (const [key, out] of Object.entries(sourceNode.outputs) as
      Array<[string, {socket: TypedSocket} | undefined]>) {
      if (!out || isExecKey(key)) continue;
      if (!out.socket.isCompatibleWith(inSocket)) continue;
      (key.endsWith('__pt') ? passthrough : real).push(key);
    }
    if (real.length === 1) return real[0];
    if (real.length === 0 && passthrough.length === 1) return passthrough[0];
    return null;
  }

  /** The single compatible, unwired input on the target — null when zero or several. */
  soleCompatibleInput(srcNodeId: string, srcOutputKey: string, targetNodeId: string): string | null {
    const srcSocket = (this.editor.getNode(srcNodeId)?.outputs[srcOutputKey] as
      {socket: TypedSocket} | undefined)?.socket;
    const targetNode = this.editor.getNode(targetNodeId);
    if (!srcSocket || !targetNode) return null;
    const candidates: string[] = [];
    for (const [key, input] of Object.entries(targetNode.inputs) as Array<[string, {socket: TypedSocket} | undefined]>) {
      if (!input || isExecKey(key)) continue;
      if (!srcSocket.isCompatibleWith(input.socket)) continue;
      if (this.isInputConnected(targetNodeId, key)) continue;
      candidates.push(key);
    }
    return candidates.length === 1 ? candidates[0] : null;
  }

  /** Dim the canvas and highlight the sockets a pick from `srcKey` can legally
   *  connect to. */
  private beginConnectHints(srcNodeId: string, srcKey: string, srcSide: 'input' | 'output'): void {
    this.endConnectHints();
    const srcNode = this.editor.getNode(srcNodeId);
    const srcSlot = (srcSide === 'output' ? srcNode?.outputs[srcKey] : srcNode?.inputs[srcKey]) as
      {socket: TypedSocket} | undefined;
    const srcSocket = srcSlot?.socket;
    if (!srcSocket) return;
    this.container.classList.add('ff-connecting');
    // Keep the normally hover-only exec squares visible for the whole order drag.
    if (isExecKey(srcKey))
      this.container.classList.add('ff-connecting-order');
    // A data-output drag can always land on the Outputs strip — light it up.
    if (srcSide === 'output' && !isExecKey(srcKey))
      this.outputStripEl?.classList.add('ff-strip-droptarget');
    this.nodeEl(srcNodeId)?.classList.add('ff-node-source');
    const targetSide: 'input' | 'output' = srcSide === 'output' ? 'input' : 'output';
    if (isExecKey(srcKey)) {
      // Any node is a legal run-order neighbor — light its opposite exec square.
      const targetTid = targetSide === 'input' ? tid('exec-in') : tid('exec-out');
      for (const node of this.editor.getNodes()) {
        if (node.id === srcNodeId) continue;
        const nodeEl = this.nodeEl(node.id);
        if (!nodeEl) continue;
        nodeEl.querySelector(`[data-testid="${targetTid}"]`)?.classList.add('ff-socket-compat');
        nodeEl.classList.add('ff-node-compat');
      }
      return;
    }
    for (const node of this.editor.getNodes()) {
      if (node.id === srcNodeId) continue;
      const nodeEl = this.nodeEl(node.id);
      if (!nodeEl) continue;
      const slots = (targetSide === 'input' ? node.inputs : node.outputs) as
        Record<string, {socket: TypedSocket} | undefined>;
      let nodeCompat = false;
      for (const [key, slot] of Object.entries(slots)) {
        if (!slot || isExecKey(key)) continue;
        const ok = srcSide === 'output' ?
          srcSocket.isCompatibleWith(slot.socket) :
          slot.socket.isCompatibleWith(srcSocket);
        if (!ok) continue;
        nodeCompat = true;
        nodeEl.querySelector(`[data-testid="${tid('socket-' + targetSide, key)}"]`)
          ?.classList.add('ff-socket-compat');
      }
      if (nodeCompat) nodeEl.classList.add('ff-node-compat');
    }
  }

  /** Remove every connect-mode hint class. Idempotent. */
  private endConnectHints(): void {
    this.outputStripEl?.classList.remove('ff-strip-droptarget');
    if (!this.container.classList.contains('ff-connecting')) return;
    this.container.classList.remove('ff-connecting', 'ff-connecting-order');
    this.container.querySelectorAll('.ff-node-source, .ff-node-compat, .ff-socket-compat')
      .forEach((el) => el.classList.remove('ff-node-source', 'ff-node-compat', 'ff-socket-compat'));
  }

  private async openSuggestionMenu(
    clientX: number, clientY: number,
    source: {nodeId: string; outputKey: string; dgType: string},
  ): Promise<void> {
    const {findNodeTypesAcceptingInput, prioritizeCandidates, createNode} = await import('./node-factory');
    const nodes = this.editor.getNodes();
    let candidates = findNodeTypesAcceptingInput(source.dgType, {
      sourcePackageName: this.editor.getNode(source.nodeId)?.dgPackageName,
      graphPackageNames: nodes.map((n) => n.dgPackageName).filter(Boolean),
      graphFuncNames: nodes.map((n) => n.dgFunc?.name ?? '').filter(Boolean),
    });
    if (candidates.length === 0) return;

    // Engine picks lead the list (the menu and the Suggestions pane must agree);
    // time-boxed so a slow context read never holds the popup back.
    const prefills = new Map<string, Record<string, unknown>>();
    if (this.callbacks.getSocketSuggestions) {
      try {
        const suggested = await Promise.race([
          this.callbacks.getSocketSuggestions(source.nodeId, source.outputKey),
          new Promise<SocketSuggestion[]>((res) => setTimeout(() => res([]), 600)),
        ]);
        candidates = prioritizeCandidates(candidates, suggested);
        for (const s of suggested) {
          if (s.prefill && !prefills.has(s.typeName)) prefills.set(s.typeName, s.prefill);
        }
      } catch {/* suggestions are advisory — the plain ranking stands */}
    }

    const choice = await this.promptSuggestion(clientX, clientY, candidates);
    if (!choice) return;

    const node = createNode(choice);
    if (!node) return;
    const {x, y} = this.screenToCanvas(clientX, clientY);
    await this.addNodeAt(node, x, y);

    const sourceSocket = (this.editor.getNode(source.nodeId)?.outputs[source.outputKey] as
      {socket: TypedSocket} | undefined)?.socket;
    if (!sourceSocket) return;
    let connectedKey: string | null = null;
    for (const [key, input] of Object.entries(node.inputs) as Array<[string, {socket: TypedSocket} | undefined]>) {
      if (!input) continue;
      if (sourceSocket.isCompatibleWith(input.socket)) {connectedKey = key; break;}
    }
    if (connectedKey)
      await this.addConnectionByKeys(source.nodeId, source.outputKey, node.id, connectedKey);

    // An engine pick carries its prefill, reported like a panel edit.
    const prefill = prefills.get(choice);
    if (prefill && Object.keys(prefill).length > 0) {
      for (const [k, v] of Object.entries(prefill)) node.inputValues[k] = v;
      await this.updateNode(node.id);
      this.notifyNodeParamsChanged(node.id);
    }
  }

  private hoverDocsEl: HTMLElement | null = null;
  private hoverDocsTimer: number | null = null;
  private hoverDocsNodeId: string | null = null;

  /** Hover card next to the node, shown after a delay; stays open while hovered. */
  private installHoverDocs(): void {
    const popup = document.createElement('div');
    popup.className = 'ff-hover-docs';
    setTid(popup, 'hover-docs');
    popup.style.display = 'none';
    document.body.appendChild(popup);
    this.hoverDocsEl = popup;

    popup.addEventListener('mouseenter', () => {
      if (this.hoverDocsTimer !== null) {
        clearTimeout(this.hoverDocsTimer);
        this.hoverDocsTimer = null;
      }
    });
    popup.addEventListener('mouseleave', () => this.hideHoverDocs());

    // Narrow trigger (the status circle) so docs don't pop on every node pass.
    this.container.addEventListener('mouseover', (ev) => {
      const target = ev.target as HTMLElement | null;
      if (!target?.classList?.contains('ff-node-status')) return;
      const nodeEl = target.closest('.ff-node') as HTMLElement | null;
      if (!nodeEl) return;
      const nodeId = nodeEl.dataset.nodeId;
      if (!nodeId || nodeId === this.hoverDocsNodeId) return;
      this.scheduleHoverDocs(nodeId, nodeEl);
    });

    this.container.addEventListener('mouseout', (ev) => {
      const fromEl = ev.target as HTMLElement | null;
      if (!fromEl?.classList?.contains('ff-node-status')) return;
      const toEl = ev.relatedTarget as HTMLElement | null;
      if (toEl && popup.contains(toEl)) return;
      this.hideHoverDocs();
    });
  }

  private scheduleHoverDocs(nodeId: string, nodeEl: HTMLElement): void {
    if (this.hoverDocsTimer !== null) clearTimeout(this.hoverDocsTimer);
    this.hoverDocsNodeId = nodeId;
    this.hoverDocsTimer = window.setTimeout(() => {
      this.showHoverDocs(nodeId, nodeEl);
    }, 500);
  }

  private showHoverDocs(nodeId: string, nodeEl: HTMLElement): void {
    const popup = this.hoverDocsEl;
    if (!popup) return;
    const node = this.editor.getNode(nodeId);
    if (!node) return;

    popup.innerHTML = '';

    const title = document.createElement('div');
    title.className = 'ff-hover-title';
    title.textContent = node.label;
    popup.appendChild(title);

    const badge = document.createElement('div');
    badge.className = 'ff-hover-badge';
    badge.textContent = node.dgNodeType ?? 'function';
    popup.appendChild(badge);

    const description = node.description ||
      (node.dgFunc?.description ?? '');
    if (description) {
      const desc = document.createElement('div');
      desc.className = 'ff-hover-desc';
      desc.textContent = description;
      popup.appendChild(desc);
    }

    if (node.dgFunc) {
      const fn = node.dgFunc;
      this.appendHoverParamSection(popup, 'Inputs', fn.inputs);
      this.appendHoverParamSection(popup, 'Outputs', fn.outputs);
    }

    popup.style.display = 'block';
    const nodeRect = nodeEl.getBoundingClientRect();
    const popupRect = popup.getBoundingClientRect();
    const vw = window.innerWidth, vh = window.innerHeight;
    let left = nodeRect.right + 12;
    if (left + popupRect.width > vw - 8)
      left = nodeRect.left - popupRect.width - 12;
    if (left < 8) left = 8;
    let top = nodeRect.top;
    if (top + popupRect.height > vh - 8)
      top = vh - popupRect.height - 8;
    if (top < 8) top = 8;
    popup.style.left = `${left}px`;
    popup.style.top = `${top}px`;
  }

  private appendHoverParamSection(
    popup: HTMLElement, title: string, params: Array<DG.Property>,
  ): void {
    if (params.length === 0) return;
    const sec = document.createElement('div');
    sec.className = 'ff-hover-section';
    const h = document.createElement('div');
    h.className = 'ff-hover-section-title';
    h.textContent = title;
    sec.appendChild(h);
    for (const p of params) {
      const row = document.createElement('div');
      row.className = 'ff-hover-row';
      row.textContent = `${p.name}: ${String(p.propertyType)}`;
      if (p.description) row.title = p.description;
      sec.appendChild(row);
    }
    popup.appendChild(sec);
  }

  private hideHoverDocs(): void {
    if (this.hoverDocsTimer !== null) {
      clearTimeout(this.hoverDocsTimer);
      this.hoverDocsTimer = null;
    }
    this.hoverDocsNodeId = null;
    if (this.hoverDocsEl) this.hoverDocsEl.style.display = 'none';
  }

  addAnnotation(opts: Partial<AnnotationDoc> = {}): FlowAnnotation {
    const ann = new FlowAnnotation(opts);
    this.annotations.set(ann.id, ann);
    const content = this.area.area.content;
    content.add(ann.element);
    // Insert at the start of the holder's children so nodes and wires paint on
    // top — z-index alone fails across transform-established stacking contexts.
    const firstChild = content.holder.firstChild;
    if (firstChild && firstChild !== ann.element)
      void content.reorder(ann.element, firstChild);
    this.installAnnotationInteractions(ann);
    this.callbacks.onGraphChanged?.();
    return ann;
  }

  removeAnnotation(id: string): void {
    const ann = this.annotations.get(id);
    if (!ann) return;
    if (this.activeAnnotationId === id) this.activeAnnotationId = null;
    this.annotations.delete(id);
    this.area.area.content.remove(ann.element);
    this.callbacks.onGraphChanged?.();
  }

  private setActiveAnnotation(id: string | null): void {
    if (this.activeAnnotationId === id) return;
    if (this.activeAnnotationId)
      this.annotations.get(this.activeAnnotationId)?.element.classList.remove('ff-annotation-active');
    this.activeAnnotationId = id;
    if (id) this.annotations.get(id)?.element.classList.add('ff-annotation-active');
  }

  getAnnotations(): FlowAnnotation[] {
    return Array.from(this.annotations.values());
  }

  /** Both setters fire onGraphChanged — a recolored/resized note is an unsaved change. */
  setAnnotationColor(id: string, bg: string): void {
    const ann = this.annotations.get(id);
    if (!ann || ann.color === bg) return;
    ann.color = bg;
    ann.applyColor();
    this.callbacks.onGraphChanged?.();
  }

  setAnnotationFontSize(id: string, size: number): void {
    const ann = this.annotations.get(id);
    if (!ann || ann.fontSize === size) return;
    ann.fontSize = size;
    ann.applyFont();
    this.callbacks.onGraphChanged?.();
  }

  setAnnotationPinned(id: string, pinned: boolean): void {
    const ann = this.annotations.get(id);
    if (!ann || ann.pinned === pinned) return;
    ann.pinned = pinned;
    ann.applyPinned();
    this.callbacks.onGraphChanged?.();
  }

  /** Everything an annotation drag carries. Computed at drag START — a stateless
   *  capture, so nothing has to be remembered or can go stale. */
  private annotationCargo(ann: FlowAnnotation): {
    nodes: Array<{id: string; start: {x: number; y: number}}>;
    annotations: Array<{ann: FlowAnnotation; start: {x: number; y: number}}>;
    groups: Array<{g: FlowGroup; start: {x: number; y: number}}>;
    waypoints: Array<{wp: {x: number; y: number}; start: {x: number; y: number}}>;
    connIds: string[];
  } {
    const x1 = ann.pos.x, y1 = ann.pos.y;
    const x2 = x1 + ann.size.w, y2 = y1 + ann.size.h;
    const nodes: Array<{id: string; start: {x: number; y: number}}> = [];
    const carried = new Set<string>();
    for (const node of this.editor.getNodes()) {
      // Members of a minimized group travel with their card, never individually.
      if (node.dgNodeType === 'output' || this.minimizedGroupOf(node.id)) continue;
      const sz = this.measureNode(node.id);
      const cx = node.pos.x + sz.w / 2, cy = node.pos.y + sz.h / 2;
      if (cx >= x1 && cx <= x2 && cy >= y1 && cy <= y2) {
        nodes.push({id: node.id, start: {...node.pos}});
        carried.add(node.id);
      }
    }
    const groups: Array<{g: FlowGroup; start: {x: number; y: number}}> = [];
    for (const g of this.groups.values()) {
      if (!g.minimized) continue;
      const w = g.element.offsetWidth || 180, h = g.element.offsetHeight || 40;
      const cx = g.pos.x + w / 2, cy = g.pos.y + h / 2;
      if (cx >= x1 && cx <= x2 && cy >= y1 && cy <= y2) {
        groups.push({g, start: {...g.pos}});
        for (const id of g.memberIds) {
          const n = this.editor.getNode(id);
          if (n) {
            nodes.push({id, start: {...n.pos}});
            carried.add(id);
          }
        }
      }
    }
    const annotations: Array<{ann: FlowAnnotation; start: {x: number; y: number}}> = [];
    for (const other of this.annotations.values()) {
      if (other === ann || other.pinned) continue;
      if (other.pos.x >= x1 && other.pos.y >= y1 &&
          other.pos.x + other.size.w <= x2 && other.pos.y + other.size.h <= y2)
        annotations.push({ann: other, start: {...other.pos}});
    }
    const waypoints: Array<{wp: {x: number; y: number}; start: {x: number; y: number}}> = [];
    const connIds: string[] = [];
    for (const c of this.editor.getConnections() as FlowConnection[]) {
      if (!c.waypoints || !carried.has(c.source) || !carried.has(c.target)) continue;
      connIds.push(c.id);
      for (const wp of c.waypoints) waypoints.push({wp, start: {...wp}});
    }
    return {nodes, annotations, groups, waypoints, connIds};
  }

  /** Pointer deltas are divided by zoom so visible movement matches the cursor. */
  private installAnnotationInteractions(ann: FlowAnnotation): void {
    const el = ann.element;
    const handle = ann.resizeHandle;
    const title = ann.titleEl;

    el.addEventListener('contextmenu', (ev) => {
      ev.preventDefault();
      ev.stopPropagation();
      const menu = DG.Menu.popup();
      // radioGroup, not bare check: one-of-many choices render as radio marks.
      const colorMenu = menu.group('Color');
      for (const c of ANNOTATION_COLORS) {
        colorMenu.item(c.name, () => this.setAnnotationColor(ann.id, c.bg), null,
          {check: c.bg === ann.color, radioGroup: 'ff-annotation-color'});
      }
      colorMenu.endGroup();
      const sizeMenu = menu.group('Title size');
      for (const s of ANNOTATION_TITLE_SIZES) {
        sizeMenu.item(s.name, () => this.setAnnotationFontSize(ann.id, s.size), null,
          {check: s.size === ann.fontSize, radioGroup: 'ff-annotation-title-size'});
      }
      sizeMenu.endGroup()
        .separator()
        .item('Pinned', () => this.setAnnotationPinned(ann.id, !ann.pinned), null, {check: ann.pinned})
        .separator()
        .item('Delete', () => this.removeAnnotation(ann.id))
        .show({causedBy: ev});
    });

    // stopPropagation so AreaPlugin doesn't pan.
    title.addEventListener('pointerdown', (ev) => {
      ev.stopPropagation();
      this.setActiveAnnotation(ann.id);
    });

    // Drag-to-move (body, not title, not handle).
    el.addEventListener('pointerdown', (ev) => {
      if (ev.button !== 0) return;
      this.setActiveAnnotation(ann.id);
      // Pinned: no move — and no stopPropagation, so the drag pans the canvas
      // (the whole point: navigating a zoomed-in view full of annotations).
      if (ann.pinned) return;
      const target = ev.target as HTMLElement | null;
      if (target && (target === title || title.contains(target))) return;
      if (target === handle) return;
      ev.preventDefault();
      ev.stopPropagation();
      const startPos = {...ann.pos};
      const startClient = {x: ev.clientX, y: ev.clientY};
      const cargo = this.annotationCargo(ann);
      // Synthetic pointers (tests) aren't active — capture is best-effort.
      try {el.setPointerCapture(ev.pointerId);} catch { /* no active pointer */ }
      const onMove = (e: PointerEvent): void => {
        const k = this.area.area.transform.k || 1;
        const dx = (e.clientX - startClient.x) / k;
        const dy = (e.clientY - startClient.y) / k;
        ann.pos.x = startPos.x + dx;
        ann.pos.y = startPos.y + dy;
        ann.applyPos();
        // Carried nodes are never "picked", so the snap interception skips them.
        for (const n of cargo.nodes)
          void this.area.translate(n.id, {x: n.start.x + dx, y: n.start.y + dy});
        for (const a of cargo.annotations) {
          a.ann.pos.x = a.start.x + dx;
          a.ann.pos.y = a.start.y + dy;
          a.ann.applyPos();
        }
        for (const gr of cargo.groups) {
          gr.g.pos = {x: gr.start.x + dx, y: gr.start.y + dy};
          gr.g.applyCardPos();
          this.notifyGroupSockets(gr.g);
        }
        for (const w of cargo.waypoints) {
          w.wp.x = w.start.x + dx;
          w.wp.y = w.start.y + dy;
        }
        for (const id of cargo.connIds) void this.area.update('connection', id);
      };
      const onUp = (): void => {
        el.removeEventListener('pointermove', onMove);
        el.removeEventListener('pointerup', onUp);
        el.removeEventListener('pointercancel', onUp);
      };
      el.addEventListener('pointermove', onMove);
      el.addEventListener('pointerup', onUp);
      el.addEventListener('pointercancel', onUp);
    });

    handle.addEventListener('pointerdown', (ev) => {
      if (ev.button !== 0 || ann.pinned) return;
      ev.preventDefault();
      ev.stopPropagation();
      const startSize = {...ann.size};
      const startClient = {x: ev.clientX, y: ev.clientY};
      try {handle.setPointerCapture(ev.pointerId);} catch { /* no active pointer */ }
      // Tiny floor only so the handle stays grabbable — deliberately no real lower bound.
      const minSize = 8;
      const onMove = (e: PointerEvent): void => {
        const k = this.area.area.transform.k || 1;
        ann.size.w = Math.max(minSize, startSize.w + (e.clientX - startClient.x) / k);
        ann.size.h = Math.max(minSize, startSize.h + (e.clientY - startClient.y) / k);
        ann.applySize();
      };
      const onUp = (): void => {
        handle.removeEventListener('pointermove', onMove);
        handle.removeEventListener('pointerup', onUp);
        handle.removeEventListener('pointercancel', onUp);
      };
      handle.addEventListener('pointermove', onMove);
      handle.addEventListener('pointerup', onUp);
      handle.addEventListener('pointercancel', onUp);
    });
  }

  /** Output nodes and already-grouped nodes are filtered out; an empty remainder
   *  aborts. `opts` carries deserialized state. */
  createGroup(memberIds: string[], opts: Partial<GroupDoc> = {}): FlowGroup | null {
    const ids = memberIds.filter((id) => {
      const n = this.editor.getNode(id);
      return !!n && n.dgNodeType !== 'output' && !this.groupOf(id);
    });
    if (ids.length === 0) return null;
    // A fresh group names itself after its first member ("Open File +2").
    if (!opts.title && ids.length > 0) {
      const first = String(this.editor.getNode(ids[0])?.label ?? '').split(':')[0].trim();
      if (first) opts = {...opts, title: ids.length > 1 ? `${first} +${ids.length - 1}` : first};
    }
    const g = new FlowGroup({...opts, memberIds: ids});
    this.groups.set(g.id, g);
    const content = this.area.area.content;
    content.add(g.element);
    // Behind the nodes and wires, like annotations.
    const firstChild = content.holder.firstChild;
    if (firstChild && firstChild !== g.element)
      void content.reorder(g.element, firstChild);
    this.installGroupInteractions(g);
    if (g.minimized) {
      this.setGroupHidden(g, true);
      g.applyMode();
      this.refreshGroupCard(g);
    } else {
      this.fitGroupFrame(g);
      // Member sizes settle when React mounts the views — refit shortly after.
      this.scheduleGroupRefit(g);
      setTimeout(() => {
        if (this.groups.has(g.id) && !g.minimized) this.fitGroupFrame(g);
      }, 300);
    }
    this.scheduleMinimapRedraw();
    this.callbacks.onGraphChanged?.();
    return g;
  }

  async createGroupFromSelection(): Promise<FlowGroup | null> {
    const ids = this.getSelectedNodeIds().filter((id) =>
      this.editor.getNode(id)?.dgNodeType !== 'output' && !this.groupOf(id));
    if (ids.length < 2) return null;
    const g = this.createGroup(ids);
    if (g) await this.unselectAllNodes();
    return g;
  }

  /** Dissolve a group — members stay where they are. */
  ungroup(id: string): void {
    const g = this.groups.get(id);
    if (!g) return;
    if (g.minimized) {
      g.minimized = false;
      this.setGroupHidden(g, false);
      for (const mid of g.memberIds) void this.area.update('node', mid);
    }
    this.groups.delete(id);
    this.area.area.content.remove(g.element);
    this.scheduleMinimapRedraw();
    this.callbacks.onGraphChanged?.();
  }

  async deleteGroupWithNodes(id: string): Promise<void> {
    const g = this.groups.get(id);
    if (!g) return;
    const ids = Array.from(g.memberIds);
    this.ungroup(id);
    await this.removeNodes(ids);
  }

  getGroups(): FlowGroup[] {
    return Array.from(this.groups.values());
  }

  getGroupById(id: string): FlowGroup | undefined {
    return this.groups.get(id);
  }

  /** The group a node belongs to (a node is in at most one group). */
  groupOf(nodeId: string): FlowGroup | undefined {
    for (const g of this.groups.values())
      if (g.memberIds.has(nodeId)) return g;
    return undefined;
  }

  private minimizedGroupOf(nodeId: string): FlowGroup | undefined {
    const g = this.groupOf(nodeId);
    return g?.minimized ? g : undefined;
  }

  /** The node stays put; a group left empty dissolves. */
  removeFromGroup(nodeId: string): void {
    const g = this.groupOf(nodeId);
    if (!g) return;
    g.memberIds.delete(nodeId);
    if (g.minimized) {
      this.setNodeHidden(nodeId, false);
      void this.area.update('node', nodeId);
    }
    if (g.memberIds.size === 0) {
      this.ungroup(g.id);
      return;
    }
    if (g.minimized) this.refreshGroupCard(g);
    else this.scheduleGroupRefit(g);
    this.callbacks.onGraphChanged?.();
  }

  async toggleGroupMinimized(id: string): Promise<void> {
    const g = this.groups.get(id);
    if (!g) return;
    if (g.minimized) await this.maximizeGroup(id);
    else await this.minimizeGroup(id);
  }

  /** Collapse the frame into a card: members and internal wires hide, boundary
   *  wires re-anchor to the card's edge dots. */
  async minimizeGroup(id: string): Promise<void> {
    const g = this.groups.get(id);
    if (!g || g.minimized) return;
    g.minimized = true;
    // Invisible nodes can't stay selected.
    for (const mid of g.memberIds) {
      const n = this.editor.getNode(mid) as {selected?: boolean} | undefined;
      if (n?.selected) await this.selectableApi.unselect(mid);
    }
    this.setGroupHidden(g, true);
    g.applyMode();
    this.refreshGroupCard(g);
    this.scheduleMinimapRedraw();
    this.callbacks.onSelectionChanged?.();
    this.callbacks.onGraphChanged?.();
  }

  /** Members reappear where they are — card drags translated them live. */
  async maximizeGroup(id: string): Promise<void> {
    const g = this.groups.get(id);
    if (!g || !g.minimized) return;
    g.minimized = false;
    this.setGroupHidden(g, false);
    g.applyMode();
    this.fitGroupFrame(g);
    // Re-render members so the DOM watcher re-measures and releases the card anchors.
    for (const mid of g.memberIds) void this.area.update('node', mid);
    this.scheduleMinimapRedraw();
    this.callbacks.onGraphChanged?.();
  }

  /** The wrapper element persists across React re-renders, so the class survives. */
  private setNodeHidden(nodeId: string, hidden: boolean): void {
    const views = (this.area as unknown as {nodeViews: Map<string, {element: HTMLElement}>}).nodeViews;
    views?.get(nodeId)?.element.classList.toggle('ff-group-hidden', hidden);
  }

  private connectionViewEl(connId: string): HTMLElement | null {
    const views = (this.area as unknown as {
      connectionViews?: Map<string, {element: HTMLElement}>;
    }).connectionViews;
    return views?.get(connId)?.element ??
      this.container.querySelector(`[data-connection-id="${CSS.escape(connId)}"]`);
  }

  private setGroupHidden(g: FlowGroup, hidden: boolean): void {
    for (const id of g.memberIds) this.setNodeHidden(id, hidden);
    for (const c of this.editor.getConnections()) {
      if (!g.memberIds.has(c.source) || !g.memberIds.has(c.target)) continue;
      this.connectionViewEl(c.id)?.classList.toggle('ff-group-hidden', hidden);
    }
  }

  /** Distinct member sockets with a boundary-crossing connection — each gets a
   *  dot row on the card. */
  private groupBoundarySockets(g: FlowGroup, side: 'input' | 'output'): Array<{nodeId: string; key: string}> {
    const result: Array<{nodeId: string; key: string}> = [];
    const seen = new Set<string>();
    for (const c of this.editor.getConnections()) {
      const memberEnd = side === 'input' ? c.target : c.source;
      const otherEnd = side === 'input' ? c.source : c.target;
      if (!g.memberIds.has(memberEnd) || g.memberIds.has(otherEnd)) continue;
      const key = side === 'input' ? String(c.targetInput) : String(c.sourceOutput);
      const dedupe = `${memberEnd}:${key}`;
      if (seen.has(dedupe)) continue;
      seen.add(dedupe);
      result.push({nodeId: memberEnd, key});
    }
    return result;
  }

  /** Wire anchor on the minimized card's edge — same math as `FlowGroup.renderDots`. */
  private groupSocketAnchor(
    g: FlowGroup, nodeId: string, side: 'input' | 'output', key: string,
  ): {x: number; y: number} {
    const rows = this.groupBoundarySockets(g, side);
    const i = Math.max(0, rows.findIndex((s) => s.nodeId === nodeId && s.key === key));
    const w = g.element.offsetWidth || 180;
    return {
      x: side === 'input' ? g.pos.x : g.pos.x + w,
      y: g.pos.y + GROUP_DOT_TOP + i * GROUP_DOT_STEP,
    };
  }

  /** Forwards DOM-measured positions while the node is visible; swallows them in
   *  favor of card-edge anchors while hidden (a display:none view measures at 0,0). */
  private listenGroupableSocket(
    nodeId: string, side: 'input' | 'output', key: string,
    onChange: (pos: {x: number; y: number}) => void,
    domWatcher: {listen(n: string, s: string, k: string, cb: (p: {x: number; y: number}) => void): () => void},
  ): () => void {
    let subs = this.groupSocketSubs.get(nodeId);
    if (!subs) {
      subs = new Set();
      this.groupSocketSubs.set(nodeId, subs);
    }
    const entry = {side, key, cb: onChange};
    subs.add(entry);
    const unsub = domWatcher.listen(nodeId, side, key, (pos) => {
      if (!this.minimizedGroupOf(nodeId)) onChange(pos);
    });
    const g = this.minimizedGroupOf(nodeId);
    if (g) onChange(this.groupSocketAnchor(g, nodeId, side, key));
    return () => {
      this.groupSocketSubs.get(nodeId)?.delete(entry);
      unsub();
    };
  }

  private notifyGroupSockets(g: FlowGroup): void {
    if (!g.minimized) return;
    for (const id of g.memberIds) {
      const subs = this.groupSocketSubs.get(id);
      if (!subs) continue;
      for (const e of subs) e.cb(this.groupSocketAnchor(g, id, e.side, e.key));
    }
  }

  private refreshGroupCard(g: FlowGroup): void {
    if (!g.minimized) return;
    g.renderDots(
      this.groupBoundarySockets(g, 'input').length,
      this.groupBoundarySockets(g, 'output').length,
    );
    this.setGroupHidden(g, true);
    this.notifyGroupSockets(g);
    this.refreshGroupStatus(g);
  }

  private refreshGroupStatus(g: FlowGroup): void {
    const statuses = Array.from(g.memberIds)
      .map((id) => (this.editor.getNode(id) as {dgStatus?: string} | undefined)?.dgStatus ?? 'idle');
    let status = 'idle';
    if (statuses.some((s) => s === 'running')) status = 'running';
    else if (statuses.some((s) => s === 'errored')) status = 'errored';
    else if (statuses.some((s) => s === 'stale' || s === 'skipped')) status = 'stale';
    else if (statuses.length > 0 && statuses.every((s) => s === 'completed')) status = 'completed';
    g.setStatus(status);
  }

  /** Keeps `g.pos` at the frame's top-left so minimizing collapses in place. */
  private fitGroupFrame(g: FlowGroup): void {
    if (g.minimized) return;
    let minX = Infinity; let minY = Infinity; let maxX = -Infinity; let maxY = -Infinity;
    for (const id of g.memberIds) {
      const n = this.editor.getNode(id);
      if (!n) continue;
      const sz = this.measureNode(id);
      minX = Math.min(minX, n.pos.x);
      minY = Math.min(minY, n.pos.y);
      maxX = Math.max(maxX, n.pos.x + sz.w);
      maxY = Math.max(maxY, n.pos.y + sz.h);
    }
    if (!Number.isFinite(minX)) return;
    g.pos = {x: minX - GROUP_PAD, y: minY - GROUP_PAD - GROUP_TITLE_H};
    g.frameSize = {
      w: maxX - minX + 2 * GROUP_PAD,
      h: maxY - minY + 2 * GROUP_PAD + GROUP_TITLE_H,
    };
    g.applyFrame();
  }

  private scheduleGroupRefit(g: FlowGroup): void {
    if (this.groupRefitScheduled.has(g.id)) return;
    this.groupRefitScheduled.add(g.id);
    requestAnimationFrame(() => {
      this.groupRefitScheduled.delete(g.id);
      if (this.groups.has(g.id) && !g.minimized) this.fitGroupFrame(g);
    });
  }

  private handleGroupMemberRemoved(nodeId: string): void {
    const g = this.groupOf(nodeId);
    if (!g) return;
    g.memberIds.delete(nodeId);
    if (g.memberIds.size === 0) {
      this.ungroup(g.id);
      return;
    }
    if (g.minimized) this.refreshGroupCard(g);
    else this.scheduleGroupRefit(g);
  }

  /** Re-layout just the members, anchored at the current bbox top-left. */
  async tidyGroup(id: string): Promise<void> {
    const g = this.groups.get(id);
    if (!g || g.minimized) return;
    const members = Array.from(g.memberIds)
      .map((mid) => this.editor.getNode(mid))
      .filter((n): n is FlowNode => !!n);
    if (members.length === 0) return;
    const inGroup = new Set(members.map((n) => n.id));
    const edges: LayoutEdge[] = [];
    for (const c of this.editor.getConnections()) {
      if (inGroup.has(c.source) && inGroup.has(c.target))
        edges.push({source: this.editor.getNode(c.source)!, target: this.editor.getNode(c.target)!});
    }
    const oldMinX = Math.min(...members.map((n) => n.pos.x));
    const oldMinY = Math.min(...members.map((n) => n.pos.y));
    layoutGraph(members, edges, computeLayers(members, edges));
    const newMinX = Math.min(...members.map((n) => n.pos.x));
    const newMinY = Math.min(...members.map((n) => n.pos.y));
    const dx = oldMinX - newMinX; const dy = oldMinY - newMinY;
    for (const n of members) await this.area.translate(n.id, {x: n.pos.x + dx, y: n.pos.y + dy});
    this.fitGroupFrame(g);
  }

  private installGroupInteractions(g: FlowGroup): void {
    const el = g.element;

    el.addEventListener('contextmenu', (ev) => {
      ev.preventDefault();
      ev.stopPropagation();
      (ev as MouseEvent & {_ffHandled?: boolean})._ffHandled = true;
      this.showGroupContextMenu(ev, g);
    });

    // While a title/description edit is in progress, keep gestures out of the
    // drag/pan machinery; otherwise the title bar is the drag handle.
    for (const editable of [g.titleEl, g.descEl])
      editable.addEventListener('pointerdown', (ev) => {
        if (editable.isContentEditable) ev.stopPropagation();
      });
    g.descEl.addEventListener('blur', () => {
      delete g.descEl.dataset.editing;
      g.descEl.contentEditable = 'false';
      g.applyMode();
      this.callbacks.onGraphChanged?.();
    });
    g.titleEl.addEventListener('blur', () => this.callbacks.onGraphChanged?.());

    g.caretEl.addEventListener('pointerdown', (ev) => {
      ev.preventDefault();
      ev.stopPropagation();
    });
    g.caretEl.addEventListener('click', (ev) => {
      ev.stopPropagation();
      void this.toggleGroupMinimized(g.id);
    });

    // Double-press detected ourselves: the drag handler preventDefaults
    // pointerdown, which suppresses the browser's compatibility `dblclick`.
    let lastDown = {t: 0, x: 0, y: 0};

    el.addEventListener('pointerdown', (ev) => {
      if (ev.button !== 0) return;
      const target = ev.target as HTMLElement | null;
      if (target && (target === g.caretEl || target.closest('[contenteditable="true"]'))) return;
      ev.preventDefault();
      ev.stopPropagation();
      const now = Date.now();
      const isDouble = now - lastDown.t < 400 &&
        Math.abs(ev.clientX - lastDown.x) < 5 && Math.abs(ev.clientY - lastDown.y) < 5;
      lastDown = {t: now, x: ev.clientX, y: ev.clientY};
      if (isDouble) {
        // Title renames, description edits, elsewhere on a minimized card maximizes.
        if (target && (target === g.titleEl || g.titleEl.contains(target))) {
          g.startTitleEdit();
          return;
        }
        if (target && (target === g.descEl || g.descEl.contains(target))) {
          g.startDescEdit();
          return;
        }
        if (g.minimized) {
          void this.toggleGroupMinimized(g.id);
          return;
        }
      }
      const startClient = {x: ev.clientX, y: ev.clientY};
      const startPos = {...g.pos};
      const members = Array.from(g.memberIds)
        .map((id) => this.editor.getNode(id))
        .filter((n): n is FlowNode => !!n)
        .map((n) => ({id: n.id, start: {...n.pos}}));
      const waypoints: Array<{wp: {x: number; y: number}; start: {x: number; y: number}}> = [];
      const connIds: string[] = [];
      for (const c of this.editor.getConnections() as FlowConnection[]) {
        if (!c.waypoints || !g.memberIds.has(c.source) || !g.memberIds.has(c.target)) continue;
        connIds.push(c.id);
        for (const wp of c.waypoints) waypoints.push({wp, start: {...wp}});
      }
      try {el.setPointerCapture(ev.pointerId);} catch { /* synthetic pointer */ }
      const onMove = (e: PointerEvent): void => {
        const k = this.area.area.transform.k || 1;
        const dx = (e.clientX - startClient.x) / k;
        const dy = (e.clientY - startClient.y) / k;
        if (g.minimized) {
          g.pos = {x: startPos.x + dx, y: startPos.y + dy};
          g.applyCardPos();
        }
        // Hidden members too — contents must track the card; the expanded frame
        // follows via the nodetranslated → refit path.
        for (const m of members)
          void this.area.translate(m.id, {x: m.start.x + dx, y: m.start.y + dy});
        for (const w of waypoints) {
          w.wp.x = w.start.x + dx;
          w.wp.y = w.start.y + dy;
        }
        if (!g.minimized)
          for (const id of connIds) void this.area.update('connection', id);
        if (g.minimized) this.notifyGroupSockets(g);
      };
      const onUp = (): void => {
        el.removeEventListener('pointermove', onMove);
        el.removeEventListener('pointerup', onUp);
        el.removeEventListener('pointercancel', onUp);
      };
      el.addEventListener('pointermove', onMove);
      el.addEventListener('pointerup', onUp);
      el.addEventListener('pointercancel', onUp);
    });
  }

  private showGroupContextMenu(event: MouseEvent, g: FlowGroup): void {
    const menu = DG.Menu.popup()
      .item(g.minimized ? 'Maximize' : 'Minimize', () => void this.toggleGroupMinimized(g.id));
    if (!g.minimized)
      menu.item('Tidy layout', () => void this.tidyGroup(g.id));
    menu.item('Edit description', () => g.startDescEdit());
    menu.separator()
      .item('Ungroup', () => this.ungroup(g.id))
      .item('Delete group and nodes', () => void this.deleteGroupWithNodes(g.id))
      .show({causedBy: event});
  }

  addWaypoint(conn: FlowConnection, at: {x: number; y: number}): void {
    if (!conn.waypoints) conn.waypoints = [];
    const insertIndex = this.bestWaypointInsertIndex(conn, at);
    conn.waypoints.splice(insertIndex, 0, {x: at.x, y: at.y});
    void this.area.update('connection', conn.id);
  }

  removeWaypoint(connId: string, index: number): void {
    const conn = this.editor.getConnections().find((c) => c.id === connId) as FlowConnection | undefined;
    if (!conn || !conn.waypoints) return;
    conn.waypoints.splice(index, 1);
    if (conn.waypoints.length === 0) delete conn.waypoints;
    void this.area.update('connection', conn.id);
  }

  /** Insert after the start of the segment whose midpoint is nearest the click. */
  private bestWaypointInsertIndex(conn: FlowConnection, at: {x: number; y: number}): number {
    const waypoints = conn.waypoints ?? [];
    if (waypoints.length === 0) return 0;
    const sourceNode = this.editor.getNode(conn.source);
    const targetNode = this.editor.getNode(conn.target);
    if (!sourceNode || !targetNode) return waypoints.length;
    // No exact socket positions here — node centers are good enough.
    const sSize = this.measureNode(sourceNode.id);
    const tSize = this.measureNode(targetNode.id);
    const start = {x: sourceNode.pos.x + sSize.w, y: sourceNode.pos.y + sSize.h / 2};
    const end = {x: targetNode.pos.x, y: targetNode.pos.y + tSize.h / 2};
    const points = [start, ...waypoints, end];
    let bestIdx = 0;
    let bestDist = Infinity;
    for (let i = 0; i < points.length - 1; i++) {
      const mx = (points[i].x + points[i + 1].x) / 2;
      const my = (points[i].y + points[i + 1].y) / 2;
      const d = (mx - at.x) ** 2 + (my - at.y) ** 2;
      if (d < bestDist) {bestDist = d; bestIdx = i;}
    }
    return bestIdx;
  }

  /** Delegated on the container — the React component re-creates the waypoint
   *  circles whenever waypoints change. */
  private installWaypointInteractions(): void {
    this.container.addEventListener('pointerdown', (ev) => {
      if (ev.button !== 0) return;
      const target = ev.target as Element | null;
      if (!target || !(target as HTMLElement).classList?.contains('ff-waypoint')) return;
      ev.preventDefault();
      ev.stopPropagation();
      const connId = (target as HTMLElement).dataset.connectionId!;
      const wpIdx = parseInt((target as HTMLElement).dataset.waypointIndex!, 10);
      const conn = this.editor.getConnections().find((c) => c.id === connId) as FlowConnection | undefined;
      if (!conn || !conn.waypoints) return;
      const wp = conn.waypoints[wpIdx];
      if (!wp) return;
      const startWP = {...wp};
      const startClient = {x: ev.clientX, y: ev.clientY};
      const onMove = (e: PointerEvent): void => {
        const k = this.area.area.transform.k || 1;
        wp.x = startWP.x + (e.clientX - startClient.x) / k;
        wp.y = startWP.y + (e.clientY - startClient.y) / k;
        void this.area.update('connection', conn.id);
      };
      const onUp = (): void => {
        window.removeEventListener('pointermove', onMove, true);
        window.removeEventListener('pointerup', onUp, true);
      };
      window.addEventListener('pointermove', onMove, true);
      window.addEventListener('pointerup', onUp, true);
    }, true);

    this.container.addEventListener('contextmenu', (ev) => {
      const target = ev.target as Element | null;
      if (!target || !(target as HTMLElement).classList?.contains('ff-waypoint')) return;
      ev.preventDefault();
      ev.stopPropagation();
      const connId = (target as HTMLElement).dataset.connectionId!;
      const wpIdx = parseInt((target as HTMLElement).dataset.waypointIndex!, 10);
      DG.Menu.popup()
        .item('Delete waypoint', () => this.removeWaypoint(connId, wpIdx))
        .show({causedBy: ev});
    }, true);
  }

  /** Shift+drag marquee ADDS intersecting nodes, Ctrl at mouse-up REMOVES them;
   *  the existing selection is never replaced. */
  private installRectSelect(): void {
    let startClient: {x: number; y: number} | null = null;
    let rectEl: HTMLElement | null = null;

    const updateRect = (x: number, y: number): void => {
      if (!startClient || !rectEl) return;
      const containerRect = this.container.getBoundingClientRect();
      const left = Math.min(startClient.x, x) - containerRect.left;
      const top = Math.min(startClient.y, y) - containerRect.top;
      rectEl.style.left = `${left}px`;
      rectEl.style.top = `${top}px`;
      rectEl.style.width = `${Math.abs(startClient.x - x)}px`;
      rectEl.style.height = `${Math.abs(startClient.y - y)}px`;
    };

    const onMove = (e: PointerEvent): void => updateRect(e.clientX, e.clientY);
    const onUp = (e: PointerEvent): void => {
      // The AreaPlugin's window pointerup would treat this release as an
      // empty-canvas click and unselect what the marquee just selected.
      e.stopImmediatePropagation();
      window.removeEventListener('pointermove', onMove, true);
      window.removeEventListener('pointerup', onUp, true);
      const sc = startClient;
      startClient = null;
      if (rectEl) {rectEl.remove(); rectEl = null;}
      if (!sc) return;
      void this.completeRectSelect(sc, {x: e.clientX, y: e.clientY}, e.ctrlKey || e.metaKey);
    };

    // Capture phase to beat the AreaPlugin's pan handler.
    this.container.addEventListener('pointerdown', (ev) => {
      if (ev.button !== 0) return;
      if (!ev.shiftKey) return;
      const target = ev.target as HTMLElement | null;
      if (target?.closest('.ff-node, .ff-socket, .ff-minimap')) return;
      ev.preventDefault();
      ev.stopPropagation();

      startClient = {x: ev.clientX, y: ev.clientY};
      rectEl = document.createElement('div');
      rectEl.className = 'ff-rect-select';
      this.guideOverlay?.appendChild(rectEl);
      updateRect(ev.clientX, ev.clientY);

      window.addEventListener('pointermove', onMove, true);
      window.addEventListener('pointerup', onUp, true);
    }, true);
  }

  private async completeRectSelect(
    startClient: {x: number; y: number},
    endClient: {x: number; y: number},
    remove: boolean,
  ): Promise<void> {
    const a = this.screenToCanvas(startClient.x, startClient.y);
    const b = this.screenToCanvas(endClient.x, endClient.y);
    const rx1 = Math.min(a.x, b.x), ry1 = Math.min(a.y, b.y);
    const rx2 = Math.max(a.x, b.x), ry2 = Math.max(a.y, b.y);
    if (rx2 - rx1 < 3 || ry2 - ry1 < 3) return; // ignore fat-finger clicks

    let touched = false;
    for (const node of this.editor.getNodes()) {
      if (this.minimizedGroupOf(node.id)) continue; // invisible — not selectable
      const sz = this.measureNode(node.id);
      const nx1 = node.pos.x, ny1 = node.pos.y;
      const nx2 = nx1 + sz.w, ny2 = ny1 + sz.h;
      if (!(rx1 < nx2 && nx1 < rx2 && ry1 < ny2 && ny1 < ry2)) continue;
      touched = true;
      if (remove) await this.selectableApi.unselect(node.id);
      else await this.selectableApi.select(node.id, true);
    }
    if (touched) {
      this.callbacks.onSelectionChanged?.();
      this.refreshChipSelection();
    }
  }

  /** Floating search popup; resolves with the chosen typeName or null on dismiss. */
  private async promptSuggestion(
    clientX: number, clientY: number,
    candidates: CompatibleNodeType[],
  ): Promise<string | null> {
    // Already loaded by both callers — resolves instantly.
    const {candidateMatchesQuery} = await import('./node-factory');
    return new Promise((resolve) => {
      let resolved = false;
      const close = (val: string | null): void => {
        if (resolved) return;
        resolved = true;
        document.removeEventListener('mousedown', onDocMouseDown, true);
        document.removeEventListener('keydown', onKeyDown, true);
        popup.remove();
        resolve(val);
      };

      const popup = document.createElement('div');
      popup.className = 'ff-suggest-popup';
      setTid(popup, 'suggest-popup');
      popup.style.left = `${clientX}px`;
      popup.style.top = `${clientY}px`;

      const search = document.createElement('input');
      search.type = 'text';
      search.placeholder = 'Add node…';
      search.className = 'ff-suggest-search';
      setTid(search, 'suggest-search');
      popup.appendChild(search);

      const list = document.createElement('div');
      list.className = 'ff-suggest-list';
      setTid(list, 'suggest-list');
      popup.appendChild(list);

      let filtered = candidates;
      let activeIdx = 0;

      const renderList = (): void => {
        list.innerHTML = '';
        filtered.forEach((c, i) => {
          const row = document.createElement('div');
          row.className = 'ff-suggest-item' + (i === activeIdx ? ' ff-suggest-item-active' : '');
          const label = document.createElement('span');
          label.className = 'ff-suggest-item-label';
          // The baked "  (Category)" suffix renders as its own muted span.
          const catMatch = /^(.*?)\s{2}\((.+)\)$/.exec(c.label);
          label.textContent = catMatch ? catMatch[1] : c.label;
          row.appendChild(label);
          if (catMatch && !c.reason) {
            const cat = document.createElement('span');
            cat.className = 'ff-suggest-item-category';
            cat.textContent = catMatch[2];
            row.appendChild(cat);
          }
          if (c.reason) {
            row.classList.add('ff-suggest-item-suggested');
            const reason = document.createElement('span');
            reason.className = 'ff-suggest-item-reason';
            reason.textContent = c.reason;
            row.appendChild(reason);
          }
          row.dataset.testid = tid('suggest-item', c.typeName);
          row.dataset.nodeTypeName = c.typeName;
          if (c.isBuiltin) row.classList.add('ff-suggest-item-builtin');
          row.addEventListener('mouseenter', () => {
            activeIdx = i;
            for (const el of Array.from(list.children))
              (el as HTMLElement).classList.remove('ff-suggest-item-active');
            row.classList.add('ff-suggest-item-active');
          });
          row.addEventListener('mousedown', (ev) => {
            if (ev.button !== 0) return;
            ev.preventDefault();
            close(c.typeName);
          });
          list.appendChild(row);
        });
      };

      search.addEventListener('input', () => {
        // Same fields the toolbox search covers.
        const q = search.value;
        filtered = candidates.filter((c) => candidateMatchesQuery(c, q));
        activeIdx = 0;
        renderList();
      });

      const onKeyDown = (ev: KeyboardEvent): void => {
        if (ev.key === 'Escape') {ev.preventDefault(); close(null);}
        else if (ev.key === 'Enter') {
          ev.preventDefault();
          const c = filtered[activeIdx];
          if (c) close(c.typeName);
        } else if (ev.key === 'ArrowDown') {
          ev.preventDefault();
          activeIdx = Math.min(filtered.length - 1, activeIdx + 1);
          renderList();
          (list.children[activeIdx] as HTMLElement | undefined)?.scrollIntoView({block: 'nearest'});
        } else if (ev.key === 'ArrowUp') {
          ev.preventDefault();
          activeIdx = Math.max(0, activeIdx - 1);
          renderList();
          (list.children[activeIdx] as HTMLElement | undefined)?.scrollIntoView({block: 'nearest'});
        }
      };

      const onDocMouseDown = (ev: MouseEvent): void => {
        if (!popup.contains(ev.target as Node)) close(null);
      };

      document.body.appendChild(popup);
      const r = popup.getBoundingClientRect();
      const vw = window.innerWidth, vh = window.innerHeight;
      if (r.right > vw) popup.style.left = `${Math.max(8, vw - r.width - 8)}px`;
      if (r.bottom > vh) popup.style.top = `${Math.max(8, vh - r.height - 8)}px`;

      renderList();
      search.focus();

      document.addEventListener('mousedown', onDocMouseDown, true);
      document.addEventListener('keydown', onKeyDown, true);
    });
  }

  private connectionColor(conn: FlowConnection): string {
    const sourceNode = this.editor.getNode(conn.source);
    const sourceSlot = sourceNode?.outputs[String(conn.sourceOutput)] as
      {socket: TypedSocket} | undefined;
    return sourceSlot ? getSlotColor(sourceSlot.socket.dgType) : '#8892a0';
  }

  /** Stamp `_color` so the React component paints the right color on first render. */
  private decorateConnection(conn: FlowConnection): void {
    (conn as FlowConnection & {_color?: string})._color = this.connectionColor(conn);
  }

  /** Stamp the wrapper with data attributes used by status-driven CSS. */
  private tagConnectionElement(data: {element: HTMLElement; payload: FlowConnection}): void {
    data.element.dataset.connectionId = data.payload.id;
    data.element.dataset.status = this.connectionStatuses.get(data.payload.id) ?? 'idle';
    data.element.dataset.order = isExecKey(String(data.payload.sourceOutput)) ? 'true' : 'false';
    // A late-mounting wire internal to a minimized group must come up hidden.
    const g = this.minimizedGroupOf(data.payload.source);
    if (g && g.memberIds.has(data.payload.target))
      data.element.classList.add('ff-group-hidden');
  }

  setConnectionStatus(connectionId: string, status: ConnectionStatus): void {
    this.connectionStatuses.set(connectionId, status);
    const el = this.container.querySelector<HTMLElement>(`[data-connection-id="${connectionId}"]`);
    if (el) el.dataset.status = status;
  }

  resetConnectionStatuses(): void {
    for (const id of this.connectionStatuses.keys())
      this.setConnectionStatus(id, 'idle');
    this.connectionStatuses.clear();
  }

  /** Set (or clear with null) the data-count label at a connection's midpoint —
   *  stuffed into the payload as `_count`, mirroring `_color`. */
  setConnectionLabel(connectionId: string, text: string | null): void {
    const conn = this.editor.getConnections().find((c) => c.id === connectionId) as
      (FlowConnection & {_count?: string}) | undefined;
    if (!conn) return;
    conn._count = text ?? undefined;
    void this.area.update('connection', connectionId);
  }

  clearConnectionLabels(): void {
    for (const c of this.editor.getConnections() as Array<FlowConnection & {_count?: string}>) {
      if (c._count !== undefined) {
        c._count = undefined;
        void this.area.update('connection', c.id);
      }
    }
  }

  private installContextMenu(): void {
    this.area.addPipe((context) => {
      if (context.type !== 'contextmenu') return context;
      // One right-click on a connection produces TWO contextmenu signals
      // (connection, then root) — the guard keeps root from clobbering the first.
      const data = context.data as {
        event: MouseEvent & {_ffHandled?: boolean};
        context: 'root' | FlowNode | FlowConnection;
      };
      // A right-click on mounted preview content belongs to the VIEWER's own
      // context menu — no node menu, no preventDefault (the viewer handles it).
      // The empty (placeholder) box still gets the node menu.
      const target = data.event.target as Element | null;
      const previewHost = target?.closest?.('.ff-node-inline-preview') as HTMLElement | null;
      if ((previewHost && previewHost.dataset.empty === 'false') ||
          target?.closest?.('.ff-node-preview-portal')) {
        data.event._ffHandled = true;
        return context;
      }
      data.event.preventDefault();
      if (data.context === 'root') {
        if (data.event._ffHandled) return context;
        data.event._ffHandled = true;
        this.showRootContextMenu(data.event);
        return context;
      }
      data.event._ffHandled = true;
      // FlowNode has `inputs`; FlowConnection has `source`/`target` ids.
      if ((data.context as FlowNode).inputs !== undefined)
        this.showNodeContextMenu(data.event, data.context as FlowNode);
      else
        this.showConnectionContextMenu(data.event, data.context as FlowConnection);
      return context;
    });
  }

  private showNodeContextMenu(event: MouseEvent, node: FlowNode): void {
    const menu = DG.Menu.popup();
    let hasRunItem = false;
    if (this.callbacks.onPreviewNode) {
      menu.item('Run up to here & preview', () => this.callbacks.onPreviewNode!(node.id));
      hasRunItem = true;
    }
    if (this.callbacks.onRunDownstream && node.dgNodeType !== 'output') {
      menu.item('Run from here', () => this.callbacks.onRunDownstream!(node.id));
      hasRunItem = true;
    }
    if (this.callbacks.onRerunNode && this.callbacks.canRerunNode?.(node.id)) {
      menu.item('Rerun this node only', () => this.callbacks.onRerunNode!(node.id));
      hasRunItem = true;
    }
    if (hasRunItem) menu.separator();
    const sel = this.getSelectedNodeIds();
    const inSelection = (node as {selected?: boolean}).selected === true;
    menu
      .item(node.collapsed ? 'Expand' : 'Collapse', () => void this.toggleCollapsed(node.id))
      .item('Duplicate', () => {
        // Right-clicking a node in a multi-selection duplicates the whole selection.
        void this.duplicateNodes(inSelection && sel.length > 1 ? sel : [node.id]);
      })
      .item('Copy', () => {
        this.copyNodes(inSelection && sel.length > 1 ? sel : [node.id]);
      });
    if (supportsInlinePreview(node)) {
      menu.item(node.properties[INLINE_PREVIEW_PROP] === true ?
        'Hide preview on node' : 'Show preview on node',
      () => void this.toggleInlinePreview(node.id));
    }
    const groupable = inSelection && sel.length > 1 && sel.filter((id) =>
      this.editor.getNode(id)?.dgNodeType !== 'output' && !this.groupOf(id)).length > 1;
    if (groupable)
      menu.item('Group selected', () => void this.createGroupFromSelection());
    if (this.groupOf(node.id))
      menu.item('Remove from group', () => this.removeFromGroup(node.id));
    if (this.toggleableInputs(node).length > 0)
      this.addShownInputsItems(menu.group('Shown inputs'), node).endGroup();
    menu
      .separator()
      .item('Delete', () => void this.removeNode(node.id))
      .show({causedBy: event});
  }

  private showConnectionContextMenu(event: MouseEvent, conn: FlowConnection): void {
    const canvasPt = this.screenToCanvas(event.clientX, event.clientY);
    DG.Menu.popup()
      .item('Add waypoint here', () => this.addWaypoint(conn, canvasPt))
      .separator()
      .item('Delete connection', () => void this.editor.removeConnection(conn.id))
      .show({causedBy: event});
  }

  private showRootContextMenu(event: MouseEvent): void {
    const canvasPt = this.screenToCanvas(event.clientX, event.clientY);
    DG.Menu.popup()
      .item('Add annotation here', () => {
        const ann = this.addAnnotation({pos: {x: canvasPt.x - 120, y: canvasPt.y - 70}});
        // Ready to type: focus with the placeholder selected.
        setTimeout(() => {
          ann.titleEl.focus();
          const sel = window.getSelection();
          if (sel) {
            const range = document.createRange();
            range.selectNodeContents(ann.titleEl);
            sel.removeAllRanges();
            sel.addRange(range);
          }
        }, 0);
      })
      .item('Paste', () => void this.pasteClipboard())
      .item('Tidy up layout', () => void this.autoLayout())
      .show({causedBy: event});
  }

  /** Capture-phase selectRows semantics: pointerdown snapshots state before
   *  rete's `nodepicked` fires; pointerup applies the removals the add-only
   *  `nodepicked` can't express. */
  private installPointerDownTracker(): void {
    this.pointerDownTracker = (ev: PointerEvent): void => {
      this.lastPointerButton = ev.button;
      const target = ev.target as HTMLElement | null;
      // Only the editor the user last pressed inside answers window-level shortcuts.
      this.ownsKeyboard = target instanceof Node && this.container.contains(target);
      const nodeEl = target?.closest('.ff-node') as HTMLElement | null;
      const id = nodeEl?.dataset.nodeId ?? null;
      this.lastPointerDownNodeId = target?.closest('.ff-socket') ? null : id;
      const node = id ? this.editor.getNode(id) as {selected?: boolean} | undefined : undefined;
      this.lastPointerDownWasSelected = node?.selected === true;
      this.lastPointerDownModifier = ev.ctrlKey || ev.metaKey || ev.shiftKey;
      this.lastPointerDownPos = {x: ev.clientX, y: ev.clientY};
    };
    window.addEventListener('pointerdown', this.pointerDownTracker, true);

    // The removal half: Ctrl toggle-off, Ctrl+Shift remove, plain-click collapse
    // — on a clean release only (<4px; a drag of a selected node keeps the group).
    this.pointerUpTracker = (ev: PointerEvent): void => {
      // Any release can end in a selection change — refresh the chips after the
      // handlers have run (in-place, never a rebuild).
      if (ev.target instanceof Node && this.container.contains(ev.target)) this.refreshChipSelection();
      const id = this.lastPointerDownNodeId;
      if (ev.button !== 0 || id == null) return;
      if (Math.abs(ev.clientX - this.lastPointerDownPos.x) > 4 ||
          Math.abs(ev.clientY - this.lastPointerDownPos.y) > 4) return;
      const node = this.editor.getNode(id);
      if (!node) return;
      const ctrl = ev.ctrlKey || ev.metaKey;
      if (ctrl && (ev.shiftKey || this.lastPointerDownWasSelected)) {
        void this.selectableApi.unselect(id);
        this.callbacks.onNodeDeselected?.(node);
        this.callbacks.onSelectionChanged?.();
      }
      else if (!ctrl && !ev.shiftKey && this.lastPointerDownWasSelected &&
               this.getSelectedNodeIds().length > 1) {
        void this.selectableApi.select(id, false);
        this.callbacks.onSelectionChanged?.();
      }
    };
    window.addEventListener('pointerup', this.pointerUpTracker, true);

    // Swallow both halves of non-left gestures on nodes/sockets in the capture
    // phase: neither rete plugin filters by button — the connection plugin starts
    // a fake drag, and the area's selectable extension counts the pair as an
    // empty-canvas click and unselects all. `contextmenu` still opens the menu.
    const guardNonPrimary = (ev: PointerEvent): void => {
      if (ev.button === 0) return;
      const target = ev.target as HTMLElement | null;
      if (target?.closest('.ff-socket-row-input, .ff-socket-row-output, .ff-socket, .ff-node, ' +
          '.ff-group, .ff-annotation'))
        ev.stopPropagation();
    };
    this.container.addEventListener('pointerdown', guardNonPrimary, true);
    this.container.addEventListener('pointerup', guardNonPrimary, true);

    // A press outside an annotation disarms the Delete-key target.
    this.container.addEventListener('pointerdown', (ev) => {
      if (!(ev.target as HTMLElement | null)?.closest('.ff-annotation'))
        this.setActiveAnnotation(null);
    }, true);
  }

  private installKeyboardShortcuts(): void {
    this.keydownHandler = (e: KeyboardEvent) => {
      const target = e.target as HTMLElement | null;
      const tag = target?.tagName ?? '';
      if (tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT' ||
          target?.isContentEditable) return;
      if (!this.container.isConnected || !this.ownsKeyboard) return;

      if (e.key === 'Delete' || e.key === 'Backspace') {
        const selectedIds = this.getSelectedNodeIds();
        if (selectedIds.length > 0) {
          e.preventDefault();
          void this.removeNodes(selectedIds);
        }
        else if (this.activeAnnotationId) {
          e.preventDefault();
          this.removeAnnotation(this.activeAnnotationId);
        }
      }

      const arrow = FlowEditor.ARROW_DELTAS[e.key];
      if (arrow) {
        if (e.ctrlKey || e.metaKey) {
          e.preventDefault();
          const t = this.area.area.transform;
          // Ctrl+Right looks right: the content shifts left under the viewport.
          void this.area.area.translate(
            t.x - arrow[0] * FlowEditor.CANVAS_PAN_STEP, t.y - arrow[1] * FlowEditor.CANVAS_PAN_STEP);
        }
        else {
          const ids = this.getSelectedNodeIds();
          if (ids.length > 0) {
            e.preventDefault();
            this.suppressSnap = true;
            const moves: Promise<unknown>[] = [];
            for (const id of ids) {
              const node = this.editor.getNode(id);
              if (node && !this.minimizedGroupOf(id) && node.dgNodeType !== 'output') {
                moves.push(this.area.translate(id, {x: node.pos.x + arrow[0] * FlowEditor.NODE_NUDGE_STEP,
                  y: node.pos.y + arrow[1] * FlowEditor.NODE_NUDGE_STEP}));
              }
            }
            void Promise.all(moves).finally(() => this.suppressSnap = false);
          }
        }
      }

      if ((e.key === 'a' || e.key === 'A') && (e.ctrlKey || e.metaKey)) {
        e.preventDefault();
        if (e.shiftKey)
          void this.unselectAllNodes();
        else
          // Hidden members are invisible — selecting them would arm Delete on
          // nodes the user can't see.
          for (const n of this.editor.getNodes())
            if (!this.minimizedGroupOf(n.id)) void this.selectableApi.select(n.id, true);
        this.callbacks.onSelectionChanged?.();
        this.refreshChipSelection();
      }

      if ((e.key === 'g' || e.key === 'G') && (e.ctrlKey || e.metaKey)) {
        e.preventDefault();
        if (e.shiftKey) {
          const seen = new Set<string>();
          for (const id of this.getSelectedNodeIds()) {
            const g = this.groupOf(id);
            if (g) seen.add(g.id);
          }
          for (const gid of seen) this.ungroup(gid);
        }
        else
          void this.createGroupFromSelection();
      }

      if (e.key === 'Escape') {
        if (this.getSelectedNodeIds().length > 0) void this.unselectAllNodes();
        this.setActiveAnnotation(null);
      }

      // A live text selection means the user is copying text — leave it to the browser.
      if ((e.key === 'c' || e.key === 'C') && (e.ctrlKey || e.metaKey) && !e.shiftKey &&
          !document.getSelection()?.toString())
        this.copySelection();

      if ((e.key === 'v' || e.key === 'V') && (e.ctrlKey || e.metaKey) && !e.shiftKey && this.clipboard) {
        e.preventDefault();
        void this.pasteClipboard();
      }

      // Not HistoryExtensions.keyboard — it installs a never-removed document
      // listener and routes Ctrl+Shift+Z to undo.
      if ((e.ctrlKey || e.metaKey) && (e.key === 'z' || e.key === 'Z' || e.key === 'y' || e.key === 'Y')) {
        e.preventDefault();
        const redo = e.key === 'y' || e.key === 'Y' || e.shiftKey;
        void (redo ? this.history.redo() : this.history.undo());
      }
    };
    window.addEventListener('keydown', this.keydownHandler);
  }

  getSelectedNodeIds(): string[] {
    return this.editor.getNodes().filter((n) => (n as {selected?: boolean}).selected === true).map((n) => n.id);
  }

  private installDoubleClickToFit(): void {
    this.container.addEventListener('dblclick', (e) => {
      const target = e.target as HTMLElement | null;
      if (!target) return;
      if (target.closest(
        '.ff-node, .ff-socket, .ff-control, .ff-minimap, .ff-group, .d4-menu-item, input, textarea, select'))
        return;
      e.preventDefault();
      void this.zoomToFit();
    });
  }

  async undo(): Promise<void> {await this.history.undo();}
  async redo(): Promise<void> {await this.history.redo();}

  /** Programmatic selection — fires the same callback chain a click would. */
  async selectNode(nodeId: string, accumulate = false): Promise<void> {
    const node = this.editor.getNode(nodeId);
    if (!node) return;
    await this.selectableApi.select(nodeId, accumulate);
    // Deliberately NOT deduped — programmatic selection must re-fire even for an
    // already-selected node; pointer paths dedupe at their source.
    this.lastPickedId = nodeId;
    this.callbacks.onNodeSelected?.(node);
    this.callbacks.onSelectionChanged?.();
    this.refreshChipSelection();
  }

  async unselectAllNodes(): Promise<void> {
    await this.selector.unselectAll();
    this.callbacks.onSelectionChanged?.();
    this.refreshChipSelection();
  }

  async toggleCollapsed(nodeId: string): Promise<void> {
    const node = this.editor.getNode(nodeId);
    if (!node) return;
    node.collapsed = !node.collapsed;
    await this.area.update('node', nodeId);
  }

  async toggleInlinePreview(nodeId: string): Promise<void> {
    const node = this.editor.getNode(nodeId);
    if (!node) return;
    await this.setInlinePreview(nodeId, node.properties[INLINE_PREVIEW_PROP] !== true);
  }

  /** Show/hide the in-node viewer/widget preview. The choice lives in
   *  `node.properties`, so it serializes with the flow. Cosmetic like collapse —
   *  no params-changed invalidation. */
  async setInlinePreview(nodeId: string, on: boolean): Promise<void> {
    const node = this.editor.getNode(nodeId);
    if (!node || !supportsInlinePreview(node)) return;
    if ((node.properties[INLINE_PREVIEW_PROP] === true) === on) return;
    if (on) node.properties[INLINE_PREVIEW_PROP] = true;
    else delete node.properties[INLINE_PREVIEW_PROP]; // default is off — keep saves tidy
    // The host re-stamps live-root ownership BEFORE the re-render mounts/unmounts it.
    this.callbacks.onInlinePreviewToggled?.(nodeId, on);
    await this.area.update('node', nodeId);
  }

  /** Inputs the "Shown inputs" checkboxes can toggle — no exec ports, no
   *  force-hidden keys. */
  private toggleableInputs(node: FlowNode): string[] {
    return Object.keys(node.inputs).filter((k) => !isExecKey(k) && !node.hiddenInputs.has(k));
  }

  /** Shared between the context-menu "Shown inputs" group and the ⋯ indicator popup. */
  private addShownInputsItems(menu: DG.Menu, node: FlowNode): DG.Menu {
    return menu.items(this.toggleableInputs(node),
      (k) => void this.setInputShown(node.id, k, !node.inputSlotShown(k)), {
        toString: (k) => String((node.inputs[k] as {label?: string} | undefined)?.label ?? k),
        isChecked: (k) => node.inputSlotShown(k) || this.isSocketConnected(node.id, 'input', k),
        isValid: (k) => this.isSocketConnected(node.id, 'input', k) ? 'Connected inputs are always shown' : null,
      });
  }

  showShownInputsMenu(nodeId: string, event: MouseEvent): void {
    const node = this.editor.getNode(nodeId);
    if (!node || this.toggleableInputs(node).length === 0) return;
    this.addShownInputsItems(DG.Menu.popup(), node).show({causedBy: event});
  }

  /** Stores only deviations from the type default so saves stay tidy. */
  async setInputShown(nodeId: string, key: string, shown: boolean): Promise<void> {
    const node = this.editor.getNode(nodeId);
    if (!node) return;
    const overrides = {...(node.properties['shownSlots'] as Record<string, boolean> | undefined)};
    if (shown === node.inputSlotShownByDefault(key))
      delete overrides[key];
    else
      overrides[key] = shown;
    if (Object.keys(overrides).length === 0)
      delete node.properties['shownSlots'];
    else
      node.properties['shownSlots'] = overrides;
    await this.area.update('node', nodeId);
  }

  async removeNode(nodeId: string): Promise<void> {
    const conns = this.editor.getConnections().filter(
      (c) => c.source === nodeId || c.target === nodeId,
    );
    for (const c of conns) await this.editor.removeConnection(c.id);
    await this.editor.removeNode(nodeId);
  }

  /** Dedupes shared connections first — a naive `removeNode` loop would try to
   *  remove an already-gone connection. */
  async removeNodes(ids: string[]): Promise<void> {
    if (ids.length === 0) return;
    const idSet = new Set(ids);
    const seen = new Set<string>();
    const connIds: string[] = [];
    for (const c of this.editor.getConnections()) {
      if (!seen.has(c.id) && (idSet.has(c.source) || idSet.has(c.target))) {
        seen.add(c.id);
        connIds.push(c.id);
      }
    }
    for (const cid of connIds) {
      try { await this.editor.removeConnection(cid); } catch { /* already gone */ }
    }
    for (const nid of ids) {
      try { await this.editor.removeNode(nid); } catch { /* already gone */ }
    }
  }

  private clipboard: GraphClip | null = null;
  /** Each paste fans out further so repeats don't stack on the same spot. */
  private pasteCount = 0;

  private snapshotNodes(ids: string[]): GraphClip {
    const idSet = new Set(ids);
    const nodes = this.editor.getNodes()
      .filter((n) => idSet.has(n.id) && n.dgTypeName != null)
      .map((n) => ({
        id: n.id, typeName: n.dgTypeName!, label: n.label, description: n.description,
        collapsed: n.collapsed, pos: {...n.pos},
        properties: JSON.parse(JSON.stringify(n.properties)),
        inputValues: JSON.parse(JSON.stringify(n.inputValues)),
      }));
    const kept = new Set(nodes.map((n) => n.id));
    const connections = this.editor.getConnections()
      .filter((c) => kept.has(c.source) && kept.has(c.target))
      .map((c) => ({source: c.source, sourceOutput: String(c.sourceOutput),
        target: c.target, targetInput: String(c.targetInput)}));
    return {nodes, connections};
  }

  /** Output paramNames and SetVar variableNames share one namespace — a copy
   *  must land with a unique name. */
  private dedupeVariableName(fresh: FlowNode): void {
    const taken = new Set<string>();
    for (const n of this.editor.getNodes()) {
      const p = n.properties?.paramName;
      if (typeof p === 'string' && p !== '') taken.add(p);
      const v = n.inputValues?.variableName;
      if (typeof v === 'string' && v !== '') taken.add(v);
    }
    const bump = (name: string): string => {
      if (!taken.has(name)) return name;
      const m = name.match(/^(.*?)(\d+)$/);
      const base = m ? m[1] : name;
      let i = m ? parseInt(m[2], 10) + 1 : 2;
      while (taken.has(`${base}${i}`)) i++;
      return `${base}${i}`;
    };
    const paramName = fresh.properties?.paramName;
    if (typeof paramName === 'string' && paramName !== '')
      fresh.properties.paramName = bump(paramName);
    const varName = fresh.inputValues?.variableName;
    if (isSetVarNode(fresh) && typeof varName === 'string' && varName !== '')
      fresh.inputValues.variableName = bump(varName);
  }

  /** Instantiate a clip's nodes at an offset; the copies become the selection. */
  private async materializeClip(clip: GraphClip, offset: number): Promise<FlowNode[]> {
    // Lazy import to avoid a circular import.
    const {createNode, createMissingStepNode} = await import('./node-factory');
    const idMap = new Map<string, FlowNode>();
    for (const snap of clip.nodes) {
      // A step whose function is missing copies as a placeholder too, with the ports its copied wires use.
      const fresh = createNode(snap.typeName) ?? (snap.typeName ?
        createMissingStepNode(snap, clip.connections.map((c, i) => ({...c, id: String(i)}))) : null);
      if (!fresh) continue;
      fresh.label = snap.label;
      fresh.description = snap.description;
      fresh.collapsed = snap.collapsed;
      fresh.properties = JSON.parse(JSON.stringify(snap.properties));
      fresh.inputValues = JSON.parse(JSON.stringify(snap.inputValues));
      applyPropertyInputShape(fresh);
      this.dedupeVariableName(fresh);
      await this.editor.addNode(fresh);
      fresh.pos = {x: snap.pos.x + offset, y: snap.pos.y + offset};
      await this.area.translate(fresh.id, fresh.pos);
      idMap.set(snap.id, fresh);
    }
    for (const c of clip.connections) {
      const source = idMap.get(c.source);
      const target = idMap.get(c.target);
      if (source && target)
        await this.addConnectionByKeys(source.id, c.sourceOutput, target.id, c.targetInput);
    }
    const created = [...idMap.values()];
    if (created.length > 0) {
      await this.selector.unselectAll();
      for (const n of created) await this.selectableApi.select(n.id, true);
      this.lastPickedId = created[0].id;
      this.callbacks.onSelectionChanged?.();
      this.refreshChipSelection();
    }
    return created;
  }

  async duplicateNodes(ids: string[]): Promise<FlowNode[]> {
    return this.materializeClip(this.snapshotNodes(ids), 30);
  }

  /** Returns how many nodes were copied (0 = nothing to copy, clipboard untouched). */
  copyNodes(ids: string[]): number {
    const clip = this.snapshotNodes(ids);
    if (clip.nodes.length === 0) return 0;
    this.clipboard = clip;
    this.pasteCount = 0;
    return clip.nodes.length;
  }

  copySelection(): number {
    return this.copyNodes(this.getSelectedNodeIds());
  }

  async pasteClipboard(): Promise<FlowNode[]> {
    if (!this.clipboard) return [];
    this.pasteCount++;
    return this.materializeClip(this.clipboard, 30 * this.pasteCount);
  }

  async addNodeAtCenter(node: FlowNode): Promise<FlowNode> {
    await this.editor.addNode(node);
    // Sized as it renders: a viewer arrives with its in-node chart, far larger than a plain card.
    const w = estimateNodeWidth(node);
    const h = estimateNodeHeight(node);
    // Centered on the view's center: a top-left there leaves a viewer's chart hanging off the bottom, and the
    // pan that brings it back walks the earlier nodes off-screen.
    const c = this.viewportCenter();
    const spot = this.findFreeSpot({x: c.x - w / 2, y: c.y - h / 2}, node.id, w, h);
    node.pos = spot;
    await this.area.translate(node.id, spot);
    // Pan only when the spot isn't already in view, and only as far as it takes —
    // centering every new node walks the earlier nodes off-screen.
    if (!this.isSpotVisible(spot, w, h))
      await this.keepNodeInView(node.id);
    return node;
  }

  private isSpotVisible(spot: {x: number; y: number}, w = 220, h = 140): boolean {
    const t = this.area.area.transform;
    const rect = this.area.container.getBoundingClientRect();
    const x1 = spot.x * t.k + t.x;
    const y1 = spot.y * t.k + t.y;
    const x2 = (spot.x + w) * t.k + t.x;
    const y2 = (spot.y + h) * t.k + t.y;
    return x1 >= 0 && y1 >= 0 && x2 <= rect.width && y2 <= rect.height;
  }

  /** A spot where the node overlaps nothing — prefers right (data flows
   *  left→right), then down, ring by ring. */
  private findFreeSpot(
    start: {x: number; y: number}, skipId: string, w = 220, h = 140,
  ): {x: number; y: number} {
    const others = this.editor.getNodes()
      .filter((n) => n.id !== skipId && n.dgNodeType !== 'output' && !this.minimizedGroupOf(n.id))
      .map((n) => {
        const sz = this.measureNode(n.id);
        return {x: n.pos.x, y: n.pos.y, w: sz.w, h: sz.h};
      });
    const margin = 30;
    const clearOf = (o: {x: number; y: number; w: number; h: number}, x: number, y: number): boolean =>
      x + w + margin <= o.x || x >= o.x + o.w + margin || y + h + margin <= o.y || y >= o.y + o.h + margin;
    const free = (x: number, y: number): boolean => others.every((o) => clearOf(o, x, y));
    if (free(start.x, start.y)) return start;
    // First just past what is in the way, on the same row: a whole ring step overshoots a narrow canvas, and the
    // pan that brings the node back pushes the earlier ones out of view.
    let slid = {x: start.x, y: start.y};
    for (let i = 0; i <= others.length && !free(slid.x, slid.y); i++) {
      const inTheWay = others.filter((o) => !clearOf(o, slid.x, slid.y));
      slid = {x: Math.max(...inTheWay.map((o) => o.x + o.w + margin)), y: slid.y};
    }
    const candidates = [slid];
    for (let ring = 1; ring <= 8; ring++) {
      const dx = ring * Math.max(260, w + margin);
      const dy = ring * Math.max(180, h + margin);
      candidates.push(
        {x: start.x + dx, y: start.y}, {x: start.x, y: start.y + dy},
        {x: start.x + dx, y: start.y + dy}, {x: start.x - dx, y: start.y},
        {x: start.x, y: start.y - dy}, {x: start.x - dx, y: start.y + dy},
        {x: start.x + dx, y: start.y - dy}, {x: start.x - dx, y: start.y - dy},
      );
    }
    // A free spot in view needs no pan; failing that, the first free one.
    const fits = candidates.filter((c) => free(c.x, c.y));
    return fits.find((c) => this.isSpotVisible(c, w, h)) ?? fits[0] ?? start;
  }

  async addNodeAt(node: FlowNode, x: number, y: number): Promise<FlowNode> {
    await this.editor.addNode(node);
    node.pos = {x, y};
    await this.area.translate(node.id, {x, y});
    return node;
  }

  /** Pan (zoom kept) the least distance that brings the node's card fully into
   *  view: a node added outside it, or the canvas shrinking under it when the preview panel opens. */
  async keepNodeInView(id: string, margin = 16): Promise<void> {
    const node = this.editor.getNode(id);
    if (!node) return;
    await new Promise<void>((r) => requestAnimationFrame(() => r()));
    const sz = this.measureNode(id);
    const rect = this.canvasEl.getBoundingClientRect();
    const t = this.area.area.transform;
    const shift = (start: number, size: number, room: number): number => {
      let d = 0;
      if (start + size + margin > room) d = room - margin - (start + size);
      if (start + d < margin) d = margin - start;
      return d;
    };
    const dx = shift(node.pos.x * t.k + t.x, sz.w * t.k, rect.width);
    const dy = shift(node.pos.y * t.k + t.y, sz.h * t.k, rect.height);
    if (dx !== 0 || dy !== 0)
      await this.area.area.translate(t.x + dx, t.y + dy);
  }

  /** Snap to native zoom (1) and pan so a `w`×`h` box anchored at the node's
   *  top-left is fully visible (16px margin; top-left wins when the viewport is
   *  smaller than the box). The in-node sketcher expands through this — its
   *  chrome only works unscaled. */
  async focusNodeForEditing(nodeId: string, w: number, h: number): Promise<void> {
    const node = this.editor.getNode(nodeId);
    if (!node) return;
    // Unconditionally — a conditional read races a still-pending zoom (the
    // guard pipe is async, so transform.k can be stale at this point).
    await this.area.area.zoom(1);
    const rect = this.canvasEl.getBoundingClientRect();
    const margin = 16;
    const t = this.area.area.transform;
    const x1 = node.pos.x * t.k + t.x;
    const y1 = node.pos.y * t.k + t.y;
    let dx = 0;
    let dy = 0;
    if (x1 + w + margin > rect.width) dx = rect.width - (x1 + w + margin);
    if (y1 + h + margin > rect.height) dy = rect.height - (y1 + h + margin);
    if (x1 + dx < margin) dx = margin - x1;
    if (y1 + dy < margin) dy = margin - y1;
    if (dx !== 0 || dy !== 0)
      await this.area.area.translate(t.x + dx, t.y + dy);
  }

  async addConnectionByKeys(
    sourceId: string, sourceKey: string,
    targetId: string, targetKey: string,
  ): Promise<boolean> {
    const source = this.editor.getNode(sourceId);
    const target = this.editor.getNode(targetId);
    if (!source || !target) return false;
    return this.editor.addConnection(new FlowConnection(
      source as never, sourceKey, target as never, targetKey,
    ));
  }

  async translate(nodeId: string, x: number, y: number): Promise<void> {
    const node = this.editor.getNode(nodeId);
    if (!node) return;
    node.pos = {x, y};
    await this.area.translate(nodeId, {x, y});
  }

  getNodes(): FlowNode[] {return this.editor.getNodes();}
  getConnections(): FlowConnection[] {return this.editor.getConnections();}
  getNodeById(id: string): FlowNode | undefined {return this.editor.getNode(id);}
  getNodeCount(): number {return this.editor.getNodes().length;}
  getConnectionCount(): number {return this.editor.getConnections().length;}

  getInputSource(nodeId: string, inputKey: string): {node: FlowNode; outputKey: string} | undefined {
    for (const c of this.editor.getConnections()) {
      if (c.target === nodeId && c.targetInput === inputKey) {
        const src = this.editor.getNode(c.source);
        if (src) return {node: src, outputKey: String(c.sourceOutput)};
      }
    }
    return undefined;
  }

  isInputConnected(nodeId: string, inputKey: string): boolean {
    return this.getInputSource(nodeId, inputKey) !== undefined;
  }

  /** Whether a node's slot has at least one connection touching it. */
  isSocketConnected(nodeId: string, side: 'input' | 'output', key: string): boolean {
    for (const c of this.editor.getConnections()) {
      if (side === 'input' && c.target === nodeId && String(c.targetInput) === key) return true;
      if (side === 'output' && c.source === nodeId && String(c.sourceOutput) === key) return true;
    }
    return false;
  }

  /** Find every connection going *out* of a given node output. */
  getOutgoingConnections(nodeId: string, outputKey?: string): FlowConnection[] {
    return this.editor.getConnections().filter((c) =>
      c.source === nodeId && (outputKey === undefined || String(c.sourceOutput) === outputKey),
    );
  }

  async updateNode(nodeId: string): Promise<void> {
    await this.area.update('node', nodeId);
    // An output node's visible form is its strip chip — re-render it too.
    if (this.editor.getNode(nodeId)?.dgNodeType === 'output') this.scheduleStripSync(true);
    // Run-status changes arrive here — keep the group card's status dot in sync.
    const g = this.groupOf(nodeId);
    if (g) this.refreshGroupStatus(g);
  }

  private viewportCenter(): {x: number; y: number} {
    const t = this.area.area.transform;
    const rect = this.area.container.getBoundingClientRect();
    return {
      x: (rect.width / 2 - t.x) / t.k,
      y: (rect.height / 2 - t.y) / t.k,
    };
  }

  /** Client coords → canvas-space coords matching `node.pos`. */
  screenToCanvas(clientX: number, clientY: number): {x: number; y: number} {
    const r = this.container.getBoundingClientRect();
    const t = this.area.area.transform;
    return {
      x: (clientX - r.left - t.x) / t.k,
      y: (clientY - r.top - t.y) / t.k,
    };
  }

  zoomIn(): void {void this.area.area.zoom(this.area.area.transform.k * 1.2);}
  zoomOut(): void {void this.area.area.zoom(this.area.area.transform.k * 0.8);}
  getZoom(): number {return this.area.area.transform.k;}
  setZoom(k: number): void {void this.area.area.zoom(k);}

  // ===== In-node preview portals ==========================================
  // DG viewer popups (axis/color selectors, menus) are `position: fixed`, and a
  // transformed ancestor becomes their containing block — inside the zoom/pan
  // canvas subtree a popup lands far from the viewer (even at zoom 1, from the
  // pan translate). There is no CSS opt-out, so interactive preview content
  // must render OUTSIDE the transformed subtree: a screen-space portal per
  // node, tracking its in-card container (same idea as the Outputs-strip
  // chips). The content mounts ONCE and never moves or resizes on hover — from
  // the user's perspective the preview simply IS part of the card. Two
  // mechanisms make the layer z-interleave with overlapping cards instead of
  // painting above everything (the early version's artifact):
  //   1. portals are kept in their nodes' paint order (rete raises a picked
  //      node's view; `syncPreviewPortals` re-appends portals to match), and
  //   2. where a card ABOVE a portal's node overlaps it, the portal is cut out
  //      with a `clip-path: path(evenodd, ...)` hole — the hole reveals the
  //      covering card painted beneath the layer AND is click-through, so both
  //      looks and hit-testing interleave correctly.

  private previewLayer: HTMLElement | null = null;
  private readonly previewPortals = new Map<string,
    {host: HTMLElement; portal: HTMLElement; content: HTMLElement | null; ro: ResizeObserver}>();
  private previewSyncRaf: number | null = null;
  private previewLayerRo: ResizeObserver | null = null;

  private ensurePreviewLayer(): HTMLElement {
    if (this.previewLayer) return this.previewLayer;
    const layer = document.createElement('div');
    layer.className = 'ff-preview-layer';
    // In the canvas viewport (like the minimap): clips at the canvas edge and
    // never covers the Outputs strip.
    this.canvasEl.appendChild(layer);
    this.previewLayer = layer;
    this.previewLayerRo = new ResizeObserver(() => this.schedulePreviewPortalSync());
    this.previewLayerRo.observe(this.canvasEl);
    return layer;
  }

  /** Bind/refresh a node's preview portal; no captured content → no portal
   *  (the in-card container shows its placeholder). */
  syncInlinePreview(nodeId: string, host: HTMLElement): void {
    const content = this.callbacks.getInlinePreviewContent?.(nodeId) ?? null;
    let entry = this.previewPortals.get(nodeId) ?? null;
    if (!content) {
      if (entry) this.releaseInlinePreview(nodeId);
      return;
    }
    if (!entry) {
      const portal = document.createElement('div');
      portal.className = 'ff-node-preview-portal';
      setTid(portal, 'node-preview-portal');
      portal.dataset.nodeId = nodeId;
      // The portal sits inside the area container — swallow the gestures the
      // canvas would otherwise claim (pan on drag, zoom on wheel, node menus).
      for (const t of ['pointerdown', 'contextmenu', 'wheel', 'dblclick'])
        portal.addEventListener(t, (ev) => ev.stopPropagation());
      portal.appendChild(this.buildPreviewGrip(nodeId));
      this.ensurePreviewLayer().appendChild(portal);
      const ro = new ResizeObserver(() => this.schedulePreviewPortalSync());
      ro.observe(host);
      entry = {host, portal, content: null, ro};
      this.previewPortals.set(nodeId, entry);
    } else if (entry.host !== host) {
      entry.ro.disconnect();
      entry.ro.observe(host);
      entry.host = host;
    }
    if (entry.content !== content) {
      if (entry.content) {
        delete entry.content.dataset[INLINE_HOSTED_DATA_KEY];
        entry.content.remove();
      }
      content.dataset[INLINE_HOSTED_DATA_KEY] = 'true';
      content.style.width = '100%';
      content.style.height = '100%';
      entry.portal.insertBefore(content, entry.portal.firstChild);
      entry.content = content;
    }
    // Named after its step, as the card is: the portal lives outside the card's DOM.
    entry.portal.setAttribute('aria-label', this.editor.getNode(nodeId)?.label ?? '');
    // A kept (stale) preview whose node a run has not reached yet gets a
    // recalculating overlay instead of silently showing outdated content.
    const pending = this.callbacks.isInlinePreviewPending?.(nodeId) ?? false;
    if (pending !== (entry.portal.dataset.pending === 'true')) {
      entry.portal.dataset.pending = pending ? 'true' : 'false';
      ui.setUpdateIndicator(entry.portal, pending, 'Recalculating...');
    }
    this.schedulePreviewPortalSync();
  }

  /** Remove a node's portal and hand its live root back to the bottom panel. */
  releaseInlinePreview(nodeId: string): void {
    const entry = this.previewPortals.get(nodeId);
    if (!entry) return;
    if (entry.content) delete entry.content.dataset[INLINE_HOSTED_DATA_KEY];
    entry.ro.disconnect();
    entry.portal.remove();
    this.previewPortals.delete(nodeId);
  }

  /** Custom resize grip — the native CSS handle would sit under the portal.
   *  Writes the host's layout size (screen deltas ÷ zoom); the node component's
   *  ResizeObserver persists it into the properties. */
  private buildPreviewGrip(nodeId: string): HTMLElement {
    const grip = document.createElement('div');
    grip.className = 'ff-node-preview-grip';
    setTid(grip, 'node-preview-grip');
    grip.title = 'Resize the preview';
    grip.addEventListener('pointerdown', (ev) => {
      ev.stopPropagation();
      ev.preventDefault();
      const entry = this.previewPortals.get(nodeId);
      const node = this.editor.getNode(nodeId);
      if (!entry || !node) return;
      const start = {x: ev.clientX, y: ev.clientY, ...inlinePreviewSize(node)};
      const k = this.area.area.transform.k || 1;
      const onMove = (mv: PointerEvent): void => {
        const w = Math.min(900, Math.max(180, Math.round(start.width + (mv.clientX - start.x) / k)));
        const h = Math.min(900, Math.max(120, Math.round(start.height + (mv.clientY - start.y) / k)));
        entry.host.style.width = `${w}px`;
        entry.host.style.height = `${h}px`;
        this.schedulePreviewPortalSync();
      };
      const onUp = (): void => {
        window.removeEventListener('pointermove', onMove, true);
        window.removeEventListener('pointerup', onUp, true);
      };
      window.addEventListener('pointermove', onMove, true);
      window.addEventListener('pointerup', onUp, true);
    });
    return grip;
  }

  private schedulePreviewPortalSync(): void {
    if (this.previewSyncRaf != null || this.previewPortals.size === 0) return;
    this.previewSyncRaf = requestAnimationFrame(() => {
      this.previewSyncRaf = null;
      this.syncPreviewPortals();
    });
  }

  /** The card element of a node view wrapper, or null for non-node holder
   *  children (wires, annotations). The card sits under a React mount div
   *  inside the wrapper, and each wrapper holds at most one card — search
   *  descendants. */
  private static wrapperCard(el: Element): HTMLElement | null {
    const card = el.querySelector('.ff-node') as HTMLElement | null;
    return card && card.dataset.nodeType !== 'output' ? card : null;
  }

  private syncPreviewPortals(): void {
    const canvasRect = this.canvasEl.getBoundingClientRect();
    // Node-view wrappers in paint order — the basis for portal order and clips.
    const viewOf = (nodeId: string): HTMLElement | null =>
      (this.area.nodeViews.get(nodeId)?.element as HTMLElement | undefined) ?? null;
    let lastPortal: HTMLElement | null = null;
    // Iterate portals in their nodes' paint order so re-appends are stable.
    const ordered = Array.from(this.previewPortals.entries()).sort(([a], [b]) => {
      const va = viewOf(a);
      const vb = viewOf(b);
      if (!va || !vb) return 0;
      // eslint-disable-next-line no-bitwise
      return (va.compareDocumentPosition(vb) & Node.DOCUMENT_POSITION_FOLLOWING) ? -1 : 1;
    });
    for (const [nodeId, entry] of ordered) {
      const r = entry.host.getBoundingClientRect();
      // A hidden host (minimized group, display:none ancestors) measures 0.
      const visible = entry.host.isConnected && r.width > 4 && r.height > 4;
      entry.portal.style.display = visible ? '' : 'none';
      // Keep layer DOM order aligned with node paint order.
      if (lastPortal ? entry.portal.previousElementSibling !== lastPortal :
        entry.portal.previousElementSibling != null)
        this.previewLayer?.insertBefore(entry.portal, lastPortal?.nextElementSibling ?? this.previewLayer.firstChild);
      lastPortal = entry.portal;
      if (!visible) continue;
      entry.portal.style.left = `${r.left - canvasRect.left}px`;
      entry.portal.style.top = `${r.top - canvasRect.top}px`;
      entry.portal.style.width = `${r.width}px`;
      entry.portal.style.height = `${r.height}px`;
      this.applyPortalClip(nodeId, entry.portal, r);
    }
  }

  /** Cut the portal where a card painted ABOVE its node overlaps it: the hole
   *  reveals the covering card (beneath the layer) and passes clicks to it. */
  private applyPortalClip(nodeId: string, portal: HTMLElement, portalRect: DOMRect): void {
    const view = (this.area.nodeViews.get(nodeId)?.element as HTMLElement | undefined) ?? null;
    if (!view) {
      portal.style.clipPath = '';
      return;
    }
    const holes: string[] = [];
    for (let sib = view.nextElementSibling; sib; sib = sib.nextElementSibling) {
      const card = FlowEditor.wrapperCard(sib);
      if (!card) continue;
      const c = card.getBoundingClientRect();
      const x1 = Math.max(0, c.left - portalRect.left);
      const y1 = Math.max(0, c.top - portalRect.top);
      const x2 = Math.min(portalRect.width, c.right - portalRect.left);
      const y2 = Math.min(portalRect.height, c.bottom - portalRect.top);
      if (x2 - x1 > 1 && y2 - y1 > 1)
        holes.push(`M${x1} ${y1}H${x2}V${y2}H${x1}Z`);
    }
    portal.style.clipPath = holes.length === 0 ? '' :
      `path(evenodd, "M0 0H${portalRect.width}V${portalRect.height}H0Z${holes.join('')}")`;
  }

  async zoomToFit(): Promise<void> {
    // Strip-pinned output rows follow the viewport — fit the graph proper.
    const nodes = this.editor.getNodes();
    const inner = nodes.filter((n) => n.dgNodeType !== 'output');
    if (!Array.from(this.groups.values()).some((g) => g.minimized)) {
      await AreaExtensions.zoomAt(this.area, inner.length > 0 ? inner : nodes, {scale: 0.9});
      return;
    }
    // zoomAt measures node views, and hidden members measure at (0,0) — compute
    // the bounds from visible nodes + minimized cards instead.
    let minX = Infinity; let minY = Infinity; let maxX = -Infinity; let maxY = -Infinity;
    const grow = (x: number, y: number, w: number, h: number): void => {
      minX = Math.min(minX, x); minY = Math.min(minY, y);
      maxX = Math.max(maxX, x + w); maxY = Math.max(maxY, y + h);
    };
    for (const n of inner) {
      if (this.minimizedGroupOf(n.id)) continue;
      const sz = this.measureNode(n.id);
      grow(n.pos.x, n.pos.y, sz.w, sz.h);
    }
    for (const g of this.groups.values()) {
      if (!g.minimized) continue;
      grow(g.pos.x, g.pos.y, g.element.offsetWidth || 180, g.element.offsetHeight || 40);
    }
    if (!Number.isFinite(minX)) return;
    const rect = this.canvasEl.getBoundingClientRect();
    const gw = Math.max(1, maxX - minX); const gh = Math.max(1, maxY - minY);
    const k = Math.min(2.5, Math.max(0.2, Math.min(rect.width / gw, rect.height / gh) * 0.9));
    await this.area.area.zoom(k);
    await this.area.area.translate(
      rect.width / 2 - (minX + gw / 2) * k, rect.height / 2 - (minY + gh / 2) * k);
  }

  /** Re-arrange the whole graph with the shared layered layout and zoom to fit. */
  async autoLayout(): Promise<void> {
    // Expand minimized groups first so hidden members don't land under a stale card.
    for (const g of this.groups.values())
      if (g.minimized) await this.maximizeGroup(g.id);
    // Output rows are strip-pinned — lay out the graph proper without them.
    const nodes = this.editor.getNodes().filter((n) => n.dgNodeType !== 'output');
    if (nodes.length === 0) return;
    const byId = new Map(nodes.map((n) => [n.id, n]));
    const edges: LayoutEdge[] = [];
    for (const c of this.editor.getConnections()) {
      // Order edges ARE included — computeLayers runs fresh here, so an order
      // edge is just another forward dependency.
      const source = byId.get(c.source);
      const target = byId.get(c.target);
      if (source && target) edges.push({source, target});
    }
    layoutGraph(nodes, edges, computeLayers(nodes, edges));
    for (const node of nodes) await this.area.translate(node.id, {x: node.pos.x, y: node.pos.y});
    await this.zoomToFit();
  }

  async clear(): Promise<void> {
    this.connectionStatuses.clear();
    for (const ann of Array.from(this.annotations.values()))
      this.removeAnnotation(ann.id);
    for (const g of Array.from(this.groups.values()))
      this.ungroup(g.id);
    await this.editor.clear();
  }

  destroy(): void {
    if (this.dependentRefreshTimer != null) clearTimeout(this.dependentRefreshTimer);
    if (this.keydownHandler) window.removeEventListener('keydown', this.keydownHandler);
    if (this.pointerDownTracker)
      window.removeEventListener('pointerdown', this.pointerDownTracker, true);
    if (this.pointerUpTracker)
      window.removeEventListener('pointerup', this.pointerUpTracker, true);
    if (this.suggestPointerMove)
      window.removeEventListener('pointermove', this.suggestPointerMove, true);
    if (this.suggestPointerUp)
      window.removeEventListener('pointerup', this.suggestPointerUp, true);
    if (this.previewSyncRaf != null) {
      cancelAnimationFrame(this.previewSyncRaf);
      this.previewSyncRaf = null;
    }
    for (const id of Array.from(this.previewPortals.keys())) this.releaseInlinePreview(id);
    this.previewLayerRo?.disconnect();
    this.previewLayerRo = null;
    if (this.hoverDocsTimer != null) {
      clearTimeout(this.hoverDocsTimer);
      this.hoverDocsTimer = null;
    }
    if (this.hoverDocsEl) this.hoverDocsEl.remove();
    this.hoverDocsEl = null;
    if (this.minimapEl) this.minimapEl.remove();
    // Null so a still-pending rAF redraw after teardown is a no-op.
    this.minimapEl = null;
    this.minimapSvg = null;
    this.stripResizeObserver?.disconnect();
    this.stripResizeObserver = null;
    if (this.outputStripEl) this.outputStripEl.remove();
    this.outputStripEl = null;
    this.stripChipsEl = null;
    this.chipSocketSubs.clear();
    this.groupSocketSubs.clear();
    this.groups.clear();
    this.area.destroy();
    this.canvasWrap.remove();
  }
}
