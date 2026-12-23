import * as rxjs from 'rxjs';
import {toJs} from './wrappers';
import {_toIterable} from './utils_convert';
import {DockType} from './const';
import {Viewer} from './viewer';
import {IDartApi} from "./api/grok_api.g";
import {StreamSubscription} from "./events";


declare let DG: any;
const api: IDartApi = (typeof window !== 'undefined' ? window : global.window) as any;

/**
 * Dock node.
 * See also {@link DockContainer}, {@link DockManager}.
 * Samples: {@link https://public.datagrok.ai/js/samples/ui/docking/docking}
 * */
export class DockNode {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }


  get container(): DockContainer {
    return new DockContainer(api.grok_DockNode_Get_Container(this.dart));
  }

  /** Detaches this node from parent. */
  detachFromParent(): void {
    return api.grok_DockNode_DetachFromParent(this.dart);
  }

  /** Removes a child node. */
  removeChild(childNode: DockNode): void {
    return api.grok_DockNode_RemoveChild(this.dart, childNode.dart);
  }


  get parent(): DockNode {
    return toJs(api.grok_DockNode_Parent(this.dart));
  }


  get children(): Iterable<DockNode> {
    return _toIterable(api.grok_DockNode_Children(this.dart));
  }
}


/**
 * Represents a dockable window.
 * See also {@link DockContainer}, {@link DockNode}.
 * Samples: {@link https://public.datagrok.ai/js/samples/ui/docking/docking}
 * */
export class DockContainer {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  /** Container element. */
  get containerElement(): HTMLDivElement {
    return api.grok_DockContainer_Get_ContainerElement(this.dart);
  }

  /** Title (name) of the docked panel. */
  get title(): string {
    return api.grok_DockContainer_Get_Title(this.dart);
  }

  set title(s: string) {
    api.grok_DockContainer_Set_Title(this.dart, s);
  }

  /** Destroys and detaches the container. */
  destroy(): void {
    api.grok_DockContainer_Destroy(this.dart);
  }

  /** Undocks a panel and converts it into a floating dialog window
   *  It is assumed that only leaf nodes (panels) can be undocked */
  float(): void {
    api.grok_DockContainer_Float(this.dart);
  }

  /** Removes a dock container from the dock layout hierarchy
   *  @returns the node that was removed from the dock tree */
  //remove() { return new DockNode(api.grok_DockContainer_Remove(this.dart)); }

  setActiveChild(child: DockContainer): void {
    api.grok_DockContainer_SetActiveChild(this.dart, child.dart);
  }
}


export interface IDockOptions {
  /** Kill the element when its pane is closed via the ✕ button: runs cleanups registered
   * with {@link Widget.registerCleanup} and detaches nested widgets. Off by default —
   * panes that are closed and later reused must not opt in. */
  killOnClose?: boolean;
}

/** Distances, in pixels, of the corners that floating windows stick to from the host's edges. */
export interface IDockInsets {
  /** From the left edge. */
  left: number;
  /** From the top edge. */
  top: number;
  /** From the right edge. */
  right: number;
  /** From the bottom edge. */
  bottom: number;
}

/**
 * Window docking manager.
 *
 * Dock manager manages all the dock panels in a hierarchy, similar to visual studio.
 * It owns an HTML Div element inside which all panels are docked.
 * Initially, the dock manager takes up the central space and acts as the root node.
 *
 * Samples: {@link https://public.datagrok.ai/js/samples/ui/docking/docking}
 * Learn more: {@link https://github.com/coderespawn/dock-spawn} for details.
 */
export class DockManager {
  dart: any;

  constructor(dart: any) {
    this.dart = dart;
  }

  /** The element that hosts the docked panels. */
  get element(): HTMLDivElement {
    return api.grok_DockManager_Get_Element(this.dart);
  }

  /** The root of the dock tree. */
  get rootNode(): DockNode {
    return toJs(api.grok_DockManager_Get_RootNode(this.dart));
  }

  /**
   * The document view is then central area of the dock layout hierarchy.
   * This is where more important panels are placed (e.g. the text editor in an IDE,
   * 3D view in a modeling package, etc.)
   */
  get documentContainer(): DockContainer {
    return new DockContainer(api.grok_DockManager_Get_DocumentContainer(this.dart));
  }

  /** Serializes the current dock layout (panel tree, sizes, orientations) to a JSON string. */
  saveState(): string { return api.grok_DockManager_SaveState(this.dart); }

  /** Restores the arrangement of the panels saved by {@link saveState}, not what is in them: every panel comes back
   * empty. To save and restore a table view with its viewers, use {@link TableView.saveLayout} and {@link TableView.loadLayout}. */
  loadState(state: string): void { api.grok_DockManager_LoadState(this.dart, state); }

  /** Floating windows dragged near a corner of the host stick to it and follow the host's resizes. On by default. */
  get autoStickToCorners(): boolean { return api.grok_DockManager_Get_AutoStickToCorners(this.dart); }
  set autoStickToCorners(value: boolean) { api.grok_DockManager_Set_AutoStickToCorners(this.dart, value); }

  /** Floating windows are half-transparent while the mouse is outside them. Off by default; saved with the layout. */
  get autoOpacity(): boolean { return api.grok_DockManager_Get_AutoOpacity(this.dart); }
  set autoOpacity(value: boolean) { api.grok_DockManager_Set_AutoOpacity(this.dart, value); }

  /** Where the corners lie inside the host. Zero by default; a table view keeps the grid's header and scroll bars clear. */
  get stickInsets(): IDockInsets {
    const [left, top, right, bottom] = api.grok_DockManager_Get_StickInsets(this.dart);
    return {left, top, right, bottom};
  }
  set stickInsets(value: IDockInsets) {
    api.grok_DockManager_Set_StickInsets(this.dart, value.left ?? 0, value.top ?? 0, value.right ?? 0, value.bottom ?? 0);
  }

  /**
   * Docks the element relative to the reference node.
   * @param element - Element to dock
   * @param options - `killOnClose`: kill the element when its pane is closed via the ✕
   * button — runs cleanups registered with {@link Widget.registerCleanup} and detaches
   * nested widgets. Off by default; panes that are closed and later reused must not opt in.
   * @param dockType - Dock type (left | right | up | down | fill).
   * @param refNode - reference node
   * @param ratio - Ratio of the area to take (relative to the reference node).
   * @param title - Caption of the docked panel. */
  dock(element: HTMLElement | Viewer, dockType: DockType = DG.DOCK_TYPE.LEFT, refNode: DockNode | null = null,
       title?: string, ratio: number = 0.5, options?: IDockOptions): DockNode {
    if (options?.killOnClose) {
      const el = element instanceof Viewer ? element.root : element;
      el.setAttribute('data-kill-on-close', 'true');
    }
    return new DockNode(api.grok_DockManager_Dock(this.dart, refNode === null ? null : refNode.dart, element, dockType, title ?? '', ratio));
  }

  /**
   * Undocks the element.
   * @param object - Element to undock */
  close(object: HTMLElement | DockNode): void {
    // @ts-ignore
    if (object.dart === undefined)
      api.grok_DockManager_UndockByElement(this.dart, object);
    else
      // @ts-ignore
      api.grok_DockManager_UndockNode(this.dart, object.dart);
  }

  /**
   * Finds the node of an element.
   * @param element - Element to find the node for.
   * @returns if node is found, undefined otherwise. */
  findNode(element: HTMLElement): DockNode | undefined {
    return toJs(api.grok_DockManager_FindNode(this.dart, element));
  }

  /** Fires when a docked panel is closed; emits its content element. */
  get onClosed(): rxjs.Observable<HTMLElement> { return api.grok_DockManager_OnElementClosed(this.dart); }

  /** Fires when a panel becomes visible: its tab is selected, it is docked into a visible
   * position, or it is floated into a dialog. Emits the panel's content element. */
  get onPanelShown(): rxjs.Observable<HTMLElement> { return api.grok_DockManager_OnPanelShown(this.dart); }

  /** Fires when a panel stops being visible: its tab is deselected, it is undocked without
   * being re-docked, or it is closed. Emits the panel's content element. */
  get onPanelHidden(): rxjs.Observable<HTMLElement> { return api.grok_DockManager_OnPanelHidden(this.dart); }

  // /**
  //  * Docks the element relative to the reference node.
  //  * @param dockType - Dock type (left | right | top | down | fill).
  //  * @param ratio - Ratio of the area to take (relative to the reference node).
  //  * @param title - Name of the resulting column. Default value is agg(colName).
  //
  //  *  */
  // dockDialog(element, dockType, refNode, title = '') {
  //     return new DockNode(api.grok_DockManager_DockDialog(this.dart, refNode == null ? null : refNode.dart, element, dockType, title));
  // }
}
