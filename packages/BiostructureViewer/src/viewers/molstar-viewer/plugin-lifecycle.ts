import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import $ from 'cash-dom';
import {Subject, Subscription, Unsubscribable} from 'rxjs';

import {Viewer as RcsbViewer, ViewerProps as RcsbViewerProps} from '@rcsb/rcsb-molstar/build/src/viewer';
import {PluginContext} from 'molstar/lib/mol-plugin/context';
import {now} from 'molstar/lib/mol-util/now';
import {testEvent} from '@datagrok-libraries/utils/src/test';

/** How long the size has to hold still before the drawing buffer is remade, see {@link followHostSize}. */
const RESIZE_SETTLE_MS = 120;

// Creating, tearing down and taming a Mol* plugin, kept free of the package object so that packages built on
// top of this one can share these rather than start a second copy of Mol*.

/** Creates viewer, ensures to complete creation awaiting first render */
export async function createRcsbViewer(
  host: HTMLElement, props: Partial<RcsbViewerProps>, callLogPrefix: string = '', logger?: DG.Logger,
): Promise<RcsbViewer> {
  let viewer: RcsbViewer;
  const onEvent = new Subject<void>();
  let eventSub: Unsubscribable;
  const t1 = window.performance.now();
  await testEvent(onEvent,
    () => {
      eventSub.unsubscribe();
      const t2 = window.performance.now();
      logger?.debug(`${callLogPrefix}, creating Mol* await ${t2 - t1} ms.`);
    },
    () => {
      viewer = new RcsbViewer(host, props);
      // @ts-ignore
      eventSub = viewer.plugin.canvas3dInit.subscribe((value) => {
        if (value)
          onEvent.next();
      });
    });
  return viewer!;
}

/** Stops Mol* from drawing ball-and-stick surroundings of a clicked atom. They would duplicate the residues the
 * viewers show themselves and linger after those are turned off. */
export async function disableFocusRepresentation(plugin: PluginContext): Promise<void> {
  let focusBehaviorRef: string | null = null;
  plugin.state.behaviors.cells.forEach((cell, ref) => {
    if (cell.transform?.transformer?.id === 'ms-plugin.create-structure-focus-representation')
      focusBehaviorRef = ref as string;
  });
  if (!focusBehaviorRef) return;
  const b = plugin.state.behaviors.build();
  b.to(focusBehaviorRef).update((old) => ({...old, components: []}));
  await plugin.runTask(plugin.state.behaviors.updateTree(b));
}

/**
 * Keeps the plugin's picture following [host] as it changes size, e.g. while a splitter over it is dragged.
 * Remaking the drawing buffer clears it, and a scene of any weight takes longer to draw again than a frame, so
 * one buffer per pointer move would leave the canvas empty for most of a drag. The canvas is stretched to the
 * host by CSS, so the last picture follows the drag, and the buffer is remade and drawn in a single task once the
 * size holds still, which never puts an empty buffer on screen.
 */
export function followHostSize(plugin: PluginContext, host: HTMLElement): Subscription {
  let settle = 0;
  const sub: Subscription = ui.onSizeChanged(host).subscribe(() => {
    window.clearTimeout(settle);
    settle = window.setTimeout(() => {
      plugin.handleResize();
      plugin.canvas3d?.tick(now());
    }, RESIZE_SETTLE_MS);
  });
  sub.add(() => window.clearTimeout(settle));
  return sub;
}

export async function disposeRcsbViewer(viewer: RcsbViewer, container: HTMLElement): Promise<void> {
  await viewer.clear(); // alternative free
  viewer.plugin.dispose();
  await DG.delay(2000);
  $(container).empty();
}
