// Types used by the Diff Studio application

import * as DG from 'datagrok-api/dg';

import {EDITOR_STATE} from './editor-state';
import {TITLE} from './ui-constants';

/** Browse properties */
export type Browsing = {
  treeNode: DG.TreeViewGroup,
  browsePanel: DG.BrowsePanel,
};

/** Last called model specification */
export type LastModel = {
  info: string,
  isCustom: boolean,
};

/** Lookup data specification */
export type LookupData = {
  arr: Int32Array | Uint32Array | Float32Array | Float64Array,
  format: string | null | undefined,
};

/** Docking options */
export type UiOptions = {
  inputsTabDockRatio: number,
  graphsDockRatio: number,
  /** Skip prefetching user models and library entries (not needed by demos, slows their start) */
  skipPrefetch?: boolean,
};

/** Metadata attached to a tree item; consumed by the centralized selection handler and the
 *  context-menu builder. Carries the display/section/help fields the menu needs so it can be
 *  built from `node.value` alone. */
export type ItemPreviewMeta =
  | {kind: 'builtin', state: EDITOR_STATE, name: TITLE, section: TITLE}
  | {kind: 'custom', path: string, name: string}
  | {kind: 'external', path: string, name: string, helpUrl: string | undefined};
