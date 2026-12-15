/** The icon at the left of a node's title: what the step does, at a glance — on a collapsed pill too.
 *  Platform things get the platform's own icon (a file by its type, a viewer, a script by its language), so a node
 *  looks like the same thing in Browse and the toolbox; the rest get a Font Awesome glyph by function, then by
 *  "what it does" category (the toolbox's section icons). */

import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';
import type {FlowNode} from './scheme';
import {fileNameOf} from '../utils/naming';

/** Toolbox section icons, by section title — also the category fallback of a node's icon. */
export const SECTION_ICONS: Record<string, string> = {
  'Cheminformatics': 'flask',
  'Bioinformatics': 'dna',
  'Data Sources': 'database',
  'Combine Tables': 'layer-group',
  'Transform Tables': 'random',
  'Column Operations': 'columns',
  'Compute Values': 'calculator',
  'Visualize': 'chart-bar',
  'Other': 'ellipsis-h',
  'Viewers': 'chart-pie',
  'Widgets': 'puzzle-piece',
  'Inputs': 'sign-in-alt',
  'Outputs': 'sign-out-alt',
  'Constants': 'hashtag',
  'Utilities': 'wrench',
  'Debug': 'bug',
};

export type NodeIconSpec =
  | {kind: 'fa'; name: string}
  /** The platform's icon for a file of that name (it goes by the extension). */
  | {kind: 'file'; fileName: string}
  /** The platform's icon for a viewer type (`DG.WidgetDescriptor`). */
  | {kind: 'viewer'; type: string}
  /** The platform's icon for the node's function entity (a script by its language). */
  | {kind: 'entity'};

/** By the value type an input node (or constant) hands on. */
const TYPE_ICONS: Record<string, string> = {
  'dataframe': 'table',
  'column': 'columns',
  'column_list': 'columns',
  'string': 'font',
  'double': 'hashtag',
  'int': 'hashtag',
  'num': 'hashtag',
  'bool': 'toggle-on',
  'datetime': 'calendar-alt',
  'file': 'file',
  'map': 'brackets-curly',
  'list': 'list',
  'string_list': 'list',
  'blob': 'file-alt',
  'byte_array': 'file-alt',
};

/** Built-in nodes by registered type name. */
const BUILTIN_ICONS: Record<string, string> = {
  'Utilities/Select Column': 'columns',
  'Utilities/Select Columns': 'columns',
  'Utilities/Select Table': 'table',
  'Utilities/Add Table View': 'window-maximize',
  'Utilities/Log': 'terminal',
  'Utilities/Info': 'info-circle',
  'Utilities/Warning': 'exclamation-triangle',
  'Utilities/ToString': 'font',
  'Utilities/To Semantic Value': 'tag',
  'Utilities/FromJSON': 'brackets-curly',
  'Utilities/ToJSON': 'brackets-curly',
  'Debug/Breakpoint': 'pause-circle',
};

/** Functions by lower-cased simple name: where the category alone would say too little. */
const FUNC_ICONS: Record<string, string> = {
  'filterrows': 'filter',
  'extractrows': 'filter',
  'deleterows': 'trash-alt',
  'selectrows': 'check-square',
  'filterrandomrows': 'random',
  'selectrandomrows': 'dice',
  'deletecolumns': 'columns',
  'tagtable': 'tag',
  'tagcolumns': 'tag',
  'expressiontocolumn': 'function',
  'addnewcolumn': 'function',
  'aggregate': 'sigma',
  'unpivot': 'exchange-alt',
  'linktables': 'link',
  'setvar': 'sign-out-alt',
  'getvar': 'sign-in-alt',
};

function inputIcon(node: FlowNode): NodeIconSpec {
  const semType = String(node.properties['semType'] ?? '').trim();
  // A molecule gets the platform's molecule glyph (what a .mol file shows in Browse), a macromolecule the Bio one.
  if (semType === 'Molecule') return {kind: 'file', fileName: 'molecule.mol'};
  if (semType === 'Macromolecule') return {kind: 'fa', name: 'dna'};
  return {kind: 'fa', name: TYPE_ICONS[node.dgOutputType ?? ''] ?? 'sign-in-alt'};
}

function funcIcon(node: FlowNode): NodeIconSpec {
  const func = node.dgFunc;
  const simple = (func?.name ?? '').toLowerCase();
  if (simple === 'openfile') {
    const path = String(node.inputValues['fullPath'] ?? '');
    return path === '' ? {kind: 'fa', name: 'folder-open'} : {kind: 'file', fileName: fileNameOf(path)};
  }
  if (simple === 'readuploadedfile') {
    const name = String(node.inputValues['fileName'] ?? '');
    return name === '' ? {kind: 'fa', name: 'file-upload'} : {kind: 'file', fileName: name};
  }
  if (func instanceof DG.Script && String(func.language) === 'flow') return {kind: 'fa', name: 'sitemap'};
  if (func instanceof DG.DataQuery) return {kind: 'entity'};
  if (FUNC_ICONS[simple]) return {kind: 'fa', name: FUNC_ICONS[simple]};
  const category = node.dgCategory ?? '';
  if (category === 'Cheminformatics' || category === 'Bioinformatics')
    return {kind: 'fa', name: SECTION_ICONS[category]};
  if (func instanceof DG.Script) return {kind: 'entity'};
  // "Other" says nothing; its toolbox ellipsis would read as a menu button on a card.
  return {kind: 'fa', name: category !== '' && category !== 'Other' ? SECTION_ICONS[category] ?? 'cog' : 'cog'};
}

export function nodeIconSpec(node: FlowNode): NodeIconSpec {
  if (node.missingFunc) return {kind: 'fa', name: 'unlink'};
  const viewerType = node.properties['viewerType'];
  if (typeof viewerType === 'string' && viewerType !== '') return {kind: 'viewer', type: viewerType};
  const typeName = node.dgTypeName ?? '';
  if (BUILTIN_ICONS[typeName]) return {kind: 'fa', name: BUILTIN_ICONS[typeName]};
  if (node.dgNodeType === 'input') return inputIcon(node);
  if (typeName.startsWith('Constants/')) {
    const type = (node.outputs['value'] as {socket?: {dgType?: string}} | undefined)?.socket?.dgType ?? '';
    return {kind: 'fa', name: TYPE_ICONS[type] ?? SECTION_ICONS['Constants']};
  }
  if (typeName.startsWith('Comparisons/')) return {kind: 'fa', name: 'equals'};
  if (node.dgFunc) return funcIcon(node);
  return {kind: 'fa', name: SECTION_ICONS['Utilities']};
}

/** Identifies what {@link buildNodeIcon} draws: the icon is rebuilt only when this changes. */
export function nodeIconKey(spec: NodeIconSpec): string {
  switch (spec.kind) {
  case 'fa': return `fa:${spec.name}`;
  case 'file': return `file:${(spec.fileName.split('.').pop() ?? '').toLowerCase()}`;
  case 'viewer': return `viewer:${spec.type}`;
  case 'entity': return 'entity';
  }
}

/** The icon element; anything the platform can't render falls back to a glyph. */
export function buildNodeIcon(spec: NodeIconSpec, node: FlowNode): HTMLElement {
  try {
    if (spec.kind === 'file') {
      const file = DG.FileInfo.fromString(spec.fileName, '');
      const el = DG.ObjectHandler.forEntity(file)?.renderIcon(file.dart);
      if (el) return el;
      return ui.iconFA('file');
    }
    if (spec.kind === 'viewer') {
      const el = DG.WidgetDescriptor.getByName(spec.type)?.createIcon() as HTMLElement | undefined;
      if (el) return el;
      return ui.iconFA('chart-bar');
    }
    if (spec.kind === 'entity' && node.dgFunc) {
      const el = DG.ObjectHandler.forEntity(node.dgFunc)?.renderIcon(node.dgFunc.dart);
      if (el) return el;
      return ui.iconFA(node.dgFunc instanceof DG.DataQuery ? 'database' : 'code');
    }
  } catch {/* a renderer that throws for this value: the glyph below */}
  return ui.iconFA(spec.kind === 'fa' ? spec.name : 'cog');
}

/** A viewer icon whose CSS class the platform doesn't define (most package viewers) draws nothing once attached. */
export function iconDrawsNothing(el: HTMLElement): boolean {
  if (!el.isConnected || !el.classList.contains('svg-icon')) return false;
  return getComputedStyle(el).backgroundImage === 'none';
}

/** What replaces a viewer icon that draws nothing: the icon the viewer's package declares (`meta.icon`, the one the
 *  platform's viewer gallery shows), else a chart glyph. */
export function viewerIconFallback(spec: NodeIconSpec): HTMLElement {
  if (spec.kind === 'viewer') {
    try {
      const func = DG.Func.find({meta: {role: 'viewer'}}).find((f) => (f.friendlyName || f.name) === spec.type);
      const icon = String(func?.options?.['icon'] ?? '');
      const root = func?.package?.webRoot ?? '';
      if (icon !== '' && root !== '')
        return ui.iconImage(spec.type, `${root.replace(/\/?$/, '/')}${icon}`);
    } catch {/* no such function or package: the glyph */}
  }
  return ui.iconFA('chart-bar');
}
