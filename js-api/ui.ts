/**
 * Routines for building UI
 * @module ui
 **/

import {ElementOptions, IndexPredicate, Callback, FUNC_TYPES} from './src/const';
import {Viewer} from './src/viewer';
import {View, VirtualView} from './src/views/view';
import {
  Accordion,
  Dialog,
  InputBase,
  Menu,
  TabControl,
  TreeViewGroup,
  Widget,
  RangeSlider,
  RangeSliderStyle,
  FilesWidget,
  DateInput,
  fileShares,
  SliderOptions,
  Breadcrumbs,
  DropDown,
  DropDownMenuItems,
  DropDownMenuBuilder,
  DropDownListOptions,
  DropDownOptions,
  TypeAhead,
  TypeAheadConfig,
  ChoiceInput, MultiChoiceInput, InputForm, CodeInput, CodeConfig, MarkdownInput, MarkdownConfig,
  EmailDialog, EmailDialogOptions,
  ITabControlOptions,
} from './src/widgets';
import {toDart, toJs} from './src/wrappers';
import {Functions} from './src/functions';
import $ from 'cash-dom';
import {__obs, DragDropArgs} from './src/events';
import {HtmlUtils, _options, Utils} from './src/utils';
import * as rxjs from 'rxjs';
import {CanvasRenderer, Grid, GridCell, GridCellRenderer, Rect, SemanticValue, Size} from './src/grid';
import {DataConnection, Entity, FileInfo, Func, Group, Property, User} from './src/entities';
import { Column, DataFrame } from './src/dataframe';
import dayjs from "dayjs";
import { Wizard, WizardPage } from './src/ui/wizard';
import {ItemsGrid} from "./src/ui/items-grid";
import {ITooltipOptions, Tooltip, tooltip} from './src/widgets/tooltip';
import * as d4 from './src/api/d4.api.g';
import {IDartApi} from "./src/api/grok_api.g";
// import {Dictionary, typeaheadConfig} from "typeahead-standalone/dist/types";
// import typeahead from "typeahead-standalone";

let api: IDartApi = (typeof window !== 'undefined' ? window : global.window) as any;
declare let grok: any;

interface IRoot {
  root: Element;
}

/** Creates an instance of the element for the specified tag, and optionally assigns it a CSS class.
 * @param tagName - The name of an element. */
export function element(tagName: string, className: string | null = null): HTMLElement & any {
  let x = document.createElement(tagName);
  if (className !== null)
    _class(x, className);
  return x;
}

/** Appends multiple elements to root, and returns root.
 *  An element could be either {@link HTMLElement} or {@link Viewer}. */
export function appendAll(root: HTMLElement, elements: (HTMLElement | Viewer)[]): HTMLElement {
  let fragment = document.createDocumentFragment();
  for (let e of elements)
    fragment.appendChild(render(e));
  root.appendChild(fragment);
  return root;
}

/** Removes all child nodes, and disposes widgets that these nodes
 *  might contain. See also [remove]. */
export function empty(e: HTMLElement): HTMLElement {
  while (e.firstChild) {
    if (e.firstChild instanceof Element)
      api.grok_Widget_Kill(e.firstChild);
    e.removeChild(e.firstChild);
  }
  return e;
}

/** Adds [classes] to [e] when [flag] is true, removes them otherwise. */
export function setClass(e: HTMLElement, classes: string, flag: boolean) {
  if (flag)
    $(e).addClass(classes);
  else
    $(e).removeClass(classes);
}

/** Removes the [element] from the DOM, and disposes any widgets that
 *  the [element] might contain. See also [empty]. */
export function remove(element: HTMLElement): void {
  api.grok_Widget_Kill(element);
  element.remove();
}

/**
 * Internal helper to set element inner text and return the element for chaining.
 * Prefer using standard DOM APIs or ui.div/ui.span with content directly.
 * @internal
 */
export function _innerText(x: HTMLElement, s: string): HTMLElement {
  x.innerText = s;
  return x;
}

/**
 * Internal helper to add a CSS class and return the element for chaining.
 * Prefer using ui.element() with className parameter or standard classList API.
 * @internal
 */
export function _class(x: HTMLElement, s: string): HTMLElement {
  x.classList.add(s);
  return x;
}

/**
 * Internal helper to set text color and return the element for chaining.
 * Prefer using CSS classes for styling.
 * @internal
 */
export function _color(x: HTMLElement, s: string): HTMLElement {
  x.style.color = s;
  return x;
}

/**
 * Internal helper to set background color and return the element for chaining.
 * Prefer using CSS classes for styling.
 * @internal
 */
export function _backColor(x: HTMLElement, s: string): HTMLElement {
  x.style.backgroundColor = s;
  return x;
}

/** Creates a canvas element, optionally sized to `width` × `height` pixels (both CSS and bitmap size). */
export function canvas(width: number | null = null, height: number | null = null): HTMLCanvasElement {
  let result = element('CANVAS');
  if (height != null && width != null) {
    $(result).height(height);
    $(result).width(width);
    $(result).prop('height', `${height}`);
    $(result).prop('width', `${width}`);
  }
  return result as HTMLCanvasElement;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/typography} */
export function h1(s: string | Element, options: string | ElementOptions | null = null): HTMLHeadingElement {
  let x = element('h1');
  if (typeof s === 'string')
    x.innerText = s;
  else
    $(x).append(s);
  return _options(x, options) as HTMLHeadingElement;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/typography} */
export function h2(s: string | Element, options: string | ElementOptions | null = null): HTMLHeadingElement {
  let x = element('h2');
  if (typeof s === 'string')
    x.innerText = s;
  else
    $(x).append(s);
  return _options(x, options) as HTMLHeadingElement;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/typography} */
export function h3(s: string | Element, options: string | ElementOptions | null = null): HTMLHeadingElement {
  let x = element('h3');
  if (typeof s === 'string')
    x.innerText = s;
  else
    $(x).append(s);
  return _options(x, options) as HTMLHeadingElement;
}

/** Creates an accordion with dynamically populated panes.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/accordion} */
export function accordion(key: any = null): Accordion {
  return Accordion.create(key);
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/tab-control}
 * @param pages - list of page factories
 * @param options - see {@link ITabControlOptions} */
export function tabControl(pages?: { [key: string]: any; } | null, options?: ITabControlOptions): TabControl;
/** @deprecated Use `tabControl(pages, {vertical, key})`. Removed in 1.29. */
export function tabControl(pages: { [key: string]: any; } | null, vertical: boolean, key?: string | null): TabControl;
/** @deprecated Pass the key in the options: `tabControl(pages, {key})`. Removed in 1.29. */
export function tabControl(pages: { [key: string]: any; } | null, options: ITabControlOptions, key: string | null): TabControl;
export function tabControl(pages: { [key: string]: any; } | null = null,
                           options: boolean | ITabControlOptions = {}, key: string | null = null): TabControl {
  let tabs = typeof options === 'boolean' ? TabControl.create(options, key) : TabControl.create(options, key);
  if (pages != null) {
    for (let name of Object.keys(pages)) {
      let value = pages[name];
      tabs.addPane(name, value instanceof Function ? value : () => render(value));
    }
  }
  return tabs;
}

/** Returns DivElement with the specified inner text.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/typography} */
export function divText(text: string, options: string | ElementOptions | any | null = null): HTMLDivElement {
  let e = element('div');
  e.innerText = text;
  _options(e, options);
  return e as HTMLDivElement;
}

/** Renders the tags of an entity as chips. */
export function tags(entity: Entity): HTMLElement {
  return api.grok_UI_Tags(entity.dart);
}

export interface IMarkdownOptions {
  /** Renders the HTML in the text as is, with inline styles, event handlers, scripts and markup that runs code.
   * Pass it only for text the package itself ships, never for text from data, users or a model. */
  trusted?: boolean;
  /** @deprecated Use {@link IMarkdownOptions.trusted}: markdown is sanitized unless it is trusted. Removed in 1.30. */
  sanitize?: boolean;
}

/** Renders markdown. The HTML in it is sanitized: scripts, event handlers, inline styles and markup that runs code
 * are dropped, and links and images keep only web URLs. Pass `trusted: true` for the package's own text that needs them.
 * @see {@link https://public.datagrok.ai/js/samples/ui/components/markdown} */
export function markdown(text: string, options?: IMarkdownOptions): HTMLElement {
  return api.grok_UI_Markdown(text, !(options?.trusted ?? options?.sanitize === false));
}

/** An icon by name: Font Awesome by default (`'plus'`), an SVG icon for `.svg` names or `style: 'svg'`,
 * an image for a URL, an absolute path or a data URI. See also {@link icons} for the common ones.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/icons} */
export function icon(name: string, options?: {onClick?: (event: MouseEvent) => void, tooltip?: string, style?: 'fa' | 'svg' | 'image'}): HTMLElement {
  const style = options?.style ?? (name.endsWith('.svg') ? 'svg' : /^(https?:|\/|data:)/.test(name) ? 'image' : 'fa');
  const handler = options?.onClick ?? null;
  const tooltipMsg = options?.tooltip ?? null;
  return style === 'svg' ? iconSvg(name, handler, tooltipMsg)
    : style === 'image' ? iconImage(name.split('/').pop()!.split('.')[0], name, handler, tooltipMsg)
    : iconFA(name, handler, tooltipMsg);
}

/** Returns a font-awesome icon with the specified name, handler, and tooltip.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/icons}
 * @param name - icon name (omit the "fa-" prefix) */
export function iconFA(name: string, handler: ((this: HTMLElement, ev: MouseEvent) => any) | null = null, tooltipMsg: string | null = null): HTMLElement {
  let i = element('i');
  i.classList.add('grok-icon');
  i.classList.add('fal');
  i.classList.add(`fa-${name}`);
  if (handler !== null)
    i.addEventListener('click', handler);
  if (tooltipMsg !== null) {
    tooltip.bind(i, tooltipMsg);
    i.setAttribute('aria-label', tooltipMsg);
  }
  return i;
}

/** Same as iconFA but also blue. */
export function iconFAB(name: string, handler: ((this: HTMLElement, ev: MouseEvent) => any) | null = null, tooltipMsg: string | null = null): HTMLElement {
  return _options(iconFA(name, handler, tooltipMsg), {classes: 'grok-icon-blue'});
}

/** An icon with a background image: [path] is a URL, an absolute path, a data URI, or a file name under `/images/`. */
export function iconImage(name: string, path: string,
                          handler: ((this: HTMLElement, ev: MouseEvent) => any) | null = null,
                          tooltipMsg: string | null = null,
                          options: ElementOptions | null = null
                          ): HTMLElement {
  let i = element('i');
  i.classList.add('grok-icon');
  i.classList.add('image-icon');
  if (!path.startsWith('http') && !path.startsWith('/') && !path.startsWith('data:'))
    path = `/images/${path}`;
  i.style.backgroundImage = `url(${path})`;
  if (handler !== null)
    i.addEventListener('click', handler);
  if (tooltipMsg !== null) {
    tooltip.bind(i, tooltipMsg);
    i.setAttribute('aria-label', tooltipMsg);
  }
  return _options(i, options);
}


/** Creates an icon for the SVG image
 * Usage:
 * - iconSvg('ai.svg') would map to /images/ai.svg
 * - iconSvg('ai') would map to the `svg-ai` class
 *  */
export function iconSvg(name: string, handler: ((this: HTMLElement, ev: MouseEvent) => any) | null = null, tooltipMsg: string | null = null): HTMLElement {
  const i: HTMLElement = element('i');
  i.classList.add('svg-icon');
  i.classList.add('grok-icon');

  i.dataset['name'] = (name.includes('.') ? name.split('.')[0] : name);
  if (name.includes('.svg'))
    i.style.backgroundImage = `url('/images/${name}')`;
  else
    i.classList.add(`svg-${name}`);

  if (handler !== null)
    i.addEventListener('click', handler);
  if (tooltipMsg !== null) {
    tooltip.bind(i, tooltipMsg);
    i.setAttribute('aria-label', tooltipMsg);
  }
  return i;
}

/** Resolves a widget, an object with a `root`, or a cash/jQuery set to its DOM element; other values pass through. */
export function extractRoot(x: any): HTMLElement | null {
  if (x == null)
    return null;
  if (x instanceof Widget)
    return x.root;
  if (typeof x.root !== 'undefined')
    return x.root;
  if (typeof x.wrap === 'function') {
    if (x.length === 1)
      return x[0];
    else
      return span(x.get());
  }  // jquery (cash) object
  return x;
}

//function applyToNode(HTMLElement element)

/** Renders object to html element. */
export function render(x: any, options?: ElementOptions): HTMLElement {
  function renderImpl() {
    x = extractRoot(x);
    if (x == null)
      return div();
    if (api.grok_UI_Render == null)
      return x;
    return api.grok_UI_Render(x);
  }
  return _options(renderImpl(), options);
}

/** Renders a table cell to html element, taking into account grid's formatting and color-coding. */
// export function renderCell(tableCell) {
//
// }

/** Renders a table cell to html element,
 * Takes into account grid's formatting and color-coding. */
// export function renderForm(table, columnNames = null) {
//   return null;
// }

/** Renders object to html card. */
export function renderCard(x: object, inGallery: boolean = true): HTMLElement {
  if (inGallery)
    return api.grok_UI_RenderCardInGallery(x);
  return api.grok_UI_RenderCard(x);
}

/** Renders multiple objects as a span */
export function span(x: any[], options: string | ElementOptions | null = null): HTMLElement {
  return _options(api.grok_UI_Span(x), options);
}

/** Renders [x] through its {@link ObjectHandler} markup renderer, falling back to {@link render}. */
export function renderInline(x: HTMLElement): HTMLElement {
  let handler = ObjectHandler.forEntity(x);
  return handler == null ? render(x) : handler.renderMarkup(x);
}


/** Renders inline text, calling [renderMarkup] for each non-HTMLElement.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/typography} */
export function inlineText(objects: any[]): HTMLElement {
  return span(objects.map((item) => renderInline(item)));
}


export function div(children: any[] | string | HTMLElement = [], options: string | ElementOptions | null = null): HTMLDivElement {
  if (!Array.isArray(children))
    children = [children];
  let d = document.createElement('div');
  if (children != null) {
    $(d).append(children.map(x => render(x)));
  }
  _options(d, options);
  $(d).addClass('ui-div');
  return d;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/info-bar}
 */
export function info(children: HTMLElement[] | HTMLElement | string, header: string | null = null, reopenable: boolean = true): HTMLDivElement {
  let root: HTMLDivElement | null;
  let divContent: HTMLElement[] = [];
  let divActual: HTMLDivElement | null = null;
  let show = iconFA('lightbulb-exclamation', () => {
    if (divActual) divActual.style.display = 'block';
    close.style.display = 'block';
    show.style.display = 'none';
  }, 'Show info');
  let close = iconFA('times', () => {
    if (divActual) divActual.style.display = 'none';
    close.style.display = 'none';
    show.style.display = reopenable ? 'block' : 'none';
  }, 'Close');
  if (header !== null && header !== undefined) {
    divContent.push(h1(header));
  }
  if (!Array.isArray(children)) {
    if (children === null || typeof children === 'string') {
      children = [divText(<string>children)];
    } else {
      children = [children];
    }
  }
  divContent = divContent.concat(children);
  divActual = div(divContent, 'grok-info-bar');
  root = div([show, close, divActual], 'grok-info-bar-container');
  return root;
}

/** Div flex-box container that positions child elements vertically.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/containers/flexbox} */
export function divV(items: any[], options: string | ElementOptions | null = null): HTMLDivElement {
  return <HTMLDivElement>_options(api.grok_UI_DivV(items == null ? null : items.map(x => render(x)), 'ui-div'), options);
}

/** Div flex-box container that positions child elements horizontally.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/containers/flexbox} */
export function divH(items: (HTMLElement | null)[], options: string | ElementOptions | null = null): HTMLDivElement {
  return <HTMLDivElement>_options(api.grok_UI_DivH(items == null ? null : items.map(x => render(x)), 'ui-div'), options);
}

/** The Space row of the Save project dialog from the {@link FUNC_TYPES.SPACE_SAVE_ROW} function, or null without one.
 * `homeId` is the project's space, `name` is checked against the picked space, `projectId` is the saved project;
 * `options` replace what the empty space box shows and its tooltip, for a dialog that saves something else. */
export async function spaceSaveRow(homeId?: string | null, name?: string, projectId?: string | null,
  options?: {placeholder?: string, tooltip?: string}): Promise<Widget | null> {
  const func = Func.find({meta: {role: FUNC_TYPES.SPACE_SAVE_ROW}})[0];
  return func === undefined ? null :
    await func.apply({homeId: homeId ?? null, name: name ?? '', projectId: projectId ?? null, ...options});
}

/** Renders content as a card. */
export function card(content: HTMLElement): HTMLDivElement {
  return div([content], 'd4-item-card');
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/loading-indicators}
 */
export function loader(): any {
  return api.grok_UI_Loader();
}

/**
 * Sets an update indicator on the specified element.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/update-indicator}
 * @param updating - whether the indicator should be shown */
export function setUpdateIndicator(element: HTMLElement, updating: boolean = true, message: string = 'Updating...', onCancel?: Callback): void {
  return api.grok_UI_SetUpdateIndicator(element, updating, message, onCancel);
}

/**
 * Creates a button with the specified text, click handler, and tooltip.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/buttons} */
export function button(content: string | Element | (string | Element)[], handler: Callback, tooltip: string | null = null): HTMLButtonElement {
  return api.grok_UI_Button(content, handler, tooltip);
}

/** A large (primary) button. */
export function bigButton(text: string, handler: Callback, tooltip: string | null = null): HTMLButtonElement {
  return api.grok_UI_BigButton(text, handler, tooltip);
}

/**
 * Creates a toggle button (`d4-toggle-button`). When clicked, marks itself as current
 * (`d4-current`) and clears that class from sibling toggle buttons under the same parent.
 * Wrap a set of these in {@link toggleButtonGroup} to get the group container styling.
 * @param caption  Button text.
 * @param handler  Invoked on click after the active state is updated.
 * @param tooltip  Tooltip shown on hover. */
export function toggleButton(caption: string, handler: Callback | null = null, tooltip: string | null = null): HTMLDivElement {
  return api.grok_UI_ToggleButton(caption, handler, tooltip);
}

/**
 * Wraps a list of {@link toggleButton}s in a vertical `d4-toggle-button-group` container.
 * @param buttons      Toggle buttons to group.
 * @param toggleFirst  If true, marks the first button as `d4-current`. */
export function toggleButtonGroup(buttons: HTMLDivElement[], toggleFirst: boolean = false): HTMLDivElement {
  return api.grok_UI_ToggleButtonGroup(buttons, toggleFirst);
}

/**
 * Creates a combo popup with the specified icons and items.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/combo-popup}
 * @param handler - (item) => {...}
 * @param renderer - (item) => {...} */
export function comboPopup(caption: string | HTMLElement, items: string[], handler: (item: any) => void, renderer?: ((item: any) => HTMLElement) | null): HTMLElement {
  return api.grok_UI_ComboPopup(caption, items, handler, renderer ? (item: any) => renderer(toJs(item)) : null);
}

/**
 * Creates a combo popup with the specified icons and items */
export function comboPopupItems(caption: string | HTMLElement, items: { [key: string]: Callback }): HTMLElement {
  return api.grok_UI_ComboPopup(caption, Object.keys(items), (key: string) => items[key](), null);
}

/** Creates an html table based on [map].
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/html-tables}
*/
export function tableFromMap(map: { [key: string]: any }, showCopyValue: boolean = false): HTMLTableElement {
  return api.grok_UI_TableFromMap(map, showCopyValue);
}

/** Options for {@link pickFileFromFiles}. */
export interface IPickFileOptions {
  /** Several files at once: every file and folder selected on OK (Ctrl+click, Shift+click), as a list. */
  multiple?: boolean;
  /** Browses this file share alone, as the platform's file input bound to a connection does; its root is a pick too,
   * as a folder. A file is then picked on OK only, not by a double-click. */
  connection?: DataConnection;
  /** What the dialog asks for: a `file` (the default), a `folder`, or `all` (either). It names it in the title, and
   * inside a {@link connection} `folder` lists folders only; the pick itself is not checked against it. */
  mode?: 'file' | 'folder' | 'all';
}

/** Opens the platform's 'Select a file' dialog over the file shares tree, or over the files of one share.
 * Resolves with the file double-clicked, or the file or folder selected on OK
 * (its {@link FileInfo.fullPath} names it on the share) — with `multiple`, with all of
 * them — or null when the dialog is closed without a pick.
 * @example
 * const file = await ui.pickFileFromFiles();
 * if (file !== null)
 *   grok.shell.info(file.fullPath);
 * const files = await ui.pickFileFromFiles({multiple: true});
 * @see {@link https://public.datagrok.ai/js/samples/ui/dialogs/pick-file} */
export function pickFileFromFiles(options: IPickFileOptions & {multiple: true}): Promise<FileInfo[] | null>;
export function pickFileFromFiles(options?: IPickFileOptions & {multiple?: false}): Promise<FileInfo | null>;
export function pickFileFromFiles(options?: IPickFileOptions): Promise<FileInfo | FileInfo[] | null>;
export async function pickFileFromFiles(options: IPickFileOptions = {}): Promise<FileInfo | FileInfo[] | null> {
  return toJs(await api.grok_UI_PickFileFromFiles(options.multiple === true, toDart(options.connection),
    options.mode ?? 'file')) ?? null;
}

/** Opens the platform's 'Select a file' dialog over the file shares tree.
 * Resolves with the first dataframe of the picked file, or null when the dialog
 * is closed without a pick. */
export async function pickTableFromFiles(): Promise<DataFrame | null> {
  return toJs(await api.grok_UI_PickTableFromFiles()) ?? null;
}

/** Opens the platform's 'Select a database query' dialog; running a query that
 * produces a dataframe resolves with it once all its rows have arrived, closing
 * without one resolves with null. */
export async function pickTableFromQuery(): Promise<DataFrame | null> {
  return toJs(await api.grok_UI_PickTableFromQuery()) ?? null;
}

/** Creates an editable html table for the specified items (rows) and properties (columns). */
export function tableFromProperties(items: any[], properties: Property[]) {
  return table(items,
    (item, _) => properties.map((p) => InputBase.forProperty(p, item).input),
    properties.map((p) => p.name));
}

/** Creates a visual table based on [items] and [renderer].
 * Note: the `ind` passed to [renderer] is 1-based (HTML table row indexing), not 0-based. */
export function table<T>(items: T[], renderer: ((item: T, ind: number) => any) | null, columnNames: string[] | null = null): HTMLTableElement {
  return toJs(api.grok_HtmlTable(items, renderer !== null ? (object: any, ind: number) => renderer(toJs(object), ind) : null, columnNames)).root;
}

/** Waits for `Future<Element>` function to complete and collect its result.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/loading-indicators}
*/
export function wait(getElement: () => Promise<HTMLElement>): any {
  return toJs(api.grok_UI_Wait(getElement));
}

/** Waits for `Future<Element>` function to complete and collect its result as a ui.box.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/loading-indicators}
*/
export function waitBox(getElement: () => Promise<HTMLElement>): any {
  return toJs(api.grok_UI_WaitBox(getElement));
}

/** Creates a visual element representing list of [items].
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/list}
*/
export function list(items: any[], options?: {processNode?: (node: HTMLElement) => void, maxRows?: number}): HTMLElement {
  const host: HTMLElement = api.grok_UI_List(Array.from(items).map(toDart), options?.maxRows ?? 20);
  if (options?.processNode != null)
    for (const c of Array.from(host.children))
      options.processNode(c as HTMLElement);
  return host;
}
/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/iframe}
 */
export function iframe(options?: {src?: string, width?: string, height?: string}) {
  let frame = element('iframe') as HTMLIFrameElement;
  if (options?.src != null)
    frame.src = options?.src;
  if (options?.width != null) {
    frame.width = options.width;
    frame.style.width = options.width;
  }
  if (options?.height != null) {
    frame.height = options.height;
    frame.style.height = options.height;
  }

  return frame;
}

function _link(element: HTMLElement, target: string | Callback, tooltipMsg?: string): void {
  if (!tooltipMsg && typeof target === 'string')
    tooltipMsg = 'Open in new tab';

  element.style.cursor = 'pointer';
  element.addEventListener('click', (_) => {
    if (target instanceof Function)
      target();
    else
      window.open(target, '_blank');
  });

  tooltip.bind(element, tooltipMsg);
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/image}
 */
export function image(src: string, width: number, height: number, options?: {target?: string | Callback, tooltipMsg?: string}) {
  let image = element('div') as HTMLDivElement;
  image.classList.add('ui-image');

  image.style.backgroundImage = `url(${src})`;
  image.style.width = `${width}px`;
  image.style.height = `${height}px`;

  if (options?.target)
    _link(image, options?.target, options?.tooltipMsg);

  return image;
}

/** Creates an `<a>` element. */
export function link(
    text: string,
    target: string | Callback | object,
    tooltipMsg?: string,
    options?: string | ElementOptions | null): HTMLAnchorElement {
  let link = element('a') as HTMLAnchorElement;
  link.classList.add('ui-link');
  link.innerText = text;
  if (target instanceof Function) {
    link.addEventListener('click', (_) => target());
  }
  else if (typeof target === 'string') {
    link.classList.add('d4-link-external')
    link.href = target;
    link.target = '_blank';
  }
  else {
    bind(target, link);
  }
  tooltip.bind(link, tooltipMsg);
  _options(link, options);
  return link;
}

/** Creates a [Dialog].
 * Example: {@link https://public.datagrok.ai/js/samples/ui/containers/splitters}
*/
export function dialog(options?: { title?: string, helpUrl?: string, showHeader?: boolean, showFooter?: boolean } | string): Dialog {
  return Dialog.create(options);
}

/**
 * Creates an email dialog with editable subject/to/bcc, a markdown body,
 * and attachment management.
 */
export function composeEmail(options?: EmailDialogOptions): EmailDialog {
  return EmailDialog.create(options);
}

/** Binds [item] with the [element]. It enables selecting it as a current object, drag-and-drop,
 * tooltip, and popup menu.*/
export function bind(item: any, element: HTMLElement, options?: {contextMenu: boolean}): HTMLElement {
  return api.grok_UI_Bind(toDart(item), element, options?.contextMenu);
}

/** Shows popup with the [element] near the [anchor].
 * tooltip, and popup menu. */
export function showPopup(element: HTMLElement, anchor: HTMLElement, options?: {vertical?: boolean, dx?: number,
  dy?: number, smart?: boolean}): Element {
  return api.grok_UI_ShowPopup(element, anchor, options?.vertical ?? false, options?.dx ?? 0, options?.dy ?? 0, options?.smart ?? true);
}

/** Options of {@link rangeSlider}: [minRange]..[maxRange] is the full extent, [min]..[max] the selected part (the whole extent when omitted). */
export interface RangeSliderOptions {
  minRange: number;
  maxRange: number;
  min?: number;
  max?: number;
  vertical?: boolean;
  style?: RangeSliderStyle | SliderOptions;
}

/** A two-thumb slider over [minRange]..[maxRange] with [min]..[max] selected.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/range-slider} */
export function rangeSlider(options: RangeSliderOptions): RangeSlider;
export function rangeSlider(minRange: number, maxRange: number, min: number, max: number, vertical?: boolean, style?: RangeSliderStyle | SliderOptions): RangeSlider;
export function rangeSlider(minRange: number | RangeSliderOptions, maxRange: number = 0, min: number = 0, max: number = 0, vertical: boolean = false, style: RangeSliderStyle | SliderOptions = 'barbell'): RangeSlider {
  const o: RangeSliderOptions = typeof minRange === 'number' ? {minRange, maxRange, min, max, vertical, style} : minRange;
  const rs = RangeSlider.create(o.vertical ?? false, o.style ?? 'barbell');
  rs.setValues(o.minRange, o.maxRange, o.min ?? o.minRange, o.max ?? o.maxRange);
  return rs;
}

/**
 * Creates a virtual list widget.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/views/virtual-view}
 * @param length - number of elements
 * @param verticalScroll - vertical or horizontal scrolling
 * @param maxColumns - maximum number of items on the non-scrolling axis */
export function virtualView(length: number, renderer: (index: number) => HTMLElement, verticalScroll: boolean = true, maxColumns: number = 1000): VirtualView {
  let view = VirtualView.create(verticalScroll, maxColumns);
  view.setData(length, renderer);
  return view;
}


interface IPopupMenuOptions {
  show?: boolean;
}

/** Functions for items, object initializers for groups */
type IMenuInit = () => void | { [key: string]: IMenuInit; };

/**
 * Example:
 *  ui.popupMenu({
 *     'About': () => grok.shell.info('About'),
 *     'File': {
 *       'Open': () => grok.shell.info('Open'),
 *       'Close': () => grok.shell.info('Close'),
 *     }
 *   });
 *  */
export function popupMenu(items?: IMenuInit, options?: IPopupMenuOptions): Menu {
  function populate(menu: Menu, item: { [key: string]: any; }) {
    for (let key of Object.keys(item)) {
      let value = item[key];
      if (value instanceof Function)
        menu.item(key, value);
      else
        populate(menu.group(key), value);
    }
  }

  let menu = Menu.popup();
  if (items)
    populate(menu, items);

  if (options?.show !== false)
    menu.show();

  return menu;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/interactivity/drag-and-drop}
 */
export function makeDraggable<T>(e: Element,
    options?: {
      allowCopy?: () => boolean,
      check?: () => boolean,
      getDragObject?: () => any,
      getDragCaption?: () => any,
      dragObjectType?: string,
      getDragHint?: () => string,
      getDragContext?: () => any,
      onDragStart?: (me: MouseEvent) => boolean,
      onDragEnd?: () => void
    }): Element {
  return api.grok_UI_MakeDraggable(e,
      options?.allowCopy,
      options?.check,
      options?.getDragObject ? () => toDart(options.getDragObject!()) : null,
      options?.getDragCaption ? () => toDart(options.getDragCaption!()) : null,
      options?.dragObjectType,
      options?.getDragHint,
      options?.getDragContext ? () => toDart(options.getDragContext!()) : null,
      options?.onDragStart,
      options?.onDragEnd
  );
}

/** Options for {@link makeDroppable}. All callbacks are optional; pass only what you need. */
export interface IDragAndDropOptions<T = any> {
  /** Fast predicate used to decide whether to show a drop zone for `dragObject`. */
  acceptDrop?: (dragObject: T) => boolean;
  /** Predicate called with the full {@link DragDropArgs} — veto by returning false or setting `args.handled = true`. */
  acceptDrag?: (args: DragDropArgs<T>) => boolean;
  /** Handles the drop. Read `args.dragObject`, `args.copying`, `args.link`, etc. */
  doDrop?: (args: DragDropArgs<T>) => void;
  /** Fires when a drag session starts and this zone is eligible. */
  onBeginDrag?: (args: DragDropArgs<T>) => void;
  /** Fires when a drag session ends (whether it landed here or not). */
  onEndDrag?: (args: DragDropArgs<T>) => void;
  onMouseEnter?: (e: MouseEvent, args: DragDropArgs<T>) => void;
  onMouseOver?: (e: MouseEvent, args: DragDropArgs<T>) => void;
  onMouseLeave?: (e: MouseEvent, args: DragDropArgs<T>) => void;
  onMouseOut?: (e: MouseEvent, args: DragDropArgs<T>) => void;
  /** Returns the element that should receive the `d4-drop` class during the drag. */
  getDropElement?: () => Element;
  /** Returns a custom drop-zone element, replacing the default `.d4-drop-zone`. */
  makeDropZone?: () => Element;
  /** Transforms the default rectangle used to position the drop zone over the host. */
  dropZoneRectTransformation?: (r: Rect) => Rect;
  /** Text shown inside the default drop zone. */
  dropSuggestion?: string;
  /** When false, suppresses the default `d4-drop-zone` element. Defaults to true. */
  dropIndication?: boolean;
}

/** Makes [e] a drop target; see {@link IDragAndDropOptions} for the callbacks. */
export function makeDroppable<T = any>(e: Element, options?: IDragAndDropOptions<T>): void {
  const wrapObj = <R>(cb?: (o: T) => R) =>
      cb ? (o: any) => cb(toJs(o)) : null;
  const wrapArgs = <R>(cb?: (a: DragDropArgs<T>) => R) =>
      cb ? (a: any) => cb(toJs(a)) : null;
  const wrapMouse = (cb?: (e: MouseEvent, a: DragDropArgs<T>) => void) =>
      cb ? (me: MouseEvent, a: any) => cb(me, toJs(a)) : null;
  const wrapRect = (cb?: (r: Rect) => Rect) =>
      cb ? (r: any) => toDart(cb(toJs(r))) : null;
  api.grok_UI_MakeDroppableEx(e,
      wrapObj(options?.acceptDrop),
      wrapArgs(options?.acceptDrag),
      wrapArgs(options?.doDrop),
      wrapArgs(options?.onBeginDrag),
      wrapArgs(options?.onEndDrag),
      wrapMouse(options?.onMouseEnter),
      wrapMouse(options?.onMouseOver),
      wrapMouse(options?.onMouseLeave),
      wrapMouse(options?.onMouseOut),
      options?.getDropElement ?? null,
      options?.makeDropZone ?? null,
      wrapRect(options?.dropZoneRectTransformation),
      options?.dropSuggestion ?? null,
      options?.dropIndication ?? null,
  );
}

/** Keeps the string values of [inputs] in sync: a change in one is copied to the others. */
export function bindInputs(inputs: InputBase[]): rxjs.Subscription[] {
  let s: rxjs.Subscription[] = [];
  inputs.map((i) => {
    inputs.map((j) => {
      if (j != i)
        s.push(j.onChanged.subscribe(() => {
          i.notify = false;
          i.stringValue = j.stringValue;
          i.notify = true;
        }));
    })
  });
  return s;
}

/** A form built from [inputs]; same as {@link form}. */
export function inputs(inputs: Iterable<InputBase>, options: any = null) {
  return form([...inputs], options, true);
}

/** Creates new nodes tree.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/tree-view} */
export function tree(): TreeViewGroup {
  return TreeViewGroup.tree();
}


// TODO: create a new file - inputs.ts for these inputs
export namespace input {
  interface IIndexable {
    [key: string]: any;
  }

  const optionsMap: {[key: string]: (input: InputBase, option: any) => void} = {
    value: (input, x) => input.value = input.inputType === d4.InputType.File ? toDart(x) :
      [d4.InputType.Files, d4.InputType.Columns, d4.InputType.Tags].includes(input.inputType) ? x.map((elem: any) => toDart(elem)) : x,
    nullable: (input, x) => input.nullable = x, // finish it?
    property: (input, x) => input.property = x,
    tooltipText: (input, x) => input.setTooltip(x),
    onCreated: (input, x) => x(input),
    onValueChanged: (input, x) => input.onChanged.subscribe(() => x(input.value, input)),
    clearIcon: (input, x) => api.grok_StringInput_AddClearIcon(input.dart, x),
    escClears: (input, x) => api.grok_StringInput_AddEscClears(input.dart, x),
    size: (input, x) => api.grok_TextInput_SetSize(input.dart, x.width, x.height),
    placeholder: (input, x) => (input.input as HTMLInputElement).placeholder = x,
    items: (input, x) => input.inputType === d4.InputType.Choice ? (input as ChoiceInput<typeof x>).items = x :
      input.inputType === d4.InputType.Table ? (input as ChoiceInput<typeof x>).items = x.map((elem: DataFrame) => toDart(elem)) :
        input.inputType === d4.InputType.MultiChoice ? api.grok_MultiChoiceInput_Set_Items(input.dart, x) :
          [d4.InputType.User, d4.InputType.UserGroups, d4.InputType.Tags].includes(input.inputType) ? api.grok_TagsInput_Set_Suggestion_Items(input.dart, x.map((elem: any) => toDart(elem))) :
            api.grok_RadioInput_Set_Items(input.dart, x),
    icon: (input, x) => api.grok_StringInput_AddIcon(input.dart, x),
    available: (input, x) => api.grok_ColumnsInput_ChangeAvailableColumns(input.dart, x),
    checked: (input, x) => api.grok_ColumnsInput_ChangeCheckedColumns(input.dart, x),
    additionalColumns: (input, x) => setInputAdditionalColumns(input, x),
    onAdditionalColumnsChanged: (input, x) => setInputAdditionalColumnsOnChanged(input, x),
    additionalColumnProperties: (input, x) => setAdditionalColumnProperties(input, x),
    showSelectedColsOnTop: (input, x) => api.grok_ColumnsInput_SetShowSelectedColsOnTop(input.dart, x),
    showOnlyColorBox: (input, x) => api.grok_ColorInput_SetShowOnlyColorBox(input.dart, x),
    useAlphaChannel: (input, x) => api.grok_ColorInput_SetUseAlphaChannel(input.dart, x),
    allowNew: (input, x) => api.grok_TagsInput_Set_Allow_New(input.dart, x),
    multiValue: (input, x) => api.grok_TagsInput_Set_MultiValue(input.dart, x),
    acceptExtensions: (input, x) => api.grok_FilesInput_Set_AcceptExtensions(input.dart, x),
    itemToString: (input, x) => api.grok_TagsInput_Set_ItemToString(input.dart, x),
    getSuggestions:(input, x) => api.grok_TagsInput_Set_GetSuggestions(input.dart, x),
    createTagLabel: (input, x) => api.grok_TagsInput_Set_CreateTagLabel(input.dart, x),
    createNewItem: (input, x) => api.grok_TagsInput_Set_CreateNewItem(input.dart, x),
  };

  function setInputOptions(input: InputBase, inputType: d4.InputType, options?: IInputInitOptions, ignoreProp: boolean = false): void {
    if (options === null || options === undefined)
      return;
    const specificOptions = (({value, property, elementOptions, onCreated, onValueChanged, ...opt}) => opt)(options);
    if (!options.property && !ignoreProp)
      options.property = Property.fromOptions({name: input.caption, type: inputType as string});
    if (specificOptions.nullable !== undefined)
      optionsMap['nullable'](input, specificOptions.nullable);
    for (let key of Object.keys(specificOptions)) {
      if (['min', 'max', 'step', 'format', 'showSlider', 'showPlusMinus'].includes(key) && options.property)
        (options.property as IIndexable)[key] = (specificOptions as IIndexable)[key];
      if (key === 'table' && (specificOptions as IIndexable)[key] !== undefined) {
        const filter = (specificOptions as IIndexable)['filter'];
        inputType === d4.InputType.Column ? setColumnInputTable(input, (specificOptions as IIndexable)[key], filter) :
          setColumnsInputTable(input, (specificOptions as IIndexable)[key], filter);
      }
      if (key !== 'nullable' && optionsMap[key] !== undefined)
        optionsMap[key](input, (specificOptions as IIndexable)[key]);
    }
    const baseOptions = (({value, nullable, property, onCreated, onValueChanged}) => ({value, nullable, property, onCreated, onValueChanged}))(options);
    for (let key of Object.keys(baseOptions)) {
      if (key === 'value' && baseOptions[key] !== undefined)
        options.property ? options.property.defaultValue = Array.isArray(baseOptions[key]) ? (baseOptions[key] as unknown[]).map((elem) => toDart(elem)) :
          toDart(baseOptions[key]) : optionsMap[key](input, (baseOptions as IIndexable)[key]);
      if (key === 'nullable' && baseOptions[key] !== undefined)
        options.property ? options.property.nullable = baseOptions[key]! : optionsMap[key](input, (baseOptions as IIndexable)[key]);
      if ((baseOptions as IIndexable)[key] !== undefined && optionsMap[key] !== undefined)
        optionsMap[key](input, (baseOptions as IIndexable)[key]);
    }
  }

  export interface IInputInitOptions<T = any> {
    value?: T;
    property?: Property;
    nullable?: boolean;
    elementOptions?: ElementOptions;
    tooltipText?: string;
    onCreated?: (input: InputBase<T>) => void;
    onValueChanged?: (value: T, input: InputBase<T>) => void;
  }

  export interface INumberInputInitOptions<T> extends IInputInitOptions<T> {
    min?: number;
    max?: number;
    step?: number;
    showSlider?: boolean;
    showPlusMinus?: boolean;
    format?: string;
  }

  export interface IChoiceInputInitOptions<T> extends IInputInitOptions<T> {
    items?: T[];
  }

  export interface TagsInputConfig<T> extends IMultiChoiceInputInitOptions<T> {
    items?: T[];
    tags?: T[];
    showButton?: boolean;
    allowNew?: boolean;
    multiValue?: boolean;
    itemToString?: (item: T) => string;
    getSuggestions?: (inputText: string) => Promise<T[]>;
    createTagLabel?: (item: T) => Element;
    createNewItem?: (inputText: string) => T;
  };

  export interface IMultiChoiceInputInitOptions<T> extends Omit<IChoiceInputInitOptions<T>, 'value'> {
    value?: T[];
  }

  export interface IStringInputInitOptions<T> extends IInputInitOptions<T> {
    clearIcon?: boolean;
    escClears?: boolean;
    icon?: string | HTMLElement;
    placeholder?: string;
    // typeAheadConfig?: typeaheadConfig<Dictionary>; // - if it is set - create TypeAhead - make it for text input
  }

  export interface ITextAreaInputInitOptions<T> extends IInputInitOptions<T> {
    size?: Size;
  }

  export interface IColumnInputInitOptions<T> extends IInputInitOptions<T> {
    table?: DataFrame;
    filter?: (col: Column) => boolean;
  }

  export interface IColumnsInputInitOptions<T> extends IColumnInputInitOptions<T> {
    available?: string[];
    checked?: string[];
    additionalColumns?: { [key: string]: Column[] };
    onAdditionalColumnsChanged?: (additionalColumns: { [key: string]: Column[] }) => void;
    additionalColumnProperties?: Property[];
    showSelectedColsOnTop?: boolean;
  }

  export interface IColorInputInitOptions<T> extends IInputInitOptions<T> {
    showOnlyColorBox?: boolean;
    /** Adds an alpha (opacity) channel to the picker; the value becomes "#rrggbbaa" for non-opaque colors. */
    useAlphaChannel?: boolean;
  }

  export interface IFilesInputInitOptions<T> extends IInputInitOptions<T> {
    acceptExtensions?: string[];
  }

  /** Set the table specifically for the column input */
  export function setColumnInputTable(input: InputBase, table: DataFrame, filter?: (column: Column) => boolean) {
    const columnsFilter = typeof filter === 'function' ? (x: any) => filter!(toJs(x)) : null;
    api.grok_ColumnInput_ChangeTable(input.dart, table.dart, columnsFilter);
  }

  /** Set the table specifically for the columns input */
  export function setColumnsInputTable(input: InputBase, table: DataFrame, filter?: (column: Column) => boolean) {
    const columnsFilter = typeof filter === 'function' ? (x: any) => filter!(toJs(x)) : null;
    api.grok_ColumnsInput_ChangeTable(input.dart, table.dart, columnsFilter);
  }

  /** Sets additional columns for the columns input */
  export function setInputAdditionalColumns(input: InputBase, additionalColumns: { [key: string]: Column[] }): void {
    if (!additionalColumns)
      return;
    const mapToSet: { [key: string]: any } = {};
    for (const [key, columns] of Object.entries(additionalColumns))
      mapToSet[key] = columns.map(c => c.dart);
    api.grok_ColumnsInput_SetAdditionalColumns(input.dart, toDart(mapToSet));
  }

  /** Sets additional columns on change event for the columns input */
  export function setInputAdditionalColumnsOnChanged(input: InputBase, onChange: (values: { [key: string]: Column[] }) => void): void {
    if (!onChange)
      return;
    api.grok_ColumnsInput_SetOnAdditionalColumnsChanged(input.dart, !onChange ? null : toDart((values: any) => {
      values = toJs(values);
      for (const key of Object.keys(values))
        values[key] = values[key].map(toJs);
      onChange(values);
    }));
  }

  /** Sets the properties edited for each additional column of a columns input. */
  export function setAdditionalColumnProperties(input: InputBase, properties: Property[]): void {
    api.grok_ColumnsInput_SetAdditionalColumnProperties(input.dart, properties.map((toDart)));
  }

  /** Creates input for the specified property, and optionally binds it to the specified object */
  export function forProperty(property: Property, source: any = null, options?: IInputInitOptions): InputBase {
    const input = InputBase.forProperty(property, source);
    setInputOptions(input, input.inputType, options, true);
    return input;
  }

  /** Creates an input of the specified {@link InputType}. */
  export function forInputType(inputType: d4.InputType | string): InputBase {
    return InputBase.forInputType(inputType);
  }

  /** An editable grid of [items] with one input per property. */
  export function grid(items: any[], properties: Property[]): ItemsGrid {
    return new ItemsGrid(items, properties);
  }

  /** Returns a form for the specified properties, bound to the specified object */
  export function form(source: any, props: Property[], options?: IInputInitOptions): HTMLElement {
    const propInputs = props
      .map((p) => forProperty(p, source, options))
      .filter((input) => input !== null);
    return inputs(propInputs);
  }

  function _create(type: d4.InputType, name: string, options?: IInputInitOptions): InputBase {
    const input = forInputType(type);
    input.caption = name;
    setInputOptions(input, type, options);
    // go through properties and set them
    _options(input.root, options?.elementOptions);
    return input;
  }

  /** Integer input. */
  export function int(name: string, options?: INumberInputInitOptions<number>): InputBase<number | null> {
    return _create(d4.InputType.Int, name, options);
  }

  /** BigInt input. */
  export function bigInt(name: string, options?: IInputInitOptions<BigInt>): InputBase<BigInt | null> {
    return _create(d4.InputType.BigInt, name, options);
  }

  /** Qualified-number input (a value with a `<`, `=`, or `>` qualifier). */
  export function qNum(name: string, options?: IInputInitOptions): InputBase<number | null> {
    return _create(d4.InputType.QNum, name, options);
  }

  /** Numeric input rendered as a slider. */
  export function slider(name: string, options?: INumberInputInitOptions<number>): InputBase<number | null> {
    return _create(d4.InputType.Slider, name, options);
  }

  /** Single-choice input (combo box) over [options.items]. */
  export function choice<T>(name: string, options?: IChoiceInputInitOptions<T>): ChoiceInput<T | null> {
    return _create(d4.InputType.Choice, name, options) as ChoiceInput<T>;
  }

  /** Multi-choice input (check boxes) over [options.items]. */
  export function multiChoice<T>(name: string, options?: IMultiChoiceInputInitOptions<T>): MultiChoiceInput<T> {
    return _create(d4.InputType.MultiChoice, name, options) as MultiChoiceInput<T>;
  }

  /** Single-line text input. */
  export function string(name: string, options?: IStringInputInitOptions<string>): InputBase<string> {
    return _create(d4.InputType.Text, name, options);
  }

  /** Search input (text with a search icon). */
  export function search(name: string, options?: IStringInputInitOptions<string>): InputBase<string> {
    return _create(d4.InputType.Search, name, options);
  }

  /** Floating-point input. */
  export function float(name: string, options?: INumberInputInitOptions<number>): InputBase<number | null> {
    return _create(d4.InputType.Float, name, options);
  }

  /** Date input; the value is a dayjs object. */
  export function date(name: string, options?: IInputInitOptions<dayjs.Dayjs>): DateInput {
    return _create(d4.InputType.Date, name, options);
  }

  /** Key-value map editor. */
  export function map(name: string, options?: IInputInitOptions<Map<string, string>>): InputBase<Map<string, string> | null> {
    return _create(d4.InputType.Map, name, options);
  }

  /** Check box. */
  export function bool(name: string, options?: IInputInitOptions<boolean>): InputBase<boolean> {
    return _create(d4.InputType.Bool, name, options);
  }

  /** On/off switch. */
  export function toggle(name: string, options?: IInputInitOptions<boolean>): InputBase<boolean> {
    return _create(d4.InputType.Switch, name, options);
  }

  /** Picker for one file from the file shares. */
  export function file(name: string, options?: IInputInitOptions<FileInfo>): InputBase<FileInfo | null> {
    return _create(d4.InputType.File, name, options);
  }

  /** Picker for several files from the file shares. */
  export function files(name: string, options?: IFilesInputInitOptions<FileInfo[]>): InputBase<FileInfo[] | null> {
    return _create(d4.InputType.Files, name, options);
  }

  /** Picker for a folder from the file shares. */
  export function folder(name: string, options?: IInputInitOptions<FileInfo>): InputBase<FileInfo | null> {
    return _create(d4.InputType.Folder, name, options);
  }

  /** Input for a list of values, typed as comma-separated text (or one per line in its text-area mode). */
  export function list(name: string, options?: IInputInitOptions<Array<any>>): InputBase<Array<any> | null> {
    return _create(d4.InputType.List, name, options);
  }

  /** Molecule input (opens the sketcher). */
  export function molecule(name: string, options?: IInputInitOptions<string>): InputBase<string> {
    return _create(d4.InputType.Molecule, name, options);
  }

  /** Picker for one column of [options.table]. */
  export function column(name: string, options?: IColumnInputInitOptions<Column>): InputBase<Column | null> {
    return _create(d4.InputType.Column, name, options);
  }

  /** Picker for several columns of [options.table]. */
  export function columns(name: string, options?: IColumnsInputInitOptions<Column[]>): InputBase<Column[]> {
    return _create(d4.InputType.Columns, name, options);
  }

  /** Picker for one of the open tables. */
  export function table(name: string, options?: IChoiceInputInitOptions<DataFrame>): InputBase<DataFrame | null> {
    return _create(d4.InputType.Table, name, options);
  }

  /** Multi-line text input. */
  export function textArea(name: string, options?: ITextAreaInputInitOptions<string>): InputBase<string> {
    return _create(d4.InputType.TextArea, name, options);
  }

  /** Color picker; the value is an HTML color string. */
  export function color(name: string, options?: IColorInputInitOptions<string>): InputBase<string> {
    return _create(d4.InputType.Color, name, options);
  }

  /** Single-choice input rendered as radio buttons. */
  export function radio(name: string, options?: IChoiceInputInitOptions<string>): InputBase<string | null> {
    return _create(d4.InputType.Radio, name, options);
  }

  /** Picker for users. */
  export function user(name: string, options?: TagsInputConfig<User[]>): InputBase<User[] | null> {
    return _create(d4.InputType.User, name, options);
  }


  /** Picker for user groups. */
  export function userGroups(name: string, options?: TagsInputConfig<Group[]>): InputBase<Group[] | null> {
    return _create(d4.InputType.UserGroups, name, options);
  }

  /** Image input; the value is the image URL (or data URL). */
  export function image(name: string, options?: IInputInitOptions<string>): InputBase<string | null> {
    return _create(d4.InputType.Image, name, options);
  }

  /** Markdown editor input; the editor loads lazily. */
  export function markdown(caption?: string, options?: MarkdownConfig): MarkdownInput {
    return MarkdownInput.create(caption, options);
  }

  /** Code editor input. */
  export function code(name: string, options?: CodeConfig): CodeInput {
    return new CodeInput(name, options);
  }

  export function tags<T>(name: string, config?: TagsInputConfig<T>): InputBase<T | null> {
    //put tags into items (for backward compatibility)
    if (config?.tags && !config.items)
        config.items = config.tags as any[];
    return _create(d4.InputType.Tags, name, config);
  }

  /** Renders [markdown] to an element (loads the renderer on first use), with scripts, event handlers, inline styles and non-web URLs removed. */
  export async function markdownPreview(markdown: string): Promise<HTMLDivElement> {
    await Utils.loadJsCss(['/js/common/quill/marked.min.js']);
    const html: string = (window as any).marked.parse(markdown ?? '');
    return div([api.grok_UI_SanitizedHtml(html)], { style: { padding: '12px' } });
  }

}

/** A labeled row that lays [inputs] out horizontally. */
export function inputsRow(name: string, inputs: InputBase[]): HTMLElement {
  let d = div([label(name, 'ui-label ui-input-label')], 'ui-input-root ui-input-row');
  d.appendChild(div(inputs));
  return d;
}

/** Creates a color picker bound to {@link colorDiv}: clicking the element opens the picker,
 * and its background updates live to preview the selected color. */
export function colorPicker(color: number, onChanged: (color: number) => void, colorDiv: HTMLElement, onOk: Callback | null, onCancel: Callback | null = null, useAlphaChannel: boolean = false): HTMLElement {
  return api.grok_ColorPicker(color, onChanged, colorDiv, onOk, onCancel, useAlphaChannel);
}

/** Opens a standalone color picker modal immediately, without a trigger element.
 * Use when there is no persistent UI element to bind to (e.g. editing a canvas-rendered grid cell). */
export function showColorPicker(color: number, onChanged: (color: number) => void, onOk: Callback | null = null, onCancel: Callback | null = null, useAlphaChannel: boolean = false): void {
  api.grok_ColorPicker_Show(color, onChanged, onOk, onCancel, useAlphaChannel);
}

/** Legend editor for categorical color patterns ({category: color}). */
export function patternsInput(colors: { [key: string]: string }): HTMLElement {
  return api.grok_UI_PatternsInput(colors);
}

/** Editor for a linear color scheme (a gradient of ARGB colors). */
export function schemeInput(gradient: number[]): HTMLElement {
  return api.grok_UI_SchemeInput(gradient);
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/ui-events} */
export function onSizeChanged(element: HTMLElement): rxjs.Observable<any> {
  return new rxjs.Observable(function (observer: { next: (arg0: ResizeObserverEntry) => void; }) {
    const resizeObserver = new ResizeObserver(observerEntries => {
      // trigger a new item on the stream when resizes happen
      setTimeout(() => {
        for (const entry of observerEntries) {
          observer.next(entry);
        }
      }, 1);
    });

    // start listening for resize events
    resizeObserver.observe(element);

    // cancel resize observer on cancellation
    return () => resizeObserver.disconnect();
  });

}

/** UI Tools **/
export class tools {
  private static mutationObserver: MutationObserver | null = null;
  private static mutationObserverElements: {
    element: HTMLElement, resolveF: (element: HTMLElement) => void, timestamp: number
  }[] = [];

  /** Finds entities (such as "CHEMBL25") in the specified html element, and converts
   * them to hyperlinks */
  //static void annotateEntities(element: HTMLElement) { }

  static handleResize(element: HTMLElement, onChanged: (width: number, height: number) => void): () => void {
    let sub = onSizeChanged(element).subscribe((_) => {
      onChanged(element.clientWidth, element.clientHeight);
    });
    return () => sub.unsubscribe();
  }

  static setHoverVisibility(host: HTMLElement, items: HTMLElement[]) {
    api.grok_Tools_SetHoverVisibility(host, items);
  }

  static createElementFromHtml(htmlString: string): HTMLDivElement {
    let host = div([]);
    host.innerHTML = htmlString.trim();
    return host;
  }

  static sendKeyboardEvent(el: HTMLElement , keyCode: number) {
    const opts = {
      keyCode: keyCode,
      bubbles: true,
      cancelable: true,
    };

    el.dispatchEvent(new KeyboardEvent('keydown', opts));
    el.dispatchEvent(new KeyboardEvent('keypress', opts));
    el.dispatchEvent(new KeyboardEvent('keyup', opts));
  }

  /** Initialized onClick and sets the tooltip for the element. */
  static bind(e: HTMLElement, onClick: ((event: MouseEvent) => void) | null = null, tooltipMsg: string | null = null): HTMLElement {
    if (onClick)
      e?.addEventListener('click', (e) => onClick(e));
    tooltip.bind(e, tooltipMsg);
    return e;
  }

  static parseHtml(html: string): HTMLElement {
    const parser = new DOMParser();
    const doc = parser.parseFromString(html, 'text/html');
    return doc.body!.firstChild! as HTMLElement;
  }

  static initFormulaAccelerators(textInput: InputBase, table: DataFrame): void {
    api.grok_UI_InitFormulaAccelerators(toDart(textInput), table.dart);
  }

  /** Waits until the specified element is in the DOM. */
  static waitForElementInDom(element: HTMLElement): Promise<HTMLElement> {
    tools.mutationObserver ??= tools.createMutationObserver();
    tools.mutationObserver.observe(document.body, {
      childList: true,
      subtree: true,
    });

    return new Promise(resolve => {
      if (document.contains(element))
        return resolve(element);
      tools.mutationObserverElements.push({element: element, resolveF: resolve, timestamp: Date.now()});
    });
  }

  /** Created outside {@link waitForElementInDom}: a callback created there would share its scope and keep
   * the first element it was given alive for the life of the page. */
  private static createMutationObserver(): MutationObserver {
    return new MutationObserver((_) => {
      const waiting = tools.mutationObserverElements;
      tools.mutationObserverElements = waiting.filter((item) => !document.contains(item.element));
      for (const item of waiting) {
        if (document.contains(item.element))
          item.resolveF(item.element);
      }
    });
  }

  private static formResizeObserver = (typeof ResizeObserver == 'undefined') ? null : new ResizeObserver((records, observer) => {
    for (let r of records) {
      setTimeout(() => {
        let shouldHandle = tools.handleFormResize(r.target as HTMLElement);
        if (!shouldHandle) {
          observer.unobserve(r.target as HTMLElement);
        }
      }, 10);
    }
  });

  private static setLabelsWidth(form: HTMLElement, w: number) {
    for (const label of Array.from(form.querySelectorAll('div.ui-input-root > label.ui-input-label:not(:empty)'))) {
      (label as HTMLElement).style.minWidth = `${w}px`;
      (label as HTMLElement).style.maxWidth = `${w}px`;
      (label as HTMLElement).style.width = 'initial';
    }
  }

  private static formLabelWidths: WeakMap<HTMLElement, number[]> = new WeakMap<HTMLElement, number[]>();
  private static formMinInputWidths: WeakMap<HTMLElement, number> = new WeakMap<HTMLElement, number>();
  private static formLabelMaxWidths: WeakMap<HTMLElement, number> = new WeakMap<HTMLElement, number>();

  private static calcWidths(form: HTMLElement): void {
    this.formMinInputWidths.set(form, 150);
    this.formLabelMaxWidths.set(form, 140);
    let widths = tools.getLabelsWidths(form);
    widths.sort();
    this.formLabelWidths.set(form, widths);
    const inputsMinWidths = tools.getInputsMinWidths(form);

    this.formMinInputWidths.set(form, Math.max(...inputsMinWidths));
    this.formLabelMaxWidths.set(form, Math.max(...this.formLabelWidths.get(form)!));
  }

  private static handleFormResize(form: HTMLElement): boolean {
   let parent: HTMLElement | null = form.parentElement;
    while (parent != null) {
      if (parent.classList.contains('ui-form') && tools.getFormId(parent) != undefined) {
        return false;
      }
      parent = parent.parentElement;
    }
    window.requestAnimationFrame(() => {
      let labelWidth = tools.formLabelMaxWidths.get(form)!;
      if (form.clientWidth - labelWidth < tools.formMinInputWidths.get(form)!) {
        // try to shrink long labels if they are present
        let labelsToShrink = Math.ceil(tools.formLabelWidths.get(form)!.length * 0.2); // find 20% longest labels
        if (labelsToShrink > 0 && labelsToShrink < tools.formLabelWidths.get(form)!.length) {
          let newWidth = Math.max(...tools.formLabelWidths.get(form)!.slice(labelsToShrink))
          if (newWidth < 0.8 * labelWidth) // worths it?
            labelWidth = Math.max(newWidth, form.clientWidth - tools.formMinInputWidths.get(form)!);
        }
      }
      if (form.classList.contains('d4-dialog-contents')) {
        form.classList.remove('ui-form-condensed');
        let dialogFormWidth = tools.formLabelMaxWidths.get(form)! + tools.formMinInputWidths.get(form)! + 40;
        if (form.style.minWidth != `${dialogFormWidth}px`)
          form.style.minWidth = `${dialogFormWidth}px`;
      } else {
        if (form.clientWidth - labelWidth < tools.formMinInputWidths.get(form)!) {
          // switch form to tall view if inputs room is too small
          form.classList.add('ui-form-condensed');
        } else if (form.clientWidth - labelWidth > tools.formMinInputWidths.get(form)! + 10) { // hysteresis
          form.classList.remove('ui-form-condensed');
        }
      }
      tools.setLabelsWidth(form, labelWidth);
    });
    return true;
  }

  private static getFormId(form: HTMLElement) {
    return form.dataset['num'] as string;
  }

  private static formNumber: number = 0;

  static resizeFormLabels(form: HTMLElement): void {
    if (this.getFormId(form) == undefined)
      form.dataset['num'] = `${this.formNumber++}`;

    let formObserver = new MutationObserver((records) => {
      this.calcWidths(form);
      this.setLabelsWidth(form, tools.formLabelMaxWidths.get(form)!);
    });

    formObserver.observe(form, {
      childList: true,
      subtree: true,
    });

    this.calcWidths(form);
    this.setLabelsWidth(form, tools.formMinInputWidths.get(form)!);
    this.handleFormResize(form);
    this.formResizeObserver!.observe(form);
  }

  private static getInputsMinWidths(form: HTMLElement): number[] {
    const widths: number[] = [];
    const elements = $(form).find('div.ui-input-root:not(.ui-input-buttons)');
    elements.each((i) => {
      let element = elements[i] as HTMLElement;
      if ($(element).find('label').length == 0)
        return;
      let width = 100;
      if (element.classList.contains('ui-input-bool'))
        width = 30;
      if (element.classList.contains('ui-input-bool-switch'))
        width = 50;
      if (element.classList.contains('ui-input-table'))
        width = 200;
      if (element.classList.contains('ui-input-float'))
        width = 140;
      if (element.classList.contains('ui-input-int'))
        width = 100;
      if (element.classList.contains('ui-input-date'))
        width = 140;
      if (element.classList.contains('ui-input-text'))
        width = 200;
      if (element.classList.contains('ui-input-choice')) {
        width = 40;
        let options = $(element).find('select option');
        options.each((i) => {
          let calc = this.getLabelWidth(options[i] as HTMLElement);
          if (calc > width)
            width = calc;
        });
        let e = $(element).find('select')[0];
        if (e != undefined) {
          width = Math.min(width + 30, window.innerWidth * 0.8);
          e.style.maxWidth = `${width}px`;
          e.style.width = `${width}px`;
        }
      }
      let optionsWidth = 0;
      let options = $(element).find('.ui-input-options');
      options.each((i) => {
        optionsWidth += this.getOptionsWidth(options[i] as HTMLElement);
        if (element.classList.contains('ui-input-float') ||
          element.classList.contains('ui-input-int') ||
          element.classList.contains('ui-input-text')) {
          (options[i] as HTMLElement).style.marginLeft = `-${optionsWidth}px`;
        }

      });
      if (optionsWidth > 0) {
        let inputs = $(element).find('.ui-input-editor');
        inputs.each((i) => {
          inputs[i]!.style.paddingRight = `${optionsWidth}px`;
        });
      }
      width += optionsWidth;
      // todo: analyze content(?) and metadata
      // todo: analyze more types
      widths.push(width);
    });

    return widths;
  }

  private static getLabelsWidths(tempForm: HTMLElement): number[] {
    const widths: number[] = [];
    const elements = $(tempForm).find('div.ui-input-root:not(.ui-input-buttons) > label.ui-input-label:not(:empty)');

    elements.each((i) => {
      let element = elements[i] as HTMLElement;
      let renderWidth = this.getLabelWidth(element);
      widths.push(renderWidth);
    });
    return widths;
  }

  private static getOptionsWidth(element: HTMLElement) {
    let wrapper = document.createElement('div');
    wrapper.classList.add('ui-input');
    wrapper.classList.add('ui-input-root');
    wrapper.style.visibility = 'hidden';
    wrapper.style.position = 'fixed';
    let value = document.createElement('div');
    wrapper.append(value);
    value.classList.add('ui-input-options');
    value.innerHTML = element.innerHTML;
    document.body.append(wrapper);
    let renderWidth = Math.ceil(wrapper.getBoundingClientRect().width);
    wrapper.remove();
    return renderWidth;
  }

  private static getLabelWidth(element: HTMLElement) {
    let value = document.createElement('span');
    value.style.visibility = 'hidden';
    value.style.position = 'fixed';
    value.style.padding = '0';
    value.style.margin = '0';
    value.textContent = element.textContent;
    document.body.append(value);
    let renderWidth = Math.ceil(value.getBoundingClientRect().width);
    value.remove();
    return renderWidth;
  }

  static scrollIntoViewIfNeeded(e: HTMLElement) {
    // scrollIntoViewIfNeeded is non-standard (missing in Firefox)
    const el = e as HTMLElement & {scrollIntoViewIfNeeded?: (centerIfNeeded?: boolean) => void};
    if (typeof el.scrollIntoViewIfNeeded === 'function')
      el.scrollIntoViewIfNeeded(false);
    else
      e.scrollIntoView({block: 'nearest', inline: 'nearest'});
  }
}

export {Tooltip, tooltip};
export type {ITooltipOptions};

export class ObjectHandlerResolutionArgs {
  semValue: SemanticValue;
  context: object | null;
  handler: ObjectHandler | null;

  get value(): any { return this.semValue.value; }

  constructor(semValue: SemanticValue, context: object | null) {
    this.semValue = semValue;
    this.context = context;
    this.handler = null;
  }
}

let _objectHandlerSubject = new rxjs.Subject<ObjectHandlerResolutionArgs>();

/**
 * Override the corresponding methods, and {@link register} an instance to
 * let Datagrok know how to handle objects of the specified type.
 *
 * {@link isApplicable} is used to associate an object with the handler.
 * When handling an object x, the platform uses the first registered handler that
 * claims that it is applicable to that object.
 *
 * TODO: search, destructuring to properties
 *
 * Example: {@link https://public.datagrok.ai/js/samples/ui/handlers/handlers} */
export class ObjectHandler<T = any> {
  dart: any;
  /** Type of the object that this meta handles. */
  get type(): string {
    throw 'Not defined.';
  }

  /** URL of help page for the object that this meta handles. */
  get helpUrl(): string | null {
    return null;
  }

  get name(): string { return `${this.type} handler`; }

  toString(): string { return this.name; }

  /** Will be used by search providers to get suggestions (like chembl which has regexp matcher)
   * For something like CHEMBL object handler, it should return:
   * regexpMarkup: 'CHEMBL[0-9]+', example: 'CHEMBL1234', nonVariablePart: 'CHEMBL'
   *
  */
  get regexpExample(): {regexpMarkup: string, example: string, nonVariablePart: string} | null {
    return null;
  }

  async getById(id: string): Promise<T | null> {
    return null;
  }

  async refresh(x: T): Promise<T> {
    return x;
  }
  /**
   * Override this method to check whether this meta class should handle the specified object.
   * @param x - specified object. */
  isApplicable(x: any): boolean {
    throw 'Not defined.';
  }

  /** String representation of the [item]: the value of a semantic value or a grid cell, item.toString() otherwise.
   * @param x - item */
  getCaption(x: T): string {
    return x instanceof SemanticValue ? `${x.value}` : x instanceof GridCell ? `${x.cell?.value ?? ''}` : `${x}`;
  }


  getCanvasRenderer(): CanvasRenderer | null {
    return null;
  }


  getGridCellRenderer(): GridCellRenderer | null {
    return null;
  }

  /** Renders icon for the item. */
  renderIcon(x: T, context: any = null): HTMLElement {
    return divText(this.getCaption(x));
  }

  /** Renders markup for the item. [context] says what the item is being rendered FOR,
   * so one handler can serve several surfaces. The platform's many-to-many chips pass
   * `{relation, table, input: 'tags'}` — the relation's name, the OWNER's
   * `'<schema>.<table>'`, and the widget kind. A chip's `DG.DomainRow` is a
   * `{id, displayName}` stub with no column values, so read its name through
   * `getCaption(x)` / `x.displayName` — `x.values[nameColumn]` is undefined there. */
  renderMarkup(x: T, context: any = null): HTMLElement {
    return divText(this.getCaption(x));
  }

  /** Renders tooltip for the item. */
  renderTooltip(x: T, context: any = null): HTMLElement {
    return divText(this.getCaption(x));
  }

  /** Renders card div for the item. */
  renderCard(x: T, context: any = null): HTMLElement {
    return divText(this.getCaption(x));
  }

  /** Renders the item as a list item — used when displaying objects in lists
   * (such as wide html grids, or popups in type-ahead boxes).
   * By default, renders the item's name. */
  renderListItem(x: T, context: any = null): HTMLDivElement {
    return divText(this.getCaption(x));
  }

  /** Renders an input for the item (e.g. to be used in forms);
   * null when the handler does not define one. */
  renderInput(x: T, context: any = null): InputBase | null {
    return null;
  }

  /** Renders properties list for the item. */
  renderProperties(x: T, context: any = null): HTMLElement {
    return divText(this.getCaption(x));
  }

  /** Renders preview list for the item. */
  async renderPreview(x: T, params?: any, path?: string): Promise<View> {
    if (!this.dart)
      return View.create();
    return toJs(await api.grok_Meta_RenderPreview(this.dart, x, params, path));
  }

  /** Renders view for the item. */
  renderView(x: T, context: any = null): HTMLElement {
    return this.renderProperties(x);
  }

  /** Customizes a {@link Grid} presenting a collection of this handler's objects
   * IN PLACE: column order/visibility, captions, cell renderers, interactivity.
   * `options.items` is the DataFrame backing the grid when the caller wants the
   * handler to tag or (re)bind it; when omitted, operate on `grid.dataFrame`.
   *
   * Contract: derive presentation from column tags/semTypes only — the frame may
   * be a pure data frame (e.g. a `queryDf` result) with NO hidden `~item` object
   * column; never assume one. Interactivity that needs the object goes through
   * the semType renderer/context machinery.
   *
   * Dispatch: OVERRIDING this member takes FULL responsibility for grid decoration
   * of the built-in views (e.g. the Domain View grid). Any handler that does not
   * override it — including one written against this version of the API — falls
   * through to the platform meta for {@link type}, from EITHER side: the Dart
   * dispatch skips the sentinel-marked base (see below), and the base itself
   * delegates, so `ObjectHandler.forEntity(x).renderGrid(grid)` decorates exactly
   * like the platform. To opt out of decoration entirely, override it with an
   * empty body. */
  renderGrid(grid: Grid, options?: {items?: DataFrame}): void {
    let type: string;
    try {
      type = this.type;         // abstract on the base, and JS getters may throw
    } catch (_) {
      return;
    }
    const dart: EntityMetaDartProxy | null = toJs(api.grok_Meta_DartForType(type));
    if (dart != null)
      dart.renderGrid(grid, options);
  }

  /** Converts object to its markup description */
  toMarkup(T: any): string | null {
    return null;
  }

  /** Extract object from parsed markup description */
  fromMarkup(matches: string[]): any {
    return null;
  }

  /** Creates a regexp for detecting markup descriptions of an object */
  get markupRegexp(): string | null {
    return null;
  }

  /** Whether rendering the markup ({@link markupRegexp}) may run code. Such markup shows as text where markup is
   * sanitized (text from data or from other users); return false when {@link renderMarkup} only displays the matches.
   * Example: {@link https://public.datagrok.ai/js/samples/ui/handlers/markup-handlers} */
  get markupRunsCode(): boolean {
    return true;
  }

  /** Gets called once upon the registration of meta export class. */
  init(): void { }

  /** Registers entity handler. */
  static register(meta: ObjectHandler): void {
    api.grok_Meta_Register(meta);
    let cellRenderer = meta.getGridCellRenderer();
    if (cellRenderer != null)
      GridCellRenderer.register(cellRenderer);
    if (meta.markupRegexp != null)
      api.grok_MarkupHandler_Register(`${meta.markupRegexp}`, `JS object ${meta.type}`, (matches: string[]) => {
        return meta.renderMarkup(meta.fromMarkup(matches));
      }, meta.markupRunsCode);
  }

  /** All registered handlers */
  static list(): ObjectHandler[] {
    return toJs(api.grok_Meta_List());
  }

  static onResolve(observer: rxjs.PartialObserver<ObjectHandlerResolutionArgs>): rxjs.Subscription {
    return _objectHandlerSubject.subscribe(observer);
  }

  static forEntity(object: any, context: any | null = null): ObjectHandler | null {
    let semValue = object instanceof SemanticValue ? object : SemanticValue.fromValueType(object, null);

    let args = new ObjectHandlerResolutionArgs(semValue, context);
    _objectHandlerSubject.next(args);
    if (args.handler !== null)
      return args.handler;

    return toJs(api.grok_Meta_ForEntity(toDart(object)));
  }

  /** Runs what a double-click on `x` does in the platform (Browse, cards, lists): opens a project, a table,
   * a script and so on; nothing when the platform has no default action for it. */
  static runDefaultAction(x: any): void {
    api.grok_Meta_RunDefaultAction(toDart(x));
  }

  static forSemType(semType: string): Promise<ObjectHandler[]> {
    return new Promise((resolve, reject) => api.grok_Meta_ForSemType(semType, (t: any) => resolve(toJs(t)), (e: any) => reject(e)));
  }

  /**
   * Registers a function that takes applicable objects as the only argument.
   * It will be suggested to run in the context menu for that object, and
   * also in the "Actions" pane on the context panel.
   *
   * Example: {@link https://public.datagrok.ai/js/samples/ui/docking/docking}
   *
   * @param name - function name
   * @param run - a function that takes exactly one parameter */
  registerParamFunc(name: string, run: (param: any) => any): void {
    new Functions().registerParamFunc(name, this.type, run, (x) => this.isApplicable(x));
  }
}

// Sentinel for the Dart dispatch guard: prototype-chain lookups find the base
// member on EVERY class-based handler, so it is marked as the platform default
// and treated as absent — only a real override takes over grid decoration.
// Keeping it marked also avoids a round trip: the Dart side already knows which
// meta the base would delegate to.
(ObjectHandler.prototype.renderGrid as any).isPlatformDefault = true;

export class EntityMetaDartProxy extends ObjectHandler {

  constructor(d: any) {
    super();
    this.dart = d;
  }

  get type(): string { return api.grok_Meta_Get_Type(this.dart); }
  isApplicable(x: any): boolean { return api.grok_Meta_IsApplicable(this.dart, toDart(x)); }
  getCaption(x: any): string { return api.grok_Meta_Get_Name(this.dart, toDart(x)); }
  /** Loads the object by id through the Dart meta (null when it does not exist
   * or the meta cannot address it). */
  async getById(id: string): Promise<any> { return await api.grok_Meta_GetById(this.dart, id); }

  renderIcon(x: any, context: any = null): HTMLDivElement { return api.grok_Meta_RenderIcon(this.dart, toDart(x)); }
  renderMarkup(x: any, context: any = null): HTMLDivElement { return api.grok_Meta_RenderMarkup(this.dart, toDart(x), toDart(context)); }
  renderTooltip(x: any, context: any = null): HTMLDivElement { return api.grok_Meta_RenderTooltip(this.dart, toDart(x), toDart(context)); }
  renderCard(x: any, context: any = null): HTMLDivElement { return api.grok_Meta_RenderCard(this.dart, toDart(x), toDart(context)); }
  renderListItem(x: any, context: any = null): HTMLDivElement { return api.grok_Meta_RenderListItem(this.dart, toDart(x), toDart(context)); }
  renderInput(x: any, context: any = null): InputBase | null { return toJs(api.grok_Meta_RenderInput(this.dart, toDart(x))); }
  renderProperties(x: any, context: any = null): HTMLDivElement { return api.grok_Meta_RenderProperties(this.dart, toDart(x)); }
  renderView(x: any, context: any = null): HTMLDivElement { return api.grok_Meta_RenderView(this.dart, toDart(x)); }
  renderGrid(grid: Grid, options?: {items?: DataFrame}): void {
    api.grok_Meta_RenderGrid(this.dart, grid.dart, options?.items ? toDart(options.items) : null);
  }
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/containers/box}
 */
export function box(item: Widget | InputBase | HTMLElement | null = null, options: string | ElementOptions | null = null): HTMLDivElement {
  if (item instanceof Widget) {
    item = item.root;
  }
  if (item instanceof InputBase)
    item = item.root;
  if (item != null && $(item).hasClass('ui-box')) {
    return item as HTMLDivElement;
  }
  let c = document.createElement('div');
  _options(c, options);
  $(c).append(item).addClass('ui-box');
  return c;
}

/** A {@link box} that does not grow with its flex container. */
export function boxFixed(item: Widget | InputBase | HTMLElement | null, options: ElementOptions | null = null): HTMLDivElement {
  let c = box(item, options);
  $(c).addClass('ui-box-fixed');
  return c;
}

/** Positions child elements vertically and allows you to resize them.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/containers/splitters}
*/
export function splitV(items: (HTMLElement | Widget | InputBase)[], options: ElementOptions | null = null, resize: boolean | null = false): HTMLDivElement {
  let b = box(null, options);
  if (resize && items.length > 1){
    const boxes = items.map((item) => box(item));
    boxes.forEach((v, i) => {
      let divider = box();
      divider.className='ui-split-v-divider';
      $(b).addClass('ui-split-v').append(v)
      if (i != boxes.length - 1) {
        $(b).append(divider)
        spliterResize(divider, boxes[i], boxes[i + 1])
      }
    });

    tools.waitForElementInDom(b).then((x)=>{
      const rootHeight = x.getBoundingClientRect().height;
      const childs = Array.from(b.children as HTMLCollectionOf<HTMLElement>);
      let defaultHeigh = 0;
      let noHeightCount = 0;

      childs.forEach((element) => {
        if (!element.classList.contains('ui-split-v-divider')) {
          if (element.style.height != '') {
            defaultHeigh += Number(element.style.height.replace(/px$/, ''));
          }
          else
            noHeightCount++;
        }
        else
          element.style.height = '4px';
      });

      childs.forEach((element) => {
        if (!element.classList.contains('ui-split-v-divider')) {
          if (element.style.height == '') {
            let height = (rootHeight-defaultHeigh-($(b).find('.ui-split-v-divider').length*4))/noHeightCount;
            element.style.height = String(height)+'px';
          }
        }
      })
    });

    tools.handleResize(b, (w,h)=>{
      const rootHeight = b.getBoundingClientRect().height;
      if (rootHeight === 0) // hidden or detached: the panes measure 0 and would lose their sizes
        return;
      for (let i = 0; i < b.children.length; i++){
        if (!$(b.childNodes[i]).hasClass('ui-split-v-divider')){
          let height = (h-rootHeight)/b.children.length+$(b.childNodes[i]).height();
          $(b.childNodes[i]).css('height', String(height)+'px');
          //$(b.childNodes[i]).attr('style', `height:${(h-rootHeight)/b.children.length+$(b.childNodes[i]).height()}px;`);
        } else {
          $(b.childNodes[i]).css('height', 4);
        }
      }
    });
  }
  else {
    $(b).addClass('ui-split-v').append(items.map(item => box(item)))
  }
  return b;
}

/** Positions child elements horizontally and allows you to resize them.
 * Example: {@link https://public.datagrok.ai/js/samples/ui/containers/splitters}
*/
export function splitH(items: (HTMLElement | Widget | InputBase)[], options: ElementOptions | null = null, resize: boolean | null = false): HTMLDivElement {
  let b = box(null, options);

  if (resize && items.length > 1) {
    const boxes = items.map((item) => box(item));
    boxes.forEach((v, i) => {
      let divider = box();
      divider.className='ui-split-h-divider';
      $(b).addClass('ui-split-h').append(v)
      if (i != boxes.length - 1) {
        $(b).append(divider)
        spliterResize(divider, boxes[i], boxes[i + 1], true);
      }
    });
    const ratios: number[] = items.map((_) => 1);

    tools.waitForElementInDom(b).then((x)=>{
      const rootWidth = x.getBoundingClientRect().width;
      const childs = Array.from(b.children as HTMLCollectionOf<HTMLElement>);
      let defaultWidth = 0;
      let noWidthCount = 0;

      childs.forEach((element) => {
        if (!element.classList.contains('ui-split-h-divider')) {
          if (element.style.width != '') {
            defaultWidth += Number(element.style.width.replace(/px$/, ''));
          } else {
            noWidthCount++;
          }
        } else {
          element.style.width = '4px';
        }
      });
      let firstWidth: number | null = null;
      let counter = 0;
      childs.forEach((element) => {
        if (!element.classList.contains('ui-split-h-divider')) {
          if (element.style.width == '') {
            let width = (rootWidth-defaultWidth-($(b).find('.ui-split-h-divider').length * 4))/noWidthCount;
            element.style.width = String(width)+'px';
          }
          const w = Number(element.style.width.replace(/px$/, ''));
          firstWidth ??= w + 1; // to avoid where 1st element is excecively resized
          if (firstWidth) // 0 also not allowed
            ratios[counter] = w / firstWidth;
          element.style.flexGrow = `${ratios[counter]}`;
          counter++;
        }
      });
    });

    tools.handleResize(b, (w,h)=>{
      const rootWidth = b.getBoundingClientRect().width;
      if (!document.contains(b))
        return;
      for (let i = 0; i < b.children.length; i++){
        if (!$(b.childNodes[i]).hasClass('ui-split-h-divider')){
          const width = (w-rootWidth)/b.children.length+$(b.childNodes[i]).width();
          $(b.childNodes[i]).css('width', String(width)+'px');
        } else {
          $(b.childNodes[i]).css('width', 4);
        }
      }
    });

  } else {
    $(b).addClass('ui-split-h').append(items.map(item => box(item)))
  }
  return b;
}

function spliterResize(divider: HTMLElement, previousSibling: HTMLElement, nextSibling: HTMLElement, horizontal: boolean = false) {
let md: any;
divider.onmousedown = onMouseDown;

if (horizontal) {
  divider.style.cssText = `
  background-image: url("data:image/svg+xml;utf8,<svg xmlns='http://www.w3.org/2000/svg' width='30' height='20'><path d='M 8 3 h 10 M 8 6 h 10 M 8 9 h 10' fill='none' stroke='%239497A0' stroke-width='1.25'/></svg>");
  max-width: 4px;
  width: 4px;
  min-width: 4px;
  cursor: col-resize;`
}
else {
  divider.style.cssText = `
  background-image: url("data:image/svg+xml;utf8,<svg xmlns='http://www.w3.org/2000/svg' width='30' height='20'><path d='M 2 5 v 10 M 5 5 v 10 M 8 5 v 10' fill='none' stroke='%239497A0' stroke-width='1.25'/></svg>");
  max-height: 4px;
  height: 4px;
  min-height: 4px;
  cursor: row-resize;`
}

divider.style.backgroundRepeat = 'no-repeat';
divider.style.backgroundPosition = 'center';
divider.style.backgroundColor = 'var(--grey-1)';

function onMouseDown(e: any) {
  md = {
      e,
      offsetLeft: divider.offsetLeft,
      offsetTop: divider.offsetTop,
      topHeight: previousSibling.offsetHeight,
      bottomHeight: nextSibling.offsetHeight,
      leftWidth: previousSibling.offsetWidth,
      rightWidth: nextSibling.offsetWidth
  };

  divider.style.backgroundColor = 'var(--grey-2)';
  document.onmousemove = onMouseMove;
  document.onmouseup = () => {
  divider.style.backgroundColor = 'var(--grey-1)';
  document.onmousemove = document.onmouseup = null;
  }
}

function onMouseMove(e: any) {
  const delta = {x: e.clientX - md.e.clientX, y: e.clientY - md.e.clientY};
  if (horizontal) {
      delta.x = Math.min(Math.max(delta.x, - md.leftWidth), md.rightWidth);
      //$(previousSibling).css('width', md.leftWidth + delta.x);
      //$(nextSibling).css('width', md.rightWidth - delta.x);
      let newPrevWidth = md.leftWidth + delta.x;
      let newNextWidth = md.rightWidth - delta.x;
      previousSibling.style.width = String(newPrevWidth)+'px';
      nextSibling.style.width = String(newNextWidth)+'px';

      // handle flex-grow values
      const sumFlexGrow = Number(previousSibling.style.flexGrow ?? '0.99') + Number(nextSibling.style.flexGrow ?? '1');
      const totalWidth = newPrevWidth + newNextWidth;
      previousSibling.style.flexGrow = String((newPrevWidth / totalWidth) * sumFlexGrow);
      nextSibling.style.flexGrow = String((newNextWidth / totalWidth) * sumFlexGrow);

      //previousSibling.setAttribute('style',`width: ${(md.leftWidth + delta.x)}px;`);
      //nextSibling.setAttribute('style',`width:${(md.rightWidth - delta.x)}px;`);
  } else {
      delta.x = Math.min(Math.max(delta.y, - md.topHeight), md.bottomHeight);
      //$(previousSibling).css('height', md.topHeight + delta.y);
      //$(nextSibling).css('height', md.bottomHeight - delta.y);
      let newPrevHeight = md.topHeight + delta.y;
      let newNextHeight = md.bottomHeight - delta.y;
      previousSibling.style.height = String(newPrevHeight)+'px';
      nextSibling.style.height = String(newNextHeight)+'px';
      //previousSibling.setAttribute('style',`height: ${(md.topHeight + delta.y)}px;`);
      //nextSibling.setAttribute('style',`height: ${(md.bottomHeight - delta.y)}px;`);
  }
}
}


/** Typically, this is a host for the icons. */
export function ribbonPanel(items: HTMLElement[] | IRoot[]): HTMLDivElement {
  const root = document.createElement('div');
  $(root).addClass('d4-ribbon');
  if (items != null) {
    $(root).append(items.map(item => {
      let itemElement = item instanceof Element ? item : item.root;
      let itemBox = document.createElement('div');
      $(itemBox).addClass('d4-ribbon-item');
      $(itemBox).append(itemElement);
      return render(itemBox)
    }));
  }
  const wrapSpacer = document.createElement('div');
  $(wrapSpacer).addClass('d4-ribbon-wrap-spacer');
  $(root).prepend(wrapSpacer);
  return root;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/containers/blocks}
 */
export function block(items: HTMLElement[], options: string | ElementOptions | null = null): HTMLDivElement {
  let c = div(items, options);
  $(c).addClass('ui-block');
  return c;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/containers/blocks}
 */
export function block75(items: HTMLElement[], options: ElementOptions | null = null): HTMLDivElement {
  let c = block(items, options);
  $(c).addClass('ui-block-75');
  return c;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/containers/blocks}
 */
export function block25(items: HTMLElement[], options: ElementOptions | null = null): HTMLDivElement {
  let c = block(items, options);
  $(c).addClass('ui-block-25');
  return c;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/containers/blocks}
 */
export function block50(items: HTMLElement[], options: ElementOptions | null = null): HTMLDivElement {
  let c = block(items, options);
  $(c).addClass('ui-block-50');
  return c;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/typography}
 */
export function p(text: string, options: any = null): HTMLParagraphElement {
  let c = document.createElement('p');
  c.textContent = text;
  $(c).addClass('ui-p');
  _options(c, options);
  return c;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/containers/panels}
 */
export function panel(items: HTMLElement[] = [], options?: string | ElementOptions): HTMLDivElement {
  let e = div(items, options);
  $(e).addClass('ui-panel');
  return e;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/typography}
 */
export function label(text: string | null, options: {} | null = null): HTMLLabelElement {
  let c = document.createElement('label');
  c.textContent = text ?? '';
  $(c).addClass('ui-label');
  _options(c, options);
  return c;
}

/** A link-styled label that runs [onClick]. */
export function actionLink(text: string, onClick?: (event: MouseEvent) => void, tooltipMessage?: string): HTMLLabelElement {
  let c = document.createElement('label');
  c.textContent = text;
  $(c).addClass('d4-link-action');
  if (onClick)
    c.addEventListener('click', (e: MouseEvent) => onClick(e));
  if (tooltipMessage)
    tooltip.bind(c, tooltipMessage);
  return c;
}

export namespace panels {
  /** The context panel (accordion of info panes) for [x]. */
  export function infoPanel(x: any): Accordion { return api.grok_InfoPanels_GetAccordion(toDart(x)); }
}


export namespace forms {

  /** A form with the default layout; same as {@link form}. */
  export function normal(children: InputBase[], options: {} | null = null){
    return form(children, options, true);
  }

  /** A form with labels above inputs; same as {@link narrowForm}. */
  export function condensed(children: InputBase[], options: {} | null = null){
    return narrowForm(children, options);
  }

  /** A form with two columns; same as {@link wideForm}. */
  export function wide(children: InputBase[], options: {} | null = null){
    return wideForm(children, options);
  }

  /** Appends a row of buttons to [form]. */
  export function addButtons(form: HTMLElement, children: HTMLButtonElement[] = []) {
    if (!Array.isArray(children))
      children = [children];

    if (children == null)
      return;

    let style = $(form).find('div.ui-input-root').first().attr('style');
    let root = document.createElement('div');
    let editor = document.createElement('div');
    $(editor).addClass('ui-input-editor').css('flex-wrap', 'wrap').css('padding', '0');
    $(root).addClass('ui-input-root ui-input-buttons').attr('style', style != null ? style : '');

    if ($(form).find('.ui-input-buttons').length != 0) {
        $(form).find('.ui-input-buttons > div.ui-input-editor').prepend(children.map(x => render(x)));
    } else {
      $(editor).append(children.map(x => render(x)));
      root.append(editor);
      form.append(root);
    }
  }

  /** Appends a titled group of inputs to [form]. */
  export function addGroup(form: HTMLElement, title: string, children: InputBase[] = []) {
    if (!Array.isArray(children))
      children = [children];

    if (children == null)
      return;

    form.append(h2(title), ...children.map(input => input.root))

    tools.resizeFormLabels(form);
  }
}

/** Creates a form: a vertical list of labeled inputs with auto-sized labels. `options.layout` picks the
 * variant: `'narrow'` puts labels above the inputs, `'wide'` lays the inputs out in two columns.
 * `autosize` is accepted for compatibility and ignored. */
export function form(inputs: InputBase[], options: (ElementOptions & {layout?: 'auto' | 'narrow' | 'wide'}) | null = null, autosize: boolean = true): HTMLElement {
  const form = InputForm.forInputs(inputs);
  const d = form.root;
  _options(d, options);
  $(d).addClass('ui-form');
  if (options?.layout === 'narrow')
    $(d).addClass('ui-form-condensed');
  else if (options?.layout === 'wide')
    $(d).addClass('ui-form-wide');
  return d;
}

/** Same as {@link form} with `layout: 'narrow'`: labels above the inputs. */
export function narrowForm(children: InputBase[] = [], options: ElementOptions | null = null): HTMLElement {
  let d = form(children, options, false);
  $(d).addClass('ui-form-condensed');
  return d;
}

/** Same as {@link form} with `layout: 'wide'`: inputs in two columns. */
export function wideForm(children: InputBase[] = [], options: ElementOptions | null = null): HTMLElement {
  let d = form(children, options, false);
  $(d).addClass('ui-form-wide');
  return d;
}

/** A form row holding [children] buttons, aligned with the input column. */
export function buttonsInput(children: HTMLButtonElement[] = []): HTMLDivElement {
  if (!Array.isArray(children))
    children = [children];

  let d = document.createElement('div');
  let l = document.createElement('label');
  let e = document.createElement('div');
  $(e).addClass('ui-input-editor');
  if (children != null)
    $(e).append(children.map(x => render(x)));
  l.textContent = ' ';
  $(l).addClass('ui-label ui-input-label');
  $(d).addClass('ui-input-root ui-input-buttons').append(l).append(e);
  return d;
}

/** The context actions (menu commands) applicable to [x], rendered as a list. */
export function contextActions(x: any): HTMLElement {
  return api.grok_UI_Context_Actions(x);
}

/** A "favorite" star toggle for the entity with the given [id]. */
export function star(id: string): HTMLElement {
  return api.grok_UI_Star(id);
}

function _icon(type: string, handler: (event: MouseEvent) => void, tooltipMsg: string | null = null): HTMLElement {
  let e = $(`<i class="grok-icon grok-font-icon-${type}"></i>`)[0] as HTMLElement;
  e?.addEventListener('click', (e) => handler(e));
  if (tooltipMsg !== null)
    e.setAttribute('aria-label', tooltipMsg);
  tooltip.bind(e, tooltipMsg);
  return e;
}

function _iconFA(type: string, handler: ((event: MouseEvent) => void) | null, tooltipMsg: string | null = null): HTMLElement {
  let e = $(`<i class="grok-icon fal fa-${type}"></i>`)[0] as HTMLElement;
  if (handler != null)
    e?.addEventListener('click', (e) => handler(e));
  if (tooltipMsg !== null)
    e.setAttribute('aria-label', tooltipMsg);
  tooltip.bind(e, tooltipMsg);
  return e;
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/breadcrumbs}
 */
export function breadcrumbs(path: string[]): Breadcrumbs {
  return new Breadcrumbs(path);
}

/**
 * Creates a dropdown component. The most common use case is a menu dropdown.
 *
 * @example Menu dropdown (recommended):
 * ui.dropDown('Actions', {
 *   'Add': () => grok.shell.info('add'),
 *   'Edit': () => grok.shell.info('edit'),
 *   'More': {
 *     'Option 1': () => {},
 *     'Option 2': () => {},
 *   }
 * });
 *
 * @example List dropdown:
 * ui.dropDown('Items', ['Item 1', 'Item 2', 'Item 3'], {
 *   onItemClick: (item) => grok.shell.info(item)
 * });
 *
 * @example Custom content dropdown:
 * ui.dropDown('Custom', () => ui.div('Any content here'));
 *
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/drop-down}
 */
export function dropDown(label: string | Element, items: DropDownMenuItems, options?: DropDownOptions): DropDown;
export function dropDown(label: string | Element, builder: DropDownMenuBuilder, options?: DropDownOptions): DropDown;
export function dropDown(label: string | Element, items: string[], listOptions?: DropDownListOptions, options?: DropDownOptions): DropDown;
export function dropDown(label: string | Element, createElement: () => HTMLElement, options?: DropDownOptions): DropDown;
export function dropDown(
  label: string | Element,
  content: DropDownMenuItems | DropDownMenuBuilder | string[] | (() => HTMLElement),
  optionsOrListOptions?: DropDownOptions | DropDownListOptions,
  options?: DropDownOptions
): DropDown {
  if (Array.isArray(content))
    return DropDown.list(label, content, optionsOrListOptions as DropDownListOptions, options);

  // Function with 1 parameter (menu) -> menu builder, function with 0 parameters -> custom content
  if (typeof content === 'function')
    return content.length === 1 ? DropDown.menu(label, content as DropDownMenuBuilder, optionsOrListOptions as DropDownOptions) :
      DropDown.custom(label, content as () => HTMLElement, optionsOrListOptions as DropDownOptions);

  return DropDown.menu(label, content, optionsOrListOptions as DropDownOptions);
}

// export function makeInputTypeAhead(input: HTMLInputElement, config: TypeAheadConfig): void {
//   const typeAheadConfig: typeaheadConfig<Dictionary> = Object.assign(
//       {input: <HTMLInputElement> input}, config);
//
//   typeahead(typeAheadConfig);
// }

/** A text input with type-ahead suggestions; see {@link TypeAheadConfig}. */
export function typeAhead(name: string, config: TypeAheadConfig): TypeAhead {
  return new TypeAhead(name, config);
}

export let icons = {
  close: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _icon('close', handler, tooltipMsg),
  help: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _icon('help', handler, tooltipMsg),
  settings: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _icon('settings', handler, tooltipMsg),
  edit: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _iconFA('pen', handler, tooltipMsg),
  save: (handler: ((event: MouseEvent) => void) | null, tooltipMsg: string | null = null) => _iconFA('save', handler, tooltipMsg),
  copy: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _iconFA('copy', handler, tooltipMsg),
  add: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _iconFA('plus', handler, tooltipMsg),
  remove: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _iconFA('minus', handler, tooltipMsg),
  delete: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _iconFA('trash-alt', handler, tooltipMsg),
  undo: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _iconFA('undo', handler, tooltipMsg),
  sync: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _iconFA('sync', handler, tooltipMsg),
  info: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _iconFA('info-circle', handler, tooltipMsg),
  search: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _iconFA('search', handler, tooltipMsg),
  filter: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _iconFA('filter', handler, tooltipMsg),
  play: (handler: (event: MouseEvent) => void, tooltipMsg: string | null = null) => _iconFA('play', handler, tooltipMsg),
  spinner: (handler: ((event: MouseEvent) => void) | null = null, tooltipMsg: string | null = null) =>
    tools.bind(tools.parseHtml('<i class="fa fa-spinner fa-pulse fa-3x fa-fw"></i>'), handler, tooltipMsg),
  loader: (handler: ((event: MouseEvent) => void) | null = null, tooltipMsg: string | null = null) =>
    tools.bind(tools.parseHtml('<div class="grok-loader"><div></div><div></div><div></div><div></div></div>'), handler, tooltipMsg),
}

/** Shows or hides all [elements]. */
export function setDisplayAll(elements: HTMLElement[], show: boolean): void {
  elements.forEach((e) => setDisplay(e, show));
}

/** Shows or hides [element] by toggling its `display` style. */
export function setDisplay(element: HTMLElement, show: boolean) {
  if (show)
    element.style.removeProperty('display');
  else
    element.style.display = 'none';
  return element;
}

/** Disables or enables [element] (adds `d4-disabled`); an optional tooltip explains why it is disabled. */
export function setDisabled(element: HTMLElement, disabled:boolean, tooltip?: string | null | (() => string | HTMLElement | null)): void {
  if (!disabled) {
    element.classList.remove('d4-disabled');
    element.classList.contains('ui-input-root') ? element.classList.remove('ui-input-disabled') : null
  }
  else {
    element.classList.add('d4-disabled');
    element.classList.contains('ui-input-root') ? element.classList.add('ui-input-disabled') : null
  }

  if (tooltip == null)
    return;

  api.grok_Tooltip_SetOn(element, tooltip, null);

  const overlay = document.createElement('span');
  overlay.style.position = 'fixed';

  if ($(document.body).has('.d4-tooltip-overlays').length != 0)
    $('.d4-tooltip-overlays').append(overlay)
  else
    document.body.append(div([overlay],'d4-tooltip-overlays'));

  let interval = setInterval(()=> {
    let target = element.getBoundingClientRect();

    overlay.style.left = String(target.left)+'px';
    overlay.style.top = String(target.top)+'px';
    overlay.style.width = String(target.width)+'px';
    overlay.style.height = String(target.height)+'px';

    if ($('body').has(element).length == 0 || !element.classList.contains('d4-disabled')) {
      overlay.remove();
      clearInterval(interval);
    }
  }, 100);

  overlay.addEventListener('mousemove', (e: MouseEvent)=> {
    const content = typeof tooltip === 'function' ? tooltip() : tooltip;
    if (content != null)
      api.grok_Tooltip_Show(content, e.clientX+10, e.clientY+10);
  });

  overlay.addEventListener('mouseleave', (e: MouseEvent) => {
    setTimeout(() => {
      api.grok_Tooltip_Hide();
    }, 200)
  });
}

/**
 * Example: {@link https://public.datagrok.ai/js/samples/ui/components/file-browser}
 */
export function fileBrowser(params: {path?: string, dataSourceFilter?: fileShares[]} = {}): Widget {
  return FilesWidget.create(params);
}

export namespace time {
  /** Renders [time] as a relative span ("3 hours ago") that updates itself. */
  export function timeSpan(time: dayjs.Dayjs): HTMLSpanElement {
    return api.grok_UI_Time(toDart(time));
  }

  /** Renders [time] as a short timestamp. */
  export function shortTimestamp(time: dayjs.Dayjs): HTMLElement {
    return api.grok_UI_ShortTimestamp(toDart(time));
  }
}

export namespace tools {
  /** Adds a click [handler] to [e] and returns [e]. */
  export function click<T extends HTMLElement>(e: T, handler: () => void): T {
    e.addEventListener('click', handler);
    return e;
  }
}

export namespace cards {

  /** Two columns, with picture on the left and details on the right.
   * Example: {@link https://public.datagrok.ai/js/samples/ui/components/summary-card}
  */
  export function summary(picture: HTMLElement, details: any[]): HTMLElement {
    return divH([
      $(picture).addClass('ui-card-picture').get()[0],
      div(details.map((d) => render(d)), 'ui-card-details')
    ], 'ui-card')
  }
}

export namespace labels {

  /** Minor details to show using the smaller font */
  export function details(s: string): HTMLDivElement {
    return divText(s, 'ui-label-details');
  }
}

/** Visual hints attached to an element. They can be used to introduce a new app to users. */
export namespace hints {

  export enum POSITION {
    TOP = 'top',
    BOTTOM = 'bottom',
    LEFT = 'left',
    RIGHT = 'right',
  }

  /** Adds a popup window with the specified [content] next to an [element].
   * Set [position] to control where the popup will appear. The default position is [POSITION.RIGHT]. */
  export function addHint(el: HTMLElement, content: HTMLElement, position: `${POSITION}` = POSITION.RIGHT) {
    const root = document.createElement('div');
    root.className = 'ui-hint-popup';

    const closeBtn = iconFA('times', () => root.remove(), 'Close');
    closeBtn.style.cssText = `
      position: absolute;
      right: 10px;
      top: 10px;
      color: var(--grey-4);
    `;

    const node = el.getBoundingClientRect();

    root.append(closeBtn);
    root.append(content);
    $('body').append(root);

    if (position == POSITION.RIGHT) {
      const right = node.right + 8;
      root.style.left = right + 'px';
      root.style.top = node.top + (el.offsetHeight / 2) - 17 + 'px';
      root.classList.add(`ui-hint-popup-${position}`);
    } else if (position == POSITION.LEFT) {
      let left = node.left - root.offsetWidth - 8;
      if (left < 0)
        left = 0;
      root.style.left = left + 'px';
      root.style.top = node.top + (el.offsetHeight / 2) - 17 + 'px';
      root.classList.add(`ui-hint-popup-${position}`);
    } else if (position == POSITION.TOP) {
      let top = node.top - root.offsetHeight - 8;
      if (top < 0)
        top = 0;
      root.style.left = node.left + (el.offsetWidth / 2) - 17 + 'px';
      root.style.top = top + 'px';
      root.classList.add(`ui-hint-popup-${position}`);
    } else if (position == POSITION.BOTTOM) {
      let bottom = node.bottom + 8;
      if (bottom + root.offsetHeight > window.innerHeight)
        bottom = window.innerHeight - root.offsetHeight;
      root.style.left = node.left + (el.offsetWidth / 2) - 17 + 'px';
      root.style.top = bottom + 'px';
      root.classList.add(`ui-hint-popup-${position}`);
    }

    return root;
  }

  let hintId = 0;

  /** The reposition timer of every live hint, by its `data-target`, so [remove] can stop it. */
  const _hintIntervals: {[name: string]: any} = {};

  /** Ticks (of 50 ms, so 30 s) a hint waits for a missing target before giving up. A rebuild
   * replaces a ribbon in a couple of seconds; a target absent this long is gone for good. */
  const HINT_GRACE_TICKS = 600;

  /** Adds a hint indication to the provided element and returns it.
   *
   * Pass a function instead of an element when the target is rebuilt while the hint is up — a
   * ribbon item, a re-rendered toolbar. The blob then re-resolves its target on every tick and
   * moves with it; bound to a single node, it would be orphaned on the node that was replaced and
   * the learner would see nothing highlighted.
   *
   * Returns the target — or, for a function whose target has not rendered yet, the blob itself;
   * [remove] takes either.
   *
   * Example: {@link https://public.datagrok.ai/js/samples/ui/interactivity/hints}
   */
  export function addHintIndicator(el: HTMLElement | (() => HTMLElement | null),
    clickToClose: boolean = true, autoClose?: number): HTMLElement {
    const resolve = typeof el === 'function' ? el : () => el;
    let target: HTMLElement | null = resolve();
    const name = 'hint-target-' + ++hintId;
    const hintIndicator = document.createElement('div');
    hintIndicator.className = 'ui-hint-blob';

    hintIndicator.setAttribute('data-target', name);

    $('body').append(hintIndicator);

    hintIndicator.style.position = 'fixed';
    hintIndicator.style.zIndex = '4000';

    let clippers: HTMLElement[] | null = null;
    function targetClipped(r: DOMRect): boolean {
      if (r.width === 0 && r.height === 0)
        return true;
      if (r.bottom <= 0 || r.right <= 0 || r.top >= window.innerHeight || r.left >= window.innerWidth)
        return true;
      if (clippers == null) {
        clippers = [];
        for (let p = target!.parentElement; p != null && p !== document.body; p = p.parentElement) {
          const style = getComputedStyle(p);
          // a collapsed ribbon menu row is `overflow: hidden`: a target on it is off screen just the same
          if (/(auto|scroll|hidden)/.test(style.overflowY + style.overflowX))
            clippers.push(p);
        }
      }
      for (const p of clippers) {
        const pr = p.getBoundingClientRect();
        if (r.bottom <= pr.top || r.top >= pr.bottom || r.right <= pr.left || r.left >= pr.right)
          return true;
      }
      return false;
    }

    /** Moves the hint onto [next], which a rebuild may have made a different node than the one the
     * hint was attached to. The scroll parents are re-read with it. */
    function attach(next: HTMLElement): void {
      // `data-target` stays on the node that had it: the caller holds the node it passed in, and
      // [remove] resolves the blob - and now the class - through that attribute
      target?.classList.remove('ui-hint-target');
      target = next;
      clippers = null;
      target.setAttribute('data-target', name);
      target.classList.add('ui-hint-target');
      if (clickToClose)
        $(target).off(`click.${name}`).on(`click.${name}`, () => remove(target!));
    }

    let missedTicks = 0;
    const setPosition = setInterval(function () {
      const next = resolve();
      if (next == null || !document.body.contains(next)) {
        // nothing to point at right now; a rebuild may bring the target back, and a target that
        // has not rendered yet may arrive for the first time
        hintIndicator.style.display = 'none';
        if (++missedTicks > HINT_GRACE_TICKS)
          remove(target ?? hintIndicator);
        return;
      }
      missedTicks = 0;
      if (next !== target)
        attach(next);
      const box = target!.getBoundingClientRect();
      hintIndicator.style.left = box.left + 'px';
      hintIndicator.style.top = box.top + 'px';
      hintIndicator.style.display = targetClipped(box) ? 'none' : '';
    }, 50);

    _hintIntervals[name] = setPosition;
    // a resolver whose target has not rendered yet keeps the blob hidden until a tick finds it
    hintIndicator.setAttribute('data-target', name);
    if (target != null)
      attach(target);
    else
      hintIndicator.style.display = 'none';

    if (autoClose! > 0)
      setTimeout(() => remove(target ?? hintIndicator), autoClose);
    return target ?? hintIndicator;
  }

  /** Describes series of visual components in the wizard. Each wizard page is associated with the
   * [showNextTo] element. Provide either [text] or [root] parameter to populate the page, the other
   * parameters are optional. The wizard header is shown only if [title] or [helpUrl] are provided.
   * The user can use the arrow buttons to navigate the set of instructions. The wizard can be closed
   * from the dialog header (the "x" icon), via the "Cancel" button, or via the [Wizard.close()] method.
   * Example: {@link https://public.datagrok.ai/js/samples/ui/interactivity/wizard-hints}:*/
  export function addTextHint(options: {title?: string, helpUrl?: string, pages?: HintPage[]}): Wizard {
    let targetElement: HTMLElement | undefined;
    const overlay = div([], 'ui-hint-overlay');
    $('body').prepend(overlay);
    const horizontalOffset = 10;
    const wizard = new Wizard({title: options.title, helpUrl: options.helpUrl});

    const cancelBtn = wizard.getButton('CANCEL');
    $(cancelBtn)?.hide();
    const prevBtn = wizard.getButton('<<');
    $(prevBtn).empty();
    const prevIcon = iconFA('chevron-left');
    $(prevIcon).css('color', 'inherit');
    prevBtn.append(prevIcon);
    const nextBtn = wizard.getButton('>>');
    nextBtn.innerText = 'OK';

    if (options.pages) {
      nextBtn.innerText = (wizard.pageIndex === options.pages.length - 1) ? 'OK' : 'NEXT';
      const pageNumberStr = `${wizard.pageIndex + 1}/${options.pages.length}`;
      wizard.addButton(pageNumberStr, () => {}, 1);
      const pageNumberField = wizard.getButton(pageNumberStr);
      pageNumberField.classList.add('disabled');
      $(pageNumberField).css('font-weight', 500);

      function ok() {
        if (nextBtn.innerText === 'OK')
          wizard.close();
      }

      for (const p of options.pages) {
        const page = Object.assign({}, p);
        page.onActivated = () => {
          if (wizard.pageIndex === options.pages!.length - 1) {
            nextBtn.innerText = 'OK';
            // Use delay to override default wizard behavior
            setTimeout(() => nextBtn.classList.remove('disabled'), 10);
            $(nextBtn).on('click', ok);
          } else {
            nextBtn.innerText = 'NEXT';
            $(nextBtn).off('click', ok);
          }

          pageNumberField.innerText = `${wizard.pageIndex + 1}/${options.pages!.length}`;
          if (p.showNextTo) {
            if (targetElement)
              targetElement.classList.remove('ui-text-hint-target');
            targetElement = p.showNextTo;
            p.showNextTo.classList.add('ui-text-hint-target');
            const rect = HtmlUtils.htmlGetBounds(p.showNextTo);
            $(wizard.root).css('left', rect.right + horizontalOffset);
            $(wizard.root).css('top', rect.top);
          }
          if (p.onActivated)
            p.onActivated();
        };
        page.root = p.root ?? divText(p.text ?? '');
        wizard.page(<WizardPage>page);
      }
    }
    wizard.onClose.subscribe(() => remove(targetElement));
    $(overlay).on('click', () => wizard.close());
    const _x = $(wizard.root).css('left');
    const _y = $(wizard.root).css('top');
    wizard.show({width: 250, height: 200,
      x: _x ? parseInt(_x) : undefined, y: _y ? parseInt(_y) : undefined});
    return wizard;
  }

  /** Removes the hint indication from the provided element and returns it. */
  export function remove(el?: HTMLElement): HTMLElement | null {
    if (el) {
      const id = el.getAttribute('data-target');
      $(`div.ui-hint-blob[data-target="${id}"]`)[0]?.remove();
      if (id != null) {
        clearInterval(_hintIntervals[id]);
        delete _hintIntervals[id];
        // the hint may have followed its target onto a rebuilt node, which is the one wearing the
        // class now - clearing only `el` would leave the highlight on screen for good
        $(`[data-target="${id}"]`).removeClass('ui-hint-target ui-text-hint-target');
      }
      el.classList.remove('ui-hint-target', 'ui-text-hint-target');
    }
    $('div.ui-hint-overlay')?.remove();
    return el ?? null;
  }
}

interface HintPage {

  /** Displays the wizard next to the specified element when the page is current. */
  showNextTo: HTMLElement;

  /** Page root. Can also be set via [text] property */
  root?: HTMLDivElement;

  /** Adds a div with the specified text as the page root. */
  text?: string;

  /** Caption to be displayed on top of the panel */
  caption?: HTMLElement | string;

  /** Called when the page is activated */
  onActivated?: () => void;

  /** Returns error message (and stops wizard from proceeding to the next page),
   * or null if validated */
  validate?: () => string | null;
}

export namespace css {

  export enum flex {
    row = 'd4-flex-row',
    col = 'd4-flex-col',
    wrap = 'd4-flex-wrap',
    nowrap = 'd4-flex-nowrap',
    grow = 'd4-flex-grow',
  }

  export enum alignItems {
    start = 'css-align-items-start',
    end = 'css-align-items-end',
    center = 'css-align-items-center',
    baseline = 'css-align-items-baseline',
    stretch = 'css-align-items-stretch',
  }

  export enum justifyContent {
    start = 'css-justify-content-start',
    end = 'css-justify-content-end',
    center = 'css-justify-content-center',
    between = 'css-justify-content-between',
    around = 'css-justify-content-around',
  }

  export enum gap {
    small = 'css-gap-small',
    medium = 'css-gap-medium',
    large = 'css-gap-large',
  }

  export enum margin {
    none = 'css-m-none',
    small = 'css-m-small',
    medium = 'css-m-medium',
    large = 'css-m-large',
    auto = 'css-m-auto'
  }

  export enum marginX {
    none = 'css-mx-none',
    small = 'css-mx-small',
    medium = 'css-mx-medium',
    large = 'css-mx-large',
    auto = 'css-mx-auto'
  }

  export enum marginY {
    none = 'css-my-none',
    small = 'css-my-small',
    medium = 'css-my-medium',
    large = 'css-my-large',
    auto = 'css-my-auto'
  }

  export enum marginLeft {
    none = 'css-ml-none',
    small = 'css-ml-small',
    medium = 'css-ml-medium',
    large = 'css-ml-large',
    auto = 'css-ml-auto'
  }

  export enum marginRight {
    none = 'css-mr-none',
    small = 'css-mr-small',
    medium = 'css-mr-medium',
    large = 'css-mr-large',
    auto = 'css-mr-auto'
  }

  export enum marginTop {
    none = 'css-mt-none',
    small = 'css-mt-small',
    medium = 'css-mt-medium',
    large = 'css-mt-large',
    auto = 'css-mt-auto'
  }

  export enum marginBottom {
    none = 'css-mb-none',
    small = 'css-mb-small',
    medium = 'css-mb-medium',
    large = 'css-mb-large',
    auto = 'css-mb-auto'
  }

  export enum padding {
    none = 'css-p-none',
    small = 'css-p-small',
    medium = 'css-p-medium',
    large = 'css-p-large',
  }

  export enum paddingX {
    none = 'css-px-none',
    small = 'css-px-small',
    medium = 'css-px-medium',
    large = 'css-px-large',
  }

  export enum paddingY {
    none = 'css-py-none',
    small = 'css-py-small',
    medium = 'css-py-medium',
    large = 'css-py-large',
  }

  export enum paddingLeft {
    none = 'css-pl-none',
    small = 'css-pl-small',
    medium = 'css-pl-medium',
    large = 'css-pl-large',
  }

  export enum paddingRight {
    none = 'css-pr-none',
    small = 'css-pr-small',
    medium = 'css-pr-medium',
    large = 'css-pr-large',
  }

  export enum paddingTop {
    none = 'css-pt-none',
    small = 'css-pt-small',
    medium = 'css-pt-medium',
    large = 'css-pt-large',
  }

  export enum paddingBottom {
    none = 'css-pb-none',
    small = 'css-pb-small',
    medium = 'css-pb-medium',
    large = 'css-pb-large',
  }

  export enum textSize {
    small = 'css-text-small',
    medium = 'css-text-medium',
    large = 'css-text-large',
  }

  export enum textAlign {
    left = 'css-text-left',
    right = 'css-text-right',
    center = 'css-text-center',
  }

  export enum textWeight {
    light = 'css-text-light',
    normal = 'css-text-normal',
    bolder = 'css-text-bolder',
    bold = 'css-text-bold',
  }

  export enum textTransform {
    lowercase = 'css-text-lowercase',
    uppercase = 'css-text-uppercase',
    capitalize = 'css-text-capitalize',
  }

  export enum lineHeight {
    small = 'css-lh-small',
    medium = 'css-lh-medium',
    large = 'css-lh-large',
  }

  export enum background {
    none = 'css-bg-none',
    white = 'css-bg-white',
    light = 'css-bg-light',
  }

  export enum shadow {
    none = 'css-shadow-none',
    small = 'css-shadow-small',
    medium = 'css-shadow-medium',
    large = 'css-shadow-large',
  }

  export enum table {
    normal = 'css-table',
    wide = 'css-table-wide'
  }

  export enum tableSize {
    small = 'css-table-small',
    medium = 'css-table-medium',
    large = 'css-table-large'
  }

  export enum tableStyle {
    border = 'css-table-border',
    linesRow = 'css-table-row-lines',
    linesCol = 'css-table-col-lines',
    striped = 'css-table-striped'
  }

  export enum border {
    all = 'css-border',
    right = 'css-border-right',
    left = 'css-border-left',
    top = 'css-border-top',
    bottom = 'css-border-bottom',
    leftRight = 'css-border-left-right',
    topBottom = 'css-border-top-bottom'
  }

}
