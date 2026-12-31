/* eslint-disable max-len */
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import * as rxjs from 'rxjs';

const AI_SQL_QUERY_ABORT_EVENT = 'd4-ai-generation-abort';
const AI_PANEL_TOGGLE_EVENT = 'd4-ai-panel-toggle';
const AI_BEFORE_USER_PROMPT_EVENT = 'd4-ai-before-user-prompt';
const AI_AFTER_USER_PROMPT_EVENT = 'd4-ai-after-user-prompt';

export type UserPromptEventArgs = {
  prompt: string;
  context: any;
  handled: boolean;
};

const dummy = grok.data.testData('demog');
let viewerDescriptions: string = '';

type IProp = {
  type: string;
  description?: string;
}

type IViewerDescription = {
  viewerType: string;
  properties: { [propName: string]: IProp };
}

type IDataFrameDescription = {
  name: string;
  columns: { [columnName: string]: IProp };
}

export function getViewerDescription(viewerType: DG.ViewerType): IViewerDescription {
  const viewer = DG.Viewer.fromType(viewerType, dummy);
  const properties: { [propName: string]: IProp } = {};

  viewer.getProperties().forEach((prop) => {
    properties[prop.name] = {
      type: prop.type,
      description: prop.description
    };
  });

  return {
    viewerType,
    properties
  };
}

export function getDataFrameDescription(dataFrame: DG.DataFrame): IDataFrameDescription {
  const columns: { [columnName: string]: IProp } = {};

  for (const column of dataFrame.columns.all) {
    columns[column.name] = {type: column.type};

    if (column.meta.description)
      columns[column.name].description = column.meta.description;
  }

  return {
    name: dataFrame.name,
    columns
  };
}

/**
 * Returns a list of viewer types, along with the detailed descriptions of their properties.
 * This is used to generate the AI assistant's context.
 */
export function getViewerDescriptions(): {[viewerType: string]: { [propName: string]: IProp }} {
  grok.shell.info('gvd');
  const descriptions: {[viewerType: string]: { [propName: string]: IProp }} = {};

  for (const viewerType of DG.Viewer.CORE_VIEWER_TYPES) {
    const viewer = DG.Viewer.fromType(viewerType, dummy);
    const properties: { [propName: string]: IProp } = {};

    viewer.getProperties().forEach((prop) => {
      properties[prop.name] = {
        type: prop.type,
        description: prop.description
      };
    });

    descriptions[viewerType] = properties;
  }

  return descriptions;
}

const commonProps = ['rowSource', 'filter', 'table'];
/**
 * Returns a list of viewer types, along with the detailed descriptions of their properties.
 * This is used to generate the AI assistant's context.
 */
export function getViewerDescriptionsString(): string {
  if (viewerDescriptions !== '')
    return viewerDescriptions;


  let result = `Properties common for all viewers:
rowSource: string  // choices: "All", "Selected", "Filtered"
filter: string  // Formulas like "\${AGE} < 40" 

`;

  for (const viewerType of DG.Viewer.CORE_VIEWER_TYPES) {
    try {
      const viewer = DG.Viewer.fromType(viewerType, dummy);

      result += `${viewerType}\n`;
      for (const prop of viewer.getProperties()) {
        if (!commonProps.includes(prop.name) && (prop.category == 'Data' || prop.name.endsWith('ColumnName')))
          result += `${prop.name} ${prop.type}` + '\n';
      }
    } catch (e) {
      grok.shell.error('Error getting viewer descriptions: ' + e);
    }

    result += '\n';
  }

  viewerDescriptions = result;
  return result;
}

export function getCurrentViewersString(view: DG.TableView): string {
  let result = `Current viewers in the view:\n`;
  for (const viewer of view.viewers) {
    result += `${viewer.type} with properties: \n`;
    for (const prop of viewer.getProperties()) {
      if (!commonProps.includes(prop.name) && (prop.category == 'Data' ||
        prop.name.endsWith('ColumnName')) && viewer.props[prop.name]
      )
        result += `${prop.name}: ${viewer.props[prop.name]?.toString()}` + '\n';
    }
    result += '\n\n';
  }
  return result;
}

export type AbortPointer = {
  aborted: boolean;
}

export const SHORTCUT_HINT = 'Ctrl+I';

export function isToggleKey(e: KeyboardEvent): boolean {
  return e.ctrlKey && (e.key === 'i' || e.keyCode === 73);
}

/** Copies text to the clipboard, resolving to whether it succeeded (never rejects).
 * Falls back to `document.execCommand('copy')` when `navigator.clipboard` is unavailable
 * (insecure, plain-HTTP contexts). */
export async function copyToClipboard(text: string): Promise<boolean> {
  if (navigator.clipboard && typeof navigator.clipboard.writeText === 'function') {
    try {
      await navigator.clipboard.writeText(text);
      return true;
    } catch (e) {
      console.warn('clipboard.writeText failed, falling back to execCommand', e);
    }
  }
  try {
    const ta = document.createElement('textarea');
    ta.value = text;
    ta.style.position = 'fixed';
    ta.style.left = '-9999px';
    ta.setAttribute('readonly', '');
    document.body.appendChild(ta);
    ta.select();
    const ok = document.execCommand('copy');
    document.body.removeChild(ta);
    return ok;
  } catch (e) {
    console.error('copyToClipboard failed', e);
    return false;
  }
}

export function dartLike<T extends any>(obj: T) {
  return {
    set: function<K extends keyof T>(key: K, value: T[K]) {
      (obj as any)[key] = value;
      return this;
    },
    value: obj as T,
  };
}

export function getAIAbortSubscription() {
  return rxjs.merge(grok.events.onEvent(AI_SQL_QUERY_ABORT_EVENT), grok.events.onCustomEvent(AI_SQL_QUERY_ABORT_EVENT));
}

export function getAIPanelToggleSubscription() {
  return rxjs.merge(grok.events.onEvent(AI_PANEL_TOGGLE_EVENT), grok.events.onCustomEvent(AI_PANEL_TOGGLE_EVENT));
}

export function fireAIAbortEvent() {
  grok.events.fireCustomEvent(AI_SQL_QUERY_ABORT_EVENT, null);
}

export function fireAIPanelToggleEvent(v: DG.View | DG.ViewBase) {
  grok.events.fireCustomEvent(AI_PANEL_TOGGLE_EVENT, v);
}

export function fireBeforeUserPromptEvent(args: UserPromptEventArgs): void {
  grok.events.fireCustomEvent(AI_BEFORE_USER_PROMPT_EVENT, args);
}

export function onBeforeUserPromptEvent(): rxjs.Observable<UserPromptEventArgs> {
  return grok.events.onCustomEvent(AI_BEFORE_USER_PROMPT_EVENT);
}

export function fireAfterUserPromptEvent(args: UserPromptEventArgs): void {
  grok.events.fireCustomEvent(AI_AFTER_USER_PROMPT_EVENT, args);
}

export function onAfterUserPromptEvent(): rxjs.Observable<UserPromptEventArgs> {
  return grok.events.onCustomEvent(AI_AFTER_USER_PROMPT_EVENT);
}

export function findLast<T, K extends T>(array: T[], predicate: (value: T, index: number, obj: T[]) => value is K): K | undefined {
  for (let i = array.length - 1; i >= 0; i--) {
    const value = array[i];
    if (predicate(value, i, array))
      return value;
  }
  return undefined;
}

/** GFM forbids a table from interrupting a paragraph, and the platform's Dart markdown parser is
 * spec-strict — but models routinely emit `**Section**` directly followed by `| header |` rows,
 * which then render as one glued paragraph of pipes. Insert the missing blank line before a table
 * block (a `|` line whose next line is the `|---|` separator) when it follows a non-table line.
 * Fence-aware so code blocks with ASCII pipes are untouched. */
export function normalizeMarkdownTables(text: string): string {
  if (!text.includes('|'))
    return text;
  const lines = text.split('\n');
  const out: string[] = [];
  let inFence = false;
  for (let i = 0; i < lines.length; i++) {
    const line = lines[i];
    if (/^\s*```/.test(line))
      inFence = !inFence;
    const prev = out.length ? out[out.length - 1] : '';
    if (!inFence && /^\s*\|/.test(line) && prev.trim() !== '' && !/^\s*\|/.test(prev) &&
        /^\s*\|?[\s:|-]+\|?\s*$/.test(lines[i + 1] ?? '') && (lines[i + 1] ?? '').includes('-'))
      out.push('');
    out.push(line);
  }
  return out.join('\n');
}

/** The platform's markdown links `[text](url)` and `<url>` but not a bare URL, which models still write
 * (`Documentation: https://datagrok.ai/help/…`). Outside code, a bare http(s) URL at a line's start or after a
 * space becomes `<url>`, with trailing punctuation left outside it. */
export function linkBareUrls(text: string): string {
  return text.split(/(```[\s\S]*?```|`[^`\n]*`)/).map((part, i) => i % 2 ? part :
    part.replace(/(^|\s)(https?:\/\/[^\s<>()[\]`]*[^\s<>()[\]`.,;:!?'"*_])/g, '$1<$2>')).join('');
}

const MARKED_JS = '/js/common/quill/marked.min.js';
const INERT_TAGS = new Set(['P', 'BR', 'HR', 'H1', 'H2', 'H3', 'H4', 'H5', 'H6', 'STRONG', 'B', 'EM', 'I', 'DEL', 'S',
  'CODE', 'PRE', 'BLOCKQUOTE', 'UL', 'OL', 'LI', 'TABLE', 'THEAD', 'TBODY', 'TR', 'TH', 'TD', 'A', 'IMG']);
const INERT_ATTRS = new Set(['href', 'src', 'alt', 'title', 'align', 'start']);
let platformSanitizes: boolean | undefined;

/** Whether `ui.markdown` honors `sanitize`. The js-api of a 1.28.1 platform drops the option and renders the HTML
 * as is, event handlers and `#{...}` markup included; there marked, which that platform ships, starts loading. */
export function platformSanitizesMarkdown(): boolean {
  if (platformSanitizes === undefined) {
    platformSanitizes = !ui.markdown('<b onclick="">x</b>', {sanitize: true}).querySelector('[onclick]');
    if (!platformSanitizes)
      DG.Utils.loadJsCss([MARKED_JS]);
  }
  return platformSanitizes;
}

/** Renders markdown from a model or data with its HTML sanitized. Where the platform cannot sanitize, marked parses
 * it in an inert document, of which only plain markup and web links are kept; null until marked has loaded. */
export function untrustedMarkdown(text: string): HTMLElement | null {
  if (platformSanitizesMarkdown())
    return ui.markdown(text, {sanitize: true});
  const marked = (window as any).marked;
  if (!marked)
    return null;
  const body = new DOMParser().parseFromString(marked.parse(text), 'text/html').body;
  keepInertMarkup(body);
  const root = ui.element('span', 'd4-markup');
  root.append(...body.childNodes);
  return root;
}

function keepInertMarkup(parent: Element): void {
  for (const node of [...parent.childNodes]) {
    if (node.nodeType === Node.TEXT_NODE)
      continue;
    if (node.nodeType !== Node.ELEMENT_NODE) {
      node.remove();
      continue;
    }
    const el = node as Element;
    keepInertMarkup(el);
    if (!INERT_TAGS.has(el.tagName)) {
      el.replaceWith(...el.childNodes);
      continue;
    }
    for (const {name, value} of [...el.attributes]) {
      const keep = name === 'class' ? el.tagName === 'CODE' && /^language-[\w-]+$/.test(value) :
        INERT_ATTRS.has(name) && (name !== 'href' && name !== 'src' || isWebUrl(value));
      if (!keep)
        el.removeAttribute(name);
    }
    if (el.tagName === 'A') {
      el.setAttribute('target', '_blank');
      el.setAttribute('rel', 'noopener noreferrer');
    }
  }
}

function isWebUrl(url: string): boolean {
  try {
    return ['http:', 'https:', 'mailto:'].includes(new URL(url, location.href).protocol);
  } catch {
    return false;
  }
}

/** Null when the platform's markdown parser throws (it did on a paragraph ending in `](`), or before the
 * fallback parser has loaded. */
export function tryMarkdown(content: string): HTMLElement | null {
  try {
    return untrustedMarkdown(normalizeMarkdownTables(linkBareUrls(content)));
  } catch {
    return null;
  }
}

export function plainTextEl(content: string): HTMLElement {
  return ui.divText(content, 'grokky-markdown-fallback');
}

/** Renders markdown content with copy-on-code-blocks behavior and selectable text. */
export function createStyledMarkdown(content: string): HTMLElement {
  const markDown = tryMarkdown(content) ?? plainTextEl(content);
  markDown.style.position = 'relative';
  dartLike(markDown.style).set('userSelect', 'text').set('maxWidth', '100%');
  markDown.querySelectorAll('pre > code').forEach((code) =>
    codeCard(code.parentElement!, /language-(\S+)/.exec(code.className)?.[1] ?? 'Code'));
  return markDown;
}

export function codeCard(pre: HTMLElement, language: string): HTMLElement {
  const copy = ui.divH([ui.iconFA('copy'), ui.divText('Copy')], 'grokky-code-copy');
  copy.onclick = async (): Promise<void> => {
    if (await copyToClipboard(pre.textContent || ''))
      grok.shell.info('Code copied to clipboard');
    else
      grok.shell.error('Failed to copy code to clipboard');
  };
  const card = ui.divV([ui.divH([ui.divText(language), copy], 'grokky-code-head')], 'grokky-code-card');
  pre.replaceWith(card);
  card.appendChild(pre);
  return card;
}
