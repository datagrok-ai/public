/* What apps share so their notes, answers and context panels look and read alike, where u2 has no piece of its own
   (an empty state is u2's emptyState, a figure its StatCard): a note, an object's answer with its tone, its facts and
   context panel, a term explained on hover, a p-value. Built on u2's parts, styled by app-kit.css. */
import * as ui from 'datagrok-api/ui';
import {Accordion, dot, link, Scope} from '@datagrok-libraries/u2';
import type {Owner} from '@datagrok-libraries/u2';
import '../css/app-kit.css';

const el = (tag: string, cls: string, children: (Node | string)[] = []): HTMLElement => {
  const e = document.createElement(tag);
  e.className = cls;
  e.append(...children);
  return e;
};

/** What a note says: something to heed (warning), that went right (success) or wrong (error), or just so (info). */
export type NoteKind = 'warning' | 'success' | 'error' | 'info';

/** A note on one line, its dot on the text's first line; what follows a tab in `text` is said on hover. */
export function noteLine(text: string, kind: NoteKind = 'warning'): HTMLElement {
  const mark = dot(kind === 'info' ? 'default' : kind);
  mark.classList.add('dg-app-note-dot');
  const tab = text.indexOf('\t');
  const [shown, tip] = tab < 0 ? [text, ''] : [text.slice(0, tab), text.slice(tab + 1)];
  const said = el('span', '', [shown]);
  if (tip)
    said.title = tip;
  return el('div', `dg-app-note dg-app-note-${kind}`, [mark, said]);
}

/** An answer's mark: a good outcome (ok), one to heed (warn), a failure (bad), or neither (neutral). */
export type Tone = 'ok' | 'warn' | 'bad' | 'neutral';

/** An object's answer, first in its panel or above a view's plots: `text` its result in words, `sub` quieter lines
 *  under it (a string, an element, or several), `tone` the mark beside it. Where there is no answer, show none. */
export interface Verdict {text: string, sub?: string | HTMLElement | (string | HTMLElement)[], tone: Tone}

export function verdict(v: Verdict): HTMLElement {
  const e = el('div', `dg-app-verdict dg-app-${v.tone}`, [el('div', 'dg-app-verdict-head', [v.text])]);
  for (const s of v.sub === undefined ? [] : Array.isArray(v.sub) ? v.sub : [v.sub])
    e.append(el('div', 'dg-app-verdict-sub', [s]));
  return e;
}

/** A line of facts: a label and its value, the detail in a tooltip. */
export interface Fact {label: string, value: string | HTMLElement, tip?: string}

/** Labels and values, two columns; a long label wraps within 60% of the width, so the values stay in sight. */
export function factList(list: Fact[]): HTMLElement {
  const facts = el('dl', 'dg-app-facts');
  for (const f of list) {
    const dd = el('dd', '', [f.value]);
    if (f.tip)
      ui.tooltip.bind(dd, f.tip); // (a panel is built outside any u2 owner: u2's Tooltip would throw)
    facts.append(el('dt', '', [f.label]), dd);
  }
  return facts;
}

/** Plain lines, one under the other. */
export function textLines(text: (string | HTMLElement)[]): HTMLElement {
  return el('div', 'dg-app-lines', text.map((t) => el('div', '', [t])));
}

/** A folded section of a context panel, built when opened; `summary` a few quiet words after its title. */
export interface PanelSection {
  title: string;
  content: () => HTMLElement;
  open?: boolean;
  summary?: string;
  /** Remembers the user's open or closed, per browser, under this key. */
  persistKey?: string;
}

/* A context panel is built by the platform, not under a view: no u2 owner is building, and the platform drops its
   DOM unannounced. Without an `owner`, each panel gets a root scope of its own, disposed once its panel has been on
   the page and left it (checked as the next one is built, so one still shown, or not attached yet, is kept; the
   last one built lives until another is, by design: a leak report on a page with one panel counts it). */
let loose: {scope: Scope, root: HTMLElement, seen: boolean, born: number}[] = [];
function panelScope(root: HTMLElement): Scope {
  const kept: typeof loose = [];
  for (const p of loose) {
    p.seen ||= p.root.isConnected;
    // (a panel never attached is let go after 30 s: no host attaches one later than that)
    if (p.root.isConnected || (!p.seen && Date.now() - p.born < 30_000))
      kept.push(p);
    else
      p.scope.dispose();
  }
  const scope = Scope.root('object panel');
  kept.push({scope, root, seen: false, born: Date.now()});
  loose = kept;
  return scope;
}

/** What `objectPanel` shows. */
export interface ObjectPanelOptions {
  /** Its name: text, or an element (a coloured swatch before the name). */
  title: string | HTMLElement;
  subtitle?: string;
  subtitleTip?: string;
  /** Its answer; none where there is none. */
  verdict?: Verdict | null;
  /** Right under the answer. */
  chart?: HTMLElement;
  facts: Fact[];
  sections?: PanelSection[];
  /** Its sections' accordion, once built. */
  accordion?: (acc: Accordion) => void;
  /** What disposes the sections (a view, a dialog); else whoever is building, else the panel's own scope. */
  owner?: Owner;
}

/** What the context panel shows for an object, alike for each: its name, a quiet line under it, its answer, a few
 *  facts, then folded sections for the detail. */
export function objectPanel(o: ObjectPanelOptions): HTMLElement {
  const panel = el('div', 'dg-app-panel', [el('h3', 'dg-app-panel-title', [o.title])]);
  if (o.subtitle) {
    const sub = el('div', 'dg-app-panel-subtitle', [o.subtitle]);
    if (o.subtitleTip)
      sub.title = o.subtitleTip;
    panel.append(sub);
  }
  if (o.verdict)
    panel.append(verdict(o.verdict));
  if (o.chart)
    panel.append(o.chart);
  if (o.facts.length)
    panel.append(factList(o.facts));
  if (o.sections?.length) {
    const owner = o.owner ?? Scope.ambient ?? panelScope(panel);
    const acc = owner.build(() => new Accordion());
    for (const sec of o.sections)
      acc.addPane(sec.title, sec.content, {expanded: !!sec.open, hint: sec.summary, persistKey: sec.persistKey});
    acc.root.classList.add('dg-app-panel-sections');
    panel.append(acc.root);
    o.accordion?.(acc);
  }
  return panel;
}

/** A word in a sentence that does something on a click (opens a choice, applies a value), dotted underlined. */
export function hintLink(text: string, onClick: (e: MouseEvent | KeyboardEvent) => void, tooltip?: string):
  HTMLElement {
  const a = link(text, onClick); // (u2's link: its look, and Enter as a click)
  a.classList.add('dg-app-hint-link');
  if (text.length <= 30) // (a short one never split; a long one wraps)
    a.classList.add('dg-app-hint-short');
  if (tooltip)
    a.title = tooltip;
  return a;
}

/** A term a reader may not know (an abbreviation, a code), dotted underlined, `explanation` on hover. */
export function term(text: string, explanation: string): HTMLElement {
  const t = el('span', 'dg-app-term', [text]);
  ui.tooltip.bind(t, explanation);
  return t;
}

/** A p-value, wherever one is shown: two significant digits (0.0499 reads 0.05: compare the number, not the text),
 *  below 0.001 (0 included) as "< 0.001", "—" for none or one out of [0, 1]. Takes any value (a table's cell). */
export const pValue = (p: unknown): string => typeof p !== 'number' || !Number.isFinite(p) || p < 0 || p > 1 ? '—' :
  p < 0.001 ? '< 0.001' : String(Number(p.toPrecision(2)));

/** A p-value in a sentence: "p = 0.03", "p < 0.001" (never "p = < 0.001"). */
export const pSaid = (p: unknown): string => {
  const t = pValue(p);
  return `p ${t.startsWith('<') ? t : `= ${t}`}`;
};
