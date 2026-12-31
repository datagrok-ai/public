import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {openDialogs, widgetAiDescription, widgetFunctions} from './view-tools';

const BRIEFING_LIMIT = 800;
const HOLDS_LIMIT = 160;

export interface SketcherOnPage {
  ref: string;
  widget: DG.Widget;
  /** Offers functions of its own; else Grokky's getMolecule / setMolecule act on its host. */
  own: boolean;
  where: string;
  inDialog: boolean;
}

function visible(root: Element | null | undefined): boolean {
  return !!root && root.isConnected && (root as HTMLElement).offsetParent !== null;
}

function where(root: Element): {where: string, inDialog: boolean} {
  const dialog = root.closest('.d4-dialog');
  if (dialog) {
    const title = dialog.querySelector('.d4-dialog-title, .d4-dialog-header')?.textContent?.trim();
    return {where: `dialog${title ? ` "${title}"` : ''}`, inDialog: true};
  }
  if (root.closest('.grok-prop-panel'))
    return {where: 'context panel', inDialog: false};
  if (root.closest('.d4-filter, .d4-filter-group'))
    return {where: 'filter panel', inDialog: false};
  return {where: `view "${grok.shell.v?.name ?? ''}"`, inDialog: false};
}

/** Each sketcher's ref, by its root: the same for as long as it is on the page, never another's. */
const refOf = new WeakMap<Element, string>();
let refs = 0;

type Found = Omit<SketcherOnPage, 'ref'>;

/** Every `DG.chem.SketcherBase` the user sees, and every widget whose type names a sketcher and offers functions. */
function candidates(): Found[] {
  const found: Found[] = [];
  const roots = new Set<Element>();
  for (const w of DG.Widget.getAll()) {
    // a widget of another package must not break every prompt: one whose getters throw is left out
    try {
      // by class or type first: asking every widget for its functions (a table view has hundreds) at every prompt
      // would cost more than the rest of the prompt's context
      const base = w instanceof DG.chem.SketcherBase;
      if (!base && !/sketcher/i.test(String(w.type ?? '')))
        continue;
      const root = w.root;
      if (roots.has(root) || !visible(root))
        continue;
      const own = widgetFunctions(w).length > 0;
      if (!own && !base)
        continue;
      roots.add(root);
      found.push({widget: w, own, ...where(root)});
    } catch {
      continue;
    }
  }
  return found;
}

/**
 * The sketchers the user sees, a host that wraps another (core's sketcher around the one the user picked) left out
 * for the one inside. Those in dialogs come first (the last opened first), then the rest in page order.
 */
function findSketchers(): SketcherOnPage[] {
  const all = candidates();
  const found = all.filter((s) => !all.some((o) => o !== s && s.widget.root.contains(o.widget.root)));
  const dialogs = openDialogs().map((d) => d.root as HTMLElement);
  const dialogIndex = (s: Found) => dialogs.findIndex((d) => d?.contains(s.widget.root));
  found.sort((a, b) => Number(b.inDialog) - Number(a.inDialog) || dialogIndex(b) - dialogIndex(a));
  return found.map((s) => {
    let ref = refOf.get(s.widget.root);
    if (!ref) {
      ref = `sk${++refs}`;
      refOf.set(s.widget.root, ref);
    }
    return {...s, ref};
  });
}

/** The roots of the sketchers open, hosts included: the context lists them on their own line, not among the view's
 * widgets. */
export function sketcherRoots(): Set<Element> {
  return new Set(candidates().map((s) => s.widget.root));
}

/** What a ref that names no sketcher says: the ones open, so that the next call can name the right one. */
export function sketcherGone(ref: string): string {
  const now = findSketchers();
  return `No sketcher '${ref}' is open now (it was closed or made again). ` +
    (now.length ? `Open: ${now.map((s) => `${s.ref} (${s.where})`).join(', ')}.` : 'No sketcher is open.');
}

export function sketcherByRef(ref: string): SketcherOnPage | null {
  return findSketchers().find((s) => s.ref === ref) ?? null;
}

function hostOf(w: any): DG.chem.Sketcher | null {
  return w?.host instanceof DG.chem.Sketcher ? w.host : null;
}

function cut(text: string, limit: number): string {
  return text.length > limit ? `${text.slice(0, limit)}…` : text;
}

/** What a sketcher holds: from its own status (`smiles`, a query's `smarts`), else from its host. */
function holdsOf(s: SketcherOnPage): string {
  try {
    if (!s.own)
      return hostOf(s.widget)?.getSmiles() ?? '';
    const v = s.widget.getWidgetStatus().values ?? {};
    return String((v.mode === 'query' ? v.smarts : v.smiles) ?? '');
  } catch {
    return '';
  }
}

function briefingOf(s: SketcherOnPage): string {
  if (s.own) {
    const ai = widgetAiDescription(s.widget);
    return ai ? cut(ai, BRIEFING_LIMIT) :
      `A sketcher. Its functions: ${widgetFunctions(s.widget).map((f) => f.name).join(', ')}.`;
  }
  const type = String(s.widget.type ?? '');
  return `A molecule sketcher${type && type !== 'Unknown' ? ` (${type})` : ''}: getMolecule reads its SMILES and ` +
    'molfile, setMolecule replaces its molecule with a SMILES, SMARTS or molfile; it has no finer edits.';
}

/** The workspace context's lines: the sketchers open and what each holds, so that a request to draw goes to them. */
export function sketchersContext(): string {
  const list = findSketchers();
  if (!list.length)
    return '';
  const one = (s: SketcherOnPage) => {
    const briefing = briefingOf(s);
    const holds = cut(holdsOf(s), HOLDS_LIMIT);
    return `${s.ref} (${s.where}): ${briefing}${holds && !briefing.includes(holds) ? ` Holds: ${holds}.` : ''}`;
  };
  return 'Sketchers open — a request to draw, change or read a structure is for them, the one in a dialog first; ' +
    'pass the ref as `widget` to the view-function tools:\n' + list.map(one).join('\n');
}

export function listSketchers(): object {
  const list = findSketchers();
  return {
    total: list.length,
    sketchers: list.map((s) => ({ref: s.ref, where: s.where, about: briefingOf(s), holds: holdsOf(s),
      functions: sketcherFunctions(s).map((f) => f.name)})),
    ...(list.length ? {} :
      {note: 'No sketcher is open. A molecule field in a dialog is set with the dialog\'s setInput.'}),
  };
}

let generic: DG.Func[] | null = null;

/** getMolecule / setMolecule for a sketcher that offers no functions of its own (Ketcher, OpenChemLib, Marvin, ...). */
function genericSketcherFunctions(): DG.Func[] {
  if (generic)
    return generic;
  const notReady = {success: false, error: 'The sketcher is not ready: list_sketchers shows the ones open'};
  const getMolecule = grok.functions.register({signature: 'dynamic getMolecule(widget widget)',
    namespace: 'GrokkySketcher', run: (widget: any) => {
      const host = hostOf(widget);
      return host ? {smiles: host.getSmiles(), molfile: host.getMolFile().slice(0, 4000)} : notReady;
    }});
  getMolecule.description = 'Read the sketcher\'s molecule as SMILES and molfile. Read-only.';
  const setMolecule = grok.functions.register({signature: 'dynamic setMolecule(widget widget, string molecule)',
    namespace: 'GrokkySketcher', run: (widget: any, molecule: string) => {
      const host = hostOf(widget);
      if (!host)
        return notReady;
      host.setMolecule(String(molecule ?? ''));
      return host.error ? {success: false, error: host.error} : {success: true, smiles: host.getSmiles()};
    }});
  setMolecule.description = 'Replace the sketcher\'s molecule: SMILES, SMARTS or a molfile.';
  generic = [getMolecule, setMolecule];
  return generic;
}

/** The functions of a sketcher: its own, or Grokky's getMolecule / setMolecule. */
export function sketcherFunctions(s: SketcherOnPage): DG.Func[] {
  return s.own ? widgetFunctions(s.widget) : genericSketcherFunctions();
}

/**
 * Whether a sketcher holds the user's attention, so that a short prompt ("select all", "clear") is the sketcher's and
 * not the platform's own command: one open in a dialog, or one that fills much of the current view.
 */
export function sketcherInFocus(): boolean {
  const view = grok.shell.v?.root as HTMLElement | undefined;
  const area = (e: Element | undefined | null) => {
    const r = e?.getBoundingClientRect();
    return r ? r.width * r.height : 0;
  };
  return findSketchers().some((s) => s.inDialog ||
    (!!view && view.contains(s.widget.root) && area(s.widget.root) >= 0.3 * area(view)));
}
