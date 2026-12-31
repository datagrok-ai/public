import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';
import {button, computed, divH, signal, statusLine} from '@datagrok-libraries/u2';
import {ViewHost} from '@datagrok-libraries/u2/dg';

import {COLUMN_NAMES, DF_TAG_NAMES} from '../parsers/constants';
import {showFitDialog} from './fit-dialog';
import {decayedEnd} from './fit-input';
import {detectInjectionWindow, windowProblem} from './injection-window';
import {buildCyclesDf, buildKineticsDf, KINETICS_TAGS} from './kinetics-df';
import {KineticsResult} from './kinetics-result';
import {cyclesFromLongDf} from './long-df';
import {runKinetics} from './run-kinetics';
import {CycleSeries, DEFAULT_KINETICS_OPTIONS, InjectionWindow, KineticsOptions} from './types';

/** Kinetics state of a sensorgram long DF, in its tags so every surface reads the same thing. */
export const KINETICS_STATE_TAGS = {
  /** `fitting` | `done` | `failed` | `stale` | `needs-window` */
  STATE: 'spr.kineticsState',
  /** What the ribbon says about the state: the result summary, the error, what is missing. */
  SUMMARY: 'spr.kineticsSummary',
  /** JSON `KineticsOptions` of the last fit, or the detected defaults. */
  OPTIONS: 'spr.kineticsOptions',
} as const;

export type KineticsState = 'fitting' | 'done' | 'failed' | 'stale' | 'needs-window';

/** A kinetics ribbon on screen: the long DF it is bound to, and what redraws it. */
interface KineticsRibbon {
  df: DG.DataFrame;
  refresh(): void;
}
const ribbons = new Set<KineticsRibbon>();
/** The fit in flight of each sensorgram, by its kinetics id. */
const running = new Map<string, AbortController>();
const SENSORGRAM_ROW_HEIGHT = 110;
const SENSORGRAM_COLUMN_WIDTH = 220;
let nextId = 0;

function state(df: DG.DataFrame): KineticsState | '' {
  return (df.getTag(KINETICS_STATE_TAGS.STATE) ?? '') as KineticsState | '';
}

function setState(df: DG.DataFrame, s: KineticsState, summary: string): void {
  df.setTag(KINETICS_STATE_TAGS.STATE, s);
  df.setTag(KINETICS_STATE_TAGS.SUMMARY, summary);
  refreshKineticsRibbons(df);
}

/** The options a fit of `df` runs with: the last ones used, else the defaults with the injection
 * window detected from the data. */
export function kineticsOptions(df: DG.DataFrame): KineticsOptions {
  const stored = df.getTag(KINETICS_STATE_TAGS.OPTIONS);
  if (stored) {
    try {
      return {...DEFAULT_KINETICS_OPTIONS, ...JSON.parse(stored)};
    } catch {
      // a malformed tag falls back to detection
    }
  }
  return {...DEFAULT_KINETICS_OPTIONS, window: detectedWindow(df)};
}

/** The injection window of `df`: the one the file states, if it does (a `.blr` logs every valve
 * switch), else read off its cycles; its data end at the regeneration or where the dissociations
 * have lost their analyte, whichever comes first. */
function detectedWindow(df: DG.DataFrame): InjectionWindow {
  const cycles = cyclesFromLongDf(df);
  return cutDecayed(cycles, statedWindow(df) ?? detectInjectionWindow(cycles));
}

/** The injection window the file itself states ({@link DF_TAG_NAMES.INJECTION_WINDOW}), or null. */
function statedWindow(df: DG.DataFrame): InjectionWindow | null {
  const tag = df.getTag(DF_TAG_NAMES.INJECTION_WINDOW);
  if (!tag)
    return null;
  try {
    const {start, end, dataEnd} = JSON.parse(tag);
    if (typeof start !== 'number' || typeof end !== 'number' || !(end > start))
      return null;
    return {start, end, dataEnd: typeof dataEnd === 'number' ? dataEnd : null, source: 'event-log'};
  } catch {
    // a malformed tag falls back to detection
    return null;
  }
}

function cutDecayed(cycles: CycleSeries[], window: InjectionWindow): InjectionWindow {
  const cut = decayedEnd(cycles, window, DEFAULT_KINETICS_OPTIONS.subtractBlanks);
  if (cut !== null && !(cut >= (window.dataEnd ?? Infinity)))
    window.dataEnd = cut;
  return window;
}

/** The window of an injection from `start` to `end` in `df`, either of them the one the file states, or
 * detected, if not given: the data end is found again for it, not kept from that injection. Throws when one
 * injection cannot describe the run. */
export function givenWindow(df: DG.DataFrame, start?: number | null, end?: number | null): InjectionWindow {
  const cycles = cyclesFromLongDf(df);
  const steps = Math.max(0, ...cycles.map((c) => c.steps?.length ?? 0));
  if (steps > 1) {
    throw new Error(`Each cycle of this single-cycle run has ${steps} injections, which one start and end cannot ` +
      'describe: leave them empty, or list the injections in the Fit Kinetics dialog');
  }
  const detected = statedWindow(df) ?? detectInjectionWindow(cycles);
  const window = cutDecayed(cycles, {start: start ?? detected.start, end: end ?? detected.end,
    dataEnd: detected.dataEnd, source: 'user'});
  const problem = windowProblem(window);
  if (problem)
    throw new Error(problem);
  return window;
}

function kineticsId(df: DG.DataFrame): string {
  let id = df.getTag(KINETICS_TAGS.ID);
  if (!id)
    df.setTag(KINETICS_TAGS.ID, id = `spr-kinetics-${Date.now()}-${++nextId}`);
  return id;
}

/** The sensorgram long table that `df` stands for: `df` itself, or the open one that `df`, a Kinetics or
 * Cycles table, was fitted from. Null for any other table. */
export function sensorgramOf(df: DG.DataFrame | null | undefined): DG.DataFrame | null {
  if (!df)
    return null;
  const source = df.getTag(KINETICS_TAGS.SOURCE);
  if (source)
    return grok.shell.tables.find((t) => t.getTag(KINETICS_TAGS.ID) === source) ?? null;
  return [COLUMN_NAMES.TIME, COLUMN_NAMES.RESPONSE, COLUMN_NAMES.CYCLE].every((n) => df.col(n)) ? df : null;
}

/** The open views of `df`'s kinetics tables. */
function kineticsViews(df: DG.DataFrame): DG.TableView[] {
  const id = df.getTag(KINETICS_TAGS.ID);
  if (!id)
    return [];
  return [...grok.shell.tableViews].filter((v) => v.dataFrame?.getTag(KINETICS_TAGS.SOURCE) === id);
}

/**
 * Sets up kinetics on a freshly opened sensorgram: the ribbon on its view, and a fit right away
 * when the injection window can be read from the data (an aligned export). Closing the view stops
 * a fit in flight.
 */
export function attachKinetics(tv: DG.TableView, stem: string): void {
  const df = tv.dataFrame;
  df.setTag('spr.stem', stem);
  const options = kineticsOptions(df);
  df.setTag(KINETICS_STATE_TAGS.OPTIONS, JSON.stringify(options));
  addKineticsRibbon(tv);
  ViewHost.of(tv).own(() => running.get(kineticsId(df))?.abort());
  if (options.window.source === 'none') {
    setState(df, 'needs-window', 'Kinetics: set the injection window to fit');
    return;
  }
  void fitAndShow(df);
}

/**
 * Fits `df` with `options` (default: the stored ones) and replaces its kinetics view with the
 * result. A newer fit of `df`, or closing its view, cancels this one: it returns null.
 */
export async function fitAndShow(df: DG.DataFrame, options?: KineticsOptions): Promise<KineticsResult | null> {
  options ??= kineticsOptions(df);
  df.setTag(KINETICS_STATE_TAGS.OPTIONS, JSON.stringify(options));
  const id = kineticsId(df);
  running.get(id)?.abort();
  const fit = new AbortController();
  running.set(id, fit);
  setState(df, 'fitting', 'Kinetics: fitting...');
  const progress = DG.TaskBarProgressIndicator.create('SPR: fitting kinetics...');
  try {
    const run = await runKinetics(df, options, fit.signal);
    if (fit.signal.aborted)
      return null;
    showKineticsView(df, run.result, run.units);
    const fits = run.result.analytes;
    const warned = fits.filter((a) => a.status !== 'ok' && a.status !== 'failed').length;
    const failed = fits.filter((a) => a.status === 'failed').length;
    const fitted = run.result.cycles.filter((c) => c.status === 'fitted').length;
    const analytes = `${fits.length} analyte${fits.length === 1 ? '' : 's'}`;
    const summary = `Kinetics: ${fits.length - failed} of ${analytes} fitted` +
      (warned ? `, ${warned} with QC flags` : '') + `, ${fitted}/${run.result.cycles.length} cycles`;
    setState(df, 'done', summary);
    grok.shell.info(`SPR: ${summary.replace(/^Kinetics: /, 'kinetics ')} (${(run.ms / 1000).toFixed(1)} s)`);
    return run.result;
  } catch (e) {
    if (fit.signal.aborted)
      return null;
    const msg = e instanceof Error ? e.message : String(e);
    setState(df, 'failed', `Kinetics: ${msg}`);
    grok.shell.warning(`SPR: kinetics not fitted: ${msg}`);
    return null;
  } finally {
    if (running.get(id) === fit)
      running.delete(id);
    progress.close();
  }
}

/** Replaces `df`'s kinetics view: the per-analyte table above the per-cycle one, each row with its sensorgram. */
function showKineticsView(df: DG.DataFrame, r: KineticsResult, units: string): DG.TableView {
  const id = kineticsId(df);
  const onKinetics = grok.shell.t?.getTag(KINETICS_TAGS.SOURCE) === id;
  for (const v of kineticsViews(df))
    v.close();
  const stem = df.getTag('spr.stem') || df.name;
  const kinetics = buildKineticsDf(r, units, `${stem} Kinetics`);
  const cycles = buildCyclesDf(r, units, `${stem} Kinetics Cycles`);
  for (const t of [kinetics, cycles])
    t.setTag(KINETICS_TAGS.SOURCE, id);

  const sensorgram = grok.shell.v;
  const tv = grok.shell.addTableView(kinetics);
  tv.name = `${stem} — Kinetics`;
  const cyclesGrid = DG.Viewer.grid(cycles);
  cyclesGrid.root.setAttribute('name', 'spr-cycles-grid');
  tv.dockManager.dock(cyclesGrid, DG.DOCK_TYPE.DOWN, null, 'Cycles', 0.7);
  for (const grid of [tv.grid, cyclesGrid]) {
    grid.props.rowHeight = SENSORGRAM_ROW_HEIGHT;
    grid.col('Sensorgram')!.width = SENSORGRAM_COLUMN_WIDTH;
  }
  // the fit lands while the user looks at the sensorgram, so leave them there; from the last Kinetics
  // view, which it replaces, they go to the new one
  if (!onKinetics && sensorgram && sensorgram !== tv)
    grok.shell.v = sensorgram;
  return tv;
}

/** Called when a layout changed the concentrations: re-fits at once when the kinetics view is open,
 * otherwise marks the fit stale so the ribbon offers a re-fit. */
export function onConcentrationsChanged(df: DG.DataFrame): void {
  const s = state(df);
  if (s === '')
    return;
  // a layout can say where a single-cycle run injects: detect again unless the user set the window
  const options = kineticsOptions(df);
  if (options.window.source !== 'user') {
    options.window = detectedWindow(df);
    df.setTag(KINETICS_STATE_TAGS.OPTIONS, JSON.stringify(options));
    if (s === 'needs-window' && options.window.source !== 'none') {
      void fitAndShow(df);
      return;
    }
  }
  if (kineticsViews(df).length > 0 || s === 'fitting')
    void fitAndShow(df);
  else if (s === 'done' || s === 'failed')
    setState(df, 'stale', 'Kinetics: the layout changed, re-fit needed');
}

/** Opens the Fit Kinetics dialog for `df`; OK fits with the chosen options. */
export function openFitDialog(df: DG.DataFrame): void {
  showFitDialog(cyclesFromLongDf(df), kineticsOptions(df), (options) => void fitAndShow(df, options));
}

/** What the ribbon shows of `df`: the kinetics state and its summary. */
function ribbonState(df: DG.DataFrame): {state: KineticsState | '', summary: string} {
  return {state: state(df), summary: df.getTag(KINETICS_STATE_TAGS.SUMMARY) ?? 'Kinetics'};
}

/** Adds the kinetics ribbon to a sensorgram view: the fit's state, marked while it needs the user, and the
 * button that fits. */
function addKineticsRibbon(tv: DG.TableView): void {
  const df = tv.dataFrame;
  const host = ViewHost.of(tv);
  const panel = host.build(() => {
    const now = signal(ribbonState(df));
    const ribbon = {df, refresh: () => {
      now.value = ribbonState(df);
      line.dataset.state = now.value.state;
    }};
    const needsUser = computed(() => ['failed', 'stale', 'needs-window'].includes(now.value.state));
    const line = statusLine(computed(() => needsUser.value ? now.value.summary : null),
      computed(() => now.value.summary));
    line.setAttribute('name', 'kinetics-state');
    ribbon.refresh();
    ribbons.add(ribbon);
    host.own(() => ribbons.delete(ribbon));

    const fit = button(computed(() => now.value.state === 'stale' ? 'Re-fit' : 'Fit Kinetics...'),
      () => state(df) === 'stale' ? void fitAndShow(df) : openFitDialog(df));
    fit.setAttribute('name', 'button-Fit-Kinetics');
    return divH([line, fit], {gap: 'm'});
  });
  tv.setRibbonPanels([...tv.getRibbonPanels(), [panel]], true);
}

/** Redraws every kinetics ribbon bound to `df`. */
export function refreshKineticsRibbons(df: DG.DataFrame): void {
  for (const ribbon of ribbons) {
    if (ribbon.df === df)
      ribbon.refresh();
  }
}
