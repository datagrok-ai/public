// Resolved like the outlier rules: the user's own, else the lab's package settings, else PMX Studio's defaults.
import * as grok from 'datagrok-api/grok';

import {_package} from '../package';
import {saveLabSetting} from './outlier-rules';

/** In the units the dialog shows: margin, speed, recovered and late in %, window in days. */
export interface PhaseSettings {margin: number, window: number, speed: number, recovered: number, late: number}

/** The validated method's (research-growth-phases, setting m20+twinF). */
export const DEFAULT_PHASES: PhaseSettings = {margin: 20, window: 5, speed: 50, recovered: 50, late: 33};

type Key = keyof PhaseSettings;
export const PHASE_KEYS: Key[] = ['margin', 'window', 'speed', 'recovered', 'late'];
export const PHASE_LIMITS: {[k in Key]: [number, number]} = {margin: [0, 80], window: [3, 14], speed: [10, 100],
  recovered: [10, 100], late: [10, 90]};
export const PHASE_CAPTIONS: {[k in Key]: string} = {
  margin: 'Smallest effect that counts (% smaller than control)',
  window: 'Window for the growth speed (days)',
  speed: 'Growing again: at least this % of the control\'s speed',
  recovered: '…and this % of the largest slowing recovered',
  late: 'Delayed: starts after this % of the study'};

/** Why the settings cannot be saved; null: they can (every value a whole number in its range). */
export function phasesProblem(s: PhaseSettings): string | null {
  const wrong = PHASE_KEYS.filter((k) => {
    const v = s[k];
    return !Number.isInteger(v) || v < PHASE_LIMITS[k][0] || v > PHASE_LIMITS[k][1];
  }).map((k) => `${PHASE_CAPTIONS[k].replace(/ \(.*\)$/, '')}: a whole number from ${PHASE_LIMITS[k][0]} to ` +
    `${PHASE_LIMITS[k][1]}`);
  return wrong.length ? `${wrong.join('; ')}.` : null;
}

/** Settings read from storage or a study, each missing value from the defaults; null: none, or not valid. */
export function parsePhases(x: unknown): PhaseSettings | null {
  let o: any = x;
  if (typeof x === 'string') {
    if (!x.trim())
      return null;
    try {
      o = JSON.parse(x);
    } catch {
      return null;
    }
  }
  if (!o || typeof o !== 'object')
    return null;
  const s = {...DEFAULT_PHASES};
  for (const k of PHASE_KEYS) {
    if (typeof o[k] === 'number')
      s[k] = o[k];
  }
  return phasesProblem(s) ? null : s;
}

type PhasesSource = 'study' | 'user' | 'lab' | 'default';
export interface PhasesInForce {settings: PhaseSettings, from: PhasesSource}

const SETTINGS = 'PmxStudio';
const KEY = 'growthPhases';

export const labPhases = (): PhaseSettings | null => parsePhases(_package.settings?.[KEY]);
export const userPhases = (): PhaseSettings | null => {
  try {
    return parsePhases(grok.userSettings.getValue(SETTINGS, KEY));
  } catch {
    return null; // (no platform: the tests' engine calls)
  }
};

/** The settings for every study without its own: the user's, else the lab's, else the defaults. */
export function phasesInForce(): PhasesInForce {
  const user = userPhases();
  if (user)
    return {settings: user, from: 'user'};
  let lab: PhaseSettings | null = null;
  try {
    lab = labPhases();
  } catch {}
  return lab ? {settings: lab, from: 'lab'} : {settings: DEFAULT_PHASES, from: 'default'};
}

/** Whose settings a study's phases are read with, as the forms' Growth phases line says it. */
export const PHASES_WHOSE: {[from in PhasesInForce['from']]: string} = {user: 'your settings',
  lab: 'the lab\'s settings', default: 'PMX Studio\'s settings', study: 'this study\'s settings'};

/** PHASES_WHOSE for `p`: a study's own settings equal to PMX Studio's defaults are said as those (QA 0.1.5 night r6:
 *  "this study's settings" after Reset the fields). */
export const phasesWhose = (p: PhasesInForce): string =>
  PHASES_WHOSE[p.from === 'study' && samePhases(p.settings, DEFAULT_PHASES) ? 'default' : p.from];

/** A study's own settings (its hidden input's JSON), else those it was saved read with (`read`, readPhases), else
 *  those in force. */
export const phasesFor = (own: string | null | undefined, read?: string | null): PhasesInForce => {
  const s = parsePhases(own);
  return s ? {settings: s, from: 'study'} : readPhases(read) ?? phasesInForce();
};

/** The settings a saved study was read with, kept with it (JSON {settings, from}) so a later change of the lab's or
 *  the user's does not read it otherwise when it is reopened (USER 11-30); null: none, or not such. */
export function readPhases(x: unknown): PhasesInForce | null {
  let o: unknown = x;
  try {
    o = typeof x === 'string' ? JSON.parse(x) : x;
  } catch {
    return null;
  }
  const r = o && typeof o === 'object' ? o as {settings?: unknown, from?: unknown} : {};
  const s = parsePhases(r.settings);
  return s && (r.from === 'user' || r.from === 'lab' || r.from === 'default') ? {settings: s, from: r.from} : null;
}

/** Whether two sets of settings read a study alike. */
export const samePhases = (a: PhaseSettings, b: PhaseSettings) => PHASE_KEYS.every((k) => a[k] === b[k]);

/** The user's own settings; null: back to the lab's. */
export function saveUserPhases(s: PhaseSettings | null): void {
  if (s)
    grok.userSettings.add(SETTINGS, KEY, JSON.stringify(s));
  else
    grok.userSettings.delete(SETTINGS, KEY);
  void grok.userSettings.flush();
}

export const saveLabPhases = (s: PhaseSettings) => saveLabSetting(KEY, JSON.stringify(s));

/** Crux stats.growth_phases's parameters (fractions; 33 % is the validated third). */
export const phaseParams = (s: PhaseSettings) => ({margin: s.margin / 100, window: s.window, speed: s.speed / 100,
  recovered: s.recovered / 100, late: s.late === 33 ? 1 / 3 : s.late / 100});

/** The settings as the analysis and the statistics file carry them, a column each, and whose they are. */
export const phaseSettingColumns = (p: PhasesInForce) => ({phase_margin_pct: p.settings.margin,
  phase_window_days: p.settings.window, phase_speed_pct: p.settings.speed,
  phase_recovered_pct: p.settings.recovered, phase_late_pct: p.settings.late, phase_settings_from: p.from});

/** The settings an analysis was read with (its table's columns); null: an analysis saved before 0.1.4. */
export function phasesOfAnalysis(get: (col: string) => unknown): PhasesInForce | null {
  const s = parsePhases({margin: get('phase_margin_pct'), window: get('phase_window_days'),
    speed: get('phase_speed_pct'), recovered: get('phase_recovered_pct'), late: get('phase_late_pct')});
  const from = get('phase_settings_from');
  return s && typeof from === 'string' && from in WHOSE ? {settings: s, from: from as PhasesSource} : null;
}

export const WHOSE:{[s in PhasesSource]: string} = {study: 'this study\'s', user: 'yours', lab: 'the lab\'s',
  default: 'PMX Studio\'s'};

/** Each setting in the protocol's words. */
const WORDS: {[k in Key]: (v: number) => string} = {
  margin: (v) => `at least ${v}% smaller`, window: (v) => `${v}-day windows`,
  speed: (v) => `at least ${v}% as fast`, recovered: (v) => `at least ${v}% of their largest slowing`,
  late: (v) => `after the first ${v}%`};

/** The settings that differ from the defaults, in words: "at least 30% smaller to start (default 20%)"; '' none. */
function changedWords(s: PhaseSettings): string {
  return PHASE_KEYS.filter((k) => s[k] !== DEFAULT_PHASES[k])
    .map((k) => `${WORDS[k](s[k])} (default ${DEFAULT_PHASES[k]}${k === 'window' ? '' : '%'})`).join(', ');
}

/** The panel's foot words for the settings: "settings: the lab's" / "settings: yours — 7-day windows (default 5)". */
export function settingsFoot(p: PhasesInForce): string {
  const changed = changedWords(p.settings);
  return `settings: ${WHOSE[p.from]}${changed ? ` — ${changed}` : ''}`;
}

/** What the speed was judged against, the control's, as the panel's foot and the protocol both say it, from what
 *  Crux used (`used`: its reference_used, the analysis's phase_reference) and the tumor model's name (null: none). */
export const phaseReferenceWords = (used: unknown, model: string | null): string =>
  // (Crux's "unused": no group's effect started, so nothing was judged: QA 0.1.4 PMX-7)
  used === 'unused' ? 'untreated tumors of the same size (not needed: no group\'s effect started)' :
    used === 'model' && model ? `the ${model} model's control growth at the same size` :
      used === 'fallback' && model ? `this study's control (its controls grow unlike the ${model} model)` :
        `this study's control at the same size${model ? '' : ' (no tumor model chosen)'}`;

/** The analysis protocol's Growth phases row. `reference`: phaseReferenceWords'; `level`: the bands' level in words,
 *  as the panel's foot says it. */
export function phasesProtocol(p: PhasesInForce, reference: string, level: string): string {
  const s = p.settings;
  const own = (k: Key, words: string) => s[k] === DEFAULT_PHASES[k] ? words : `${words} (${p.from === 'study' ?
    'this study only' : `${WHOSE[p.from]} setting`}; PMX Studio's default ${DEFAULT_PHASES[k]}` +
    `${k === 'window' ? ' days' : '%'})`;
  return 'When each treated group\'s effect starts and whether it lasts, against the control. The effect starts on ' +
    'the first day its tumors are clearly smaller than the control\'s (the band for the whole curve to the ' +
    `evaluation day, ${level}) and ` +
    `${own('margin', WORDS.margin(s.margin))}. Growth speed is read over ${own('window', WORDS.window(s.window))}; ` +
    `the effect is lost when the tumors grow ${own('speed', WORDS.speed(s.speed))} as ${reference}, having ` +
    `won back ${own('recovered', WORDS.recovered(s.recovered))}. Delayed: starting ` +
    `${own('late', WORDS.late(s.late))} of the follow-up. ` +
    (p.from === 'study' ? 'Set for this study only. ' : '') + 'Descriptive, supporting the primary comparison.';
}
