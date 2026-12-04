// Design: research-growth-phases UI-DESIGN.md; phase-settings.ts keeps the settings.
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {div, divH, divV, iconButton, NumberInput, signal, span} from '@datagrok-libraries/u2';
import type {FuncCallForm} from '@datagrok-libraries/u2/dg';

import {AnalysisFrames, EFFECT_COLORS, Phase, PHASE_WORDS, oneDecimal, phaseLook} from './analyze';
import {pctPerDay} from '../utils/format';
import {isFiniteNumber as ok} from '../engine/engine';
import {PanelFact, PanelSection, factList, hintLink, labSettingsDialog, preparing, swatch} from '../utils/ui';
import {canEditLabRules} from './outlier-rules';
import {analysisFieldsOf, setAnalysisOn} from '../data/study-file';
import {DEFAULT_PHASES, PHASE_CAPTIONS, PHASE_KEYS, PHASE_LIMITS, PhaseSettings, PhasesInForce, WHOSE, labPhases,
  parsePhases, phaseReferenceWords, phasesInForce, phasesOfAnalysis, phasesProblem, phasesWhose, samePhases,
  saveLabPhases, saveUserPhases, settingsFoot, userPhases}
  from './phase-settings';

/** What the panel shows: stats.growth_phases's rows against `against` (the control, or a treated arm). */
export interface PhaseData {
  against: string, control: string, colors: {[group: string]: string},
  phases: Phase[], days: {[k: string]: any}[], windows: {[k: string]: any}[], animals: {[k: string]: any}[],
  evaluationDay: number | null, settings: PhasesInForce,
  /** each group the test finds slower than the control, its p in words ("p = 0.033, Dunnett-Welch"); none: Monitor */
  slower?: {[group: string]: string},
  /** the tumor model's name (null: none chosen) and the end state's reference as Crux used it */
  model: string | null, referenceUsed: string | null,
  /** the bands' level in words ("99% CI, Bonferroni over 4 groups") */
  level: string,
  /** the study's follow-up in days (the empty line's "this study has 7") */
  span: number,
  /** Monitor: the last day measured; the labels are provisional ("So far, ...") */
  soFar?: number | null,
}

const day = (x: unknown) => ok(x) ? Math.round(x) : null;

/** A table's rows as objects (an empty cell as null). */
export const objectsOf = (df: DG.DataFrame | undefined): {[k: string]: any}[] => !df ? [] :
  Array.from({length: df.rowCount}, (_, i) => Object.fromEntries(df.columns.toList().map((c) =>
    [c.name, c.isNone(i) ? null : c.get(i)])));

/** The group the others are compared with, in the sentences. */
const refName = (d: Pick<PhaseData, 'against' | 'control'>) => d.against === d.control ? 'control' : d.against;

/** A group never clearly smaller than the reference whose strip shows it growing faster: 'all' (every window red),
 *  'some', else null. Read from the strip's own segments, so the bar, the chip and the sentence say one thing (QA
 *  0.1.5 night r6: a full red bar beside "No clear difference"). */
export function fasterThan(p: Phase, windows: {[k: string]: any}[], ref = 'control'): 'all' | 'some' | null {
  if (day(p.starts) !== null || p.label === 'too_few')
    return null;
  const looks = stripSegments(p, windows).filter((s) => s.w.phase !== 'too_few')
    .map((s) => phaseLook(s.w, ref).variant);
  return !looks.includes('error') ? null : looks.every((v) => v === 'error') ? 'all' : 'some';
}

/** The group's word on its chip and panel: the label's, or how it grows faster (fasterThan). */
export function phaseChipWord(p: Phase, faster: 'all' | 'some' | null, ref = 'control'): string {
  return faster === 'all' ? `Faster than ${ref === 'control' ? 'the control' : ref}` :
    faster === 'some' ? 'Faster at times' : PHASE_WORDS[p.label] ?? p.label;
}

/** How long an Unclear end held, to day `h`: held to the evaluation day, no cut is said ("too few animals after
 *  that" read as one when day 16 was the evaluation day, QA 0.1.5 night r7). */
export const heldWords = (h: number, evaluation?: number | null) => ok(evaluation) && h >= evaluation ?
  `held to day ${h}, the evaluation day` : `held at least to day ${h}`;

/** The one-sentence reading of a group's phases (UI-DESIGN §2); `faster`: fasterThan's; `evaluation`: the study's
 *  evaluation day. */
export function phaseSentence(p: Phase, ref = 'control', faster: 'all' | 'some' | null = null,
  evaluation: number | null = null, why: NoneWhy | null = null): string {
  if (faster)
    return `${faster === 'all' ? 'Growing' : 'At times growing'} faster than ${ref}; never clearly smaller.`;
  const [s, l, h] = [day(p.starts), day(p.lost), day(p.held_to)];
  switch (s === null && p.label !== 'too_few' ? 'none' : p.label) {
  case 'sustained': return `Slower than ${ref} from day ${s} to the end.`;
  case 'delayed': return `Slower than ${ref} only from day ${s}, late in the study.`;
  case 'transient': return `Slower than ${ref} from day ${s}; growing like ${ref} again` +
    (l === null ? '.' : ` from about day ${l}.`);
  case 'rebound': return `Shrank from day ${s}; growing like ${ref} again` +
    (l === null ? '.' : ` from about day ${l}.`);
  case 'unclear_end': return `Slower than ${ref} from day ${s}; ${heldWords((h ?? s)!, evaluation)}` +
    (ok(evaluation) && (h ?? s)! >= evaluation ? '.' : ', too few animals after that.');
  case 'too_few': return 'Fewer than 3 animals: too few to compare over time.';
  default: return noneSentence(ref, why);
  }
}

/** A group with no phase (no start, not too few), as phaseSentence reads it. */
const noPhase = (p: Phase) => day(p.starts) === null && p.label !== 'too_few';

/** Why a group has no phase, for its sentence: the margin, the most it was clearly smaller (its size band clear of
 *  0 on some day, short of the margin; null: never clearly smaller) and the test's slower (against the control). */
export interface NoneWhy {margin: number, upTo: number | null, slower: string | null}
export const noneWhy = (p: Phase, d: PhaseData): NoneWhy => {
  const clear = d.days.filter((r) => r.group === p.group && ok(r.smaller) && ok(r.lower) && r.lower > 0)
    .map((r) => r.smaller as number);
  return {margin: d.settings.settings.margin, upTo: clear.length ? Math.max(...clear) : null,
    slower: d.against === d.control ? d.slower?.[String(p.group)] ?? null : null};
};

/** No phase in words: never clearly smaller, or smaller but short of the margin, and the test's slower beside it
 *  (USER 12-02: "No clear difference" beside a p of 0.033 read as a contradiction). */
export function noneSentence(ref: string, why: NoneWhy | null): string {
  const by = why && why.margin > 0 ? ` by the ${why.margin}% that counts as an effect` : '';
  const lead = why?.slower ? `Slower than ${ref} over the whole study (${why.slower}), ` : '';
  if (ok(why?.upTo) && by) {
    const upTo = `(up to ${Math.max(1, Math.round(why!.upTo))}%)`;
    return lead ? `${lead}at times smaller ${upTo}, but never${by}.` :
      `Smaller than ${ref} at times ${upTo}, but never${by}.`;
  }
  return lead ? `${lead}but never clearly smaller${by} on any day.` : `Never clearly smaller than ${ref}.`;
}

/** Monitor's provisional reading: "So far, slower than control from day 3." A study under way has no "late in the
 *  study" yet (DIR-13: said of day 4). */
export const soFarWords = (sentence: string, soFar?: number | null) => ok(soFar) ?
  `So far, ${sentence[0].toLowerCase()}${sentence.slice(1).replace(', late in the study.', '.')}` : sentence;

/** What each label means, on the chip's hover. */
const CHIP_TIPS: {[label: string]: string} = {
  sustained: 'Still slower than control at the end, from early in the study.',
  delayed: 'Still slower at the end, but only from late in the study.',
  transient: 'Slower for a time, then growing like control tumors of the same size again.',
  rebound: 'The tumors shrank, then grew like control tumors of the same size again.',
  unclear_end: 'Smaller or slower for a time; too few animals late in the study to say how it ends.',
  none: 'Never clearly smaller or slower than control.',
  too_few: 'Fewer than 3 animals: too few to compare over time.'};

/** Why the result dot and the phases can differ for one group, on the chip's hover. */
export const PHASES_VS_DOT = 'The result dot tests the growth speed over the whole study; the phases ask when the ' +
  'tumors are clearly smaller, so the two can differ.';

/** The folded panel's line: the finding, without opening it. */
export function phasesSummary(phases: Phase[]): string {
  const lost = phases.filter((p) => p.label === 'transient' || p.label === 'rebound');
  if (lost.length === 1)
    return `${lost[0].group} lost its effect` + (day(lost[0].lost) === null ? '' : ` about day ${day(lost[0].lost)}`);
  if (lost.length > 1)
    return `${lost.length} groups lost their effect`;
  const unclear = phases.find((p) => p.label === 'unclear_end');
  if (unclear)
    return `${unclear.group}: held at least to day ${day(unclear.held_to) ?? day(unclear.starts)}`;
  if (phases.some((p) => p.label === 'sustained' || p.label === 'delayed'))
    return 'every effect held to the end';
  return phases.length ? 'no group clearly differs from the control over time' : '';
}

/** The Result cell's quiet second line for a Transient or Rebound group: "Effect lost ~day 12", its reading on hover;
 *  a click goes to the Growth phases panel. */
export function lostLink(lost: number, reading: string, go: () => void): HTMLElement {
  const a = hintLink(`Effect lost ~day ${lost}`, (e) => {
    e.stopPropagation(); // (not the row's click too, which opens the context panel)
    go();
  });
  ui.tooltip.bind(a, reading);
  return a;
}

// ---- the phase strip

/** Each window phase in words (the hover, the table); its colour is phaseLook's, the result dot's. */
const PHASE_STYLE: {[phase: string]: {words: (ref: string) => string}} = {
  slower: {words: (r) => `growing slower than ${r}`},
  shrinking: {words: () => 'shrinking'},
  held: {words: (r) => `the effect holds; this window alone is not clearly smaller than ${r}`},
  lost: {words: (r) => `growing like ${r} again`},
  faster: {words: (r) => `growing faster than ${r}`},
  none: {words: (r) => `not clearly smaller than ${r}`},
  too_few: {words: () => 'too few animals'},
};
/** The legend's order: the slowing grades strongest first, then like, faster, too few. */
const legendRank = (l: {variant: string, opacity: number, word: string}) => l.word === 'Too few animals' ? 9 :
  l.variant === 'success' ? 2 - l.opacity : l.variant === 'error' ? 4 : 3;
/** A window's fill, as phaseLook's (too few animals hatched). */
const fillOf = (w: {[k: string]: any}, ref: string) => {
  if (w.phase === 'too_few')
    return 'fill: url(#pmx-phase-hatch)';
  const l = phaseLook(w, ref);
  return `fill: ${EFFECT_COLORS[l.variant]}; fill-opacity: ${l.opacity}`;
};
const SVG = 'http://www.w3.org/2000/svg';
const svg = <K extends keyof SVGElementTagNameMap>(tag: K, attrs: {[k: string]: string | number}) => {
  const e = document.createElementNS(SVG, tag);
  Object.entries(attrs).forEach(([k, v]) => e.setAttribute(k, String(v)));
  return e;
};
const titled = <E extends SVGElement>(e: E, text: string): E => {
  e.append(svg('title', {}));
  e.lastElementChild!.textContent = text;
  return e;
};
const perDay = (x: unknown) => ok(x) ? oneDecimal(pctPerDay(x)) : '—';

/** A window's hover: "Days 3–9: growing slower than control; growth −8.1%/day against control (−11.0 to −5.2)."
 *  The phase is read on size and speed together, the numbers are the speed alone: both named, so a window "not
 *  clearly smaller" beside a speed interval clear of 0 says what each is (QA 0.1.4 CHAOS-2). */
export function windowTip(w: {[k: string]: any}, group: string, ref: string): string {
  const days = `Days ${day(w.from)}–${day(w.to)}`;
  if (w.phase === 'too_few')
    return `${days}: fewer than 3 animals in ${group} or ${ref === 'control' ? 'the control' : ref}.`;
  const speed = `; growth ${perDay(w.speed_diff)}%/day against ${ref} (${perDay(w.lower)} to ${perDay(w.upper)}).`;
  // (not "like the control": its own interval may say slower; before the onset it only does not count yet, QA 0.1.5
  // night r1)
  if (ok(w.onset))
    return `${days}: before the effect starts on day ${Math.round(w.onset)}, the first day the tumors are clearly ` +
      `smaller than ${ref === 'control' ? 'the control' : ref}${speed}`;
  const words = (PHASE_STYLE[w.phase] ?? PHASE_STYLE.none).words(ref);
  const look = phaseLook(w, ref);
  const graded = look.tgi === null ? '' :
    `${look.word} (growing ${Math.round(look.tgi)}% slower than ${ref === 'control' ? 'the control' : ref} here), `;
  return `${days}: ${graded}${words}${w.phase === 'none' || !PHASE_STYLE[w.phase] ? ' yet' : ''}${speed}`;
}

/** A group's strip segments, each window from the midpoints between the windows' centres, as its line reads them: a
 *  slowing is graded only from the onset (`starts`); before it, or with none, the group grows like the reference and
 *  that part is a 'none' window with its `onset` (QA 0.1.5 V1-3: graded from day 0 under "from day 4"). From the
 *  onset to the end the line states (the loss, "held to", else the end), a window not clearly smaller on its own is
 *  'held', drawn as the effect: the windows overlap, and a later grey one hid "held to day 16" (QA 0.1.5 night r1). */
export function stripSegments(p: Pick<Phase, 'starts'> & Partial<Phase>, windows: {[k: string]: any}[]):
  {a: number, b: number, w: {[k: string]: any}}[] {
  const starts = p.starts;
  const lost = p.label === 'transient' || p.label === 'rebound';
  const stop = lost ? p.lost : p.held_to;
  const end = !lost && p.label !== 'unclear_end' ? Infinity : ok(stop) ? stop : -Infinity;
  const centres = windows.map((w) => (w.from + w.to) / 2);
  // a grey window before the onset says so, as a slowing there does ("not clearly smaller … yet" before day 9, QA
  // 0.1.5 night r2)
  const before = (w: {[k: string]: any}) => ({...w, onset: starts, to: Math.min(w.to, starts!)});
  return windows.flatMap((w, i) => {
    const a = i === 0 ? w.from : (centres[i - 1] + centres[i]) / 2;
    const b = i === windows.length - 1 ? w.to : (centres[i] + centres[i + 1]) / 2;
    if (w.phase === 'none' && ok(starts) && Math.max(a, starts) < Math.min(b, end)) {
      const [ha, hb] = [Math.max(a, starts), Math.min(b, end)];
      return [{a, b: ha, w: before(w)}, {a: ha, b: hb, w: {...w, phase: 'held'}}, {a: hb, b, w}]
        .filter((s) => s.b > s.a);
    }
    if (w.phase === 'none' && ok(starts) && b <= starts)
      return [{a, b, w: before(w)}];
    if (w.phase !== 'slower' && w.phase !== 'shrinking' || ok(starts) && a >= starts)
      return [{a, b, w}];
    // (its hover's days end at the onset, as the grey does)
    const like = {...w, phase: 'none', onset: ok(starts) ? starts : null,
      to: ok(starts) ? Math.min(w.to, starts) : w.to};
    return !ok(starts) || b <= starts ? [{a, b, w: like}] : [{a, b: starts, w: like}, {a: starts, b, w}];
  });
}

/** One group's strip: its segments (stripSegments), the onset and loss ticks and the evaluation day, on the panel's
 *  shared day scale [x0, x1]. */
function strip(p: Phase, windows: {[k: string]: any}[], at: (d: number) => number, tips: {onset?: string,
  loss?: string}, evaluation: number | null, group: string, ref: string): HTMLElement {
  const box = div([], 'pmx-phase-strip');
  Object.assign(box.style, {position: 'relative', height: '44px'});
  const s = svg('svg', {width: '100%', height: 30, viewBox: '0 0 1000 30', preserveAspectRatio: 'none'});
  Object.assign(s.style, {position: 'absolute', top: '14px', left: '0', overflow: 'visible'});
  const defs = svg('defs', {});
  const hatch = svg('pattern', {id: 'pmx-phase-hatch', width: 6, height: 6, patternUnits: 'userSpaceOnUse',
    patternTransform: 'rotate(45)'});
  hatch.append(svg('rect', {width: 6, height: 6, fill: '#f3f4f6'}), svg('line', {'x1': 0, 'y1': 0, 'x2': 0, 'y2': 6,
    'stroke': '#c4cad1', 'stroke-width': 2}));
  defs.append(hatch);
  s.append(defs);
  stripSegments(p, windows).forEach(({a, b, w}) => {
    const [xa, xb] = [10 * at(a), 10 * at(b)];
    s.append(titled(svg('rect', {x: xa + 0.5, y: 0, width: Math.max(xb - xa - 1, 1), height: 30,
      style: fillOf(w, ref)}), windowTip(w, group, ref)));
  });
  if (ok(evaluation)) {
    s.append(titled(svg('line', {'x1': 10 * at(evaluation), 'x2': 10 * at(evaluation), 'y1': -4, 'y2': 34,
      'stroke': '#9aa5b1', 'stroke-dasharray': '3 3', 'vector-effect': 'non-scaling-stroke'}),
    `Evaluation, day ${evaluation}`));
  }
  box.append(s);
  const tick = (d: number, tip: string) => {
    s.append(titled(svg('line', {'x1': 10 * at(d), 'x2': 10 * at(d), 'y1': -3, 'y2': 33, 'stroke': '#2b3540',
      'stroke-width': 1.5, 'vector-effect': 'non-scaling-stroke'}), tip));
    const label = span(`day ${Math.round(d)}`, 'pmx-phase-tick');
    Object.assign(label.style, {position: 'absolute', top: '0', left: `${at(d)}%`, transform: 'translateX(-50%)',
      fontSize: '10px', lineHeight: '12px', color: 'var(--dg-text-color, #2b3540)', whiteSpace: 'nowrap'});
    ui.tooltip.bind(label, tip);
    box.append(label);
  };
  if (ok(p.starts) && tips.onset)
    tick(p.starts, tips.onset);
  if (ok(p.lost) && tips.loss && (p.label === 'transient' || p.label === 'rebound'))
    tick(p.lost, tips.loss);
  return box;
}

/** A small curve with its band: `points` x (day), y and its band lo..hi; dotted lines at `refs` (y), solid at 0,
 *  vertical lines at `marks` (x). */
function miniCurve(points: {x: number, y: number, lo: number, hi: number}[], o: {width: number,
  height: number, x0: number, x1: number, y0: number, y1: number, color: string, refs?: number[], marks?: number[],
  tip: (p: {x: number, y: number, lo: number, hi: number}) => string}): SVGSVGElement {
  const {width: w, height: h} = o;
  const xAt = (x: number) => (x - o.x0) / Math.max(o.x1 - o.x0, 1e-9) * w;
  const yAt = (y: number) => h - (Math.min(Math.max(y, o.y0), o.y1) - o.y0) / (o.y1 - o.y0) * h;
  const s = svg('svg', {width: w, height: h, viewBox: `0 0 ${w} ${h}`});
  s.style.overflow = 'visible';
  const ps = points.filter((p) => [p.x, p.y, p.lo, p.hi].every(Number.isFinite));
  s.append(svg('line', {x1: 0, x2: w, y1: yAt(0), y2: yAt(0), stroke: '#9aa5b1'}));
  for (const r of o.refs ?? []) {
    s.append(svg('line', {'x1': 0, 'x2': w, 'y1': yAt(r), 'y2': yAt(r), 'stroke': '#9aa5b1',
      'stroke-dasharray': '2 3'}));
  }
  for (const m of o.marks ?? [])
    s.append(svg('line', {'x1': xAt(m), 'x2': xAt(m), 'y1': 0, 'y2': h, 'stroke': '#2b3540', 'stroke-width': 1}));
  if (ps.length) {
    const band = [...ps.map((p) => `${xAt(p.x)},${yAt(p.hi)}`),
      ...[...ps].reverse().map((p) => `${xAt(p.x)},${yAt(p.lo)}`)];
    s.append(svg('polygon', {'points': band.join(' '), 'fill': o.color, 'fill-opacity': 0.2}));
    s.append(svg('polyline', {'points': ps.map((p) => `${xAt(p.x)},${yAt(p.y)}`).join(' '), 'fill': 'none',
      'stroke': o.color, 'stroke-width': 1.6}));
    for (const p of ps)
      s.append(titled(svg('circle', {cx: xAt(p.x), cy: yAt(p.y), r: 4, fill: 'transparent'}), o.tip(p)));
  }
  return s;
}

/** "16% smaller", a negative one "23% larger" (QA 0.1.4 verify2 V2-7: "-2% smaller"). */
const sizeWords = (x: number) => `${Math.abs(x)}% ${x < 0 ? 'larger' : 'smaller'}`;
/** A size curve point's hover, as effectWords says a twin's range: "Day 2: 2% larger than control (23% larger to 16%
 *  smaller)", "Day 9: 46% smaller than control (31 to 58% smaller)". */
export const sizeTip = (ref: string) => (p: {x: number, y: number, lo: number, hi: number}) => {
  const [y, lo, hi] = [p.y, p.lo, p.hi].map(Math.round);
  const range = lo >= 0 ? `${lo} to ${hi}% smaller` : hi < 0 ? `${-hi} to ${-lo}% larger` :
    `${sizeWords(lo)} to ${sizeWords(hi)}`;
  return `Day ${p.x}: ${sizeWords(y)} than ${ref} (${range}).`;
};

/** A group's size curve points (phase_days rows). */
const sizePoints = (days: {[k: string]: any}[], group: string) => days.filter((r) => r.group === group &&
  ok(r.smaller)).map((r) => ({x: r.day as number, y: r.smaller as number, lo: r.lower as number,
  hi: r.upper as number}));

/** The onset tick's hover: "Starts on day 3: 46% smaller than control (band 31 to 58%), at least the 20% the
 *  settings ask." */
function onsetTip(p: Phase, d: PhaseData): string | undefined {
  if (!ok(p.starts))
    return undefined;
  const r = d.days.find((x) => x.group === p.group && Math.round(x.day) === Math.round(p.starts!));
  const ref = refName(d);
  return `Starts on day ${Math.round(p.starts)}` + (r && ok(r.smaller) ? `: ${Math.round(r.smaller)}% smaller than ` +
    `${ref} (band ${Math.round(r.lower)} to ${Math.round(r.upper)}%)` : '') +
    `, at least the ${d.settings.settings.margin}% the settings ask.`;
}

/** The loss tick's hover: from when it grows like the reference's tumors of the same size, and the slowing it had. */
function lossTip(p: Phase, d: PhaseData): string | undefined {
  if (!ok(p.lost))
    return undefined;
  const own = d.windows.filter((w) => w.group === p.group && ok(w.speed_diff));
  const most = own.length ? Math.max(...own.map((w) => -pctPerDay(w.speed_diff))) : NaN;
  return `Lost from about day ${Math.round(p.lost)}: growing at least ${d.settings.settings.speed}% as fast as ` +
    `${refName(d)} tumors of the same size again` + (most > 0 ? `, after slowing by up to ${oneDecimal(most)}%/day` :
    '') + '.';
}

const regrewText = (p: Phase) => ok(p.animals_with_twin) && p.animals_with_twin > 0 && ok(p.animals_regrew) ?
  `${p.animals_regrew} of ${p.animals_with_twin} animals regrew` : null;

/** The label's chip; `soFar` (Monitor): outlined, provisional. */
function chip(p: Phase, soFar: number | null | undefined, faster: 'all' | 'some' | null, ref: string,
  margin: number): HTMLElement {
  const c = span(phaseChipWord(p, faster, ref), `pmx-phase-chip${ok(soFar) ? ' is-so-far' : ''}`);
  Object.assign(c.style, {display: 'inline-block', padding: '0 8px', borderRadius: '10px', fontSize: '11.5px',
    lineHeight: '18px', background: ok(soFar) ? 'transparent' : '#eef1f4', border: '1px solid #c4cad1'});
  // (a green dot beside a grey bar is two tests, not a contradiction: said once, QA 0.1.5 night r1)
  const tip = faster ? `Never clearly smaller than ${ref}; growing faster than it ${faster === 'all' ? 'throughout' :
    'in some windows'} (the red on the bar).` : p.label === 'none' && margin > 0 ? `Never clearly smaller than ` +
    `${ref} by at least ${margin}%, the smallest effect that counts (set in Growth phase settings).` :
    CHIP_TIPS[p.label] ?? '';
  ui.tooltip.bind(c, `${ok(soFar) ? `So far, to day ${soFar}: ` : ''}${tip} ${PHASES_VS_DOT}`);
  return c;
}

/** What the panel's rows do on a click: the group's context panel, its animals that regrew; the settings dialog
 *  (none: the foot offers no change, as in Monitor). */
interface PhaseActions {group?: (group: string) => void, regrew?: (group: string) => void,
  settings?: () => void}

/** The Growth phases panel's content for `d` (null: nothing to show). */
export function phasesContent(d: PhaseData | null, act: PhaseActions): HTMLElement[] {
  if (!d)
    return [];
  const ref = refName(d);
  const w = d.settings.settings.window;
  const treated = d.phases;
  if (!treated.length || !d.days.length) {
    const line = div([], 'pmx-empty-chart');
    line.innerHTML = `<b>No growth phases.</b> They need measurements over at least ${2 * w} days (two ${w}-day ` +
      `windows); this study has ${Math.max(0, Math.round(d.span))}.`;
    return [line];
  }
  const all = d.days.map((r) => r.day as number);
  const [x0, x1] = [Math.min(...all), Math.max(...all)];
  const at = (x: number) => 100 * (x - x0) / Math.max(x1 - x0, 1e-9);
  // each group's windows by day; one legend entry per look the strips show, in the dot's words, the cut-offs on hover
  const ownOf = (g: string) => d.windows.filter((x) => x.group === g).sort((a, b) => a.from - b.from);
  const shown = treated.flatMap((p) => stripSegments(p, ownOf(String(p.group))).map((s) => s.w));
  const looks = [...new Map(shown.map((x) => phaseLook(x, ref)).map((l) => [l.word, l])).values()]
    .sort((a, b) => legendRank(a) - legendRank(b));
  const legend = divH(looks.map((l) => {
    const mark = span('');
    const few = l.word === 'Too few animals';
    Object.assign(mark.style, {display: 'inline-block', width: '10px', height: '10px', marginRight: '4px',
      verticalAlign: 'middle', background: few ? '#f3f4f6' : EFFECT_COLORS[l.variant], opacity: String(l.opacity),
      border: few ? '1px dashed #c4cad1' : 'none'});
    const item = span('');
    item.append(mark, l.word);
    // ("TGI" kept for the volume change: a window's is its growth speed, said in words, USER 12-02)
    if (l.tgi !== null) {
      ui.tooltip.bind(item, `Strong ≥ 60% · Moderate 30–60% · Slight < 30%: how much slower each window grows ` +
        `than ${ref}; the result dot grades the TGI (the volume change) on the evaluation day the same way.`);
    }
    return item;
  }), 'pmx-phase-legend');
  Object.assign(legend.style, {gap: '12px', flexWrap: 'wrap', fontSize: '11.5px',
    color: 'var(--dg-text-color-muted, #68727f)'});
  const grid = div([], 'pmx-phase-rows');
  Object.assign(grid.style, {display: 'grid', gridTemplateColumns: 'minmax(80px, 18%) 1fr 120px',
    columnGap: '16px', rowGap: '14px', alignItems: 'start'});
  const head = (t: string) => {
    const h = span(t);
    Object.assign(h.style, {fontSize: '11.5px', color: 'var(--dg-text-color-muted, #68727f)'});
    return h;
  };
  grid.append(span(''), span(''), head(`% smaller than ${ref}`));
  const rows: HTMLElement[] = [];
  for (const p of treated) {
    const g = String(p.group);
    const color = d.colors[g] ?? '#9aa5b1';
    const own = ownOf(g);
    const faster = fasterThan(p, own, ref);
    const sentence = soFarWords(phaseSentence(p, ref, faster, d.evaluationDay, noneWhy(p, d)), d.soFar);
    const name = swatch(g, color);
    const few = p.label === 'too_few';
    const regrew = regrewText(p);
    const regrewEl = regrew && act.regrew ? hintLink(regrew, (e) => {
      e.stopPropagation();
      act.regrew!(g);
    }, 'Animals that grew again at least ' + `${d.settings.settings.speed}% as fast as their untreated twin after ` +
      'slowing or shrinking. Each animal against its twin is under Each animal.') : null;
    const reading = span(sentence);
    // no phase for want of the margin: the settings beside it (USER 12-02)
    if (act.settings && !faster && noPhase(p) && d.settings.settings.margin > 0) {
      reading.append(' ', hintLink('Growth phase settings', (e) => {
        e.stopPropagation();
        act.settings!();
      }, `The smallest effect that counts is ${d.settings.settings.margin}%`));
    }
    Object.assign(reading.style, {fontSize: '12px', color: 'var(--dg-text-color-muted, #68727f)'});
    const middle = divV([...few ? [] : [strip(p, own, at, {onset: onsetTip(p, d), loss: lossTip(p, d)},
      d.evaluationDay, g, ref)], divH([chip(p, d.soFar, faster, ref, d.settings.settings.margin),
      ...regrewEl ? [regrewEl] : []]), reading]);
    Object.assign((middle.children[few ? 0 : 1] as HTMLElement).style, {gap: '8px', alignItems: 'center'});
    middle.style.gap = '4px';
    const curve = few ? span('') : miniCurve(sizePoints(d.days, g), {width: 110, height: 64, x0, x1, y0: -40,
      y1: 100, color, refs: d.settings.settings.margin > 0 ? [d.settings.settings.margin] : [],
      tip: sizeTip(ref)}) as unknown as HTMLElement;
    // the whole row is one stop: its label says what it shows, Enter opens the group
    const row = [name, middle, curve];
    for (const el of row) {
      if (act.group) {
        el.style.cursor = 'pointer';
        el.addEventListener('click', () => act.group!(g));
      }
    }
    name.tabIndex = 0;
    name.setAttribute('role', act.group ? 'button' : 'group');
    name.setAttribute('aria-label', `${g}: ${phaseChipWord(p, faster, ref)}. ${sentence}`);
    name.classList.add('pmx-phase-row');
    name.addEventListener('keydown', (e) => {
      if ((e.key === 'Enter' || e.key === ' ') && act.group) {
        e.preventDefault();
        act.group(g);
      } else if (e.key === 'ArrowDown' || e.key === 'ArrowUp') {
        e.preventDefault();
        rows[rows.indexOf(name) + (e.key === 'ArrowDown' ? 1 : -1)]?.focus();
      }
    });
    rows.push(name);
    grid.append(...row);
  }
  // one day axis under the last row: the measurement days
  const axis = div([], 'pmx-phase-axis');
  Object.assign(axis.style, {position: 'relative', height: '28px', gridColumn: '2'});
  for (const t of [...new Set(all)].sort((a, b) => a - b)) {
    const l = span(String(t));
    Object.assign(l.style, {position: 'absolute', left: `${at(t)}%`, transform: 'translateX(-50%)', fontSize: '10px',
      color: 'var(--dg-text-color-muted, #68727f)'});
    axis.append(l);
  }
  const title = span('Day after randomization');
  Object.assign(title.style, {position: 'absolute', top: '14px', left: '50%', transform: 'translateX(-50%)',
    fontSize: '11px', color: 'var(--dg-text-color-muted, #68727f)'});
  axis.append(title);
  grid.append(span(''), axis, span(''));
  // the foot: the bands, the reference, the settings
  const reference = d.against !== d.control ? `${d.against} at the same size` :
    phaseReferenceWords(d.referenceUsed, d.model);
  // (read to the evaluation day, as the tests: growthPhases' cut)
  const to = !ok(d.soFar) && ok(d.evaluationDay) ? ` to day ${d.evaluationDay}, the evaluation day` : '';
  const foot = span(`Bands for the whole curve${to}, ${d.level} · speed judged against ${reference}` +
    `${d.against !== d.control ? ` · against ${d.against}` : ''} · ${settingsFoot(d.settings)}` +
    (ok(d.soFar) ? ' · a description, not a planned review' : ''));
  if (act.settings)
    // (the separator goes with the link on paper: QA 0.1.4 PMX-11)
    foot.append(span(' · ', 'pmx-noprint'), hintLink('change', () => act.settings!(), 'Growth phase settings'));

  Object.assign(foot.style, {fontSize: '11.5px', color: 'var(--dg-text-color-muted, #68727f)'});
  return [legend, grid, foot];
}

/** The group's context panel section: its verdict, facts and two curves (UI-DESIGN §1). */
export function phaseSection(p: Phase | undefined, d: PhaseData | null, settings?: () => void):
  PanelSection | null {
  if (!p || !d)
    return null;
  const [s, l, h] = [day(p.starts), day(p.lost), day(p.held_to)];
  const label = s === null && p.label !== 'too_few' ? 'none' : p.label;
  const verdict: {[k: string]: [string, 'ok' | 'warn' | 'neutral']} = {
    transient: [`Transient: effect lost from about day ${l}`, 'warn'],
    sustained: ['Sustained: slower to the end', 'ok'],
    delayed: [`Delayed: slower from day ${s}`, 'ok'],
    rebound: [`Rebound: shrank, then regrew from about day ${l}`, 'warn'],
    unclear_end: [`Unclear end: ${heldWords((h ?? s)!, d.evaluationDay)}`, 'neutral'],
    none: ['No clear difference over time', 'neutral'],
    too_few: ['Too few animals to compare over time', 'neutral']};
  // (a group growing faster says so, as its strip and chip do: QA 0.1.5 night r6)
  const faster = fasterThan(p, d.windows.filter((w) => w.group === p.group).sort((a, b) => a.from - b.from),
    refName(d));
  const [text, tone] = faster ? [`${phaseChipWord(p, faster, refName(d))}: never clearly smaller`,
    'neutral' as const] : verdict[label] ?? verdict.none;
  const facts: PanelFact[] = [
    ...s !== null ? [{label: 'Starts', value: `Day ${s}`}] : [],
    ...l !== null && (label === 'transient' || label === 'rebound') ? [{label: 'Lost', value: `About day ${l}`}] : [],
    ...h !== null && label === 'unclear_end' ? [{label: 'Held to', value: `Day ${h}`}] : [],
    // (a group never smaller than its comparator: no line, not "Largest -6% smaller", QA 0.1.5 night r7)
    ...ok(p.largest_pct) && p.largest_pct > 0 && label !== 'too_few' ?
      [{label: 'Largest', value: `${Math.round(p.largest_pct)}% smaller` +
      (ok(p.largest_day) ? ` (day ${Math.round(p.largest_day)})` : '')}] : [],
    ...ok(p.end_pct) ? [{label: 'At the end', value: `${Math.abs(Math.round(p.end_pct))}% ` +
      `${p.end_pct >= 0 ? 'smaller' : 'larger'}`}] : [],
    ...regrewText(p) ? [{label: 'Animals', value: `${p.animals_regrew} of ${p.animals_with_twin} regrew against ` +
      'their twin'}] : []];
  const color = d.colors[String(p.group)] ?? '#9aa5b1';
  const all = d.days.map((r) => r.day as number);
  const [x0, x1] = all.length ? [Math.min(...all), Math.max(...all)] : [0, 1];
  const marks = [p.starts, label === 'transient' || label === 'rebound' ? p.lost : null].filter(ok);
  const ref = refName(d);
  const size = miniCurve(sizePoints(d.days, String(p.group)), {width: 260, height: 90, x0, x1, y0: -40, y1: 100,
    color, refs: d.settings.settings.margin > 0 ? [d.settings.settings.margin] : [], marks, tip: sizeTip(ref)});
  const speedPts = d.windows.filter((w) => w.group === p.group && ok(w.speed_diff)).map((w) => ({x: (w.from + w.to) / 2,
    y: pctPerDay(w.speed_diff), lo: pctPerDay(w.lower), hi: pctPerDay(w.upper)}));
  const ys = speedPts.flatMap((q) => [q.lo, q.hi]).filter(Number.isFinite);
  const speed = miniCurve(speedPts, {width: 260, height: 90, x0, x1, y0: Math.min(-5, ...ys), y1: Math.max(5, ...ys),
    color, marks, tip: (q) => `Days around ${Math.round(q.x)}: ${oneDecimal(q.y)}%/day against ${ref} ` +
      `(${oneDecimal(q.lo)} to ${oneDecimal(q.hi)}).`});
  // the panel's width, not a fixed 260 px cut in a narrow panel (QA 0.1.5 V1-1): scaled by their viewBox
  for (const c of [size, speed])
    Object.assign(c.style, {width: '100%', height: 'auto'});
  const caption = (t: string) => {
    const c = span(t);
    Object.assign(c.style, {fontSize: '11.5px', color: 'var(--dg-text-color-muted, #68727f)'});
    return c;
  };
  // no phase: why, in words, and the settings that set the margin (USER 12-02)
  const why = label === 'none' && !faster ? caption(soFarWords(noneSentence(ref, noneWhy(p, d)), d.soFar)) : null;
  if (why && settings && d.settings.settings.margin > 0) {
    why.append(' ', hintLink('Growth phase settings', () => settings(),
      `The smallest effect that counts is ${d.settings.settings.margin}%`));
  }
  return {title: 'Growth phases', open: true, summary: faster ? phaseChipWord(p, faster, ref) : PHASE_WORDS[label],
    content: () => divV([
    div([span(text)], `pmx-object-verdict pmx-${tone}`), ...why ? [why] : [], factList(facts),
    ...label === 'too_few' ? [] : [caption(`Smaller than ${ref} (%)`), size as unknown as HTMLElement,
      caption(`Growth vs ${ref}, %/day (${d.settings.settings.window}-day windows)`), speed as unknown as HTMLElement,
      caption('Day after randomization')]])};
}

/** A treated animal against its twin over time (animal_phases's class), as its panel's Over time fact; `vsGroup`
 *  (animalVsGroup and sameInGroup): the muted second line, how it sits against its group; `smaller`: clearly
 *  smaller than its twin on the evaluation day (the Responder test, its 90% range above 0): then no window run is
 *  not "no change" (QA 0.1.4 PMX-3; the class itself is kept). */
export function overTimeFact(a: {[k: string]: any} | undefined, settings: PhasesInForce | null,
  vsGroup: {words: string, same: string | null} | null = null, smaller = false): PanelFact | null {
  if (!a)
    return null;
  const [sf, rf] = [day(a.slower_from), day(a.regrew_from)];
  const words: {[c: string]: string} = {kept_slower: 'Kept slower than its twin', shrank_held: 'Shrank and held',
    regrew: sf !== null && rf !== null ? `Slower from day ${sf}, regrew from day ${rf}` : 'Regrew against its twin',
    never_slower: smaller ? 'Smaller than its twin, but no stretch of the study clearly slower on its own' :
      'No clear change against its twin', too_short: 'Too short to tell'};
  const text = words[a.class] ?? 'Too short to tell';
  const tip = `Against its twin's growth at the same size (slower: growing slower than 95% of its twin's simulated ` +
    'tumors, in more than one window running; no clear change does not mean no effect), in ' +
    `${settings?.settings.window ?? DEFAULT_PHASES.window}-day windows (${WHOSE[settings?.from ?? 'default']} ` +
    'settings).';
  if (!vsGroup)
    return {label: 'Over time', value: text, tip};
  const muted = div([span(vsGroup.words + (vsGroup.same ? ` · ${vsGroup.same}` : ''))]);
  Object.assign(muted.style, {fontSize: '11.5px', color: 'var(--dg-text-color-muted, #68727f)'});
  return {label: 'Over time', value: divV([span(text), muted]), tip: `${tip} Its group: the group's growth phases ` +
    'against control; later or earlier when its day and the group\'s are 2 windows or more apart. One animal\'s ' +
    'phases are noisier than its group\'s: read them as a hint.'};
}

/** A treated animal (animal_phases's row) against its group's phases (`group`, against the control): the panel's
 *  second line and the Animals table's short word (`kind`); null: too short, too few or no group read. Its day is
 *  "later" or "earlier" when 2 windows or more from the group's. `smaller`: as overTimeFact's; the kind stays. */
export function animalVsGroup(a: {[k: string]: any} | undefined, group: Phase | undefined | null,
  windowDays: number, smaller = false): {words: string, kind: string} | null {
  if (!a?.class || !group || a.class === 'too_short' || group.label === 'too_few')
    return null;
  const [sf, rf, ys, yl] = [day(a.slower_from), day(a.regrew_from), day(group.starts), day(group.lost)];
  const label = ys === null ? 'none' : group.label;
  const held = a.class === 'kept_slower' || a.class === 'shrank_held';
  // (not the Result's "no clear effect": these are the phases over time, QA 0.1.4 PMX-3)
  if (a.class === 'never_slower') {
    return label === 'none' ? {words: smaller ? 'Its group: no stretch clearly slower either' :
      'Like its group: no stretch clearly slower', kind: 'followed'} :
      {words: smaller ? `Its group clearly smaller from day ${ys}` : 'No clear slowing seen, while its group slowed',
        kind: 'unclear'};
  }
  if (label === 'none') {
    return {words: held ? 'Slower than its twin, unlike its group' : 'Slowed for a time, unlike its group',
      kind: 'unlike group'};
  }
  if (label === 'transient' || label === 'rebound') {
    if (held)
      return {words: `Held while its group regrew${yl === null ? '' : ` (from about day ${yl})`}`, kind: 'held'};
    const days = [rf === null ? '' : `about day ${rf}`, yl === null ? '' : `the group about day ${yl}`]
      .filter((x) => x).join('; ');
    return {words: `Regrew like its group${days ? ` (${days})` : ''}`, kind: 'regrew'};
  }
  // sustained, delayed, unclear_end
  if (!held)
    return {words: `Regrew${rf === null ? '' : ` from about day ${rf}`} while its group held`, kind: 'regrew'};
  if (sf === null)
    return {words: 'Followed its group', kind: 'followed'};
  const gap = sf - ys!;
  if (Math.abs(gap) >= 2 * windowDays) {
    const side = gap > 0 ? 'later' : 'earlier';
    return {words: `Responded ${side} than its group (day ${sf} vs day ${ys})`, kind: side};
  }
  return {words: `Followed its group (from about day ${sf}; the group from day ${ys})`, kind: 'followed'};
}

/** "k of N in its group did the same" (the same kind against the group), N its animals with a twin class; null below
 *  3 of them. */
export function sameInGroup(kind: string, peers: {[k: string]: any}[], group: Phase | undefined | null,
  windowDays: number): string | null {
  const kinds = peers.filter((p) => p.class && p.class !== 'too_short')
    .map((p) => animalVsGroup(p, group, windowDays)?.kind);
  return kinds.length < 3 ? null : `${kinds.filter((k) => k === kind).length} of ${kinds.length} in its group did ` +
    'the same';
}

/** An analysis's treated animal against its group (the panel's second line and the Animals table's word);
 *  `groupOf`: each animal's group; null as animalVsGroup's. */
export function versusItsGroup(animal: string, r: Pick<AnalysisFrames, 'analysis' | 'phases' | 'animalPhases'>,
  groupOf: (animal: string) => string | undefined, smaller = false):
  {words: string, kind: string, same: string | null} | null {
  const all = objectsOf(r.animalPhases);
  const a = all.find((x) => String(x.animal) === animal);
  const g = groupOf(animal);
  if (!a || g === undefined)
    return null;
  const group = objectsOf(r.phases).find((x) => x.group === g) as Phase | undefined;
  const w = phasesOfAnalysis((k) => r.analysis.col(k)?.get(0))?.settings.window ?? DEFAULT_PHASES.window;
  const vs = animalVsGroup(a, group, w, smaller);
  // (a smaller one's words are not its kind's: "k of N did the same" would count unlike animals)
  const own = smaller && a.class === 'never_slower';
  return vs && {...vs, same: own ? null : sameInGroup(vs.kind, all.filter((x) => groupOf(String(x.animal)) === g),
    group, w)};
}

/** A control against the other controls (its `checks` rows: day, inside, pit): marked only when outside their 90%
 *  range on 2 or more measured days in a row, on the same side, so one odd day does not mark it; null: no checks, or
 *  outside on single days only. */
export function controlVsOthers(checks: {[k: string]: any}[]): string | null {
  const rows = checks.filter((c) => ok(c.day)).sort((x, y) => x.day - y.day);
  const side = (c: {[k: string]: any}) => c.inside || !ok(c.pit) ? 0 : c.pit > 0.95 ? 1 : c.pit < 0.05 ? -1 : 0;
  for (let i = 0; i + 1 < rows.length; i++) {
    const s = side(rows[i]);
    if (s !== 0 && side(rows[i + 1]) === s)
      return `${s > 0 ? 'Grew faster' : 'Slower'} than the other controls from day ${day(rows[i].day)}`;
  }
  return rows.length && rows.every((c) => c.inside) ? 'Within their range on every day' : null;
}

/** Open as table: Growth phases: one row per group and day, its size and (the window centred nearest it) speed. */
export function phasesTable(d: PhaseData): DG.DataFrame {
  const ref = d.against === d.control ? 'control' : d.against;
  const nearest = (g: string, t: number) => d.windows.filter((w) => w.group === g)
    .reduce<{[k: string]: any} | null>((b, w) => !b || Math.abs((w.from + w.to) / 2 - t) <
      Math.abs((b.from + b.to) / 2 - t) ? w : b, null);
  const speed = (x: unknown) => ok(x) ? Math.round(10 * pctPerDay(x)) / 10 : null;
  return DG.DataFrame.fromObjects(d.days.map((r) => {
    // (the day's phase as the strip draws it, stripSegments: no slowing before the onset, held to the stated end)
    const near = nearest(r.group, r.day);
    const parts = near ? stripSegments(d.phases.find((p) => p.group === r.group) ?? {starts: null}, [near]) : [];
    const w = (parts.find((s) => r.day < s.b) ?? parts[parts.length - 1])?.w;
    return {'Group': r.group, 'Day': r.day, [`Smaller than ${ref} (%)`]: r.smaller, 'Lower': r.lower,
      'Upper': r.upper, [`Growth vs ${ref} (%/day)`]: speed(w?.speed_diff), 'Speed lower': speed(w?.lower),
      'Speed upper': speed(w?.upper), 'Phase': w ? (PHASE_STYLE[w.phase] ?? PHASE_STYLE.none).words(ref) : null,
      'Animals (group)': r.n_group, [`Animals (${ref})`]: r.n_reference};
  })) ?? DG.DataFrame.create(0);
}

// ---- the settings dialog

const DIALOG = 'growth-phases';

/** Growth phase settings: the user's own, the lab's (by who may) or this study's only; `study`: this study's own
 *  (null: none), `forStudy` applies (or, with null, drops) them; `saved` runs after any save. */
export async function phasesDialog(o: {study: PhaseSettings | null,
  forStudy: ((s: PhaseSettings | null) => void) | null, saved: () => void}): Promise<void> {
  await preparing(DIALOG, async () => {
    const canLab = await canEditLabRules().catch(() => false);
    const user = userPhases();
    const lab = (() => {
      try {
        return labPhases();
      } catch {
        return null;
      }
    })();
    const from = o.study ? 'study' : user ? 'user' : lab ? 'lab' : 'default';
    const now = o.study ?? user ?? lab ?? DEFAULT_PHASES;
    const tips: {[k in keyof PhaseSettings]: string} = {
      margin: 'The effect starts on the first day the tumors are clearly smaller than control and at least this ' +
        'much smaller. 0: any clear difference.',
      window: 'Each animal’s growth speed is read over this many days, step by step through the study. Windows need ' +
        'two measurements in them: a lab measuring twice a week needs 4 or more.',
      speed: 'The effect counts as lost when the tumors grow at least this fast, against control tumors of the same ' +
        'size (the tumor model’s, when one is chosen).',
      recovered: 'And when they have won back at least this much of their largest slowing.',
      late: 'An effect still there at the end is Delayed when it started after this share of the follow-up, ' +
        'Sustained before.'};
    const inputs = PHASE_KEYS.map((k) => ui.input.int(PHASE_CAPTIONS[k], {value: now[k], min: PHASE_LIMITS[k][0],
      max: PHASE_LIMITS[k][1], tooltipText: tips[k]}));
    const read = (): PhaseSettings => Object.fromEntries(PHASE_KEYS.map((k, i) =>
      [k, inputs[i].value ?? NaN])) as unknown as PhaseSettings;
    const set = (s: PhaseSettings) => PHASE_KEYS.forEach((k, i) => inputs[i].value = s[k]);
    const whose = {study: 'This study’s settings', user: 'Your settings', lab: 'The lab’s settings',
      default: 'PMX Studio’s default settings'}[from];
    labSettingsDialog({purpose: DIALOG, title: 'Growth phase settings', what: 'growth phase settings',
      inForce: `${whose} in force. They decide when an effect starts and when it counts as lost; the bands and ` +
        'the multiple comparisons follow the study’s α and correction.',
      inputs, read, set, defaults: DEFAULT_PHASES, problem: phasesProblem, mine: !!user, lab: !!lab, canLab,
      study: o.forStudy ? {own: !!o.study, apply: o.forStudy} : null,
      saveMine: saveUserPhases, saveLab: saveLabPhases, saved: o.saved});
  });
}

/** The growth phase settings of a study's table, from any page that shows its phases (Analyze, Monitor): the same
 *  dialog, This study only kept on the table; `changed`: the page reads its phases again. Whichever is chosen is the
 *  user's word for this study: the settings it was saved read with give way. */
/** Keeps `phaseSettings` (JSON; '': none) as the study's own, and drops the settings it was saved read with: read
 *  again, it reads with these (undefined: only that). */
export function keepStudyPhases(df: DG.DataFrame | null, phaseSettings?: string): void {
  if (df) {
    setAnalysisOn(df, {...analysisFieldsOf(df), phasesRead: undefined, ...phaseSettings !== undefined ?
      {phaseSettings: phaseSettings || undefined} : {}});
  }
}

/** `s` as a study's own settings (keepStudyPhases' JSON): '' (none of its own) when they are those in force anyway,
 *  so a threshold set back says whose it is again, not "this study's" (QA 0.1.5 r12). */
export const ownJson = (s: PhaseSettings) => samePhases(s, phasesInForce().settings) ? '' : JSON.stringify(s);

/** The forms' Growth phase threshold (Advanced, after Significance (α), in Analyze and Monitor; USER 12-02): the
 *  margin the study is read with, edited as the study's own as its other fields are, "…" for all the settings and
 *  the defaults (the dialog). `inForce`: the settings in force; `apply`: a margin kept and the study read again. */
export function phaseThresholdField(form: FuncCallForm, o: {inForce: () => PhasesInForce,
  apply: (margin: number) => void, open: () => void}): {root: HTMLElement, show: (note?: string) => void} {
  const [lo, hi] = PHASE_LIMITS.margin;
  const tip = signal('');
  const input = form.build(() => new NumberInput({label: 'Growth phase threshold', postfix: '%', mode: 'int',
    min: lo, max: hi, nullable: false, commitOn: 'change', tooltipText: tip, onInput: (v) => {
      if (ok(v) && v >= lo && v <= hi && v !== o.inForce().settings.margin)
        o.apply(v);
    }}));
  input.addOptions(form.build(() => iconButton('ellipsis-h', () => o.open(),
    {tooltip: 'All the growth phase settings, and your own or the lab\'s defaults'})));
  input.root.classList.add('pmx-phases-field');
  return {root: input.root, show: (note = '') => {
    const p = o.inForce();
    input.value = p.settings.margin;
    tip.value = `A group's effect counts as a growth phase once its tumors are clearly at least this much smaller ` +
      `than the control's (now ${p.settings.margin}%: ${phasesWhose(p)}${note}).`;
  }};
}

export function studyPhasesDialog(df: DG.DataFrame | null, changed: () => void): void {
  const keep = (phaseSettings?: string) => keepStudyPhases(df, phaseSettings);
  // (This study only only keeps them: the dialog runs `saved` after it too, and a second read started at once left
  // the animal panel without its charts, QA 0.1.5 night r1)
  void phasesDialog({study: df ? parsePhases(analysisFieldsOf(df).phaseSettings ?? null) : null,
    forStudy: df ? (s) => keep(s ? JSON.stringify(s) : '') : null, saved: () => {
      keep();
      changed();
    }});
}
