import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {tryParseJson} from './string-utils';

/** Set alpha over {@link color} */
export function setAlpha(color: number, alpha: number): number {
  return 0 |
    Math.round(DG.Color.a(color) * alpha) << 24 |
    DG.Color.r(color) << 16 |
    DG.Color.g(color) << 8 |
    DG.Color.b(color);
}

export function intToRgb(value: number): string {
  return `rgb(${DG.Color.r(value)}, ${DG.Color.g(value)}, ${DG.Color.b(value)})`;
}

export function intToRgba(value: number): string {
  return `rgba(${DG.Color.r(value)}, ${DG.Color.g(value)}, ${DG.Color.b(value)}, ${DG.Color.a(value) / 255})`;
}

export function intToHtml(value: number): string {
  return `#${(value & 0xFFFFFF).toString(16).padStart(6, '0')}`;
}

export function intToHtmlA(value: number): string {
  const alpha = DG.Color.a(value);
  return `#${(value & 0xFFFFFF).toString(16).padStart(6, '0')}` +
    alpha.toString(16).padStart(2, '0');
}

/** Converts color Hex string ('#000bff') to int number */
export function htmlToInt(value: string): number {
  return DG.Color.fromHtml(value) & 0xFFFFFF;
}

/** Converts color Hex string ('#000bff22' , alpha=0x22) to int number with alpha */
export function htmlToIntA(value: string): number {
  /* regexp: dies sign + (group 1 six hex digits for rgb) + (group 2 two hex digits for alpha) */
  const m: RegExpExecArray = /#([0-9A-Fa-f]{6})([0-9A-Fa-f]{2})/.exec(value)!;
  return parseInt(m[1], 16) | (parseInt(m[2], 16) << 24);
}

/** Categories (a trial's arms, a study's dose groups, any category column) to HTML colours. */
export type CategoryColors = {[category: string]: string};
/** Each category's place in the palette's hues. An app that keeps them keeps its colours across sessions. */
export type CategorySlots = {[category: string]: number};

/** A reference category (a control group): a slate no hue of the palette is mistaken for. */
export const REFERENCE_COLOR = '#5b6b7f';
/** A category outside the comparison (screen failures, missing values): lighter than the reference's slate. */
export const MUTED_COLOR = '#9aa5b1';

export interface CategoryColorOptions {
  /** Categories drawn in REFERENCE_COLOR. */
  reference?: string[];
  /** Categories drawn in MUTED_COLOR. */
  muted?: string[];
  /** The user's own colours: they win over the automatic ones. */
  own?: CategoryColors;
  /** The places kept for the hued categories (see {@link categorySlots}, {@link slotsAfter}). */
  slots?: CategorySlots;
}

/** Near-grey (channels within 24 of each other): would read as the reference. */
function greyish(argb: number): boolean {
  const c = [DG.Color.r(argb), DG.Color.g(argb), DG.Color.b(argb)];
  return Math.max(...c) - Math.min(...c) < 24;
}

/** The categorical palette's hue at place `k`, its greys skipped. */
export function paletteHue(k: number): string {
  const hues = DG.Color.categoricalPalette.filter((c) => !greyish(c));
  return DG.Color.toHtml(hues.length ? hues[k % hues.length] : DG.Color.getCategoricalColor(k));
}

/** `slots`' place for `c`, when it is one (own key, an integer from 0: places come back from storage). */
function slotOf(slots: CategorySlots, c: string): number | undefined {
  return Object.hasOwn(slots, c) && Number.isInteger(slots[c]) && slots[c] >= 0 ? slots[c] : undefined;
}

/** Natural order (3 mg/kg before 10 mg/kg) in a fixed locale: the same places, so colours, in every browser. */
const collator = new Intl.Collator('en', {numeric: true, sensitivity: 'base'});
const byName = (a: string, b: string) => collator.compare(a, b) || (a < b ? -1 : a > b ? 1 : 0);

/** `categories` placed: each keeps its place in `slots` (the first of two given one), the rest take the free places
 *  in their names' order, not the order listed, so a category gets one colour whatever order a view lists it in. */
export function categorySlots(categories: string[], slots: CategorySlots = {}): CategorySlots {
  const out = new Map<string, number>();
  const used = new Set<number>();
  for (const c of categories) {
    const at = slotOf(slots, c);
    if (at !== undefined && !out.has(c) && !used.has(at)) {
      out.set(c, at);
      used.add(at);
    }
  }
  let k = 0;
  for (const c of [...new Set(categories)].filter((x) => !out.has(x)).sort(byName)) {
    while (used.has(k))
      k++;
    used.add(k);
    out.set(c, k);
  }
  return Object.fromEntries(out);
}

/** The places after an edit took the categories from `before` to `names`: a kept category keeps its place, one
 *  renamed where it stands keeps the old name's, a new one takes a free place; places of categories gone are given
 *  back. With no names (a form not filled in yet) the places stay. */
export function slotsAfter(slots: CategorySlots, before: string[], names: string[]): CategorySlots {
  if (!names.length)
    return {...slots};
  const kept = new Map<string, number>();
  for (const n of names) {
    if (slotOf(slots, n) !== undefined)
      kept.set(n, slots[n]);
  }
  names.forEach((n, i) => {
    const old = before[i];
    if (!kept.has(n) && old !== undefined && slotOf(slots, old) !== undefined && !names.includes(old) &&
      ![...kept.values()].includes(slots[old]))
      kept.set(n, slots[old]);
  });
  return categorySlots(names, Object.fromEntries(kept));
}

/** Each of `categories` in its colour: reference slate, muted grey, the rest palette hues that do not
 *  depend on the order listed nor shift when a category is added or renamed (with `slots`); `own` wins. */
export function categoryColors(categories: string[], options: CategoryColorOptions = {}): CategoryColors {
  const {reference = [], muted = [], own = {}, slots = {}} = options;
  const at = categorySlots(categories.filter((c) => !reference.includes(c) && !muted.includes(c)), slots);
  return Object.fromEntries(categories.map((c) => [c, (Object.hasOwn(own, c) ? own[c] : null) ??
    (reference.includes(c) ? REFERENCE_COLOR : muted.includes(c) ? MUTED_COLOR : paletteHue(at[c]))]));
}

/** Colours `col`'s categories found in `colors`, for every viewer of its table. When `col` is colour-coded by
 *  category already, the colours it has stay, also for categories not in it now, and its other categories keep the
 *  colours they show. A column that is not a string one, or coloured by rules (a match type other than `equals`),
 *  is left alone. */
export function setCategoryColors(col: DG.Column, colors: CategoryColors): void {
  if (col.type !== DG.TYPE.STRING || !col.categories.some((c) => Object.hasOwn(colors, c)))
    return;
  const had = col.meta.colors.getType() === DG.COLOR_CODING_TYPE.CATEGORICAL;
  const match = col.getTag(DG.TAGS.COLOR_CODING_MATCH_TYPE);
  if (had && match && match !== 'equals')
    return;
  const old = had ? tryParseJson(col.getTag(DG.TAGS.COLOR_CODING_CATEGORICAL) ?? '') : null;
  const map = new Map<string, string>(old && typeof old === 'object' ? Object.entries(old) : []);
  for (const c of col.categories) {
    if (Object.hasOwn(colors, c))
      map.set(c, colors[c]);
    else if (had && !map.has(c))
      map.set(c, DG.Color.toHtml(DG.Color.getCategoryColor(col, c)));
  }
  // a coding turned off leaves its matching rule and fallback behind: these colours are for exact names
  if (!had)
    [DG.TAGS.COLOR_CODING_MATCH_TYPE, DG.TAGS.COLOR_CODING_FALLBACK_COLOR].forEach((tag) => col.tags.delete(tag));
  col.meta.colors.setCategorical(Object.fromEntries(map));
}

/** A colour-coding tag: `.color-coding-*` and its settings, `.%color-coding-*`. */
const isColorTag = (tag: string) => /^\.%?color-coding/.test(tag);

/** Gives `to` the colour coding of `from`, whatever its kind (a column copied into another table keeps its
 *  colours): every colour-coding tag of `from`, and none `to` had before. */
export function copyColorCoding(from: DG.Column, to: DG.Column): void {
  const coding = Array.from(from.tags.keys() as Iterable<string>).filter(isColorTag)
    .map((tag) => [tag, from.getTag(tag)]);
  for (const tag of Array.from(to.tags.keys() as Iterable<string>).filter(isColorTag))
    to.tags.delete(tag);
  for (const [tag, value] of coding)
    to.setTag(tag, value);
}
