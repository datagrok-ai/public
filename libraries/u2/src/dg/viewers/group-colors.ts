import * as DG from 'datagrok-api/dg';
import {COLLATOR} from '../../components/collections/catalog-table.js';

/** Groups (a trial's arms, a study's dose groups) to colours, the same in every viewer, grid and chip of an app. */
export type GroupColors = {[group: string]: string};
/** Each group's place in the palette's hues. An app that keeps them keeps its groups' colours across sessions. */
export type GroupSlots = {[group: string]: number};

/** The control group: a slate no hue of the palette is mistaken for. */
export const CONTROL_COLOR = '#5b6b7f';
/** A group outside the comparison (screen failures, predicted controls): lighter than the control's slate. */
export const MUTED_COLOR = '#9aa5b1';

export interface GroupColorOptions {
  /** Groups drawn in CONTROL_COLOR. */
  controls?: string[];
  /** Groups drawn in MUTED_COLOR. */
  muted?: string[];
  /** The user's own colours: they win over the automatic ones. */
  own?: GroupColors;
  /** The places kept for the treated groups (groupSlots, slotsAfter). */
  slots?: GroupSlots;
}

/** Near-grey (channels within 24 of each other): would read as the control. */
const greyish = (argb: number) => {
  const c = [(argb >> 16) & 255, (argb >> 8) & 255, argb & 255];
  return Math.max(...c) - Math.min(...c) < 24;
};

/** The palette's hue at place `k`, its greys skipped. */
export function groupHue(k: number): string {
  const hues = DG.Color.categoricalPalette.filter((c) => !greyish(c));
  return DG.Color.toHtml(hues.length ? hues[k % hues.length] : DG.Color.getCategoricalColor(k));
}

/** `slots`' place for `g`, when it is one (own key, an integer from 0: places come back from storage). */
const slotOf = (slots: GroupSlots, g: string): number | undefined =>
  Object.hasOwn(slots, g) && Number.isInteger(slots[g]) && slots[g] >= 0 ? slots[g] : undefined;

const byName = (a: string, b: string) => COLLATOR.compare(a, b) || (a < b ? -1 : a > b ? 1 : 0);

/** `groups` placed: each keeps its place in `slots` (the first of two given one), the rest take the free places in
 *  their names' order, not the order listed, so a group gets one colour whatever order a view lists it in. */
export function groupSlots(groups: string[], slots: GroupSlots = {}): GroupSlots {
  const out: GroupSlots = {};
  const used = new Set<number>();
  for (const g of groups) {
    const at = slotOf(slots, g);
    if (at !== undefined && !Object.hasOwn(out, g) && !used.has(at)) {
      out[g] = at;
      used.add(at);
    }
  }
  let k = 0;
  for (const g of [...new Set(groups)].filter((x) => !Object.hasOwn(out, x)).sort(byName)) {
    while (used.has(k))
      k++;
    used.add(k);
    out[g] = k;
  }
  return out;
}

/** The places after an edit took the groups from `before` to `names`: a kept group keeps its place, a group renamed
 *  where it stands keeps the old name's, a new one takes a free place; places of groups gone are given back. With no
 *  names (a form not filled in yet) the places stay. */
export function slotsAfter(slots: GroupSlots, before: string[], names: string[]): GroupSlots {
  if (!names.length)
    return slots;
  const kept: GroupSlots = {};
  for (const n of names) {
    if (slotOf(slots, n) !== undefined)
      kept[n] = slots[n];
  }
  names.forEach((n, i) => {
    const old = before[i];
    if (!Object.hasOwn(kept, n) && old !== undefined && slotOf(slots, old) !== undefined && !names.includes(old) &&
      !Object.values(kept).includes(slots[old]))
      kept[n] = slots[old];
  });
  return groupSlots(names, kept);
}

/** Each of `groups` in its hue from its place, all treated. The map keeps `groups`' order. */
export function treatedColors(groups: string[], slots: GroupSlots = {}): GroupColors {
  const at = groupSlots(groups, slots);
  return Object.fromEntries(groups.map((g) => [g, groupHue(at[g])]));
}

/** `groups` in their colours, in their order: controls slate, muted grey, the rest treated hues; `own` wins. */
export function groupColors(groups: string[], options: GroupColorOptions = {}): GroupColors {
  const {controls = [], muted = [], own = {}, slots = {}} = options;
  const treated = treatedColors(groups.filter((g) => !controls.includes(g) && !muted.includes(g)), slots);
  return Object.fromEntries(groups.map((g) =>
    [g, (Object.hasOwn(own, g) ? own[g] : undefined) ??
      (controls.includes(g) ? CONTROL_COLOR : muted.includes(g) ? MUTED_COLOR : treated[g])]));
}

/** Colours `col`'s categories found in `colors`, for every viewer of its table; colours its other categories already
 *  had stay. A column that is not a string one has no groups: left alone. */
export function colorGroups(col: DG.Column, colors: GroupColors): void {
  if (col.type !== DG.TYPE.STRING)
    return;
  const mine = Object.fromEntries(col.categories.filter((c) => Object.hasOwn(colors, c)).map((c) => [c, colors[c]]));
  if (Object.keys(mine).length)
    col.meta.colors.setCategorical({...categorical(col), ...mine});
}

function categorical(col: DG.Column): GroupColors {
  try {
    const had = JSON.parse(col.getTag(DG.TAGS.COLOR_CODING_CATEGORICAL) || '{}');
    return had && typeof had === 'object' ? had : {};
  } catch {
    return {};
  }
}

/** Gives `to` the colour coding of `from`, whatever its type: every colour-coding tag `from` has (a column copied
 *  into another table keeps its colours). */
export function copyColors(from: DG.Column, to: DG.Column): void {
  const tags = Object.entries(DG.TAGS).filter(([key]) => key.startsWith('COLOR_CODING_'))
    .map(([, tag]) => tag as string);
  for (const tag of tags) {
    const v = from.getTag(tag);
    if (v)
      to.setTag(tag, v);
  }
}
