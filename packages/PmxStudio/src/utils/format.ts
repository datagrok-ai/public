// (a leaf: the dosing schedules format their totals with it, and import nothing)

/** `x` with every object's keys in sorted order, so that its JSON text depends on its content alone. */
export const canonical = (x: unknown): unknown => Array.isArray(x) ? x.map(canonical) : x && typeof x === 'object' ?
  Object.fromEntries(Object.keys(x).sort().map((k) => [k, canonical((x as {[k: string]: unknown})[k])])) : x;
/** Whether two values hold the same content, whatever the order of their keys (a document read back from its row's
 *  json has them reordered). */
export const sameJson = (a: unknown, b: unknown): boolean =>
  JSON.stringify(canonical(a)) === JSON.stringify(canonical(b));

/** A short stable hash of a text (cyrb53, base 36): a history's key, a calendar event's UID. */
export function hashOf(s: string): string {
  let h1 = 0xdeadbeef;
  let h2 = 0x41c6ce57;
  for (let i = 0; i < s.length; i++) {
    const c = s.charCodeAt(i);
    h1 = Math.imul(h1 ^ c, 2654435761);
    h2 = Math.imul(h2 ^ c, 1597334677);
  }
  h1 = Math.imul(h1 ^ (h1 >>> 16), 2246822507) ^ Math.imul(h2 ^ (h2 >>> 13), 3266489909);
  h2 = Math.imul(h2 ^ (h2 >>> 16), 2246822507) ^ Math.imul(h1 ^ (h1 >>> 13), 3266489909);
  return (4294967296 * (2097151 & h2) + (h1 >>> 0)).toString(36);
}

/** A measured number as it is read: three significant figures (or `digits`), thousands separated ("12,300"), with
 *  no float noise (a float column's 0.3 reads back as 0.30000001192092896: "0.3"); not a number: "—". Every exposure,
 *  AUC, Cmax, concentration, dose and fraction the app prints goes through it. */
export function sig(x: number, digits = 3): string {
  if (typeof x !== 'number' || !Number.isFinite(x))
    return '—';
  const r = Number(x.toPrecision(digits));
  return Math.abs(r) >= 1000 ? r.toLocaleString('en-US', {maximumFractionDigits: 20}) : String(r);
}

/** A value as entered (a dose): every digit kept (3.125, 112.5), only a 32-bit column's float noise off, thousands
 *  separated. sig rounds what was measured or derived; never what the user typed. */
export const entered = (x: number) => sig(x, 7);

/** The mean; NaN for no values (every caller checks the count first, or shows NaN as no value). */
export const mean = (xs: number[]): number => xs.reduce((t, x) => t + x, 0) / xs.length;
/** The median (the mean of the middle two for an even count); NaN for no values. */
export const median = (xs: number[]): number => {
  if (xs.length === 0)
    return NaN;
  const s = [...xs].sort((a, b) => a - b);
  const m = s.length >> 1;
  return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2;
};

/** Math.max / Math.min over a list of any length: spread into a call, a table's 120,000 rows overflowed the stack
 *  (QA 0.1.3 round 4 technician R4-1). Empty: -Infinity / Infinity; a NaN in it: NaN, as Math's. */
export function maxOf(xs: Iterable<number>): number {
  let m = -Infinity;
  for (const x of xs) {
    if (Number.isNaN(x))
      return NaN;
    if (x > m)
      m = x;
  }
  return m;
}
export function minOf(xs: Iterable<number>): number {
  let m = Infinity;
  for (const x of xs) {
    if (Number.isNaN(x))
      return NaN;
    if (x < m)
      m = x;
  }
  return m;
}
/** A number's text with a true minus wherever it is signed ("-64%" → "−64%"; "−0" never shown: callers round
 *  first). Every signed figure the app prints goes through it (QA 0.1.3 round 4, analyst U3). */
export const minus = (s: string) => s.replace(/-(?=\d)/g, '−');

/** A slope difference (ln V per day) as the change of the daily growth in %/day, signed: −7.1 grows 7.1% less each
 *  day than the control. */
export const pctPerDay = (d: number) => 100 * (Math.exp(d) - 1);

/** A study's groups in the order of its rows, each once (no group: left out). */
export const groupsOf = (rows: {group: string | null}[]): string[] =>
  [...new Set(rows.map((r) => r.group).filter((g): g is string => !!g))];

/** Words joined as a sentence lists them: "a, b and c"; one: itself; none: ''. */
export const andList = (xs: string[]) => xs.length < 2 ? xs.join('') : `${xs.slice(0, -1).join(', ')} and ${xs.at(-1)}`;

/** `n` with its noun, singular or plural: "1 animal", "4 groups". */
export const plural = (n: number, word: string) => `${n} ${word}${n === 1 ? '' : 's'}`;

/** A save's one confirmation: "Study saved", "Plan saved"; saved as a file (no database), where it went: "Study saved:
 *  Files › …". Every stage says it in these words. */
export const savedText = (what: string, path?: string) => `${what} saved${path ? `: ${path}` : ''}`;

/** An animal's or a reading's mark as every view says it (the Analyze panel, Monitor's badges, the table's hover and
 *  the study's log): one word per mark. */
export const MARK_WORDS: {[mark: string]: string} = {excluded: 'Excluded', partly: 'Some values excluded',
  flagged: 'Flagged'};

/** An animal removed early, as every view says it: "Removed on day 12 (humane endpoint)". */
export const removedText = (day: number, why?: string | null) => `Removed on day ${day}${why ? ` (${why})` : ''}`;

/** A weight lost (%) as the weight-loss limit check words it: whole percents, but near the limit one decimal, rounded
 *  (19.57% lost reads 19.6%, not "20%, limit 20%" nor a truncated 19.5%); only a loss a hair under the limit, which
 *  would round onto it (19.97%), is cut down to 19.9%. */
export function lossText(lost: number, limit: number | null | undefined): string {
  if (!limit || Math.round(lost) < limit || lost >= limit)
    return String(Math.round(lost));
  const tenth = Math.round(lost * 10) / 10;
  return (tenth >= limit ? Math.floor(lost * 10) / 10 : tenth).toFixed(1);
}

/** A body-weight change (%), signed ("+4%", "−12%"), near the weight-loss `limit` as lossText words it: the table,
 *  the panel and the reason it needs attention say one number. */
export function weightChangeText(change: number, limit?: number | null): string {
  const loss = lossText(-change, limit);
  return Number(loss) > 0 ? `−${loss}%` : `${Math.round(change) > 0 ? '+' : ''}${Math.round(change)}%`;
}

/** Every date the app shows, one unambiguous format: "12 Nov", with the year "12 Nov 2026", with the weekday
 *  "Thu 12 Nov 2026" (a study day's date, kept at UTC midnight). ISO dates only in files and exports. */
export const dateText = (d: Date, year = false, weekday = false) => d.toLocaleDateString('en-GB',
  {...weekday ? {weekday: 'short'} : {}, day: 'numeric', month: 'short', ...year ? {year: 'numeric'} : {},
    timeZone: 'UTC'}).replace(',', '');

/** The calendar day a moment falls on in the reader's own time, as a study date is kept (UTC midnight). */
export const localDay = (d: Date) => new Date(Date.UTC(d.getFullYear(), d.getMonth(), d.getDate()));

/** A moment (a save, a draft, a log line) in the reader's own time, as dateText words the date: "1 Dec 2026, 14:05". */
export const whenText = (d: Date) => `${dateText(localDay(d), true)}, ${String(d.getHours()).padStart(2, '0')}:` +
  String(d.getMinutes()).padStart(2, '0');

/** The day of a moment in the reader's own time, as dateText words it: "1 Dec 2026". */
export const dayOfText = (d: Date) => dateText(localDay(d), true);

/** A p-value, wherever one is shown (views, documents, notes): two significant digits, below 0.001 as "< 0.001". */
export const pValue = (p: unknown) => typeof p !== 'number' || !Number.isFinite(p) ? '—' : p < 0.001 ? '< 0.001' :
  String(Number(p.toPrecision(2)));

/** A p-value in a sentence: "p = 0.03", "p < 0.001" (never "p = < 0.001"). */
export const pSaid = (p: unknown) => {
  const t = pValue(p);
  return `p ${t.startsWith('<') ? t : `= ${t}`}`;
};

/** Rows as CSV: numbers as numbers to `digits` significant figures (float noise off), empty for none, text quoted
 *  where it must be. */
export function csvText(rows: {[k: string]: unknown}[], digits = 6): string {
  const keys = [...new Set(rows.flatMap((r) => Object.keys(r)))];
  const cell = (x: unknown) => {
    if (x === null || x === undefined || (typeof x === 'number' && !Number.isFinite(x)))
      return '';
    const t = typeof x === 'number' ? String(Number(x.toPrecision(digits))) : String(x);
    return /[",\n\r]/.test(t) ? `"${t.replace(/"/g, '""')}"` : t;
  };
  return [keys.map(cell).join(','), ...rows.map((r) => keys.map((k) => cell(r[k])).join(','))].join('\n') + '\n';
}

/** What a value the app only marks (an outlier rule's find, Monitor's "Likely a typo") does to the analysis, in the
 *  same words wherever it is said: Analyze's rules dialog, Monitor's growth phases. */
export const UNTIL_EXCLUDED = 'nothing leaves the analysis unless you exclude it';

/** A date input's label for a study day, the same wherever one is dated (the study's details, the calendar):
 *  "Day 0 (date)". */
export const dayDateLabel = (day: number) => `Day ${day} (date)`;
