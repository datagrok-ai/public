/* What a file brought to the hub holds, and the stage it opens in: a saved plan (.pmxplan), a followed study
   (.pmxstudy) or a table of measurements (.csv, .tsv), long or wide, read by study-reader.ts. Reads the dates only,
   never the groups, so a blinded study stays blind until it is analyzed; a table says how many animals it read in
   each group, and how, as nothing may be lost unseen in reading it. */
import {maxOf, minOf} from '../utils/format';
import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';

import {PLAN_EXT, SavedPlan, parsePlan} from '../plan/plan-file';
import {STUDY_EXT, SavedStudy, VOLUME_TAG, WEIGHT_LABEL, WEIGHT_TAG, oneDecimal, parseStudy,
  studyViewOf} from '../data/study-file';
import {Answers, TableRead, animalProblem, cellsOfFrame, csvOf, readStudy, sheetProblem,
  studySheets} from '../data/study-reader';
import {dialogLine, okNamed, plainError, showCentred, modal} from '../utils/ui';
import {cellsOf, separatorOf} from '../data/wide-table';
import {Merged, mergedInWorkbook} from '../data/xlsx-raw';

export const OPENED_EXTS = [PLAN_EXT, STUDY_EXT, 'csv', 'tsv', 'txt', 'xlsx'];

/** A table of measurements, as far as the hub reads it. */
export interface MeasuredTable {kind: 'table', file: string, df: DG.DataFrame, animals: number | null,
  groups: number | null, firstDay: number | null, lastDay: number | null, weight: boolean,
  /** The table as read (study-reader.ts), with the answers to its questions so far; `text`, the file, read again
   *  with each answer. */
  read: TableRead, text: string, answers: Answers,
  /** an .xlsx's group or animal names written differently but read as one (xlsx-raw.ts) */
  merged: Merged[]}
/** `saved`: the file as read, so opening it does not read it again. */
export interface PlanRead {kind: 'plan', file: string, text: string, saved: SavedPlan, name: string, line: string,
  end: number | null, blinded: boolean}
export interface StudyRead {kind: 'study', file: string, text: string, saved: SavedStudy}
/** `why`: what is wrong with it, in a sentence. */
type FileRead = MeasuredTable | PlanRead | StudyRead | {kind: 'bad', file: string, why: string};

const extOf = (name: string) => (name.split('.').pop() ?? '').toLowerCase();
const baseOf = (name: string) => name.replace(/\.[^.]+$/, '');

/** What one file holds; a table read with the `answers` given to its questions. */
export function readFile(name: string, text: string, answers: Answers = {}, merged: Merged[] = []): FileRead {
  const ext = extOf(name);
  // a plan or a study saved under another extension (a .pmxplan renamed .csv): read as what it is (QA 0.1.3 round 4
  // chaos 24: "Not read: columns…", a tumor-model list shown for a file never read)
  const as = ext !== PLAN_EXT && ext !== STUDY_EXT ?
    /^\s*\{[^]*?"format"\s*:\s*"pmx-(plan|study)"/.exec(text.slice(0, 4000)) : null;
  if (as) {
    const r = readFile(`${baseOf(name)}.${as[1] === 'plan' ? PLAN_EXT : STUDY_EXT}`, text, answers, merged);
    return {...r, file: name};
  }
  try {
    if (ext === PLAN_EXT) {
      const p = parsePlan(text);
      return {kind: 'plan', file: name, text, saved: p, name: p.name || baseOf(name),
        line: p.history?.name ?? p.predicted.line ?? '',
        end: Number.isFinite(p.predicted.studyEnd) ? Math.round(p.predicted.studyEnd) : null,
        blinded: !!p.study?.blinded};
    }
    if (ext === STUDY_EXT) {
      // read now, as a plan is: a damaged or newer study is said so here, not on opening it
      return {kind: 'study', file: name, text, saved: parseStudy(text)};
    }
    if (ext === 'csv' || ext === 'tsv' || ext === 'txt' || ext === 'xlsx') {
      // an .xlsx comes here as the text of its sheet (fileText), read as a CSV's
      const cells = cellsOf(text);
      if (!cells.some((row) => row.some((c) => c !== '')))
        return {kind: 'bad', file: name, why: 'The table has no rows: open the file with the measurements.'};
      const read = readStudy(cells, answers, separatorOf(text) === ';');
      const df = studyTable(read);
      df.name = baseOf(name);
      const days = read.rows.map((r) => r.day);
      return {kind: 'table', file: name, df, animals: days.length ? new Set(read.rows.map((r) => r.animal)).size : null,
        groups: days.length ? read.groups.length : null, firstDay: days.length ? Math.round(minOf(days)) : null,
        lastDay: days.length ? Math.round(maxOf(days)) : null,
        weight: read.rows.some((r) => r.weight !== null), read, text, answers, merged};
    }
  } catch (e: any) {
    // a plan or a study says what is wrong in a sentence; a table that does not parse, below
    if (ext === PLAN_EXT || ext === STUDY_EXT)
      return {kind: 'bad', file: name, why: plainError(e, 'The file is damaged: open another copy of it.')};
    console.warn(`PMX Studio: ${name}`, e);
    // (too large to read in the browser: said with its size, not as a damaged file)
    if (e instanceof RangeError) {
      const n = (text.match(/\n/g)?.length ?? 1) - 1;
      return {kind: 'bad', file: name, why: `This table has ${n.toLocaleString('en-US')} rows, more than PMX Studio ` +
        'can read at once. Split it by study.'};
    }
    return {kind: 'bad', file: name, why: 'The table could not be read. Save it again as .csv or .tsv from your ' +
      'spreadsheet.'};
  }
  return {kind: 'bad', file: name, why: 'PMX Studio opens .pmxplan, .pmxstudy, .csv, .tsv and .xlsx files.'};
}

/** A read as the study table the stages take (emptyStudy's columns, body weight when read, the table's other
 *  columns as they were), with where its volumes come from. */
function studyTable(read: TableRead): DG.DataFrame {
  const rows = read.rows;
  const floats = (name: string, xs: (number | string | null)[]) => DG.Column.fromFloat64Array(name,
    Float64Array.from(xs, (x) => typeof x === 'number' ? x : DG.FLOAT_NULL));
  const cols = [DG.Column.fromStrings('animal', rows.map((r) => r.animal)),
    DG.Column.fromStrings('group', rows.map((r) => r.group)), floats('day', rows.map((r) => r.day)),
    floats('volume', rows.map((r) => r.volume))];
  const weight = rows.some((r) => r.weight !== null);
  if (weight)
    cols.push(floats('body_weight', rows.map((r) => r.weight)));
  // the reader has numbered the names that read alike
  for (const [name, xs] of read.extra) {
    cols.push(xs.every((x) => typeof x !== 'string') ? floats(name, xs) :
      DG.Column.fromStrings(name, xs.map((x) => x === null ? '' : String(x))));
  }
  const df = oneDecimal(DG.DataFrame.fromColumns(cols));
  if (weight) {
    df.setTag(WEIGHT_TAG, 'body_weight');
    df.col('body_weight')!.meta.friendlyName = WEIGHT_LABEL;
  }
  if (read.volume)
    df.setTag(VOLUME_TAG, JSON.stringify(read.volume));
  return df;
}

/** What the files brought so far hold together: one of each kind, the latest winning. */
export interface Brought {table?: MeasuredTable, plan?: PlanRead, study?: StudyRead}

/** `replaced`: what was set aside, in a sentence each, for the dialog to say. */
export function bring(into: Brought, reads: FileRead[]): {brought: Brought, bad: string[], replaced: string[]} {
  let brought: Brought = {...into};
  const bad: string[] = [];
  const replaced: string[] = [];
  // a followed study is whole (its table and plan in it): it wins over a table or a plan, whichever came first,
  // never merged into one "table · study" (QA 0.1.4 CHAOS-15)
  const whole = 'a followed study holds its own table and plan';
  for (const r of reads) {
    if (r.kind === 'bad')
      bad.push(r.file);
    else if (r.kind === 'study') {
      const old = [brought.study, brought.table, brought.plan].filter((x) => x).map((x) => `"${x!.file}"`);
      if (old.length)
        replaced.push(`${old.join(', ')} set aside for "${r.file}": ${whole}.`);
      brought = {study: r};
    } else if (brought.study)
      replaced.push(`"${r.file}" set aside: ${whole} ("${brought.study.file}").`);
    else {
      const old = brought[r.kind];
      if (old && old.file !== r.file)
        replaced.push(`"${r.file}" replaces "${old.file}".`);
      if (r.kind === 'table')
        brought.table = r;
      else
        brought.plan = r;
    }
  }
  return {brought, bad, replaced};
}

export type OpenStage = 'plan' | 'monitor' | 'analyze';

/** The plan or study file that, opened in `stage` with rows on, comes in as one from Files does (reimport.ts
 *  openFileText: its saved one opened, or the user asked): a study file alone in Monitor or Analyze, a plan file
 *  alone in Plan (in Monitor it is followed). null: what was brought opens from the files. */
export function fileComingIn(b: Brought, stage: OpenStage): PlanRead | StudyRead | null {
  if (b.table)
    return null;
  return b.study && stage !== 'plan' ? b.study : b.plan && !b.study && stage === 'plan' ? b.plan : null;
}

/** The stage a study is suggested to open in, from its dates alone: a table whose last measurement comes before
 *  its plan's end is still running. */
export function suggestedStage(b: Brought): OpenStage {
  // a followed study is Monitor's file, unless it was exported from Analyze
  if (b.study)
    return studyViewOf(b.study.saved) ?? 'monitor';
  if (b.table) {
    const t = b.table;
    const running = !!b.plan && b.plan.end !== null && t.lastDay !== null && t.lastDay < b.plan.end - 1;
    return running ? 'monitor' : 'analyze';
  }
  return 'plan';
}

const LABEL: {[s in OpenStage]: string} = {plan: 'Plan', monitor: 'Monitor', analyze: 'Analyze'};

/** What the dialog says when the files brought open in another stage than the one it was opened from (`asked`):
 *  never a refusal, only where they open and why; null when they open where asked. */
export function routedNote(b: Brought, asked: OpenStage, opens: OpenStage): string | null {
  if (asked === opens)
    return null;
  if (b.table && !b.plan && asked === 'monitor')
    return 'Without its plan, the study opens in Analyze. Add its .pmxplan to follow it in Monitor.';
  const what = b.study ? 'A followed study' : b.table ? 'A table of measurements' : 'A plan';
  return `${what} opens in ${LABEL[opens]}, not in ${LABEL[asked]}.`;
}

/** The sheet picker on screen: its workbook and the answer it will give. */
let sheetAsked: {file: string, answer: Promise<string>} | null = null;

/** The sheet of workbook `file` the user picks among `names`. One picker at a time: the same workbook again gets the
 *  open picker's answer; another waits for it to close, then asks. */
function sheetOf(file: string, names: string[]): Promise<string> {
  if (sheetAsked) {
    return sheetAsked.file === file ? sheetAsked.answer :
      sheetAsked.answer.catch(() => '').then(() => sheetOf(file, names));
  }
  const answer = new Promise<string>((resolve, reject) => {
    const input = ui.input.choice('Sheet', {value: names[0], items: names});
    const none = () => reject(new Error('No sheet was chosen.'));
    const d = modal('xlsx-sheet', 'Which sheet holds the measurements?')!; // (free: no picker is asked)
    // closing with X or Escape is a close, not a cancel; after OK the promise is settled and this does nothing
    d.add(dialogLine(file)).add(input).onOK(() => resolve(input.value!)).onCancel(none);
    okNamed(d, 'Open');
    showCentred(d);
    d.onClose.subscribe(() => setTimeout(none, 0));
  });
  sheetAsked = {file, answer};
  const done = () => void (sheetAsked = null);
  answer.then(done, done);
  return answer;
}

/** What a file holds as text: an Excel file's sheet, read through PowerPack (a soft dependency) and written as CSV.
 *  With several sheets that read as a study, the user picks one. Throws a plain Error when it cannot be read. */
export async function fileText(f: File): Promise<{text: string, merged: Merged[]}> {
  if (extOf(f.name) !== 'xlsx')
    return {text: await f.text(), merged: []};
  const fn = DG.Func.find({package: 'PowerPack', name: 'XlsxFileHandler'})[0];
  if (!fn) {
    throw new Error('Reading Excel files needs the PowerPack package. Save the sheet as CSV, or ask your ' +
      'administrator to install PowerPack.');
  }
  let frames: DG.DataFrame[];
  const bytes = new Uint8Array(await f.arrayBuffer());
  try {
    const r = await fn.apply({bytes});
    frames = Array.isArray(r) ? r : r ? [r] : [];
  } catch (e) {
    console.error(e);
    throw new Error('The Excel file could not be read: open it in Excel and save it again as .xlsx or .csv.');
  }
  // an empty sheet (0 columns) is refused too; only a refused sheet with rows is worth telling over the reader's own
  // message, and an empty one only when nothing else is left
  const refusedAll = frames.flatMap((df) => sheetProblem(df) ?? []);
  const refused = frames.filter((df) => df.rowCount > 0).flatMap((df) => sheetProblem(df) ?? []);
  const usable = frames.filter((df) => df.rowCount > 0 && !sheetProblem(df));
  const sheets = usable.map((df) => ({name: df.name, cells: cellsOfFrame(df)}));
  if (sheets.length === 0)
    throw new Error(refused[0] ?? refusedAll[0] ?? 'The workbook has no rows: open the file with the measurements.');
  let pick = sheets[0];
  if (sheets.length > 1 || refused.length) {
    const names = studySheets(sheets);
    if (names.length === 0) {
      throw new Error(refused[0] ?? 'No sheet of the workbook reads as a table of measurements (sheets tried: ' +
        `${sheets.map((s) => s.name).join(', ')}). Each needs a row per measurement, or a column per day or animal.`);
    }
    const name = names.length === 1 || sheets.length === 1 ? names[0] : await sheetOf(f.name, names);
    pick = sheets.find((s) => s.name === name)!;
  }
  const bad = animalProblem(usable.find((df) => df.name === pick.name)!);
  if (bad)
    throw new Error(bad);
  // names PowerPack reads as one number ("01" and "1"): found in the sheet as written, said, never refused
  return {text: csvOf(pick.cells), merged: await mergedInWorkbook(bytes, pick.name)};
}
