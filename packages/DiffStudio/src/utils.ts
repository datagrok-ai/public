// Utitlities

import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import {MISC, INPUTS_DF, LOOKUP_DF_FAIL, LOOKUP_EXPR_FAIL, TITLE, PATH, UI_TIME,
  LIBRARY_CHANGED_EVENT, ERROR_MSG} from './ui-constants';
import {CONTROL_EXPR, CONTROL_TAG, METHOD_KEY_WORD, MAX_LINE_CHART} from './constants';
import {CONTROL_SEP, BRACE_OPEN, BRACE_CLOSE, BRACKET_OPEN, BRACKET_CLOSE, ANNOT_SEPAR,
  STAGE_COL_NAME} from './scripting-tools';
import {DEFAULT_OPTIONS} from './solver-tools';

const ERR_POSTFIX = `check ${CONTROL_EXPR.INPUTS}'-line.`;

/** Return max absolute deviation between the corresponding float values of 2 dataframes */
export function error(df1: DG.DataFrame, df2: DG.DataFrame): number {
  let mad = 0;

  const cols1 = df1.columns.toList();
  const cols2 = df2.columns.toList();

  const rowCount = df1.rowCount;

  if (rowCount !== df2.rowCount)
    throw new Error('Dataframes have non-equal rows counts');

  const colCount = cols1.length;

  if (colCount !== cols2.length)
    throw new Error('Dataframes have non-equal columns counts');

  for (let i = 1; i < colCount; ++i) { // we skip the argument column
    const c1 = cols1[i];
    const c2 = cols2[i];

    if ((c1.type !== DG.COLUMN_TYPE.FLOAT) || (c2.type !== DG.COLUMN_TYPE.FLOAT))
      continue;

    const a1 = c1.getRawData();
    const a2 = c2.getRawData();

    for (let j = 0; j < rowCount; ++j)
      mad = Math.max(mad, Math.abs(a1[j] - a2[j]));
  }

  return mad;
} // error

/** Sanitize model name into a filename-safe ASCII token */
export function sanitizeModelFileName(name: string): string {
  const cleaned = name
    .replace(/[^A-Za-z0-9_-]+/g, '_')
    .replace(/_+/g, '_')
    .replace(/^_+|_+$/g, '');
  return cleaned.length > 0 ? cleaned : 'model';
}

/** Return unused IVP-file name. Compared ignoring case: a file storage that ignores it (a local one on
 *  Windows) would otherwise take "PK-PD.ivp" for a new file and overwrite the library's "pk-pd.ivp". */
export function unusedFileName(name: string, files: string[]): string {
  const taken = new Set(files.map((f) => f.toLowerCase()));
  const isTaken = (candidate: string) => taken.has(`${candidate}.${MISC.MODEL_FILE_EXT}`.toLowerCase());
  if (!isTaken(name))
    return name;

  let num = 1;

  while (isTaken(`${name}(${num})`))
    ++num;

  return `${name}(${num})`;
}

/** Values or captions of the argument inputs, keyed as `ARG_INPUT_KEYS` */
export type ArgSpec<T> = {initial: T, final: T, step: T};

/** Broken constraint of the argument range: the inputs that break it, their caption for a message,
 *  the full rule and its short form (without the subject) */
export type ArgIssue = {keys: (keyof ArgSpec<unknown>)[], culprit: string, rule: string, shortRule: string};

/** Return the constraint that the argument range breaks, or null if it is valid.
 *  Negated comparisons also reject NaN-s, e.g. coming from a malformed link. */
export function getArgIssue(values: ArgSpec<number>, captions: ArgSpec<string>): ArgIssue | null {
  if (!(values.final > values.initial)) {
    const shortRule = `${captions.final} ${ERROR_MSG.MUST_BE_GREATER} ${captions.initial}`;
    return {keys: ['initial', 'final'], culprit: `${captions.initial}/${captions.final}`, rule: shortRule, shortRule};
  }

  if (!(values.step > 0)) {
    return {keys: ['step'], culprit: captions.step, rule: `${captions.step} ${ERROR_MSG.MUST_BE_POSITIVE}`,
      shortRule: ERROR_MSG.MUST_BE_POSITIVE};
  }

  if (values.step > values.final - values.initial) {
    return {keys: ['step'], culprit: captions.step, rule: `${captions.step} ${ERROR_MSG.EXCEEDS_INTERVAL}`,
      shortRule: ERROR_MSG.EXCEEDS_INTERVAL};
  }

  return null;
} // getArgIssue

/** Index of the `?params:` marker (plain or percent-encoded `?params%3a`), or -1. */
export function findParamsIdx(path: string): number {
  const lower = path.toLowerCase();
  const plain = lower.indexOf(PATH.PARAM);
  return plain > -1 ? plain : lower.indexOf(PATH.PARAM_ENCODED);
}

/** Length of the params marker at `idx` (plain or encoded), for slicing the tail after it. */
function paramsMarkerLength(path: string, idx: number): number {
  return path.toLowerCase().startsWith(PATH.PARAM, idx) ? PATH.PARAM.length : PATH.PARAM_ENCODED.length;
}

/** Parse model inputs from the `?params:` section; skips non `key=value` tokens
 *  (e.g. `&preview`). Null when absent or on a malformed encoding. */
export function parseStartingInputs(path: string): Map<string, number> | null {
  const idx = findParamsIdx(path);
  if (idx < 0)
    return null;

  try {
    const inputs = new Map<string, number>();
    for (const token of path.slice(idx + paramsMarkerLength(path, idx)).split(PATH.AND)) {
      const eqIdx = token.indexOf(PATH.EQ);
      if (eqIdx < 0) // e.g. the `preview` flag
        continue;
      inputs.set(decodeURIComponent(token.slice(0, eqIdx)).toLowerCase(), Number(token.slice(eqIdx + 1)));
    }
    return inputs;
  } catch (error) {
    return null;
  }
}

/** Return dataframe with the specified number of last rows */
export function getTableFromLastRows(df: DG.DataFrame, maxRows: number): DG.DataFrame {
  if (df.rowCount <= maxRows)
    return df;

  const cols: DG.Column[] = [];

  for (const col of df.columns)
    cols.push(DG.Column.fromList(col.type, col.name, col.toList().slice(-maxRows)));

  return DG.DataFrame.fromColumns(cols);
}

/** Load dataframe using the command */
async function loadTable(command: string): Promise<DG.DataFrame | null> {
  const funcCall = grok.functions.parse(command);

  if (!(funcCall instanceof DG.FuncCall)) {
    grok.shell.warning(`${LOOKUP_DF_FAIL.LOAD}, ${LOOKUP_DF_FAIL.FUNCTION}, ${ERR_POSTFIX}`);
    return null;
  }

  const calledFuncCall = await funcCall.call();
  const output = calledFuncCall.getOutputParamValue();

  if (!(output instanceof DG.DataFrame)) {
    grok.shell.warning(`${LOOKUP_DF_FAIL.LOAD}, ${LOOKUP_DF_FAIL.NO_DF}, ${ERR_POSTFIX}`);
    return null;
  }

  return output;
}

/** Check correctness of lookup table */
function isLookupTableCorrect(table: DG.DataFrame | null): boolean {
  if (table === null)
    return false;

  const cols = table.columns;

  // check rows count
  if (table.rowCount < INPUTS_DF.MIN_ROWS_COUNT) {
    grok.shell.warning(`${LOOKUP_DF_FAIL.LOAD}${LOOKUP_DF_FAIL.INCORRECT}${LOOKUP_DF_FAIL.ROWS}`);
    return false;
  }

  // check nulls & numerical cols
  let numColsCount = 0;

  for (const col of cols) {
    if (col.stats.missingValueCount > 0) {
      grok.shell.warning(`${LOOKUP_DF_FAIL.LOAD}${LOOKUP_DF_FAIL.INCORRECT}${LOOKUP_DF_FAIL.NULLS}`);
      return false;
    }

    if (col.isNumerical)
      ++numColsCount;
  }

  if (numColsCount === 0) {
    grok.shell.warning(`${LOOKUP_DF_FAIL.LOAD}${LOOKUP_DF_FAIL.INCORRECT}${LOOKUP_DF_FAIL.NUMS}`);
    return false;
  }

  // check column with names of inputs
  if (cols.byIndex(INPUTS_DF.INP_NAMES_IDX).type !== DG.COLUMN_TYPE.STRING) {
    grok.shell.warning(`${LOOKUP_DF_FAIL.LOAD}${LOOKUP_DF_FAIL.INCORRECT}${LOOKUP_DF_FAIL.CHOICES}`);
    return false;
  }

  return true;
} // isLookupTableCorrect

/** Return table with inputs */
export async function getInputsTable(command: string): Promise<DG.DataFrame | null> {
  try {
    const table = await loadTable(command);

    if (isLookupTableCorrect(table))
      return table;
  } catch (err) {
    const msg = (err instanceof Error) ? err.message : `check ${command}`;
    grok.shell.warning(`${LOOKUP_DF_FAIL.LOAD} ${msg}`);
  }

  return null;
}

/** Return specification of lookup table input */
export function getLookupsInfo(inputsLookup: string) {
  const info = new Map<string, string>();

  const braceOpenIdx = inputsLookup.indexOf(BRACE_OPEN);
  const braceCloseIdx = inputsLookup.indexOf(BRACE_CLOSE);

  if (braceOpenIdx < 0) {
    grok.shell.warning(`${LOOKUP_EXPR_FAIL.MISSING}"${BRACE_OPEN}", ${ERR_POSTFIX}`);
    return null;
  }

  if (braceCloseIdx < 0) {
    grok.shell.warning(`${LOOKUP_EXPR_FAIL.MISSING}"${BRACE_OPEN}", ${ERR_POSTFIX}`);
    return null;
  }

  // extract name
  info.set('name', inputsLookup.slice(0, braceOpenIdx).replaceAll(' ', ''));

  // extract features
  const options = inputsLookup.slice(braceOpenIdx + 1, braceCloseIdx).split(ANNOT_SEPAR);
  let sepIdx: number;

  for (const opt of options) {
    sepIdx = opt.indexOf(CONTROL_SEP);

    if (sepIdx < 0) {
      grok.shell.warning(`${LOOKUP_EXPR_FAIL.MISSING}"${CONTROL_SEP}", ${ERR_POSTFIX}`);
      return null;
    }

    info.set(opt.slice(0, sepIdx).trim(), opt.slice(sepIdx + 1).trim());
  }

  // extract tooltip
  const bracketOpenIdx = inputsLookup.indexOf(BRACKET_OPEN);
  if (bracketOpenIdx > 0) {
    const bracketCloseIdx = inputsLookup.indexOf(BRACKET_CLOSE);

    if (bracketCloseIdx < 0) {
      grok.shell.warning(`${LOOKUP_EXPR_FAIL.MISSING}"${BRACKET_CLOSE}", ${ERR_POSTFIX}`);
      return null;
    }

    info.set(MISC.TOOLTIP, inputsLookup.slice(bracketOpenIdx + 1, bracketCloseIdx));
  }

  if (info.get(MISC.CHOICES) === undefined) {
    grok.shell.warning(`${LOOKUP_EXPR_FAIL.MISSING}"${MISC.CHOICES}"-expression, ${ERR_POSTFIX}`);
    return null;
  }

  return {
    name: info.get(MISC.NAME) ?? '',
    caption: info.get(MISC.CAPTION) ?? (info.get(MISC.NAME) ?? ''),
    category: info.get(MISC.CATEGORY) ?? TITLE.MISC,
    tooltip: info.get(MISC.TOOLTIP) ?? '',
    choices: info.get(MISC.CHOICES),
  };
} // getLookupsInfo

/** Check whether a table contains NaN-s */
export function hasNaN(df: DG.DataFrame): boolean {
  for (const col of df.columns) {
    if (!col.isNumerical)
      continue;

    if (isNaN(col.stats.avg))
      return true;
  }

  return false;
}

/** Return the reduced solution table */
export function getReducedTable(df: DG.DataFrame): DG.DataFrame {
  const reducedCols: DG.Column[] = [];

  for (const col of df.columns)
    reducedCols.push(DG.Column.fromList(col.type, col.name, [col.get(0)]));

  const reduced = DG.DataFrame.fromColumns(reducedCols);
  reduced.name = df.name;

  return reduced;
}

/** Close redundant windows */
export function closeWindows() {
  grok.shell.windows.showToolbox = false;
  grok.shell.windows.showContextPanel = false;
  grok.shell.windows.showConsole = false;
  grok.shell.windows.showVariables = false;
  grok.shell.windows.showTables = false;
  grok.shell.windows.showColumns = false;
}

/** Get dataframe with recent models. A corrupt or legacy `.d42` (e.g. one left on a
 *  stand in an incompatible blob format) must degrade to «no recents» rather than throw:
 *  this read also runs fire-and-forget from the constructor's prefetch, so a throw becomes
 *  an unhandled rejection that surfaces to `grok.shell.lastError` and fails demo tests. */
export async function getRecentModelsTable(): Promise<DG.DataFrame> {
  const path = `${grok.shell.user.project.name}:Home/${PATH.RECENT}`;
  const exist = await grok.dapi.files.exists(path);

  if (!exist)
    return DG.DataFrame.create(0);

  try {
    const dfs = await grok.dapi.files.readBinaryDataFrames(path);
    return dfs[0];
  } catch {
    return DG.DataFrame.create(0);
  }
}

let recentDfPromise: Promise<DG.DataFrame> | null = null;
let recentDfSnapshot: DG.DataFrame | null = null;
let recentDfFailed = false;

/** Kick off (or reuse) a background read of the recent-models dataframe */
export function prefetchRecentModelsTable(): void {
  if (recentDfPromise !== null)
    return;
  recentDfPromise = getRecentModelsTable()
    .then((v) => { recentDfSnapshot = v; recentDfFailed = false; return v; })
    .catch((e) => {
      recentDfFailed = true;
      recentDfPromise = null;
      throw e;
    });
}

/** Get memoized recent-models dataframe; deduplicates concurrent callers */
export function getCachedRecentModelsTable(): Promise<DG.DataFrame> {
  if (recentDfPromise === null)
    prefetchRecentModelsTable();
  return recentDfPromise!;
}

/** Synchronously read the last successfully-resolved recent-models dataframe.
 *  Returns null if the prefetch has not completed yet. The snapshot is
 *  intentionally preserved across invalidations so dropdown menus do not
 *  flicker between «old data» and «Loading…» on refresh — they show stale
 *  data briefly until the next prefetch resolves. */
export function getCachedRecentModelsTableSync(): DG.DataFrame | null {
  return recentDfSnapshot;
}

/** True if the most recent prefetch attempt rejected (e.g. filesystem error). */
export function isCachedRecentModelsFailed(): boolean {
  return recentDfFailed;
}

/** Drop cached recent-models promise so the next read re-hits storage.
 *  The sync snapshot is left untouched (see getCachedRecentModelsTableSync). */
export function invalidateRecentCache(): void {
  recentDfPromise = null;
}

/** Return model files from user's home */
export async function getMyModelFiles(): Promise<DG.FileInfo[]> {
  const folder = `${grok.shell.user.project.name}:Home/`;
  return await grok.dapi.files.list(folder, true, MISC.MODEL_FILE_EXT);
}

let myModelFilesPromise: Promise<DG.FileInfo[]> | null = null;
let myModelFilesSnapshot: DG.FileInfo[] | null = null;
let myModelFilesFailed = false;

/** Kick off (or reuse) a background read of the user's model files */
export function prefetchMyModelFiles(): void {
  if (myModelFilesPromise !== null)
    return;
  myModelFilesPromise = getMyModelFiles()
    .then((v) => { myModelFilesSnapshot = v; myModelFilesFailed = false; return v; })
    .catch((e) => {
      myModelFilesFailed = true;
      myModelFilesPromise = null;
      throw e;
    });
}

/** Get memoized user's model files; deduplicates concurrent callers */
export function getCachedMyModelFiles(): Promise<DG.FileInfo[]> {
  if (myModelFilesPromise === null)
    prefetchMyModelFiles();
  return myModelFilesPromise!;
}

/** Synchronously read the last successfully-resolved my-models listing.
 *  Returns null if the prefetch has not completed yet. Snapshot survives
 *  invalidations to avoid dropdown flicker on refresh. */
export function getCachedMyModelFilesSync(): DG.FileInfo[] | null {
  return myModelFilesSnapshot;
}

/** True if the most recent my-models prefetch attempt rejected. */
export function isCachedMyModelFilesFailed(): boolean {
  return myModelFilesFailed;
}

/** Drop cached my-models promise so the next read re-hits storage.
 *  The sync snapshot is left untouched (see getCachedMyModelFilesSync). */
export function invalidateMyModelFilesCache(): void {
  myModelFilesPromise = null;
}

/** Get equations from file */
export async function getEquationsFromFile(path: string): Promise<string | null> {
  try {
    return await grok.dapi.files.readAsText(path);
  } catch {
    return null;
  }
}

// ---- Model content cache ----
//
// Maps a server-side .ivp path to its current text. Populated lazily by
// `loadModelContent` / `readAndCacheModelContent`, eagerly during tree build
// (Library + Recent + My Models prewarm), and updated on Save / Update so the
// cached entry reflects the latest in-memory edit. Tree-click previews then
// open the model from memory instead of paying a server round-trip.
//
// Known limitation: cross-tab / external edits to the same file (other tab,
// other user, platform file browser) are NOT detected — entries become stale
// until the user explicitly refreshes. Acceptable trade-off for instant
// tree clicks.

const modelContentCache = new Map<string, string>();

/** Whether a path is a server-resident path that can serve as a cache key.
 *  Drag-and-dropped files have no `:` separator and must bypass the cache. */
function isCacheableModelPath(path: string | null | undefined): path is string {
  return !!path && path.includes(':');
}

/** Read cached model content; `undefined` if the path is not cached */
export function getCachedModelContent(path: string): string | undefined {
  return modelContentCache.get(path);
}

/** Store model content for a path; overwrites any existing entry. No-op for non-server paths. */
export function setCachedModelContent(path: string, content: string): void {
  if (isCacheableModelPath(path))
    modelContentCache.set(path, content);
}

/** Drop a single entry from the content cache */
export function invalidateModelContent(path: string): void {
  modelContentCache.delete(path);
}

/** Clear all entries from the content cache */
export function clearModelContentCache(): void {
  modelContentCache.clear();
}

/** Resolve model content for a path: cache → readAsText → cache. Returns `null` on read failure. */
export async function loadModelContent(path: string): Promise<string | null> {
  if (!isCacheableModelPath(path))
    return null;
  const cached = modelContentCache.get(path);
  if (cached !== undefined)
    return cached;
  const text = await getEquationsFromFile(path);
  if (text !== null)
    modelContentCache.set(path, text);
  return text;
}

/** Resolve content for a `FileInfo` via the cache, falling back to `file.readAsString()`.
 *  Use this in entry-points that already hold a `FileInfo` (preview / full-view openers).
 *  For drag-and-dropped files (no server path) the cache is bypassed entirely. */
export async function readAndCacheModelContent(file: DG.FileInfo): Promise<string> {
  const path = file.fullPath;
  if (isCacheableModelPath(path)) {
    const cached = modelContentCache.get(path);
    if (cached !== undefined)
      return cached;
  }
  const text = await file.readAsString();
  if (isCacheableModelPath(path))
    modelContentCache.set(path, text);
  return text;
} // readAndCacheModelContent

let myModelContentPrewarmPromise: Promise<void> | null = null;

/** Kick off a background prewarm of the content cache for every file in My Models.
 *  Idempotent: subsequent calls reuse the in-flight promise so listing + content reads
 *  are issued at most once per session. Failures are swallowed so the prewarm cannot
 *  block or break the caller. */
export function prefetchMyModelFilesContent(): void {
  if (myModelContentPrewarmPromise !== null)
    return;
  myModelContentPrewarmPromise = (async () => {
    try {
      const files = await getCachedMyModelFiles();
      await Promise.all(files.map((f) => loadModelContent(f.fullPath).catch(() => null)));
    } catch {
      // listing failed — drop the latch so a later call can retry
      myModelContentPrewarmPromise = null;
    }
  })();
}

const folderListingCache = new Map<string, Promise<DG.FileInfo[]>>();
const folderListingSnapshots = new Map<string, DG.FileInfo[]>();

/** Get memoized non-recursive listing of a folder; deduplicates concurrent callers */
export function getCachedFolderListing(folderPath: string): Promise<DG.FileInfo[]> {
  let p = folderListingCache.get(folderPath);
  if (!p) {
    p = grok.dapi.files.list(folderPath)
      .then((v) => { folderListingSnapshots.set(folderPath, v); return v; })
      .catch((e) => {
        folderListingCache.delete(folderPath);
        throw e;
      });
    folderListingCache.set(folderPath, p);
  }
  return p;
}

/** Kick off (or reuse) a background listing of a folder */
export function prefetchFolderListing(folderPath: string): void {
  void getCachedFolderListing(folderPath);
}

/** Drop cached listing for a folder so the next read re-hits storage.
 *  The sync snapshot is left in place — eventual consistency for dropdowns. */
export function invalidateFolderListing(folderPath: string): void {
  folderListingCache.delete(folderPath);
}

/** Resolve a FileInfo for a given full path via the folder-listing cache; null if not present */
export async function getCachedFileInfo(path: string): Promise<DG.FileInfo | null> {
  const idx = path.lastIndexOf('/');
  if (idx < 0)
    return null;
  const folder = path.slice(0, idx + 1);
  try {
    const listing = await getCachedFolderListing(folder);
    return listing.find((f) => f.nqName === path) ?? null;
  } catch {
    return null;
  }
}

/** Synchronously read a previously-resolved folder listing; null if no snapshot. */
export function getCachedFolderListingSync(folderPath: string): DG.FileInfo[] | null {
  return folderListingSnapshots.get(folderPath) ?? null;
}

/** Sync variant of getCachedFileInfo: looks up a FileInfo in already-prefetched
 *  folder listings without touching the network. Returns null when the parent
 *  folder has not been listed yet (caller should kick prefetchFolderListing
 *  beforehand) or the path is missing from the listing. */
export function getCachedFileInfoSync(path: string): DG.FileInfo | null {
  const idx = path.lastIndexOf('/');
  if (idx < 0)
    return null;
  const folder = path.slice(0, idx + 1);
  const listing = folderListingSnapshots.get(folder);
  if (!listing)
    return null;
  return listing.find((f) => f.nqName === path) ?? null;
}

/** External (custom) Library model entry resolved from external-models.json */
export type ExternalLibraryEntry = {
  modelPath: string,
  displayName: string,
  description: string,
  iconUrl: string,
  helpUrl: string | undefined,
};

/** Load & resolve all external (custom) models registered in external-models.json */
export async function getExternalLibraryEntries(webRoot: string): Promise<ExternalLibraryEntry[]> {
  const entries: ExternalLibraryEntry[] = [];
  try {
    const manifestPath = `${PATH.LIBRARY_FOLDER}/${PATH.EXTERNAL_MODELS_JSON}`;
    if (!(await grok.dapi.files.exists(manifestPath)))
      return entries;

    const text = await grok.dapi.files.readAsText(manifestPath);
    const parsed = JSON.parse(text);
    if (!Array.isArray(parsed?.models))
      return entries;

    for (const entry of parsed.models) {
      const modelPath: string | undefined = entry?.path;
      const iconFile: string | undefined = entry?.icon;
      const helpUrl: string | undefined = entry?.help;
      if (!modelPath)
        continue;

      const content = await getEquationsFromFile(modelPath);
      if (content === null)
        continue;
      // Free prewarm: we already paid for the read to extract name + description
      setCachedModelContent(modelPath, content);

      const {name, description} = extractIvpNameAndDescription(content);
      const fallbackName = modelPath.slice(modelPath.lastIndexOf('/') + 1);
      const displayName = name || fallbackName;
      const iconUrl = `${webRoot}files/icons/${iconFile || 'default.png'}`;

      entries.push({modelPath, displayName, description, iconUrl, helpUrl});
    }
  } catch {
    // silently skip if manifest is missing or malformed
  }
  return entries;
}

let externalEntriesPromise: Promise<ExternalLibraryEntry[]> | null = null;
let externalEntriesSnapshot: ExternalLibraryEntry[] | null = null;
let externalEntriesFailed = false;
let externalEntriesWebRoot: string | null = null;

/** Kick off (or reuse) a background resolution of external library entries */
export function prefetchExternalLibraryEntries(webRoot: string): void {
  externalEntriesWebRoot = webRoot;
  if (externalEntriesPromise !== null)
    return;
  externalEntriesPromise = getExternalLibraryEntries(webRoot)
    .then((v) => { externalEntriesSnapshot = v; externalEntriesFailed = false; return v; })
    .catch((e) => {
      externalEntriesFailed = true;
      externalEntriesPromise = null;
      throw e;
    });
}

/** Get memoized external library entries; deduplicates concurrent callers */
export function getCachedExternalLibraryEntries(webRoot: string): Promise<ExternalLibraryEntry[]> {
  if (externalEntriesPromise === null || externalEntriesWebRoot !== webRoot)
    prefetchExternalLibraryEntries(webRoot);
  return externalEntriesPromise!;
}

/** Synchronously read the last successfully-resolved external library entries.
 *  Returns null if the prefetch has not completed yet. Snapshot survives
 *  invalidations triggered by LIBRARY_CHANGED_EVENT so dropdown menus show
 *  stale entries briefly until the new prefetch resolves, instead of flicker. */
export function getCachedExternalLibraryEntriesSync(): ExternalLibraryEntry[] | null {
  return externalEntriesSnapshot;
}

/** True if the most recent external-entries prefetch attempt rejected. */
export function isCachedExternalLibraryEntriesFailed(): boolean {
  return externalEntriesFailed;
}

/** Drop cached external entries promise so the next read re-hits storage.
 *  The sync snapshot is left untouched (see getCachedExternalLibraryEntriesSync). */
export function invalidateExternalLibraryEntriesCache(): void {
  externalEntriesPromise = null;
}

// Central invalidation: whenever external-models.json changes, drop the cache
// and kick off a fresh background resolution (if webRoot is known).
grok.events.onCustomEvent(LIBRARY_CHANGED_EVENT).subscribe(() => {
  invalidateExternalLibraryEntriesCache();
  if (externalEntriesWebRoot !== null)
    prefetchExternalLibraryEntries(externalEntriesWebRoot);
});

/** Extract `#name:` and `#description:` from an .ivp file content.
 *  The description block can place its content either on the same line as the
 *  `#description:` header, or on subsequent indented lines until the next
 *  `#`-directive. Multi-line descriptions are collapsed into a single
 *  space-separated string. */
export function extractIvpNameAndDescription(content: string): {name: string, description: string} {
  const namePrefix = `${CONTROL_EXPR.NAME}:`;
  const descPrefix = `${CONTROL_EXPR.DESCR}:`;
  let name = '';
  const descParts: string[] = [];
  let inDescBlock = false;
  let descDone = false;
  for (const rawLine of content.split('\n')) {
    const line = rawLine.trim();
    if (inDescBlock) {
      if (line.startsWith(CONTROL_TAG)) {
        inDescBlock = false;
        descDone = true;
        // fall through to let this directive line be handled below
      } else {
        if (line.length > 0)
          descParts.push(line);
        continue;
      }
    }
    if (!name && line.startsWith(namePrefix))
      name = line.slice(namePrefix.length).trim();
    else if (!descDone && descParts.length === 0 && line.startsWith(descPrefix)) {
      const rest = line.slice(descPrefix.length).trim();
      if (rest.length > 0)
        descParts.push(rest);
      inDescBlock = true;
    }
    if (name && descDone)
      break;
  }
  return {name, description: descParts.join(' ')};
}

/** Return category control widget */
export function getCategoryWidget(category: string, inputs: DG.InputBase[]) {
  const updateWgts = (isExpanded: boolean) => {
    chevronToOpen.hidden = isExpanded;
    chevronToClose.hidden = !isExpanded;

    inputs.forEach((inp) => inp.root.hidden = !isExpanded);
  };

  const chevronToOpen = ui.iconFA('chevron-right', () => updateWgts(true), 'Open category');
  chevronToOpen.classList.add('diff-studio-chevron-right');
  chevronToOpen.hidden = true;

  const chevronToClose = ui.iconFA('chevron-down', () => updateWgts(false), 'Close category');
  chevronToClose.classList.add('diff-studio-chevron-down');

  return ui.divH(
    [chevronToOpen, chevronToClose, ui.label(category)],
    'diff-studio-inputs-category',
  );
}

/** Return max number of graphs in FacetGrid row */
export function getMaxGraphsInFacetGridRow(funcsCount: number) {
  switch (funcsCount) {
  case 4:
    return 2;

  case 5:
  case 10:
  case 13:
  case 14:
  case 15:
  case 19:
  case 20:
    return 5;

  case 6:
  case 9:
    return 3;

  case 17:
  case 18:
    return 6;

  default:
    return 4;
  }
}

/** Remove title of dock node*/
export function removeTitle(node: DG.DockNode) {
  setTimeout(() => {
    const head = node.container.containerElement.querySelector('div[class="panel-titlebar-text"]');
    if (head)
      head.textContent = '';
  }, UI_TIME.TITLE_REMOVING);
}

/** Remove titlebar of dock node: at once, since the dock creates it with the node, and removing it later
 * moved the docked inputs up under the pointer half a second after they had shown */
export function removeTitleBar(node: DG.DockNode) {
  node.container.containerElement.querySelector('div[class="panel-titlebar disable-selection"]')?.remove();
}

/** No models message */
export function noModels(): void {
  grok.shell.info(`No models`);
}

/** Return try run options */
export function getTryRunOptions(opts: string): string {
  // if method is not specified, we use default one with maxIterations = 1
  if (!opts.includes(METHOD_KEY_WORD))
    return DEFAULT_OPTIONS.SCRIPTING;

  const methodIdx = opts.indexOf(METHOD_KEY_WORD);
  const methodEndIdx = opts.indexOf(';', methodIdx);

  // if maxIterations is not specified, we add it to options: we preserve the method and set maxIterations = 1
  return `{${opts.slice(methodIdx, methodEndIdx)}; ${DEFAULT_OPTIONS.MAX_TIME}}`;
}

/** Return options of line chart */
export function getLineChartOptions(colNames: string[]): Partial<DG.ILineChartSettings> {
  const count = colNames.length;
  return {
    xColumnName: colNames[0],
    yColumnNames: (count > 1) ? colNames.slice(1).filter((name) => name !== STAGE_COL_NAME) : [colNames[0]],
    showTitle: true,
    multiAxis: count > MAX_LINE_CHART,
    multiAxisLegendPosition: DG.FlexExtendedPosition.RightTop,
    segmentColumnName: colNames.includes(STAGE_COL_NAME) ? STAGE_COL_NAME: undefined,
    showAggrSelectors: false,
    showSplitSelector: false,
  };
}

/**  String-to-value */
export const strToVal = (s: string) => {
  const num = Number(s);
  return !isNaN(num) ? num : s === 'true' ? true : s === 'false' ? false : s;
};
