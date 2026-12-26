import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

import {ITEM_TYPE} from './types';

/** Regex that matches `${...}` column refs, accounting for escaped braces `\{`/`\}` inside. */
const COL_REF_REGEX = /\$\{((?:\\.|[^}\\])*)\}/g;

/** Matches the leading `${...}` column ref of a formula (the part that names its axis column). */
const LEADING_COL_REF = /^\s*\$\{(?:\\.|[^}\\])*\}/;

/** Escape a column name so it can be safely embedded in `${...}` — wraps nested braces. */
export const escapeColName = (name: string): string => grok.functions.handleOuterBracketsInColName(name, true);

/** Wrap a column name as a `${...}` reference, escaping nested braces. */
export const wrapCol = (name: string): string => `\${${escapeColName(name)}}`;

/** True if `name` is the axis token `x`/`y` — "whatever is on that axis" rather than a column (GROK-17068). */
export const isAxisToken = (name: string | undefined | null): boolean => /^[xy]$/i.test((name ?? '').trim());

/** Matches the leading column and comparison of a region formula. */
const LEADING_COMPARISON = /^(\s*(?:\$\{(?:\\.|[^}\\])*\}|\w+)\s*)[<>]=?(?![<>=])/;

/** A region formula as the line that bounds the region: `<`, `>`, `<=` and `>=` bound it as `=` does. */
export const regionBoundary = (formula: string): string => formula.replace(LEADING_COMPARISON, '$1=');

/** Replaces the leading `${...}` column ref of `formula` with a ref to `colName`. */
export const replaceLeadingCol = (formula: string, colName: string): string =>
  formula.replace(LEADING_COL_REF, () => wrapCol(colName));

/** The formula with its `${...}` column refs replaced by plain column names; the default title of a line. */
export function getTitleFromFormula(formula: string): string {
  let title = formula;
  if (title) {
    const matches: string[][] = [...title.matchAll(COL_REF_REGEX)]
      .map((m) => [m[0], grok.functions.handleOuterBracketsInColName(m[1], false)]);
    for (const match of matches)
      title = title!.replace(match[0], match[1]);
  }
  return title;
}

/** The right side of a line formula as typed: the parsed formula holds it rewritten, as `Mul(Avg(...), 4)`.
 *  An `=` inside a `${...}` column name does not count. */
export function getRightSide(formula: string): string {
  const eq = formula.replace(COL_REF_REGEX, (ref) => ' '.repeat(ref.length)).indexOf('=');
  return eq === -1 ? '' : formula.substring(eq + 1).trim();
}

/** The parsed formula of a line or band; undefined while it does not parse (an edit in progress). */
export function tryGetMeta(item: DG.FormulaLine): DG.FormulaLineMeta | undefined {
  try {
    return DG.FormulaLinesHelper.getMeta(item);
  } catch {
    return undefined;
  }
}

/** The statistics a band bound may name: d4 replaces them with the values of the column. */
export const BAND_STATS: string[] = [...Object.values(DG.STATS), 'geomean'];

/** Returns what is wrong with the structure of a band formula, or an empty string. The viewers draw
 *  `${column} in(min, max)` and `${column} > value` (also `>=`, `<`, `<=`); a bound may be a statistic such as q1. */
export function validateBandFormula(value: string): string {
  const bandFormulaHelp = 'Band formula should be in format: ${column} in(min, max) or ${column} > value ' +
    '(also >=, <, <=); X or Y can stand for the column';
  const v = value ?? '';
  // The left side is a ${...} column ref or a bare axis token, which the viewers read only before a space;
  // a token carries no ref, hence `<= 1`.
  const pattern =
    /^\s*(?:\$\{(?:\\.|[^}\\])*\}|[xXyY](?= ))(?:\s+in\s*\(\s*([^,()]+)\s*,\s*([^,()]+)\s*\)|\s*[<>]=?\s*([^\s,()]+))\s*$/; // eslint-disable-line max-len
  const refCount = v.match(COL_REF_REGEX)?.length ?? 0;
  const match = refCount > 1 ? null : pattern.exec(v);
  if (!match)
    return bandFormulaHelp;
  // A bound is a number or a statistic of the column, as `avg`; the viewers draw no other bound
  const bounds = match.slice(1).filter((b) => b !== undefined).map((b) => b.trim());
  const unknown = bounds.find((b) => !isFinite(Number(b)) && !BAND_STATS.includes(b));
  return unknown === undefined ? '' : `Unknown bound "${unknown}": use a number or a statistic such as q1 or avg`;
}

/** Returns what the [formula] of a line or band refers to that does not exist: a column of the [dataFrame],
 *  a function, or a name other than the axis tokens X and Y. Empty when it refers to nothing unknown,
 *  also when it does not parse: the syntax is checked elsewhere. */
export function validateFormulaNames(formula: string, dataFrame: DG.DataFrame, isBand: boolean): string {
  const leading = formula.match(LEADING_COL_REF)?.[0];
  const missing = (name: string) => dataFrame.col(name) ? '' : `Column "${name}" is missing`;
  const leadingError = leading ?
    missing(grok.functions.handleOuterBracketsInColName(leading.trim().slice(2, -1), false)) : '';
  if (leadingError || isBand)
    return leadingError;

  let call: DG.FuncCall;
  try {
    call = grok.functions.parse(getRightSide(formula), false);
  } catch {
    return '';
  }
  const check = (c: DG.FuncCall): string => {
    const name = c.func.name;
    if (name === 'GetVar' && !isAxisToken(c.inputs['variableName']))
      return `Unknown name "${c.inputs['variableName']}"`;
    if (name === 'Call')
      return `Unknown function "${c.inputs['methodName']}"`;
    const columnError = name === 'GetCurrentRowField' ? missing(c.inputs['field']) : '';
    if (columnError)
      return columnError;
    for (const value of Object.values(c.inputs)) {
      const error = value instanceof DG.FuncCall ? check(value) : '';
      if (error)
        return error;
    }
    return '';
  };
  return call instanceof DG.FuncCall ? check(call) : '';
}

/** Returns what is wrong with the structure of a line formula, or an empty string.
 *  [singleAxisColumnName] is the value column of a single-axis viewer (box plot, histogram, bar chart). */
export function validateLineFormula(value: string, singleAxisColumnName?: string): string {
  // Replace each ${...} col-ref with a sentinel to check structure without
  // being confused by `=` chars inside nested column names (e.g. `${${AGE} = 10}`).
  const sentinel = '\u0001COL\u0001';
  const skeleton = value.replace(COL_REF_REGEX, sentinel);
  if (skeleton.split('=').length !== 2)
    return 'Line formula should be in format: ${x or y column} = expression';

  // LHS must be exactly one ${...}, or a bare axis token.
  const lhsSkeleton = skeleton.split('=')[0].trim();
  const lhsIsBareToken = isAxisToken(lhsSkeleton);
  if (lhsSkeleton !== sentinel && !lhsIsBareToken)
    return 'Left side must be a single column in format ${column}, or the axis token X or Y';

  // Extract column refs from the original value; unescape each to get real names.
  const refs = [...value.matchAll(COL_REF_REGEX)]
    .map((m) => grok.functions.handleOuterBracketsInColName(m[1].trim(), false));
  const lhsColumn = lhsIsBareToken ? lhsSkeleton : refs[0];
  const rhsColumns = lhsIsBareToken ? refs : refs.slice(1);

  // Single-axis viewers only support `${valueColumn} = const` formulas — the LHS must reference the value
  // column, and the RHS must be a constant (no column references or operations between them).
  if (singleAxisColumnName) {
    if (!isAxisToken(lhsColumn) && lhsColumn !== singleAxisColumnName)
      return `Left side must reference the value column \${${singleAxisColumnName}}`;
    if (rhsColumns.length > 0)
      return 'Right side must be a constant value — column references are not allowed on single-axis viewers';
  }

  // If RHS references the same column → invalid. Constant-only RHS (zero column refs)
  // is valid — single-axis viewers only produce those.
  if (rhsColumns.length > 0 && rhsColumns.includes(lhsColumn))
    return 'Line formula should contain different columns on both sides of the "=" sign';

  return '';
}

/** The text of an annotation region shown in the "Formula" column of the items table. */
export function formatAreaFormula(item: DG.AnnotationRegion): string {
  if (!item)
    return '';

  if (item.type === ITEM_TYPE.AREA_REGION_ANNOTATION) {
    const region = item as DG.AreaAnnotationRegion;
    return `(${region.x}, ${region.y}): ${JSON.stringify(region.area)}`;
  }

  const region = item as DG.FormulaAnnotationRegion;
  return `${region.formula1}; ${region.formula2}`;
}

/** Writes a text in the {@link formatAreaFormula} format back to the region. */
export function parseAreaFormula(item: DG.AnnotationRegion, text: string): void {
  if (item.type === ITEM_TYPE.AREA_REGION_ANNOTATION) {
    const region = item as DG.AreaAnnotationRegion;
    const data = text.replace(`(${region.x}, ${region.y}): `, '');
    try {
      region.area = JSON.parse(data || '[]');
    } catch {
      region.area = [];
    }
  } else {
    const region = item as DG.FormulaAnnotationRegion;
    const data = text.split('; ');
    region.formula1 = data[0] ?? '';
    region.formula2 = data[1] ?? '';
  }
}

/** The column on the [axis] of an area region: its `x` / `y` holds the name followed by the axis map. */
export function getAreaColumn(region: DG.AreaAnnotationRegion, axis: 'x' | 'y'): string {
  const map = region[`${axis}Map`];
  const full = region[axis] ?? '';
  return map && full.endsWith(map) ? full.substring(0, full.length - map.length - 1) : full;
}

export function setAreaColumn(region: DG.AreaAnnotationRegion, axis: 'x' | 'y', colName?: string): void {
  const map = region[`${axis}Map`];
  region[axis] = map && colName ? `${colName} ${map}` : colName;
}
